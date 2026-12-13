"""Maintain existing benchmark results without regenerating scientific data.

Merge pairs are explicit run directories. Compression retains the original until
all references have been updated. Progress is printed; no inventory files are made.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from io import BytesIO, StringIO
import json
import os
from pathlib import Path
import re
import shutil
import zipfile

import numpy as np
import yaml


IDENTITIES = {"source_id", "source_ids", "original_source", "storage_consolidation"}
PATHS = re.compile(r"(?:/[^\s\"'<>`,;()\[\]{}|]+|(?:runs|final|method_development)/[^\s\"'<>`,;()\[\]{}|]+)")
SUFFIXES = (".json", ".yaml", ".yml", ".csv", ".csv.gz", ".txt", ".md", ".npz")


def equal_bytes(first, second):
    while True:
        a, b = first.read(1024 * 1024), second.read(1024 * 1024)
        if a != b:
            return False
        if not a:
            return True


def compress_file(path):
    """Verify a gzip replacement while retaining its original for reference updates."""
    path = Path(path)
    destination = path.with_name(path.name + ".gz")
    if not destination.exists():
        temporary = destination.with_name(destination.name + ".storing")
        try:
            with path.open("rb") as source, temporary.open("wb") as raw:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as output:
                    shutil.copyfileobj(source, output, 1024 * 1024)
            with path.open("rb") as source, gzip.open(temporary, "rb") as restored:
                if not equal_bytes(source, restored):
                    raise ValueError(f"Compression differs from source: {path}")
            shutil.copystat(path, temporary)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    else:
        with path.open("rb") as source, gzip.open(destination, "rb") as restored:
            if not equal_bytes(source, restored):
                raise ValueError(f"Existing compressed output differs: {destination}")
    return path, destination, path.stat().st_blocks * 512, destination.stat().st_blocks * 512


def record_files(roots):
    """Skip native sample trees and immutable Merlin source records."""
    for root in roots:
        for directory, names, files in os.walk(root, followlinks=False):
            names[:] = [name for name in names if name not in {
                "inference_samples", "inference_metrics", "merlin", "reproduction", "directory_migration", "__pycache__", ".git",
            }]
            for name in files:
                path = Path(directory) / name
                if "method_development" in path.parts and name == "config.yaml" and "_old_hotspot_" in str(path):
                    continue
                if name.endswith(SUFFIXES) and not path.is_symlink():
                    yield path


class Relocation:
    def __init__(self, root):
        self.root = Path(root).resolve()
        self.exact = {}
        self.prefixes = {}
        self.members = {}
        self.origins = {}
        self.retired = set()
        self.links = []
        self.counts = Counter()

    def path(self, value):
        absolute = value.startswith("/")
        original = value if absolute else str(self.root / value)
        mapped = self.exact.get(original)
        parent = original
        while mapped is None and parent:
            if parent in self.prefixes:
                mapped = self.prefixes[parent] + original[len(parent):]
                break
            parent = parent.rpartition("/")[0]
        if mapped is None:
            return value
        return mapped if absolute else str(Path(mapped).relative_to(self.root))

    def text(self, value):
        if "|MODEL=" in value:
            return value
        return PATHS.sub(lambda match: self.path(match[0]), value)

    def data(self, value):
        if isinstance(value, str):
            return self.text(value)
        if isinstance(value, list):
            return [self.data(item) for item in value]
        if not isinstance(value, dict):
            return value
        result = {key: item if key in IDENTITIES else self.data(item) for key, item in value.items()}
        source_table = value.get("source")
        if isinstance(source_table, str) and source_table.endswith("/samples.csv"):
            table = Path(source_table)
            source_root = next((str(parent.parent) for parent in table.parents if parent.name == "results"), None)
            owner = self.members.get((source_root, value.get("complex_id"), value.get("hotspot_id")))
            if owner:
                summary = Path(owner) / "_work/rfd4" / value["complex_id"] / (value["hotspot_id"] + ".summary.yaml")
                if not summary.is_file():
                    raise FileNotFoundError(summary)
                result["source"] = str(summary)
                result["original_source"] = value.get("original_source") or str(
                    Path(self.origins.get(source_root, source_root)) / table.relative_to(source_root))
        row = value.get("row", value)
        source = row.get("run_root") if isinstance(row, dict) else None
        owner = self.members.get((source, row.get("complex_id"), row.get("hotspot_id"))) if source else None
        if owner:
            target = result.get("row", result)
            target["run_root"] = owner
            if "generated_glob" in value:
                result["generated_glob"] = value["generated_glob"].replace(source + "/results/", owner + "/results/", 1)
                result["results_dir"] = str(Path(owner) / "results/analysis" / row["complex_id"])
                result["command"] = [
                    arg.replace(source + "/results/", owner + "/results/", 1)
                    if isinstance(arg, str) and arg.startswith(("out_dir=", "inference.output_prefix="))
                    else self.data(arg) for arg in value.get("command", [])
                ]
        if result.get("model") == "boltzgen" and "generated_glob" in result:
            if result["generated_glob"].endswith(".cif"):
                result["generated_glob"] += "*"
            expression = result.get("sample_regex", "")
            result["sample_regex"] = re.sub(r"\\\.cif(\$?)$", r"\\.cif(?:\\.gz)?\1", expression)
        return result

    def merge(self, source, destination):
        """Move only cache-selected samples; keep other history once under the destination."""
        source, destination = Path(source).resolve(), Path(destination).resolve()
        history = destination / "_work/migration/old_hotspot"
        self.origins[str(history)] = str(source)
        state_path = destination / "run.yaml"
        state = yaml.load(state_path.read_text(), Loader=yaml.CSafeLoader) if state_path.exists() else {}
        saved = state.get("storage_consolidation")
        if saved and saved["source"] != str(source):
            raise ValueError(f"This destination was consolidated from a different source: {destination}")
        members = {tuple(row) for row in saved["hotspots"]} if saved else set()
        if not saved:
            if not source.is_dir() or history.exists():
                raise ValueError(f"Expected an unmerged source and an unused history location: {source}")
            for cache in sorted((destination / "results/analysis").glob("*/complete_rmsd.npz")):
                with np.load(cache, allow_pickle=False) as arrays:
                    metadata = json.loads(str(arrays["metadata_json"]))
                    for values, row in zip(arrays["generated_path"], metadata["task_rows"], strict=True):
                        if any(str(p).startswith(str(source) + "/") for p in values):
                            if not all(str(p).startswith(str(source) + "/") for p in values):
                                raise ValueError(f"A hotspot mixes source runs: {cache}")
                            members.add((row["complex_id"], row["hotspot_id"]))
        origin = source if source.exists() else history
        if not members or not origin.is_dir():
            raise ValueError(f"No inherited membership or source data: {source}")
        if source.exists():
            for directory, names, files in os.walk(source, followlinks=False):
                names[:] = [name for name in names if name not in {"inference_samples", "inference_metrics"}]
                for name in names + files:
                    link = Path(directory) / name
                    if link.is_symlink():
                        target = os.path.normpath(os.path.join(str(link.parent), os.readlink(link)))
                        self.links.append((str(link), target))
        selected, original, tasks = set(), set(), set()
        for cache in (origin / "results/analysis").glob("*/complete_rmsd.npz"):
            with np.load(cache, allow_pickle=False) as arrays:
                metadata = json.loads(str(arrays["metadata_json"]))
                for values, row in zip(arrays["generated_path"], metadata["task_rows"], strict=True):
                    inherited = (row["complex_id"], row["hotspot_id"]) in members
                    for value in map(str, values):
                        owner = next((p for p in (source, history, destination) if value.startswith(str(p) + "/")), None)
                        if owner is None:
                            raise ValueError(f"Unexpected original sample owner: {value}")
                        legacy = str(source / Path(value).relative_to(owner))
                        original.add(legacy)
                        if inherited:
                            selected.add(legacy)
                    if inherited:
                        self.members[(str(source), row["complex_id"], row["hotspot_id"])] = str(destination)
                        self.members[(str(history), row["complex_id"], row["hotspot_id"])] = str(destination)
                        tasks.add(source / "_work/rfd4" / row["complex_id"] / (row["hotspot_id"] + ".task.yaml"))
        if not selected <= original:
            raise ValueError(f"Current membership is not contained in the old cache: {source}")
        for value in sorted(selected):
            legacy = Path(value)
            path = origin / legacy.relative_to(source)
            target = destination / legacy.relative_to(source)
            if (not path.is_file() and not target.is_file()) or (path.exists() and target.exists()):
                raise ValueError(f"Missing source or conflicting target: {path} -> {target}")
        if not saved:
            state["storage_consolidation"] = {"source": str(source), "hotspots": sorted(members), "phase": "moving"}
            state_path.write_text(yaml.dump(state, Dumper=yaml.CSafeDumper, sort_keys=False))
        for value in sorted(selected):
            legacy = Path(value)
            path = origin / legacy.relative_to(source)
            target = destination / legacy.relative_to(source)
            self.exact[value] = str(target)
            if target.is_file():
                continue
            target.parent.parent.mkdir(parents=True, exist_ok=True)
            if path.parent.parent.name == "inference_samples" and not target.parent.exists():
                path.parent.rename(target.parent)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                path.rename(target)
            self.exact[value] = str(target)
        for task in sorted(tasks):
            for legacy in (task, task.with_name(task.name.replace(".task.yaml", ".summary.yaml"))):
                path = origin / legacy.relative_to(source)
                target = destination / legacy.relative_to(source)
                if path.exists() and not target.exists():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    path.rename(target)
                    self.exact[str(legacy)] = str(target)
                elif not path.exists() and target.is_file():
                    self.exact[str(legacy)] = str(target)
        self.prefixes[str(source)] = str(history)
        self.retired.update(str(history / Path(p).relative_to(source)) for p in original - selected)
        history.parent.mkdir(parents=True, exist_ok=True)
        if source.exists():
            source.rename(history)
        state["storage_consolidation"]["phase"] = "merged"
        state_path.write_text(yaml.dump(state, Dumper=yaml.CSafeDumper, sort_keys=False))
        navigation = destination / "_work/sources"
        if navigation.exists():
            for link in navigation.iterdir():
                if link.is_symlink() and str(link.resolve()).startswith(str(source) + "/"):
                    link.unlink()
            if not any(navigation.iterdir()):
                navigation.rmdir()
        self.counts["inherited_structures"] += len(selected)
        self.counts["old_selected_retirement_candidates"] += len(original - selected)
        print(json.dumps({"merged": destination.name, "inherited": len(selected),
                          "retirement_candidates": len(original - selected)}), flush=True)

    def rewrite_npz(self, paths):
        anchor = paths[0]
        replacements = {}
        with zipfile.ZipFile(anchor) as archive:
            for name in ("generated_path.npy", "metadata_json.npy"):
                if name not in archive.namelist():
                    continue
                original = np.load(BytesIO(archive.read(name)), allow_pickle=False)
                values = [json.dumps(self.data(json.loads(str(v))), ensure_ascii=False) if name == "metadata_json.npy"
                          else self.text(str(v)) for v in original.flat]
                updated = np.asarray(values).reshape(original.shape)
                if not np.array_equal(original, updated):
                    stream = BytesIO()
                    np.save(stream, updated, allow_pickle=False)
                    replacements[name] = stream.getvalue()
            if not replacements:
                return False
            if anchor.stat().st_nlink != len(paths):
                raise ValueError(f"Unaccounted cache hardlinks: {anchor}")
            temporary = anchor.with_name(anchor.name + ".storing")
            with zipfile.ZipFile(temporary, "w", allowZip64=True) as output:
                for info in archive.infolist():
                    output.writestr(info, replacements.get(info.filename, archive.read(info.filename)))
        with zipfile.ZipFile(temporary) as check:
            if check.testzip() is not None:
                raise ValueError(f"Invalid rewritten cache: {temporary}")
        temporary.replace(anchor)
        for other in paths[1:]:
            other.unlink()
            os.link(anchor, other)
        return True

    def rewrite_file(self, path):
        opener = gzip.open if path.name.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", newline="") as handle:
            original = handle.read()
        if (PATHS.sub(lambda m: self.path(m[0]), original) == original
                and not any(root in original for root in self.origins)
                and not (path.name.endswith(".task.yaml") and "boltzgen" in original)):
            return False
        if path.suffix in (".json", ".yaml", ".yml"):
            data = json.loads(original) if path.suffix == ".json" else yaml.load(original, Loader=yaml.CSafeLoader)
            changed = self.data(data)
            if data == changed:
                return False
            updated = json.dumps(changed, ensure_ascii=False, indent=2) + "\n" if path.suffix == ".json" else yaml.dump(
                changed, Dumper=yaml.CSafeDumper, allow_unicode=True, sort_keys=False)
        elif path.name.endswith((".csv", ".csv.gz")):
            reader = csv.DictReader(StringIO(original))
            if not reader.fieldnames:
                return False
            rows = list(reader)
            rewritten = [self.data(row) for row in rows]
            if rows == rewritten:
                return False
            fields = list(dict.fromkeys([*reader.fieldnames, *(key for row in rewritten for key in row)]))
            output = StringIO(newline="")
            writer = csv.DictWriter(output, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rewritten)
            updated = output.getvalue()
        else:
            updated = self.text(original)
        if updated == original:
            return False
        temporary = path.with_name(path.name + ".storing")
        with opener(temporary, "wt", encoding="utf-8", newline="") as handle:
            handle.write(updated)
        temporary.replace(path)
        return True

    def rewrite(self, roots):
        for old, target in self.links:
            link, destination = Path(self.path(old)), Path(self.path(target))
            if link.is_symlink():
                link.unlink()
                link.symlink_to(os.path.relpath(destination, link.parent))
                self.counts["symlinks_rebased"] += 1
        for root in roots:
            for directory, names, files in os.walk(root, followlinks=False):
                names[:] = [n for n in names if n not in {"inference_samples", "inference_metrics", "merlin", "reproduction", "directory_migration", "__pycache__"}]
                for name in names + files:
                    link = Path(directory) / name
                    if link.is_symlink():
                        old = os.path.normpath(os.path.join(str(link.parent), os.readlink(link)))
                        target = self.path(old)
                        if old != target:
                            link.unlink()
                            link.symlink_to(os.path.relpath(target, link.parent))
                            self.counts["symlinks_updated"] += 1
        files = list(dict.fromkeys(record_files(roots)))
        groups = defaultdict(list)
        for path in files:
            if path.suffix == ".npz":
                stat = path.stat()
                groups[(stat.st_dev, stat.st_ino)].append(path)
        for i, group in enumerate(groups.values(), 1):
            self.counts["caches_updated"] += self.rewrite_npz(group)
            if i % 2000 == 0:
                print(json.dumps({"caches_checked": i, **self.counts}), flush=True)
        for i, path in enumerate(files, 1):
            if path.suffix != ".npz":
                self.counts["records_updated"] += self.rewrite_file(path)
            if i % 2000 == 0:
                print(json.dumps({"records_checked": i, **self.counts}), flush=True)
        for path in files:
            if path.name == "preparation.json":
                data = json.loads(path.read_text())
                inputs = data.get("inputs", {})
                rows = inputs.get("files", []) if isinstance(inputs, dict) else []
                changed = False
                for record in rows:
                    if isinstance(record, list) and len(record) == 3 and isinstance(record[0], str):
                        target = Path(record[0])
                        if target.is_file():
                            stat = target.stat()
                            current = [str(target.resolve()), stat.st_size, stat.st_mtime_ns]
                            changed |= record != current
                            record[:] = current
                if changed:
                    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
                    self.counts["preparation_records_refreshed"] += 1
        return files

    def protected_retired_paths(self, files):
        """Keep any old sample still consumed outside explicitly historical records."""
        protected = set()
        for path in files:
            if any(p in str(path) for p in ("/migration/", "_old_hotspot_", "/comparisons/")):
                continue
            if path.suffix == ".npz":
                with np.load(path, allow_pickle=False) as arrays:
                    if "generated_path" in arrays:
                        protected.update(set(map(str, arrays["generated_path"].flat)) & self.retired)
            elif path.name.endswith((".json", ".csv", ".csv.gz", ".txt")):
                opener = gzip.open if path.name.endswith(".gz") else open
                with opener(path, "rt") as handle:
                    if path.suffix == ".json":
                        values = json.load(handle)
                    elif path.name.endswith((".csv", ".csv.gz")):
                        values = list(csv.DictReader(handle))
                    else:
                        values = handle.read()
                def visit(value):
                    if isinstance(value, dict):
                        for key, item in value.items():
                            if key not in IDENTITIES:
                                visit(item)
                    elif isinstance(value, list):
                        for item in value:
                            visit(item)
                    elif isinstance(value, str) and "|MODEL=" not in value:
                        protected.update(set(PATHS.findall(value)) & self.retired)
                visit(values)
        return protected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--merge", nargs=2, action="append", default=[], metavar=("SOURCE", "DESTINATION"))
    parser.add_argument("--compress", nargs=2, action="append", default=[], metavar=("DIRECTORY", "SUFFIX"))
    parser.add_argument("--references", type=Path, nargs="+", required=True)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--retire-replaced", action="store_true")
    args = parser.parse_args()
    maintenance = Relocation(args.root)
    for source, destination in args.merge:
        maintenance.merge(source, destination)
    compressed = []
    for directory, suffix in args.compress:
        files = sorted(Path(directory).rglob("*" + suffix))
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            for i, item in enumerate(pool.map(compress_file, files), 1):
                compressed.append(item)
                maintenance.exact[str(item[0])] = str(item[1])
                if i % 10000 == 0:
                    print(json.dumps({"compression_root": directory, "compressed": i}), flush=True)
    files = maintenance.rewrite(args.references)
    for source, target, before, after in compressed:
        source.unlink()
        maintenance.counts["compressed_files"] += 1
        maintenance.counts["compression_freed_allocated_bytes"] += before - after
    if args.retire_replaced:
        protected = maintenance.protected_retired_paths(files)
        maintenance.counts["retained_referenced_old_samples"] = len(protected)
        for value in sorted(maintenance.retired - protected):
            path = Path(value)
            if path.is_file():
                maintenance.counts["retired_structure_bytes"] += path.stat().st_blocks * 512
                path.unlink()
                maintenance.counts["retired_structures"] += 1
                if not any(path.parent.iterdir()):
                    path.parent.rmdir()
    print(json.dumps(dict(maintenance.counts), indent=2), flush=True)


if __name__ == "__main__":
    main()
