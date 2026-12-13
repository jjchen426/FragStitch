"""Prepare BoltzGen hotspot owners and run one protein or persistent hotspot group."""

import argparse
from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
from datetime import datetime
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

import yaml

from gpu_memory import HIGH_MEMORY_THRESHOLD_BYTES


MODEL = "boltzgen"
HERE = Path(__file__).resolve().parent
DEFAULT_ROOT = Path("/home/junjiechen/install/boltz/boltzgen")
DEFAULT_PYTHON = Path("/home/junjiechen/miniforge3/envs/bg/bin/python")
DIFFUSION_BATCHES = (100, 50, 25, 5, 1)


def choose_batch_size(receptor_length, *, peptide_length=5, samples_per_hotspot=100,
                      gpu_memory_bytes=None):
    """Choose an initial diffusion batch using selected GPU capacity and total length."""
    # N=326 with 100 samples used about 12.5 GiB in the initial 1r17 run.
    # Length-squared scaling is a starting heuristic, not a capacity guarantee.
    total_length = int(receptor_length) + peptide_length
    bound = 100.0
    if gpu_memory_bytes is None or gpu_memory_bytes < HIGH_MEMORY_THRESHOLD_BYTES:
        bound = min(bound, 100.0 * (326.0 / total_length) ** 2)
    return next((batch for batch in DIFFUSION_BATCHES
                 if batch <= bound and samples_per_hotspot % batch == 0), 1)


class OOMLog:
    """Relay native logs while noticing OOMs that predict_step turns into skips."""

    def __init__(self, stream):
        self.stream, self.oom, self.tail = stream, False, ""

    def write(self, text):
        self.tail = (self.tail + text.lower())[-512:]
        self.oom |= "out of memory" in self.tail
        return self.stream.write(text)

    def __getattr__(self, name):
        return getattr(self.stream, name)


def missing_batches(task_ids, raw, batch_size, samples_per_hotspot=100):
    """Return native dataset indices for wholly missing chunks, without overwrites."""
    indices, completed, mixed = [], 0, False
    for hotspot_index, task_id in enumerate(task_ids):
        present = {index for index in range(samples_per_hotspot)
                   if any((raw / f"{task_id}_{index:02d}.cif{suffix}").is_file()
                          for suffix in ("", ".gz"))}
        completed += len(present)
        for start in range(0, samples_per_hotspot, batch_size):
            count = sum(index not in present for index in range(start, start + batch_size))
            if count == batch_size:
                indices.append((start // batch_size) * len(task_ids) + hotspot_index)
            elif count:
                mixed = True
    return sorted(indices), completed, mixed


def validate_groups(plan, design_ids):
    """Keep each hotspot in exactly one persistent owner, in native input order."""
    groups = plan["groups"]
    if (len(groups) < 2
            or any(not group["design_ids"] for group in groups)
            or [key for group in groups for key in group["design_ids"]] != list(design_ids)):
        raise ValueError("BoltzGen groups must partition all input designs once in order")
    for field in ("id", "task_id", "raw_dir"):
        values = {Path(group[field]).resolve() if field == "raw_dir" else group[field] for group in groups}
        if len(values) != len(groups):
            raise ValueError(f"BoltzGen groups must have distinct {field} values")
    for index, group in enumerate(groups):
        if (group["id"] != f"group{index:02d}"
                or group["task_id"] != f"{plan['complex_id']}__{group['id']}"):
            raise ValueError("BoltzGen group identifiers do not match their protein and order")
    return groups


def prepare_groups(work, raw, complex_id, designs, receptor_length, seed, *, peptide_length=5,
                   gpu_count=8):
    path = work / "hotspot_groups.yaml"
    if path.exists():
        plan = yaml.safe_load(path.read_text())
        if plan["complex_id"] != complex_id:
            raise ValueError("BoltzGen group plan belongs to a different protein")
        return validate_groups(plan, designs)
    if int(receptor_length) + peptide_length < 300 or len(designs) < 2 or gpu_count < 2:
        return []
    if any(raw.rglob("*.cif")) or any(raw.rglob("*.cif.gz")):
        raise ValueError(f"Cannot split existing ungrouped BoltzGen outputs in {raw}")
    keys, count = list(designs), min(gpu_count, len(designs))
    groups = [{"id": f"group{index:02d}", "task_id": f"{complex_id}__group{index:02d}",
               "design_ids": keys[index * len(keys) // count:(index + 1) * len(keys) // count],
               "seed": seed, "raw_dir": str(raw / "shards" / f"{index:02d}")}
              for index in range(count)]
    plan = {"complex_id": complex_id, "groups": groups}
    validate_groups(plan, designs)
    path.write_text(yaml.safe_dump(plan, sort_keys=False))
    return groups


def prepare_tasks(mapping_path, *, settings):
    """Write one complete input and disjoint execution owners for large proteins."""
    from benchmark_common import (get_peptide_length, group_hotspots, protein_root, write_segment_mapping,
                                  write_task, write_task_manifest)

    run_root = Path(settings["output_dir"])
    peptide_length = get_peptide_length(settings)
    samples = settings.get("samples_per_hotspot", 100)
    options = settings.get(MODEL, {})
    root = Path(options.get("root", DEFAULT_ROOT)).expanduser().resolve()
    python = Path(options.get("python", DEFAULT_PYTHON)).expanduser().resolve()
    checkpoint = Path(options["checkpoint"]).expanduser().resolve()
    moldir = Path(options["moldir"]).expanduser().resolve()
    resources = root / "src/boltzgen/resources"
    base = yaml.safe_load((resources / "config/design.yaml").read_text())
    tasks = []
    for complex_id, rows in group_hotspots(mapping_path, run_root=run_root).items():
        batch_size = choose_batch_size(rows[0]["receptor_length"], peptide_length=peptide_length,
                                       samples_per_hotspot=samples,
                                       gpu_memory_bytes=settings.get("runtime_gpu_memory", {}).get("minimum_total_bytes"))
        work, results = protein_root(rows[0], MODEL)
        if rows[0].get("segments_json"):
            output_mapping = write_segment_mapping(work, rows[0])
            rows = [{**row, "model_residue_mapping": output_mapping} for row in rows]
        input_path = work / "input.yaml"
        command = [str(python), "-B", str(HERE / "2_run_bg.py"), "--run", str(input_path)]
        designs = {}
        raw = results
        for row in rows:
            task_id = f"{complex_id}_{row['hotspot_id']}"
            target_chain = {"id": "A"}
            if row.get("retained_ranges"):
                target_chain["res_index"] = row["retained_ranges"].replace("-", "..")
            include = [{"chain": target_chain}]
            peptide_chain, hotspot_chain = "B", "A"
            if row.get("segments_json"):
                include = [{"chain": {"id": segment["chain"]}} for segment in json.loads(row["segments_json"])]
                peptide_chain, hotspot_chain = "Z", row["input_chain"]
            designs[task_id] = {"entities": [
                {"file": {"path": str(Path(row["receptor_cif"]).resolve()),
                          "include": include,
                          "structure_groups": "all",
                          "binding_types": [{"chain": {"id": hotspot_chain, "binding": str(row["internal_residue"])}}]}},
                {"protein": {"id": peptide_chain, "sequence": peptide_length}},
            ]}
        config = deepcopy(base)
        config.update(output=str(raw), checkpoint=str(checkpoint), diffusion_samples=batch_size,
                      sampling_steps=int(options.get("sampling_steps", 500)),
                      recycling_steps=int(options.get("recycling_steps", 3)))
        config["data"].update(batch_size=1, num_workers=0)
        config["data"]["cfg"].update(yaml_path=[], moldir=str(moldir),
                                    multiplicity=samples // batch_size, diffusion_samples=batch_size,
                                    skip_existing=False, output_dir=str(raw))
        config["trainer"]["devices"] = 1
        config["writer"].update(write_native=False, file_suffix="")
        payload = {"model": MODEL, "complex_id": complex_id, "source_root": str(root),
                   "seed": int(settings.get("seed", 42)), "samples_per_hotspot": samples,
                   "designs": designs, "native_config": config}
        groups = prepare_groups(work, raw, complex_id, designs, rows[0]["receptor_length"], payload["seed"],
                                peptide_length=peptide_length, gpu_count=len(settings.get("gpus", range(8))))
        input_path.write_text(yaml.safe_dump(payload, sort_keys=False))
        by_id = {f"{complex_id}_{row['hotspot_id']}": row for row in rows}
        for group in groups or [{"id": None, "task_id": complex_id, "design_ids": list(designs),
                                 "raw_dir": str(raw), "seed": payload["seed"]}]:
            group_command = command + ["--group", group["id"]] if group["id"] else command
            task_paths = []
            for task_id in group["design_ids"]:
                task = write_task(
                    by_id[task_id], MODEL, group_command, root,
                    str(Path(group["raw_dir"]) / f"{task_id}_*.cif*"),
                    rf"{re.escape(task_id)}_(\d+)\.cif(?:\.gz)?", settings=settings, batch_size=batch_size,
                    note="Independent single-hotspot design; predicted receptor coordinates; raw designs only.",
                )
                task_paths.append(task["task_path"])
            tasks.append({"task_id": group["task_id"], "complex_id": complex_id,
                          "hotspot_count": len(task_paths), "model": MODEL,
                          "work_dir": str(work), "status": "ready",
                          "log_path": str(work / (f"{group['id']}.log" if group["id"] else "model.log")),
                          "attempts_path": str(work / (f"{group['id']}.generation_attempts.yaml"
                                                       if group["id"] else "generation_attempts.yaml")),
                          "analysis_tasks": ";".join(task_paths), "seed": group["seed"],
                          "batch_size": batch_size, "num_of_batch": samples // batch_size})
    return write_task_manifest(MODEL, tasks, run_root=run_root)


def load_run_input(input_path, group_id=None):
    """Select one owner before native data indexing, seeding, or model loading."""
    input_path = Path(input_path)
    payload = yaml.safe_load(input_path.read_text())
    plan_path = input_path.parent / "hotspot_groups.yaml"
    history_path = input_path.parent / "batch_attempts.yaml"
    if plan_path.exists():
        plan = yaml.safe_load(plan_path.read_text())
        if plan["complex_id"] != payload["complex_id"]:
            raise ValueError("BoltzGen group plan belongs to a different protein")
        groups = validate_groups(plan, payload["designs"])
        group = next((group for group in groups if group["id"] == group_id), None)
        if group is None:
            raise ValueError("Select an existing --group from hotspot_groups.yaml")
        payload["designs"] = {key: payload["designs"][key] for key in group["design_ids"]}
        payload["seed"] = group["seed"]
        config = payload["native_config"]
        config["output"] = group["raw_dir"]
        config["data"]["cfg"]["output_dir"] = group["raw_dir"]
        config["writer"]["output_dir"] = group["raw_dir"]
        history_path = input_path.parent / f"{group_id}.batch_attempts.yaml"
    elif group_id is not None:
        raise ValueError("BoltzGen input has no hotspot group plan")
    return payload, history_path


def run_input(input_path, group_id=None):
    """Load once; retry only missing chunks with smaller native diffusion batches."""
    payload, history_path = load_run_input(input_path, group_id)
    samples = payload.get("samples_per_hotspot", 100)
    initial_batch = int(payload["native_config"]["diffusion_samples"])
    batch_sizes = [batch for batch in DIFFUSION_BATCHES[DIFFUSION_BATCHES.index(initial_batch):]
                   if samples % batch == 0]
    task_ids = list(payload["designs"])
    raw = Path(payload["native_config"]["output"])
    expected = samples * len(task_ids)
    history = yaml.safe_load(history_path.read_text()) if history_path.exists() else {"attempts": []}

    def save(status, completed):
        history.update(status=status, expected_files=expected, completed_files=completed,
                       seed=int(payload["seed"]), group=group_id,
                       updated_at=datetime.now().astimezone().isoformat(timespec="seconds"))
        history_path.write_text(yaml.safe_dump(history, sort_keys=False))

    _, completed, _ = missing_batches(task_ids, raw, initial_batch, samples)
    if completed == expected:
        save("complete", completed)
        return
    sys.path.insert(0, str(Path(payload["source_root"]) / "src"))
    import hydra
    import torch
    from omegaconf import OmegaConf
    from pytorch_lightning import seed_everything
    from torch.utils.data import Subset

    seed_everything(int(payload["seed"]), workers=True)
    with TemporaryDirectory(prefix="boltzgen_hotspots_") as directory:
        paths = []
        for task_id, specification in payload["designs"].items():
            path = Path(directory) / f"{task_id}.yaml"
            path.write_text(yaml.safe_dump(specification, sort_keys=False))
            paths.append(str(path))
        config = OmegaConf.create(payload["native_config"])
        config.data.cfg.yaml_path = paths
        config.data.cfg.skip_existing = False
        config.data.cfg.skip_offset = 0
        task = hydra.utils.instantiate(config)
        # Native run(..., False) loads the checkpoint and creates Trainer but retains
        # model_module. Repeated Trainer.predict calls reuse that same model.
        task.run(config, run_prediction=False)
        dataset = task.data.predict_set
        for batch_size in batch_sizes:
            indices, before, mixed = missing_batches(task_ids, raw, batch_size, samples)
            attempt = {"batch_size": batch_size, "num_of_batch": samples // batch_size,
                       "selected_batches": len(indices), "completed_before": before,
                       "mixed_existing_chunks": mixed, "oom": False}
            history["attempts"].append(attempt)
            save("running", before)
            task.data.cfg.multiplicity = dataset.dataset.multiplicity = samples // batch_size
            task.data.cfg.diffusion_samples = batch_size
            task.predict_args["diffusion_samples"] = batch_size
            task.model_module.predict_args["diffusion_samples"] = batch_size
            task.data.predict_set = Subset(dataset, indices)
            stdout, stderr = OOMLog(sys.stdout), OOMLog(sys.stderr)
            fatal = None
            try:
                if indices:
                    with redirect_stdout(stdout), redirect_stderr(stderr):
                        task.lightning_trainer.predict(task.model_module, datamodule=task.data,
                                                       return_predictions=False)
            except BaseException as error:
                attempt["error"] = f"{type(error).__name__}: {error}"
                if isinstance(error, RuntimeError) and "out of memory" in str(error).lower():
                    stdout.oom = True
                else:
                    fatal = error
            _, completed, _ = missing_batches(task_ids, raw, batch_size, samples)
            attempt.update(oom=stdout.oom or stderr.oom, completed_after=completed,
                           new_files=completed - before)
            if fatal is not None:
                save("failed", completed)
                raise fatal
            if completed == expected:
                save("complete", completed)
                return
            if not attempt["oom"] and not mixed:
                save("failed", completed)
                raise RuntimeError(f"BoltzGen has {expected - completed} missing outputs without an OOM report")
            if batch_size == 1:
                save("failed", completed)
                raise RuntimeError(f"BoltzGen out of memory at batch 1; {expected - completed} outputs remain missing")
            save("retrying", completed)
            print(f"BoltzGen: {completed}/{expected} outputs retained; reducing diffusion batch after "
                  f"{'OOM' if attempt['oom'] else 'partially existing chunks'}", flush=True)
            torch.cuda.empty_cache()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, metavar="INPUT_YAML", required=True,
                        help="Native worker input; prepare tasks through run_benchmark.py --config CONFIG --prepare-only")
    parser.add_argument("--group", help="Persistent hotspot owner, such as group00")
    args = parser.parse_args()
    run_input(args.run, args.group)


if __name__ == "__main__":
    main()
