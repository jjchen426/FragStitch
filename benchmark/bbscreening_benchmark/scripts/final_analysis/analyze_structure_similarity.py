"""Compare every original observed receptor pair without applying generation crops."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))
from table_io import read_csv, write_csv

import numpy as np
import tmtools
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
RUN = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy"
FINAL = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy"
STRUCTURES = []


def load_structures(config_path):
    config_path = Path(config_path).resolve()
    config = yaml.safe_load(config_path.read_text())["benchmark"]
    if config["reference_type"] != "linear":
        raise ValueError("This analysis uses the existing single-receptor linear cohort")
    inputs = (config_path.parent / config["inputs_dir"]).resolve()
    groups = defaultdict(list)
    for row in read_csv(inputs / "residue_mapping.csv"):
        groups[row["complex_id"]].append(row)
    selected = {row["complex_id"] for row in read_csv(inputs / "hotspots_mapping.csv")}
    if set(groups) != selected:
        raise ValueError("Residue mapping and current hotspot cohort differ")
    structures = []
    for cid, records in sorted(groups.items()):
        records.sort(key=lambda row: int(row["internal_residue"]))
        path = Path(records[0]["receptor_pdb"])
        atoms = [line for line in path.read_text().splitlines()
                 if line.startswith("ATOM  ") and line[12:16].strip() == "CA"]
        expected = [("A", int(row["internal_residue"]), row["residue_name"]) for row in records]
        actual = [(line[21], int(line[22:26]), line[17:20].strip()) for line in atoms]
        if actual != expected:
            raise ValueError(f"{cid}: normalized receptor CA atoms differ from the saved residue mapping")
        xyz = np.asarray([[float(line[start:start + 8]) for start in (30, 38, 46)] for line in atoms])
        if not np.isfinite(xyz).all():
            raise ValueError(f"{cid}: nonfinite coordinates")
        sequence = "".join(row["amino_acid"] for row in records)
        if len(records) != int(records[0]["source_receptor_length"]):
            raise ValueError(f"{cid}: saved receptor lengths disagree")
        structures.append({
            "id": cid, "source_pdb": records[0]["pdb_path"], "normalized_pdb": str(path),
            "source_chain": records[0]["receptor_chain"], "xyz": xyz, "sequence": sequence,
            "contacts": np.asarray([float(row["distance_A"]) <= 5.0 for row in records]),
            "residue_ids": [row["receptor_chain"] + ":" + row["source_residue"] + row["source_insertion_code"]
                            for row in records],
        })
    return structures, inputs


def aligned_indices(result, sequence_a, sequence_b):
    if result.seqxA.replace("-", "") != sequence_a or result.seqyA.replace("-", "") != sequence_b:
        raise ValueError("TM-align output does not preserve the input sequences")
    pairs, a, b = [], 0, 0
    for letter_a, letter_b in zip(result.seqxA, result.seqyA, strict=True):
        if letter_a != "-" and letter_b != "-":
            pairs.append((a, b))
        a += letter_a != "-"
        b += letter_b != "-"
    return np.asarray(pairs, dtype=int).reshape(-1, 2)


def initialize(structures):
    global STRUCTURES
    STRUCTURES = structures


def compare(pair):
    a, b = (STRUCTURES[index] for index in pair)
    x, y = a["xyz"], b["xyz"]
    seq_a, seq_b = a["sequence"], b["sequence"]
    result = tmtools.tm_align(x, y, seq_a, seq_b)
    pairs = aligned_indices(result, seq_a, seq_b)
    if not len(pairs):
        raise ValueError(f"{a['id']} / {b['id']}: empty structural alignment")
    pa, pb = pairs.T
    errors = np.sum((x[pa] @ result.u.T + result.t - y[pb]) ** 2, axis=1)
    contact_a, contact_b = a["contacts"], b["contacts"]
    shared = contact_a[pa] & contact_b[pb]
    shared_count = int(shared.sum())
    counts = int(contact_a.sum()), int(contact_b.sum())
    row = {
        "scope": "full", "target_a": a["id"], "target_b": b["id"],
        "length_a": len(x), "length_b": len(y), "aligned_pairs": len(pairs),
        "tm_norm_a": result.tm_norm_chain1, "tm_norm_b": result.tm_norm_chain2,
        "tm_min": min(result.tm_norm_chain1, result.tm_norm_chain2),
        "tm_max": max(result.tm_norm_chain1, result.tm_norm_chain2),
        "coverage_a": len(pairs) / len(x), "coverage_b": len(pairs) / len(y),
        "coverage_min": len(pairs) / max(len(x), len(y)),
        "rmsd_kabsch_CA_A": result.rmsd,
        "rmsd_tm_transform_CA_A": float(np.sqrt(errors.mean())),
        "aligned_sequence_identity": sum(seq_a[i] == seq_b[j] for i, j in pairs) / len(pairs),
        "contact_count_a": counts[0], "contact_count_b": counts[1],
        "aligned_contact_pairs": shared_count,
        "contact_overlap_a": shared_count / counts[0], "contact_overlap_b": shared_count / counts[1],
        "contact_jaccard": shared_count / (sum(counts) - shared_count),
        "shared_contact_rmsd_tm_CA_A": float(np.sqrt(errors[shared].mean())) if shared_count else None,
    }
    detail = {"scope": "full", "target_a": a["id"], "target_b": b["id"],
              "alignment_a": result.seqxA, "alignment_b": result.seqyA, "alignment_match": result.seqM,
              "rotation_a_to_b": result.u.tolist(), "translation_a_to_b": result.t.tolist(),
              "source_residue_pairs": [[a["residue_ids"][i], b["residue_ids"][j]]
                                        for i, j in pairs]}
    return row, detail


def self_check(structure):
    x, seq = structure["xyz"], structure["sequence"]
    rotation = np.asarray([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    y = x @ rotation.T + np.asarray([13., -7., 24.])
    result = tmtools.tm_align(x, y, seq, seq)
    pairs = aligned_indices(result, seq, seq)
    assert min(result.tm_norm_chain1, result.tm_norm_chain2) > 0.999999
    assert result.rmsd < 1e-4 and len(pairs) == len(x)
    np.testing.assert_allclose(x @ result.u.T + result.t, y, atol=1e-5)
    assert np.array_equal(pairs[:, 0], pairs[:, 1])


def summarize(rows, structures, inputs, workers, config_path):
    assert all(row["scope"] == "full" for row in rows)
    thresholds = []
    for threshold in (0.5, 0.6, 0.7, 0.8, 0.9):
        hits = [row for row in rows if row["tm_min"] >= threshold]
        covered = [row for row in hits if row["coverage_min"] >= 0.8]
        thresholds.append({"scope": "full", "tm_min_threshold": threshold,
                           "pair_count": len(hits),
                           "target_count": len({r[k] for r in hits for k in ("target_a", "target_b")}),
                           "pair_count_coverage_ge_0_8": len(covered)})
    write_csv(FINAL / "structure_thresholds.csv", thresholds)
    nearest = []
    for structure in structures:
        cid = structure["id"]
        matches = [r for r in rows if cid in (r["target_a"], r["target_b"])]
        best = max(matches, key=lambda row: row["tm_min"])
        nearest.append({"scope": "full", "target": cid,
                        "nearest_target": best["target_b"] if best["target_a"] == cid else best["target_a"],
                        **{key: best[key] for key in ("tm_min", "tm_max", "coverage_min", "rmsd_kabsch_CA_A", "contact_jaccard")}})
    write_csv(FINAL / "structure_nearest_neighbors.csv", nearest)
    cohort = [{"target": item["id"], "source_pdb": item["source_pdb"],
               "normalized_pdb": item["normalized_pdb"], "source_chain": item["source_chain"],
               "full_length": len(item["xyz"]),
               "contact_residues_5A": int(item["contacts"].sum())} for item in structures]
    write_csv(FINAL / "structure_cohort.csv", cohort)
    settings = {
        "completed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "config": str(Path(config_path).resolve()), "inputs_dir": str(inputs),
        "python": sys.executable, "tmtools_version": tmtools.__version__,
        "algorithm": "TM-align 20210224, default search", "coordinates": "CA",
        "pair_direction": "ascending target ID", "scopes": ["full"],
        "contact_cutoff_A": 5.0, "contact_sasa_filter": False,
        "targets": len(structures), "pairs_per_scope": len(structures) * (len(structures) - 1) // 2,
        "records": len(rows), "workers": workers,
    }
    (RUN / "structure_similarity_settings.yaml").write_text(yaml.safe_dump(settings, sort_keys=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=HERE.parents[1] / "rfd/20261116_linear_5mer/config.yaml")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("workers must be positive")
    structures, inputs = load_structures(args.config)
    self_check(structures[0])
    RUN.mkdir(parents=True, exist_ok=True)
    FINAL.mkdir(parents=True, exist_ok=True)
    pairs = list(combinations(range(len(structures)), 2))
    print(f"{len(structures)} targets; {len(pairs)} original-receptor pairs; tmtools {tmtools.__version__}", flush=True)
    tmtools.print_version()
    rows = []
    with gzip.open(RUN / "structure_alignments.jsonl.gz", "wt") as raw, ProcessPoolExecutor(
            max_workers=args.workers, initializer=initialize, initargs=(structures,)) as pool:
        for number, (row, detail) in enumerate(pool.map(compare, pairs), 1):
            rows.append(row)
            raw.write(json.dumps(detail) + "\n")
            if number % 200 == 0 or number == len(pairs):
                print(f"Completed {number}/{len(pairs)} original-receptor pairs", flush=True)
    assert len(rows) == len(pairs)
    assert all(0 < row["coverage_min"] <= 1 and 0 <= row["tm_min"] <= 1.000001 for row in rows)
    write_csv(FINAL / "receptor_structure_pairs.csv.gz", rows)
    summarize(rows, structures, inputs, args.workers, args.config)
    print(f"Saved {FINAL / 'receptor_structure_pairs.csv.gz'}", flush=True)


if __name__ == "__main__":
    main()
