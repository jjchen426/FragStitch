"""Prepare one RFD4 input per protein using the saved run settings.

Preparation is called by run_benchmark.py. Each protein YAML contains
independent hotspot entries sharing one loaded model. Fresh runs retain hotspot
order, with consecutive replicas per entry and length-dependent inference batches.
"""

import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
import sys


def prepare_disjoint_input(source, ranges, output, peptide_length):
    """Keep native index gaps before serialization; contig alone closes these gaps."""
    import numpy as np
    from atomworks.io.parser import parse
    from atomworks.io.utils.io_utils import to_cif_file
    from rfproteina.conditions import C_IDXGRP
    from rfproteina.inference_utils.condition_spec import load_condition_spec_inputs
    from rfproteina.inference_utils.contig_spec import apply_contig
    from rfproteina.utils.parse_presets import ANNOTATED_CIF

    atoms = load_condition_spec_inputs([source])
    full_length = int(atoms.res_id[atoms.chain_id == "A"].max())
    atoms, _ = apply_contig(atoms, f"PEP:{peptide_length}-{peptide_length},/0,A1-{full_length}")
    keep = atoms.chain_id != "A"
    for start, end in ranges:
        keep |= (atoms.chain_id == "A") & (atoms.res_id >= start) & (atoms.res_id <= end)
    atoms = atoms[keep]
    C_IDXGRP.set_annotation(atoms, C_IDXGRP.default_annotation(atoms))
    to_cif_file(atoms, output, chain_disambiguation="transformation_id")
    restored = parse(output, config=ANNOTATED_CIF)["assemblies"]["1"][0]
    expected = [i for start, end in ranges for i in range(start, end + 1)]
    actual = np.unique(restored.res_id[restored.chain_id == "A"]).tolist()
    if actual != expected:
        raise ValueError(f"Annotated receptor numbering changed: {actual} != {expected}")
    for (_, left), (right, _) in zip(ranges, ranges[1:]):
        bonds = restored.bonds.as_array()[:, :2]
        endpoints = restored.res_id[bonds]
        same_chain = (restored.chain_id[bonds] == "A").all(axis=1)
        peptide_bond = (np.sort(restored.atom_name[bonds], axis=1) == ["C", "N"]).all(axis=1)
        if np.any(same_chain & peptide_bond & (np.sort(endpoints, axis=1) == [left, right]).all(axis=1)):
            raise ValueError(f"Unexpected bond across receptor gap {left}--{right}")


def parse_ranges(value):
    ranges = [tuple(map(int, token.split("-"))) for token in value.split(",")]
    if any(len(pair) != 2 or pair[0] < 1 or pair[1] < pair[0] for pair in ranges):
        raise ValueError(f"Invalid retained ranges: {value}")
    if any(left[1] >= right[0] for left, right in zip(ranges, ranges[1:])):
        raise ValueError(f"Retained ranges must be ordered and disjoint: {value}")
    return ranges


if __name__ == "__main__" and "--prepare-disjoint" in sys.argv[1:]:
    parser = argparse.ArgumentParser(description="Prepare a cropped RFD4 input without model inference")
    parser.add_argument("--prepare-disjoint", type=Path, required=True)
    parser.add_argument("--ranges", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--peptide-length", type=int, required=True)
    args = parser.parse_args()
    prepare_disjoint_input(args.prepare_disjoint, parse_ranges(args.ranges), args.output, args.peptide_length)
    raise SystemExit(0)


def run_native():
    """Run native generation without replaying saved designs when metrics are disabled."""
    from rfproteina import generate

    sys.argv.remove("--run")
    if "~metrics" in sys.argv[1:]:
        partition_existing = generate._partition_existing_outputs

        def generation_only(dataset, model):
            to_generate, _ = partition_existing(dataset, model)
            return to_generate, None

        generate._partition_existing_outputs = generation_only
    generate.main_hydra()


if __name__ == "__main__" and "--run" in sys.argv[1:]:
    run_native()
    raise SystemExit(0)

import yaml

from gpu_memory import HIGH_MEMORY_THRESHOLD_BYTES
from benchmark_common import (
    get_peptide_length,
    group_hotspots,
    protein_root,
    write_segment_mapping,
    write_task,
    write_task_manifest,
)


def build_spec(row, annotated_input=None, *, peptide_length, receptor_coordinate_atoms="backbone"):
    """Retain TIP identities through the native missing-atom preparation path."""
    if receptor_coordinate_atoms not in ("backbone", "all_observed_heavy"):
        raise ValueError(
            "rfd4.receptor_coordinate_atoms must be 'backbone' or 'all_observed_heavy'"
        )

    def receptor_selection(chain):
        if receptor_coordinate_atoms == "backbone":
            return f"sel('{chain}/*/*/[N,CA,C,O]')"
        return (f"sel('{chain}/*/*/*') and occupancy > 0 and not has_nan_coord() "
                "and element not in ['H', 'D']")

    key = f"{row['complex_id']}_{row['hotspot_id']}"
    selection = f"{row.get('input_chain') or 'A'}/*/{int(row['internal_residue'])}"
    if row["hotspot_atoms"] != "ALL":
        selection += f"/[{row['hotspot_atoms']}]"
    if row.get("segments_json"):
        segments = json.loads(row["segments_json"])
        return {key: {
            "input": row["receptor_cif"],
            "contig": f"PEP:{peptide_length}-{peptide_length},/0," + ",/0,".join(
                f"{segment['chain']}1-{segment['length']}" for segment in segments),
            "conditions": {
                "C_SEQ": {"true": [{"select": f"sel('{segment['chain']}')"} for segment in segments]},
                "C_CRDGRP": {"1": [{"select": receptor_selection(segment['chain'])}
                                   for segment in segments]},
                "C_HOT": {"true": [{"select": f"sel('{selection}')"}]},
            },
        }}
    ranges = row.get("retained_ranges") or f"1-{int(row['receptor_length'])}"
    spec = {
        "input": str(Path(annotated_input or row["receptor_cif"]).resolve()),
        "conditions": {
            "C_SEQ": {"true": [{"select": "sel('A')"}]},
            "C_CRDGRP": {"1": [{"select": receptor_selection('A')}]},
            "C_HOT": {"true": [{"select": f"sel('{selection}')"}]},
        },
    }
    if annotated_input is not None:
        spec["input_as_annotated_cif"] = True
    if annotated_input is None:
        if len(parse_ranges(ranges)) > 1:
            raise ValueError("Disjoint RFD4 regions require the gap-preserving annotated input")
        spec["contig"] = f"PEP:{peptide_length}-{peptide_length},/0," + ",".join("A" + token for token in ranges.split(","))
    return {key: spec}


def choose_batch_size(receptor_length, maximum=100, *, peptide_length=5, samples_per_hotspot=100,
                      gpu_memory_bytes=None):
    """Choose a budget divisor using selected GPU capacity and the small-card heuristic."""
    # Lower the pair-memory estimate after 1r17 (326 total residues) exhausted
    # memory at batch 20. The estimate remains an initial capacity heuristic.
    bound = min(int(maximum), 100)
    if gpu_memory_bytes is None or gpu_memory_bytes < HIGH_MEMORY_THRESHOLD_BYTES:
        bound = min(bound, 20.0 * (308.0 / (int(receptor_length) + peptide_length)) ** 2)
    return next((batch for batch in (100, 50, 25, 20, 10, 5, 2, 1)
                 if batch <= bound and samples_per_hotspot % batch == 0), 1)


def build_command(settings, spec_path, results_dir, *, total_length, batch_size=100):
    """Each YAML condition gives consecutive entries; fresh batches keep sites separate."""
    options = settings["rfd4"]
    lengths = options.get("compile_lengths")
    if lengths == "auto":
        lengths = [16 * ((int(total_length) + 15) // 16)]
    compile_lengths = "null" if lengths is None else "[" + ",".join(str(int(n)) for n in lengths) + "]"
    command = [
        str(options["script"]), "python", str(Path(__file__).resolve()), "--run", f"inputs={spec_path}",
        f"hydra.run.dir={Path(spec_path).parent / 'hydra'}",
        f"out_dir={results_dir}", f"num_replicates={settings.get('samples_per_hotspot', 100)}",
        f"batch_size={batch_size}",
        f"seed={settings.get('seed', 42)}",
        "num_workers=1", "compress_outputs=true", "~metrics",
        "compile_lengths=" + compile_lengths,
        f"hf_ckpt_path={options['checkpoint_bundle']}",
    ]
    # Native thinking_medium already composes medium/front_loaded.
    if "recycle_strategy" in options and options["recycle_strategy"] not in (
        "medium/front_loaded", "thinking_medium",
    ):
        command.append(f"recycle_strategy={options['recycle_strategy']}")
    if "bb_ca_tsr_k" in options:
        command.append(f"generation.model.bb_ca.simulation_step_params.tsr_k={float(options['bb_ca_tsr_k'])}")
    return command


def prepare_protein(settings, cid, rows):
    """Write one native protein input and its hotspot analysis tasks."""
    peptide_length = get_peptide_length(settings)
    samples = settings.get("samples_per_hotspot", 100)
    work_dir, results_dir = protein_root(rows[0], "rfd4")
    raw_dir = results_dir
    annotated_input = None
    if rows[0].get("segments_json"):
        mapping_file = write_segment_mapping(work_dir, rows[0])
    else:
        ranges = parse_ranges(rows[0].get("retained_ranges") or f"1-{int(rows[0]['receptor_length'])}")
        source_indices = [i for start, end in ranges for i in range(start, end + 1)]
        if len(source_indices) != int(rows[0]["receptor_length"]):
            raise ValueError(f"{cid}: retained ranges do not match receptor_length")
        if len(ranges) > 1:
            annotated_input = work_dir / "receptor_gap_input.cif"
            subprocess.run([
                str(settings["rfd4"]["script"]), "python", str(Path(__file__).resolve()),
                "--prepare-disjoint", str(Path(rows[0]["receptor_cif"]).resolve()),
                "--ranges", rows[0]["retained_ranges"], "--output", str(annotated_input),
                "--peptide-length", str(peptide_length),
            ], cwd=settings["rfd4"]["root"], check=True)
        mapping_file = work_dir / "receptor_output_mapping.csv"
        with mapping_file.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[
                "source_index", "output_chain", "output_residue", "output_insertion_code",
            ])
            writer.writeheader()
            writer.writerows({"source_index": source, "output_chain": "A",
                              "output_residue": source if annotated_input else index,
                              "output_insertion_code": ""}
                             for index, source in enumerate(source_indices, 1))
    spec = {}
    for row in rows:
        spec.update(build_spec(
            row, annotated_input, peptide_length=peptide_length,
            receptor_coordinate_atoms=settings["rfd4"].get("receptor_coordinate_atoms", "backbone"),
        ))
    spec_path = work_dir / "input.yaml"
    spec_path.write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True, default_flow_style=False))
    inference_length = int(rows[0]["receptor_length"]) + peptide_length
    if settings["rfd4"].get("compile_lengths") == "auto":
        inference_length = 16 * ((inference_length + 15) // 16)
    batch_size = choose_batch_size(inference_length - peptide_length, settings["rfd4"].get("batch_size", 100),
                                   peptide_length=peptide_length, samples_per_hotspot=samples,
                                   gpu_memory_bytes=settings.get("runtime_gpu_memory", {}).get("minimum_total_bytes"))
    command = build_command(settings, spec_path, raw_dir,
                            total_length=int(rows[0]["receptor_length"]) + peptide_length,
                            batch_size=batch_size)
    command.append(f"run_name_={cid}")
    for row in rows:
        key = f"{cid}_{row['hotspot_id']}"
        write_task(
            {**row, "model_residue_mapping": str(mapping_file)}, "rfd4", command, cwd=settings["rfd4"]["root"],
            generated_glob=str(raw_dir / "inference_samples" / "**" / f"{key}_*_generated.cif*"),
            sample_regex=rf"{re.escape(key)}_(\d+)_generated\.cif(?:\.gz|\.zst)?$",
            settings=settings, batch_size=batch_size,
        )
    return {"task_id": cid, "complex_id": cid, "hotspot_count": len(rows),
            "model": "rfd4", "work_dir": str(work_dir), "status": "ready",
            "log_path": str(work_dir / "model.log"),
            "attempts_path": str(work_dir / "generation_attempts.yaml"),
            "batch_size": batch_size, "num_of_batch": samples // batch_size,
            "receptor_length": int(rows[0]["receptor_length"])}


def prepare_tasks(mapping_path, *, settings):
    """Prepare every selected protein from the supplied mapping for a fresh run."""
    mapping_path = Path(mapping_path).resolve()
    run_root = Path(settings["output_dir"])
    groups = group_hotspots(mapping_path, run_root=run_root)
    groups = dict(sorted(groups.items(), key=lambda item: int(item[1][0]["receptor_length"])))
    tasks = [prepare_protein(settings, cid, rows) for cid, rows in groups.items()]
    return write_task_manifest("rfd4", tasks, run_root=run_root)


if __name__ == "__main__":
    raise SystemExit("Prepare tasks with run_benchmark.py --config CONFIG --prepare-only; this module also serves native --run workers.")
