"""Prepare native RFdiffusion tasks: one process per hotspot with the configured budget.

Preparation is called by run_benchmark.py; --run executes one native worker.
"""

from pathlib import Path
import json
import runpy
import sys


def run_native():
    """Require CUDA for production while allowing zero-design CPU cache preparation."""
    import hydra
    import torch

    sys.argv = sys.argv[2:]
    designs = next((arg.split("=", 1)[1] for arg in reversed(sys.argv[1:])
                    if arg.startswith("inference.num_designs=")), None)
    if designs != "0" and not torch.cuda.is_available():
        raise RuntimeError(
            f"RFdiffusion generation requires CUDA; {sys.executable} loaded "
            f"PyTorch {torch.__version__} with CUDA build {torch.version.cuda}"
        )
    sys.path.insert(0, str(Path(sys.argv[0]).parent))
    native = runpy.run_path(sys.argv[0], run_name="rfd_benchmark_native")

    @hydra.main(version_base=None,
                config_path=str(Path(sys.argv[0]).resolve().parents[1] / "config/inference"),
                config_name="base")
    def infer(conf):
        if conf.inference.deterministic or conf.inference.cautious:
            raise ValueError("Hotspot seed streams require deterministic=false and cautious=false")
        seed = int(conf.inference.seed)
        native["make_deterministic"](seed)
        print(f"RFdiffusion hotspot seed={seed}; one continuous random stream", flush=True)
        native["main"].__wrapped__(conf)

    infer()


if __name__ == "__main__" and sys.argv[1:2] == ["--run"]:
    run_native()
    raise SystemExit(0)

from benchmark_common import (get_peptide_length, protein_root, read_hotspots, write_segment_mapping,
                              write_task, write_task_manifest)


def build_command(settings, row, work, raw, contig, hotspot):
    """Use the upstream base configuration and spell out experiment overrides."""
    config = settings["rfd"]
    root = Path(config["root"]).resolve()
    schedules = Path(settings["output_dir"]) / "_work/rfd/shared/schedules"
    schedules.mkdir(parents=True, exist_ok=True)
    return [
        config["python"], str(Path(__file__).resolve()), "--run", str(root / "scripts/run_inference.py"),
        f"inference.input_pdb={Path(row['receptor_pdb']).resolve()}",
        f"inference.output_prefix={raw / 'design'}", f"inference.num_designs={settings['samples_per_hotspot']}",
        f"inference.design_startnum={settings['seed']}", f"+inference.seed={settings['seed']}",
        "inference.deterministic=false", "inference.cautious=false",
        f"inference.ckpt_override_path={Path(config['checkpoint']).resolve()}",
        "inference.write_trajectory=false", "inference.cyclic=false",
        f"inference.schedule_directory_path={schedules}",
        "contigmap.contigs=" + json.dumps([contig]), "ppi.hotspot_res=" + json.dumps([hotspot]),
        f"diffuser.T={config['diffusion_steps']}",
        f"hydra.run.dir={work / (row['hotspot_id'] + '.hydra')}", "hydra.job.chdir=false",
    ]


def prepare_tasks(mapping_path, *, settings):
    run_root = Path(settings["output_dir"])
    peptide_length = get_peptide_length(settings)
    config = settings["rfd"]
    root = Path(config["root"]).resolve()
    designs = settings["samples_per_hotspot"]
    start = settings["seed"]
    note = (
        f"Native RFdiffusion generates {designs} designs serially in one process "
        f"per hotspot, initializing seed {start} once and loading the model once. "
        f"Design indices {start}..{start + designs - 1} are output labels, not seeds. "
        "Interrupted hotspots replay from the initial seed; completed hotspots are skipped by the scheduler. "
        "Outputs retain N/CA/C/O; generated glycine sequences are backbone placeholders."
    )
    tasks = []
    mappings = {}
    for row in read_hotspots(mapping_path, run_root=run_root):
        work, results = protein_root(row, "rfd")
        hotspot_id = row["hotspot_id"]
        raw = results / hotspot_id
        raw.mkdir(parents=True, exist_ok=True)
        retained_ranges = row.get("retained_ranges") or f"1-{int(row['receptor_length'])}"
        contig = "/".join(f"A{segment}" for segment in retained_ranges.split(",")) + f"/0 {peptide_length}-{peptide_length}"
        hotspot = f"A{int(row['internal_residue'])}"
        if row.get("segments_json"):
            segments = json.loads(row["segments_json"])
            contig = " ".join(f"{segment['chain']}1-{segment['length']}/0" for segment in segments)
            contig += f" {peptide_length}-{peptide_length}"
            hotspot = f"{row['input_chain']}{row['internal_residue']}"
            if row["complex_id"] not in mappings:
                mappings[row["complex_id"]] = write_segment_mapping(work, row)
            row = {**row, "model_residue_mapping": mappings[row["complex_id"]]}
        command = build_command(settings, row, work, raw, contig, hotspot)
        tasks.append(write_task(
            row, "rfd", command, root, str(raw / "design_*.pdb"),
            r"design_(\d+)\.pdb", settings=settings, sample_offset=start, note=note))
    return write_task_manifest("rfd", tasks, run_root=run_root)


if __name__ == "__main__":
    raise SystemExit("Prepare tasks with run_benchmark.py --config CONFIG --prepare-only; this module also serves native --run workers.")
