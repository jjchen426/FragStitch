"""Save raw CA trajectories before the native structure-export callback."""

from pathlib import Path
import runpy
import sys

import numpy as np
from atomworks.ml.utils.token import get_token_starts
from rfproteina.search import vanilla


ROOT = Path(__file__).resolve().parents[5]


def save_raw_trajectories(trajectory_steps, generation_list, model, batch, nsamples,
                          bb_ca_only, dump_noisy_trajectories):
    """Preserve token coordinates without filtering generated placeholder atoms."""
    output = Path(next(value.split("=", 1)[1] for value in sys.argv if value.startswith("out_dir=")))
    destination = output / "diagnostic_trajectories"
    destination.mkdir(parents=True, exist_ok=True)
    assert nsamples == len(generation_list) == 100
    assert len(trajectory_steps) == 13
    assert bb_ca_only and dump_noisy_trajectories
    iterations = np.asarray([snapshot["step"] for snapshot in trajectory_steps])
    clean = np.stack([snapshot["x_1"]["bb_ca"].float().numpy() for snapshot in trajectory_steps]) * 10.0
    integrated = np.stack([snapshot["x_t"]["bb_ca"].float().numpy() for snapshot in trajectory_steps]) * 10.0
    for index, result in enumerate(generation_list):
        source_index = index % len(batch["atom_array_batch"])
        atoms = batch["atom_array_batch"][source_index]
        starts = get_token_starts(atoms)
        valid = batch["padding_mask"][index].detach().cpu().numpy().astype(bool)
        chains = atoms.chain_id[starts].astype(str)
        residue_ids = atoms.res_id[starts].astype(int)
        peptide = chains == "B"
        assert valid.sum() == len(starts) == 81
        assert peptide.sum() == 5, chains
        name = result["example_id"]
        assert name.startswith("1v1t_A98_")
        np.savez_compressed(destination / f"{name}.npz",
                            x1_ca_A=clean[:, index, valid], xt_ca_A=integrated[:, index, valid],
                            iteration=iterations, token_chain=chains, token_res_id=residue_ids,
                            peptide_mask=peptide, sample_id=np.asarray(name),
                            coordinate_units=np.asarray("angstrom"))
    print(f"Saved {nsamples} raw CA trajectories with {len(iterations)} frames", flush=True)


if __name__ == "__main__":
    vanilla._attach_trajectories = save_raw_trajectories
    runpy.run_path(str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model/1_run_rfd4.py"),
                   run_name="__main__")
