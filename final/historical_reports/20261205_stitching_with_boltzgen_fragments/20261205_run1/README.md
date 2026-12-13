# Plan 05 E8: BoltzGen 2nd-Upstream 2x2 Transfer (`{RFD4, BoltzGen} x {Direct, Stitch}`)

## Pre-Selected Diagnostic Targets
- `1ywo` (`L=8`, `H_t=13`, `L_rec=55`): `1,300` BoltzGen 8mer fragments + `1,300` Direct `L=8` designs
- `3obq` (`L=9`, `H_t=16`, `L_rec=141`): `1,600` BoltzGen 8mer fragments + `1,600` Direct `L=9` designs
- `4lzf` (`L=12`, `H_t=18`, `L_rec=73` cropped `1..73`): `1,800` BoltzGen 8mer fragments + `1,800` Direct `L=12` designs

Receptors and declared hotspots match `18_phase2_wave2_tight_factorial_10k/search/07_06/targets/{1ywo,3obq,4lzf}/settings.json` to `0.000000 A`.

## CPU Dry-Run (Zero GPU)
```bash
CUDA_VISIBLE_DEVICES="" /home/junjiechen/work/NCpep/test/fragPDB/.venv/bin/python -B \
  /home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch_v3/trials/plan05_transfer_and_holdout/e8_boltzgen/run_e8_boltzgen.py \
  --dry-run
```

## Full 8-GPU Execution up to Checkpoint 1 (Run After E0 Finishes)
```bash
/home/junjiechen/work/NCpep/test/fragPDB/.venv/bin/python -B \
  /home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch_v3/trials/plan05_transfer_and_holdout/e8_boltzgen/run_e8_boltzgen.py \
  --gpus 0,1,2,3,4,5,6,7 --stage all
```
The runner is fully resumable at the per-shard (`group00..group07`) and per-V3-stage level, compresses raw `.cif` to `.cif.gz` and cleans `.npz` / `molecules/` / `_checkpoints` immediately after each shard/target finishes, and stops cleanly at Checkpoint 1 (`checkpoint1_summary.json`, `checkpoint1_summary.csv`, `selections/<pdb>/selection_manifest.json`).
