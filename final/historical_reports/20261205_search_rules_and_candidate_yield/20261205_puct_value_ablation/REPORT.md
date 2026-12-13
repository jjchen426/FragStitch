# Plan 04 — E6 Three-Stage PUCT Value-Backprop CPU Checkpoint-1 Ablation

## 1. Executive Verdict & Protocol

- **Checkpoint-1 Verdict for `e6_val_vphys`**: **FAIL** (strict numeric gate=`False`, substantive gate=`False`).
- **Codebase & Controls**: `fragment_stitch_v3` (`v3.1-stage1-hooks`, commit `ae59bb5`), pure CPU (`CUDA_VISIBLE_DEVICES=""`), `budget=10000`, `shards=8`, `max_workers=8`, `seed=42`, 6 representative Stage-1 targets (`5gu4` L6, `1czy` L7, `6h7b` L11, `4lzf` L12, `5j3q` L14, `2vzg` L15).
- **Three-Stage Single-Variable Arms**:
  0. `frozen_no_val` (read-only baseline from `18_phase2_wave2_tight_factorial_10k/search/07_06`): `use_value_in_selection=false`, `reward_mode=coverage`.
  1. `e6_val_cov`: `use_value_in_selection=true`, `reward_mode=coverage` (isolates value backprop ON).
  2. `e6_val_vphys`: `use_value_in_selection=true`, `reward_mode=v_phys` (isolates physical displacement-penalized reward + inline `full_070` audit).
- **Strict `full_070` Audit**: **0 violations** across all 18 arm-target pools (verified via stored `dual_audit` and independent direct clash recomputation).
- **Disk Footprint (after checkpoint removal)**: `e6_val_cov` = **56.91 MB**, `e6_val_vphys` = **57.58 MB** (all `stitch/_checkpoints/` directories removed immediately after verification).

## 2. Six-Target Aggregate Comparison

| Metric (6-Target Total or Mean) | `frozen_no_val` | `e6_val_cov` | `e6_val_vphys` | `vphys` vs `frozen` | `vphys` vs `cov` |
|---|---:|---:|---:|---:|---:|
| Logical Candidates (sum) | 18,623 | 30,955 | 31,428 | +12,805 | +473 |
| Valid Unique Sequences (sum) | 5,028 | 4,648 | 4,209 | -819 (-16.3%) | -439 (-9.4%) |
| Fill@100 (sum / 600) | 561 | 521 | 556 | -5 | +35 |
| `full_070` Violations (sum) | 0 | 0 | 0 | 0 | 0 |
| `L1_pool_clusters_2p5A` (sum) | 333 | 199 | 214 | -119 | +15 |
| `L1_raw_pool_clusters_2p5A` (sum) | 338 | 204 | 216 | -122 | +12 |
| `L2_global_clusters_2p5A` (sum) | 39 | 26 | 29 | -10 | +3 |
| `L2_cap10_clusters_2p5A` (sum) | 88 | 84 | 83 | -5 | -1 |
| Wall-Hugging Pool `frac_near_050` (mean) | 53.8% | 48.4% | 33.8% | -20.1 pp | -14.6 pp |
| Wall-Hugging Reps `rep_frac_near_050` (mean) | 55.5% | 54.3% | 47.5% | -8.0 pp | -6.9 pp |
| Wall-Hugging Top100 Global (mean) | 47.6% | 51.3% | 42.8% | -4.7 pp | -8.5 pp |
| Wall-Hugging Top100 Cap10 (mean) | 48.2% | 50.0% | 44.0% | -4.2 pp | -6.0 pp |
| Top100 Global Epitope Cov `C5` (mean) | 0.447 | 0.461 | 0.463 | +0.0156 | +0.0014 |
| Top100 Cap10 Epitope Cov `C5` (mean) | 0.450 | 0.461 | 0.462 | +0.0111 | +0.0007 |
| Top100 Global `sbb_soft` Native (mean) | 0.608 | 0.608 | 0.608 | -0.0000 | -0.0006 |
| Top100 Global `sbb_soft` Common-Scale (mean) | 0.605 | 0.625 | 0.595 | -0.0097 | -0.0301 |
| Top100 Cap10 `sbb_soft` Native (mean) | 0.498 | 0.467 | 0.469 | -0.0292 | +0.0014 |
| Top100 Cap10 `sbb_soft` Common-Scale (mean) | 0.487 | 0.492 | 0.466 | -0.0213 | -0.0260 |
| Pool Mean `v_phys` (mean) | 0.296 | 0.351 | 0.391 | +0.0955 | +0.0404 |
| Unassessed Evaluations (sum / 60,000) | 21,238 | 5,042 | 5,469 | -15,769 | +427 |
| Root `visits` / `unassessed_visits` (sum) | — (no ckpt) | 37,536 / 5,042 | 37,552 / 5,469 | — | +16 / +427 |
| Stitch Wall / CPU Time (sum s) | 1221.3 / 6122 | 1204.8 / 5413 | 1203.7 / 5493 | -17.7s | -1.1s |

## 3. Per-Target Yield, Clusters & Wall-Hugging (`frozen_no_val` -> `e6_val_cov` -> `e6_val_vphys`)

| Target | L | Log (F→C→V) | UniqSeq (F→C→V) | Fill@100 | L1 Clust (F→C→V) | L2 Global Clust (F→C→V) | L2 Cap10 Clust (F→C→V) | Pool Near0.50 (F→C→V) | Top100-G Near0.50 (F→C→V) | Top100-C10 Near0.50 (F→C→V) | Med Disp Å (F→C→V) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 5gu4 | 6 | 8241→8934→8947 | 945→540→528 | 100→100→100 | 59→28→28 | 4→3→3 | 17→16→17 | 3.3%→1.6%→1.0% | 5.0%→11.0%→9.0% | 1.0%→3.0%→2.0% | 0.000→0.000→0.000 |
| 1czy | 7 | 8134→8803→8823 | 2541→1822→1817 | 100→100→100 | 66→48→47 | 1→1→1 | 14→13→14 | 2.7%→1.7%→1.6% | 2.0%→0.0%→1.0% | 1.0%→1.0%→1.0% | 0.000→0.000→0.000 |
| 6h7b | 11 | 381→3606→3435 | 261→369→430 | 100→100→100 | 33→25→30 | 13→7→8 | 19→17→14 | 80.1%→67.0%→55.7% | 68.0%→60.0%→54.0% | 66.0%→66.0%→64.0% | 0.500→0.500→0.500 |
| 4lzf | 12 | 1212→3965→4324 | 918→1402→967 | 100→100→100 | 147→72→83 | 14→9→10 | 17→19→19 | 68.9%→65.8%→21.0% | 58.0%→76.0%→38.0% | 54.0%→57.0%→33.0% | 0.500→0.500→0.340 |
| 5j3q | 14 | 406→2800→3113 | 302→494→411 | 100→100→100 | 23→23→22 | 2→3→3 | 16→16→15 | 68.5%→54.4%→23.3% | 54.0%→61.0%→55.0% | 69.0%→73.0%→64.0% | 0.500→0.500→0.367 |
| 2vzg | 15 | 249→2847→2786 | 61→21→56 | 61→21→56 | 5→3→4 | 5→3→4 | 5→3→4 | 99.6%→100.0%→100.0% | 98.4%→100.0%→100.0% | 98.4%→100.0%→100.0% | 0.500→0.500→0.500 |

## 4. Per-Target Top-100 Quality (`epitope_coverage` & `sbb_soft_score`, Global vs `cluster_cap=10`)

| Arm | Target | L | G-EpiCov Mean/Med | G-SBBsoft Mean/Med (Common) | C10-EpiCov Mean/Med | C10-SBBsoft Mean/Med (Common) | Pool EpiCov / `v_phys` Mean | GeomWall |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| frozen_no_val | 5gu4 | 6 | 0.455/0.471 | 0.760/0.759 (0.740) | 0.461/0.471 | 0.628/0.605 (0.601) | 0.402 / 0.393 | 3.8% |
| e6_val_cov | 5gu4 | 6 | 0.472/0.471 | 0.732/0.720 (0.755) | 0.447/0.471 | 0.546/0.490 (0.577) | 0.472 / 0.466 | 2.7% |
| e6_val_vphys | 5gu4 | 6 | 0.476/0.471 | 0.731/0.722 (0.758) | 0.450/0.471 | 0.537/0.466 (0.571) | 0.471 / 0.468 | 2.6% |
| frozen_no_val | 1czy | 7 | 0.451/0.458 | 0.878/0.873 (0.854) | 0.465/0.458 | 0.694/0.689 (0.662) | 0.390 / 0.383 | 3.6% |
| e6_val_cov | 1czy | 7 | 0.470/0.458 | 0.851/0.839 (0.866) | 0.474/0.500 | 0.632/0.618 (0.671) | 0.457 / 0.452 | 3.2% |
| e6_val_vphys | 1czy | 7 | 0.460/0.458 | 0.849/0.844 (0.860) | 0.474/0.500 | 0.639/0.626 (0.669) | 0.457 / 0.452 | 3.2% |
| frozen_no_val | 6h7b | 11 | 0.378/0.368 | 0.469/0.427 (0.453) | 0.401/0.421 | 0.424/0.380 (0.399) | 0.344 / 0.202 | 70.9% |
| e6_val_cov | 6h7b | 11 | 0.342/0.316 | 0.475/0.458 (0.472) | 0.417/0.421 | 0.391/0.357 (0.400) | 0.412 / 0.253 | 67.5% |
| e6_val_vphys | 6h7b | 11 | 0.348/0.316 | 0.486/0.470 (0.490) | 0.427/0.421 | 0.410/0.382 (0.415) | 0.399 / 0.269 | 57.8% |
| frozen_no_val | 4lzf | 12 | 0.472/0.500 | 0.675/0.672 (0.662) | 0.483/0.500 | 0.658/0.664 (0.637) | 0.437 / 0.278 | 52.8% |
| e6_val_cov | 4lzf | 12 | 0.537/0.556 | 0.673/0.665 (0.677) | 0.495/0.556 | 0.591/0.602 (0.599) | 0.532 / 0.342 | 32.3% |
| e6_val_vphys | 4lzf | 12 | 0.507/0.500 | 0.657/0.648 (0.648) | 0.477/0.500 | 0.603/0.610 (0.600) | 0.499 / 0.426 | 14.4% |
| frozen_no_val | 5j3q | 14 | 0.548/0.526 | 0.562/0.550 (0.559) | 0.515/0.526 | 0.281/0.229 (0.262) | 0.518 / 0.330 | 54.4% |
| e6_val_cov | 5j3q | 14 | 0.576/0.579 | 0.620/0.607 (0.631) | 0.560/0.579 | 0.343/0.279 (0.351) | 0.583 / 0.393 | 32.7% |
| e6_val_vphys | 5j3q | 14 | 0.605/0.632 | 0.623/0.615 (0.581) | 0.562/0.579 | 0.323/0.261 (0.305) | 0.593 / 0.514 | 26.2% |
| frozen_no_val | 2vzg | 15 | 0.378/0.400 | 0.303/0.319 (0.361) | 0.378/0.400 | 0.303/0.319 (0.361) | 0.378 / 0.189 | 99.6% |
| e6_val_cov | 2vzg | 15 | 0.371/0.400 | 0.300/0.325 (0.351) | 0.371/0.400 | 0.300/0.325 (0.351) | 0.397 / 0.199 | 100.0% |
| e6_val_vphys | 2vzg | 15 | 0.380/0.400 | 0.300/0.274 (0.235) | 0.380/0.400 | 0.300/0.274 (0.235) | 0.438 / 0.219 | 100.0% |

## 5. PUCT Search Dynamics: `unassessed_visits` vs `visits`, Runtime & Disk

| Arm | Target | Evals | Unassessed Evals (%) | Root Visits / Unassessed (%) | Tree Node Visits / Unassessed (%) | Root Mean Q | Rej (`full_070`) | Starts (Union) | Stitch Wall/CPU s | Disk MB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| frozen_no_val | 5gu4 | 10000 | 281 (2.8%) | — | — | — | 661 (0) | 675 | 155.8 / 644 | 8.46 |
| e6_val_cov | 5gu4 | 10000 | 0 (0.0%) | 9184 / 0 (0.0%) | 18368 / 0 (0.0%) | 0.459 | 250 (0) | 679 | 170.4 / 540 | 14.34 |
| e6_val_vphys | 5gu4 | 10000 | 0 (0.0%) | 9184 / 0 (0.0%) | 18368 / 0 (0.0%) | 0.456 | 237 (0) | 679 | 178.7 / 572 | 14.40 |
| frozen_no_val | 1czy | 10000 | 531 (5.3%) | — | — | — | 517 (0) | 714 | 184.7 / 594 | 8.69 |
| e6_val_cov | 1czy | 10000 | 0 (0.0%) | 9184 / 0 (0.0%) | 18368 / 0 (0.0%) | 0.438 | 381 (0) | 717 | 217.3 / 590 | 14.60 |
| e6_val_vphys | 1czy | 10000 | 0 (0.0%) | 9184 / 0 (0.0%) | 18368 / 0 (0.0%) | 0.434 | 361 (0) | 717 | 205.7 / 600 | 14.66 |
| frozen_no_val | 6h7b | 10000 | 5537 (55.4%) | — | — | — | 0 (0) | 708 | 190.6 / 1016 | 1.65 |
| e6_val_cov | 6h7b | 10000 | 1879 (18.8%) | 5041 / 1879 (27.2%) | 17357 / 4682 (21.2%) | 0.302 | 1344 (0) | 719 | 248.1 / 1318 | 7.47 |
| e6_val_vphys | 6h7b | 10000 | 1869 (18.7%) | 4798 / 1869 (28.0%) | 16044 / 4610 (22.3%) | 0.195 | 1318 (0) | 709 | 246.6 / 1314 | 7.27 |
| frozen_no_val | 4lzf | 10000 | 4421 (44.2%) | — | — | — | 0 (0) | 656 | 221.9 / 1104 | 2.60 |
| e6_val_cov | 4lzf | 10000 | 863 (8.6%) | 5056 / 863 (14.6%) | 17549 / 2199 (11.1%) | 0.428 | 980 (0) | 657 | 206.8 / 1143 | 8.26 |
| e6_val_vphys | 4lzf | 10000 | 814 (8.1%) | 5349 / 814 (13.2%) | 18247 / 2032 (10.0%) | 0.356 | 906 (0) | 670 | 187.3 / 1072 | 8.63 |
| frozen_no_val | 5j3q | 10000 | 3771 (37.7%) | — | — | — | 0 (0) | 563 | 240.7 / 1407 | 1.72 |
| e6_val_cov | 5j3q | 10000 | 819 (8.2%) | 3594 / 819 (18.6%) | 15750 / 2435 (13.4%) | 0.463 | 742 (0) | 567 | 205.1 / 1201 | 6.84 |
| e6_val_vphys | 5j3q | 10000 | 892 (8.9%) | 3887 / 892 (18.7%) | 16383 / 2711 (14.2%) | 0.419 | 721 (0) | 590 | 206.9 / 1145 | 7.18 |
| frozen_no_val | 2vzg | 10000 | 6697 (67.0%) | — | — | — | 0 (0) | 730 | 227.8 / 1358 | 1.23 |
| e6_val_cov | 2vzg | 10000 | 1481 (14.8%) | 5477 / 1481 (21.3%) | 24236 / 3272 (11.9%) | 0.362 | 504 (0) | 717 | 157.0 / 621 | 5.40 |
| e6_val_vphys | 2vzg | 10000 | 1894 (18.9%) | 5150 / 1894 (26.9%) | 21714 / 4220 (16.3%) | 0.192 | 586 (0) | 723 | 178.6 / 790 | 5.44 |

## 6. Mechanistic Interpretation & Checkpoint-1 Decision

### Why `e6_val_vphys` Fails Checkpoint 1 (Three-Stage Decomposition)

1. **Stage 0 → Stage 1 (`frozen_no_val` → `e6_val_cov`: turning ON `use_value_in_selection=true` with `coverage`) causes severe PUCT basin-exploitation collapse**:
   - Logical candidates jump `+66.2%` (`18,623 → 30,955`; `3.3×–11.4×` on `L11–15`), and unassessed evaluations drop `-76.3%` (`21,238 → 5,042`) due to both (a) PUCT shifting budget onto productive overlap subtrees (revisits `37,349 → 64,196`) and (b) `v3.1`'s `value_audit` rule converting terminal `source_displacement_cap` / `changed_peptide_conformation` failures from `unassessed` into `rejected` (`Q=0` backup; eliminating `unassessed_visits` completely on `5gu4` and `1czy`).
   - However, concentrating budget into high-`Q` subtrees produces thousands of near-duplicate logical records within a narrow set of structural basins: `L1_pool_clusters_2p5A` collapses **-40.2%** (`333 → 199`), `L2_global_clusters_2p5A` collapses **-33.3%** (`39 → 26`), `L2_cap10_clusters_2p5A` drops (`88 → 84`), and `valid_unique_sequences` falls **-7.6%** (`5,028 → 4,648`), with extreme collapse on `2vzg` (`log: 249 → 2,847`, yet `uniq/fill_100: 61 → 21`, `L1: 5 → 3`). Top-100 wall-hugging actually worsens (`Global: 47.6% → 51.3%`; `Cap10: 48.2% → 50.0%`).
2. **Stage 1 → Stage 2 (`e6_val_cov` → `e6_val_vphys`: switching `reward_mode` to `v_phys`) clearly reduces wall-hugging and partially mitigates `e6_val_cov` collapse, but cannot recover `frozen_no_val` diversity or yield**:
   - **Wall-hugging reduction is genuine and strong**: `v_phys` cuts pool-wide `frac_near_050` by **-20.1 pp vs `frozen_no_val`** (`53.8% → 33.8%`) and **-14.6 pp vs `e6_val_cov`** (`48.4% → 33.8%`), winning on **5/6 targets** — most strongly on high-wall `L11–14` (`4lzf`: `68.9% → 65.8% → 21.0%`, median disp `0.500 → 0.340 Å`; `5j3q`: `68.5% → 54.4% → 23.3%`, median disp `0.500 → 0.367 Å`; `6h7b`: `80.1% → 67.0% → 55.7%`). Top-100 wall-hugging also decreases vs both baselines (`Global: 47.6% / 51.3% → 42.8%`; `Cap10: 48.2% / 50.0% → 44.0%`), and `geom_near_wall_frac` falls sharply (`4lzf: 52.8% → 14.4%`, `5j3q: 54.4% → 26.2%`). Only `2vzg` (`L15`) remains at `100.0%` wall-hugging across all feasible paths.
   - **Partial recovery vs `e6_val_cov`, net loss vs `frozen_no_val`**: Penalizing high-coverage wall-hugging modes restores `+15` L1 clusters (`199 → 214`) and `+35` Fill@100 slots on `2vzg` (`21 → 56`) relative to `e6_val_cov`. Nevertheless, relative to `frozen_no_val`, `e6_val_vphys` loses **-35.7% L1 clusters** (`333 → 214`, worse on **6/6 targets**), **-25.6% L2 global clusters** (`39 → 29`), **-5.7% L2 cap10 clusters** (`88 → 83`), **-16.3% unique valid sequences** (`5,028 → 4,209`; also `-9.4%` vs `e6_val_cov`), and `-5` Fill@100 slots on `2vzg` (`61 → 56`), while common-scale Top-100 `sbb_soft_score` decreases slightly (`0.605 → 0.595` global; `0.487 → 0.466` cap10).
   - **Inline `full_070` audit telemetry**: `full_070_clash_rejections = 0` on all 6 targets in `e6_val_vphys` because linear search already enforces `one_four_rule="full_0p70_vdw"`, confirming strict `0.70` safety with zero violations across all 18 pools.
   - **Visit/Unassessed telemetry**: Across all 6 targets, `root_unassessed_visits` equals `unassessed_evals` identically (`5,042` for `e6_val_cov` vs `37,536` `root_visits`, `11.8%` unassessed; `5,469` for `e6_val_vphys` vs `37,552` `root_visits`, `12.7%` unassessed; tree-wide `tree_node_unassessed_visits / total` is `10.1%` and `11.1%`). Compute cost is neutral to slightly faster on CPU (`1,203.7s` wall / `5,493s` CPU vs baseline `1,221.3s` wall / `6,122s` CPU).

### Verdict & Next-Step Recommendation

- **Verdict**: **`e6_val_vphys` FAILS Checkpoint 1.** Although `v_phys` decisively validates that displacement-discounted value feedback reduces wall-hugging (`-20.1 pp` vs `frozen_no_val`, `-14.6 pp` vs `e6_val_cov`), enabling standard PUCT value exploitation (`use_value_in_selection=true` at current `puct_exploration_weight=1.5` with no per-basin/per-source revisit damping) causes unacceptable L1 cluster collapse (`-35.7%`, 6/6 targets) and unique-sequence yield loss (`-16.3%` vs baseline, `-9.4%` vs `e6_val_cov`, plus `-5` Fill@100 on `2vzg`).
- **Do NOT promote `e6_val_vphys` to AF3 (Checkpoint 2) in its current form.** Keep `use_value_in_selection=false` as the default for now. If revisiting value-guided search later, pair `v_phys` with explicit anti-collapse exploration controls (e.g., higher `puct_exploration_weight` / deduplicated-novelty bonus / per-root visit cap) so wall-avoidance is achieved without sacrificing L1 basin diversity or unique-sequence yield.

## 7. Gate Assessment JSON

```json
{
  "zero_full_070_violations": true,
  "fill_100_preserved": false,
  "uniq_seq_ratio_vs_base": 0.8371,
  "uniq_seq_ratio_vs_cov": 0.9056,
  "yield_no_sacrifice": false,
  "L1_clusters_beats_both": false,
  "L2_global_clusters_beats_both": false,
  "L2_cap10_clusters_beats_both": false,
  "L1_cluster_gain_vs_best_other": -119,
  "L2_cap10_cluster_gain_vs_best_other": -5,
  "wall_drop_vs_base_pp": 20.06,
  "wall_drop_vs_cov_pp": 14.64,
  "wall_improved_vs_both": true,
  "wall_meaningful_vs_both_ge_2pp": true,
  "per_target_wins": {
    "L1_pool_clusters_gt_both": [],
    "L2_cap10_clusters_gt_both": [],
    "frac_near_050_lt_both": [
      "5gu4",
      "1czy",
      "6h7b",
      "4lzf",
      "5j3q"
    ],
    "L1_pool_clusters_lt_base": [
      "5gu4",
      "1czy",
      "6h7b",
      "4lzf",
      "5j3q",
      "2vzg"
    ]
  },
  "checkpoint1_strict_numeric_pass": false,
  "checkpoint1_substantive_pass": false
}
```
