# Plan 02 — Checkpoint 1 CPU-Only Single-Variable Ablations (`E3a`, `E3b`, `E3c`)

## 1. Execution & Safety Summary

- Codebase: `fragment_stitch_v3` (`v3.1-stage1-hooks`, commit `ae59bb5`), pure CPU (`CUDA_VISIBLE_DEVICES=""`), `budget=10000`, `shards=8`, `max_workers=8`, `seed=42`.
- Strict `full_070` audit: **0 violations** across all 18 ablation runs and 12 baseline pools (verified both from stored `dual_audit` and direct backbone/receptor recomputation).
- Total ablation disk usage (after checkpoint cleanup): **75.28 MB**.

## 2. Arm `e3a_w3` (`closure_window=3`) vs Frozen Baseline (`closure_window=2`)

| Target | L | Role | Log (Base→W3) | UniqSeq (Base→W3) | Fill@100 | Clust2.5Å (Base→W3) | Near0.50 (Base→W3, Δ) | Med/P95 Disp Å (Base→W3) | GeomWall (Base→W3, Δ) | Wall/CPU s (W3) | Disk MB |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2vzg | 15 | high_wall_L12_15 | 249→249 | 61→56 | 61→56 | 5→7 | 99.6%→100.0% (+0.4 pp) | 0.500/0.500→0.500/0.500 | 99.6%→100.0% (+0.4 pp) | 228.7/1492 | 2.35 |
| 5j3q | 14 | high_wall_L12_15 | 406→470 | 302→338 | 100→100 | 21→23 | 68.5%→66.4% (-2.1 pp) | 0.500/0.500→0.500/0.500 | 54.4%→45.7% (-8.7 pp) | 197.4/1259 | 3.35 |
| 5ei3 | 14 | high_wall_L12_15 | 157→167 | 132→142 | 100→100 | 38→43 | 84.7%→80.2% (-4.5 pp) | 0.500/0.500→0.500/0.500 | 69.4%→59.3% (-10.1 pp) | 249.3/1722 | 2.88 |
| 5d94 | 12 | high_wall_L12_15 | 166→162 | 123→115 | 100→100 | 4→5 | 99.4%→99.4% (-0.0 pp) | 0.500/0.500→0.500/0.500 | 99.4%→100.0% (+0.6 pp) | 232.7/1231 | 2.91 |
| 4lzf | 12 | high_wall_L12_15 | 1212→1194 | 918→889 | 100→100 | 145→158 | 68.9%→70.4% (+1.5 pp) | 0.500/0.500→0.500/0.500 | 52.8%→52.7% (-0.1 pp) | 210.0/1489 | 4.51 |
| 5gu4 | 6 | low_wall_control | 8241→8242 | 945→946 | 100→100 | 61→61 | 3.3%→3.2% (-0.1 pp) | 0.000/0.422→0.000/0.418 | 3.8%→3.8% (-0.0 pp) | 110.0/419 | 14.07 |

## 3. Arm `e3b_meet` (`enable_meet=true`) vs Frozen Baseline (`enable_meet=false`)

| Target | L | Role | Log (Base→Meet) | UniqSeq (Base→Meet) | Fill@100 (Base→Meet) | Clust2.5Å (Base→Meet) | Near0.50 (Base→Meet) | Med/P95 Disp Å (Meet) | MeetAtt | Fwd/Bwd States | Wall/CPU s (Meet) | Disk MB |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3plu | 18 | starved_L16_20 | 0→0 | 0→0 | 0→0 | 0→0 | —→— | —/— | 819 | 1883/1390 | 137.4/931 | 1.62 |
| 6g5g | 18 | starved_L16_20 | 5→3 | 5→3 | 5→3 | 3→1 | 100.0%→100.0% | 0.500/0.500 | 504 | 2238/960 | 148.2/1018 | 2.84 |
| 5fml | 19 | starved_L16_20 | 28→42 | 28→42 | 28→42 | 9→12 | 100.0%→100.0% | 0.500/0.500 | 275 | 2957/1909 | 145.9/1000 | 3.10 |
| 1f47 | 13 | starved_L13 | 30→19 | 29→17 | 29→17 | 6→6 | 93.3%→94.7% | 0.500/0.500 | 0 | 3773/986 | 166.1/940 | 2.30 |
| 5v3r | 13 | starved_L13 | 35→14 | 28→11 | 28→11 | 4→4 | 68.6%→57.1% | 0.500/0.500 | 3 | 2341/2038 | 135.7/889 | 2.26 |
| 2cny | 19 | full_pool_control | 218→184 | 193→135 | 100→100 | 7→9 | 64.7%→54.3% | 0.500/0.500 | 413 | 3425/4831 | 352.8/1122 | 4.71 |

## 4. Arm `e3c_cap075` (`hard_source_cap_A=0.75, soft_source_scale_A=0.50`) vs Frozen Baseline (`cap=0.50`)

| Target | L | Role | Log (Base→0.75) | UniqSeq (Base→0.75) | Fill@100 | Clust2.5Å (Base→0.75) | Near0.50 (Base→0.75) | >0.505Å (0.75) | Near0.75 (0.75) | Med/P95 Disp Å (Base→0.75) | GeomWall (Base→0.75) | Wall/CPU s | Disk MB |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2vzg | 15 | high_wall_L12_15 | 249→31 | 61→21 | 61→21 | 5→7 | 99.6%→0.0% | 96.8% | 96.8% | 0.500/0.500→0.750/0.750 | 99.6%→96.8% | 157.5/900 | 1.99 |
| 5j3q | 14 | high_wall_L12_15 | 406→306 | 302→246 | 100→100 | 21→22 | 68.5%→1.6% | 67.6% | 36.6% | 0.500/0.500→0.636/0.750 | 54.4%→47.4% | 149.9/839 | 2.94 |
| 5ei3 | 14 | high_wall_L12_15 | 157→239 | 132→216 | 100→100 | 38→47 | 84.7%→0.8% | 93.7% | 81.6% | 0.500/0.500→0.750/0.750 | 69.4%→78.7% | 182.4/1086 | 3.00 |
| 5d94 | 12 | high_wall_L12_15 | 166→57 | 123→47 | 100→47 | 4→5 | 99.4%→0.0% | 100.0% | 82.5% | 0.500/0.500→0.750/0.750 | 99.4%→100.0% | 218.2/918 | 2.69 |
| 4lzf | 12 | high_wall_L12_15 | 1212→1039 | 918→827 | 100→100 | 145→178 | 68.9%→1.8% | 75.6% | 47.9% | 0.500/0.500→0.727/0.750 | 52.8%→58.1% | 151.2/1009 | 4.07 |
| 5gu4 | 6 | low_wall_control | 8241→8226 | 945→978 | 100→100 | 61→61 | 3.3%→0.3% | 4.3% | 2.3% | 0.000/0.422→0.000/0.477 | 3.8%→4.8% | 112.2/350 | 13.70 |

## 5. Seam Residual & Oxygen-Bottleneck Diagnostics (for `E4a` `oxygen_torsion` Decision)

| Arm | Target | Seams | GeomWall | d_CN≥W | α≥W | β≥W | ω≥W | τ_C≥W | τ_C-Only Wall (of Wall) | |τ_C-180| Med/P95° | Wall Argmax O | Wall O-Only (of Wall) | Seam-Left O≥W |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| baseline | 2vzg | 487 | 99.6% | 2.3% | 48.5% | 50.9% | 50.9% | 3.3% | 6.1% | 3.1/10.0 | 49.6% | 0.0% | 14.4% |
| baseline | 5j3q | 1460 | 54.4% | 1.4% | 4.1% | 4.9% | 13.6% | 4.6% | 6.6% | 4.7/33.7 | 29.5% | 7.6% | 13.1% |
| baseline | 5ei3 | 534 | 69.4% | 1.7% | 9.2% | 10.3% | 12.7% | 5.2% | 3.9% | 4.4/34.9 | 30.8% | 6.0% | 17.4% |
| baseline | 5d94 | 615 | 99.4% | 1.8% | 5.9% | 32.4% | 26.8% | 5.9% | 1.5% | 6.6/35.0 | 50.9% | 17.0% | 23.4% |
| baseline | 4lzf | 2948 | 52.8% | 1.3% | 6.2% | 12.9% | 15.9% | 5.3% | 4.9% | 5.4/35.0 | 41.1% | 7.8% | 19.2% |
| baseline | 5gu4 | 8241 | 3.8% | 1.6% | 1.0% | 1.2% | 1.0% | 0.2% | 0.3% | 2.5/15.4 | 24.4% | 3.7% | 1.2% |
| e3a_w3 | 2vzg | 514 | 100.0% | 0.8% | 43.4% | 48.1% | 48.6% | 3.1% | 5.6% | 3.1/27.0 | 46.6% | 0.0% | 12.8% |
| e3a_w3 | 5j3q | 1582 | 45.7% | 1.2% | 4.0% | 5.1% | 11.8% | 3.5% | 3.9% | 4.7/31.1 | 24.0% | 6.1% | 11.7% |
| e3a_w3 | 5ei3 | 551 | 59.3% | 1.1% | 7.1% | 9.8% | 11.6% | 4.7% | 1.8% | 3.9/32.5 | 25.4% | 6.7% | 16.5% |
| e3a_w3 | 5d94 | 595 | 100.0% | 1.0% | 4.5% | 28.4% | 26.9% | 3.4% | 1.7% | 5.9/31.7 | 47.8% | 16.1% | 25.2% |
| e3a_w3 | 4lzf | 2762 | 52.7% | 1.6% | 7.1% | 12.3% | 16.9% | 5.3% | 3.6% | 5.5/35.0 | 40.0% | 9.5% | 19.0% |
| e3a_w3 | 5gu4 | 8242 | 3.8% | 1.6% | 1.0% | 1.2% | 1.0% | 0.2% | 0.6% | 2.5/15.4 | 23.8% | 3.8% | 1.3% |
| e3c_cap075 | 2vzg | 58 | 96.8% | 1.7% | 0.0% | 50.0% | 53.4% | 0.0% | 0.0% | 3.1/16.3 | 50.0% | 0.0% | 10.3% |
| e3c_cap075 | 5j3q | 1032 | 47.4% | 1.0% | 3.4% | 4.3% | 11.8% | 3.5% | 5.3% | 4.6/30.0 | 27.7% | 8.9% | 5.4% |
| e3c_cap075 | 5ei3 | 791 | 78.7% | 2.0% | 11.0% | 12.8% | 20.5% | 9.4% | 2.0% | 4.7/35.0 | 35.4% | 9.2% | 14.7% |
| e3c_cap075 | 5d94 | 180 | 100.0% | 2.2% | 13.9% | 38.9% | 26.1% | 12.8% | 1.2% | 5.5/35.0 | 63.8% | 21.3% | 22.8% |
| e3c_cap075 | 4lzf | 2273 | 58.1% | 1.7% | 7.2% | 14.6% | 22.3% | 3.7% | 1.9% | 5.6/31.8 | 41.6% | 19.5% | 13.3% |
| e3c_cap075 | 5gu4 | 8226 | 4.8% | 1.4% | 1.1% | 2.0% | 1.9% | 0.2% | 0.3% | 2.5/15.6 | 23.6% | 4.7% | 0.4% |

## 6. Mechanistic Diagnosis & Plan 02 Checkpoint-1 Gate Verdicts

1. **`e3a_w3` (`closure_window=3`) — FAIL**
   - Yield on high-wall L12–15 (`2vzg`, `5j3q`, `5ei3`, `5d94`, `4lzf`) is preserved/slightly higher (`2,190 -> 2,242` logical, `1,536 -> 1,540` unique sequences, `213 -> 236` pool 2.5 Å clusters; fill@100 `461 -> 456` with `2vzg` `61 -> 56`), and low-wall control `5gu4` is invariant (`8,241 -> 8,242` logical, `3.3% -> 3.2%` near-0.50).
   - However, candidate-level `frac_near_050` drops by only **+0.93 pp** on average (`-4.5 pp` to `+1.5 pp`, median/P95 still `0.500/0.500 Å`), and seam `geom_near_wall_frac` drops by only **+3.59 pp** (only `5ei3` reaches `-10.1 pp`), both well short of the `>= 10 pp` gate.
   - *Mechanism*: `W=3` redistributes interior displacement across 6 movable residues (moved-residue median drops `0.21–0.48 Å -> 0.16–0.38 Å` and moved-residue near-0.50 drops `5–15 pp`), but the worst-case seam/atom per multi-seam L12–15 candidate still pins at `0.500 Å`, at `~15–55%` higher CPU cost.

2. **`e3b_meet` (`enable_meet=true`) — FAIL**
   - **0/3 starved L16–20 targets** (`3plu`: `0->0`, `6g5g`: `5->3`, `5fml`: `28->42`) and **0/2 starved L13 targets** (`1f47`: `29->17`, `5v3r`: `28->11`) recovered to `100` valid unique sequences (gate: `>= 2/3` L16–20 at 100). Control `2cny` also declined (`218->184` logical, `193->135` unique; fill remains `100`).
   - *Mechanism*: (a) `enable_meet` activates `_meet_override` / `can_prepend_linear`, collapsing `dp_unreachable` pruning by 2–4 orders of magnitude (`3plu`: `34,022 -> 21`, `5fml`: `64,490 -> 584`, `2cny`: `1,233,281 -> 60`) and splitting the 10k evaluation budget across forward/backward trees + unassessed seed publications; (b) `75.6%–86.4%` of `meet_attempts` (`3plu` `619/819`, `6g5g` `417/504`, `5fml` `234/275`, `2cny` `357/413`) immediately reject as `direct_distance_infeasible` because `EndpointIndex.partners` / `_meet_targets` screens on refined coordinates at `4*cap` without checking `source_backbone` feasibility (`2*cap`) or `trans_seam_screen`.

3. **`e3c_cap075` (`hard_source_cap_A=0.75, soft_source_scale_A=0.50`) — FAIL**
   - Candidates exhibit classic wall-chasing: mean `frac_above_050` is **`86.8%`**, mean `frac_near_075` (`>= 0.74 Å`) is **`69.1%`** (`2vzg` `96.8%`, `5d94` `82.5%`, `5ei3` `81.6%`), median/P95 displacement shifts straight from `0.500/0.500 Å` to `0.750/0.750 Å`, and seam geometry wall slightly worsens (`75.1% -> 76.2%`).
   - Rather than recovering yield, total yield **drops sharply** on 4/5 high-wall targets (`2,190 -> 1,672` logical `-23.7%`, `1,536 -> 1,357` unique `-11.7%`, fill@100 `461 -> 368`; `2vzg` collapses `249 -> 31`, `5d94` collapses `166 -> 57` and loses full-100 fill). Pool clusters rise `213 -> 259` mainly on `4lzf`/`5ei3`, while selected top-100 clusters drop on `5ei3` (`25 -> 17`) and `4lzf` (`14 -> 11`).
   - *Mechanism*: Raising `hard_source_cap_A` expands `effective_cap` in proposal retrieval and DP reachability, collapsing `dp_unreachable` pruning (`2vzg` `19,161 -> 501`, `5d94` `31,838 -> 72`), doubling `changed_peptide_conformation` rejections, and increasing `source_displacement_cap` failures (`2vzg` `6,562 -> 7,542`, `5d94` `3,560 -> 4,354`) under the fixed 10k budget.

4. **`E4a` (`oxygen_torsion`) Recommendation — NOT WARRANTED (SKIP)**
   - On the high-wall L12–15 baseline, `tau_C >= 34.5°` occurs on only **`4.9%`** of seams, and `tau_C` is the **sole** geometry-wall axis on only **`1.5%`** of seams (**`4.6%`** of wall seams; `1.1%` / `3.3%` under `W=3`). Over `93%–98%` of dominant seam-wall violations are main-chain `{omega, theta_N, theta_C}`, which carbonyl `O` torsion cannot relieve.
   - Similarly, on displacement-wall candidates, `O` is the **sole** atom at the `0.50 Å` wall (`max(N,CA,C) < 0.49 Å`) on only **`6.5%`** of candidates (**`7.7%`** of wall candidates; `0.0%` on `2vzg`, `6.0%–7.8%` on `5ei3`/`5j3q`/`4lzf`). Over `92%` of wall candidates already pin `{N, CA, C}`. Thus `E4a` is not warranted.

## 7. Gate Verdicts (Summary JSON Mirror)

```json
{
  "all_full_070_clean": true,
  "e3a_w3": {
    "high_wall_targets": [
      "2vzg",
      "5j3q",
      "5ei3",
      "5d94",
      "4lzf"
    ],
    "mean_disp_near050_drop_pp": 0.93,
    "per_target_disp_near050_drop_pp": {
      "2vzg": -0.4,
      "5j3q": 2.09,
      "5ei3": 4.47,
      "5d94": 0.01,
      "4lzf": -1.54
    },
    "mean_geom_near_wall_drop_pp": 3.59,
    "per_target_geom_near_wall_drop_pp": {
      "2vzg": -0.4,
      "5j3q": 8.69,
      "5ei3": 10.15,
      "5d94": -0.6,
      "4lzf": 0.13
    },
    "logical_candidates_sum": {
      "baseline": 2190,
      "e3a_w3": 2242
    },
    "valid_unique_sequences_sum": {
      "baseline": 1536,
      "e3a_w3": 1540
    },
    "fill_100_sum": {
      "baseline": 461,
      "e3a_w3": 456
    },
    "clusters_2p5A_sum": {
      "baseline": 213,
      "e3a_w3": 236
    },
    "gate_pass_disp_wall": false,
    "gate_pass_geom_wall": false
  },
  "e3b_meet": {
    "starved_L16_20_targets": [
      "3plu",
      "6g5g",
      "5fml"
    ],
    "starved_L16_20_recovered_to_100": 0,
    "starved_L13_targets": [
      "1f47",
      "5v3r"
    ],
    "starved_L13_recovered_to_100": 0,
    "gate_pass": false,
    "per_target_fill": {
      "3plu": {
        "baseline_uniq": 0,
        "e3b_meet_uniq": 0,
        "baseline_log": 0,
        "e3b_meet_log": 0,
        "meet_attempts": 819
      },
      "6g5g": {
        "baseline_uniq": 5,
        "e3b_meet_uniq": 3,
        "baseline_log": 5,
        "e3b_meet_log": 3,
        "meet_attempts": 504
      },
      "5fml": {
        "baseline_uniq": 28,
        "e3b_meet_uniq": 42,
        "baseline_log": 28,
        "e3b_meet_log": 42,
        "meet_attempts": 275
      },
      "1f47": {
        "baseline_uniq": 29,
        "e3b_meet_uniq": 17,
        "baseline_log": 30,
        "e3b_meet_log": 19,
        "meet_attempts": 0
      },
      "5v3r": {
        "baseline_uniq": 28,
        "e3b_meet_uniq": 11,
        "baseline_log": 35,
        "e3b_meet_log": 14,
        "meet_attempts": 3
      },
      "2cny": {
        "baseline_uniq": 193,
        "e3b_meet_uniq": 135,
        "baseline_log": 218,
        "e3b_meet_log": 184,
        "meet_attempts": 413
      }
    }
  },
  "e3c_cap075": {
    "high_wall_targets": [
      "2vzg",
      "5j3q",
      "5ei3",
      "5d94",
      "4lzf"
    ],
    "logical_candidates_sum": {
      "baseline": 2190,
      "e3c_cap075": 1672
    },
    "valid_unique_sequences_sum": {
      "baseline": 1536,
      "e3c_cap075": 1357
    },
    "clusters_2p5A_sum": {
      "baseline": 213,
      "e3c_cap075": 259
    },
    "mean_frac_above_050": 0.8676,
    "mean_frac_near_075": 0.6907,
    "per_target_clusters": {
      "2vzg": {
        "baseline": 5,
        "e3c_cap075": 7
      },
      "5j3q": {
        "baseline": 21,
        "e3c_cap075": 22
      },
      "5ei3": {
        "baseline": 38,
        "e3c_cap075": 47
      },
      "5d94": {
        "baseline": 4,
        "e3c_cap075": 5
      },
      "4lzf": {
        "baseline": 145,
        "e3c_cap075": 178
      }
    }
  },
  "e4a_oxygen_torsion_diagnostics": {
    "baseline": {
      "mean_geom_near_wall_frac": 0.7513230271861966,
      "mean_tau_c_only_wall_frac_of_seams": 0.014584558678395951,
      "mean_tau_c_only_wall_frac_of_wall_seams": 0.04608222605198385,
      "mean_tau_c_dev_ge_34p5_frac": 0.04852657894417832,
      "mean_tau_c_dev_ge_15_frac": 0.17995807184721183,
      "mean_tau_c_dev_p95_deg": 29.716991059204663,
      "mean_omega_dev_ge_29p5_frac": 0.23998536384631602,
      "mean_wall_O_only_frac_of_cands": 0.06499692275505153,
      "mean_wall_O_only_frac_of_wall_cands": 0.07664624507187771,
      "mean_wall_atom_O_argmax_frac": 0.4038143599217746,
      "mean_seam_left_O_wall_frac": 0.17490361770653257
    },
    "e3a_w3": {
      "mean_geom_near_wall_frac": 0.7154123699569748,
      "mean_tau_c_only_wall_frac_of_seams": 0.010981571410895171,
      "mean_tau_c_only_wall_frac_of_wall_seams": 0.033240998191479666,
      "mean_tau_c_dev_ge_34p5_frac": 0.0399110295864198,
      "mean_tau_c_dev_ge_15_frac": 0.17163055566824684,
      "mean_tau_c_dev_p95_deg": 31.445815778154277,
      "mean_omega_dev_ge_29p5_frac": 0.23167289203531868,
      "mean_wall_O_only_frac_of_cands": 0.06436264993722515,
      "mean_wall_O_only_frac_of_wall_cands": 0.07693542991982938,
      "mean_wall_atom_O_argmax_frac": 0.36755293155836777,
      "mean_seam_left_O_wall_frac": 0.1704635904113861
    },
    "e3c_cap075": {
      "mean_geom_near_wall_frac": 0.7619074446975558,
      "mean_tau_c_only_wall_frac_of_seams": 0.005263382397254919,
      "mean_tau_c_only_wall_frac_of_wall_seams": 0.020671918541318335,
      "mean_tau_c_dev_ge_34p5_frac": 0.058721895296077374,
      "mean_tau_c_dev_ge_15_frac": 0.1801838615670201,
      "mean_tau_c_dev_p95_deg": 29.60413634723046,
      "mean_omega_dev_ge_29p5_frac": 0.26824565118260163,
      "mean_wall_O_only_frac_of_cands": 0.07535822832444727,
      "mean_wall_O_only_frac_of_wall_cands": 0.11782769610121571,
      "mean_wall_atom_O_argmax_frac": 0.4369184782149406,
      "mean_seam_left_O_wall_frac": 0.13308868668350438
    }
  }
}
```
