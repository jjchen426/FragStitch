# Plan 01 — E1 Zero-GPU Cluster-Loss Funnel Audit (23-Target Linear Peptide Benchmark)

Generated: `2026-12-04 16:20:49Z` | Runtime: `4.51s` (CPU-only, 0 GPU compute)

## 1. Executive Summary & Attribution of the `31 vs 60` `L6-11` Hit-Cluster Gap

This audit decomposes the 23-target linear peptide benchmark (`12 L6-11 + 7 L12-15 + 4 L16-20`) across four exact funnel levels (`L1` full valid unique-sequence pool -> `L2a` historical Top-100 -> `L2b` diversity-aware / epitope-ranked Top-100 -> `L3` AF3 hits) using the exact receptor-frame greedy `< 2.5 A` N/CA/C/O backbone RMSD clustering defined in `fragment_stitch_v3/score/selection.py` and `20261201_direct_rfd4_linear_baseline/summarize.py`. Across all 23 targets, V3 Frozen and Direct RFD4 share an identical receptor coordinate frame (`max_abs_coord_diff = 0.000000e+00 A`), enabling exact unified-frame 3D basin overlap and hit-cluster partitioning.

### Quantitative Attribution for `L6-11` (`31` V3 Frozen vs `60` Direct RFD4 AF3 Hit Clusters)

1. **L1 Pool Capacity is NOT the bottleneck on `L6-11` (V3 wins 12/12 targets)**: V3 Frozen generates **671** distinct `<2.5 A` clusters (672 in discovery order; 16,073 unique sequences) versus Direct RFD4's **188** clusters (3,821 unique sequences) — a **3.57x cluster surplus** for V3.
2. **L1 -> L2a Selection Collapse is the PRIMARY driver (`671 -> 50` vs `188 -> 122`)**: Historical `S_BB_soft` global Top-100 discards **92.5%** of V3's `L6-11` pool clusters (`671 -> 50`, mean top-1 cluster share `60.0%`), whereas `direct_first100` retains **64.9%** (`188 -> 122`, mean top-1 cluster share `44.1%`). Because V3 only passes **50** clusters into AF3, V3's L2a selection alone algebraically caps V3 below Direct's 60 hit clusters. Extreme examples: `1czy` (`66 -> 1`, 100% in 1 cluster), `3emw` (`176 -> 3`), `1rxz` (`73 -> 2`), `5wfv` (`48 -> 2`), `4r5i` (`20 -> 2`).
3. **L2a -> L3 AF3 Cluster Survival favors V3 (`62.0%` vs `49.2%`)**: Once selected into Top-100, V3's clusters convert to AF3 hits at a **higher** rate (`31 / 50 = 62.0%`, total hits `714` vs Direct `622`, Hit@100 `59.5%` vs `51.8%`) than Direct RFD4 (`60 / 122 = 49.2%`). AF3 survival is NOT causing the `L6-11` cluster gap.
4. **3D Structural Basin Audit splits `L6-11` sharply into `L6-9` (pure selection loss) vs `L10-11` (selection loss + basin divergence)**:
   - **`L6-9` (8 targets: `5gu4, 4r5i, 1czy, 3emw, 1ywo, 2xcb, 3obq, 5wfv`; L3 hits `18 vs 30`)**: **`30/30` (100.0%)** of Direct's AF3 hit clusters ALREADY EXIST (`< 2.5 A`) in V3's L1 pool. `S_BB_soft` global drops half of them (`30 -> 15` in L2a). Adding `cluster_cap` (`m_t >= 10`) recovers **`26/30`** (`29/30` at `cap=5`, `27/30` under `quota_80_20`).
   - **`L10-11` (4 targets: `6e5x, 4m5s, 6h7b, 1rxz`; L3 hits `13 vs 30`)**: V3 still has a 1.56x L1 cluster surplus (`136 vs 87`) and severe selection collapse (`136 -> 23`, notably `1rxz: 73 -> 2` and `6e5x: 23 -> 5`), AND additionally **`17/30` (56.7%)** of Direct's `L10-11` hit basins lie `>= 2.5 A` outside V3's L1 pool (`6e5x: 6`, `1rxz: 6`, `6h7b: 4`, `4m5s: 1`). Conversely, V3 holds 113 untested stitched L1 clusters on `L10-11` (plus `5` `stitch_only` L3 hit clusters on `6e5x, 6h7b`) whose AF3 hit rate on unevaluated candidates remains **`unknown`** until E2 evaluates them.
5. **Why `S_BB_soft` collapses clusters (density term vs epitope coverage)**: Removing the backbone-density term `0.5 * pct(mean_log_backbone_G)` and ranking by `epitope_coverage` (`C5`, tie-broken by `Cbeta8`) globally immediately raises `L6-11` selected clusters from **`50 -> 126`** (`2.52x`) without any cluster cap. Applying dynamic `cluster_cap` (`m_t = max(10, ceil(100/C_L1)) >= 10`) raises `L6-11` selected clusters to **`177`** under `S_BB_soft` (`3.54x` vs L2a, `1.45x` vs Direct's 122) and **`220`** under `epitope_coverage` (`4.40x` vs L2a).
6. **`L12-15` and `L16-20` follow a different regime (Pool Starvation + Seam Strain + Basin Divergence)**: On `L12-15`, V3 L1 pool covers only `9/61` (14.8%) of Direct's hit basins, combining 10K budget starvation (`1f47: U=29`, `5v3r: U=28`, `2vzg: U=61`), selection collapse (`4lzf: 147->14`, `5j3q: 23->2`), and AF3 confidence collapse (`5j3q, 2vzg`). On `L16-20`, V3 L1 pool has only `19` clusters vs Direct `133` (`3plu: 0`, `6g5g: 5`, `5fml: 28` valid unique sequences) — pure long-chain construction starvation.

## 2. Provenance & Parity Verification

- **Stage 1 V3 Frozen Pool Provenance Note**: Authoritative Stage 1 V3 Frozen (`07_06_S0_base` in `wave_b_22_23_25_af3`, identical to `25_backbone_density_radius/rbb_1p5` and `26_production_sidechain_eligibility/ranking_stage1`) uses the combined `07_06` pool at `runs/rfdscreening/fragment_stitch_v2/trials/ablation/18_phase2_wave2_tight_factorial_10k/search/07_06/targets/<pdb>/pool.npz` (NOT the earlier `07`-only ablation `07_p1_c_full_1_4_clash_0p70_10k`, which lacked `06` maximal valid roots and has fewer logical records, e.g. `6,135` vs `8,241` on `5gu4`). All 12 Stage 1 targets verified 100% byte-identical `pool.npz == backbones.npz`, exact `cand_idx`/sequence match to `wave_b_primary.csv.gz`, and exact `p25 == p26` ranking parity.
- **Stage 2 V3 Frozen Pool**: `runs/rfdscreening/fragment_stitch_v2/trials/ablation/27_stage2_frozen_validation/` (`11` targets), 100% byte-identical `pool.npz == backbones.npz` and exact match to `results_plan27_stage2/wave_b_per_target.csv`.
- **Direct RFD4 Baseline**: `runs/rfdscreening/fragment_stitch/trials/20261201_direct_rfd4_linear_baseline/` (`23` targets, 1,000 attempts/target), exact match to `per_target_comparison.csv` on `n_unique_sequences`, `complete_entries`, `hit_count`, `high_count`, and `hit_clusters_2p5A` for both `direct_first100` and `direct_80_20`.
- **Unified Receptor Coordinate Frame**: Verified `max_abs_coord_diff = 0.000000e+00 A` across all receptor N/CA/C/O atoms on all 23 targets between V3 `neutral_receptor` and Direct `reference`.
- **Exact `epitope_coverage` Parity**: Verified `max |pool.epitope_coverage - feature_raw.C5| = 0.000e+00` across every representative of all 23 V3 targets, and applied the identical `C5` / `Cbeta8` definition symmetrically to Direct RFD4 valid unique-sequence backbones. Primary `epitope_coverage` ranking orders by `(-C5, -Cbeta8, discovery/gen_order, sequence)` (density-free; pure `(-C5, discovery_order, sequence)` also recorded as sensitivity).
- **Dynamic `cluster_cap` Definition (`m_t >= 10`)**: Primary rule sets `m_t = max(10, ceil(100 / C_L1))` (with `backfill=True`, matching `selection.py:allocate`). When `C_L1 >= 10`, `m_t = 10` (guaranteeing `>= 10` clusters and `top1_share <= 10%` when no backfill is needed); when `1 <= C_L1 < 10`, `m_t = ceil(100 / C_L1) > 10`. Sensitivities (`waterfill m_t >= 10` with zero backfill, fixed `cap = 5`, and `quota_80_20`) are also reported. All unevaluated candidates in `L2b` are explicitly marked **`unknown`** — zero hit-rate extrapolation is performed.

## 3. Bucket Aggregates: 4-Level Cluster Funnel (`V3 Frozen` vs `Direct RFD4`)

| Bucket (N) | Arm | L1 UniqSeq | L1 Clust | L1 Top1% | L1 Top3% | L2a Sel | L2a Clust | L2a Top1% | L2a/L1 Ret% | L3 Hits | L3 High | L3 HitClust | L3/L2a Surv% |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `L6-11` (12) | V3 Frozen | 16,073 | 671 | 25.7% | 48.5% | 1,200 | 50 | 60.0% | 7.5% | 714 | 446 | **31** | 62.0% |
| `L6-11` (12) | Direct RFD4 | 3,821 | 188 | 40.1% | 74.5% | 1,153 | 122 | 44.1% | 64.9% | 622 | 416 | **60** | 49.2% |
| `L6-9` (8) | V3 Frozen | 13,083 | 535 | 20.2% | 41.4% | 800 | 27 | 54.9% | 5.0% | 408 | 201 | **18** | 66.7% |
| `L6-9` (8) | Direct RFD4 | 2,057 | 101 | 41.0% | 74.7% | 753 | 79 | 44.8% | 78.2% | 330 | 193 | **30** | 38.0% |
| `L10-11` (4) | V3 Frozen | 2,990 | 136 | 36.7% | 62.6% | 400 | 23 | 70.2% | 16.9% | 306 | 245 | **13** | 56.5% |
| `L10-11` (4) | Direct RFD4 | 1,764 | 87 | 38.4% | 74.1% | 400 | 43 | 42.8% | 49.4% | 292 | 223 | **30** | 69.8% |
| `L12-15` (7) | V3 Frozen | 1,593 | 228 | 44.1% | 66.5% | 518 | 61 | 54.1% | 26.8% | 91 | 38 | **22** | 36.1% |
| `L12-15` (7) | Direct RFD4 | 5,194 | 175 | 32.0% | 65.7% | 700 | 99 | 32.0% | 56.6% | 404 | 280 | **61** | 61.6% |
| `L16-20` (4) | V3 Frozen | 226 | 19 | 47.7% | 84.8% | 133 | 17 | 53.3% | 89.5% | 82 | 80 | **6** | 35.3% |
| `L16-20` (4) | Direct RFD4 | 3,337 | 133 | 27.5% | 60.5% | 400 | 60 | 27.5% | 45.1% | 267 | 239 | **43** | 71.7% |
| `L<=15` (19) | V3 Frozen | 17,666 | 899 | 32.4% | 55.1% | 1,718 | 111 | 57.8% | 12.3% | 805 | 484 | **53** | 47.7% |
| `L<=15` (19) | Direct RFD4 | 9,015 | 363 | 37.1% | 71.3% | 1,853 | 221 | 39.6% | 60.9% | 1026 | 696 | **121** | 54.8% |
| `All 23` (23) | V3 Frozen | 17,892 | 918 | 34.5% | 59.2% | 1,851 | 128 | 57.2% | 13.9% | 887 | 564 | **59** | 46.1% |
| `All 23` (23) | Direct RFD4 | 12,352 | 496 | 35.4% | 69.4% | 2,253 | 281 | 37.5% | 56.7% | 1293 | 935 | **164** | 58.4% |

## 4. L2b Counterfactual Selection Policies & E2 New-AF3 Budget (`Unevaluated Outcomes = unknown`)

### 4.1 V3 Frozen L2b Policies (Bucket Totals)

| Bucket | Policy | L2b Sel | L2b Clust | Mean Top1% | Overlap w/ AF3 Top100 | **New AF3 Needed (E2)** | Uneval Outcome | Direct Hit Basins Covered (<2.5 A) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| `L6-11` | S_BB_soft + cluster_cap (dyn m_t>=10) | 1200 | **177** | 13.0% | 401 | **799** | `unknown` | 37/60 |
| `L6-11` | S_BB_soft + cluster_cap (waterfill m_t>=10) | 1200 | **177** | 11.1% | 378 | **822** | `unknown` | 37/60 |
| `L6-11` | S_BB_soft + cluster_cap (fixed cap=5) | 1200 | **299** | 11.6% | 302 | **898** | `unknown` | 42/60 |
| `L6-11` | S_BB_soft + quota_80_20 | 1200 | **266** | 52.3% | 984 | **216** | `unknown` | 40/60 |
| `L6-11` | epitope_coverage (C5,Cb8) global | 1200 | **126** | 45.2% | 302 | **898** | `unknown` | 28/60 |
| `L6-11` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 1200 | **220** | 13.4% | 213 | **987** | `unknown` | 37/60 |
| `L6-11` | epitope_coverage (C5-only) global [sens] | 1200 | **143** | 41.8% | 264 | **936** | `unknown` | 31/60 |
| `L6-11` | epitope_coverage (C5-only) + cluster_cap [sens] | 1200 | **222** | 13.4% | 202 | **998** | `unknown` | 37/60 |
| `L12-15` | S_BB_soft + cluster_cap (dyn m_t>=10) | 518 | **81** | 37.2% | 376 | **142** | `unknown` | 8/61 |
| `L12-15` | S_BB_soft + cluster_cap (waterfill m_t>=10) | 518 | **81** | 36.6% | 375 | **143** | `unknown` | 8/61 |
| `L12-15` | S_BB_soft + cluster_cap (fixed cap=5) | 518 | **117** | 39.4% | 359 | **159** | `unknown` | 9/61 |
| `L12-15` | S_BB_soft + quota_80_20 | 518 | **111** | 50.8% | 468 | **50** | `unknown` | 9/61 |
| `L12-15` | epitope_coverage (C5,Cb8) global | 518 | **92** | 45.2% | 348 | **170** | `unknown` | 5/61 |
| `L12-15` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 518 | **95** | 38.1% | 323 | **195** | `unknown` | 5/61 |
| `L12-15` | epitope_coverage (C5-only) global [sens] | 518 | **94** | 44.8% | 340 | **178** | `unknown` | 5/61 |
| `L12-15` | epitope_coverage (C5-only) + cluster_cap [sens] | 518 | **97** | 37.9% | 315 | **203** | `unknown` | 5/61 |
| `L16-20` | S_BB_soft + cluster_cap (dyn m_t>=10) | 133 | **19** | 50.7% | 114 | **19** | `unknown` | 1/43 |
| `L16-20` | S_BB_soft + cluster_cap (waterfill m_t>=10) | 133 | **19** | 44.0% | 101 | **32** | `unknown` | 1/43 |
| `L16-20` | S_BB_soft + cluster_cap (fixed cap=5) | 133 | **19** | 53.3% | 126 | **7** | `unknown` | 1/43 |
| `L16-20` | S_BB_soft + quota_80_20 | 133 | **19** | 53.3% | 131 | **2** | `unknown` | 1/43 |
| `L16-20` | epitope_coverage (C5,Cb8) global | 133 | **16** | 54.5% | 123 | **10** | `unknown` | 1/43 |
| `L16-20` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 133 | **18** | 52.9% | 105 | **28** | `unknown` | 1/43 |
| `L16-20` | epitope_coverage (C5-only) global [sens] | 133 | **17** | 53.0% | 119 | **14** | `unknown` | 1/43 |
| `L16-20` | epitope_coverage (C5-only) + cluster_cap [sens] | 133 | **19** | 51.7% | 105 | **28** | `unknown` | 1/43 |
| `L<=15` | S_BB_soft + cluster_cap (dyn m_t>=10) | 1718 | **258** | 21.9% | 777 | **941** | `unknown` | 45/121 |
| `L<=15` | S_BB_soft + cluster_cap (waterfill m_t>=10) | 1718 | **258** | 20.5% | 753 | **965** | `unknown` | 45/121 |
| `L<=15` | S_BB_soft + cluster_cap (fixed cap=5) | 1718 | **416** | 21.8% | 661 | **1057** | `unknown` | 51/121 |
| `L<=15` | S_BB_soft + quota_80_20 | 1718 | **377** | 51.8% | 1452 | **266** | `unknown` | 49/121 |
| `L<=15` | epitope_coverage (C5,Cb8) global | 1718 | **218** | 45.2% | 650 | **1068** | `unknown` | 33/121 |
| `L<=15` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 1718 | **315** | 22.5% | 536 | **1182** | `unknown` | 42/121 |
| `L<=15` | epitope_coverage (C5-only) global [sens] | 1718 | **237** | 42.9% | 604 | **1114** | `unknown` | 36/121 |
| `L<=15` | epitope_coverage (C5-only) + cluster_cap [sens] | 1718 | **319** | 22.4% | 517 | **1201** | `unknown` | 42/121 |
| `All 23` | S_BB_soft + cluster_cap (dyn m_t>=10) | 1851 | **277** | 25.8% | 891 | **960** | `unknown` | 46/164 |
| `All 23` | S_BB_soft + cluster_cap (waterfill m_t>=10) | 1851 | **277** | 23.7% | 854 | **997** | `unknown` | 46/164 |
| `All 23` | S_BB_soft + cluster_cap (fixed cap=5) | 1851 | **435** | 26.1% | 787 | **1064** | `unknown` | 52/164 |
| `All 23` | S_BB_soft + quota_80_20 | 1851 | **396** | 52.0% | 1583 | **268** | `unknown` | 50/164 |
| `All 23` | epitope_coverage (C5,Cb8) global | 1851 | **234** | 46.5% | 773 | **1078** | `unknown` | 34/164 |
| `All 23` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 1851 | **333** | 26.6% | 641 | **1210** | `unknown` | 43/164 |
| `All 23` | epitope_coverage (C5-only) global [sens] | 1851 | **254** | 44.3% | 723 | **1128** | `unknown` | 37/164 |
| `All 23` | epitope_coverage (C5-only) + cluster_cap [sens] | 1851 | **338** | 26.4% | 622 | **1229** | `unknown` | 43/164 |

### 4.2 Direct RFD4 L2b Policies (Bucket Totals)

| Bucket | Policy | L2b Sel | L2b Clust | Mean Top1% | Overlap w/ first100 | New AF3 vs first100 | New AF3 vs Direct Union | Uneval Outcome / Obs L3 |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `L6-11` | gen_order + cluster_cap (dyn m_t>=10) | 1153 | 159 | 25.3% | 842 | 311 | 274 | `unknown` |
| `L6-11` | direct_80_20 (already AF3-evaluated) | 1153 | 180 | 41.9% | 1095 | 58 | 0 | evaluated: 609 hits, 75 clusters |
| `L6-11` | epitope_coverage (C5,Cb8) global | 1153 | 82 | 46.9% | 583 | 570 | 561 | `unknown` |
| `L6-11` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 1153 | 151 | 25.1% | 594 | 559 | 520 | `unknown` |
| `L12-15` | gen_order + cluster_cap (dyn m_t>=10) | 700 | 125 | 17.1% | 509 | 191 | 165 | `unknown` |
| `L12-15` | direct_80_20 (already AF3-evaluated) | 700 | 164 | 28.4% | 635 | 65 | 0 | evaluated: 390 hits, 75 clusters |
| `L12-15` | epitope_coverage (C5,Cb8) global | 700 | 76 | 37.0% | 146 | 554 | 540 | `unknown` |
| `L12-15` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 700 | 118 | 18.0% | 201 | 499 | 469 | `unknown` |
| `L16-20` | gen_order + cluster_cap (dyn m_t>=10) | 400 | 73 | 16.5% | 298 | 102 | 89 | `unknown` |
| `L16-20` | direct_80_20 (already AF3-evaluated) | 400 | 105 | 25.0% | 355 | 45 | 0 | evaluated: 267 hits, 69 clusters |
| `L16-20` | epitope_coverage (C5,Cb8) global | 400 | 40 | 37.2% | 94 | 306 | 302 | `unknown` |
| `L16-20` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 400 | 64 | 14.2% | 89 | 311 | 293 | `unknown` |
| `L<=15` | gen_order + cluster_cap (dyn m_t>=10) | 1853 | 284 | 22.3% | 1351 | 502 | 439 | `unknown` |
| `L<=15` | direct_80_20 (already AF3-evaluated) | 1853 | 344 | 36.9% | 1730 | 123 | 0 | evaluated: 999 hits, 150 clusters |
| `L<=15` | epitope_coverage (C5,Cb8) global | 1853 | 158 | 43.3% | 729 | 1124 | 1101 | `unknown` |
| `L<=15` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 1853 | 269 | 22.5% | 795 | 1058 | 989 | `unknown` |
| `All 23` | gen_order + cluster_cap (dyn m_t>=10) | 2253 | 357 | 21.3% | 1649 | 604 | 528 | `unknown` |
| `All 23` | direct_80_20 (already AF3-evaluated) | 2253 | 449 | 34.8% | 2085 | 168 | 0 | evaluated: 1266 hits, 219 clusters |
| `All 23` | epitope_coverage (C5,Cb8) global | 2253 | 198 | 42.2% | 823 | 1430 | 1403 | `unknown` |
| `All 23` | epitope_coverage (C5,Cb8) + cluster_cap (dyn m_t>=10) | 2253 | 333 | 21.1% | 884 | 1369 | 1282 | `unknown` |

## 5. Unified Receptor-Frame L3 Hit-Cluster Partition & Cross-Pool Basin Coverage

Because greedy `< 2.5 A` clustering is order-aware, union clustering is reported in both `stitch_first` and `direct_first` orderings, alongside exact per-arm hit-cluster representative matching (`< 2.5 A` to any hit of the opposing arm) and cross-pool 3D coverage.

| Bucket | V3 L3 Clust | Dir L3 Clust | Union SF (Sh/St/Di) | Union DF (Sh/St/Di) | V3 Reps (Match/St-Only) | Dir Reps (Match/Di-Only) | Dir Hit Basins in V3 L1 | Dir Hit Basins Absent V3 L1 | Dir Hit Basins in V3 L2a | V3 Hit Basins in Dir L1 |
| :--- | ---: | ---: | :---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| `L6-11` | 31 | 60 | 21/10/41 | 21/12/39 | 21/10 | 21/39 | **43/60** | 17 | 25 | 26/31 |
| `L6-9` | 18 | 30 | 13/5/17 | 13/6/17 | 13/5 | 13/17 | **30/30** | 0 | 15 | 15/18 |
| `L10-11` | 13 | 30 | 8/5/24 | 8/6/22 | 8/5 | 8/22 | **13/30** | 17 | 10 | 11/13 |
| `L12-15` | 22 | 61 | 6/16/56 | 6/17/55 | 7/15 | 6/55 | **9/61** | 52 | 6 | 10/22 |
| `L16-20` | 6 | 43 | 2/4/42 | 1/5/42 | 2/4 | 1/42 | **1/43** | 42 | 1 | 2/6 |
| `L<=15` | 53 | 121 | 27/26/97 | 27/29/94 | 28/25 | 27/94 | **52/121** | 69 | 31 | 36/53 |
| `All 23` | 59 | 164 | 29/30/139 | 28/34/136 | 30/29 | 28/136 | **53/164** | 111 | 32 | 38/59 |

## 6. Per-Target Complete 4-Level Funnel Table (All 23 Targets)

### 6.1 Core Funnel (`L1 -> L2a -> L2b -> L3`) for V3 Frozen and Direct RFD4

| PDB | St | L | Bucket | V3 L1 U / C (T1%) | V3 L2a C (T1%) | V3 L2b SBB+Cap (m/C/New) | V3 L2b EpiGlob (C/New) | V3 L2b Epi+Cap (m/C/New) | V3 L3 H/Hi/C | Dir L1 U / C (T1%) | Dir L2a C (T1%) | Dir L3 H/Hi/C | Union SF Sh/St/Di | DirHit in V3 L1/L2a/Cap |
| :---: | :---: | ---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `5gu4` | S1 | 6 | `L6-11` | 945/59 (24%) | 4 (48%) | 10/17/69 | 13/77 | 10/22/85 | 51/20/3 | 91/4 (66%) | 4 (66%) | 35/7/3 | 2/1/1 | 3/2/3 (of 3) |
| `4r5i` | S2 | 6 | `L6-11` | 2401/20 (22%) | 2 (59%) | 10/11/80 | 4/100 | 10/15/98 | 32/22/2 | 552/5 (57%) | 4 (53%) | 74/61/4 | 2/0/2 | 4/2/4 (of 4) |
| `1czy` | S1 | 7 | `L6-11` | 2541/66 (17%) | 1 (100%) | 10/14/90 | 10/93 | 10/12/94 | 88/19/1 | 302/4 (69%) | 4 (82%) | 75/56/3 | 1/0/2 | 3/1/3 (of 3) |
| `3emw` | S2 | 7 | `L6-11` | 2229/176 (8%) | 3 (44%) | 10/15/70 | 19/71 | 10/26/78 | 2/0/1 | 380/32 (33%) | 19 (38%) | 10/1/2 | 1/0/2 | 2/1/2 (of 2) |
| `1ywo` | S1 | 8 | `L6-11` | 627/64 (13%) | 5 (28%) | 10/15/54 | 15/67 | 10/20/79 | 72/23/4 | 62/3 (40%) | 3 (40%) | 58/14/3 | 2/2/1 | 3/2/3 (of 3) |
| `2xcb` | S2 | 8 | `L6-11` | 1858/63 (16%) | 7 (42%) | 10/15/61 | 11/48 | 10/15/70 | 50/22/3 | 165/25 (18%) | 22 (17%) | 27/13/9 | 2/1/7 | 9/3/6 (of 9) |
| `3obq` | S1 | 9 | `L6-11` | 1110/39 (28%) | 3 (58%) | 10/13/75 | 6/96 | 10/17/86 | 92/92/2 | 254/12 (23%) | 9 (37%) | 41/41/2 | 2/0/0 | 2/2/2 (of 2) |
| `5wfv` | S2 | 9 | `L6-11` | 1372/48 (33%) | 2 (60%) | 10/15/80 | 12/85 | 10/20/95 | 21/3/2 | 251/16 (23%) | 14 (25%) | 10/0/4 | 1/1/2 | 4/2/3 (of 4) |
| `6e5x` | S1 | 10 | `L6-11` | 389/23 (30%) | 5 (70%) | 10/15/64 | 10/54 | 10/16/72 | 75/59/4 | 257/20 (23%) | 14 (30%) | 45/27/11 | 3/1/10 | 5/3/3 (of 11) |
| `4m5s` | S2 | 10 | `L6-11` | 1131/7 (50%) | 3 (84%) | 15/7/38 | 2/100 | 10/10/90 | 100/96/3 | 231/4 (38%) | 4 (39%) | 100/89/4 | 3/0/1 | 3/3/3 (of 4) |
| `6h7b` | S1 | 11 | `L6-11` | 261/33 (31%) | 13 (39%) | 10/19/38 | 19/37 | 10/22/47 | 33/5/4 | 563/18 (41%) | 7 (49%) | 71/37/7 | 0/4/7 | 3/2/3 (of 7) |
| `1rxz` | S2 | 11 | `L6-11` | 1209/73 (37%) | 2 (88%) | 10/21/80 | 5/70 | 10/25/93 | 98/85/2 | 713/45 (51%) | 18 (53%) | 76/70/8 | 2/0/6 | 2/2/2 (of 8) |
| `4lzf` | S1 | 12 | `L12-15` | 918/147 (10%) | 14 (28%) | 10/17/34 | 33/78 | 10/33/79 | 35/12/10 | 714/32 (29%) | 15 (40%) | 39/14/8 | 4/6/5 | 6/4/5 (of 8) |
| `5d94` | S2 | 12 | `L12-15` | 123/4 (67%) | 3 (69%) | 25/4/9 | 4/12 | 25/4/10 | 9/1/1 | 597/28 (24%) | 20 (17%) | 24/6/11 | 0/1/11 | 1/0/1 (of 11) |
| `1f47` | S1 | 13 | `L12-15` | 29/7 (34%) | 7 (34%) | 15/7/0 | 6/0 | 17/6/0 | 10/0/3 | 500/10 (45%) | 9 (46%) | 63/13/9 | 1/2/8 | 1/1/1 (of 9) |
| `5v3r` | S2 | 13 | `L12-15` | 28/5 (43%) | 5 (43%) | 20/5/0 | 5/0 | 20/5/0 | 17/13/2 | 800/7 (46%) | 4 (45%) | 100/100/4 | 1/1/3 | 1/1/1 (of 4) |
| `5j3q` | S1 | 14 | `L12-15` | 302/23 (51%) | 2 (96%) | 10/16/86 | 12/64 | 10/14/88 | 0/0/0 | 822/47 (18%) | 21 (20%) | 40/17/15 | 0/0/15 | 0/0/0 (of 15) |
| `5ei3` | S2 | 14 | `L12-15` | 132/37 (14%) | 25 (18%) | 10/27/13 | 27/16 | 10/28/18 | 20/12/6 | 918/39 (35%) | 21 (31%) | 41/37/6 | 0/6/6 | 0/0/0 (of 6) |
| `2vzg` | S1 | 15 | `L12-15` | 61/5 (90%) | 5 (90%) | 20/5/0 | 5/0 | 20/5/0 | 0/0/0 | 843/12 (28%) | 9 (25%) | 97/93/8 | 0/0/8 | 0/0/0 (of 8) |
| `3plu` | S1 | 18 | `L16-20` | 0/0 (0%) | 0 (0%) | -/0/0 | 0/0 | -/0/0 | 0/0/0 | 950/72 (15%) | 30 (16%) | 43/39/18 | 0/0/18 | 0/0/0 (of 18) |
| `6g5g` | S2 | 18 | `L16-20` | 5/3 (60%) | 3 (60%) | 34/3/0 | 3/0 | 34/3/0 | 1/0/1 | 779/14 (30%) | 7 (28%) | 84/62/7 | 0/1/7 | 0/0/0 (of 7) |
| `2cny` | S1 | 19 | `L16-20` | 193/7 (33%) | 5 (50%) | 15/7/19 | 5/10 | 15/7/28 | 81/80/5 | 677/9 (36%) | 6 (42%) | 87/87/5 | 2/3/4 | 1/1/1 (of 5) |
| `5fml` | S2 | 19 | `L16-20` | 28/9 (50%) | 9 (50%) | 12/9/0 | 8/0 | 13/8/0 | 0/0/0 | 931/38 (29%) | 17 (24%) | 53/51/13 | 0/0/13 | 0/0/0 (of 13) |

_Note: Every unevaluated candidate in L2b (`New` column) has AF3 outcome strictly recorded as `unknown` (no hit-rate extrapolation). Full numeric columns are saved in `e1_funnel_per_target.csv` and `e1_funnel_summary.json`._

