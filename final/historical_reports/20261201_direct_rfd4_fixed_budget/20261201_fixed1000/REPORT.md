# Full-length linear RFD4 direct generation versus fragment stitching

The primary contrast is direct_first100 minus P1_trans; contrasts involving direct_80_20 or P1_trans_global are allocation sensitivities. The fixed cohort has 12 Stage-1 and 11 Stage-2 targets. Every arm allocates 100 AF3 slots per target, including empty or underfilled targets and 3plu. Evaluated-sequence fractions use completed entries and are NA when none exist.

## Summary

| group | arm | n_targets | evaluated_entries | hit_count | high_count | macro_hit_at_k | macro_high_at_k | macro_hit_fraction_evaluated | hit_clusters_total |
|---|---|---|---|---|---|---|---|---|---|
| all23 | direct_first100 | 23 | 2253 | 1293 | 935 | 0.562174 | 0.406522 | 0.579135 | 164 |
| all23 | direct_80_20 | 23 | 2253 | 1266 | 907 | 0.550435 | 0.394348 | 0.567396 | 219 |
| all23 | P1_trans | 23 | 2106 | 834 | 593 | 0.362609 | 0.257826 | 0.3791 | 100 |
| all23 | P1_trans_global | 23 | 2106 | 924 | 661 | 0.401739 | 0.287391 | 0.420009 | 58 |
| stage1 | direct_first100 | 12 | 1153 | 694 | 445 | 0.578333 | 0.370833 | 0.610842 | 92 |
| stage1 | direct_80_20 | 12 | 1153 | 687 | 443 | 0.5725 | 0.369167 | 0.605008 | 121 |
| stage1 | P1_trans | 12 | 1100 | 471 | 308 | 0.3925 | 0.256667 | 0.428182 | 58 |
| stage1 | P1_trans_global | 12 | 1100 | 532 | 346 | 0.443333 | 0.288333 | 0.483636 | 32 |
| stage2 | direct_first100 | 11 | 1100 | 599 | 490 | 0.544545 | 0.445455 | 0.544545 | 72 |
| stage2 | direct_80_20 | 11 | 1100 | 579 | 464 | 0.526364 | 0.421818 | 0.526364 | 98 |
| stage2 | P1_trans | 11 | 1006 | 363 | 285 | 0.33 | 0.259091 | 0.330019 | 42 |
| stage2 | P1_trans_global | 11 | 1006 | 392 | 315 | 0.356364 | 0.286364 | 0.356382 | 26 |
| L6-8 | direct_first100 | 6 | 553 | 279 | 152 | 0.465 | 0.253333 | 0.530017 | 24 |
| L6-8 | direct_80_20 | 6 | 553 | 281 | 153 | 0.468333 | 0.255 | 0.53335 | 27 |
| L6-8 | P1_trans | 6 | 600 | 264 | 98 | 0.44 | 0.163333 | 0.44 | 37 |
| L6-8 | P1_trans_global | 6 | 600 | 307 | 116 | 0.511667 | 0.193333 | 0.511667 | 17 |
| L9-12 | direct_first100 | 8 | 800 | 406 | 284 | 0.5075 | 0.355 | 0.5075 | 55 |
| L9-12 | direct_80_20 | 8 | 800 | 389 | 273 | 0.48625 | 0.34125 | 0.48625 | 71 |
| L9-12 | P1_trans | 8 | 800 | 382 | 333 | 0.4775 | 0.41625 | 0.4775 | 39 |
| L9-12 | P1_trans_global | 8 | 800 | 429 | 382 | 0.53625 | 0.4775 | 0.53625 | 23 |
| L13-19 | direct_first100 | 9 | 900 | 608 | 499 | 0.675556 | 0.554444 | 0.675556 | 85 |
| L13-19 | direct_80_20 | 9 | 900 | 596 | 481 | 0.662222 | 0.534444 | 0.662222 | 121 |
| L13-19 | P1_trans | 9 | 706 | 188 | 162 | 0.208889 | 0.18 | 0.235026 | 24 |
| L13-19 | P1_trans_global | 9 | 706 | 188 | 163 | 0.208889 | 0.181111 | 0.235026 | 18 |
| posthoc_6g5g | direct_first100 | 1 | 100 | 84 | 62 | 0.84 | 0.62 | 0.84 | 7 |
| posthoc_6g5g | direct_80_20 | 1 | 100 | 83 | 58 | 0.83 | 0.58 | 0.83 | 13 |
| posthoc_6g5g | P1_trans | 1 | 8 | 0 | 0 | 0 | 0 | 0 | 0 |
| posthoc_6g5g | P1_trans_global | 1 | 8 | 0 | 0 | 0 | 0 | 0 | 0 |
| posthoc_3plu | direct_first100 | 1 | 100 | 43 | 39 | 0.43 | 0.39 | 0.43 | 18 |
| posthoc_3plu | direct_80_20 | 1 | 100 | 48 | 43 | 0.48 | 0.43 | 0.48 | 28 |
| posthoc_3plu | P1_trans | 1 | 0 | 0 | 0 | 0 | 0 | NA | 0 |
| posthoc_3plu | P1_trans_global | 1 | 0 | 0 | 0 | 0 | 0 | NA | 0 |
| posthoc_5d94 | direct_first100 | 1 | 100 | 24 | 6 | 0.24 | 0.06 | 0.24 | 11 |
| posthoc_5d94 | direct_80_20 | 1 | 100 | 25 | 6 | 0.25 | 0.06 | 0.25 | 12 |
| posthoc_5d94 | P1_trans | 1 | 100 | 21 | 4 | 0.21 | 0.04 | 0.21 | 3 |
| posthoc_5d94 | P1_trans_global | 1 | 100 | 20 | 3 | 0.2 | 0.03 | 0.2 | 2 |

## Paired statistics

Targets receive equal weight. Tests use exact two-sided target-block sign flips and 10,000 paired bootstrap draws, seed 42. The combined sensitivity resamples 22 homologous groups across 23 targets; 3plu and 5d94 share a group. Evaluated-sequence contrasts retain targets evaluated in both arms. P-values are unadjusted across endpoints and subgroups; sensitivity comparisons are exploratory.

| group | contrast | endpoint | n_targets | mean_difference | ci95_lower | ci95_upper | two_sided_sign_flip_p |
|---|---|---|---|---|---|---|---|
| all23 | direct_first100-P1_trans | hit_at_k | 23 | 0.199565 | 0.06 | 0.344783 | 0.0126991 |
| all23 | direct_first100-P1_trans | high_at_k | 23 | 0.148696 | 0.0217391 | 0.283913 | 0.0382576 |
| all23 | direct_first100-P1_trans | hit_clusters_2p5A | 23 | 2.78261 | 0.608696 | 5.13043 | 0.0278893 |
| all23 | direct_80_20-P1_trans | hit_at_k | 23 | 0.187826 | 0.0482609 | 0.333043 | 0.0182791 |
| all23 | direct_80_20-P1_trans | high_at_k | 23 | 0.136522 | 0.0104348 | 0.27087 | 0.0542355 |
| all23 | direct_80_20-P1_trans | hit_clusters_2p5A | 23 | 5.17391 | 2.26087 | 8.47826 | 0.00183105 |
| all23 | direct_first100-P1_trans_global | hit_at_k | 23 | 0.160435 | 0.00173913 | 0.319576 | 0.0661352 |
| all23 | direct_first100-P1_trans_global | high_at_k | 23 | 0.11913 | -0.0230435 | 0.265652 | 0.126615 |
| all23 | direct_first100-P1_trans_global | hit_clusters_2p5A | 23 | 4.6087 | 2.69565 | 6.69565 | 6.48499e-05 |
| all23 | direct_80_20-P1_trans_global | hit_at_k | 23 | 0.148696 | -0.01 | 0.307837 | 0.0876079 |
| all23 | direct_80_20-P1_trans_global | high_at_k | 23 | 0.106957 | -0.0334783 | 0.253043 | 0.167073 |
| all23 | direct_80_20-P1_trans_global | hit_clusters_2p5A | 23 | 7 | 4.30435 | 10.087 | 9.53674e-06 |
| stage1 | direct_first100-P1_trans | hit_at_k | 12 | 0.185833 | -0.0383333 | 0.410833 | 0.144531 |
| stage1 | direct_first100-P1_trans | high_at_k | 12 | 0.114167 | -0.0858333 | 0.3225 | 0.34082 |
| stage1 | direct_first100-P1_trans | hit_clusters_2p5A | 12 | 2.83333 | -0.666667 | 6.75 | 0.20752 |
| stage1 | direct_80_20-P1_trans | hit_at_k | 12 | 0.18 | -0.0433333 | 0.404167 | 0.15332 |
| stage1 | direct_80_20-P1_trans | high_at_k | 12 | 0.1125 | -0.085 | 0.319167 | 0.339844 |
| stage1 | direct_80_20-P1_trans | hit_clusters_2p5A | 12 | 5.25 | 0.666667 | 10.5833 | 0.0625 |
| stage1 | direct_first100-P1_trans_global | hit_at_k | 12 | 0.135 | -0.124188 | 0.39 | 0.34375 |
| stage1 | direct_first100-P1_trans_global | high_at_k | 12 | 0.0825 | -0.146667 | 0.31 | 0.524902 |
| stage1 | direct_first100-P1_trans_global | hit_clusters_2p5A | 12 | 5 | 1.91667 | 8.41667 | 0.0107422 |
| stage1 | direct_80_20-P1_trans_global | hit_at_k | 12 | 0.129167 | -0.129167 | 0.382521 | 0.361328 |
| stage1 | direct_80_20-P1_trans_global | high_at_k | 12 | 0.0808333 | -0.145833 | 0.3075 | 0.529785 |
| stage1 | direct_80_20-P1_trans_global | hit_clusters_2p5A | 12 | 7.41667 | 3.25 | 12.25 | 0.00585938 |
| stage2 | direct_first100-P1_trans | hit_at_k | 11 | 0.214545 | 0.0527273 | 0.391818 | 0.0361328 |
| stage2 | direct_first100-P1_trans | high_at_k | 11 | 0.186364 | 0.0436364 | 0.341818 | 0.0507812 |
| stage2 | direct_first100-P1_trans | hit_clusters_2p5A | 11 | 2.72727 | 0.363636 | 5.36364 | 0.0859375 |
| stage2 | direct_80_20-P1_trans | hit_at_k | 11 | 0.196364 | 0.0345455 | 0.376364 | 0.0556641 |
| stage2 | direct_80_20-P1_trans | high_at_k | 11 | 0.162727 | 0.01725 | 0.317273 | 0.0820312 |
| stage2 | direct_80_20-P1_trans | hit_clusters_2p5A | 11 | 5.09091 | 1.72727 | 9.09091 | 0.0117188 |
| stage2 | direct_first100-P1_trans_global | hit_at_k | 11 | 0.188182 | 0.0172727 | 0.375455 | 0.0761719 |
| stage2 | direct_first100-P1_trans_global | high_at_k | 11 | 0.159091 | 0.00181818 | 0.324568 | 0.103516 |
| stage2 | direct_first100-P1_trans_global | hit_clusters_2p5A | 11 | 4.18182 | 2 | 6.54545 | 0.0078125 |
| stage2 | direct_80_20-P1_trans_global | hit_at_k | 11 | 0.17 | -0.00636364 | 0.360909 | 0.113281 |
| stage2 | direct_80_20-P1_trans_global | high_at_k | 11 | 0.135455 | -0.0263636 | 0.300909 | 0.15625 |
| stage2 | direct_80_20-P1_trans_global | hit_clusters_2p5A | 11 | 6.54545 | 3.27273 | 10.2727 | 0.00195312 |

## Per-target results

| split | pdb | arm | target_length | complete_entries | unfilled_slots | hit_count | high_count | hit_clusters_2p5A |
|---|---|---|---|---|---|---|---|---|
| stage1 | 5gu4 | direct_first100 | 6 | 91 | 9 | 35 | 7 | 3 |
| stage1 | 5gu4 | direct_80_20 | 6 | 91 | 9 | 35 | 7 | 3 |
| stage1 | 5gu4 | P1_trans | 6 | 100 | 0 | 59 | 26 | 5 |
| stage1 | 5gu4 | P1_trans_global | 6 | 100 | 0 | 71 | 30 | 4 |
| stage1 | 1czy | direct_first100 | 7 | 100 | 0 | 75 | 56 | 3 |
| stage1 | 1czy | direct_80_20 | 7 | 100 | 0 | 75 | 56 | 3 |
| stage1 | 1czy | P1_trans | 7 | 100 | 0 | 61 | 15 | 8 |
| stage1 | 1czy | P1_trans_global | 7 | 100 | 0 | 70 | 16 | 2 |
| stage1 | 1ywo | direct_first100 | 8 | 62 | 38 | 58 | 14 | 3 |
| stage1 | 1ywo | direct_80_20 | 8 | 62 | 38 | 58 | 14 | 3 |
| stage1 | 1ywo | P1_trans | 8 | 100 | 0 | 67 | 21 | 6 |
| stage1 | 1ywo | P1_trans_global | 8 | 100 | 0 | 79 | 24 | 3 |
| stage1 | 3obq | direct_first100 | 9 | 100 | 0 | 41 | 41 | 2 |
| stage1 | 3obq | direct_80_20 | 9 | 100 | 0 | 42 | 42 | 3 |
| stage1 | 3obq | P1_trans | 9 | 100 | 0 | 80 | 80 | 3 |
| stage1 | 3obq | P1_trans_global | 9 | 100 | 0 | 100 | 100 | 3 |
| stage1 | 6e5x | direct_first100 | 10 | 100 | 0 | 45 | 27 | 11 |
| stage1 | 6e5x | direct_80_20 | 10 | 100 | 0 | 43 | 28 | 13 |
| stage1 | 6e5x | P1_trans | 10 | 100 | 0 | 78 | 73 | 8 |
| stage1 | 6e5x | P1_trans_global | 10 | 100 | 0 | 88 | 83 | 3 |
| stage1 | 6h7b | direct_first100 | 11 | 100 | 0 | 71 | 37 | 7 |
| stage1 | 6h7b | direct_80_20 | 11 | 100 | 0 | 68 | 37 | 12 |
| stage1 | 6h7b | P1_trans | 11 | 100 | 0 | 18 | 4 | 9 |
| stage1 | 6h7b | P1_trans_global | 11 | 100 | 0 | 17 | 3 | 6 |
| stage1 | 4lzf | direct_first100 | 12 | 100 | 0 | 39 | 14 | 8 |
| stage1 | 4lzf | direct_80_20 | 12 | 100 | 0 | 36 | 13 | 11 |
| stage1 | 4lzf | P1_trans | 12 | 100 | 0 | 8 | 2 | 5 |
| stage1 | 4lzf | P1_trans_global | 12 | 100 | 0 | 9 | 2 | 4 |
| stage1 | 1f47 | direct_first100 | 13 | 100 | 0 | 63 | 13 | 9 |
| stage1 | 1f47 | direct_80_20 | 13 | 100 | 0 | 62 | 13 | 9 |
| stage1 | 1f47 | P1_trans | 13 | 100 | 0 | 10 | 0 | 5 |
| stage1 | 1f47 | P1_trans_global | 13 | 100 | 0 | 9 | 0 | 4 |
| stage1 | 5j3q | direct_first100 | 14 | 100 | 0 | 40 | 17 | 15 |
| stage1 | 5j3q | direct_80_20 | 14 | 100 | 0 | 38 | 14 | 19 |
| stage1 | 5j3q | P1_trans | 14 | 100 | 0 | 3 | 0 | 3 |
| stage1 | 5j3q | P1_trans_global | 14 | 100 | 0 | 1 | 0 | 1 |
| stage1 | 2vzg | direct_first100 | 15 | 100 | 0 | 97 | 93 | 8 |
| stage1 | 2vzg | direct_80_20 | 15 | 100 | 0 | 96 | 91 | 10 |
| stage1 | 2vzg | P1_trans | 15 | 100 | 0 | 0 | 0 | 0 |
| stage1 | 2vzg | P1_trans_global | 15 | 100 | 0 | 0 | 0 | 0 |
| stage1 | 3plu | direct_first100 | 18 | 100 | 0 | 43 | 39 | 18 |
| stage1 | 3plu | direct_80_20 | 18 | 100 | 0 | 48 | 43 | 28 |
| stage1 | 3plu | P1_trans | 18 | 0 | 100 | 0 | 0 | 0 |
| stage1 | 3plu | P1_trans_global | 18 | 0 | 100 | 0 | 0 | 0 |
| stage1 | 2cny | direct_first100 | 19 | 100 | 0 | 87 | 87 | 5 |
| stage1 | 2cny | direct_80_20 | 19 | 100 | 0 | 86 | 85 | 7 |
| stage1 | 2cny | P1_trans | 19 | 100 | 0 | 87 | 87 | 6 |
| stage1 | 2cny | P1_trans_global | 19 | 100 | 0 | 88 | 88 | 2 |
| stage2 | 4r5i | direct_first100 | 6 | 100 | 0 | 74 | 61 | 4 |
| stage2 | 4r5i | direct_80_20 | 6 | 100 | 0 | 74 | 61 | 5 |
| stage2 | 4r5i | P1_trans | 6 | 100 | 0 | 28 | 16 | 6 |
| stage2 | 4r5i | P1_trans_global | 6 | 100 | 0 | 35 | 23 | 2 |
| stage2 | 3emw | direct_first100 | 7 | 100 | 0 | 10 | 1 | 2 |
| stage2 | 3emw | direct_80_20 | 7 | 100 | 0 | 10 | 1 | 2 |
| stage2 | 3emw | P1_trans | 7 | 100 | 0 | 2 | 0 | 1 |
| stage2 | 3emw | P1_trans_global | 7 | 100 | 0 | 2 | 0 | 1 |
| stage2 | 2xcb | direct_first100 | 8 | 100 | 0 | 27 | 13 | 9 |
| stage2 | 2xcb | direct_80_20 | 8 | 100 | 0 | 29 | 14 | 11 |
| stage2 | 2xcb | P1_trans | 8 | 100 | 0 | 47 | 20 | 11 |
| stage2 | 2xcb | P1_trans_global | 8 | 100 | 0 | 50 | 23 | 5 |
| stage2 | 5wfv | direct_first100 | 9 | 100 | 0 | 10 | 0 | 4 |
| stage2 | 5wfv | direct_80_20 | 9 | 100 | 0 | 10 | 0 | 4 |
| stage2 | 5wfv | P1_trans | 9 | 100 | 0 | 2 | 0 | 2 |
| stage2 | 5wfv | P1_trans_global | 9 | 100 | 0 | 0 | 0 | 0 |
| stage2 | 4m5s | direct_first100 | 10 | 100 | 0 | 100 | 89 | 4 |
| stage2 | 4m5s | direct_80_20 | 10 | 100 | 0 | 100 | 89 | 4 |
| stage2 | 4m5s | P1_trans | 10 | 100 | 0 | 91 | 89 | 4 |
| stage2 | 4m5s | P1_trans_global | 10 | 100 | 0 | 96 | 94 | 4 |
| stage2 | 1rxz | direct_first100 | 11 | 100 | 0 | 76 | 70 | 8 |
| stage2 | 1rxz | direct_80_20 | 11 | 100 | 0 | 65 | 58 | 12 |
| stage2 | 1rxz | P1_trans | 11 | 100 | 0 | 84 | 81 | 5 |
| stage2 | 1rxz | P1_trans_global | 11 | 100 | 0 | 99 | 97 | 1 |
| stage2 | 5d94 | direct_first100 | 12 | 100 | 0 | 24 | 6 | 11 |
| stage2 | 5d94 | direct_80_20 | 12 | 100 | 0 | 25 | 6 | 12 |
| stage2 | 5d94 | P1_trans | 12 | 100 | 0 | 21 | 4 | 3 |
| stage2 | 5d94 | P1_trans_global | 12 | 100 | 0 | 20 | 3 | 2 |
| stage2 | 5v3r | direct_first100 | 13 | 100 | 0 | 100 | 100 | 4 |
| stage2 | 5v3r | direct_80_20 | 13 | 100 | 0 | 100 | 100 | 7 |
| stage2 | 5v3r | P1_trans | 13 | 100 | 0 | 72 | 64 | 4 |
| stage2 | 5v3r | P1_trans_global | 13 | 100 | 0 | 72 | 64 | 4 |
| stage2 | 5ei3 | direct_first100 | 14 | 100 | 0 | 41 | 37 | 6 |
| stage2 | 5ei3 | direct_80_20 | 14 | 100 | 0 | 33 | 30 | 7 |
| stage2 | 5ei3 | P1_trans | 14 | 100 | 0 | 15 | 11 | 5 |
| stage2 | 5ei3 | P1_trans_global | 14 | 100 | 0 | 17 | 11 | 6 |
| stage2 | 6g5g | direct_first100 | 18 | 100 | 0 | 84 | 62 | 7 |
| stage2 | 6g5g | direct_80_20 | 18 | 100 | 0 | 83 | 58 | 13 |
| stage2 | 6g5g | P1_trans | 18 | 8 | 92 | 0 | 0 | 0 |
| stage2 | 6g5g | P1_trans_global | 18 | 8 | 92 | 0 | 0 | 0 |
| stage2 | 5fml | direct_first100 | 19 | 100 | 0 | 53 | 51 | 13 |
| stage2 | 5fml | direct_80_20 | 19 | 100 | 0 | 50 | 47 | 21 |
| stage2 | 5fml | P1_trans | 19 | 98 | 2 | 1 | 0 | 1 |
| stage2 | 5fml | P1_trans_global | 19 | 98 | 2 | 1 | 0 | 1 |

## Direct generation yield

Each target has exactly 1,000 scientific attempts. Both direct arms share that generated pool.

| pdb | attempt_budget | n_generated | n_missing | n_valid | valid_yield_per_1000 | n_unique_sequences | n_cys_generated | n_cys_valid | n_cys_unique | cys_fraction_readable | cys_fraction_unique_valid |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 5gu4 | 1000 | 1000 | 0 | 987 | 987 | 91 | 0 | 0 | 0 | 0 | 0 |
| 1czy | 1000 | 1000 | 0 | 982 | 982 | 302 | 21 | 21 | 16 | 0.021 | 0.0529801 |
| 1ywo | 1000 | 1000 | 0 | 1000 | 1000 | 62 | 0 | 0 | 0 | 0 | 0 |
| 3obq | 1000 | 1000 | 0 | 965 | 965 | 254 | 0 | 0 | 0 | 0 | 0 |
| 6e5x | 1000 | 1000 | 0 | 896 | 896 | 257 | 0 | 0 | 0 | 0 | 0 |
| 6h7b | 1000 | 1000 | 0 | 844 | 844 | 563 | 0 | 0 | 0 | 0 | 0 |
| 4lzf | 1000 | 1000 | 0 | 931 | 931 | 714 | 0 | 0 | 0 | 0 | 0 |
| 1f47 | 1000 | 1000 | 0 | 622 | 622 | 500 | 0 | 0 | 0 | 0 | 0 |
| 5j3q | 1000 | 1000 | 0 | 846 | 846 | 822 | 6 | 5 | 5 | 0.006 | 0.00608273 |
| 2vzg | 1000 | 1000 | 0 | 972 | 972 | 843 | 189 | 182 | 165 | 0.189 | 0.19573 |
| 3plu | 1000 | 1000 | 0 | 961 | 961 | 950 | 0 | 0 | 0 | 0 | 0 |
| 2cny | 1000 | 1000 | 0 | 858 | 858 | 677 | 0 | 0 | 0 | 0 | 0 |
| 4r5i | 1000 | 1000 | 0 | 956 | 956 | 552 | 0 | 0 | 0 | 0 | 0 |
| 3emw | 1000 | 1000 | 0 | 835 | 835 | 380 | 0 | 0 | 0 | 0 | 0 |
| 2xcb | 1000 | 1000 | 0 | 193 | 193 | 165 | 0 | 0 | 0 | 0 | 0 |
| 5wfv | 1000 | 1000 | 0 | 299 | 299 | 251 | 12 | 1 | 1 | 0.012 | 0.00398406 |
| 4m5s | 1000 | 1000 | 0 | 462 | 462 | 231 | 0 | 0 | 0 | 0 | 0 |
| 1rxz | 1000 | 1000 | 0 | 822 | 822 | 713 | 0 | 0 | 0 | 0 | 0 |
| 5d94 | 1000 | 1000 | 0 | 648 | 648 | 597 | 1 | 1 | 1 | 0.001 | 0.00167504 |
| 5v3r | 1000 | 1000 | 0 | 916 | 916 | 800 | 0 | 0 | 0 | 0 | 0 |
| 5ei3 | 1000 | 1000 | 0 | 948 | 948 | 918 | 1 | 1 | 1 | 0.001 | 0.00108932 |
| 6g5g | 1000 | 1000 | 0 | 933 | 933 | 779 | 0 | 0 | 0 | 0 | 0 |
| 5fml | 1000 | 1000 | 0 | 939 | 939 | 931 | 12 | 12 | 12 | 0.012 | 0.0128894 |

## Evaluation protocol

AF3 uses the full receptor and locked MSA/templates, seeds 42–44 and five samples per seed. Inference is deduplicated by target and sequence; every arm retains its original backbone reference. The union has at most 120 unique pairs per target. Primary model selection sorts by peptide pLDDT descending, ipTM descending, interface minimum PAE ascending, then seed and sample ascending. Hit requires pLDDT >70, ipTM >0.70 and receptor-aligned original-design N/CA/C/O RMSD <2.5 A; High raises confidence thresholds to >85 and >0.85. Peptide pLDDT is the unrounded mean of saved peptide-atom CIF B factors; individual atom values have two-decimal serialization. Cached and new predictions use that same confidence source. Hit clusters use strict <2.5 A greedy clustering of passing design backbones in each arm's selection order. Historical stitch backbones are reclustered and their Hit, High and cluster counts checked against saved results.

## Compute accounting

Full records are in compute_accounting.json. Direct-generation and new AF3 costs sum GPU job wall times; stitch search uses measured per-target CPU time. Historical cache-acquisition costs are separate from new inference. Both direct arms share one generated pool and inference union. The original 8mer library is counted once, with an explicit two-stitch-arm amortization scenario. Missing timing records remain marked missing or null.

| stage | gpu_job_seconds | status |
|---|---|---|
| direct_generation | 63052.9 | recorded |
| engineering_preflight | 626.109 | recorded |

```json
{
  "direct_af3": {
    "source": "/home/junjiechen/work/AFscreening/runs/rfdscreening/fragment_stitch/trials/20261201_direct_rfd4_linear_baseline/af3_run_summary.json",
    "status": "partial",
    "summed_gpu_shard_wall_seconds": null,
    "observed_shard_seconds": 71254.19,
    "shards": 300,
    "missing_shard_timings": 8,
    "interrupted_shards": 8,
    "observed_gpu_seconds_lower_bound": 72134.63596672058,
    "orchestration_wall_seconds": null,
    "orchestration_wall_seconds_lower_bound": 9203.58787654899,
    "total_unique_pairs": 2421,
    "reused_pairs": 144,
    "arms": [
      "direct_first100",
      "direct_80_20"
    ],
    "newly_computed_pairs": 2277,
    "historical_cache_acquisition_seconds": null,
    "note": "Incremental new-inference job wall time for the recorded multi-arm union. Historical cache acquisition is unknown; this is not a full two-arm acquisition cost. Interrupted job end times are unavailable; GPU and orchestration lower bounds include their observed activity."
  },
  "original_8mer_library": {
    "sources": {
      "historical": "/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_8mer_bb_ca_tsr_k16/_work/migration/old_hotspot/_work/taskexecution.csv",
      "current": "/home/junjiechen/work/AFscreening/runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_8mer_bb_ca_tsr_k16/_work/taskexecution.csv"
    },
    "missing_jobs": [],
    "gpu_job_wall_seconds_by_acquisition": {
      "historical": 84987.0,
      "current": 22858.0
    },
    "observed_gpu_job_wall_seconds": 107845.0,
    "complete_panel_gpu_job_wall_seconds": 107845.0,
    "equal_allocation_two_stitch_arms_seconds": 53922.5,
    "allocation_note": "Whole historical and current jobs that supplied retained source groups, including failed attempts and dispatch gaps. Some generated samples were later superseded; no scaling to retained fragments. Count acquisition once; equal two-arm allocation is an explicit reuse scenario."
  }
}
```
