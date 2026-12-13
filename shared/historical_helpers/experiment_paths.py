"""Locations of archived runs and their isolated AF3 sources."""
from pathlib import Path

CODE = Path(__file__).resolve().parent
REPO = CODE.parents[4]
ENGINE = CODE.parents[1] / "engine"
RUNS = REPO / "runs/rfdscreening"
SHARED = RUNS / "shared"
EXPERIMENTS = RUNS / "fragment_stitch/experiments"
FIXTURES = RUNS / "fragment_stitch/archive/v1_v2_benchmark_fixtures"
V2 = FIXTURES / "v2_ablation"
V1 = FIXTURES / "v1_trials"
AF3 = SHARED / "af3_sources"
DIRECT = EXPERIMENTS / "20261201_direct_rfd4_fixed_budget/20261201_fixed1000"
BLIND = EXPERIMENTS / "20261203_v3_stage2_blind_11targets/20261203_run1"
TOPUP = EXPERIMENTS / "20261204_stitching_vs_direct_at_equal_budget/20261204_direct_rfd4_topup"
EQUAL = EXPERIMENTS / "20261204_stitching_vs_direct_at_equal_budget/20261205_equal_budget_eval"
FUNNEL = EXPERIMENTS / "20261204_stitching_vs_direct_at_equal_budget/20261205_cluster_loss_funnel"
ACTIONS = EXPERIMENTS / "20261205_search_rules_and_candidate_yield/20261205_search_action_ablations"
PUCT = EXPERIMENTS / "20261205_search_rules_and_candidate_yield/20261205_puct_value_ablation"
PARTIAL = EXPERIMENTS / "20261205_partial_diffusion_vs_original_backbones/20261205_run1"
BOLTZ = EXPERIMENTS / "20261205_stitching_with_boltzgen_fragments/20261205_run1"
HELD = EXPERIMENTS / "20261205_stitching_on_held_out_targets/20261205_run1"
SCALING = EXPERIMENTS / "20261205_sampling_budget_and_method_mix/20261205_budget_scaling"
HYBRID = EXPERIMENTS / "20261205_sampling_budget_and_method_mix/20261205_hybrid_50plus50_completion"
BUDGET_AUDIT = EXPERIMENTS / "20261205_sampling_budget_and_method_mix/20261205_budget_baseline_audit"
HOT = EXPERIMENTS / "20261205_hotspot_expansion_for_long_peptides/20261205_run1"
HOT_AUDIT = EXPERIMENTS / "20261205_hotspot_expansion_for_long_peptides/20261205_hotspot_baseline_audit"
GAP = EXPERIMENTS / "20261205_bridging_gaps_between_fragments/20261205_run1"
RANK = EXPERIMENTS / "20261205_leave_one_target_out_ranking/20261205_run1"
PILOT = EXPERIMENTS / "20261205_feedback_vs_static_parent_selection/20261205_paired_feedback_pilot"
PROBE = EXPERIMENTS / "20261205_feedback_vs_static_parent_selection/20261207_retrospective_probe_selection"

SOURCES = {
    EQUAL: AF3 / "20261204_stitching_vs_direct_at_equal_budget",
    SCALING: AF3 / "20261205_sampling_budget_and_method_mix__scaling",
    HYBRID: AF3 / "20261205_sampling_budget_and_method_mix__50plus50",
    PARTIAL: AF3 / "20261205_partial_diffusion_vs_original_backbones",
    BOLTZ: AF3 / "20261205_stitching_with_boltzgen_fragments",
}


def stored_path(value):
    """Translate original run locators in immutable manifests on read."""
    path = Path(value)
    parts = path.parts
    for index in range(len(parts) - 1):
        if parts[index:index + 2] == ("runs", "rfdscreening"):
            tail = Path(*parts[index + 2:])
            for old, destination in OLD_RUNS:
                if tail.is_relative_to(old):
                    return destination / tail.relative_to(old)
            return RUNS / tail
    return path


def prediction_cache(run):
    """Preserve the owning source when reading or resuming an archived run."""
    return SOURCES[run] / "af3" if run in SOURCES else run / "af3_cache"


def prepared_inputs(cache, work):
    cache = Path(cache)
    return (cache.parent if cache.parent.parent == AF3 else work) / "prepared_inputs"


OLD_RUNS = (
    ("fragment_stitch_v2/trials/ablation/27_stage2_frozen_validation/stage2_inputs/af3_pool", AF3 / "v2_plan27_stage2_blind/af3"),
    ("fragment_stitch_v2/trials/ablation/wave_b_22_23_25_af3/stage2_inputs/af3_pool", AF3 / "v2_wave_b_22_23_25/af3"),
    ("fragment_stitch_v2/trials/ablation/21_milestone2_07_06_seq_design_paired/af3_pool", AF3 / "v2_plan21_seq_design_paired/af3"),
    ("fragment_stitch/trials/20261201_direct_rfd4_linear_baseline", DIRECT),
    ("fragment_stitch_v2/trials/ablation/27_stage2_frozen_validation", BLIND),
    ("fragment_stitch_v3/trials/e0_direct_rfd4_topup_100h", TOPUP),
    ("fragment_stitch_v3/trials/e0_e2_equal_budget_eval/af3_cache", SOURCES[EQUAL] / "af3"),
    ("fragment_stitch_v3/trials/e0_e2_equal_budget_eval", EQUAL),
    ("fragment_stitch_v3/trials/e1_cluster_loss_funnel", FUNNEL),
    ("fragment_stitch_v3/trials/plan02_cpu_checkpoint1", ACTIONS),
    ("fragment_stitch_v3/trials/plan04_e6_puct_cpu", PUCT),
    ("fragment_stitch_v3/trials/plan03_partial_diffusion/af3_cache", SOURCES[PARTIAL] / "af3"),
    ("fragment_stitch_v3/trials/plan03_partial_diffusion", PARTIAL),
    ("fragment_stitch_v3/trials/plan05_transfer_and_holdout/e8_boltzgen/af3_cache", SOURCES[BOLTZ] / "af3"),
    ("fragment_stitch_v3/trials/plan05_transfer_and_holdout/e8_boltzgen", BOLTZ),
    ("fragment_stitch_v3/trials/plan05_transfer_and_holdout/e9_holdout", HELD),
    ("fragment_stitch_v3/trials/plan05_transfer_and_holdout/e10_budget_scaling/af3_cache", SOURCES[SCALING] / "af3"),
    ("fragment_stitch_v3/trials/plan05_transfer_and_holdout/e10_budget_scaling", SCALING),
    ("fragment_stitch_v3/trials/plan03_e10_50plus50_completion/af3_cache", SOURCES[HYBRID] / "af3"),
    ("fragment_stitch_v3/trials/plan03_e10_50plus50_completion", HYBRID),
    ("fragment_stitch_v3/trials/plan01_outer8a_3plu_2cny", HOT),
    ("fragment_stitch_v3/trials/plan02_gap_assembly_d1", GAP),
    ("fragment_stitch_v3/trials/plan03_zeroshot_ranking", RANK),
    ("fragment_stitch_v3/trials/plan04_2x15_feedback_pilot", PILOT),
    ("fragment_stitch_v3/trials/plan04_exp1_probe_selection", PROBE),
    ("fragment_stitch_v2/trials/ablation", V2),
    ("fragment_stitch_v2/trials/20261201_phase0_cpu_verification", FIXTURES / "v2_phase0_cpu_verification"),
    ("fragment_stitch_v3/audits", FIXTURES / "v3_freeze_evidence/audits"),
    ("fragment_stitch/trials", V1),
)
