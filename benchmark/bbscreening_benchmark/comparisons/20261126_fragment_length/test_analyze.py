"""Unit and cross-validation tests for 20261126_fragment_length analyze.py."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[4]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))
sys.path.insert(0, str(REPO_ROOT / "method_development/rfdscreening/fragment_stitch/engine/src"))
sys.path.insert(0, str(REPO_ROOT / "src"))

import analysis  # noqa: E402
import analyze  # noqa: E402
import benchmark_common as common  # noqa: E402
import compact_rmsd  # noqa: E402
import fragment_stitch_v3.stitch.geometry as fs_geom  # noqa: E402


def test_interior_offsets():
    assert analyze.interior_offsets(5, 5) == [0]
    assert analyze.interior_offsets(6, 5) == [0, 1]
    assert analyze.interior_offsets(7, 5) == [1]
    assert analyze.interior_offsets(8, 5) == [1, 2]
    assert analyze.interior_offsets(3, 3) == [0]
    assert analyze.interior_offsets(4, 3) == [0, 1]
    assert analyze.interior_offsets(5, 3) == [1]
    assert analyze.interior_offsets(8, 3) == [2, 3]


def test_slice_rmsd_matches_whole_window_rmsds():
    rng = np.random.default_rng(7)
    native = rng.normal(size=(10, 4, 3))
    gen = rng.normal(size=(8, 4, 3))
    edges = [True] * 9 + [False]
    records = [{"complex_id": "syn", "is_interface": True} for _ in range(10)]
    windows = compact_rmsd.reference_windows(10, edges, 5, records)
    sq = np.mean(np.sum((gen[:, None] - native[None]) ** 2, axis=-1), axis=-1)

    for k in (1, 3, 5):
        pos = np.flatnonzero(windows["window_length"] == k)
        idx = windows["native_indices"][pos, :k]
        cand = analyze.window_candidates_from_sq(sq, idx, k)
        for o in range(4):
            ref_best, _ = compact_rmsd.whole_window_rmsds(native, gen[o : o + 5], windows)
            got = cand[o : o + (6 - k)].min(axis=0)
            np.testing.assert_allclose(got, ref_best[pos], atol=1e-5, rtol=0)


def test_kabsch_sander_dssp_real_helix_and_interchain_strand():
    # Verify real benchmark targets: 1jk4 (cyclic with strand) and 1czy (linear with interchain beta-strand)
    for cohort, cid in (("cyclic", "1jk4"), ("linear", "1czy")):
        npz = REPO_ROOT / f"final/rfdscreening/bbscreening_benchmark/rfd4/20261122_{cohort}_5mer_bb_ca_tsr_k16_filtered/{cid}/complete_rmsd.npz"
        with np.load(npz, allow_pickle=False) as z:
            meta = json.loads(str(z["metadata_json"]))
            row = meta["task_rows"][0]
            _, pep_bb, recs, edges = compact_rmsd._reference(row, 5.0)
            rec_xyz, rec_ids, pep_ss = analyze.load_receptor_and_native_ss(row, cohort, pep_bb, recs, edges)
            assert len(pep_ss) == len(recs)
            assert set(pep_ss.tolist()) <= {"H", "E", "T", "C"}
            assert "E" in pep_ss, f"Expected beta-strand in {cid}, got {pep_ss}"
            assert len(rec_xyz) == len(rec_ids) and len(rec_xyz) > 100


def test_clash_and_contacts_match_fragment_stitch_geometry():
    # Spot-check 50 real geometry-passed 8mer samples from 1jk4 against fragment_stitch_v3.stitch.geometry.
    npz = REPO_ROOT / "final/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_8mer_bb_ca_tsr_k16_filtered/1jk4/complete_rmsd.npz"
    with np.load(npz, allow_pickle=False) as z:
        meta = json.loads(str(z["metadata_json"]))
        row0 = meta["task_rows"][0]
        rec_bb, pep_bb, recs, edges = compact_rmsd._reference(row0, 5.0)
        rec_xyz, rec_ids, _ = analyze.load_receptor_and_native_ss(row0, "cyclic", pep_bb, recs, edges)
        tree = cKDTree(rec_xyz)
        mapping = common.read_csv(row0["model_residue_mapping"])
        gstatus = z["geometry_status"]
        paths = z["generated_path"]
        checked = 0
        for h in range(gstatus.shape[0]):
            row = meta["task_rows"][h]
            for s in range(gstatus.shape[1]):
                if gstatus[h, s] != "passed":
                    continue
                xyz, _, _ = analysis.sample_backbone(str(paths[h, s]), row, rec_bb, peptide_length=8, mapping=mapping, allow_unknown=True)
                ok_no_rec, reason_no_rec = fs_geom.validate_backbone(xyz, receptor_tree=None)
                assert ok_no_rec, f"Benchmark geometry-passed failed fragment_stitch intra-peptide check: {reason_no_rec}"
                ok_with_rec, reason_with_rec = fs_geom.validate_backbone(xyz, receptor_tree=tree)
                dists = tree.query(xyz.reshape(-1, 3))[0]
                expected_ok = not bool(np.any(dists < 1.8))
                assert ok_with_rec == expected_ok, f"Clash mismatch: {ok_with_rec} ({reason_with_rec}) vs {expected_ok}"
                # Check unique receptor contact count matches fragment_stitch
                ref_contacts = fs_geom.receptor_contact_count(xyz, tree, rec_ids, cutoff=5.0)
                neighbors = tree.query_ball_point(xyz.reshape(-1, 3), 5.0)
                got_contacts = len({int(rec_ids[idx]) for grp in neighbors for idx in grp})
                assert got_contacts == ref_contacts
                checked += 1
                if checked >= 50:
                    return
    assert checked == 50


def test_process_target_end_to_end():
    cfg = {
        "receptor_clash_cutoff_A": 1.8,
        "receptor_contact_cutoff_A": 5.0,
        "repeats": 3,
        "equal_residue_budgets": [240, 300],
        "seed": 42,
    }
    npz = REPO_ROOT / "final/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_8mer_bb_ca_tsr_k16_filtered/1jk4/complete_rmsd.npz"
    out = analyze.process_target(("cyclic", 8, "1jk4", str(npz), cfg))
    assert out["admission"]["max_verify_diff"] < 1e-4
    # Full fragment coverage >= blind interior 5mer coverage (monotone bound)
    full_cov = out["deconfound_5mer"][("geom_only", "full_fragment", 0)]["L5_cov_2p5A_pct"]
    int_cov = out["deconfound_5mer"][("geom_only", "blind_interior_5mer", 0)]["L5_cov_2p5A_pct"]
    assert full_cov >= int_cov - 1e-9
    # Full admitted coverage <= geom_only coverage (monotone bound)
    adm_cov = out["deconfound_5mer"][("full_admitted", "full_fragment", 0)]["L1_cov_1p5A_pct"]
    geom_cov = out["deconfound_5mer"][("geom_only", "full_fragment", 0)]["L1_cov_1p5A_pct"]
    assert geom_cov >= adm_cov - 1e-9


if __name__ == "__main__":
    for fn in (
        test_interior_offsets,
        test_slice_rmsd_matches_whole_window_rmsds,
        test_kabsch_sander_dssp_real_helix_and_interchain_strand,
        test_clash_and_contacts_match_fragment_stitch_geometry,
        test_process_target_end_to_end,
    ):
        fn()
        print(f"PASS: {fn.__name__}", flush=True)
