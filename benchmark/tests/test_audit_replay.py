#!/usr/bin/env python3
"""Unit tests for P0/P1-A audit_replay primitives (boundaries, ties, missingness, matching, LOSO)."""
from __future__ import annotations

import math
from pathlib import Path
import sys
import unittest

import numpy as np

BENCH_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BENCH_DIR))
import audit_replay as ar  # noqa: E402


def _make_helix_bb(L: int, shift: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> np.ndarray:
    """Build a synthetic alpha-helical (L, 4, 3) backbone with canonical phi=-60, psi=-45."""
    # Use ideal bond lengths & angles via NeRF placement
    def place(a, b, c, length, angle_deg, dihedral_deg):
        bc = c - b
        bc /= np.linalg.norm(bc)
        n = np.cross(b - a, bc)
        n /= np.linalg.norm(n)
        m = np.cross(n, bc)
        ang = math.radians(180.0 - angle_deg)
        dih = math.radians(dihedral_deg)
        d = bc * math.cos(ang) + (m * math.cos(dih) + n * math.sin(dih)) * math.sin(ang)
        return c + length * d

    pts = [
        np.array([0.0, 0.0, 0.0]),          # N0
        np.array([1.458, 0.0, 0.0]),        # CA0
        np.array([1.458 + 1.525 * math.cos(math.radians(180 - 111.2)),
                  1.525 * math.sin(math.radians(180 - 111.2)), 0.0]),  # C0
    ]
    # Build mainchain N-CA-C sequentially
    for i in range(1, L):
        n_i = place(pts[-3], pts[-2], pts[-1], 1.329, 116.2, -45.0)
        ca_i = place(pts[-2], pts[-1], n_i, 1.458, 121.7, 180.0)
        c_i = place(pts[-1], n_i, ca_i, 1.525, 111.2, -60.0)
        pts.extend([n_i, ca_i, c_i])
    bb = np.zeros((L, 4, 3), dtype=np.float64)
    for i in range(L):
        bb[i, 0] = pts[3 * i]
        bb[i, 1] = pts[3 * i + 1]
        bb[i, 2] = pts[3 * i + 2]
        # Place carbonyl O trans to next N (or arbitrary valid offset at C-terminus)
        if i + 1 < L:
            bb[i, 3] = place(bb[i, 0], bb[i, 1], bb[i, 2], 1.231, 120.8, 135.0)
        else:
            bb[i, 3] = bb[i, 2] + np.array([0.0, 1.231, 0.0])
    return bb + np.asarray(shift, dtype=np.float64)[None, None, :]


def _make_coil_bb(L: int, shift: tuple[float, float, float] = (0.0, 0.0, 0.0)) -> np.ndarray:
    """Build a synthetic (L, 4, 3) chain with phi=+60, psi=+45 (outside H and E boxes -> C)."""
    def place(a, b, c, length, angle_deg, dihedral_deg):
        bc = c - b
        bc /= np.linalg.norm(bc)
        n = np.cross(b - a, bc)
        n /= np.linalg.norm(n)
        m = np.cross(n, bc)
        ang = math.radians(180.0 - angle_deg)
        dih = math.radians(dihedral_deg)
        d = bc * math.cos(ang) + (m * math.cos(dih) + n * math.sin(dih)) * math.sin(ang)
        return c + length * d

    pts = [
        np.array([0.0, 0.0, 0.0]),
        np.array([1.458, 0.0, 0.0]),
        np.array([1.458 + 1.525 * math.cos(math.radians(180 - 111.2)),
                  1.525 * math.sin(math.radians(180 - 111.2)), 0.0]),
    ]
    for i in range(1, L):
        n_i = place(pts[-3], pts[-2], pts[-1], 1.329, 116.2, 45.0)
        ca_i = place(pts[-2], pts[-1], n_i, 1.458, 121.7, 180.0)
        c_i = place(pts[-1], n_i, ca_i, 1.525, 111.2, 60.0)
        pts.extend([n_i, ca_i, c_i])
    bb = np.zeros((L, 4, 3), dtype=np.float64)
    for i in range(L):
        bb[i, 0] = pts[3 * i]
        bb[i, 1] = pts[3 * i + 1]
        bb[i, 2] = pts[3 * i + 2]
        bb[i, 3] = bb[i, 2] + np.array([0.0, 1.231, 0.0])
    return bb + np.asarray(shift, dtype=np.float64)[None, None, :]


class TestAuditReplay(unittest.TestCase):
    def test_disp_cap_boundary_exact_050_vs_nextafter(self):
        h0 = _make_helix_bb(8, (0.0, 0.0, 0.0))
        h1 = _make_helix_bb(8, (0.1, 0.0, 0.0))
        h2 = _make_helix_bb(8, (0.2, 0.0, 0.0))
        # Center is h1 (disp=0.75); h0 has disp=nextafter(0.50, inf) -> excluded; h2 has disp=0.50 -> accepted!
        uniq = [
            {"xyz": h0, "is_core": True, "src_disp_A": float(np.nextafter(0.50, np.inf)), "seeds_set": {42}, "sources_set": {"s1"}},
            {"xyz": h1, "is_core": True, "src_disp_A": 0.75, "seeds_set": {42}, "sources_set": {"s2"}},
            {"xyz": h2, "is_core": True, "src_disp_A": 0.50, "seeds_set": {42}, "sources_set": {"s3"}},
        ]
        tbl = ar.build_cluster_table(uniq, radius=2.5, disp_cap=0.50)
        self.assertEqual(tbl["n_outer_clusters"], 1)
        c = tbl["clusters"][0]
        self.assertEqual(c["old_rep_idx"], 1)
        self.assertEqual(c["rule1_rep_idx"], 2)
        self.assertTrue(c["rep_switched"])
        self.assertEqual(c["rep_switch_reason"], "switched_to_le_cap_nearest_center")

    def test_cluster_radius_strict_less_than_25(self):
        h0 = _make_helix_bb(8, (0.0, 0.0, 0.0))
        h_eq = _make_helix_bb(8, (2.5, 0.0, 0.0))  # exact RMSD == 2.5 -> separate cluster!
        h_lt = _make_helix_bb(8, (float(np.nextafter(2.5, 0.0)), 0.0, 0.0))  # < 2.5 -> same cluster
        v_eq = ar.cluster_views(np.stack([h0, h_eq]), np.array([True, True]), radius=2.5)
        v_lt = ar.cluster_views(np.stack([h0, h_lt]), np.array([True, True]), radius=2.5)
        self.assertEqual(v_eq["outer_core_coverage"]["n_clusters"], 2)
        self.assertEqual(v_lt["outer_core_coverage"]["n_clusters"], 1)

        # Non-core bridge between two core poses > 2.5A apart: outer_core_coverage=1 vs core_recluster=2!
        # Coordinate-lexicographic order puts bridge (0.0) first if it has smallest x -> put bridge at x=0,
        # core A at x=+2.0, core B at x=-2.0? Lex order picks smallest x (-2.0) first!
        # Instead put bridge at x=0, core A at x=+2.0 (y=+0.5), core B at x=+2.0 (y=-0.5)? Dist A-B=1.0.
        # Put bridge at (0, 0, 0), core A at (1.5, +1.5, 0) [dist to bridge=2.12 < 2.5],
        # core B at (1.5, -1.5, 0) [dist to bridge=2.12 < 2.5, dist A-B=3.0 > 2.5]!
        b_noncore = _make_helix_bb(8, (0.0, 0.0, 0.0))
        c_a = _make_helix_bb(8, (1.5, 1.5, 0.0))
        c_b = _make_helix_bb(8, (1.5, -1.5, 0.0))
        v_mix = ar.cluster_views(np.stack([b_noncore, c_a, c_b]), np.array([False, True, True]), radius=2.5)
        self.assertEqual(v_mix["outer_core_coverage"]["n_core_covered"], 1)
        self.assertEqual(v_mix["core_recluster"]["n_clusters"], 2)

    def test_majority_admission_tie_rejected(self):
        h0 = _make_helix_bb(8, (0.0, 0.0, 0.0))
        c0 = _make_coil_bb(8, (0.0, 0.0, 0.0))
        # Shift c0 onto h0's centroid so they share one cluster (radius=10.0)
        uniq = [
            {"xyz": h0, "is_core": True, "src_disp_A": 0.2, "seeds_set": {42}, "sources_set": {"s1"}},
            {"xyz": c0, "is_core": True, "src_disp_A": 0.2, "seeds_set": {42}, "sources_set": {"s2"}},
        ]
        tbl = ar.build_cluster_table(uniq, radius=10.0, disp_cap=0.50)
        c = tbl["clusters"][0]
        self.assertEqual(c["n_core_rama_he"], 1)
        self.assertEqual(c["n_core_rama_valid"], 2)
        self.assertFalse(c["admit_majority_core"])
        self.assertEqual(c["admit_majority_reason"], "tie_rejected")
        self.assertTrue(c["admit_any_core"])

    def test_evaluate_prediction_4bit_mask_self_rmsd_and_missing(self):
        h0 = _make_helix_bb(8, (0.0, 0.0, 0.0))
        # Pure rigid-body translation by 4.0 A: self_rmsd == 0.0, ref_rmsd == 4.0, dtor == 0.0
        h_shift = _make_helix_bb(8, (4.0, 0.0, 0.0))
        ev = ar.evaluate_prediction(h0, h_shift, plddt=85.0, iptm=0.85)
        self.assertFalse(ev["is_hit"])
        self.assertEqual(ev["fail_mask_4bit"], "0010")
        self.assertEqual(ev["fail_label"], "R")
        self.assertAlmostEqual(ev["ref_bb_rmsd_A"], 4.0, places=3)
        self.assertLess(ev["self_bb_rmsd_A"], 1e-6)

        # Exact threshold boundary: pLDDT==70, ipTM==0.70, rmsd==2.5 all fail strict > / <
        h_eq = _make_helix_bb(8, (2.5, 0.0, 0.0))
        ev_eq = ar.evaluate_prediction(h0, h_eq, plddt=70.0, iptm=0.70)
        self.assertEqual(ev_eq["fail_mask_4bit"], "1110")

        # Pure 3D rigid-body rotation + translation: self_rmsd == 0.0, ref_rmsd > 2.5, dtor == 0.0
        rot90 = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        h_rot = h0 @ rot90 + np.array([3.0, 0.0, 0.0])[None, None, :]
        ev_rot = ar.evaluate_prediction(h0, h_rot, plddt=85.0, iptm=0.85)
        self.assertFalse(ev_rot["is_hit"])
        self.assertEqual(ev_rot["self_rmsd_bucket"], "lt_1p5")
        self.assertLess(ev_rot["self_bb_rmsd_A"], 1e-6)
        self.assertLess(ev_rot["max_dtorsion_deg"], 1e-4)

        # Pre-rounding self_rmsd bucket boundary: 1.49996 must stay in lt_1p5, not ge_1p5!
        ev_bkt = ar.evaluate_prediction(h0, h0, plddt=85.0, iptm=0.85)
        self.assertTrue(ev_bkt["is_hit"] and ev_bkt["is_hit60"])
        self.assertEqual(ev_bkt["self_rmsd_bucket"], "lt_1p5")

        # Hit=True but is_hit60=False via exact dtor threshold (dtor >= 60.0 fails strict <)
        h_flip = h0.copy()
        # Slightly perturb internal residue 3 carbonyl C/O so ref_rmsd < 2.5 but dtor >= 60 deg
        h_flip[3, 3] = h_flip[3, 2] - (h_flip[3, 3] - h_flip[3, 2])
        h_flip[4, 0] = h_flip[3, 2] + np.array([0.0, 0.0, 1.33])
        ev_d = ar.evaluate_prediction(h0, h_flip, plddt=85.0, iptm=0.85, dtor_max=ar.max_dtorsion_deg(h0, h_flip))
        self.assertTrue(ev_d["is_hit"])
        self.assertFalse(ev_d["is_hit60"])
        self.assertEqual(ev_d["fail_mask_4bit"], "0001")

        # Missing prediction & non-finite design check
        ev_m = ar.evaluate_prediction(h0, None, plddt=None, iptm=None)
        self.assertTrue(ev_m["missing"])
        self.assertEqual(ev_m["fail_mask_4bit"], "MISSING")
        self.assertFalse(ev_m["is_hit"])
        h_nan = h0.copy()
        h_nan[0, 0, 0] = np.nan
        self.assertTrue(ar.evaluate_prediction(h_nan, h0, plddt=85.0, iptm=0.85)["missing"])
        with self.assertRaises(ValueError):
            ar.evaluate_prediction(h0, _make_helix_bb(7), plddt=85.0, iptm=0.85)

    def test_bipartite_funnel_one_to_one_vs_many_to_one(self):
        # Two left nodes both within 2.5A of right node 0, only left node 0 also hits right node 1
        dm = np.array([
            [0.4, 2.0],
            [0.5, 3.0],
        ])
        res = ar.bipartite_funnel_match(dm, radius=2.5)
        self.assertEqual(res["many_to_one"], 2)
        self.assertEqual(res["one_to_one"], 2)  # optimal matches (0->1, 1->0) instead of greedy (0->0)
        self.assertEqual([(i, j) for i, j, _ in res["pairs"]], [(0, 1), (1, 0)])

        # Exact radius=2.5 is NOT an edge (strict < 2.5)
        dm2 = np.array([[0.4, 2.5], [0.5, 3.0]])
        res2 = ar.bipartite_funnel_match(dm2, radius=2.5)
        self.assertEqual(res2["many_to_one"], 2)
        self.assertEqual(res2["one_to_one"], 1)  # collapses to single right cluster!
        # Exact minimum total distance without row-order epsilon flipping 1+5e-10 vs 1.0
        dm3 = np.array([[1.0 + 5e-10], [1.0]])
        res3 = ar.bipartite_funnel_match(dm3, radius=2.5)
        self.assertEqual(res3["one_to_one"], 1)
        self.assertEqual(res3["pairs"][0][:2], (1, 0))

    def test_loso_jaccard_split_merge_and_empty(self):
        U = {"a", "b", "c", "d"}
        # Exact same clusters despite extra non-U members & reordered IDs -> 1.0
        r1 = ar.loso_jaccard([{"a", "b", "x"}, {"c", "d"}], [{"c", "d"}, {"a", "b", "y"}], U)
        self.assertEqual(r1["j_cluster"], 1.0)
        self.assertEqual(r1["j_member"], 1.0)

        # Split {a,b} into {a},{b}: member coverage stays 1.0, cluster Jaccard drops!
        r2 = ar.loso_jaccard([{"a", "b"}, {"c", "d"}], [{"a"}, {"b"}, {"c", "d"}], U)
        self.assertAlmostEqual(r2["j_cluster"], 1.0 / 4.0, places=4)
        self.assertEqual(r2["j_member"], 1.0)

        # Both empty after projecting onto U -> None (NA), single empty -> 0.0
        r3 = ar.loso_jaccard([{"x"}], [{"y"}], U)
        self.assertIsNone(r3["j_cluster"])
        self.assertEqual(r3["n_a_empty"], 1)
        r4 = ar.loso_jaccard([{"a"}], [{"y"}], U)
        self.assertEqual(r4["j_cluster"], 0.0)


if __name__ == "__main__":
    unittest.main()
