"""Self-contained integrity verifier for the 20261208 unified 71-target uncropped CIF Merlin pack.

Run from inside the bundle root (or pass --bundle-dir):
  python check_bundle.py
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

from Bio.PDB import MMCIFParser
import gemmi
import numpy as np
import yaml


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    pack = args.bundle_dir.resolve()

    bench_dir = pack / "scripts/benchmark_model"
    if not bench_dir.exists():
        raise SystemExit(f"Missing bundled scripts directory: {bench_dir}")
    sys.path.insert(0, str(bench_dir))

    from benchmark_common import STANDARD_AA3_TO_AA1, choose_hotspot_atoms, heavy_atoms, heavy_xyz, read_structure
    from prepare_cyclic import nearest_distances, peptide_edges, residue_label
    from receptor_inputs import receptor_sasa

    def load_csv(name: str):
        with (pack / name).open(encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))

    manifest = load_csv("dataset_manifest.csv")
    audit = load_csv("selection_audit.csv")
    hotspots = load_csv("hotspots_mapping_reference.csv")
    windows = load_csv("native_windows_reference.csv")
    work_units = load_csv("merlin_work_units.csv")
    crop_cfg = yaml.safe_load((pack / "crop_config.yaml").read_text(encoding="utf-8"))
    recompute_list = [ln.strip() for ln in (pack / "merlin_recompute_targets.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]

    # 1. Table cardinality checks
    assert len(manifest) == 71, f"Expected 71 targets in dataset_manifest.csv, got {len(manifest)}"
    assert len(audit) == 114, f"Expected 114 rows in selection_audit.csv, got {len(audit)}"
    assert len(work_units) == 71 * 4, f"Expected 284 work units, got {len(work_units)}"
    assert sum(1 for r in audit if r["split"] == "primary") == 71
    assert sum(1 for r in audit if r["split"] == "held_out") == 26
    assert sum(1 for r in audit if r["split"] == "excluded_gt500") == 6
    assert sum(1 for r in audit if r["split"] == "excluded_structural") == 11
    assert sum(1 for r in manifest if r["peptide_type"] == "linear") == 50
    assert sum(1 for r in manifest if r["peptide_type"] == "cyclic") == 21
    assert len(recompute_list) == sum(1 for r in manifest if r["merlin_compute_required"] == "True")
    assert crop_cfg["retained_regions_merlin_recompute"] == {}

    hot_by_target = {}
    for h in hotspots:
        hot_by_target.setdefault(h["target_id"], []).append(h)

    sasa_cfg = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}
    mmcif_parser = MMCIFParser(QUIET=True)
    errors = []
    boundary_diffs = 0
    checked_cifs = 0

    for row in manifest:
        tid = row["target_id"]
        cif_p = pack / row["uncropped_cif_relpath"]
        raw_p = pack / row["raw_rcsb_cif_relpath"]
        if not cif_p.is_file():
            errors.append(f"{tid}: missing {cif_p}")
            continue
        if not raw_p.is_file():
            errors.append(f"{tid}: missing raw RCSB {raw_p}")
            continue

        # Check _chem_comp.type populated
        doc = gemmi.cif.read(str(cif_p))
        blk = doc.sole_block()
        cc_types = list(blk.find_values("_chem_comp.type"))
        if not cc_types or any(gemmi.cif.is_null(v) for v in cc_types):
            errors.append(f"{tid}: missing _chem_comp.type in {cif_p.name}")

        # Check Biopython MMCIFParser readability
        bio_st = mmcif_parser.get_structure(tid, str(cif_p))
        if len(list(bio_st[0].get_chains())) == 0:
            errors.append(f"{tid}: Biopython parsed 0 chains")

        # Check Gemmi chains, uncropped residue counts, backbone completeness, breaks, hotspots, and 5A boundary
        m = read_structure(cif_p)[0]
        rec_chains = row["receptor_chains"].split(";")
        pep_chain = row["peptide_chain"]

        obs_rec_all = sum(sum(1 for r in m[c] if not r.is_water()) for c in rec_chains)
        if obs_rec_all != int(row["receptor_length_uncropped_all_res"]):
            errors.append(f"{tid}: uncropped receptor residue count {obs_rec_all} != {row['receptor_length_uncropped_all_res']}")

        pep_res = [r for r in m[pep_chain] if not r.is_water() and r.name in STANDARD_AA3_TO_AA1]
        if len(pep_res) != int(row["peptide_length"]):
            errors.append(f"{tid}: peptide length {len(pep_res)} != {row['peptide_length']}")

        clean_items = []
        for c in rec_chains:
            for r in m[c]:
                if r.is_water() or r.name not in STANDARD_AA3_TO_AA1:
                    continue
                ha = heavy_atoms(r)
                if all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O")):
                    clean_items.append((c, r))
        if len(clean_items) != int(row["receptor_length_clean_bb"]):
            errors.append(f"{tid}: clean_bb length {len(clean_items)} != {row['receptor_length_clean_bb']}")

        # Check cyclic json & backbone closure if cyclic
        if row["peptide_type"] == "cyclic":
            jp = pack / row["cyclic_json_relpath"]
            if not jp.is_file():
                errors.append(f"{tid}: missing cyclic json {jp}")
            else:
                j = json.loads(jp.read_text(encoding="utf-8"))
                bb_cyc = "BB" in j["cyclic_peptide"]["cyclization_type"].split("+")
                edges, close_d = peptide_edges(pep_res, bb_cyc)
                if bb_cyc and close_d > 2.0:
                    errors.append(f"{tid}: BB cyclization closure C-N={close_d:.3f}A > 2.0A")

        # Check zero internal breaks < 8.0 A from native peptide
        pep_xyz = heavy_xyz(pep_res)
        n_breaks = 0
        for i in range(len(clean_items) - 1):
            c1, r1 = clean_items[i]
            c2, r2 = clean_items[i + 1]
            if c1 != c2:
                continue
            cn = float(heavy_atoms(r1)["C"].pos.dist(heavy_atoms(r2)["N"].pos))
            if cn > 2.0:
                n_breaks += 1
                flank = heavy_xyz([r1, r2])
                min_d = float(np.sqrt(np.min(np.sum((flank[:, None] - pep_xyz[None]) ** 2, axis=-1))))
                if min_d < 8.0:
                    errors.append(f"{tid}: internal break < 8.0 A ({min_d:.4f} A)")
        if n_breaks != int(row["n_internal_breaks"]):
            errors.append(f"{tid}: n_breaks {n_breaks} != {row['n_internal_breaks']}")

        # Verify <5.0 vs <=5.0 peptide boundary parity
        pep_dists = nearest_distances(pep_res, [r for _, r in clean_items])
        if [i for i, d in enumerate(pep_dists) if float(d) < 5.0] != [i for i, d in enumerate(pep_dists) if float(d) <= 5.0]:
            boundary_diffs += 1

        # Verify hotspots (SASA on uncropped CIF + <=5.0A + choose_hotspot_atoms)
        sasa = receptor_sasa(cif_p, rec_chains, sasa_cfg)
        rec_dists = nearest_distances([r for _, r in clean_items], pep_res)
        if row["crop_action"] == "FAB_ELBOW_CROP_FV":
            keep = np.array([
                (c == "A" and 1 <= r.seqid.num <= 106) or (c == "B" and 1 <= r.seqid.num <= 115)
                for c, r in clean_items
            ], dtype=bool)
            if int(np.sum(rec_dists[~keep] <= 12.0)) != 0:
                errors.append(f"{tid}: Fv crop lost <=12A residues")
        else:
            keep = np.ones(len(clean_items), dtype=bool)
        if int(np.sum(keep)) != int(row["receptor_length_model"]):
            errors.append(f"{tid}: model length {int(np.sum(keep))} != {row['receptor_length_model']}")

        fresh_hot = []
        for idx, ((sc, r), d) in enumerate(zip(clean_items, rec_dists)):
            if not keep[idx]:
                continue
            ic = str(r.seqid.icode).strip()
            if float(d) <= 5.0 and float(sasa[(sc, r.seqid.num, ic)]) > 0.0:
                rule, atoms = choose_hotspot_atoms(r, pep_xyz, 5.0)
                fresh_hot.append((sc, r.seqid.num, ic, r.name, rule, atoms))

        ref_hot = [
            (h["source_chain"], int(h["source_residue"]), h["source_insertion_code"].strip(), h["residue_name"], h["hotspot_rule"], h["hotspot_atoms"])
            for h in hot_by_target.get(tid, [])
        ]
        if fresh_hot != ref_hot:
            errors.append(f"{tid}: hotspot table mismatch ({len(fresh_hot)} fresh vs {len(ref_hot)} ref)")

        checked_cifs += 1

    print(f"Checked targets: {checked_cifs}/71")
    print(f"Hotspot rows verified: {len(hotspots)}")
    print(f"Native 5-mer windows: {len(windows)}")
    print(f"Merlin recompute targets: {len(recompute_list)} (cropped on Merlin: 0)")
    print(f"Peptide 5.0A (< vs <=) boundary diffs: {boundary_diffs}")
    if errors:
        print(f"FAILED with {len(errors)} error(s):")
        for e in errors:
            print("  -", e)
        raise SystemExit(1)
    print("ALL CHECKS PASSED (0 errors).")


if __name__ == "__main__":
    main()
