"""From-scratch symmetric hard screening and sequence + structure deduplication (2026-12-07 finalized spec)."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
from datetime import datetime
from functools import lru_cache
from itertools import combinations, permutations
import json
from pathlib import Path
import re
import subprocess
import sys
from zoneinfo import ZoneInfo

from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Data.PDBData import protein_letters_3to1_extended
import networkx as nx
import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))
from benchmark_common import heavy_atoms, read_structure
from prepare_cyclic import nearest_distances
from reference import native_runs

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
STRUCTURAL_PYTHON = Path("/home/junjiechen/install/chaperone/.venv/bin/python")
LINEAR_MANUAL_EXCLUDE = {"4X2H", "5FPX"}
SEQ_ID_MIN = 0.30
SEQ_COV_MIN = 0.70
TM_MIN_GT = 0.50


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        if columns:
            with path.open("w", encoding="utf-8", newline="") as f:
                csv.DictWriter(f, fieldnames=columns).writeheader()
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns or list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def amino_residues(chain):
    return [
        r for r in chain
        if not r.is_water() and (r.name in protein_letters_3to1_extended or r.het_flag == "A")
    ]


def bb_complete(residue):
    """True iff N, CA, C, O all exist with positive occupancy (no zero-occ-only backbone atoms)."""
    ha = heavy_atoms(residue)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def make_blosum62_comparer():
    """Global BLOSUM62 (-11/-1) alignment with standard gap-inclusive identity = matches / alignment_length."""
    aligner = PairwiseAligner(mode="global")
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11.0
    aligner.extend_gap_score = -1.0

    def clean_seq(seq):
        return "".join(ch if ch in STANDARD_AA else "X" for ch in seq)

    @lru_cache(maxsize=None)
    def compare(s1: str, s2: str):
        if not s1 or not s2:
            raise ValueError("Empty sequence")
        c1, c2 = clean_seq(s1), clean_seq(s2)
        if c1 == c2:
            aln_len = len(c1)
            paired = len(c1)
            matches = sum(a in STANDARD_AA for a in c1)
            score = float(aligner.score(c1, c2))
        else:
            aln = aligner.align(c1, c2)[0]
            sa, sb = aln[0], aln[1]
            aln_len = len(sa)
            paired = sum(a != "-" and b != "-" for a, b in zip(sa, sb))
            matches = sum(a == b and a in STANDARD_AA for a, b in zip(sa, sb))
            score = float(aln.score)
        return {
            "matches": matches,
            "aligned": paired,
            "aln_len": aln_len,
            "identity": matches / aln_len if aln_len else 0.0,
            "identity_over_paired": matches / paired if paired else 0.0,
            "cov_a": paired / len(c1),
            "cov_b": paired / len(c2),
            "score": score,
        }

    return compare


def load_historical_status():
    lin_prep = yaml.safe_load(
        (ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/preparation.yaml").read_text()
    )
    lin_cropped = {k.upper() for k in lin_prep["crop"]["retained_regions"].keys()}
    lin_hot_pdbs = {
        r["complex_id"].upper()
        for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/hotspots_mapping.csv")
    }
    lin_fl = lin_hot_pdbs - lin_cropped

    cyc_prep = yaml.safe_load(
        (ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/preparation.yaml").read_text()
    )
    cyc_cropped = {k.upper() for k in cyc_prep["crop"]["retained_regions"].keys()}
    cyc_sel = {
        r["pdb_id"].upper()
        for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/selection.csv")
    }
    cyc_fl = cyc_sel - cyc_cropped
    return {"linear": (lin_fl, lin_cropped), "cyclic": (cyc_fl, cyc_cropped)}


def parse_res_int(label: str) -> int:
    m = re.match(r"(-?\d+)", str(label).strip())
    return int(m.group(1)) if m else 0


def is_proteolytic_cleavage_group(group, seq_compare):
    """Detect complementary cleaved fragments of one precursor (e.g. 9F6H A[1-13], B[16-146], C[149-245])."""
    entity_ids = [c["entity_id"] for c in group]
    if len(set(entity_ids)) != len(group):
        return False
    # Check non-overlapping residue intervals AND low pairwise sequence identity
    intervals = sorted(
        (parse_res_int(c["first_residue"]), parse_res_int(c["last_residue"]), c["chain_id"])
        for c in group
    )
    disjoint = all(intervals[i][1] < intervals[i + 1][0] for i in range(len(intervals) - 1))
    if not disjoint:
        return False
    for c1, c2 in combinations(group, 2):
        m = seq_compare(c1["clean_seq"], c2["clean_seq"])
        if m["identity"] >= 0.30 and max(m["cov_a"], m["cov_b"]) >= 0.50:
            return False
    return True


def build_units_for_complex(pdb_id, chain_infos, seq_compare):
    """Apply Section 2.1 normalization: complete-backbone filter, proteolytic merge, homomultimer dedup."""
    if len(chain_infos) == 1:
        c = chain_infos[0]
        unit = {
            "unit_id": c["chain_id"],
            "unit_kind": "single_chain",
            "source_chains": [c["chain_id"]],
            "uniprot_ids": c["uniprot_ids"],
            "ca_sequence": c["clean_seq"],
            "xyz": c["clean_xyz"],
            "contacts_peptide": c["pep_contacts"] > 0,
            "pep_contacts": c["pep_contacts"],
        }
        return [unit], "single_chain", "single_chain"

    by_unip = defaultdict(list)
    no_unip = []
    for c in chain_infos:
        key = tuple(sorted(c["uniprot_ids"]))
        if key:
            by_unip[key].append(c)
        else:
            no_unip.append(c)

    units = []
    norm_notes = []
    for unip_key, group in sorted(by_unip.items()):
        if len(group) == 1:
            c = group[0]
            units.append({
                "unit_id": c["chain_id"],
                "unit_kind": "hetero_subunit",
                "source_chains": [c["chain_id"]],
                "uniprot_ids": list(unip_key),
                "ca_sequence": c["clean_seq"],
                "xyz": c["clean_xyz"],
                "contacts_peptide": c["pep_contacts"] > 0,
                "pep_contacts": c["pep_contacts"],
            })
            continue
        if is_proteolytic_cleavage_group(group, seq_compare):
            ordered = sorted(group, key=lambda x: (parse_res_int(x["first_residue"]), x["chain_id"]))
            merged_seq = "".join(c["clean_seq"] for c in ordered)
            merged_xyz = [pt for c in ordered for pt in c["clean_xyz"]]
            total_contacts = max(c["pep_contacts"] for c in ordered)
            cids = [c["chain_id"] for c in ordered]
            units.append({
                "unit_id": "+".join(cids),
                "unit_kind": "proteolytic_merged",
                "source_chains": cids,
                "uniprot_ids": list(unip_key),
                "ca_sequence": merged_seq,
                "xyz": merged_xyz,
                "contacts_peptide": any(c["pep_contacts"] > 0 for c in ordered),
                "pep_contacts": total_contacts,
            })
            norm_notes.append(f"proteolytic_merge({'+'.join(cids)},unip={','.join(unip_key)},L={len(merged_seq)})")
        else:
            rep = min(group, key=lambda c: (-len(c["clean_seq"]), -c["pep_contacts"], c["chain_id"]))
            cids = [c["chain_id"] for c in group]
            units.append({
                "unit_id": rep["chain_id"],
                "unit_kind": "homomultimer_rep",
                "source_chains": cids,
                "uniprot_ids": list(unip_key),
                "ca_sequence": rep["clean_seq"],
                "xyz": rep["clean_xyz"],
                "contacts_peptide": any(c["pep_contacts"] > 0 for c in group),
                "pep_contacts": max(c["pep_contacts"] for c in group),
            })
            norm_notes.append(f"homomultimer_dedup({';'.join(cids)}->{rep['chain_id']},unip={','.join(unip_key)},L={len(rep['clean_seq'])})")

    for c in no_unip:
        units.append({
            "unit_id": c["chain_id"],
            "unit_kind": "hetero_subunit_no_uniprot",
            "source_chains": [c["chain_id"]],
            "uniprot_ids": [],
            "ca_sequence": c["clean_seq"],
            "xyz": c["clean_xyz"],
            "contacts_peptide": c["pep_contacts"] > 0,
            "pep_contacts": c["pep_contacts"],
        })

    units.sort(key=lambda u: u["unit_id"])
    contacting_chains = [c["chain_id"] for c in chain_infos if c["pep_contacts"] > 0]
    if any(u["unit_kind"] == "proteolytic_merged" for u in units):
        binding_mode = "proteolytic_single_domain"
    elif len(units) == 1 and len(chain_infos) > 1:
        binding_mode = "cross_homomultimer" if len(contacting_chains) >= 2 else "single_chain_in_homomultimer"
    elif len(units) > 1:
        binding_mode = "cross_heteromultimer" if len(contacting_chains) >= 2 else "single_chain_in_heteromultimer"
    else:
        binding_mode = "single_chain"

    return units, binding_mode, ";".join(norm_notes) if norm_notes else "hetero_keep_all"


def check_homopolymer(seq: str):
    if not seq:
        return ""
    cnt = Counter(seq)
    top_aa, top_n = cnt.most_common(1)[0]
    if top_n / len(seq) >= 0.70 or len(cnt) <= 2:
        return f"low_complexity({top_aa}:{top_n}/{len(seq)})"
    return ""


def load_all_and_filter(seq_compare):
    hist = load_historical_status()
    all_rows = []
    eligible_records = []
    norm_audit_rows = []

    # --- 1. LINEAR (170) ---
    lin_csv = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261201_linear_selection/all_complexes.csv"
    for row in read_csv(lin_csv):
        pdb = row["pdb_id"].upper()
        rec_id = f"linear_{pdb}"
        path = (lin_csv.parent / row["source_structure"]).resolve()
        model = read_structure(path)[0]
        rec_ch = row["receptor_chain"]
        pep_ch = row["peptide_chain"]
        rec_res = amino_residues(model[rec_ch])
        pep_res = [r for r in model[pep_ch] if not r.is_water()]

        clean_rec = [r for r in rec_res if bb_complete(r)]
        bb_comp = len(clean_rec) / len(rec_res)
        cov = float(row["receptor_entity_coordinate_coverage"])

        # Interface & peptide backbone integrity check (occ > 0 on all N/CA/C/O)
        rec_dists_raw = nearest_distances(rec_res, pep_res)
        bad_interface_rec = [
            f"{rec_ch}:{r.seqid}:{r.name}({d:.2f}A)"
            for r, d in zip(rec_res, rec_dists_raw)
            if d <= 5.0 and not bb_complete(r)
        ]
        bad_pep_res = [f"{pep_ch}:{r.seqid}:{r.name}" for r in pep_res if not bb_complete(r)]
        interface_intact = (len(bad_interface_rec) == 0 and len(bad_pep_res) == 0)

        rec_breaks = 0
        for a, b in zip(clean_rec, clean_rec[1:]):
            if heavy_atoms(a)["C"].pos.dist(heavy_atoms(b)["N"].pos) > 2.0:
                rec_breaks += 1

        pep_edges = []
        for a, b in zip(pep_res, pep_res[1:]):
            if bb_complete(a) and bb_complete(b):
                pep_edges.append(heavy_atoms(a)["C"].pos.dist(heavy_atoms(b)["N"].pos) <= 2.0)
            else:
                pep_edges.append(False)
        dists = nearest_distances(pep_res, clean_rec)
        c_lt5 = int(np.sum(dists < 5.0))
        c_frac = c_lt5 / len(pep_res)
        valid_windows = []
        for s in range(len(pep_res) - 4):
            idx = list(range(s, s + 5))
            if all(bb_complete(pep_res[i]) for i in idx) and all(pep_edges[i] for i in idx[:-1]):
                if any(dists[i] < 5.0 for i in idx):
                    valid_windows.append(s)

        res_A = float(row["resolution_A"]) if row["resolution_A"] else None
        reasons = []
        if row["experimental_method"] != "X-RAY DIFFRACTION":
            reasons.append("not_xray")
        if res_A is None or res_A > 2.5:
            reasons.append("resolution_gt_2.5")
        if not (5 <= len(pep_res) <= 20):
            reasons.append("peptide_length")
        if row["peptide_entity_contains_cys"] == "True":
            reasons.append("peptide_entity_cys")
        if not (c_frac >= 0.5 and c_lt5 >= 5):
            reasons.append("contact_lt50pct_or_lt5")
        if len(valid_windows) < 1:
            reasons.append("no_valid_5mer_window")
        if pdb in LINEAR_MANUAL_EXCLUDE:
            reasons.append("manual_artifact_exclude")

        passed = len(reasons) == 0
        lin_fl, lin_crop = hist["linear"]
        hist_tag = "OLD_FL" if pdb in lin_fl else ("OLD_CROP" if pdb in lin_crop else "NEW")
        unips = [u for u in row["receptor_uniprot"].split(";") if u]
        pep_seq = "".join(protein_letters_3to1_extended.get(r.name, "X") for r in pep_res)

        inv_row = {
            "record_id": rec_id,
            "peptide_type": "linear",
            "pdb_id": pdb,
            "experimental_method": row["experimental_method"],
            "resolution_A": res_A if res_A is not None else "",
            "receptor_chains": rec_ch,
            "peptide_chain": pep_ch,
            "peptide_length": len(pep_res),
            "peptide_sequence": pep_seq,
            "contact_residues_lt5A": c_lt5,
            "contact_fraction_lt5A": round(c_frac, 4),
            "valid_5mer_windows": len(valid_windows),
            "receptor_uniprot_ids": ";".join(sorted(unips)),
            "receptor_length_observed": len(rec_res),
            "receptor_length_clean": len(clean_rec),
            "receptor_backbone_completeness": round(bb_comp, 6),
            "interface_intact": interface_intact,
            "interface_defects": ";".join(bad_interface_rec + bad_pep_res),
            "receptor_coordinate_coverage_min": round(cov, 6),
            "receptor_coordinate_coverage_total": round(cov, 6),
            "receptor_internal_breaks": rec_breaks,
            "historical_status": hist_tag,
            "homopolymer_flag": check_homopolymer(pep_seq),
            "passes_hard_filters": passed,
            "exclusion_reasons": ";".join(reasons),
            "source_receptor_path": str(path.relative_to(ROOT)),
            "source_peptide_path": str(path.relative_to(ROOT)),
        }
        all_rows.append(inv_row)

        if passed:
            clean_seq = "".join(protein_letters_3to1_extended.get(r.name, "X") for r in clean_rec)
            clean_xyz = [
                [float(heavy_atoms(r)["CA"].pos.x), float(heavy_atoms(r)["CA"].pos.y), float(heavy_atoms(r)["CA"].pos.z)]
                for r in clean_rec
            ]
            ch_info = [{
                "chain_id": rec_ch,
                "entity_id": row["receptor_entity"],
                "uniprot_ids": sorted(unips),
                "clean_seq": clean_seq,
                "clean_xyz": clean_xyz,
                "pep_contacts": c_lt5,
                "first_residue": str(rec_res[0].seqid.num),
                "last_residue": str(rec_res[-1].seqid.num),
            }]
            units, bmode, norm_note = build_units_for_complex(pdb, ch_info, seq_compare)
            eligible_records.append({
                **inv_row,
                "resolution_A": res_A,
                "receptor_backbone_completeness": bb_comp,
                "receptor_coordinate_coverage_min": cov,
                "receptor_coordinate_coverage_total": cov,
                "binding_mode": bmode,
                "chain_contacts_json": json.dumps({rec_ch: c_lt5}),
                "unit_norm_note": norm_note,
                "units": units,
            })

    # --- 2. CYCLIC (111) ---
    cyc_dir = ROOT / "dataset/cyclic_targets"
    cyc_chains_map = defaultdict(list)
    for r in read_csv(cyc_dir / "homology/results/chains.csv"):
        if r["role"] == "receptor":
            cyc_chains_map[r["pdb_id"]].append(r)

    for row in read_csv(cyc_dir / "homology/results/members.csv"):
        pdb = row["pdb_id"].upper()
        rec_id = f"cyclic_{pdb}"
        prot_path = cyc_dir / row["protein_path"]
        pep_path = cyc_dir / row["peptide_path"]
        prot_model = read_structure(prot_path)[0]
        pep_model = read_structure(pep_path)[0]
        pep_ch = row["peptide_chain"]
        pep_res = [r for r in pep_model[pep_ch] if not r.is_water()]
        ch_rows = cyc_chains_map[pdb]

        all_obs_rec = []
        all_clean_rec = []
        chain_infos = []
        total_obs_len = 0
        total_ent_len = 0
        min_cov = 1.0
        rec_breaks = 0
        chain_contacts = {}
        bad_interface_rec = []

        for ch in ch_rows:
            cid = ch["chain_id"]
            obs_res = amino_residues(prot_model[cid])
            clean_res = [r for r in obs_res if bb_complete(r)]
            obs_dists = nearest_distances(obs_res, pep_res)
            for r, d in zip(obs_res, obs_dists):
                if d <= 5.0 and not bb_complete(r):
                    bad_interface_rec.append(f"{cid}:{r.seqid}:{r.name}({d:.2f}A)")
            all_obs_rec.extend(obs_res)
            all_clean_rec.extend(clean_res)
            total_obs_len += len(obs_res)
            total_ent_len += int(ch["entity_length"])
            min_cov = min(min_cov, float(ch["entity_coordinate_coverage"]))
            for a, b in zip(clean_res, clean_res[1:]):
                if heavy_atoms(a)["C"].pos.dist(heavy_atoms(b)["N"].pos) > 2.0:
                    rec_breaks += 1
            cd = nearest_distances(pep_res, clean_res)
            cc = int(np.sum(cd < 5.0))
            chain_contacts[cid] = cc
            clean_seq = "".join(protein_letters_3to1_extended.get(r.name, "X") for r in clean_res)
            clean_xyz = [
                [float(heavy_atoms(r)["CA"].pos.x), float(heavy_atoms(r)["CA"].pos.y), float(heavy_atoms(r)["CA"].pos.z)]
                for r in clean_res
            ]
            unips = [u for u in ch["uniprot_ids"].split(";") if u]
            chain_infos.append({
                "chain_id": cid,
                "entity_id": ch["entity_id"],
                "uniprot_ids": sorted(unips),
                "clean_seq": clean_seq,
                "clean_xyz": clean_xyz,
                "pep_contacts": cc,
                "first_residue": ch["first_residue"],
                "last_residue": ch["last_residue"],
            })

        bad_pep_res = [f"{pep_ch}:{r.seqid}:{r.name}" for r in pep_res if not bb_complete(r)]
        interface_intact = (len(bad_interface_rec) == 0 and len(bad_pep_res) == 0)

        bb_comp = len(all_clean_rec) / len(all_obs_rec)
        total_cov = total_obs_len / total_ent_len

        meta = json.loads((cyc_dir / pdb / f"{pdb}.json").read_text())
        closed = "BB" in meta["cyclic_peptide"]["cyclization_type"].split("+")
        pep_edges = []
        for a, b in zip(pep_res, pep_res[1:]):
            ha_a, ha_b = heavy_atoms(a), heavy_atoms(b)
            if "C" in ha_a and "N" in ha_b:
                pep_edges.append(ha_a["C"].pos.dist(ha_b["N"].pos) <= 2.0)
            else:
                pep_edges.append(False)
        close_ok = False
        if closed and "C" in heavy_atoms(pep_res[-1]) and "N" in heavy_atoms(pep_res[0]):
            close_ok = heavy_atoms(pep_res[-1])["C"].pos.dist(heavy_atoms(pep_res[0])["N"].pos) <= 2.0
        dists = nearest_distances(pep_res, all_clean_rec)
        c_lt5 = int(np.sum(dists < 5.0))
        c_frac = c_lt5 / len(pep_res)
        runs = [
            idx for idx in native_runs(len(pep_res), pep_edges + [close_ok], 5)
            if all(all(atom in heavy_atoms(pep_res[i]) for atom in ("N", "CA", "C", "O")) for i in idx)
        ]
        valid_windows = [idx for idx in runs if any(dists[i] < 5.0 for i in idx)]

        res_A = float(row["resolution_A"]) if row["resolution_A"] else None
        reasons = []
        if row["experimental_method"] != "X-RAY DIFFRACTION":
            reasons.append("not_xray")
        if res_A is None or res_A > 2.5:
            reasons.append("resolution_gt_2.5")
        if not (5 <= len(pep_res) <= 20):
            reasons.append("peptide_length")
        if not (c_frac >= 0.5 and c_lt5 >= 5):
            reasons.append("contact_lt50pct_or_lt5")
        if len(valid_windows) < 1:
            reasons.append("no_valid_5mer_window")

        passed = len(reasons) == 0
        cyc_fl, cyc_crop = hist["cyclic"]
        hist_tag = "OLD_FL" if pdb in cyc_fl else ("OLD_CROP" if pdb in cyc_crop else "NEW")
        all_unips = sorted({u for c in chain_infos for u in c["uniprot_ids"]})
        pep_seq = "".join(protein_letters_3to1_extended.get(r.name, "X") for r in pep_res)

        inv_row = {
            "record_id": rec_id,
            "peptide_type": "cyclic",
            "pdb_id": pdb,
            "experimental_method": row["experimental_method"],
            "resolution_A": res_A if res_A is not None else "",
            "receptor_chains": ";".join(c["chain_id"] for c in chain_infos),
            "peptide_chain": pep_ch,
            "peptide_length": len(pep_res),
            "peptide_sequence": pep_seq,
            "contact_residues_lt5A": c_lt5,
            "contact_fraction_lt5A": round(c_frac, 4),
            "valid_5mer_windows": len(valid_windows),
            "receptor_uniprot_ids": ";".join(all_unips),
            "receptor_length_observed": len(all_obs_rec),
            "receptor_length_clean": len(all_clean_rec),
            "receptor_backbone_completeness": round(bb_comp, 6),
            "interface_intact": interface_intact,
            "interface_defects": ";".join(bad_interface_rec + bad_pep_res),
            "receptor_coordinate_coverage_min": round(min_cov, 6),
            "receptor_coordinate_coverage_total": round(total_cov, 6),
            "receptor_internal_breaks": rec_breaks,
            "historical_status": hist_tag,
            "homopolymer_flag": check_homopolymer(pep_seq),
            "passes_hard_filters": passed,
            "exclusion_reasons": ";".join(reasons),
            "source_receptor_path": str(prot_path.relative_to(ROOT)),
            "source_peptide_path": str(pep_path.relative_to(ROOT)),
        }
        all_rows.append(inv_row)

        if passed:
            units, bmode, norm_note = build_units_for_complex(pdb, chain_infos, seq_compare)
            if len(chain_infos) > 1:
                norm_audit_rows.append({
                    "record_id": rec_id,
                    "pdb_id": pdb,
                    "raw_chains": ";".join(c["chain_id"] for c in chain_infos),
                    "n_units_after": len(units),
                    "unit_ids": ";".join(u["unit_id"] for u in units),
                    "unit_lengths": ";".join(str(len(u["ca_sequence"])) for u in units),
                    "unit_uniprots": ";".join(",".join(u["uniprot_ids"]) for u in units),
                    "binding_mode": bmode,
                    "chain_contacts": json.dumps(chain_contacts),
                    "norm_note": norm_note,
                })
            eligible_records.append({
                **inv_row,
                "resolution_A": res_A,
                "receptor_backbone_completeness": bb_comp,
                "receptor_coordinate_coverage_min": min_cov,
                "receptor_coordinate_coverage_total": total_cov,
                "binding_mode": bmode,
                "chain_contacts_json": json.dumps(chain_contacts),
                "unit_norm_note": norm_note,
                "units": units,
            })

    return all_rows, eligible_records, norm_audit_rows


def evaluate_seq_uniprot_pair(ra, rb, seq_compare):
    ua_list, ub_list = ra["units"], rb["units"]
    na, nb = len(ua_list), len(ub_list)

    unip_a_complete = all(bool(u["uniprot_ids"]) for u in ua_list)
    unip_b_complete = all(bool(u["uniprot_ids"]) for u in ub_list)
    set_a = {x for u in ua_list for x in u["uniprot_ids"]}
    set_b = {x for u in ub_list for x in u["uniprot_ids"]}
    same_unip = unip_a_complete and unip_b_complete and bool(set_a) and (set_a == set_b)
    partial_unip_overlap = bool(set_a & set_b) and not same_unip

    mat = {}
    for i, ua in enumerate(ua_list):
        for j, ub in enumerate(ub_list):
            mat[(i, j)] = seq_compare(ua["ca_sequence"], ub["ca_sequence"])

    best_1to1 = None
    best_1to1_units = ""
    if na == nb:
        best_key = (-1, -1.0, -1.0)
        for perm in permutations(range(nb)):
            pairs = [mat[(i, j)] for i, j in enumerate(perm)]
            min_id = min(p["identity"] for p in pairs)
            min_cov_a = min(p["cov_a"] for p in pairs)
            min_cov_b = min(p["cov_b"] for p in pairs)
            min_score = min(p["score"] for p in pairs)
            passes = int(min_id >= SEQ_ID_MIN and min_cov_a >= SEQ_COV_MIN and min_cov_b >= SEQ_COV_MIN)
            key = (passes, min(min_cov_a, min_cov_b), min_id)
            if key > best_key:
                best_key = key
                best_1to1 = {
                    "pass": bool(passes),
                    "identity": min_id,
                    "cov_a": min_cov_a,
                    "cov_b": min_cov_b,
                    "score": min_score,
                }
                best_1to1_units = ";".join(f"{ua_list[i]['unit_id']}:{ub_list[j]['unit_id']}" for i, j in enumerate(perm))

    best_core = None
    best_aux = None
    for i, ua in enumerate(ua_list):
        for j, ub in enumerate(ub_list):
            p = mat[(i, j)]
            passes = p["identity"] >= SEQ_ID_MIN and p["cov_a"] >= SEQ_COV_MIN and p["cov_b"] >= SEQ_COV_MIN
            cand = (int(passes), min(p["cov_a"], p["cov_b"]), p["identity"], ua["unit_id"], ub["unit_id"], p)
            if ua["contacts_peptide"] and ub["contacts_peptide"]:
                if best_core is None or cand[:3] > best_core[:3]:
                    best_core = cand
            else:
                if best_aux is None or cand[:3] > best_aux[:3]:
                    best_aux = cand

    # Strict 1-to-1 subunit matching for graph edges; cross-stoichiometry logged for audit only
    seq_pass = bool(best_1to1 and best_1to1["pass"])
    seq_cross_core_pass = bool(na != nb and best_core and best_core[0] == 1)
    seq_aux_pass = bool(best_aux and best_aux[0] == 1)

    if best_1to1 is not None:
        seq_id = best_1to1["identity"]
        seq_cov_a = best_1to1["cov_a"]
        seq_cov_b = best_1to1["cov_b"]
        seq_score = best_1to1["score"]
        seq_units = best_1to1_units
    elif best_core is not None:
        seq_id = best_core[5]["identity"]
        seq_cov_a = best_core[5]["cov_a"]
        seq_cov_b = best_core[5]["cov_b"]
        seq_score = best_core[5]["score"]
        seq_units = f"{best_core[3]}:{best_core[4]}"
    else:
        seq_id = seq_cov_a = seq_cov_b = seq_score = 0.0
        seq_units = ""

    return {
        "record_a": ra["record_id"],
        "record_b": rb["record_id"],
        "peptide_type": ra["peptide_type"],
        "n_units_a": na,
        "n_units_b": nb,
        "same_uniprot": same_unip,
        "partial_uniprot_overlap": partial_unip_overlap,
        "seq_pass": seq_pass,
        "seq_units": seq_units,
        "seq_identity": round(seq_id, 5),
        "seq_cov_a": round(seq_cov_a, 5),
        "seq_cov_b": round(seq_cov_b, 5),
        "seq_score": round(seq_score, 1),
        "seq_cross_core_flag": seq_cross_core_pass,
        "seq_aux_only_flag": bool(seq_aux_pass and not seq_pass),
    }


def rep_sort_key(rec):
    """Interface & peptide backbone completeness (occ>0) gate first, then pure structural quality."""
    return (
        0 if rec["interface_intact"] else 1,
        float(rec["resolution_A"]),
        -float(rec["receptor_backbone_completeness"]),
        -float(rec["receptor_coordinate_coverage_min"]),
        rec["pdb_id"],
        rec["receptor_chains"],
        rec["peptide_chain"],
    )


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    seq_compare = make_blosum62_comparer()

    print("[1/4] Loading all 281 structures and verifying hard filters + interface integrity...", flush=True)
    all_rows, eligible_records, norm_audit_rows = load_all_and_filter(seq_compare)
    write_csv(OUT_DIR / "all_281_inventory.csv", all_rows)
    write_csv(OUT_DIR / "multichain_unit_normalization.csv", norm_audit_rows)

    counts = Counter(r["peptide_type"] for r in eligible_records)
    print(f"      Eligible counts: {dict(counts)} (total {len(eligible_records)})", flush=True)
    assert counts["linear"] == 124 and counts["cyclic"] == 102, f"Unexpected eligible counts: {counts}"
    defects = [r for r in eligible_records if not r["interface_intact"]]
    print(f"      Interface/peptide backbone occ<=0 defects among 226 eligible: {len(defects)}")
    for d in defects:
        print(f"        DEFECT: {d['record_id']} (res={d['resolution_A']}): {d['interface_defects']}")

    prepared_path = OUT_DIR / "prepared_units.json"
    prepared_path.write_text(json.dumps({"records": eligible_records}) + "\n")

    print("[2/4] Running all-vs-all within-class UniProt + standard BLOSUM62 (matches/aln_len)...", flush=True)
    by_id = {r["record_id"]: r for r in eligible_records}
    seq_rows = {}
    for id_a, id_b in combinations(sorted(by_id), 2):
        ra, rb = by_id[id_a], by_id[id_b]
        if ra["peptide_type"] != rb["peptide_type"]:
            continue
        seq_rows[(id_a, id_b)] = evaluate_seq_uniprot_pair(ra, rb, seq_compare)
    write_csv(OUT_DIR / "pairwise_seq_uniprot.csv", list(seq_rows.values()))

    print("[3/4] Running all-vs-all within-class TM-align (tmtools 0.3.0)...", flush=True)
    subprocess.run(
        [str(STRUCTURAL_PYTHON), "-B", str(HERE / "compare_tm.py"), str(prepared_path), "8"],
        check=True,
    )
    tm_rows = {}
    for r in read_csv(OUT_DIR / "pairwise_tm.csv"):
        tm_rows[(r["record_a"], r["record_b"])] = r

    print("[4/4] Building final connected components, audit logs, and representatives...", flush=True)
    edge_rows = []
    flag_rows = []
    for (id_a, id_b), sr in sorted(seq_rows.items()):
        tr = tm_rows[(id_a, id_b)]
        tm_status = tr["status"]
        tm_min = float(tr["tm_min"]) if tr["tm_min"] != "" else None
        tm_pass = (tm_status == "computed_1to1") and (tm_min is not None) and (tm_min > TM_MIN_GT)
        tm_cross_core_flag = (tm_status == "computed_cross_stoich_core") and (tm_min is not None) and (tm_min > TM_MIN_GT)
        tm_aux_flag = (tm_status == "computed_aux_only") and (tm_min is not None) and (tm_min > TM_MIN_GT)

        bases = []
        if sr["same_uniprot"]:
            bases.append("same_uniprot")
        if sr["seq_pass"]:
            bases.append("seq_ge30_cov70")
        if tm_pass:
            bases.append("tm_gt_0.5")

        audit_flags = []
        if sr["same_uniprot"] and (sr["seq_cov_a"] < 0.70 or sr["seq_cov_b"] < 0.70):
            audit_flags.append("same_uniprot_low_seq_cov")
        if sr["same_uniprot"] and (tm_min is None or tm_min <= 0.50):
            audit_flags.append("same_uniprot_tm_le_0.5")
        if sr["partial_uniprot_overlap"]:
            audit_flags.append("partial_uniprot_overlap")
        if sr["seq_cross_core_flag"] or tm_cross_core_flag:
            audit_flags.append("cross_stoich_core_not_merged")
        if sr["seq_aux_only_flag"] or tm_aux_flag:
            audit_flags.append("auxiliary_chain_only_not_merged")
        if sr["seq_pass"] and (tm_min is None or tm_min <= 0.50):
            audit_flags.append("seq_pass_but_tm_le_0.5")

        if audit_flags:
            flag_rows.append({
                "record_a": id_a,
                "record_b": id_b,
                "peptide_type": sr["peptide_type"],
                "in_graph": bool(bases),
                "bases": ";".join(bases),
                "audit_flags": ";".join(audit_flags),
                "unip_a": by_id[id_a]["receptor_uniprot_ids"],
                "unip_b": by_id[id_b]["receptor_uniprot_ids"],
                "chains_a": by_id[id_a]["receptor_chains"],
                "chains_b": by_id[id_b]["receptor_chains"],
                "len_a": by_id[id_a]["receptor_length_clean"],
                "len_b": by_id[id_b]["receptor_length_clean"],
                "seq_identity": sr["seq_identity"],
                "seq_cov_a": sr["seq_cov_a"],
                "seq_cov_b": sr["seq_cov_b"],
                "seq_score": sr["seq_score"],
                "tm_status": tm_status,
                "tm_min": tr["tm_min"],
                "tm_max": tr["tm_max"],
                "matched_tm_units": tr["matched_units"],
            })

        if bases:
            edge_rows.append({
                "record_a": id_a,
                "record_b": id_b,
                "peptide_type": sr["peptide_type"],
                "bases": ";".join(bases),
                "same_uniprot": sr["same_uniprot"],
                "seq_pass": sr["seq_pass"],
                "seq_identity": sr["seq_identity"],
                "seq_cov_a": sr["seq_cov_a"],
                "seq_cov_b": sr["seq_cov_b"],
                "seq_score": sr["seq_score"],
                "tm_pass": tm_pass,
                "tm_min": tr["tm_min"],
                "tm_max": tr["tm_max"],
                "tm_status": tm_status,
                "matched_tm_units": tr["matched_units"],
            })

    write_csv(OUT_DIR / "edges_final.csv", edge_rows)
    write_csv(OUT_DIR / "audit_flags_final.csv", flag_rows)

    group_rows = []
    member_rows = []
    rep_rows = []
    summary = {"generated_at": datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(), "by_type": {}}

    for ptype in ("linear", "cyclic"):
        nodes = sorted(rid for rid, r in by_id.items() if r["peptide_type"] == ptype)
        G = nx.Graph()
        G.add_nodes_from(nodes)
        for e in edge_rows:
            if e["peptide_type"] == ptype:
                tm_val = float(e["tm_min"]) if e["tm_min"] != "" else 0.0
                G.add_edge(e["record_a"], e["record_b"], weight=1.0 - tm_val, data=e)

        comps = sorted([sorted(c) for c in nx.connected_components(G)], key=lambda c: (-len(c), c[0]))
        hist_counts = Counter()
        large_groups = []
        for idx, comp in enumerate(comps, 1):
            gid = f"{ptype}_G{idx:03d}"
            ranked = sorted(comp, key=lambda rid: rep_sort_key(by_id[rid]))
            rep_id = ranked[0]
            rep_rec = by_id[rep_id]
            hist_counts[rep_rec["historical_status"]] += 1

            intra_tms = []
            missing_tm_pairs = 0
            for a, b in combinations(comp, 2):
                tr = tm_rows[(a, b) if a < b else (b, a)]
                if tr["tm_min"] != "":
                    intra_tms.append((float(tr["tm_min"]), a, b))
                else:
                    missing_tm_pairs += 1
            min_intra_tm = min(intra_tms)[0] if intra_tms else ""
            min_intra_pair = f"{min(intra_tms)[1]}--{min(intra_tms)[2]}" if intra_tms else ""

            sub = G.subgraph(comp)
            mst = nx.minimum_spanning_tree(sub, weight="weight")
            mst_desc = "; ".join(
                f"{u.split('_')[1]}-{v.split('_')[1]}({d['data']['bases']},tm={float(d['data']['tm_min']):.4f})"
                if d["data"]["tm_min"] != ""
                else f"{u.split('_')[1]}-{v.split('_')[1]}({d['data']['bases']},tm=NA)"
                for u, v, d in sorted(mst.edges(data=True))
            )

            skipped_higher_res = [
                f"{by_id[m]['pdb_id']}({by_id[m]['resolution_A']}:{by_id[m]['interface_defects']})"
                for m in comp
                if not by_id[m]["interface_intact"] and float(by_id[m]["resolution_A"]) < float(rep_rec["resolution_A"])
            ]

            group_row = {
                "group_id": gid,
                "peptide_type": ptype,
                "size": len(comp),
                "representative_id": rep_id,
                "rep_pdb": rep_rec["pdb_id"],
                "rep_resolution_A": rep_rec["resolution_A"],
                "rep_bb_comp": round(rep_rec["receptor_backbone_completeness"], 6),
                "rep_cov_min": round(rep_rec["receptor_coordinate_coverage_min"], 6),
                "rep_rec_len": rep_rec["receptor_length_clean"],
                "rep_rec_breaks": rep_rec["receptor_internal_breaks"],
                "rep_binding_mode": rep_rec["binding_mode"],
                "rep_historical_status": rep_rec["historical_status"],
                "rep_homopolymer": rep_rec["homopolymer_flag"],
                "skipped_interface_defects": ";".join(skipped_higher_res),
                "any_member_old_fl": any(by_id[m]["historical_status"] == "OLD_FL" for m in comp),
                "old_fl_members": ";".join(by_id[m]["pdb_id"] for m in ranked if by_id[m]["historical_status"] == "OLD_FL"),
                "min_intra_tm": round(min_intra_tm, 4) if min_intra_tm != "" else "",
                "min_intra_tm_pair": min_intra_pair,
                "missing_tm_pairs": missing_tm_pairs,
                "members_ranked": ";".join(
                    f"{by_id[m]['pdb_id']}({by_id[m]['resolution_A']},{by_id[m]['historical_status']}{'' if by_id[m]['interface_intact'] else ',IF_DEFECT'})"
                    for m in ranked
                ),
                "mst_edges": mst_desc,
            }
            group_rows.append(group_row)
            if len(comp) >= 3:
                large_groups.append(group_row)

            for rank_i, rid in enumerate(ranked, 1):
                r = by_id[rid]
                mrow = {
                    "group_id": gid,
                    "group_size": len(comp),
                    "rank_in_group": rank_i,
                    "is_representative": rank_i == 1,
                    "record_id": rid,
                    "peptide_type": ptype,
                    "pdb_id": r["pdb_id"],
                    "resolution_A": r["resolution_A"],
                    "interface_intact": r["interface_intact"],
                    "interface_defects": r["interface_defects"],
                    "receptor_backbone_completeness": round(r["receptor_backbone_completeness"], 6),
                    "receptor_coordinate_coverage_min": round(r["receptor_coordinate_coverage_min"], 6),
                    "receptor_coordinate_coverage_total": round(r["receptor_coordinate_coverage_total"], 6),
                    "receptor_chains": r["receptor_chains"],
                    "receptor_uniprot_ids": r["receptor_uniprot_ids"],
                    "receptor_length_clean": r["receptor_length_clean"],
                    "receptor_internal_breaks": r["receptor_internal_breaks"],
                    "binding_mode": r["binding_mode"],
                    "chain_contacts_json": r["chain_contacts_json"],
                    "peptide_chain": r["peptide_chain"],
                    "peptide_length": r["peptide_length"],
                    "peptide_sequence": r["peptide_sequence"],
                    "contact_residues_lt5A": r["contact_residues_lt5A"],
                    "contact_fraction_lt5A": r["contact_fraction_lt5A"],
                    "valid_5mer_windows": r["valid_5mer_windows"],
                    "historical_status": r["historical_status"],
                    "homopolymer_flag": r["homopolymer_flag"],
                    "source_receptor_path": r["source_receptor_path"],
                    "source_peptide_path": r["source_peptide_path"],
                }
                member_rows.append(mrow)
                if rank_i == 1:
                    rep_rows.append(mrow)

        summary["by_type"][ptype] = {
            "eligible": len(nodes),
            "groups": len(comps),
            "size_ge_3_groups": len(large_groups),
            "representatives_by_historical_status": dict(hist_counts),
        }

    write_csv(OUT_DIR / "groups_final.csv", group_rows)
    write_csv(OUT_DIR / "members_final.csv", member_rows)
    write_csv(OUT_DIR / "representatives_final.csv", rep_rows)
    (OUT_DIR / "summary_final.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("\n=== FINAL DEDUP SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print(f"Final audit flags count (not merged): {len(flag_rows)}")


if __name__ == "__main__":
    main()
