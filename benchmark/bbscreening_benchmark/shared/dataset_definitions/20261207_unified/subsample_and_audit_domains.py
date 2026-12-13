"""Locked stratified subsampling (linear 92 -> 50 + 42 held-out) and >300 aa domain/12A audit."""

from __future__ import annotations

from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import platform
import random
import sys
import urllib.error
import urllib.request

from Bio.Data.PDBData import protein_letters_3to1_extended
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))

from benchmark_common import STANDARD_AA3_TO_AA1, heavy_atoms, read_structure
from prepare_cyclic import nearest_distances
from receptor_inputs import receptor_sasa

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
REP_CSV = OUT_DIR / "representatives_final.csv"
BUDGET_CSV = OUT_DIR / "reuse_and_budget_final.csv"

SEED = 1729
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}

# Exact 8-stratum order & proportional integer quotas for N = 50 from N_total = 92
STRATA_ORDER = [
    ("5-8", "<=300", 14),
    ("5-8", ">300", 4),
    ("9-12", "<=300", 11),
    ("9-12", ">300", 4),
    ("13-16", "<=300", 8),
    ("13-16", ">300", 2),
    ("17-20", "<=300", 6),
    ("17-20", ">300", 1),
]


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows, columns=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=columns or list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def pep_len_bin(length: int) -> str:
    if 5 <= length <= 8:
        return "5-8"
    if 9 <= length <= 12:
        return "9-12"
    if 13 <= length <= 16:
        return "13-16"
    if 17 <= length <= 20:
        return "17-20"
    raise ValueError(f"Unexpected peptide length: {length}")


def rec_len_bin(length: int) -> str:
    return "<=300" if length <= 300 else ">300"


def bb_complete(residue) -> bool:
    ha = heavy_atoms(residue)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def fetch_json(url: str, timeout: float = 15.0):
    req = urllib.request.Request(url, headers={"User-Agent": "AFscreening-BenchmarkAudit/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        return {"_error": f"HTTP {e.code}"}
    except Exception as e:
        return {"_error": str(e)}


def parse_pdbe_mappings(pdb_lower: str, rec_chains: list[str], source_chain_map: dict[str, str]):
    """Query PDBe SIFTS for CATH, Pfam, SCOP, and molecule titles."""
    out = {}
    for db in ("cath", "pfam", "scop"):
        url = f"https://www.ebi.ac.uk/pdbe/api/mappings/{db}/{pdb_lower}"
        raw = fetch_json(url)
        if not raw or "_error" in raw:
            out[db] = raw
            continue
        entry = raw.get(pdb_lower, {}).get(db.upper(), {})
        domains = []
        for dom_id, info in entry.items():
            dom_name = info.get("name") or info.get("identifier") or info.get("description") or ""
            topology = info.get("topology") or info.get("homologous_superfamily") or ""
            for m in info.get("mappings", []):
                ch = m.get("chain_id")
                if ch not in rec_chains:
                    continue
                s = m.get("start", {})
                e = m.get("end", {})
                domains.append({
                    "id": dom_id,
                    "name": dom_name,
                    "topology": topology,
                    "domain_instance": m.get("domain") or m.get("segment_id"),
                    "chain_id": ch,
                    "author_start": s.get("author_residue_number"),
                    "author_start_ins": (s.get("author_insertion_code") or "").strip(),
                    "author_end": e.get("author_residue_number"),
                    "author_end_ins": (e.get("author_insertion_code") or "").strip(),
                    "unp_start": s.get("residue_number"),
                    "unp_end": e.get("residue_number"),
                })
        out[db] = domains

    mol_raw = fetch_json(f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/{pdb_lower}")
    mol_info = []
    if mol_raw and "_error" not in mol_raw:
        for ent in mol_raw.get(pdb_lower, []):
            in_chains = [c for c in ent.get("in_chains", []) if c in rec_chains]
            if in_chains:
                mol_info.append({
                    "entity_id": ent.get("entity_id"),
                    "chains": in_chains,
                    "molecule_name": ent.get("molecule_name"),
                    "length": ent.get("length"),
                })
    out["molecules"] = mol_info
    return out


def audit_large_target(rep: dict) -> dict:
    pdb_id = rep["pdb_id"].upper()
    pdb_lower = pdb_id.lower()
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    pep_chain = rep["peptide_chain"]

    rec_model = read_structure(rec_path)[0]
    pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
    pep_res = [r for r in pep_model[pep_chain] if not r.is_water()]

    clean_items = []
    for cid in rec_chains:
        for r in rec_model[cid]:
            if r.is_water() or not (r.name in protein_letters_3to1_extended or r.het_flag == "A"):
                continue
            if bb_complete(r) and r.name in STANDARD_AA3_TO_AA1:
                clean_items.append((cid, r))

    dists = nearest_distances([r for _, r in clean_items], pep_res)
    sasa = receptor_sasa(rec_path, rec_chains, SASA_CFG)

    # Identify physical chain breaks (C-N > 2.0 A) within each chain
    breaks = []
    for idx in range(1, len(clean_items)):
        c0, r0 = clean_items[idx - 1]
        c1, r1 = clean_items[idx]
        if c0 == c1:
            cn_dist = heavy_atoms(r0)["C"].pos.dist(heavy_atoms(r1)["N"].pos)
            if cn_dist > 2.0:
                breaks.append({
                    "chain": c0,
                    "left_idx": idx,
                    "right_idx": idx + 1,
                    "left_author": f"{r0.seqid.num}{str(r0.seqid.icode).strip()}",
                    "right_author": f"{r1.seqid.num}{str(r1.seqid.icode).strip()}",
                    "cn_dist_A": round(float(cn_dist), 2),
                })

    # Per-chain residue stats
    chain_summaries = {}
    prot12_records = []
    hot5_records = []
    for idx, ((cid, r), d) in enumerate(zip(clean_items, dists), 1):
        icode = str(r.seqid.icode).strip()
        sv = sasa[(cid, r.seqid.num, icode)]
        author_num = int(r.seqid.num)
        label = f"{cid}:{author_num}{icode}"
        rec = {
            "idx_1based": idx,
            "chain": cid,
            "author_num": author_num,
            "icode": icode,
            "label": label,
            "aa": STANDARD_AA3_TO_AA1[r.name],
            "dist_A": round(float(d), 3),
            "sasa_A2": round(float(sv), 3),
        }
        if cid not in chain_summaries:
            chain_summaries[cid] = {
                "count": 0,
                "first_author": author_num,
                "last_author": author_num,
                "min_dist_A": 999.0,
                "n_le5": 0,
                "n_hot5": 0,
                "n_le12": 0,
                "le12_min_author": None,
                "le12_max_author": None,
                "le12_min_idx": None,
                "le12_max_idx": None,
            }
        cs = chain_summaries[cid]
        cs["count"] += 1
        cs["last_author"] = author_num
        cs["min_dist_A"] = min(cs["min_dist_A"], float(d))
        if d <= 5.0:
            cs["n_le5"] += 1
            if sv > 0:
                cs["n_hot5"] += 1
                hot5_records.append(rec)
        if d <= 12.0:
            cs["n_le12"] += 1
            prot12_records.append(rec)
            if cs["le12_min_author"] is None:
                cs["le12_min_author"] = author_num
                cs["le12_min_idx"] = idx
            cs["le12_max_author"] = author_num
            cs["le12_max_idx"] = idx

    # Contiguous 12 A clusters (merged if gap <= 10 residues within same chain)
    prot12_clusters = []
    for rec in prot12_records:
        if (
            not prot12_clusters
            or prot12_clusters[-1]["chain"] != rec["chain"]
            or rec["idx_1based"] - prot12_clusters[-1]["end_idx"] > 15
        ):
            prot12_clusters.append({
                "chain": rec["chain"],
                "start_idx": rec["idx_1based"],
                "end_idx": rec["idx_1based"],
                "start_author": rec["author_num"],
                "end_author": rec["author_num"],
                "count": 1,
                "min_dist_A": rec["dist_A"],
            })
        else:
            cl = prot12_clusters[-1]
            cl["end_idx"] = rec["idx_1based"]
            cl["end_author"] = rec["author_num"]
            cl["count"] += 1
            cl["min_dist_A"] = min(cl["min_dist_A"], rec["dist_A"])

    # Query PDBe SIFTS for CATH/Pfam/SCOP
    pdbe = parse_pdbe_mappings(pdb_lower, rec_chains, {})

    # Map protected <=12A residues to CATH / Pfam / SCOP domains
    def map_domains(dom_list):
        if not isinstance(dom_list, list):
            return dom_list
        # Group discontinuous segments by (chain_id, id, domain_instance)
        grouped = defaultdict(list)
        for d in dom_list:
            key = (d["chain_id"], d["id"], str(d.get("domain_instance") or ""))
            grouped[key].append(d)
        results = []
        for (ch, did, dinst), segs in sorted(grouped.items()):
            segs = sorted(segs, key=lambda x: (x["author_start"] if x["author_start"] is not None else -999999))
            n_res = 0
            n_le12 = 0
            n_hot5 = 0
            min_d = 999.0
            for (cid, r), dist in zip(clean_items, dists):
                if cid != ch:
                    continue
                anum = int(r.seqid.num)
                if any(
                    s["author_start"] is not None
                    and s["author_end"] is not None
                    and s["author_start"] <= anum <= s["author_end"]
                    for s in segs
                ):
                    n_res += 1
                    min_d = min(min_d, float(dist))
                    if dist <= 12.0:
                        n_le12 += 1
                    if dist <= 5.0 and sasa[(cid, r.seqid.num, str(r.seqid.icode).strip())] > 0:
                        n_hot5 += 1
            results.append({
                "chain": ch,
                "domain_id": did,
                "domain_instance": dinst,
                "name": segs[0]["name"],
                "topology": segs[0]["topology"],
                "segments": [f"{s['author_start']}-{s['author_end']}" for s in segs],
                "n_obs_res": n_res,
                "n_prot12": n_le12,
                "n_hot5": n_hot5,
                "min_dist_A": round(min_d, 2) if n_res else None,
            })
        return results

    cath_mapped = map_domains(pdbe.get("cath"))
    pfam_mapped = map_domains(pdbe.get("pfam"))
    scop_mapped = map_domains(pdbe.get("scop"))

    # Check how many <=12A residues are NOT covered by any CATH domain
    cath_uncovered_12 = []
    if isinstance(pdbe.get("cath"), list) and pdbe["cath"]:
        for rec in prot12_records:
            covered = any(
                m["chain_id"] == rec["chain"]
                and m["author_start"] is not None
                and m["author_end"] is not None
                and m["author_start"] <= rec["author_num"] <= m["author_end"]
                for m in pdbe["cath"]
            )
            if not covered:
                cath_uncovered_12.append(f"{rec['label']}({rec['dist_A']}A)")

    return {
        "record_id": rep["record_id"],
        "group_id": rep["group_id"],
        "peptide_type": rep["peptide_type"],
        "pdb_id": pdb_id,
        "resolution_A": float(rep["resolution_A"]),
        "receptor_chains": rep["receptor_chains"],
        "receptor_length_clean": int(rep["receptor_length_clean"]),
        "binding_mode": rep["binding_mode"],
        "historical_status": rep["historical_status"],
        "peptide_length": int(rep["peptide_length"]),
        "n_breaks": len(breaks),
        "breaks": breaks,
        "n_hot5": len(hot5_records),
        "n_prot12": len(prot12_records),
        "chain_summaries": chain_summaries,
        "prot12_clusters": prot12_clusters,
        "molecules": pdbe.get("molecules"),
        "cath_domains": cath_mapped,
        "cath_uncovered_prot12": cath_uncovered_12,
        "pfam_domains": pfam_mapped,
        "scop_domains": scop_mapped,
    }


def main():
    rep_bytes = REP_CSV.read_bytes()
    rep_sha256 = hashlib.sha256(rep_bytes).hexdigest()
    reps = read_csv(REP_CSV)
    budget_map = {r["record_id"]: r for r in read_csv(BUDGET_CSV)}

    linear_reps = [r for r in reps if r["peptide_type"] == "linear"]
    cyclic_reps = [r for r in reps if r["peptide_type"] == "cyclic"]
    assert len(linear_reps) == 92, f"Expected 92 linear reps, got {len(linear_reps)}"
    assert len(cyclic_reps) == 22, f"Expected 22 cyclic reps, got {len(cyclic_reps)}"

    # Group linear reps into the 8 strata, sorted deterministically by group_id
    strata_bins = defaultdict(list)
    for r in linear_reps:
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(int(r["receptor_length_clean"]))
        strata_bins[(pb, rb)].append(r)

    rng = random.Random(SEED)
    primary_linear_ids = set()
    strata_report = []

    for pb, rb, quota in STRATA_ORDER:
        members = sorted(strata_bins[(pb, rb)], key=lambda x: x["group_id"])
        assert len(members) >= quota, f"Stratum {(pb, rb)} has {len(members)} < {quota}"
        chosen = rng.sample(members, quota)
        chosen_ids = {c["record_id"] for c in chosen}
        primary_linear_ids.update(chosen_ids)
        strata_report.append({
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "population_N": len(members),
            "target_n": quota,
            "expected_exact": round(50.0 * len(members) / 92.0, 4),
            "sampled_record_ids": [c["record_id"] for c in sorted(chosen, key=lambda x: x["group_id"])],
            "held_out_record_ids": [m["record_id"] for m in members if m["record_id"] not in chosen_ids],
        })

    assert len(primary_linear_ids) == 50

    # Save linear_92_split.csv and primary_72_cohort.csv
    linear_split_rows = []
    primary_72_rows = []
    for r in sorted(linear_reps, key=lambda x: x["group_id"]):
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(int(r["receptor_length_clean"]))
        split = "primary" if r["record_id"] in primary_linear_ids else "held_out"
        b = budget_map[r["record_id"]]
        row = {
            **r,
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "stratum": f"{pb}|{rb}",
            "split": split,
            "hotspots_5A_pre_crop": b["hotspots"],
            "reuse_verified_5A_full_length": b["reuse_verified"],
        }
        linear_split_rows.append(row)
        if split == "primary":
            primary_72_rows.append(row)

    for r in sorted(cyclic_reps, key=lambda x: x["group_id"]):
        pb = pep_len_bin(int(r["peptide_length"]))
        rb = rec_len_bin(int(r["receptor_length_clean"]))
        b = budget_map[r["record_id"]]
        primary_72_rows.append({
            **r,
            "peptide_length_bin": pb,
            "receptor_length_bin": rb,
            "stratum": f"{pb}|{rb}",
            "split": "primary",
            "hotspots_5A_pre_crop": b["hotspots"],
            "reuse_verified_5A_full_length": b["reuse_verified"],
        })

    assert len(primary_72_rows) == 72

    write_csv(OUT_DIR / "linear_92_split.csv", linear_split_rows)
    write_csv(OUT_DIR / "primary_72_cohort.csv", primary_72_rows)

    # Descriptive balance stats between primary (50) and held-out (42)
    def describe(rows):
        return {
            "count": len(rows),
            "old_fl": sum(1 for r in rows if r["historical_status"] == "OLD_FL"),
            "old_crop": sum(1 for r in rows if r["historical_status"] == "OLD_CROP"),
            "new": sum(1 for r in rows if r["historical_status"] == "NEW"),
            "with_internal_breaks": sum(1 for r in rows if int(r["receptor_internal_breaks"]) > 0),
            "homopolymer_flagged": [r["pdb_id"] for r in rows if r["homopolymer_flag"]],
            "gt_300aa": sum(1 for r in rows if int(r["receptor_length_clean"]) > 300),
            "ge_500aa": [f"{r['pdb_id']}({r['receptor_length_clean']})" for r in rows if int(r["receptor_length_clean"]) >= 500],
            "hotspots_5A_sum": sum(int(r["hotspots_5A_pre_crop"]) for r in rows),
            "peptide_bins": dict(Counter(r["peptide_length_bin"] for r in rows)),
        }

    lin_primary = [r for r in linear_split_rows if r["split"] == "primary"]
    lin_heldout = [r for r in linear_split_rows if r["split"] == "held_out"]
    cyc_primary = [r for r in primary_72_rows if r["peptide_type"] == "cyclic"]

    manifest = {
        "parent_table": str(REP_CSV.relative_to(ROOT)),
        "parent_table_sha256": rep_sha256,
        "python_version": platform.python_version(),
        "rng_algorithm": "random.Random(seed).sample(sorted_members, quota) [MT19937, without replacement]",
        "seed": SEED,
        "sort_key_within_stratum": "group_id ascending",
        "strata_order": [f"{pb}|{rb} -> {q}" for pb, rb, q in STRATA_ORDER],
        "strata_report": strata_report,
        "balance_summary": {
            "linear_primary_50": describe(lin_primary),
            "linear_held_out_42": describe(lin_heldout),
            "cyclic_primary_22": describe(cyc_primary),
        },
    }
    (OUT_DIR / "cohort_72_sampling_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False))

    print("=== SAMPLING COMPLETE ===", flush=True)
    print(json.dumps(manifest["balance_summary"], indent=2, ensure_ascii=False), flush=True)

    # Audit all >300 aa targets in primary 72 cohort (11 linear + 7 cyclic = 18)
    large_targets = [r for r in primary_72_rows if int(r["receptor_length_clean"]) > 300]
    large_targets.sort(key=lambda x: (x["peptide_type"], int(x["receptor_length_clean"]), x["pdb_id"]))
    print(f"\n=== AUDITING {len(large_targets)} TARGETS > 300 aa IN PRIMARY 72 COHORT ===", flush=True)

    audits = []
    summary_rows = []
    for r in large_targets:
        print(f"Auditing {r['record_id']} ({r['receptor_length_clean']} aa, chains={r['receptor_chains']})...", flush=True)
        res = audit_large_target(r)
        audits.append(res)
        cath_str = "; ".join(
            f"{d['chain']}:{d['domain_id']}[{','.join(d['segments'])}](n={d['n_obs_res']},12A={d['n_prot12']},5A={d['n_hot5']},minD={d['min_dist_A']})"
            for d in (res["cath_domains"] or [])
        ) if isinstance(res["cath_domains"], list) else str(res["cath_domains"])
        pfam_str = "; ".join(
            f"{d['chain']}:{d['domain_id']}[{','.join(d['segments'])}](n={d['n_obs_res']},12A={d['n_prot12']},minD={d['min_dist_A']})"
            for d in (res["pfam_domains"] or [])
        ) if isinstance(res["pfam_domains"], list) else str(res["pfam_domains"])
        cl_str = "; ".join(
            f"{c['chain']}:{c['start_author']}-{c['end_author']}(n={c['count']},min={c['min_dist_A']}A)"
            for c in res["prot12_clusters"]
        )
        mol_str = "; ".join(
            f"{','.join(m['chains'])}:{'/'.join(m['molecule_name'] or [])}"
            for m in (res["molecules"] or [])
        )
        summary_rows.append({
            "record_id": res["record_id"],
            "pdb_id": res["pdb_id"],
            "peptide_type": res["peptide_type"],
            "receptor_chains": res["receptor_chains"],
            "receptor_length_clean": res["receptor_length_clean"],
            "binding_mode": res["binding_mode"],
            "historical_status": res["historical_status"],
            "n_breaks": res["n_breaks"],
            "n_hot5": res["n_hot5"],
            "n_prot12": res["n_prot12"],
            "prot12_clusters": cl_str,
            "cath_domains": cath_str,
            "cath_uncovered_prot12": ";".join(res["cath_uncovered_prot12"]),
            "pfam_domains": pfam_str,
            "molecules": mol_str,
        })

    (OUT_DIR / "domain_audit_18_targets.json").write_text(json.dumps(audits, indent=2, ensure_ascii=False))
    write_csv(OUT_DIR / "domain_audit_18_targets.csv", summary_rows)
    print("\nSaved domain_audit_18_targets.json and domain_audit_18_targets.csv", flush=True)


if __name__ == "__main__":
    main()
