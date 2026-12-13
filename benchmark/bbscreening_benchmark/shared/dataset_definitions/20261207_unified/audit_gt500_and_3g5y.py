"""Audit all >500 aa targets (esp. 2P1O, 6EJ7, 6G5G) and verify 3G5Y (Fv 221 aa) 3-model + 3-10mer disk reuse."""

from __future__ import annotations

from collections import defaultdict
import csv
import json
from pathlib import Path
import sys
import urllib.request

from Bio.Data.PDBData import protein_letters_3to1_extended
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model"))

from benchmark_common import (
    STANDARD_AA3_TO_AA1,
    backbone_residues,
    choose_hotspot_atoms,
    heavy_atoms,
    heavy_xyz,
    read_structure,
)
from prepare_cyclic import nearest_distances
from receptor_inputs import receptor_sasa

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"
SASA_CFG = {"sasa_probe_radius_A": 1.4, "sasa_sphere_points": 100}
HYDROPHOBIC = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}


def read_csv(path: Path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def bb_complete(r):
    ha = heavy_atoms(r)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def fetch_pdbe_domains(pdb_lower: str, chains: list[str]) -> dict:
    out = {}
    for ep in ("cath", "cath_b", "scop2", "pfam", "interpro"):
        url = f"https://www.ebi.ac.uk/pdbe/api/mappings/{ep}/{pdb_lower}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "AFscreening-Audit/1.0"})
            with urllib.request.urlopen(req, timeout=15) as resp:
                d = json.loads(resp.read().decode("utf-8"))
            inner = next(iter(d.get(pdb_lower, {}).values()), {})
            items = []
            for dom_id, info in inner.items():
                name = info.get("name") or info.get("identifier") or ""
                for m in info.get("mappings", []):
                    if m.get("chain_id") in chains:
                        s, e = m.get("start", {}), m.get("end", {})
                        items.append({
                            "id": dom_id,
                            "name": name,
                            "chain": m.get("chain_id"),
                            "auth_start": s.get("author_residue_number"),
                            "auth_end": e.get("author_residue_number"),
                            "seq_start": s.get("residue_number"),
                            "seq_end": e.get("residue_number"),
                        })
            out[ep] = items
        except Exception as exc:
            out[ep] = f"ERR:{exc}"
    try:
        req = urllib.request.Request(
            f"https://www.ebi.ac.uk/pdbe/api/pdb/entry/molecules/{pdb_lower}",
            headers={"User-Agent": "AFscreening-Audit/1.0"},
        )
        with urllib.request.urlopen(req, timeout=15) as resp:
            mol = json.loads(resp.read().decode("utf-8"))
        out["molecules"] = [
            {"chains": [c for c in ent.get("in_chains", []) if c in chains], "name": ent.get("molecule_name"), "len": ent.get("length")}
            for ent in mol.get(pdb_lower, [])
            if any(c in chains for c in ent.get("in_chains", []))
        ]
    except Exception as exc:
        out["molecules"] = f"ERR:{exc}"
    return out


def cross_cut_metrics(clean_items, keep_mask: np.ndarray, dists_pep: np.ndarray, hot5_mask: np.ndarray) -> dict:
    """Compute Cα<=8A (|i-j|>4), heavy-atom<4.5A (|i-j|>2), exposed hydrophobic count, and distances."""
    n = len(clean_items)
    ca_xyz = np.asarray([
        [heavy_atoms(r)["CA"].pos.x, heavy_atoms(r)["CA"].pos.y, heavy_atoms(r)["CA"].pos.z]
        for _, r in clean_items
    ])
    kept_idx = np.flatnonzero(keep_mask)
    drop_idx = np.flatnonzero(~keep_mask)
    if len(drop_idx) == 0:
        return {"kept": len(kept_idx), "dropped": 0}

    # Cα<=8A pairs (excluding same-chain |i-j|<=4)
    ca_pairs = 0
    ca_touch_kept = set()
    d_ca = np.linalg.norm(ca_xyz[kept_idx][:, None, :] - ca_xyz[drop_idx][None, :, :], axis=-1)
    for ii, ki in enumerate(kept_idx):
        ck = clean_items[ki][0]
        for jj, dj in enumerate(drop_idx):
            if d_ca[ii, jj] <= 8.0:
                if ck == clean_items[dj][0] and abs(int(ki) - int(dj)) <= 4:
                    continue
                ca_pairs += 1
                ca_touch_kept.add(int(ki))

    # Heavy-atom <4.5A residue pairs (excluding same-chain |i-j|<=2)
    h_xyz_list = [heavy_xyz([r]) for _, r in clean_items]
    ha_res_pairs = 0
    ha_atom_pairs = 0
    ha_touch_kept = set()
    # Pre-filter with Cα <= 15 A for speed
    for ii, ki in enumerate(kept_idx):
        ck = clean_items[ki][0]
        xk = h_xyz_list[ki]
        near_j = np.flatnonzero(d_ca[ii] <= 15.0)
        for jj in near_j:
            dj = int(drop_idx[jj])
            if ck == clean_items[dj][0] and abs(int(ki) - dj) <= 2:
                continue
            xd = h_xyz_list[dj]
            dd = np.linalg.norm(xk[:, None, :] - xd[None, :, :], axis=-1)
            cnt = int(np.sum(dd < 4.5))
            if cnt > 0:
                ha_res_pairs += 1
                ha_atom_pairs += cnt
                ha_touch_kept.add(int(ki))

    exposed_hydro = sum(1 for ki in ha_touch_kept if clean_items[ki][1].name in HYDROPHOBIC)
    # Distance from deleted residues to native peptide and to H5 hotspots
    min_drop_pep = float(dists_pep[drop_idx].min())
    lost_12 = int(np.sum(dists_pep[drop_idx] <= 12.0))
    lost_5 = int(np.sum(dists_pep[drop_idx] <= 5.0))

    hot_xyz = np.vstack([h_xyz_list[i] for i in np.flatnonzero(hot5_mask)])
    drop_xyz = np.vstack([h_xyz_list[i] for i in drop_idx])
    # Min heavy-atom dist from any dropped residue to any H5 hotspot residue
    from scipy.spatial import cKDTree
    min_drop_h5 = float(cKDTree(hot_xyz).query(drop_xyz, workers=1)[0].min())

    return {
        "kept": int(len(kept_idx)),
        "dropped": int(len(drop_idx)),
        "lost_12A": lost_12,
        "lost_5A": lost_5,
        "cross_ca_le8A_pairs": ca_pairs,
        "cross_ca_touching_kept": len(ca_touch_kept),
        "cross_ha_lt4p5A_res_pairs": ha_res_pairs,
        "cross_ha_lt4p5A_atom_pairs": ha_atom_pairs,
        "exposed_kept_res": len(ha_touch_kept),
        "exposed_hydrophobic": exposed_hydro,
        "min_drop_to_pep_A": round(min_drop_pep, 2),
        "min_drop_to_H5_A": round(min_drop_h5, 2),
    }


def scan_single_cuts(clean_items, dists_pep: np.ndarray, min_chunk: int = 50):
    n = len(clean_items)
    ca_xyz = np.asarray([
        [heavy_atoms(r)["CA"].pos.x, heavy_atoms(r)["CA"].pos.y, heavy_atoms(r)["CA"].pos.z]
        for _, r in clean_items
    ])
    dmat = np.linalg.norm(ca_xyz[:, None, :] - ca_xyz[None, :, :], axis=-1)
    idx = np.arange(n)
    non_local = (dmat <= 8.0) & (np.abs(idx[:, None] - idx[None, :]) > 4)
    nums = [int(r.seqid.num) for _, r in clean_items]
    cands = []
    for cut in range(min_chunk, n - min_chunk + 1):
        cross = int(non_local[:cut, cut:].sum())
        l12 = int(np.sum(dists_pep[:cut] <= 12.0))
        r12 = int(np.sum(dists_pep[cut:] <= 12.0))
        lmin = round(float(dists_pep[:cut].min()), 2)
        rmin = round(float(dists_pep[cut:].min()), 2)
        cands.append((cross, cut, nums[cut - 1], nums[cut], l12, r12, lmin, rmin))
    cands.sort(key=lambda x: x[0])
    top = []
    for c in cands:
        if all(abs(c[1] - t[1]) > 15 for t in top):
            top.append(c)
        if len(top) >= 8:
            break
    # Also top cuts where one side has 0 residues <=12A and retained side <=500
    valid_le500 = []
    for c in cands:
        cross, cut, la, ra, l12, r12, lmin, rmin = c
        if (l12 == 0 and (n - cut) <= 500) or (r12 == 0 and cut <= 500):
            if all(abs(cut - t[1]) > 15 for t in valid_le500):
                valid_le500.append(c)
            if len(valid_le500) >= 5:
                break
    return top, valid_le500


def load_rep_structure(rep):
    rec_path = ROOT / rep["source_receptor_path"]
    pep_path = ROOT / rep["source_peptide_path"]
    rec_chains = rep["receptor_chains"].split(";")
    rec_model = read_structure(rec_path)[0]
    pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
    pep_res = [r for r in pep_model[rep["peptide_chain"]] if not r.is_water()]
    clean_items = []
    for cid in rec_chains:
        for r in rec_model[cid]:
            if r.is_water() or not (r.name in protein_letters_3to1_extended or r.het_flag == "A"):
                continue
            if bb_complete(r) and r.name in STANDARD_AA3_TO_AA1:
                clean_items.append((cid, r))
    dists = nearest_distances([r for _, r in clean_items], pep_res)
    sasa = receptor_sasa(rec_path, rec_chains, SASA_CFG)
    hot5_mask = np.array([
        (d <= 5.0 and sasa[(cid, r.seqid.num, str(r.seqid.icode).strip())] > 0)
        for (cid, r), d in zip(clean_items, dists)
    ], dtype=bool)
    return clean_items, pep_res, dists, sasa, hot5_mask


def verify_3g5y_disk_reuse(rep_3g5y):
    print("\n================ VERIFYING 3G5Y (Fv A:1-106; B:1-115, 221 aa) DISK REUSE ================")
    clean_items, pep_res, dists, sasa, hot5_mask = load_rep_structure(rep_3g5y)
    keep = np.array([
        (ch == "A" and 1 <= int(r.seqid.num) <= 106) or (ch == "B" and 1 <= int(r.seqid.num) <= 115)
        for ch, r in clean_items
    ], dtype=bool)
    metrics = cross_cut_metrics(clean_items, keep, dists, hot5_mask)
    print("3G5Y Fv (A:1-106; B:1-115) cross-cut metrics:", json.dumps(metrics))

    src_kept = [r for (_, r), k in zip(clean_items, keep) if k]
    pep_xyz = heavy_xyz(pep_res)
    fresh_hot = {}
    for (ch, r), d, is_h, k in zip(clean_items, dists, hot5_mask, keep):
        if is_h:
            assert k, f"Hotspot {ch}:{r.seqid.num} outside Fv!"
            rule, atoms = choose_hotspot_atoms(r, pep_xyz, 5.0)
            fresh_hot[(ch, str(r.seqid.num) + str(r.seqid.icode).strip())] = (rule, atoms)

    # Check both historical prepared receptor inputs (20261117 & 20261123)
    for label, inp_dir in [
        ("20261117_cyclic_dataset", ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs"),
        ("20261123_rfd4_sidechain_fixed_cyclic", ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261123_rfd4_sidechain_fixed_cyclic/inputs"),
    ]:
        hrows = [r for r in read_csv(inp_dir / "hotspots_mapping.csv") if r["complex_id"].upper() == "3G5Y"]
        inp_pdb = inp_dir / "3g5y/receptor.pdb"
        if not inp_pdb.exists():
            inp_pdb = Path(hrows[0]["receptor_pdb"])
        inp_m = read_structure(inp_pdb)[0]
        inp_rec = [r for ch in inp_m for r in backbone_residues(ch)]
        coord_diff = float(np.max(np.abs(heavy_xyz(src_kept) - heavy_xyz(inp_rec)))) if len(src_kept) == len(inp_rec) else 999.0
        hist_hot = {(r["source_chain"], str(r["source_residue"]).strip()): (r["hotspot_rule"], r["hotspot_atoms"]) for r in hrows}
        hot_exact = (hist_hot == fresh_hot)
        print(f"  Input [{label}]: n_res={len(inp_rec)} (expected {len(src_kept)}), max_coord_diff={coord_diff:.6f} A, n_hot={len(hist_hot)}, exact_hot_atoms_match={hot_exact}")
        if not hot_exact:
            for k in sorted(set(hist_hot) | set(fresh_hot)):
                if hist_hot.get(k) != fresh_hot.get(k):
                    print(f"    DIFF {k}: hist={hist_hot.get(k)} vs fresh={fresh_hot.get(k)}")

    # Check 3-model 5-mer comparison provenance + raw dirs
    meta = json.loads((ROOT / "runs/rfdscreening/bbscreening_benchmark/comparisons/20261124_rfd_rfd4_boltzgen/cyclic/metadata.json").read_text())
    raw_dirs = {
        "RFD": ROOT / "runs/rfdscreening/bbscreening_benchmark/rfd/20261117_cyclic_5mer/results/3g5y",
        "RFD4_k16": ROOT / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_cyclic_5mer_bb_ca_tsr_k16/results/3g5y",
        "BoltzGen": ROOT / "runs/rfdscreening/bbscreening_benchmark/boltzgen/20261117_cyclic_5mer/results/3g5y",
    }
    h_rfd_rows = [r for r in read_csv(ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs/hotspots_mapping.csv") if r["complex_id"].upper() == "3G5Y"]
    rfd_hids = sorted(r["hotspot_id"] for r in h_rfd_rows)
    for arm in ("RFD", "RFD4_k16", "BoltzGen"):
        prov = next((p for p in meta["arms"][arm]["provenance"] if p["target"].upper() == "3G5Y"), None)
        npz_p = Path(prov["original_npz"]) if prov else None
        z = np.load(npz_p, allow_pickle=True) if (npz_p and npz_p.exists()) else None
        z_hids = sorted(str(x) for x in z["hotspot_id"]) if z is not None else []
        ok_shape = (z is not None and z_hids == rfd_hids and z["rmsd_A"].shape[:2] == (len(rfd_hids), 100))
        n_ok = int(np.sum(z["status"] == "ok")) if z is not None else 0
        n_tot = int(z["status"].size) if z is not None else 0
        n_geom = int(np.sum(z["geometry_status"] == "passed")) if (z is not None and "geometry_status" in z.files) else -1
        print(f"  5-mer [{arm}]: raw_dir_exists={raw_dirs[arm].exists()}, npz_ok={ok_shape}, ok={n_ok}/{n_tot}, geom_pass={n_geom}")

    # Check RFD4 3-10 mer all 8 lengths
    for L in range(3, 11):
        date_tag = "20261122" if L <= 8 else "20261126"
        res_dir = ROOT / f"runs/rfdscreening/bbscreening_benchmark/rfd4/{date_tag}_cyclic_{L}mer_bb_ca_tsr_k16/results/3g5y"
        files = list(res_dir.rglob("*_generated.cif*")) if res_dir.exists() else []
        print(f"  RFD4 {L}-mer: dir_exists={res_dir.exists()}, files={len(files)}/{len(fresh_hot)*100}")


def main():
    reps = read_csv(OUT_DIR / "representatives_final.csv")
    gt500 = [r for r in reps if int(r["receptor_length_clean"]) > 500]
    print(f"Total representatives in pool: {len(reps)}; >500 aa count: {len(gt500)}")
    for r in gt500:
        print(f"  {r['record_id']} ({r['peptide_type']}, L={r['receptor_length_clean']}, chains={r['receptor_chains']}, pepL={r['peptide_length']}, hist={r['historical_status']})")

    # Deep audit of 2P1O, 6EJ7, and 6G5G (I864 vs I860 vs 863)
    audit_out = {}
    for pid in ("2P1O", "6EJ7", "6G5G"):
        rep = next(r for r in reps if r["pdb_id"].upper() == pid)
        print(f"\n================ DEEP AUDIT: {rep['record_id']} (L={rep['receptor_length_clean']}, chains={rep['receptor_chains']}, breaks={rep['receptor_internal_breaks']}) ================")
        clean_items, pep_res, dists, sasa, hot5_mask = load_rep_structure(rep)
        chains = rep["receptor_chains"].split(";")
        pdbe = fetch_pdbe_domains(pid.lower(), chains)
        nums = [int(r.seqid.num) for _, r in clean_items]
        print(f"  Author num range: {nums[0]}..{nums[-1]}, n_clean={len(clean_items)}, n_hot5={int(hot5_mask.sum())}, n_le12={int((dists<=12).sum())}, minD={dists.min():.2f}A")
        print(f"  Molecules: {pdbe.get('molecules')}")
        for ep in ("cath", "cath_b", "pfam", "interpro"):
            val = pdbe.get(ep)
            if isinstance(val, list) and val:
                print(f"  PDBe {ep}:")
                for item in val:
                    # count residues and <=12A in this domain
                    a1, a2 = item["auth_start"], item["auth_end"]
                    if a1 is not None and a2 is not None:
                        m = np.array([ch == item["chain"] and a1 <= int(r.seqid.num) <= a2 for ch, r in clean_items])
                        n_m = int(m.sum())
                        n12 = int(np.sum(m & (dists <= 12.0)))
                        n5 = int(np.sum(m & hot5_mask))
                        md = round(float(dists[m].min()), 2) if n_m else None
                    else:
                        n_m = n12 = n5 = 0
                        md = None
                    print(f"    {item['id']} ({item['name']}) auth:{a1}-{a2} seq:{item['seq_start']}-{item['seq_end']} | obs={n_m}, 12A={n12}, 5A={n5}, minD={md}")

        # Contiguous <=12A clusters
        p12_idx = np.flatnonzero(dists <= 12.0)
        clusters = []
        for i in p12_idx:
            if not clusters or i - clusters[-1][1] > 15:
                clusters.append([int(i), int(i)])
            else:
                clusters[-1][1] = int(i)
        print("  <=12A clusters:", "; ".join(
            f"{clean_items[a][0]}:{clean_items[a][1].seqid.num}-{clean_items[b][1].seqid.num}(n={int(np.sum(dists[a:b+1]<=12))},minD={dists[a:b+1].min():.2f}A)"
            for a, b in clusters
        ))

        top_cuts, valid_cuts = scan_single_cuts(clean_items, dists)
        print("  Top 8 global lowest-contact single cuts (cross_Ca<=8A, cut_idx, left|right, l12/r12, lMinD/rMinD):")
        for c in top_cuts:
            print(f"    cross={c[0]:3d} | idx={c[1]:3d} ({c[2]}|{c[3]}) | 12A:{c[4]:3d}/{c[5]:3d} | minD:{c[6]:5.2f}/{c[7]:5.2f}A")
        print("  Top valid single cuts with 0 lost <=12A and retained <=500 aa:")
        for c in valid_cuts:
            cross, cut, la, ra, l12, r12, lmin, rmin = c
            keep_mask = np.zeros(len(clean_items), dtype=bool)
            if l12 == 0:
                keep_mask[cut:] = True
                desc = f"keep {ra}-{nums[-1]} (L={len(clean_items)-cut})"
            else:
                keep_mask[:cut] = True
                desc = f"keep {nums[0]}-{la} (L={cut})"
            m = cross_cut_metrics(clean_items, keep_mask, dists, hot5_mask)
            print(f"    {desc}: cross_ca={m['cross_ca_le8A_pairs']}, ha_pairs={m['cross_ha_lt4p5A_res_pairs']}, hydro={m['exposed_hydrophobic']}, dropMinPep={m['min_drop_to_pep_A']}A, dropMinH5={m['min_drop_to_H5_A']}A")

        if pid == "6G5G":
            for start_auth in (860, 863, 864):
                km = np.array([int(r.seqid.num) >= start_auth for _, r in clean_items], dtype=bool)
                m = cross_cut_metrics(clean_items, km, dists, hot5_mask)
                print(f"  6G5G B:{start_auth}-1291 metrics:", json.dumps(m))
        audit_out[pid] = pdbe

    # Verify 3G5Y disk reuse
    rep_3g5y = next(r for r in reps if r["pdb_id"].upper() == "3G5Y")
    verify_3g5y_disk_reuse(rep_3g5y)


if __name__ == "__main__":
    main()
