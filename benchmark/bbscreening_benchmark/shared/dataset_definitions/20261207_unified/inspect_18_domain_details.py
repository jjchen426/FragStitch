"""Deep 3D contact + RCSB/CATH/Pfam/TED domain boundary inspection for the 18 primary targets > 300 aa."""

from __future__ import annotations

from collections import defaultdict
import csv
import json
from pathlib import Path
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

OUT_DIR = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup"


def fetch_json(url: str, timeout: float = 15.0):
    req = urllib.request.Request(url, headers={"User-Agent": "AFscreening-DomainInspect/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception:
        return None


def bb_complete(r):
    ha = heavy_atoms(r)
    return all(a in ha and ha[a].occ > 0 for a in ("N", "CA", "C", "O"))


def get_rcsb_domains(pdb_id: str, entity_id: int):
    """Query RCSB polymer_entity for CATH/SCOP/ECOD/Pfam domain annotations."""
    url = f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id.upper()}/{entity_id}"
    data = fetch_json(url)
    if not data:
        return {}
    out = {}
    # Also fetch polymer_entity_instance annotations via GraphQL for CATH/SCOP2/ECOD
    return {
        "desc": data.get("rcsb_polymer_entity", {}).get("pdbx_description"),
        "seq_len": len(data.get("entity_poly", {}).get("pdbx_seq_one_letter_code_can", "")),
        "chains": data.get("rcsb_polymer_entity_container_identifiers", {}).get("auth_asym_ids", []),
    }


def query_rcsb_graphql_domains(pdb_ids: list[str]):
    """Single batched RCSB GraphQL call for CATH, SCOP2, ECOD, Pfam domain annotations."""
    query = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        polymer_entities {
          rcsb_polymer_entity_container_identifiers {
            entity_id
            auth_asym_ids
          }
          rcsb_polymer_entity {
            pdbx_description
          }
          rcsb_polymer_entity_annotation {
            type
            annotation_id
            name
            annotation_lineage { name }
            assignment_version
            annotation_features: type
          }
          polymer_entity_instances {
            rcsb_polymer_entity_instance_container_identifiers {
              auth_asym_id
              asym_id
            }
            rcsb_polymer_instance_annotation {
              type
              annotation_id
              name
              assignment_version
              annotation_lineage { name }
              provenance_source
              annotation_positions: type
            }
            rcsb_polymer_instance_feature {
              type
              name
              feature_id
              provenance_source
              assignment_version
              feature_positions {
                beg_seq_id
                end_seq_id
              }
            }
          }
        }
      }
    }
    """
    payload = json.dumps({"query": query, "variables": {"ids": [p.upper() for p in pdb_ids]}}).encode("utf-8")
    req = urllib.request.Request(
        "https://data.rcsb.org/graphql",
        data=payload,
        headers={"Content-Type": "application/json", "User-Agent": "AFscreening-DomainInspect/1.0"},
    )
    try:
        with urllib.request.urlopen(req, timeout=30.0) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except Exception as e:
        return {"error": str(e)}


def compute_interface_contacts(ca_xyz: np.ndarray, mask_a: np.ndarray, mask_b: np.ndarray, cutoff: float = 8.0) -> tuple[int, int]:
    """Return (number of Ca-Ca pairs <= cutoff, number of residues in A touching B)."""
    if not np.any(mask_a) or not np.any(mask_b):
        return 0, 0
    d = np.linalg.norm(ca_xyz[mask_a][:, None, :] - ca_xyz[mask_b][None, :, :], axis=-1)
    pairs = int(np.sum(d <= cutoff))
    res_a = int(np.sum(np.any(d <= cutoff, axis=1)))
    return pairs, res_a


def find_structural_hinges(ca_xyz: np.ndarray, author_nums: list[int], dists_to_pep: np.ndarray, min_chunk: int = 50):
    """Scan every single cut position i along a single chain to find low-contact structural hinges."""
    n = len(ca_xyz)
    dmat = np.linalg.norm(ca_xyz[:, None, :] - ca_xyz[None, :, :], axis=-1)
    contact = (dmat <= 8.0)
    # Exclude local sequence neighbors |j-k| <= 4
    idx = np.arange(n)
    local_mask = np.abs(idx[:, None] - idx[None, :]) <= 4
    non_local = contact & (~local_mask)

    best = []
    for cut in range(min_chunk, n - min_chunk + 1):
        cross = int(non_local[:cut, cut:].sum())
        left_min_d = float(dists_to_pep[:cut].min())
        right_min_d = float(dists_to_pep[cut:].min())
        left_n12 = int(np.sum(dists_to_pep[:cut] <= 12.0))
        right_n12 = int(np.sum(dists_to_pep[cut:] <= 12.0))
        best.append((cross, cut, author_nums[cut - 1], author_nums[cut], left_n12, right_n12, round(left_min_d, 2), round(right_min_d, 2)))
    best.sort(key=lambda x: x[0])
    # Deduplicate nearby cuts within 15 residues
    filtered = []
    for item in best:
        if all(abs(item[1] - f[1]) > 15 for f in filtered):
            filtered.append(item)
        if len(filtered) >= 5:
            break
    return filtered


def main():
    with (OUT_DIR / "primary_72_cohort.csv").open(encoding="utf-8-sig") as f:
        primary = list(csv.DictReader(f))
    large = [r for r in primary if int(r["receptor_length_clean"]) > 300]
    large.sort(key=lambda x: (x["peptide_type"], int(x["receptor_length_clean"]), x["pdb_id"]))

    pdb_ids = sorted({r["pdb_id"].upper() for r in large})
    gql = query_rcsb_graphql_domains(pdb_ids)
    (OUT_DIR / "rcsb_domains_18.json").write_text(json.dumps(gql, indent=2, ensure_ascii=False))

    # Index RCSB instance features (CATH, SCOP2, ECOD, etc.) by (pdb_id, auth_asym_id)
    rcsb_feat = defaultdict(list)
    for entry in gql.get("data", {}).get("entries", []) or []:
        pid = entry["rcsb_id"].upper()
        for ent in entry.get("polymer_entities", []) or []:
            desc = (ent.get("rcsb_polymer_entity") or {}).get("pdbx_description")
            for inst in ent.get("polymer_entity_instances", []) or []:
                ch = inst["rcsb_polymer_entity_instance_container_identifiers"]["auth_asym_id"]
                for feat in inst.get("rcsb_polymer_instance_feature", []) or []:
                    if feat["type"] in ("CATH", "SCOP", "SCOP2", "SCOP2B_SUPERFAMILY", "ECOD", "PFAM"):
                        segs = [
                            f"{p['beg_seq_id']}-{p['end_seq_id']}"
                            for p in (feat.get("feature_positions") or [])
                        ]
                        rcsb_feat[(pid, ch)].append({
                            "type": feat["type"],
                            "id": feat.get("feature_id"),
                            "name": feat.get("name"),
                            "version": feat.get("assignment_version"),
                            "entity_segs_1based": segs,
                        })

    # Inspect each of the 18 targets
    for r in large:
        pid = r["pdb_id"].upper()
        rec_chains = r["receptor_chains"].split(";")
        rec_path = ROOT / r["source_receptor_path"]
        pep_path = ROOT / r["source_peptide_path"]
        rec_model = read_structure(rec_path)[0]
        pep_model = rec_model if pep_path == rec_path else read_structure(pep_path)[0]
        pep_res = [res for res in pep_model[r["peptide_chain"]] if not res.is_water()]

        clean_items = []
        for cid in rec_chains:
            for res in rec_model[cid]:
                if res.is_water() or not (res.name in protein_letters_3to1_extended or res.het_flag == "A"):
                    continue
                if bb_complete(res) and res.name in STANDARD_AA3_TO_AA1:
                    clean_items.append((cid, res))

        dists = nearest_distances([res for _, res in clean_items], pep_res)
        ca_xyz = np.asarray([[heavy_atoms(res)["CA"].pos.x, heavy_atoms(res)["CA"].pos.y, heavy_atoms(res)["CA"].pos.z] for _, res in clean_items])

        print(f"\n================ {r['record_id']} (L={len(clean_items)}, chains={r['receptor_chains']}, mode={r['binding_mode']}, hist={r['historical_status']}, hot5={r['hotspots_5A_pre_crop']}) ================")
        for ch in rec_chains:
            ch_idx = [i for i, (c, _) in enumerate(clean_items) if c == ch]
            nums = [int(clean_items[i][1].seqid.num) for i in ch_idx]
            ch_d = dists[ch_idx]
            print(f"  Chain {ch}: n={len(ch_idx)}, local_author={nums[0]}..{nums[-1]}, n_le12={int(np.sum(ch_d<=12))}, minD={ch_d.min():.2f}A")
            # Print RCSB domains for this chain (note: entity_segs_1based are 1-based entity sequence positions!)
            feats = rcsb_feat.get((pid, ch), [])
            by_type = defaultdict(list)
            for ft in feats:
                by_type[ft["type"]].append(ft)
            for t in ("CATH", "ECOD", "SCOP2", "SCOP2B_SUPERFAMILY", "SCOP", "PFAM"):
                if t in by_type:
                    print(f"    RCSB {t}: " + " | ".join(f"{x['id']}({x['name']})[{','.join(x['entity_segs_1based'])}]" for x in by_type[t]))
            # Structural hinge scan for single chains > 250 aa
            if len(ch_idx) >= 180:
                hinges = find_structural_hinges(ca_xyz[ch_idx], nums, ch_d, min_chunk=50)
                print("    Top structural low-contact single cuts (cross_Ca<=8A, cut_idx, left_auth|right_auth, left12A/right12A, leftMinD/rightMinD):")
                for h in hinges:
                    print(f"      cross={h[0]:3d} | cut_idx={h[1]:3d} ({h[2]}|{h[3]}) | 12A: {h[4]:3d}/{h[5]:3d} | minD: {h[6]:5.2f}/{h[7]:5.2f}A")

        # Also check specific multi-domain interface contacts for key cases
        if pid == "4IB5":
            m_nlobe = np.array([25 <= int(res.seqid.num) <= 115 for _, res in clean_items])
            p, ra = compute_interface_contacts(ca_xyz, m_nlobe, ~m_nlobe, 8.0)
            print(f"    4IB5 N-lobe(25-115, n={m_nlobe.sum()}) vs C-lobe+Ntail(n={(~m_nlobe).sum()}): cross Ca<=8A pairs={p}, touching N-lobe res={ra}")
            m_n1_115 = np.array([int(res.seqid.num) <= 115 for _, res in clean_items])
            p2, ra2 = compute_interface_contacts(ca_xyz, m_n1_115, ~m_n1_115, 8.0)
            print(f"    4IB5 (2-115, n={m_n1_115.sum()}) vs (116-332, n={(~m_n1_115).sum()}): cross Ca<=8A pairs={p2}, touching res={ra2}")
        elif pid == "4C5A":
            m_1 = np.array([int(res.seqid.num) <= 84 for _, res in clean_items])
            m_mid = np.array([111 <= int(res.seqid.num) <= 183 for _, res in clean_items])
            p, ra = compute_interface_contacts(ca_xyz, m_mid, ~m_mid, 8.0)
            print(f"    4C5A middle domain(111-183, n={m_mid.sum()}, minD={dists[m_mid].min():.2f}A) vs rest(n={(~m_mid).sum()}): cross Ca<=8A pairs={p}, touching res={ra}")
        elif pid == "4A2A":
            m_1c = np.array([85 <= int(res.seqid.num) <= 171 for _, res in clean_items])
            p, ra = compute_interface_contacts(ca_xyz, m_1c, ~m_1c, 8.0)
            print(f"    4A2A domain 1C(85-171, n={m_1c.sum()}, minD={dists[m_1c].min():.2f}A) vs rest(n={(~m_1c).sum()}): cross Ca<=8A pairs={p}, touching res={ra}")
            m_sub2 = np.array([199 <= int(res.seqid.num) <= 359 for _, res in clean_items])
            p2, ra2 = compute_interface_contacts(ca_xyz, m_sub2, ~m_sub2, 8.0)
            print(f"    4A2A subdomain 2(199-359, n={m_sub2.sum()}, n12={int((dists[m_sub2]<=12).sum())}) vs sub1(minD={dists[~m_sub2].min():.2f}A, n12={int((dists[~m_sub2]<=12).sum())}): cross Ca<=8A={p2}")
        elif pid == "4PD1":
            m_keep = np.array([not (342 <= int(res.seqid.num) <= 497) for _, res in clean_items])
            p, ra = compute_interface_contacts(ca_xyz, m_keep, ~m_keep, 8.0)
            print(f"    4PD1 keep(321-341+498-736, n={m_keep.sum()}) vs drop(342-497, n={(~m_keep).sum()}, minD={dists[~m_keep].min():.2f}A): cross Ca<=8A={p}, touching={ra}")
            m_keep2 = np.array([not (366 <= int(res.seqid.num) <= 463) for _, res in clean_items])
            p2, ra2 = compute_interface_contacts(ca_xyz, m_keep2, ~m_keep2, 8.0)
            print(f"    4PD1 drop only 366-463(n={(~m_keep2).sum()}, minD={dists[~m_keep2].min():.2f}A): keep n={m_keep2.sum()}, cross Ca<=8A={p2}, touching={ra2}")
        elif pid == "6G5G":
            for thr in (855, 860, 865, 870, 1075, 1080, 1085, 1090, 1095):
                m_cterm = np.array([int(res.seqid.num) >= thr for _, res in clean_items])
                p, ra = compute_interface_contacts(ca_xyz, m_cterm, ~m_cterm, 8.0)
                print(f"    6G5G B:{thr}-end (n={m_cterm.sum()}, drop_minD={dists[~m_cterm].min():.2f}A): cross Ca<=8A={p}, touching={ra}")
        elif pid == "4OU3":
            for label, cond in [
                ("drop D3(545-631)", lambda a: not (545 <= a <= 631)),
                ("keep D1+D2(59-544)", lambda a: a <= 544),
                ("keep D1+D2+D4_core(59-544,632-845)", lambda a: a <= 544 or (632 <= a <= 845)),
            ]:
                m = np.array([cond(int(res.seqid.num)) for _, res in clean_items])
                p, ra = compute_interface_contacts(ca_xyz, m, ~m, 8.0)
                print(f"    4OU3 {label}: keep={m.sum()}, drop_minD={dists[~m].min():.2f}A, drop_n12={int((dists[~m]<=12).sum())}, cross Ca<=8A={p}")
        elif pid == "5GRD":
            m_ab = np.array([(c == "A" and int(res.seqid.num) <= 181) or c == "B" for c, res in clean_items])
            p, ra = compute_interface_contacts(ca_xyz, m_ab, ~m_ab, 8.0)
            print(f"    5GRD keep A:1-181 + B(b2m) (n={m_ab.sum()}) vs drop A:182-274 (n={(~m_ab).sum()}, minD={dists[~m_ab].min():.2f}A): cross Ca<=8A={p}, touching={ra}")


if __name__ == "__main__":
    main()
