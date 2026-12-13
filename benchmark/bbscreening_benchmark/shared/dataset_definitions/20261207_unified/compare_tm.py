"""Run all-vs-all within-class TM-align on prepared receptor comparison units using tmtools."""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

import numpy as np
import tmtools


SUBUNIT_INDEX = {}


def _init_worker(subunit_payload):
    global SUBUNIT_INDEX
    SUBUNIT_INDEX = {
        key: (np.asarray(val["xyz"], dtype=float), val["ca_sequence"])
        for key, val in subunit_payload.items()
    }


def _eval_subunit_pair(task):
    key_a, key_b = task
    xyz_a, seq_a = SUBUNIT_INDEX[key_a]
    xyz_b, seq_b = SUBUNIT_INDEX[key_b]
    res = tmtools.tm_align(xyz_a, xyz_b, seq_a, seq_b)
    tm1 = float(res.tm_norm_chain1)
    tm2 = float(res.tm_norm_chain2)
    aligned = sum(x != "-" and y != "-" for x, y in zip(res.seqxA, res.seqyA, strict=True))
    return (
        key_a,
        key_b,
        min(tm1, tm2),
        max(tm1, tm2),
        tm1,
        tm2,
        float(res.rmsd),
        aligned / len(seq_a),
        aligned / len(seq_b),
    )


def main():
    prepared_path = Path(sys.argv[1])
    out_dir = prepared_path.parent
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    threshold = 0.5

    prepared = json.loads(prepared_path.read_text())
    records = prepared["records"]
    by_id = {r["record_id"]: r for r in records}

    # Index all unique subunit structures
    subunit_payload = {}
    for rec in records:
        for unit in rec["units"]:
            ukey = f"{rec['record_id']}::{unit['unit_id']}"
            subunit_payload[ukey] = {
                "xyz": unit["xyz"],
                "ca_sequence": unit["ca_sequence"],
                "length": len(unit["ca_sequence"]),
                "contacts_peptide": unit["contacts_peptide"],
            }

    # Determine all subunit pairs to compute within each peptide_type
    subunit_tasks = set()
    record_pairs = []
    for id_a, id_b in combinations(sorted(by_id), 2):
        ra, rb = by_id[id_a], by_id[id_b]
        if ra["peptide_type"] != rb["peptide_type"]:
            continue
        record_pairs.append((id_a, id_b))
        same_unip = (
            all(u["uniprot_ids"] for u in ra["units"])
            and all(u["uniprot_ids"] for u in rb["units"])
            and {x for u in ra["units"] for x in u["uniprot_ids"]}
            == {x for u in rb["units"] for x in u["uniprot_ids"]}
            and bool({x for u in ra["units"] for x in u["uniprot_ids"]})
        )
        for ua in ra["units"]:
            ka = f"{id_a}::{ua['unit_id']}"
            la = len(ua["ca_sequence"])
            for ub in rb["units"]:
                kb = f"{id_b}::{ub['unit_id']}"
                lb = len(ub["ca_sequence"])
                bound = min(la, lb) / max(la, lb)
                if bound > threshold or same_unip:
                    subunit_tasks.add((ka, kb) if ka < kb else (kb, ka))

    subunit_tasks = sorted(subunit_tasks)
    print(f"[compare_tm] Subunit TM-align pairs to compute: {len(subunit_tasks)} (workers={workers})", flush=True)

    tm_results = {}
    with ProcessPoolExecutor(max_workers=workers, initializer=_init_worker, initargs=(subunit_payload,)) as pool:
        for idx, res in enumerate(pool.map(_eval_subunit_pair, subunit_tasks, chunksize=8), 1):
            ka, kb, tm_min, tm_max, tm1, tm2, rmsd, cov1, cov2 = res
            tm_results[(ka, kb)] = {
                "tm_min": tm_min, "tm_max": tm_max, "tm_a": tm1, "tm_b": tm2,
                "rmsd": rmsd, "cov_a": cov1, "cov_b": cov2,
            }
            tm_results[(kb, ka)] = {
                "tm_min": tm_min, "tm_max": tm_max, "tm_a": tm2, "tm_b": tm1,
                "rmsd": rmsd, "cov_a": cov2, "cov_b": cov1,
            }
            if idx % 500 == 0 or idx == len(subunit_tasks):
                print(f"[compare_tm] Completed {idx}/{len(subunit_tasks)} subunit pairs", flush=True)

    # Aggregate to record pairs
    pair_rows = []
    status_counts = Counter()
    for id_a, id_b in record_pairs:
        ra, rb = by_id[id_a], by_id[id_b]
        ua_list, ub_list = ra["units"], rb["units"]
        na, nb = len(ua_list), len(ub_list)

        best_1to1 = None
        best_1to1_pairs = ""
        if na == nb:
            best_score = -1.0
            for perm in permutations(range(nb)):
                scores = []
                ok = True
                for i, j in enumerate(perm):
                    ka = f"{id_a}::{ua_list[i]['unit_id']}"
                    kb = f"{id_b}::{ub_list[j]['unit_id']}"
                    if (ka, kb) not in tm_results:
                        ok = False
                        break
                    scores.append((ua_list[i]["unit_id"], ub_list[j]["unit_id"], tm_results[(ka, kb)]))
                if not ok:
                    continue
                mscore = min(item[2]["tm_min"] for item in scores)
                if mscore > best_score:
                    best_score = mscore
                    best_1to1 = {
                        "tm_min": mscore,
                        "tm_max": min(item[2]["tm_max"] for item in scores),
                        "tm_a": min(item[2]["tm_a"] for item in scores),
                        "tm_b": min(item[2]["tm_b"] for item in scores),
                        "rmsd": max(item[2]["rmsd"] for item in scores),
                        "cov_a": min(item[2]["cov_a"] for item in scores),
                        "cov_b": min(item[2]["cov_b"] for item in scores),
                    }
                    best_1to1_pairs = ";".join(f"{x}:{y}" for x, y, _ in scores)

        # Also check best core-contacting subunit pair and best auxiliary-only subunit pair
        best_core = None
        best_aux = None
        for ua in ua_list:
            ka = f"{id_a}::{ua['unit_id']}"
            for ub in ub_list:
                kb = f"{id_b}::{ub['unit_id']}"
                if (ka, kb) not in tm_results:
                    continue
                r = tm_results[(ka, kb)]
                is_core = bool(ua["contacts_peptide"] and ub["contacts_peptide"])
                cand = (r["tm_min"], ua["unit_id"], ub["unit_id"], r)
                if is_core:
                    if best_core is None or cand[0] > best_core[0]:
                        best_core = cand
                else:
                    if best_aux is None or cand[0] > best_aux[0]:
                        best_aux = cand

        if best_1to1 is not None:
            status = "computed_1to1"
            tm_min = best_1to1["tm_min"]
            tm_max = best_1to1["tm_max"]
            tm_a = best_1to1["tm_a"]
            tm_b = best_1to1["tm_b"]
            rmsd = best_1to1["rmsd"]
            cov_a = best_1to1["cov_a"]
            cov_b = best_1to1["cov_b"]
            matched_units = best_1to1_pairs
        elif best_core is not None:
            status = "computed_cross_stoich_core"
            tm_min = best_core[3]["tm_min"]
            tm_max = best_core[3]["tm_max"]
            tm_a = best_core[3]["tm_a"]
            tm_b = best_core[3]["tm_b"]
            rmsd = best_core[3]["rmsd"]
            cov_a = best_core[3]["cov_a"]
            cov_b = best_core[3]["cov_b"]
            matched_units = f"{best_core[1]}:{best_core[2]}"
        elif best_aux is not None:
            status = "computed_aux_only"
            tm_min = best_aux[3]["tm_min"]
            tm_max = best_aux[3]["tm_max"]
            tm_a = best_aux[3]["tm_a"]
            tm_b = best_aux[3]["tm_b"]
            rmsd = best_aux[3]["rmsd"]
            cov_a = best_aux[3]["cov_a"]
            cov_b = best_aux[3]["cov_b"]
            matched_units = f"{best_aux[1]}:{best_aux[2]}"
        else:
            status = "length_bound_le_0.5"
            tm_min = tm_max = tm_a = tm_b = rmsd = cov_a = cov_b = ""
            matched_units = ""

        status_counts[status] += 1
        pair_rows.append({
            "record_a": id_a,
            "record_b": id_b,
            "peptide_type": ra["peptide_type"],
            "n_units_a": na,
            "n_units_b": nb,
            "status": status,
            "matched_units": matched_units,
            "tm_min": tm_min,
            "tm_max": tm_max,
            "tm_a": tm_a,
            "tm_b": tm_b,
            "rmsd": rmsd,
            "cov_a": cov_a,
            "cov_b": cov_b,
            "best_core_tm_min": best_core[0] if best_core else "",
            "best_core_units": f"{best_core[1]}:{best_core[2]}" if best_core else "",
            "best_aux_tm_min": best_aux[0] if best_aux else "",
            "best_aux_units": f"{best_aux[1]}:{best_aux[2]}" if best_aux else "",
        })

    out_csv = out_dir / "pairwise_tm.csv"
    with out_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()))
        writer.writeheader()
        writer.writerows(pair_rows)

    summary = {
        "tmtools_version": tmtools.__version__,
        "subunit_pairs_computed": len(subunit_tasks),
        "record_pairs_total": len(record_pairs),
        "status_counts": dict(status_counts),
    }
    (out_dir / "tm_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("[compare_tm] Done:", json.dumps(summary), flush=True)


if __name__ == "__main__":
    main()
