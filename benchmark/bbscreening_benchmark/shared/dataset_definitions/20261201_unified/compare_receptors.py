"""Run TM-align in the existing structural environment on prepared receptor coordinates."""

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

import numpy as np
import tmtools

STRUCTURES = {}
THRESHOLD = 0.5
PAIR_COLUMNS = ["record_a", "record_b", "status", "tm_score", "tm_norm_a", "tm_norm_b",
                "tm_upper_bound", "common_fit_CA_RMSD_A", "chain_pairs", "coverage_a", "coverage_b"]
EDGE_COLUMNS = ["record_a", "record_b", "basis", "sequence_identity", "sequence_coverage_a",
                "sequence_coverage_b", "tm_score"]


def initialize(structures, threshold):
    global STRUCTURES, THRESHOLD
    STRUCTURES = {structure["record_id"]: structure for structure in structures}
    for structure in STRUCTURES.values():
        for chain in structure["chains"]:
            chain["xyz"] = np.asarray(chain["xyz"], dtype=float)
    THRESHOLD = threshold


def feasible_mappings(first, second, threshold):
    if len(first["chains"]) != len(second["chains"]):
        return [], None
    mappings, bounds = [], []
    for order in permutations(range(len(second["chains"]))):
        bound = min(min(len(a["xyz"]), len(second["chains"][j]["xyz"])) /
                    max(len(a["xyz"]), len(second["chains"][j]["xyz"]))
                    for a, j in zip(first["chains"], order))
        bounds.append(bound)
        # Each matched residue contributes at most one to a length-normalized TM-score.
        if bound > threshold:
            mappings.append(order)
    return mappings, max(bounds)


def aligned_coordinates(result, a, b):
    first, second, i, j = [], [], 0, 0
    if result.seqxA.replace("-", "") != a["ca_sequence"] or result.seqyA.replace("-", "") != b["ca_sequence"]:
        raise ValueError("TM-align changed a prepared receptor sequence")
    for x, y in zip(result.seqxA, result.seqyA, strict=True):
        if x != "-" and y != "-":
            first.append(a["xyz"][i]); second.append(b["xyz"][j])
        i += x != "-"; j += y != "-"
    return np.asarray(first), np.asarray(second)


def common_fit_rmsd(first, second):
    a, b = first - first.mean(axis=0), second - second.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    correction = np.diag([1.0, 1.0, np.linalg.det(u @ vt)])
    return float(np.sqrt(np.mean(np.sum((a @ u @ correction @ vt - b) ** 2, axis=1))))


def compare_pair(pair):
    a, b = (STRUCTURES[key] for key in pair)
    mappings, upper_bound = feasible_mappings(a, b, THRESHOLD)
    if not mappings:
        raise ValueError("A structurally impossible pair was submitted to TM-align")
    results = {}
    for i, j in sorted({(i, j) for mapping in mappings for i, j in enumerate(mapping)}):
        x, y = a["chains"][i], b["chains"][j]
        results[i, j] = tmtools.tm_align(x["xyz"], y["xyz"], x["ca_sequence"], y["ca_sequence"])
    def mapping_score(mapping):
        return min(min(results[i, j].tm_norm_chain1, results[i, j].tm_norm_chain2)
                   for i, j in enumerate(mapping))
    mapping = max(mappings, key=mapping_score)
    aligned = [aligned_coordinates(results[i, j], a["chains"][i], b["chains"][j])
               for i, j in enumerate(mapping)]
    row = {"record_a": pair[0], "record_b": pair[1], "status": "computed",
           "tm_score": mapping_score(mapping),
           "tm_norm_a": min(results[i, j].tm_norm_chain1 for i, j in enumerate(mapping)),
           "tm_norm_b": min(results[i, j].tm_norm_chain2 for i, j in enumerate(mapping)),
           "tm_upper_bound": upper_bound,
           "common_fit_CA_RMSD_A": common_fit_rmsd(np.concatenate([p[0] for p in aligned]),
                                                  np.concatenate([p[1] for p in aligned])),
           "chain_pairs": json.dumps([[a["chains"][i]["chain_id"], b["chains"][j]["chain_id"]]
                                        for i, j in enumerate(mapping)]),
           "coverage_a": min(len(aligned[i][0]) / len(a["chains"][i]["xyz"]) for i in range(len(mapping))),
           "coverage_b": min(len(aligned[i][1]) / len(b["chains"][j]["xyz"]) for i, j in enumerate(mapping))}
    return row


def main():
    prepared_path = Path(sys.argv[1])
    prepared = json.loads(prepared_path.read_text())
    config, structures, labels = prepared["config"], prepared["structures"], prepared["initial_components"]
    run = prepared_path.parent
    threshold = config["criteria"]["tm_score_exclusive_min"]
    by_id = {row["record_id"]: row for row in structures}
    tasks, skipped = [], []
    for a, b in combinations(sorted(by_id), 2):
        if by_id[a]["peptide_type"] != by_id[b]["peptide_type"]:
            continue
        mappings, upper_bound = feasible_mappings(by_id[a], by_id[b], threshold)
        status = ("already_same_uniprot_sequence_component" if labels[a] == labels[b]
                  else "different_chain_count" if upper_bound is None
                  else "length_upper_bound_le_threshold" if not mappings else "")
        if status:
            skipped.append({"record_a": a, "record_b": b, "status": status, "tm_upper_bound": upper_bound})
        else:
            tasks.append((a, b))
    print(f"TM-align: {len(tasks)} pairs, {len(skipped)} provably unnecessary or inapplicable pairs, {config['structural_workers']} workers", flush=True)
    counts = Counter(row["status"] for row in skipped)
    with (run / "structural_pairs.csv").open("w", newline="") as pairs_file, (run / "structural_edges.csv").open("w", newline="") as edges_file:
        pair_writer = csv.DictWriter(pairs_file, fieldnames=PAIR_COLUMNS)
        edge_writer = csv.DictWriter(edges_file, fieldnames=EDGE_COLUMNS)
        pair_writer.writeheader(); edge_writer.writeheader()
        pair_writer.writerows(skipped)
        edges = 0
        with ProcessPoolExecutor(max_workers=config["structural_workers"], initializer=initialize,
                                 initargs=(structures, threshold)) as pool:
            for index, row in enumerate(pool.map(compare_pair, tasks, chunksize=4), 1):
                pair_writer.writerow(row)
                if row["tm_score"] > threshold:
                    edges += 1
                    edge_writer.writerow({"record_a": row["record_a"], "record_b": row["record_b"],
                                          "basis": "structure_tm_gt0.5", "tm_score": row["tm_score"]})
                if index % 100 == 0 or index == len(tasks):
                    pairs_file.flush(); edges_file.flush()
                    print(f"TM pairs {index}/{len(tasks)}; matching edges {edges}", flush=True)
        counts["computed"] = len(tasks)
    summary = {"tmtools_version": tmtools.__version__, "algorithm": "TM-align default search",
               "grouping_scope": "within_peptide_type",
               "pair_direction": "ascending record_id", "score": "minimum of both length-normalized scores over all matched receptor chains",
               "multichain_rule": "one-to-one all-chain mappings whose length bound exceeds the threshold; best evaluated mapping; common-fit RMSD recorded",
               "threshold_exclusive": threshold, "status_counts": dict(counts), "matching_edges": edges}
    (run / "structural_summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
