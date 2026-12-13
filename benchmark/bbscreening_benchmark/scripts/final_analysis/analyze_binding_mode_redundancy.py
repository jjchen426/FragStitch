"""Review original-receptor candidates using native peptide binding modes."""

from collections import Counter
from datetime import datetime
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
FINAL = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy"
RUN = ROOT / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/redundancy"
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
import benchmark_common as common
from analysis import align_peptide

TM_MIN = 0.5
PRIMARY_RMSD = 2.5
THRESHOLDS = (2.5, 2.0, 1.5, 1.0)
SITE_OVERLAP = 0.5
PEPTIDE_COVERAGE = 0.8


def label(chain, residue):
    return f"{chain}:{residue.seqid.num}{str(residue.seqid.icode).strip()}"


def load_complex(row):
    model = common.read_structure(row["source_pdb"])[0]
    receptor = common.backbone_residues(model[row["source_chain"]])
    peptide = common.backbone_residues(model["L"])
    if len(receptor) != int(row["full_length"]):
        raise ValueError(f"{row['target']}: original receptor length differs")
    peptide_xyz, receptor_xyz = common.heavy_xyz(peptide), common.heavy_xyz(receptor)
    def contacts(residues, target):
        return np.asarray([np.min(np.sum((common.heavy_xyz([r])[:, None] - target[None]) ** 2, axis=-1)) <= 25
                           for r in residues])
    edges = [common.heavy_atoms(a)["C"].pos.dist(common.heavy_atoms(b)["N"].pos) <= 2.0
             for a, b in zip(peptide, peptide[1:])]
    return {"receptor": common.backbone(receptor), "peptide": common.backbone(peptide),
            "receptor_lookup": {label(row["source_chain"], r): i for i, r in enumerate(receptor)},
            "peptide_labels": [label("L", r) for r in peptide],
            "sequence": "".join(common.STANDARD_AA3_TO_AA1[r.name] for r in peptide),
            "contacts": contacts(receptor, peptide_xyz), "interface": contacts(peptide, receptor_xyz),
            "peptide_connected": all(edges)}


def peptide_errors(moving, fixed):
    return np.sqrt(np.mean(np.sum((moving[:, None] - fixed[None]) ** 2, axis=-1), axis=-1))


def correspondence_stats(errors, pairs, interface_a, interface_b, threshold):
    ia, ib = np.asarray(pairs, dtype=int).T
    distances = errors[ia, ib]
    good_a, good_b = np.zeros(len(interface_a), bool), np.zeros(len(interface_b), bool)
    good = distances <= threshold
    good_a[ia[good]], good_b[ib[good]] = True, True
    coverage_a, coverage_b = float(good_a.mean()), float(good_b.mean())
    return {"matched_residues": len(pairs), "mapped_coverage_a": len(pairs) / len(interface_a),
            "mapped_coverage_b": len(pairs) / len(interface_b),
            "peptide_rmsd_A": float(np.sqrt(np.mean(distances ** 2))),
            "good_coverage_a": coverage_a, "good_coverage_b": coverage_b,
            "good_coverage_min": min(coverage_a, coverage_b),
            "interface_coverage_a": float(good_a[interface_a].mean()),
            "interface_coverage_b": float(good_b[interface_b].mean()),
            "uncovered_interface_a": np.flatnonzero(interface_a & ~good_a).tolist(),
            "uncovered_interface_b": np.flatnonzero(interface_b & ~good_b).tolist()}


def choose_offset(errors, interface_a, interface_b):
    options = []
    la, lb = errors.shape
    for offset in range(1 - lb, la):
        start_a, start_b = max(offset, 0), max(-offset, 0)
        count = min(la - start_a, lb - start_b)
        pairs = [(start_a + k, start_b + k) for k in range(count)]
        stats = correspondence_stats(errors, pairs, interface_a, interface_b, PRIMARY_RMSD)
        options.append((pairs, stats))
    # Prefer a sufficient full-peptide overlap, then geometric coverage at the primary threshold.
    return max(options, key=lambda item: (
        min(item[1]["mapped_coverage_a"], item[1]["mapped_coverage_b"]) >= PEPTIDE_COVERAGE,
        item[1]["good_coverage_min"], -item[1]["peptide_rmsd_A"], item[1]["matched_residues"]))


def ordered_matches(errors, threshold):
    """Find a maximum monotone match for diagnosing internal gaps, without superposition."""
    n, m = errors.shape
    scores = [[(0, 0.0) for _ in range(m + 1)] for _ in range(n + 1)]
    previous = {}
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            choices = [(scores[i - 1][j], (i - 1, j)), (scores[i][j - 1], (i, j - 1))]
            if errors[i - 1, j - 1] <= threshold:
                count, negative_error = scores[i - 1][j - 1]
                choices.append(((count + 1, negative_error - errors[i - 1, j - 1] ** 2), (i - 1, j - 1)))
            scores[i][j], previous[i, j] = max(choices, key=lambda item: item[0])
    i, j, pairs = n, m, []
    while i and j:
        pi, pj = previous[i, j]
        if pi == i - 1 and pj == j - 1:
            pairs.append((i - 1, j - 1))
        i, j = pi, pj
    return list(reversed(pairs))


def pose_pass(stats, threshold):
    return stats["good_coverage_min"] >= PEPTIDE_COVERAGE and stats["peptide_rmsd_A"] <= threshold


def complete_interface(stats):
    return not stats["uncovered_interface_a"] and not stats["uncovered_interface_b"]


def select_representatives(ids, pair_rows, metadata, *, preserve_removed_interface=True):
    edges = set()
    for row in pair_rows:
        if not row["similar_pose_80pct"]:
            continue
        for side, other in (("a", "b"), ("b", "a")):
            if not preserve_removed_interface or row[f"interface_coverage_{side}"] == 1.0:
                edges.add((row[f"target_{side}"], row[f"target_{other}"]))
    kept, decisions = [], []
    # At equal resolution, retain the longer observed peptide to preserve terminal extensions.
    for cid in sorted(ids, key=lambda cid: (float(metadata[cid]["resolution_A"]),
                                            -int(metadata[cid]["peptide_length"]), cid)):
        representative = next((other for other in kept if (cid, other) in edges), None)
        decisions.append({"target": cid, "resolution_A": metadata[cid]["resolution_A"],
                          "keep": representative is None, "representative": representative or cid})
        if representative is None:
            kept.append(cid)
    return decisions


def main():
    cohort = {r["target"]: r for r in common.read_csv(FINAL / "structure_cohort.csv")}
    metadata = {r["complex_id"]: r for r in common.read_csv(FINAL.parent / "selected_complexes.csv")}
    candidates = [r for r in common.read_csv(FINAL / "receptor_structure_pairs.csv.gz")
                  if r["scope"] == "full" and float(r["tm_min"]) >= TM_MIN]
    keys = {(r["target_a"], r["target_b"]) for r in candidates}
    with gzip.open(RUN / "structure_alignments.jsonl.gz", "rt") as stream:
        alignments = {(d["target_a"], d["target_b"]): d for d in map(json.loads, stream)
                      if d["scope"] == "full" and (d["target_a"], d["target_b"]) in keys}
    assert set(alignments) == keys
    structures = {cid: load_complex(cohort[cid]) for cid in sorted({cid for pair in keys for cid in pair})}
    outputs, sensitivity, details = [], [], []
    for row in sorted(candidates, key=lambda r: float(r["tm_min"]), reverse=True):
        ca, cb = row["target_a"], row["target_b"]
        a, b = structures[ca], structures[cb]
        mapping = alignments[ca, cb]["source_residue_pairs"]
        ra = np.asarray([a["receptor_lookup"][left] for left, right in mapping])
        rb = np.asarray([b["receptor_lookup"][right] for left, right in mapping])
        moved, receptor_rmsd = align_peptide(a["receptor"][ra], b["receptor"][rb], a["peptide"])
        errors = peptide_errors(moved, b["peptide"])
        pairs, primary = choose_offset(errors, a["interface"], b["interface"])
        pa, pb = np.asarray(pairs).T
        _, intrinsic_rmsd = align_peptide(a["peptide"][pa], b["peptide"][pb], a["peptide"][pa])
        contacts_a, contacts_b = a["contacts"][ra], b["contacts"][rb]
        common_contacts = contacts_a & contacts_b
        site = min(float(row["contact_overlap_a"]), float(row["contact_overlap_b"])) >= SITE_OVERLAP
        local = None
        if common_contacts.sum() >= 3:
            local_moved, _ = align_peptide(a["receptor"][ra[common_contacts]], b["receptor"][rb[common_contacts]], a["peptide"])
            local_pairs, local = choose_offset(peptide_errors(local_moved, b["peptide"]), a["interface"], b["interface"])
        monotone = ordered_matches(errors, PRIMARY_RMSD)
        connected = a["peptide_connected"] and b["peptide_connected"]
        per_threshold = []
        for threshold in THRESHOLDS:
            stats = correspondence_stats(errors, pairs, a["interface"], b["interface"], threshold)
            similar = bool(site and connected and pose_pass(stats, threshold))
            record = {"target_a": ca, "target_b": cb, "rmsd_threshold_A": threshold,
                      "same_site": site, "similar_pose_80pct": similar,
                      "both_interfaces_complete": bool(similar and complete_interface(stats)),
                      "replace_a_with_b": bool(similar and stats["interface_coverage_a"] == 1.0),
                      "replace_b_with_a": bool(similar and stats["interface_coverage_b"] == 1.0), **stats}
            sensitivity.append(record)
            per_threshold.append(record)
        primary = per_threshold[0]
        if not site:
            mapping_a, mapping_b = contacts_a.sum() / a["contacts"].sum(), contacts_b.sum() / b["contacts"].sum()
            category = "different_site" if common_contacts.sum() == 0 and min(mapping_a, mapping_b) >= 0.8 else "partial_or_unresolved_site"
        elif primary["similar_pose_80pct"] and (primary["replace_a_with_b"] or primary["replace_b_with_a"]):
            category = "same_binding_mode_candidate"
        elif primary["similar_pose_80pct"]:
            category = "partial_interface_overlap"
        elif local and pose_pass(local, PRIMARY_RMSD):
            category = "receptor_alignment_sensitive"
        elif min(len(a["peptide"]), len(b["peptide"])) / max(len(a["peptide"]), len(b["peptide"])) < PEPTIDE_COVERAGE:
            category = "partial_peptide_length"
        elif len(monotone) / max(errors.shape) >= PEPTIDE_COVERAGE:
            category = "gapped_peptide_match"
        else:
            category = "same_site_different_peptide_pose"
        direction_a = moved[-1, 1] - moved[0, 1]
        direction_b = b["peptide"][-1, 1] - b["peptide"][0, 1]
        result = {"target_a": ca, "target_b": cb, "tm_min": float(row["tm_min"]),
                  "peptide_length_a": len(a["peptide"]), "peptide_length_b": len(b["peptide"]),
                  "peptide_interface_count_a": int(a["interface"].sum()),
                  "peptide_interface_count_b": int(b["interface"].sum()),
                  "peptide_sequence_a": a["sequence"], "peptide_sequence_b": b["sequence"],
                  "site_overlap_a": float(row["contact_overlap_a"]), "site_overlap_b": float(row["contact_overlap_b"]),
                  "contact_jaccard": float(row["contact_jaccard"]), "receptor_fit_NCACO_rmsd_A": receptor_rmsd,
                  "offset_a_minus_b": int(pa[0] - pb[0]), "peptide_intrinsic_fit_rmsd_A": intrinsic_rmsd,
                  "peptide_direction_cosine": float(np.dot(direction_a, direction_b) / (np.linalg.norm(direction_a) * np.linalg.norm(direction_b))),
                  "peptide_centroid_distance_A": float(np.linalg.norm(moved.mean((0, 1)) - b["peptide"].mean((0, 1)))),
                  "monotone_good_coverage_min": len(monotone) / max(errors.shape),
                  "local_receptor_fit_peptide_rmsd_A": local["peptide_rmsd_A"] if local else None,
                  "local_receptor_fit_good_coverage_min": local["good_coverage_min"] if local else None,
                  **primary, "category": category}
        for side, structure in (("a", a), ("b", b)):
            key = f"uncovered_interface_{side}"
            result[key] = ";".join(structure["peptide_labels"][i] for i in primary[key])
        outputs.append(result)
        details.append({"target_a": ca, "target_b": cb, "source_peptide_a": a["peptide_labels"],
                        "source_peptide_b": b["peptide_labels"], "per_residue_rmsd_matrix_A": errors.tolist(),
                        "primary_offset_pairs": pairs, "primary_monotone_pairs": monotone,
                        "local_offset_pairs": local_pairs if local else [],
                        "interface_a": a["interface"].tolist(), "interface_b": b["interface"].tolist()})
    common.write_csv(FINAL / "binding_mode_pairs.csv", outputs)
    common.write_csv(FINAL / "binding_mode_sensitivity.csv", sensitivity)
    common.write_csv(FINAL / "binding_mode_proposed_selection.csv",
                     select_representatives(cohort, outputs, metadata))
    summary = []
    for threshold in THRESHOLDS:
        records = [r for r in sensitivity if r["rmsd_threshold_A"] == threshold]
        selected = select_representatives(cohort, records, metadata)
        relaxed = select_representatives(cohort, records, metadata, preserve_removed_interface=False)
        summary.append({"rmsd_threshold_A": threshold, "candidate_pairs": len(records),
                        "same_site_pairs": sum(r["same_site"] for r in records),
                        "similar_pose_80pct_pairs": sum(r["similar_pose_80pct"] for r in records),
                        "both_interfaces_complete_pairs": sum(r["both_interfaces_complete"] for r in records),
                        "retained_80pct_only": sum(r["keep"] for r in relaxed),
                        "retained_preserving_removed_interface": sum(r["keep"] for r in selected)})
    common.write_csv(FINAL / "binding_mode_summary.csv", summary)
    (RUN / "binding_mode_details.json").write_text(json.dumps(details, indent=2))
    common.write_yaml(RUN / "binding_mode_settings.yaml", {
        "completed_at": datetime.now().astimezone().isoformat(timespec="seconds"),
        "scope": "original_observed_receptors", "tm_min": TM_MIN, "site_bilateral_overlap": SITE_OVERLAP,
        "primary_rmsd_A": PRIMARY_RMSD, "rmsd_thresholds_A": list(THRESHOLDS),
        "bilateral_peptide_coverage": PEPTIDE_COVERAGE, "removed_sample_interface_coverage": 1.0,
        "representative_order": "resolution ascending, observed peptide length descending, PDB ID",
        "main_fit": "N/CA/C/O of all TM-aligned receptor residue pairs",
        "local_fit": "diagnostic only", "peptide_fit": "diagnostic only",
        "peptide_mapping": "contiguous N-to-C offset selected at the primary threshold",
        "sensitivity_mapping": "same primary offset", "dataset_membership_changed": False})
    print(json.dumps({"summary": summary, "categories": dict(Counter(r["category"] for r in outputs))}, indent=2))


if __name__ == "__main__":
    main()
