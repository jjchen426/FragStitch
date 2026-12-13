"""Count all unique RFD4 sequences supported by residue-wise backbone matches.

Run with the existing chembio Python. No model generation is performed.
"""

from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import json
import math
from pathlib import Path
import sys

import numpy as np
import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
import benchmark_common as common
import analysis

RUN = (HERE.parents[4] / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261116_linear_5mer_old_hotspot_bb_ca_tsr_k16")
FINAL = RUN / "results/sequence_recovery"
THRESHOLD = 2.5
AA = "ACDEFGHIKLMNPQRSTVWY"
GROUPS = ("full_interface", "continuous_80pct")
CATALOG = FINAL / "rfd4_sequence_candidates.csv.gz"


def collect_candidates(job):
    cid, hotspots, positions = job
    peptide_length = common.get_peptide_length(yaml.safe_load((RUN / "settings.yaml").read_text()))
    row = yaml.safe_load((RUN / "_work/rfd4" / cid / f"{hotspots[0]}.task.yaml").read_text())["row"]
    model = common.read_structure(row["pdb_path"])[0]
    receptor = common.backbone_residues(model[row["receptor_chain"]])
    peptide = common.backbone_residues(model[row["peptide_chain"]])
    reference = common.backbone(peptide)
    native_receptor = common.backbone([receptor[i] for i in common.retained_indices(row)])
    assert "".join(common.STANDARD_AA3_TO_AA1[r.name] for r in peptide) == "".join(p["amino_acid"] for p in positions)
    samples = [s for s in common.read_csv(common.analysis_root(RUN) / cid / "samples.csv") if s["hotspot_id"] in hotspots]
    assert len(samples) == 100 * len(hotspots)
    assert all(s["status"] == "ok" for s in samples)
    assert len({(s["hotspot_id"], int(s["sample_index"])) for s in samples}) == len(samples)
    counts = np.zeros((len(peptide), len(AA)), dtype=int)
    sample_hits = np.zeros(len(peptide), dtype=int)
    best = np.full(counts.shape, np.inf)
    owners = {}
    for sample in samples:
        xyz, fit, sequence = analysis.sample_backbone(sample["generated_path"], row, native_receptor,
                                             peptide_length=peptide_length)
        assert sequence == sample["sequence"]
        assert abs(fit - float(sample["receptor_rmsd_A"])) < 1e-6
        errors = np.sqrt(np.mean(np.sum((xyz[:, None] - reference[None]) ** 2, axis=-1), axis=-1))
        sample_hits += (errors < THRESHOLD).any(axis=0)
        for j, letter in enumerate(sequence):
            a = AA.index(letter)
            valid = errors[j] < THRESHOLD
            counts[:, a] += valid
            for i in np.flatnonzero(valid & (errors[j] < best[:, a])):
                best[i, a] = errors[j, i]
                owners[i, a] = dict(hotspot_id=sample["hotspot_id"], sample_index=int(sample["sample_index"]),
                                    generated_index=j + 1, generated_sequence=sequence,
                                    generated_path=sample["generated_path"])
    records = []
    for i, position in enumerate(positions):
        supported = "".join(letter for a, letter in enumerate(AA) if counts[i, a])
        assert bool(supported) == (position["covered"] == "True"), (cid, i)
        assert sample_hits[i] == int(position["hit_count"]), (cid, i)
        if supported:
            assert abs(best[i].min() - float(position["best_max_residue_rmsd_A"])) < 1e-7
        for a, letter in enumerate(AA):
            if counts[i, a]:
                records.append(dict(complex_id=cid, native_index=i + 1, amino_acid=letter,
                                    source_residue_count=int(counts[i, a]), rmsd_A=float(best[i, a]),
                                    threshold_A=THRESHOLD, source_samples=len(samples), **owners[i, a]))
    return cid, records


def intervals(vocabularies, interface, group):
    contacts = [i for i, value in enumerate(interface) if value]
    lo, hi = contacts[0], contacts[-1] + 1
    ranges = [(lo, hi)] if group == "full_interface" else [
        (start, end) for start in range(lo, hi) for end in range(start + 1, hi + 1)]
    return sorted([(start, end) for start, end in ranges
                   if 5 * sum(interface[start:end]) >= 4 * len(contacts)
                   and all(vocabularies[start:end])],
                  key=lambda pair: (-sum(interface[pair[0]:pair[1]]), pair[0], pair[1]))


def exclusive_terms(rectangle, previous):
    """Represent this sequence set minus earlier sets of the same length."""
    terms = [(1, rectangle)]
    for other in previous:
        additions = []
        for sign, current in terms:
            intersection = tuple("".join(sorted(set(a) & set(b))) for a, b in zip(current, other))
            if all(intersection):
                additions.append((-sign, intersection))
        terms.extend(additions)
    return terms


def joint_counts(rectangle, native, interface):
    """Exact counts indexed by matching interface and non-interface positions."""
    counts = {(0, 0): 1}
    for letters, original, contact in zip(rectangle, native, interface):
        correct = int(original in letters)
        wrong = len(letters) - correct
        updated = Counter()
        for (i, n), number in counts.items():
            if wrong:
                updated[i, n] += number * wrong
            if correct:
                updated[i + int(contact), n + int(not contact)] += number
        counts = dict(updated)
    assert sum(counts.values()) == math.prod(map(len, rectangle))
    return counts


def exclusive_counts(terms, native, interface):
    counts = Counter()
    for sign, rectangle in terms:
        for score, number in joint_counts(rectangle, native, interface).items():
            counts[score] += sign * number
    assert all(number >= 0 for number in counts.values())
    return {score: number for score, number in counts.items() if number}


def representative(terms, native, interface, goal, sources):
    """Find one sequence with the requested score, using geometry to order ties."""
    prefix = ""
    for index, letters in enumerate(terms[0][1]):
        for letter in sorted(letters, key=lambda a: (float(sources[index][a]["rmsd_A"]), a)):
            trial = prefix + letter
            correct_i = sum(a == b and contact for a, b, contact in zip(trial, native, interface))
            correct_n = sum(a == b and not contact for a, b, contact in zip(trial, native, interface))
            wanted = (goal[0] - correct_i, goal[1] - correct_n)
            remaining = [(sign, rectangle[len(trial):]) for sign, rectangle in terms
                         if all(a in allowed for a, allowed in zip(trial, rectangle))]
            possible = sum(sign * joint_counts(rectangle, native[len(trial):],
                                              interface[len(trial):]).get(wanted, 0)
                           for sign, rectangle in remaining)
            if possible > 0:
                prefix = trial
                break
        else:
            raise AssertionError("No sequence realizes the requested score")
    return prefix


def statistics(histogram):
    total = sum(histogram.values())
    if not total:
        return dict(mean_pct=None, median_pct=None, p90_pct=None, max_pct=None,
                    ge80_pct=None, ge90_pct=None, exact_pct=None)

    def quantile(fraction):
        cumulative = 0
        for score, count in sorted(histogram.items()):
            cumulative += count
            if cumulative >= total * fraction:
                return float(100 * score)

    return dict(mean_pct=float(100 * sum(score * count for score, count in histogram.items()) / total),
                median_pct=quantile(Fraction(1, 2)), p90_pct=quantile(Fraction(9, 10)),
                max_pct=float(100 * max(histogram)),
                ge80_pct=float(100 * sum(count for score, count in histogram.items() if score >= Fraction(4, 5)) / total),
                ge90_pct=float(100 * sum(count for score, count in histogram.items() if score >= Fraction(9, 10)) / total),
                exact_pct=float(100 * histogram.get(Fraction(1), 0) / total))


def analyze_case(cid, positions, candidates, group):
    native = "".join(p["amino_acid"] for p in positions)
    interface = [p["is_interface"] == "True" for p in positions]
    sources = [candidates.get((cid, i + 1), {}) for i in range(len(positions))]
    vocabs = ["".join(sorted(source)) for source in sources]
    ranges = intervals(vocabs, interface, group)
    previous = defaultdict(list)
    histograms = {scope: Counter() for scope in ("interface", "segment")}
    interval_rows = []
    best_choice, best_score = None, None
    for start, end in ranges:
        rectangle = tuple(vocabs[start:end])
        observed, mask = native[start:end], interface[start:end]
        terms = exclusive_terms(rectangle, previous[end - start])
        joint = exclusive_counts(terms, observed, mask)
        previous[end - start].append(rectangle)
        number = sum(joint.values())
        contact_count = sum(mask)
        for (correct_i, correct_n), count in joint.items():
            histograms["interface"][Fraction(correct_i, contact_count)] += count
            histograms["segment"][Fraction(correct_i + correct_n, end - start)] += count
        interval_rows.append(dict(complex_id=cid, group=group, start_index=start + 1, end_index=end,
                                  native_sequence=observed, length=end - start, interface_residues=contact_count,
                                  interface_coverage_pct=100 * contact_count / sum(interface),
                                  unique_sequences=math.prod(map(len, rectangle)), assigned_unique_sequences=number,
                                  source_combinations=math.prod(sum(int(r["source_residue_count"]) for r in source.values())
                                                                for source in sources[start:end])))
        if joint:
            score = max(joint, key=lambda k: (k[0], sum(k)))
            ranking = (Fraction(score[0], contact_count), Fraction(sum(score), end - start), contact_count, -start)
            if best_score is None or ranking > best_score:
                sequence = representative(terms, observed, mask, score, sources[start:end])
                best_choice = (start, end, sequence, score)
                best_score = ranking
    total = sum(histograms["interface"].values())
    assert sum(histograms["segment"].values()) == total
    result = dict(complex_id=cid, group=group, native_sequence=native, peptide_length=len(native),
                  total_interface_residues=sum(interface), eligible=bool(total), eligible_intervals=len(ranges),
                  unique_sequences=total)
    for scope, histogram in histograms.items():
        result.update({f"{scope}_{key}": value for key, value in statistics(histogram).items()})
    result.update(representative_start=None, representative_end=None, representative_native=None,
                  representative_sequence=None, representative_interface_coverage_pct=None,
                  representative_interface_identity_pct=None, representative_segment_identity_pct=None,
                  representative_interface_rmsd_A=None, representative_segment_rmsd_A=None,
                  representative_source_combinations=None)
    selected = []
    if best_choice:
        start, end, sequence, score = best_choice
        mask = interface[start:end]
        errors = np.array([float(sources[i][a]["rmsd_A"]) for i, a in zip(range(start, end), sequence)])
        assert (errors < THRESHOLD).all()
        assert sum(a == b and contact for a, b, contact in zip(sequence, native[start:end], mask)) == score[0]
        assert sum(a == b for a, b in zip(sequence, native[start:end])) == sum(score)
        supporting_ranges = [(a, b) for a, b in ranges if b - a == len(sequence)
                             and all(letter in vocabs[i] for i, letter in zip(range(a, b), sequence))]
        assert supporting_ranges[0] == (start, end)
        multiplicity = sum(math.prod(int(sources[i][letter]["source_residue_count"])
                                    for i, letter in zip(range(a, b), sequence)) for a, b in supporting_ranges)
        result.update(representative_start=start + 1, representative_end=end, representative_native=native[start:end],
                      representative_sequence=sequence, representative_interface_coverage_pct=100 * sum(mask) / sum(interface),
                      representative_interface_identity_pct=100 * score[0] / sum(mask),
                      representative_segment_identity_pct=100 * sum(score) / len(sequence),
                      representative_interface_rmsd_A=float(np.sqrt(np.mean(errors[np.array(mask)] ** 2))),
                      representative_segment_rmsd_A=float(np.sqrt(np.mean(errors ** 2))),
                      representative_source_combinations=multiplicity)
        assert result["representative_interface_identity_pct"] == result["interface_max_pct"]
        selected = [dict(group=group, native_amino_acid=positions[i]["amino_acid"],
                         is_interface=interface[i], native_chain=positions[i]["chain"],
                         native_residue=positions[i]["source_residue"],
                         native_insertion_code=positions[i]["source_insertion_code"], **sources[i][letter])
                    for i, letter in zip(range(start, end), sequence)]
    return result, histograms, interval_rows, selected


def main():
    sites = defaultdict(set)
    for row in common.read_csv(common.model_mapping(RUN, "rfd4")):
        sites[row["complex_id"]].add(row["hotspot_id"])
    positions = {}
    for cid in sorted(sites):
        rows = [r for r in common.read_csv(common.analysis_root(RUN) / cid / "residue_coverage.csv")
                if int(r["prefix"]) == 100 and float(r["threshold_A"]) == THRESHOLD
                and int(r["min_run_length"]) == 1]
        rows.sort(key=lambda r: int(r["native_index"]))
        assert [int(r["native_index"]) for r in rows] == list(range(1, len(rows) + 1)) and rows
        positions[cid] = rows
    assert set(sites) == set(positions) and len(sites) == 67
    assert sum(map(len, sites.values())) == 1329
    if not CATALOG.exists():
        collected = []
        with ProcessPoolExecutor(max_workers=24) as pool:
            jobs = [pool.submit(collect_candidates, (cid, sorted(sites[cid]), rows)) for cid, rows in positions.items()]
            for number, future in enumerate(as_completed(jobs), 1):
                cid, records = future.result()
                collected.extend(records)
                print(f"Candidates checked: {number}/67 {cid}", flush=True)
        collected.sort(key=lambda r: (r["complex_id"], r["native_index"], r["amino_acid"]))
        common.write_csv(CATALOG, collected)
    candidates = defaultdict(dict)
    for row in common.read_csv(CATALOG):
        assert float(row["threshold_A"]) == THRESHOLD and float(row["rmsd_A"]) < THRESHOLD
        assert int(row["source_samples"]) == 100 * len(sites[row["complex_id"]])
        key = (row["complex_id"], int(row["native_index"]))
        assert row["amino_acid"] not in candidates[key]
        candidates[key][row["amino_acid"]] = row
    for cid, rows in positions.items():
        for i, row in enumerate(rows, 1):
            source = candidates.get((cid, i), {})
            assert bool(source) == (row["covered"] == "True")
            assert int(row["hit_count"]) <= sum(int(r["source_residue_count"]) for r in source.values()) <= 5 * int(row["hit_count"])
            if source:
                assert abs(min(float(r["rmsd_A"]) for r in source.values()) - float(row["best_max_residue_rmsd_A"])) < 1e-7
    cases, distributions, windows, chosen, summaries = [], [], [], [], []
    for group in GROUPS:
        mixtures = {scope: Counter() for scope in ("interface", "segment")}
        group_cases = []
        for cid, rows in sorted(positions.items()):
            case, histograms, interval_rows, selection = analyze_case(cid, rows, candidates, group)
            group_cases.append(case)
            cases.append(case)
            windows.extend(interval_rows)
            chosen.extend(selection)
            for scope, histogram in histograms.items():
                for score, count in sorted(histogram.items()):
                    distributions.append(dict(complex_id=cid, group=group, scope=scope, identity_numerator=score.numerator,
                                              identity_denominator=score.denominator, identity_pct=float(100 * score),
                                              sequence_count=count, probability=count / case["unique_sequences"]))
                    mixtures[scope][score] += Fraction(count, case["unique_sequences"])
        eligible = [row for row in group_cases if row["eligible"]]
        for scope, histogram in mixtures.items():
            summary = dict(group=group, scope=scope, total_targets=len(group_cases), eligible_targets=len(eligible),
                           unique_sequences=sum(row["unique_sequences"] for row in eligible),
                           targets_with_exact_match=sum(row[f"{scope}_exact_pct"] > 0 for row in eligible),
                           mean_target_max_pct=sum(row[f"{scope}_max_pct"] for row in eligible) / len(eligible),
                           **statistics(histogram))
            summaries.append(summary)
    outputs = {"cases.csv": cases, "distribution.csv.gz": distributions, "intervals.csv": windows,
               "representative_sources.csv.gz": chosen, "summary.csv": summaries}
    for suffix, rows in outputs.items():
        common.write_csv(FINAL / f"rfd4_sequence_space_{suffix}", rows)
    print(json.dumps(summaries, indent=2), flush=True)


if __name__ == "__main__":
    main()
