"""The trial's shared AF3 input recipe and complete-prediction checks."""
from copy import deepcopy
import json
import math
from pathlib import Path

import numpy as np
import zstandard

from afscreening.structures import (
    AA3_TO_AA1, MODEL_SUFFIXES, confidence_path, deposited_backbone,
    encoded_chain_residues, expand_input_assets,
)
from rfdscreening.af3 import AF3_SEEDS
from rfdscreening.analysis import SAMPLE_PATTERN, read_model, read_text


EXPECTED_MODELS = frozenset((seed, sample) for seed in AF3_SEEDS for sample in range(5))


def expected_input(target, sequence):
    payload = deepcopy(target)
    payload.update(name="lin_" + sequence.lower(), modelSeeds=list(AF3_SEEDS))
    payload["sequences"].append({"protein": {
        "id": "B", "sequence": sequence, "modifications": [], "templates": [],
        "unpairedMsa": "", "pairedMsa": "",
    }})
    return payload


def sample_files(directory):
    """Require one model and its corresponding summary, including lossless formats."""
    directory = Path(directory)
    models = [path for suffix in MODEL_SUFFIXES for path in directory.glob("*" + suffix)]
    models.extend(path for compression in ("", ".gz", ".zst")
                  if (path := directory / ("model.cif" + compression)).is_file())
    if len(models) != 1:
        raise ValueError(f"Expected one CIF in {directory}, found {len(models)}")
    try:
        summary = confidence_path(models[0])
    except (FileNotFoundError, ValueError):
        summaries = [path for name in ("summary_confidences.json", "summary.json")
                     for compression in ("", ".gz", ".zst")
                     if (path := directory / (name + compression)).is_file()]
        if len(summaries) != 1:
            raise ValueError(f"Expected one summary in {directory}, found {len(summaries)}")
        summary = summaries[0]
    return summary, models[0]


def verify_prediction(directory, sequence, target, *, input_paths=()):
    """Validate saved input provenance and all 15 models before accepting a cache hit."""
    directory = Path(directory)
    result = {"complete": False, "reason": "", "sample_count": 0, "protocol_match": False}
    try:
        paths = sorted(set(Path(path) for path in input_paths if Path(path).is_file()))
        if not paths:
            raise ValueError("Missing saved AF3 input provenance")
        expected = expected_input(target, sequence)
        for path in paths:
            actual = expand_input_assets(json.loads(read_text(path)), path)
            if actual != expected:
                raise ValueError(f"Saved AF3 input differs from the locked receptor/MSA/templates/seeds/peptide: {path}")
        result["protocol_match"] = True
        marker = json.loads((directory / ".complete").read_text())
        if not isinstance(marker, dict):
            raise ValueError("Completion marker must be a JSON object")
        if marker.get("sample_count") != len(EXPECTED_MODELS):
            raise ValueError(f"Incomplete marker: sample_count={marker.get('sample_count')!r}")
        samples = {}
        for path in directory.glob("seed-*_sample-*"):
            match = SAMPLE_PATTERN.fullmatch(path.name)
            if not match or not path.is_dir():
                raise ValueError(f"Invalid model directory: {path.name}")
            pair = tuple(map(int, match.groups()))
            if pair in samples:
                raise ValueError(f"Duplicate seed/sample: {pair}")
            samples[pair] = path
        if samples.keys() != EXPECTED_MODELS:
            raise ValueError(f"Expected seeds 42,43,44 × samples 0..4; missing={sorted(EXPECTED_MODELS - samples.keys())}, unexpected={sorted(samples.keys() - EXPECTED_MODELS)}")
        receptor_sequence = target["sequences"][0]["protein"]["sequence"]
        for pair in sorted(samples):
            summary_path, model_path = sample_files(samples[pair])
            summary = json.loads(read_text(summary_path))
            if not isinstance(summary, dict):
                raise ValueError(f"Confidence summary must be a JSON object: {summary_path}")
            iptm = float(summary["iptm"])
            ranking_score = summary.get("ranking_score")
            if not math.isfinite(iptm) or (ranking_score is not None and not math.isfinite(float(ranking_score))):
                raise ValueError(f"Non-finite confidence: {summary_path}")
            model = read_model(model_path)
            for chain, expected_sequence in (("A", receptor_sequence), ("B", sequence)):
                residues = encoded_chain_residues(model, chain)
                observed = "".join(AA3_TO_AA1[residue.name] for residue in residues)
                if observed != expected_sequence:
                    raise ValueError(f"Chain {chain} sequence mismatch: {model_path}")
                backbone = deposited_backbone(residues)
                if backbone.shape != (len(expected_sequence), 4, 3) or not np.isfinite(backbone).all():
                    raise ValueError(f"Invalid chain {chain} backbone: {model_path}")
                if not all(math.isfinite(atom.b_iso) for residue in residues for atom in residue):
                    raise ValueError(f"Non-finite pLDDT: {model_path}")
            result["sample_count"] += 1
        result["complete"] = True
    except (OSError, EOFError, ValueError, KeyError, TypeError, IndexError, RuntimeError, zstandard.ZstdError) as exc:
        result["reason"] = str(exc)
    return result
