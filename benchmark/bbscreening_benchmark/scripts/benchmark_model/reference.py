"""Read prepared native topology without inferring backbone bonds from cyclization labels."""

from functools import lru_cache
import json
from pathlib import Path

from benchmark_common import BACKBONE, heavy_atoms


def residues(chain):
    return [residue for residue in chain
            if not residue.is_water() and all(atom in heavy_atoms(residue) for atom in BACKBONE)]


def native_runs(length, edges, size):
    if size > length:
        return []
    runs = []
    for start in range(length):
        indices = [(start + offset) % length for offset in range(size)]
        if all(edges[index] for index in indices[:-1]):
            runs.append(indices)
    return runs


@lru_cache(maxsize=32)
def reference_data(path):
    return json.loads(Path(path).read_text())
