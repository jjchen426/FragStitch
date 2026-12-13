"""Compute full-receptor exposure and validate inclusive source-residue crops."""

from pathlib import Path
import re

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, ShrakeRupley

from benchmark_common import STANDARD_AA3_TO_AA1


def receptor_sasa(path, receptor_chains, settings):
    """Keep every selected receptor chain together before measuring residue SASA."""
    parser = MMCIFParser if Path(path).suffix.lower() in {".cif", ".mmcif"} else PDBParser
    structure = parser(QUIET=True).get_structure("native", str(path))
    model = structure[0]
    receptor_chains = set(receptor_chains)
    missing = receptor_chains - {chain.id for chain in model}
    if missing:
        raise ValueError(f"{path}: missing receptor chains {sorted(missing)}")
    for other in list(structure):
        if other.id != 0:
            structure.detach_child(other.id)
    for chain in list(model):
        if chain.id not in receptor_chains:
            model.detach_child(chain.id)
            continue
        for residue in list(chain):
            if residue.resname not in STANDARD_AA3_TO_AA1:
                chain.detach_child(residue.id)
                continue
            for atom in list(residue):
                if atom.element in {"H", "D"}:
                    residue.detach_child(atom.id)
    ShrakeRupley(probe_radius=settings["sasa_probe_radius_A"],
                n_points=settings["sasa_sphere_points"]).compute(structure, level="R")
    return {(chain.id, residue.id[1], residue.id[2].strip()): float(residue.sasa)
            for chain in model for residue in chain}


def crop_receptor(cid, full, distances, settings):
    """Keep inclusive source ranges and require contact, spatial and sequence buffers."""
    crop = settings.get("crop", {})
    distances = np.asarray(distances)

    def configured(name, default):
        values = crop.get(name, {})
        return values.get(cid, values.get(cid.lower(), values.get(cid.upper(), default)))

    def position(chain, marker, *, end=False):
        match = re.fullmatch(r"([A-Z]?)(-?\d+)([A-Za-z]?)", str(marker))
        if match is None:
            raise ValueError(f"{cid}: invalid crop marker {chain}:{marker}")
        aa, number, insertion = match.groups()
        positions = [i for i, (source_chain, residue) in enumerate(full)
                     if source_chain == chain and residue.seqid.num == int(number)
                     and (not aa and not insertion or str(residue.seqid.icode).strip() == insertion)]
        if not positions or (aa and (len(positions) != 1 or STANDARD_AA3_TO_AA1.get(full[positions[0]][1].name) != aa)):
            raise ValueError(f"{cid}: crop marker {chain}:{marker} does not match the native residue")
        return positions[-1] if end else positions[0]

    regions = configured("retained_regions", None)
    cuts = [] if regions is not None else configured("deletions", [])
    keep = np.ones(len(full), dtype=bool)
    if regions:
        keep[:] = False
        for chain, start_marker, end_marker in regions:
            start, end = position(chain, start_marker), position(chain, end_marker, end=True)
            if start > end:
                raise ValueError(f"{cid}: crop interval is reversed: {chain}:{start_marker}-{end_marker}")
            keep[start:end + 1] |= np.asarray([source_chain == chain for source_chain, _ in full[start:end + 1]])
    elif cuts:
        chains = {chain for chain, _ in full}
        if len(chains) != 1:
            raise ValueError(f"{cid}: recorded deletion crops require a single receptor chain")
        chain = next(iter(chains))
        for cut in cuts:
            if cut.startswith("-"):
                start, end = 0, position(chain, cut[1:], end=True)
            elif cut.endswith("-"):
                start, end = position(chain, cut[:-1]), len(full) - 1
            else:
                left, right = cut.split("-")
                start, end = position(chain, left), position(chain, right, end=True)
            if start > end:
                raise ValueError(f"{cid}: crop interval is reversed: {cut}")
            keep[start:end + 1] = False
    indices = np.flatnonzero(keep)
    if not len(indices):
        raise ValueError(f"{cid}: crop removed the whole receptor")
    cutoff = float(settings["hotspot_distance_max_A"])
    if np.any(distances[~keep] <= cutoff):
        raise ValueError(f"{cid}: crop removes a residue inside the generation hotspot radius")
    removed = [f"{chain}:{residue.seqid.num}{str(residue.seqid.icode).strip()}"
               for (chain, residue), retained, distance in zip(full, keep, distances)
               if not retained and distance < float(crop.get("spatial_buffer_A", 8.0))]
    allowed = set(configured("allowed_spatial_exceptions", []))
    # Recorded linear deletion plans used a whole-target spatial exception.
    legacy_exception = bool(cuts) and cid in crop.get("exceptions", [])
    if legacy_exception:
        allowed.update(removed)
    unapproved = [label for label in removed if label not in allowed]
    if unapproved:
        raise ValueError(f"{cid}: removed residues violate the spatial buffer: {', '.join(unapproved)}")
    breaks = [i for i in range(1, len(indices))
              if indices[i] != indices[i - 1] + 1 or full[indices[i]][0] != full[indices[i - 1]][0]]
    segments = np.split(indices, breaks)
    buffers = []
    for segment in segments:
        contacts = segment[distances[segment] <= cutoff]
        if not len(contacts):
            continue
        if segment[0] > 0 and full[segment[0] - 1][0] == full[segment[0]][0]:
            buffers.append(int(contacts[0] - segment[0]))
        if segment[-1] < len(full) - 1 and full[segment[-1] + 1][0] == full[segment[-1]][0]:
            buffers.append(int(segment[-1] - contacts[-1]))
    if buffers and min(buffers) < int(crop.get("min_sequence_buffer", 5)):
        raise ValueError(f"{cid}: crop sequence buffer is only {min(buffers)} residues")
    return keep, {"complex_id": cid, "deletions": ",".join(cuts), "cropped": bool(np.any(~keep)),
                  "source_receptor_length": len(full), "receptor_length": len(indices),
                  "retained_ranges": ",".join(f"{part[0] + 1}-{part[-1] + 1}" for part in segments),
                  "retained_segments": len(segments),
                  "minimum_deleted_distance_A": float(distances[~keep].min()) if np.any(~keep) else None,
                  "minimum_sequence_buffer": min(buffers) if buffers else None,
                  "spatial_buffer_exception": legacy_exception or bool(removed),
                  "removed_within_spatial_buffer": ";".join(removed),
                  "allowed_spatial_exceptions": ";".join(label for label in removed if label in allowed)}
