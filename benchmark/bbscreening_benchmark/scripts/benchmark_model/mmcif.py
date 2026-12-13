"""Preserve chemical-component typing when exporting constructed mmCIF models."""
from __future__ import annotations

import gemmi


_L_AMINO_ACIDS = frozenset(
    "ALA ARG ASN ASP CYS GLN GLU HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
)


def _component_type(component_id: str) -> str | None:
    if component_id in _L_AMINO_ACIDS:
        return "L-peptide linking"
    if component_id == "GLY":
        return "peptide linking"
    residue = gemmi.find_tabulated_residue(component_id)
    if residue.kind == gemmi.ResidueKind.AAD:
        return "D-peptide linking"
    if residue.is_amino_acid():
        return "peptide linking"
    if residue.kind == gemmi.ResidueKind.RNA:
        return "RNA linking"
    if residue.kind == gemmi.ResidueKind.DNA:
        return "DNA linking"
    return None


def ensure_chemical_component_types(document: gemmi.cif.Document) -> gemmi.cif.Document:
    """Fill absent known monomer types without changing coordinates or explicit types."""
    for block in document:
        if not block.find_values("_chem_comp.id"):
            continue
        if not block.find_values("_chem_comp.type"):
            category = block.get_mmcif_category("_chem_comp.")
            category["type"] = [False] * len(category["id"])
            block.set_mmcif_category("_chem_comp.", category)
        for row in block.find(["_chem_comp.id", "_chem_comp.type"]):
            if not gemmi.cif.is_null(row[1]):
                continue
            component_id = gemmi.cif.as_string(row[0]).upper()
            component_type = _component_type(component_id)
            if component_type is not None:
                row[1] = gemmi.cif.quote(component_type)
    return document


def make_mmcif_document(structure: gemmi.Structure) -> gemmi.cif.Document:
    """Build a native Gemmi document with viewer-readable known monomer types."""
    return ensure_chemical_component_types(structure.make_mmcif_document())
