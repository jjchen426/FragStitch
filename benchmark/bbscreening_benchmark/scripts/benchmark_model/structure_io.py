"""Read RFD structure files and select complete standard backbone residues."""

import gzip
from pathlib import Path

import gemmi


STANDARD_AA3_TO_AA1 = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))
BACKBONE = ("N", "CA", "C", "O")


# Matches foundry.constants.TIP_BY_RESTYPE used by the original RFD3 experiment.
SURFACE_TIP_ATOMS = {
    "W": "CG,CD1,CD2,NE1,CE2,CE3,CZ2,CZ3,CH2",
    "H": "CG,ND1,CD2,CE1,NE2",
    "Y": "CZ,OH",
    "F": "CG,CD1,CD2,CE1,CE2,CZ",
    "N": "CB,CG,OD1,ND2",
    "D": "CB,CG,OD1,OD2",
    "Q": "CG,CD,OE1,NE2",
    "E": "CG,CD,OE1,OE2",
    "C": "CB,SG",
    "S": "CB,OG",
    "T": "CB,OG1",
    "L": "CB,CG,CD1,CD2",
    "V": "CG1,CG2",
    "I": "CB,CG2",
    "M": "SD,CE",
    "K": "CE,NZ",
    "R": "CD,NE,CZ,NH1,NH2",
}


def read_structure(path):
    path = Path(path)
    if path.name.endswith(".zst"):
        import zstandard
        with zstandard.open(path, "rt") as handle:
            text = handle.read()
    elif path.name.endswith(".gz"):
        text = gzip.decompress(path.read_bytes()).decode()
    else:
        text = path.read_text()
    if path.name.removesuffix(".gz").removesuffix(".zst").endswith(".pdb"):
        return gemmi.read_pdb_string(text)
    return gemmi.make_structure_from_block(gemmi.cif.read_string(text).sole_block())


def backbone_residues(chain, *, allow_unknown=False):
    residues = []
    for residue in chain:
        names = {atom.name for atom in residue}
        if residue.name not in STANDARD_AA3_TO_AA1 and not (allow_unknown and residue.name == "UNK"):
            if {"N", "CA"} <= names:
                raise ValueError(f"Expected standard amino acid: {chain.name}{residue.seqid} {residue.name}")
            continue
        if not set(BACKBONE) <= names:
            raise ValueError(f"Missing backbone atoms: {chain.name}{residue.seqid}")
        residues.append(residue)
    return residues
