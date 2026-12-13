"""Audit Direct candidates using the original receptor, native chains and geometry protocol."""
import bz2
import csv
import lzma
from functools import lru_cache
from pathlib import Path
import sys
from types import SimpleNamespace

import gemmi
import numpy as np
from scipy.spatial import cKDTree
import yaml

import experiment_paths as paths
sys.path[:0] = [str(paths.REPO / "src"), str(paths.ENGINE / "src"),
                str(paths.REPO / "method_development/rfdscreening/bbscreening_benchmark/scripts/benchmark_model")]
from benchmark_common import backbone, retained_indices
from structure_io import backbone_residues
from afscreening.structures import AA3_TO_AA1, proper_kabsch
from fragment_stitch_v3.common import read_json
from fragment_stitch_v3.prepare.structures import BACKBONE as BB, read_model_file
from fragment_stitch_v3.score.raw import _Atoms, _sterics
from fragment_stitch_v3.stitch.geometry import resolve_geometry_settings, validate_backbone

DIRECT_PROTOCOL = yaml.safe_load((paths.CODE / "direct_audit.yaml").read_text())
STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _read(path):
    path = Path(path)
    if path.suffix in (".bz2", ".xz"):
        opener = bz2.open if path.suffix == ".bz2" else lzma.open
        with opener(path, "rt") as stream:
            content = stream.read()
        if Path(path.stem).suffix.lower() in (".cif", ".mmcif"):
            return gemmi.make_structure_from_block(gemmi.cif.read_string(content).sole_block())
        return gemmi.read_structure_string(content, format=gemmi.CoorFormat.Pdb)
    return read_model_file(path)


def _residue_key(chain, residue):
    return chain, int(residue.seqid.num), residue.seqid.icode.strip("\x00 ")


def _residues(structure, chains):
    if len(structure) != 1:
        raise ValueError("ambiguous_model")
    rows = {}
    for chain in structure[0]:
        if chain.name not in chains:
            continue
        for residue in chain:
            if residue.name not in AA3_TO_AA1:
                continue
            key = _residue_key(chain.name, residue)
            if key in rows:
                raise ValueError("duplicate_receptor_residue")
            rows[key] = residue
    return rows


def _atoms(residue):
    atoms = {}
    for atom in residue:
        if atom.element.is_hydrogen or atom.occ <= 0:
            continue
        if atom.name in atoms:
            raise ValueError("ambiguous_atom_identity")
        xyz = np.asarray(list(atom.pos), dtype=float)
        if not np.isfinite(xyz).all():
            raise ValueError("nonfinite_atom")
        atoms[atom.name] = atom
    return atoms


def _backbone(residue):
    atoms = {}
    for atom in residue:
        if atom.name not in BB or atom.occ <= 0:
            continue
        if atom.name in atoms:
            raise ValueError("ambiguous_backbone_atom")
        atoms[atom.name] = atom
    if any(name not in atoms for name in BB):
        raise ValueError("incomplete_backbone")
    xyz = np.asarray([list(atoms[name].pos) for name in BB], dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError("nonfinite_backbone")
    return xyz


def receptor_fit(reference, generated, mapping):
    """Fit exact mapped receptor atom identities; residue numbers may contain gaps."""
    if not mapping:
        raise ValueError("missing_receptor_mapping")
    chains = {str(row["output_chain"]) for row in mapping}
    fixed = _residues(reference, {"A"})
    moving = _residues(generated, chains)
    sources, destinations, fixed_bb, moving_bb = set(), set(), [], []
    for row in mapping:
        source = ("A", int(row["source_index"]), "")
        destination = (str(row["output_chain"]), int(row["output_residue"]),
                       str(row.get("output_insertion_code", "")))
        if source in sources or destination in destinations:
            raise ValueError("duplicate_receptor_mapping")
        sources.add(source)
        destinations.add(destination)
        if source not in fixed or destination not in moving:
            raise ValueError("missing_mapped_receptor_residue")
        if fixed[source].name != moving[destination].name:
            raise ValueError("receptor_identity_mismatch")
        fixed_bb.append(_backbone(fixed[source]))
        moving_bb.append(_backbone(moving[destination]))
    if set(moving) != destinations:
        raise ValueError("unmapped_generated_receptor_residue")
    reference_bb = np.asarray(fixed_bb).reshape(-1, 3)
    generated_bb = np.asarray(moving_bb).reshape(-1, 3)
    rotation, translation, rmsd, determinant = proper_kabsch(generated_bb, reference_bb)
    residuals = np.linalg.norm(generated_bb @ rotation + translation - reference_bb, axis=1)
    return rotation, translation, dict(receptor_fit_rmsd_A=float(rmsd),
        receptor_fit_max_error_A=float(residuals.max()), receptor_fit_atoms=len(reference_bb),
        receptor_fit_determinant=float(determinant))


def case_config(task):
    target = task["pdb"]
    frozen = (paths.BLIND / "shared_inputs_11targets" if task["split"] == "stage2" else
              paths.V2 / "02_p0_0b_v1_on_v2_10k/shared_inputs_12targets") / target
    return {"reference": reference_structure(task["pdb"]),
            "selected_hotspots": read_json(frozen / "epitope.json")}


@lru_cache(maxsize=None)
def reference_structure(pdb):
    row = native_sources()[pdb]
    native = _read(paths.stored_path(row["pdb_path"]))[0]
    retained = backbone_residues(native[row["receptor_chain"]])
    receptor = gemmi.Chain("A")
    for index in retained_indices(row):
        residue = retained[index].clone()
        residue.seqid = gemmi.SeqId(index + 1, " ")
        receptor.add_residue(residue)
    model = gemmi.Model("1")
    model.add_chain(receptor)
    reference = gemmi.Structure()
    reference.add_model(model)
    return reference


def make_context(task):
    cfg = case_config(task)
    reference = cfg["reference"]
    sites = {(row["chain"], row["residue"], row["insertion_code"]) for row in cfg["selected_hotspots"]}
    coords, radii, labels, site_atoms = [], [], [], []
    found = set()
    for residue in reference[0]["A"]:
        key = _residue_key("A", residue)
        for atom in residue:
            if atom.element.is_hydrogen or atom.occ <= 0:
                continue
            xyz = list(atom.pos)
            coords.append(xyz)
            radii.append(atom.element.vdw_r)
            labels.append(f"A/{residue.seqid}/{residue.name}/{atom.name}")
            if key in sites:
                site_atoms.append(xyz)
                found.add(key)
    if not sites or sites != found:
        raise ValueError("The complete declared epitope is required")
    settings = resolve_geometry_settings(DIRECT_PROTOCOL["geometry_settings"])
    if settings["backbone_vdw_fraction"] != .70:
        raise ValueError("Direct baseline requires the declared backbone VdW fraction 0.70")
    tree = cKDTree(coords)
    inputs = SimpleNamespace(environment=(tree, labels, np.asarray(radii)), site_tree=cKDTree(site_atoms),
                             settings=settings)
    receptor = SimpleNamespace(tree=tree, atoms=SimpleNamespace(coords=tree.data, radii=np.asarray(radii)))
    record = native_sources()[task["pdb"]]
    source = _read(paths.stored_path(record["pdb_path"]))
    native = backbone(backbone_residues(source[0][record["peptide_chain"]]))
    return SimpleNamespace(inputs=inputs, reference=reference, native=native,
                           receptor=receptor, scoring=DIRECT_PROTOCOL["scoring"])


@lru_cache(maxsize=1)
def native_sources():
    with (paths.DIRECT / "selected_hydrophobic_hotspots.csv").open() as stream:
        return {row["complex_id"]: row for row in csv.DictReader(stream)}


def validate_aligned(backbone, inputs):
    tree, _, radii = inputs.environment
    valid, reason = validate_backbone(backbone, tree, False, inputs.settings,
                                     trans_junction_indices=(), receptor_radii=radii)
    distance = float(inputs.site_tree.query(np.asarray(backbone).reshape(-1, 3))[0].min())
    contact = distance <= 5.0
    if valid and not contact:
        valid, reason = False, "no_declared_epitope_contact"
    return valid, reason, distance


def native_span_rmsd(backbone, native):
    if len(native) < len(backbone):
        return None
    return min(float(np.sqrt(np.mean(np.sum((backbone - native[start:start + len(backbone)]) ** 2, axis=-1))))
               for start in range(len(native) - len(backbone) + 1))


def inspect_generated(task, path, context=None):
    """Return row, aligned backbone, and diagnostics without modifying either structure."""
    context = make_context(task) if context is None else context
    path = Path(path)
    row = dict(pdb=task["pdb"], source_path=str(path), valid=False, reason="unreadable",
               sequence="", contains_cys=False, readable_backbone=False)
    backbone, diagnostics = None, {}
    try:
        generated = _read(path)
        if len(generated) != 1:
            raise ValueError("ambiguous_model")
        receptor_chains = {str(r["output_chain"]) for r in task["receptor_output_mapping"]}
        peptides = [[r for r in chain if r.name in AA3_TO_AA1] for chain in generated[0]
                    if chain.name not in receptor_chains]
        peptides = [p for p in peptides if p]
        if len(peptides) != 1:
            raise ValueError("ambiguous_peptide_chain")
        residues = peptides[0]
        if len(residues) != task["target_length"]:
            raise ValueError("incorrect_peptide_length")
        ids = [str(r.seqid) for r in residues]
        if len(ids) != len(set(ids)):
            raise ValueError("duplicate_peptide_residue")
        names = [r.name for r in residues]
        sequence = "".join(AA3_TO_AA1[name] for name in names)
        row.update(sequence=sequence, contains_cys="C" in sequence)
        rotation, translation, fit = receptor_fit(context.reference, generated, task["receptor_output_mapping"])
        row.update(fit)
        raw_backbone = np.asarray([_backbone(r) for r in residues])
        backbone = raw_backbone @ rotation + translation
        row.update(readable_backbone=True, native_bbRMSD_A=native_span_rmsd(backbone, context.native))
        # The same rigid transform carries every deposited peptide atom into the reference frame.
        try:
            atom_rows = [(i, r.name, name, atom.element.name.upper(),
                          np.asarray(list(atom.pos)) @ rotation + translation, atom.charge)
                         for i, r in enumerate(residues) for name, atom in _atoms(r).items()]
            atoms = _Atoms(atom_rows)
            raw_sterics = _sterics(atoms, names, False, context.receptor, context.inputs.settings,
                                  context.scoring["clash_cutoff_A"], context.scoring["vdw_overlap_cutoff_A"])
            row.update(raw_severe_clashes=raw_sterics["n_severe_clashes"],
                       raw_max_clash_excess_A=raw_sterics["max_clash_excess_A"])
            diagnostics["raw_sterics"] = raw_sterics
        except ValueError as error:
            row["raw_sterics_error"] = str(error)
        valid, reason, distance = validate_aligned(backbone, context.inputs)
        if valid and not set(sequence) <= STANDARD_AA:
            valid, reason = False, "nonstandard_sequence"
        row.update(valid=valid, reason=reason, epitope_min_distance_A=distance)
        diagnostics.update(rotation=rotation.tolist(), translation=translation.tolist(), receptor_fit=fit)
    except (ValueError, KeyError, RuntimeError, OSError) as error:
        row.update(valid=False, reason=str(error) if isinstance(error, ValueError) else type(error).__name__,
                   error_detail=str(error))
    return dict(row=row, backbone=backbone, diagnostics=diagnostics)
