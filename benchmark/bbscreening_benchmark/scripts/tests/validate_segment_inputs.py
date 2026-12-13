"""Parse native conditions on CPU, without loading a model or checkpoint."""

import argparse
import json
from pathlib import Path

import numpy as np
import yaml


def rfd4(root):
    from biotite.structure import get_residue_starts
    from atomworks.ml.utils.expandable_segment import realize_expandable_segments
    from rfproteina.conditions import C_CRDGRP, C_HOT
    from rfproteina.conditions_reporting import run_pipeline_validation
    from rfproteina.inference_utils.condition_spec import build_annotated_atom_array_from_condition_spec

    peptide_length = yaml.safe_load((root / "settings.yaml").read_text())["peptide_length"]
    checks = 0
    paths = sorted((root / "_work/rfd4").glob("*/input.yaml"))
    for path in paths:
        specs = yaml.safe_load(path.read_text())
        task = yaml.safe_load(next(path.parent.glob("*.task.yaml")).read_text())
        segments = json.loads(task["row"]["segments_json"])
        expected = {(s["chain"], number) for s in segments for number in range(1, s["length"] + 1)}
        for segment in segments:
            chain = segment["chain"]
            matches = [spec for spec in specs.values() if f"sel('{chain}/" in spec["conditions"]["C_HOT"]["true"][0]["select"]]
            if not matches:
                continue
            atoms = build_annotated_atom_array_from_condition_spec(matches[0], spec_dir=path.parent)["atom_array"]
            errors = run_pipeline_validation(atoms)
            assert not errors, (path.parent.name, errors)
            expanded = realize_expandable_segments(atoms.copy())
            starts = get_residue_starts(expanded)
            actual = {(str(expanded.chain_id[i]), int(expanded.res_id[i])) for i in starts if str(expanded.chain_id[i]) in {s["chain"] for s in segments}}
            assert actual == expected, (path.parent.name, actual - expected, expected - actual)
            assert len(starts) == len(expected) + peptide_length, path
            receptor = np.isin(atoms.chain_id, [s["chain"] for s in segments])
            backbone = receptor & np.isin(atoms.atom_name, ["N", "CA", "C", "O"])
            assert set(C_CRDGRP.annotation(atoms)[backbone]) == {1}, path
            assert C_HOT.mask(atoms).any(), path
            bonds = atoms.bonds.as_array()[:, :2]
            assert not np.any(atoms.chain_id[bonds[:, 0]] != atoms.chain_id[bonds[:, 1]]), path
            checks += 1
    return {"rfd4_target_inputs": len(paths), "rfd4_chain_condition_checks": checks}


def boltzgen(root):
    from boltzgen.data.parse.schema import YamlDesignParser
    peptide_length = yaml.safe_load((root / "settings.yaml").read_text())["peptide_length"]
    checks = 0
    for path in sorted((root / "_work/boltzgen").glob("*/input.yaml")):
        payload = yaml.safe_load(path.read_text())
        mol_dir = Path(payload["native_config"]["data"]["cfg"]["moldir"])
        parser = YamlDesignParser(mol_dir)
        task = yaml.safe_load(next(path.parent.glob("*.task.yaml")).read_text())
        expected = int(task["row"]["receptor_length"]) + peptide_length
        for key, spec in list(payload["designs"].items())[:1]:
            target = parser.parse_boltzgen_schema(key, spec, {}, mol_dir, base_file_path=path.parent)
            assert len(target.structure.residues) == expected, (key, len(target.structure.residues), expected)
            checks += 1
    return {"boltzgen_target_inputs": checks}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=["rfd4", "boltzgen"])
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    print(json.dumps(globals()[args.model](args.root), indent=2))
