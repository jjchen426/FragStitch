"""Select the five pilot targets while retaining the current hotspot atom choices."""

from pathlib import Path
import argparse
import sys

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[4]
sys.path.insert(0, str(HERE.parent / "benchmark_model"))
import run_benchmark as benchmark


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config = benchmark.read_config(args.config)
    selected = {value.lower() for value in config["selection"]["representatives"]}
    source = PROJECT / "runs/rfdscreening/bbscreening_benchmark/shared/20261117_cyclic_dataset/inputs"
    revised = PROJECT / "runs/rfdscreening/bbscreening_benchmark/shared/20261122_rfd4_cyclic/inputs"
    changes = {(row["complex_id"], row["hotspot_id"]): row
               for row in benchmark.common.read_csv(revised / "hotspots_mapping.csv")}
    rows = [row for row in benchmark.common.read_csv(source / "hotspots_mapping.csv")
            if row["complex_id"] in selected]
    assert {row["complex_id"] for row in rows} == selected
    changed = 0
    for row in rows:
        replacement = changes.get((row["complex_id"], row["hotspot_id"]))
        if replacement is not None:
            for field in ("hotspot_atoms", "hotspot_rule", "missing_hotspot_atoms"):
                row[field] = replacement[field]
            changed += 1
        for field in ("receptor_pdb", "receptor_cif", "reference_json", "reference_npz", "residue_mapping"):
            if not Path(row[field]).is_file():
                raise FileNotFoundError(row[field])

    destination = Path(config["inputs_dir"])
    destination.mkdir(parents=True, exist_ok=True)
    benchmark.common.write_csv(destination / "hotspots_mapping.csv", rows)
    for name in ("residue_mapping.csv", "native_windows.csv"):
        records = [row for row in benchmark.common.read_csv(source / name) if row["complex_id"] in selected]
        benchmark.common.write_csv(destination / name, records)
    definition = {name: config.get(name) for name in benchmark.INPUT_FIELDS}
    definition.update(reference_type="cyclic", dataset=config["dataset"], selection=config["selection"])
    definition["pdb_paths"] = Path(config["pdb_list"]).read_text().splitlines()
    benchmark.common.write_yaml(destination / "preparation.yaml", definition)
    print(f"Prepared {len(selected)} targets, {len(rows)} hotspots, {changed} revised atom selections")


if __name__ == "__main__":
    main()
