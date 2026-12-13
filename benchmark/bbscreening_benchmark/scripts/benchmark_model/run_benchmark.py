"""Read the current configuration, prepare model inputs, then hand jobs to the scheduler."""

import argparse
from collections import Counter
import fcntl
import importlib.util
from pathlib import Path
import sys

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import benchmark_common as common
from benchmark_common import MODELS
import scheduler
from gpu_memory import detect_selected_gpu_memory
from group_archive import has_archived_attempts, recover_pending_archives

INPUT_FIELDS = ("pdb_list", "crop", "hotspot_distance_max_A", "require_positive_receptor_sasa",
                "sasa_probe_radius_A", "sasa_sphere_points", "native_interface_cutoff_A", "bundle")
SCIENCE_FIELDS = (*INPUT_FIELDS, "inputs_dir", "seed", "peptide_length", "samples_per_hotspot",
                  "recall_thresholds_A", "prefixes", "final_dir",
                  "dataset", "selection")


def read_config(path):
    """Read manual conditions and resolve paths relative to the configuration file."""
    path = Path(path).resolve()
    document = yaml.safe_load(path.read_text())
    config = document["benchmark"] if "benchmark" in document else document["benchmark_5mer"]
    def resolve_path(value, *, executable=False):
        value = str(value)
        if executable and "/" not in value and not value.startswith("~"):
            return value
        return str((path.parent / Path(value).expanduser()).resolve())

    reference_type = config.get("reference_type", "linear")
    if reference_type not in ("linear", "cyclic"):
        raise ValueError("reference_type must be linear or cyclic")
    if "bundle" in config:
        from prepare_bundle import bundle_settings
        config = bundle_settings(config, path.parent)
    elif reference_type == "cyclic":
        config["dataset"] = {name: resolve_path(value)
                             for name, value in document["dataset"].items()}
        config["selection"] = document["selection"]
    for name in ("output_dir", "inputs_dir", "pdb_list", "final_dir"):
        if config.get(name):
            config[name] = resolve_path(config[name])
    if config.get("analysis_python"):
        config["analysis_python"] = resolve_path(config["analysis_python"], executable=True)
    model_paths = {
        "rfd4": ("root", "script", "checkpoint_bundle", "batch_history_glob"),
        "boltzgen": ("root", "python", "checkpoint", "moldir"),
        "rfd": ("root", "python", "checkpoint"),
    }
    for model, names in model_paths.items():
        settings = config.get(model, {})
        for name in names:
            if settings.get(name):
                settings[name] = resolve_path(settings[name], executable=name == "python")
    root = Path(config["output_dir"])
    config.setdefault("inputs_dir", str(root / "_work/inputs"))
    if "bundle" not in config:
        config.setdefault("pdb_list", str(path.parent / "pdb_paths.txt"))
    config.setdefault("final_dir", str(root / "final"))
    for name in ("peptide_length", "samples_per_hotspot"):
        if type(config[name]) is not int or config[name] < 1:
            raise ValueError(f"{name} must be a positive integer")
    if type(config["seed"]) is not int or config["seed"] < 0:
        raise ValueError("seed must be a nonnegative integer")
    if "gpu_count" in config:
        if type(config["gpu_count"]) is not int or config["gpu_count"] < 1:
            raise ValueError("gpu_count must be a positive integer")
        config["gpus"] = list(range(config["gpu_count"]))
    if not config.get("gpus") or len(set(config["gpus"])) != len(config["gpus"]):
        raise ValueError("At least one distinct GPU is required")
    if config.get("model") not in MODELS:
        raise ValueError("model must be rfd4, boltzgen or rfd")
    config["models"] = [config["model"]]
    return config


def load_module(path):
    """Model filenames start with digits, so load their implementation from its source path."""
    spec = importlib.util.spec_from_file_location("benchmark_" + path.stem, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def has_outputs(root, model):
    saved = common.read_run_settings(root) if (root / "settings.yaml").exists() else {}
    models = [saved["model"]] if saved.get("model") else saved.get("models", [])
    if models and model not in models:
        return False
    raw = root / "results"
    return any(path.is_file() and path.name.endswith((".pdb", ".cif", ".pdb.gz", ".cif.gz", ".cif.zst"))
               for path in raw.rglob("*"))



def has_generation_history(root, model):
    """Preserve launched owners even when interruption preceded the first sample."""
    if has_outputs(root, model) or has_archived_attempts(root, model):
        return True
    work = root / "_work" / model
    for path in work.glob("*/*generation_attempts.yaml"):
        if yaml.safe_load(path.read_text()):
            return True
    ledger = root / "_work/taskexecution.csv"
    started_states = {"generating", "generation_complete", "analyzing", "complete", "failed", "archiving"}
    if ledger.exists():
        return any(row.get("model") == model and
                   (row.get("status") in started_states or
                    any(row.get(name) not in (None, "") for name in
                        ("started_at", "pid", "model_returncode")))
                   for row in common.read_csv(ledger))
    return False


def check_existing_results(root, config, saved):
    """A resumed run may change resource controls, but its existing scientific outputs keep their meaning."""
    populated = [model for model in MODELS
                 if has_generation_history(root, model)]
    if populated and saved is None:
        raise ValueError("Existing results have no saved settings; use a new output_dir")
    if not populated:
        return
    changed = [name for name in SCIENCE_FIELDS if config.get(name) != saved.get(name)]
    if config.get("reference_type", "linear") != saved.get("reference_type", "linear"):
        changed.append("reference_type")
    if changed:
        raise ValueError(f"Existing results use different {', '.join(changed)}; use a new output_dir")
    for model in populated:
        # Batch caps and historical queue priorities do not replace a native model condition.
        runtime = {"batch_size", "batch_history_glob", "retest_complexes", "retest_on_free_gpus"}
        current = {k: v for k, v in config[model].items() if k not in runtime}
        previous = {k: v for k, v in saved[model].items() if k not in runtime}
        if current != previous:
            raise ValueError(f"Existing {model} results use different model settings; use a new output_dir")


def prepare_inputs(config, scripts):
    if "bundle" in config:
        return load_module(scripts / "prepare_bundle.py").prepare_hotspots(settings=config)
    inputs = Path(config["inputs_dir"])
    mapping = inputs / "hotspots_mapping.csv"
    record = inputs / "preparation.yaml"
    definition = {name: config.get(name) for name in INPUT_FIELDS if name != "bundle"}
    if config.get("reference_type", "linear") == "cyclic":
        definition.update(reference_type="cyclic", dataset=config["dataset"], selection=config["selection"])
    definition["pdb_paths"] = Path(config["pdb_list"]).read_text().splitlines()
    if mapping.exists():
        saved = yaml.safe_load(record.read_text()) if record.exists() else None
        if isinstance(saved, dict) and isinstance(saved.get("pdb_paths"), list):
            if saved.get("bundle") is None:
                saved.pop("bundle", None)
            # Older preparations store absolute paths, newer lists can be relative to pdb_list.
            for record_data in (saved, definition):
                record_data["pdb_paths"] = common.read_pdb_paths(config["pdb_list"], lines=record_data["pdb_paths"])
        if saved != definition:
            raise ValueError("Shared input preparation differs from config; use a new inputs_dir")
        for name in ("residue_mapping.csv", "native_windows.csv"):
            if not (inputs / name).exists():
                raise FileNotFoundError(inputs / name)
        return mapping
    preparation = "prepare_cyclic.py" if config.get("reference_type", "linear") == "cyclic" else "gen_hot.py"
    load_module(scripts / preparation).prepare_hotspots(
        config["pdb_list"], config["output_dir"], settings=config)
    common.write_yaml(record, definition)
    return mapping


def prepare_models(config, scripts, mapping):
    """Rebuild unstarted tasks; preserve every launched owner and its conditions."""
    root = Path(config["output_dir"])
    filenames = dict(zip(MODELS, ("1_run_rfd4.py", "2_run_bg.py", "3_run_rfd.py")))
    rebuilt = set()
    for model in config["models"]:
        if has_generation_history(root, model):
            if not (root / "_work" / model / "tasks.csv").exists():
                raise FileNotFoundError(f"Existing {model} results require their task manifest")
            continue
        work = root / "_work" / model
        # Failed preparation can leave group seeds that differ from the saved settings.
        for path in work.glob("*/hotspot_groups.yaml"):
            path.unlink()
        # Task definitions are rebuildable; logs and recorded attempts are retained.
        for path in work.glob("*/*.task.yaml"):
            if model == "rfd":
                path.with_name(path.name.replace(".task.yaml", ".yaml")).unlink(missing_ok=True)
            path.unlink()
        load_module(scripts / filenames[model]).prepare_tasks(mapping, settings=config)
        rebuilt.add(model)
    ledger = root / "_work/taskexecution.csv"
    if rebuilt and ledger.exists():
        rows = common.read_csv(ledger)
        fields = list(rows[0]) if rows else list(scheduler.FIELDS)
        common.write_csv(ledger, [row for row in rows if row["model"] not in rebuilt], fields)


def validate_task_inputs(root, models=MODELS, mapping_path=None):
    """Every selected hotspot must have exactly one executable owner and matching native input."""
    mapping_path = Path(mapping_path) if mapping_path is not None else common.inputs_root(root) / "hotspots_mapping.csv"
    selected = [(row["complex_id"], row["hotspot_id"])
                for row in common.read_csv(mapping_path)]
    expected = Counter(selected)
    if any(count != 1 for count in expected.values()):
        raise ValueError("Common hotspot mapping contains duplicate identities")

    def check(actual, wanted, label):
        actual, wanted = Counter(actual), Counter(wanted)
        if actual != wanted:
            raise ValueError(f"{label} differs from common hotspots: "
                             f"extra={list((actual - wanted).elements())[:5]}, "
                             f"missing={list((wanted - actual).elements())[:5]}")

    for model in models:
        tasks = {path.resolve(): yaml.safe_load(path.read_text())
                 for path in (root / "_work" / model).glob("*/*.task.yaml")}
        identity = lambda task: (task["row"]["complex_id"], task["row"]["hotspot_id"])
        check([identity(task) for task in tasks.values()], expected, f"{model} task definitions")
        owners, native_inputs = [], set()
        for row in scheduler.load_manifest(root, model):
            if row["status"] == "awaiting_crop":
                continue
            work = Path(row["work_dir"])
            paths = ([Path(value) for value in row["analysis_tasks"].split(";") if value]
                     if row.get("analysis_tasks") else [Path(row["task_path"])] if row.get("task_path")
                     else sorted(work.glob("*.task.yaml")))
            plan = work / "hotspot_groups.yaml"
            if model == "rfd4" and not row.get("analysis_tasks") and plan.exists():
                paths = [Path(value) for group in yaml.safe_load(plan.read_text())["groups"] for value in group["paths"]]
            for path in paths:
                task = tasks[path.resolve()]
                owners.append(identity(task))
                command = task["command"]
                if model == "rfd4":
                    native_inputs.add((task["row"]["complex_id"], Path(next(
                        value.split("=", 1)[1] for value in command if value.startswith("inputs=")))))
                elif model == "boltzgen":
                    native_inputs.add((task["row"]["complex_id"], Path(command[command.index("--run") + 1])))
        check(owners, expected, f"{model} manifest ownership")
        for cid, path in native_inputs:
            native = yaml.safe_load(path.read_text())
            keys = native["designs"] if model == "boltzgen" else native
            check(list(keys), [f"{name}_{site}" for name, site in selected if name == cid], f"Native input {path}")


def run(config_path, *, prepare_only=False, output_dir=None):
    config_path = Path(config_path).resolve()
    config = read_config(config_path)
    if output_dir is not None:
        old_root = Path(config["output_dir"]).resolve()
        new_root = Path(output_dir).expanduser().resolve()
        config["output_dir"] = str(new_root)
        if Path(config["final_dir"]).resolve().is_relative_to(old_root):
            config["final_dir"] = str(new_root / Path(config["final_dir"]).resolve().relative_to(old_root))
        if Path(config["inputs_dir"]).resolve().is_relative_to(old_root):
            config["inputs_dir"] = str(new_root / Path(config["inputs_dir"]).resolve().relative_to(old_root))
    root = Path(config["output_dir"]).expanduser().resolve()
    if len(HERE.parents) > 3 and (HERE.parents[3] / ".git").exists():
        repo_final = (HERE.parents[3] / "final").resolve()
        if root == repo_final or root.is_relative_to(repo_final):
            raise PermissionError(f"Refusing to create benchmark run directory inside repo final/: {root}")
    scripts = HERE
    work = root / "_work"
    work.mkdir(parents=True, exist_ok=True)
    with (work / "launcher.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("A benchmark launcher already holds the process lock")
        saved = common.read_run_settings(root) if (root / "settings.yaml").exists() else None
        check_existing_results(root, config, saved)
        recover_pending_archives(root)
        config["runtime_gpu_memory"] = detect_selected_gpu_memory(config["gpus"])
        mapping = prepare_inputs(config, scripts)
        prepare_models(config, scripts, mapping)
        validate_task_inputs(root, config["models"], mapping_path=mapping)
        # Settings describe the configuration that completed preparation and validation.
        common.write_yaml(root / "settings.yaml", config)
        if prepare_only:
            print(f"Prepared {', '.join(config['models'])} tasks in {root}")
            return 0
        return scheduler.run(config, analysis_script=scripts / "analysis.py")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--prepare-only", action="store_true", help="Prepare inputs without starting generation")
    parser.add_argument("--output-dir", type=Path, default=None, help="Isolated run output directory overriding config.yaml")
    args = parser.parse_args()
    raise SystemExit(run(args.config, prepare_only=args.prepare_only, output_dir=args.output_dir))
