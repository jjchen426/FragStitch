"""Build or refresh the unified read-only RFDscreening fragments registry at
runs/rfdscreening/shared/fragments/ (linked from method_development/rfdscreening/shared/fragments).

Directory layout (zero file duplication, relative symlinks to canonical experiment dirs):
  runs/rfdscreening/shared/fragments/
  ├── manifest.csv
  └── rfd4_k16_8mer/
      ├── clean/<pdb>/
      │   ├── hotspots.csv        # per-hotspot shell (h5 | outer_5_8), distance_A, sasa_A2, n_samples
      │   ├── h5/                 # <= 5.0 A, SASA > 0 (disjoint from outer_5_8)
      │   ├── outer_5_8/          # 5.0 < d <= 8.0 A, SASA > 0 (when generated/recovered)
      │   └── prepared_h8/        # preserved prepare/ npz bundle if present (3plu, 2cny)
      └── crop_affected_H5/<pdb>/
          ├── hotspots.csv
          └── h5/                 # historical cropped H5 (manifest records superseded_by when replaced)

Re-running this script is fully idempotent: it cleanly refreshes symlinks and manifest.csv
as background RFD4 jobs (Stage 1 1j2x, 5fml outer_5_8, or future targets) complete.
"""
from __future__ import annotations

from collections import defaultdict
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import sys

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True

REPO = Path("/home/junjiechen/work/AFscreening")
SHARED_RUNS = REPO / "runs/rfdscreening/shared/fragments"
SHARED_MD_LINK = REPO / "method_development/rfdscreening/shared/fragments"

LEGACY_8MER_RESULTS = REPO / "runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_8mer_bb_ca_tsr_k16/results"
LEGACY_RM = REPO / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/inputs/residue_mapping.csv"
LEGACY_SEL = REPO / "runs/rfdscreening/bbscreening_benchmark/shared/20261116_linear_dataset/results/selected_complexes.csv"
DEDUP_MEMBERS = REPO / "runs/rfdscreening/bbscreening_benchmark/shared/20261207_unified_dedup/members_final.csv"
LE25_CONTACTS = REPO / "runs/rfdscreening/bbscreening_benchmark/shared/20261201_separate_le25_dataset/peptide_residue_contacts.csv"

STAGE1_RUN = REPO / "runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_regen_missing_lengths"
OUTER_5FML_RUN = REPO / "runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_outer8a_5fml"
OUTER_4UQY_4DG3_RUN = REPO / "runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_outer8a_4uqy_4dg3"
OUTER_SUPPLEMENT_RUNS = {
    "5fml": OUTER_5FML_RUN,
    "4uqy": OUTER_4UQY_4DG3_RUN,
    "4dg3": OUTER_4UQY_4DG3_RUN,
}
PLAN01_RUN1 = REPO / "runs/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/20261205_run1"

# Authoritative 67-target cleanliness partition from usable_linear_dataset.md
CLEAN_L6_19_META = {
    # pdb: (span5A, crop_status)
    "4r5i": (6, "crop_unaffected"),
    "5gu4": (6, "full_length"),
    "2ymt": (6, "full_length"),
    "3emh": (6, "full_length"),
    "4fii": (6, "full_length"),
    "5njc": (6, "crop_borderline"),
    "3emw": (7, "full_length"),
    "1jd5": (7, "full_length"),
    "1t74": (7, "full_length"),
    "3agy": (7, "crop_unaffected"),
    "3s9c": (7, "full_length"),
    "3shb": (7, "full_length"),
    "5i7z": (7, "full_length"),
    "5lyn": (7, "full_length"),
    "1ywo": (8, "full_length"),
    "2xcb": (8, "full_length"),
    "1w80": (8, "crop_unaffected"),
    "3i5r": (8, "full_length"),
    "4nxr": (8, "full_length"),
    "3obq": (9, "full_length"),
    "5wfv": (9, "full_length"),
    "1lb6": (9, "full_length"),
    "4bt9": (9, "full_length"),
    "4pge": (9, "crop_unaffected"),
    "5dai": (9, "full_length"),
    "5nqv": (9, "crop_borderline"),
    "4m5s": (10, "full_length"),
    "2o9v": (10, "full_length"),
    "5huw": (10, "crop_unaffected"),
    "1rxz": (11, "full_length"),
    "6h7b": (11, "full_length"),
    "1r17": (11, "full_length"),
    "2qos": (11, "full_length"),
    "4j2c": (11, "full_length"),
    "4xc2": (11, "full_length"),
    "5xhz": (11, "full_length"),
    "5d94": (12, "full_length"),
    "2cch": (12, "full_length"),
    "1f47": (13, "full_length"),
    "2v8c": (13, "full_length"),
    "4lk9": (13, "full_length"),
    "4uqy": (13, "full_length"),
    "3plu": (18, "full_length"),
    "4dg3": (18, "crop_unaffected"),
    "2cny": (19, "full_length"),
    "5fml": (19, "full_length"),
}
CLEAN_L5_META = {
    "1v1t": (5, "crop_unaffected"),
    "2hpl": (5, "full_length"),
    "5onp": (5, "full_length"),
}


def make_rel_symlink(link_path: Path, target_path: Path):
    link_path.parent.mkdir(parents=True, exist_ok=True)
    if link_path.is_symlink() or link_path.is_file():
        link_path.unlink()
    elif link_path.is_dir():
        shutil.rmtree(link_path)
    rel = os.path.relpath(target_path.resolve(), link_path.parent.resolve())
    link_path.symlink_to(rel)


def load_group_map() -> dict[str, str]:
    gmap = {}
    if DEDUP_MEMBERS.is_file():
        with DEDUP_MEMBERS.open(encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if r.get("peptide_type") == "linear":
                    gmap[r["pdb_id"].lower()] = r["group_id"]
    return gmap


def load_span5a_fallback() -> dict[str, tuple[int, int]]:
    # record_id -> (natL, span5A)
    by_pdb: dict[str, list[float]] = defaultdict(list)
    if LE25_CONTACTS.is_file():
        with LE25_CONTACTS.open(encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                rid = r["record_id"].lower()
                if "cyclic" in rid:
                    continue
                pdb = rid.split("_")[-1][:4]
                by_pdb[pdb].append(float(r["minimum_receptor_distance_A"]))
    out = {}
    for pdb, dists in by_pdb.items():
        idxs = [i for i, d in enumerate(dists) if d <= 5.0]
        sp5 = (idxs[-1] - idxs[0] + 1) if idxs else len(dists)
        out[pdb] = (len(dists), sp5)
    return out


def count_samples_by_hotspot(sample_dirs: list[Path], pdb: str) -> dict[str, int]:
    pat = re.compile(rf"^{re.escape(pdb)}_([A-Za-z0-9]+)_(\d+)$")
    counts: dict[str, int] = defaultdict(int)
    for d in sample_dirs:
        m = pat.fullmatch(d.name)
        if m:
            # Verify generated cif exists inside sample dir
            if any(d.glob("*.cif*")):
                counts[m.group(1)] += 1
    return dict(counts)


def write_hotspots_csv(path: Path, rows: list[dict]):
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ["hotspot_id", "shell", "internal_residue", "source_residue", "amino_acid",
              "distance_A", "sasa_A2", "hotspot_atoms", "n_samples"]
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def rebuild_shell_symlink_dir(dest_dir: Path, sample_dirs: list[Path]):
    inf_dir = dest_dir / "inference_samples"
    if dest_dir.is_symlink():
        dest_dir.unlink()
    elif dest_dir.exists():
        shutil.rmtree(dest_dir)
    inf_dir.mkdir(parents=True, exist_ok=True)
    for sd in sorted(sample_dirs, key=lambda p: p.name):
        make_rel_symlink(inf_dir / sd.name, sd)


def main():
    gmap = load_group_map()
    span_fb = load_span5a_fallback()

    # Load legacy 67-target residue_mapping & selected_complexes
    legacy_rm_by_pdb: dict[str, list[dict]] = defaultdict(list)
    with LEGACY_RM.open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            legacy_rm_by_pdb[r["complex_id"].lower()].append(r)

    legacy_sel: dict[str, dict] = {}
    with LEGACY_SEL.open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            legacy_sel[r["complex_id"].lower()] = r

    # Load Stage 1 settings & hotspots_mapping
    s1_settings = json.loads((STAGE1_RUN / "settings.json").read_text(encoding="utf-8"))
    s1_rm_by_pdb: dict[str, list[dict]] = defaultdict(list)
    with (STAGE1_RUN / "inputs/hotspots_mapping.csv").open(encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            s1_rm_by_pdb[r["complex_id"].lower()].append(r)

    clean_root = SHARED_RUNS / "rfd4_k16_8mer/clean"
    crop_root = SHARED_RUNS / "rfd4_k16_8mer/crop_affected_H5"
    clean_root.mkdir(parents=True, exist_ok=True)
    crop_root.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    stage1_pdbs = set(s1_settings["targets"].keys())

    # 1. Stage 1 full-length H8 targets (9 targets -> clean/<pdb>/{h5, outer_5_8})
    for pdb, tinfo in sorted(s1_settings["targets"].items()):
        tdir = clean_root / pdb
        tdir.mkdir(parents=True, exist_ok=True)
        rm_rows = s1_rm_by_pdb[pdb]
        h5_ids = {r["hotspot_id"] for r in rm_rows if float(r["distance_A"]) <= 5.0}
        outer_ids = {r["hotspot_id"] for r in rm_rows if float(r["distance_A"]) > 5.0}

        # Gather all sample dirs across shards
        gen_pdb = STAGE1_RUN / "generation" / pdb
        h5_sample_dirs, outer_sample_dirs = [], []
        pat = re.compile(rf"^{re.escape(pdb)}_([A-Za-z0-9]+)_(\d+)$")
        if gen_pdb.is_dir():
            for shard_dir in sorted(gen_pdb.glob("shard_*")):
                inf = shard_dir / "outputs/inference_samples"
                if not inf.is_dir():
                    continue
                for sd in inf.iterdir():
                    if not sd.is_dir():
                        continue
                    m = pat.fullmatch(sd.name)
                    if not m or not any(sd.glob("*.cif*")):
                        continue
                    hid = m.group(1)
                    if hid in h5_ids:
                        h5_sample_dirs.append(sd)
                    elif hid in outer_ids:
                        outer_sample_dirs.append(sd)

        rebuild_shell_symlink_dir(tdir / "h5", h5_sample_dirs)
        rebuild_shell_symlink_dir(tdir / "outer_5_8", outer_sample_dirs)

        h5_counts = count_samples_by_hotspot(h5_sample_dirs, pdb)
        outer_counts = count_samples_by_hotspot(outer_sample_dirs, pdb)
        hs_rows = []
        for r in sorted(rm_rows, key=lambda x: int(x["internal_residue"])):
            hid = r["hotspot_id"]
            shell = "h5" if hid in h5_ids else "outer_5_8"
            cnt = h5_counts.get(hid, 0) if shell == "h5" else outer_counts.get(hid, 0)
            hs_rows.append({
                "hotspot_id": hid,
                "shell": shell,
                "internal_residue": r["internal_residue"],
                "source_residue": r["source_residue"],
                "amino_acid": r["amino_acid"],
                "distance_A": f"{float(r['distance_A']):.4f}",
                "sasa_A2": f"{float(r['sasa_A2']):.2f}",
                "hotspot_atoms": r["hotspot_atoms"],
                "n_samples": cnt,
            })
        write_hotspots_csv(tdir / "hotspots.csv", hs_rows)

        n_h5 = len(h5_ids)
        n_outer = len(outer_ids)
        h5_n = len(h5_sample_dirs)
        outer_n = len(outer_sample_dirs)
        exp_h5 = n_h5 * 100
        exp_outer = n_outer * 100
        complete = (h5_n == exp_h5 and outer_n == exp_outer)
        nat_l = int(legacy_sel[pdb]["peptide_length"]) if pdb in legacy_sel else span_fb.get(pdb, (tinfo["span5A"], tinfo["span5A"]))[0]
        manifest_rows.append({
            "bucket": "clean",
            "pdb": pdb,
            "span5A": tinfo["span5A"],
            "natL": nat_l,
            "group_id": tinfo.get("group_id") or gmap.get(pdb, ""),
            "receptor_length_model": tinfo["receptor_length"],
            "receptor_length_full": tinfo["receptor_length"],
            "crop_status": "full_length",
            "n_h5": n_h5,
            "n_outer_5_8": n_outer,
            "n_h8": n_h5 + n_outer,
            "h5_samples": h5_n,
            "outer_samples": outer_n,
            "h8_samples": h5_n + outer_n,
            "has_h5": h5_n == exp_h5,
            "has_outer_5_8": outer_n == exp_outer,
            "has_full_h8": complete,
            "status": "complete" if complete else "running",
            "superseded_by": "",
            "registry_relpath": f"rfd4_k16_8mer/clean/{pdb}",
            "source_h5": f"runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_regen_missing_lengths/generation/{pdb}",
            "source_outer_5_8": f"runs/rfdscreening/fragment_stitch/experiments/20261208_af3_validation_across_peptide_lengths/20261208_rfd4_regen_missing_lengths/generation/{pdb}",
        })

    # 2. Historical 67 linear targets (49 clean_H5 + 18 crop_affected_H5)
    all_legacy_pdbs = sorted(p.name for p in LEGACY_8MER_RESULTS.iterdir() if p.is_dir() and len(p.name) == 4)
    clean_legacy_meta = {**CLEAN_L6_19_META, **CLEAN_L5_META}

    for pdb in all_legacy_pdbs:
        is_clean = pdb in clean_legacy_meta
        bucket = "clean" if is_clean else "crop_affected_H5"
        tdir = (clean_root if is_clean else crop_root) / pdb
        tdir.mkdir(parents=True, exist_ok=True)

        legacy_dir = LEGACY_8MER_RESULTS / pdb

        rm_rows = legacy_rm_by_pdb[pdb]
        h5_rm = [r for r in rm_rows if float(r["distance_A"]) <= 5.0 and float(r["sasa_A2"]) > 0]
        outer_rm = [r for r in rm_rows if 5.0 < float(r["distance_A"]) <= 8.0 and float(r["sasa_A2"]) > 0]
        rec_model_len = int(rm_rows[0]["receptor_length"])
        rec_full_len = int(rm_rows[0]["source_receptor_length"])
        nat_l = int(legacy_sel[pdb]["peptide_length"]) if pdb in legacy_sel else span_fb.get(pdb, (0, 0))[0]
        span5 = clean_legacy_meta[pdb][0] if is_clean else span_fb.get(pdb, (nat_l, nat_l))[1]
        crop_status = clean_legacy_meta[pdb][1] if is_clean else "crop_affected"

        # Count H5 samples (supports both direct inference_samples/ and shards/*/inference_samples/)
        h5_inf = legacy_dir / "inference_samples"
        shards_dir = legacy_dir / "shards"
        if h5_inf.is_dir():
            make_rel_symlink(tdir / "h5", legacy_dir)
            h5_sdirs = [d for d in h5_inf.iterdir() if d.is_dir()]
        elif shards_dir.is_dir():
            h5_sdirs = []
            for shard_sub in sorted(shards_dir.iterdir()):
                sub_inf = shard_sub / "inference_samples"
                if sub_inf.is_dir():
                    h5_sdirs.extend(d for d in sub_inf.iterdir() if d.is_dir())
            rebuild_shell_symlink_dir(tdir / "h5", h5_sdirs)
        else:
            make_rel_symlink(tdir / "h5", legacy_dir)
            h5_sdirs = []
        h5_counts = count_samples_by_hotspot(h5_sdirs, pdb)
        h5_n = sum(h5_counts.values())

        outer_n = 0
        outer_counts: dict[str, int] = {}
        source_outer = ""
        outer_status = "none"

        # Handle outer_5_8 for 3plu / 2cny (recovered CIFs + prepared_h8)
        if is_clean and pdb in ("3plu", "2cny"):
            rec_outer_dir = PLAN01_RUN1 / "recovered_outer_8mer" / pdb
            prep_h8_dir = PLAN01_RUN1 / "v3_stitch/arm_c_h8_full_100h" / pdb / "run/prepare"
            if prep_h8_dir.is_dir():
                make_rel_symlink(tdir / "prepared_h8", prep_h8_dir)
            if rec_outer_dir.is_dir():
                make_rel_symlink(tdir / "outer_5_8", rec_outer_dir)
                o_inf = rec_outer_dir / "inference_samples"
                o_sdirs = [d for d in o_inf.iterdir() if d.is_dir()] if o_inf.is_dir() else []
                outer_counts = count_samples_by_hotspot(o_sdirs, pdb)
                outer_n = sum(outer_counts.values())
                source_outer = f"runs/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/20261205_run1/recovered_outer_8mer/{pdb}"
                outer_status = "complete" if outer_n == len(outer_rm) * 100 else "partial"

        # Handle outer_5_8 supplements (5fml, 4uqy, 4dg3, etc.)
        elif is_clean and pdb in OUTER_SUPPLEMENT_RUNS:
            outer_run_root = OUTER_SUPPLEMENT_RUNS[pdb]
            gen_outer = outer_run_root / "generation" / pdb
            o_sdirs = []
            pat = re.compile(rf"^{re.escape(pdb)}_([A-Za-z0-9]+)_(\d+)$")
            if gen_outer.is_dir():
                for sd_shard in sorted(gen_outer.glob("shard_*")):
                    inf = sd_shard / "outputs/inference_samples"
                    if inf.is_dir():
                        for sd in inf.iterdir():
                            if sd.is_dir() and pat.fullmatch(sd.name) and any(sd.glob("*.cif*")):
                                o_sdirs.append(sd)
            if o_sdirs:
                rebuild_shell_symlink_dir(tdir / "outer_5_8", o_sdirs)
                outer_counts = count_samples_by_hotspot(o_sdirs, pdb)
                outer_n = sum(outer_counts.values())
            if (outer_run_root / "run.json").is_file() and (gen_outer.is_dir() or o_sdirs):
                source_outer = str((gen_outer).relative_to(REPO))
                outer_status = "complete" if outer_n == len(outer_rm) * 100 else "running"

        hs_rows = []
        for r in sorted(h5_rm + outer_rm, key=lambda x: int(x["internal_residue"])):
            shell = "h5" if float(r["distance_A"]) <= 5.0 else "outer_5_8"
            hid = r["hotspot_id"]
            cnt = h5_counts.get(hid, 0) if shell == "h5" else outer_counts.get(hid, 0)
            hs_rows.append({
                "hotspot_id": hid,
                "shell": shell,
                "internal_residue": r["internal_residue"],
                "source_residue": r["source_residue"],
                "amino_acid": r["amino_acid"],
                "distance_A": f"{float(r['distance_A']):.4f}",
                "sasa_A2": f"{float(r['sasa_A2']):.2f}",
                "hotspot_atoms": r["hotspot_atoms"],
                "n_samples": cnt,
            })
        write_hotspots_csv(tdir / "hotspots.csv", hs_rows)

        has_h5 = (h5_n == len(h5_rm) * 100)
        has_outer = (len(outer_rm) > 0 and outer_n == len(outer_rm) * 100)
        if outer_status == "running":
            status = "h5_complete_outer_running"
        elif has_h5 and has_outer:
            status = "complete"
        elif has_h5:
            status = "complete_h5_only"
        else:
            status = "incomplete"

        superseded_by = f"rfd4_k16_8mer/clean/{pdb}" if (not is_clean and pdb in stage1_pdbs) else ""
        manifest_rows.append({
            "bucket": bucket,
            "pdb": pdb,
            "span5A": span5,
            "natL": nat_l,
            "group_id": gmap.get(pdb, ""),
            "receptor_length_model": rec_model_len,
            "receptor_length_full": rec_full_len,
            "crop_status": crop_status,
            "n_h5": len(h5_rm),
            "n_outer_5_8": len(outer_rm),
            "n_h8": len(h5_rm) + len(outer_rm),
            "h5_samples": h5_n,
            "outer_samples": outer_n,
            "h8_samples": h5_n + outer_n,
            "has_h5": has_h5,
            "has_outer_5_8": has_outer,
            "has_full_h8": has_h5 and has_outer,
            "status": status,
            "superseded_by": superseded_by,
            "registry_relpath": f"rfd4_k16_8mer/{bucket}/{pdb}",
            "source_h5": f"runs/rfdscreening/bbscreening_benchmark/rfd4/20261122_linear_8mer_bb_ca_tsr_k16/results/{pdb}",
            "source_outer_5_8": source_outer,
        })

    # Sort manifest cleanly: clean first (by span5A, pdb), then crop_affected_H5 (by span5A, pdb)
    manifest_rows.sort(key=lambda r: (0 if r["bucket"] == "clean" else 1, int(r["span5A"]), r["pdb"]))

    manifest_path = SHARED_RUNS / "manifest.csv"
    fields = [
        "bucket", "pdb", "span5A", "natL", "group_id",
        "receptor_length_model", "receptor_length_full", "crop_status",
        "n_h5", "n_outer_5_8", "n_h8",
        "h5_samples", "outer_samples", "h8_samples",
        "has_h5", "has_outer_5_8", "has_full_h8", "status", "superseded_by",
        "registry_relpath", "source_h5", "source_outer_5_8",
    ]
    with manifest_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(manifest_rows)

    # Create method_development/rfdscreening/shared/fragments relative symlink (mirrors shared/af3)
    make_rel_symlink(SHARED_MD_LINK, SHARED_RUNS)

    # Summary stats
    clean_rows = [r for r in manifest_rows if r["bucket"] == "clean"]
    crop_rows = [r for r in manifest_rows if r["bucket"] == "crop_affected_H5"]
    full_h8_done = [r for r in clean_rows if r["has_full_h8"]]
    meta = {
        "updated_utc": datetime.now(timezone.utc).isoformat(),
        "total_entries": len(manifest_rows),
        "clean_targets": len(clean_rows),
        "clean_full_h8_complete": len(full_h8_done),
        "clean_full_h8_pdbs": [r["pdb"] for r in full_h8_done],
        "crop_affected_H5_targets": len(crop_rows),
        "crop_superseded_targets": [r["pdb"] for r in crop_rows if r["superseded_by"]],
    }
    (SHARED_RUNS / "registry_summary.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
