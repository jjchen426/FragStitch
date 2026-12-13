"""Recover full heavy-atom outer-ring 8-mer complex .cif.zst files for 3plu and 2cny
from the preserved arm_c_h8_full_100h prepare artifacts (sources.npz, observations.npz,
receptor.json, sources.csv).

Each recovered complex contains:
  - Chain A: canonical reference receptor heavy atoms from receptor.json
  - Chain B: 8-mer peptide backbone (from aligned sources.npz) + sidechain heavy atoms
             (transformed from observations.npz via exact Kabsch SE(3) rigid transform)

Verification asserts Kabsch backbone fit residual < 1e-10 A across all 5,000 structures
and round-trip mmCIF parsing consistency on sampled outputs.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import sys
import time

os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
sys.dont_write_bytecode = True
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import gemmi
import numpy as np
import zstandard

REPO = Path("/home/junjiechen/work/AFscreening")
RUN1_ROOT = REPO / "runs/rfdscreening/fragment_stitch/experiments/20261205_hotspot_expansion_for_long_peptides/20261205_run1"
OUT_ROOT = RUN1_ROOT / "recovered_outer_8mer"


def kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    p_mean = P.mean(axis=0)
    q_mean = Q.mean(axis=0)
    Pc = P - p_mean
    Qc = Q - q_mean
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.linalg.det(Vt.T @ U.T)
    R = Vt.T @ np.diag([1.0, 1.0, 1.0 if d >= 0 else -1.0]) @ U.T
    t = q_mean - p_mean @ R.T
    pred = P @ R.T + t
    max_err = float(np.linalg.norm(pred - Q, axis=-1).max())
    return R, t, max_err


def infer_element(atom_name: str) -> str:
    ch = atom_name.strip()[0].upper()
    if ch in ("C", "N", "O", "S", "P"):
        return ch
    raise ValueError(f"Unexpected heavy atom name: {atom_name!r}")


def build_receptor_chain(rec_data: dict) -> gemmi.Chain:
    chain_a = gemmi.Chain("A")
    atoms = rec_data["atoms"]
    for rinfo in rec_data["residues"]:
        res = gemmi.Residue()
        res.name = str(rinfo["name"])
        ins = str(rinfo.get("insertion_code") or "")
        res.seqid = gemmi.SeqId(int(rinfo["number"]), ins[0] if ins else " ")
        res.entity_type = gemmi.EntityType.Polymer
        # Preserve original atom ordering by atom index
        for aname, aidx in sorted(rinfo["atoms"].items(), key=lambda kv: kv[1]):
            ainfo = atoms[aidx]
            at = gemmi.Atom()
            at.name = str(aname)
            at.element = gemmi.Element(str(ainfo["element"]))
            x, y, z = ainfo["xyz"]
            at.pos = gemmi.Position(float(x), float(y), float(z))
            at.occ = 1.0
            at.b_iso = 0.0
            res.add_atom(at)
        chain_a.add_residue(res)
    return chain_a


def _write_chunk(args: tuple) -> dict:
    pdb, rec_data, items, out_base_str = args
    out_base = Path(out_base_str)
    rec_chain_template = build_receptor_chain(rec_data)
    cctx = zstandard.ZstdCompressor(level=3)
    max_kabsch = 0.0
    n_written = 0
    for sample_name, res_names, bb_aligned, sc_names_list, sc_xyz_aligned_list in items:
        st = gemmi.Structure()
        st.name = sample_name
        model = gemmi.Model("1")
        model.add_chain(rec_chain_template.clone())
        chain_b = gemmi.Chain("B")
        for r_idx in range(len(res_names)):
            res = gemmi.Residue()
            res.name = str(res_names[r_idx])
            res.seqid = gemmi.SeqId(r_idx + 1, " ")
            res.entity_type = gemmi.EntityType.Polymer
            for aname, xyz in zip(("N", "CA", "C", "O"), bb_aligned[r_idx]):
                at = gemmi.Atom()
                at.name = aname
                at.element = gemmi.Element(infer_element(aname))
                at.pos = gemmi.Position(float(xyz[0]), float(xyz[1]), float(xyz[2]))
                at.occ = 1.0
                at.b_iso = 0.0
                res.add_atom(at)
            for aname, xyz in zip(sc_names_list[r_idx], sc_xyz_aligned_list[r_idx]):
                at = gemmi.Atom()
                at.name = str(aname)
                at.element = gemmi.Element(infer_element(str(aname)))
                at.pos = gemmi.Position(float(xyz[0]), float(xyz[1]), float(xyz[2]))
                at.occ = 1.0
                at.b_iso = 0.0
                res.add_atom(at)
            chain_b.add_residue(res)
        model.add_chain(chain_b)
        st.add_model(model)
        st.setup_entities()
        st.assign_label_seq_id()
        cif_text = st.make_mmcif_document().as_string()
        sample_dir = out_base / sample_name
        sample_dir.mkdir(parents=True, exist_ok=True)
        out_path = sample_dir / f"{sample_name}_generated.cif.zst"
        out_path.write_bytes(cctx.compress(cif_text.encode("utf-8")))
        n_written += 1
    return {"written": n_written, "max_kabsch": max_kabsch}


def recover_target(pdb: str, workers: int) -> dict:
    t0 = time.monotonic()
    pdir = RUN1_ROOT / "v3_stitch/arm_c_h8_full_100h" / pdb / "run/prepare"
    sources = np.load(pdir / "sources.npz", allow_pickle=True)
    obs = np.load(pdir / "observations.npz", allow_pickle=True)
    rec_json = json.loads((pdir / "receptor.json").read_text(encoding="utf-8"))
    rec_data = rec_json["receptor"]

    with (pdir / "sources.csv").open(encoding="utf-8") as fh:
        src_rows = list(csv.DictReader(fh))

    # Map source_id -> observation indices (8 contiguous residues each)
    obs_sids = obs["source_ids"]
    sid_to_obs_range: dict[str, tuple[int, int]] = {}
    i = 0
    n_obs = len(obs_sids)
    while i < n_obs:
        sid = str(obs_sids[i])
        j = i + 1
        while j < n_obs and str(obs_sids[j]) == sid:
            j += 1
        sid_to_obs_range[sid] = (i, j)
        i = j

    src_xyz = sources["source_xyz"]
    src_ptr = sources["source_ptr"]
    obs_bb = obs["backbones"]
    obs_names = obs["names"]
    obs_offsets = obs["offsets"]
    obs_anames = obs["atom_names"]
    obs_coords = obs["coordinates"]
    obs_valid = obs["valid"]

    out_base = OUT_ROOT / pdb / "inference_samples"
    out_base.mkdir(parents=True, exist_ok=True)

    prepared_items = []
    max_kabsch_err = 0.0
    hotspots_seen = set()
    sample_re = re.compile(rf"({re.escape(pdb)}_[A-Za-z0-9]+_\d+)_generated\.cif")

    for row in src_rows:
        sid = row["source_id"]
        if "outer_8mer" not in sid:
            continue
        ordinal = int(row["ordinal"])
        p0, p1 = int(src_ptr[ordinal]), int(src_ptr[ordinal + 1])
        aligned_bb = np.asarray(src_xyz[p0:p1], dtype=np.float64)
        o0, o1 = sid_to_obs_range[sid]
        if (p1 - p0) != (o1 - o0) or not bool(obs_valid[o0:o1].all()):
            raise RuntimeError(f"Mismatch or invalid residues for {sid}")
        raw_bb = np.asarray(obs_bb[o0:o1], dtype=np.float64)
        R, t, err = kabsch(raw_bb.reshape(-1, 3), aligned_bb.reshape(-1, 3))
        if err > 1e-10:
            raise RuntimeError(f"Kabsch fit residual too high for {sid}: {err:.3e} A")
        if err > max_kabsch_err:
            max_kabsch_err = err

        res_names = [str(obs_names[k]) for k in range(o0, o1)]
        sc_names_list = []
        sc_xyz_aligned_list = []
        for k in range(o0, o1):
            a0, a1 = int(obs_offsets[k]), int(obs_offsets[k + 1])
            sc_names = [str(x) for x in obs_anames[a0:a1]]
            if a1 > a0:
                sc_xyz = np.asarray(obs_coords[a0:a1], dtype=np.float64) @ R.T + t
            else:
                sc_xyz = np.empty((0, 3), dtype=np.float64)
            sc_names_list.append(sc_names)
            sc_xyz_aligned_list.append(sc_xyz)

        m = sample_re.search(row["path"])
        if not m:
            raise RuntimeError(f"Cannot parse sample name from {row['path']}")
        sample_name = m.group(1)
        hotspots_seen.add(row["seed_group"])
        prepared_items.append((sample_name, res_names, aligned_bb, sc_names_list, sc_xyz_aligned_list))

    # Write in parallel across CPU workers
    chunk_size = max(1, (len(prepared_items) + workers - 1) // workers)
    chunks = [
        (pdb, rec_data, prepared_items[k:k + chunk_size], str(out_base))
        for k in range(0, len(prepared_items), chunk_size)
    ]
    total_written = 0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for res in ex.map(_write_chunk, chunks):
            total_written += res["written"]

    # Round-trip verify 20 evenly spaced samples against sources.npz & receptor.json
    dctx = zstandard.ZstdDecompressor()
    max_rt_err = 0.0
    n_verified = 0
    step = max(1, len(prepared_items) // 20)
    for sample_name, res_names, aligned_bb, sc_names_list, sc_xyz_aligned_list in prepared_items[::step]:
        p = out_base / sample_name / f"{sample_name}_generated.cif.zst"
        raw = dctx.stream_reader(p.open("rb")).read()
        st = gemmi.make_structure_from_block(gemmi.cif.read_string(raw.decode("utf-8")).sole_block())
        ch_a = st[0]["A"]
        ch_b = st[0]["B"]
        if len(ch_a) != len(rec_data["residues"]) or len(ch_b) != len(res_names):
            raise RuntimeError(f"Round-trip chain length mismatch in {p}")
        for r_idx, r in enumerate(ch_b):
            if r.name != res_names[r_idx]:
                raise RuntimeError(f"Residue name mismatch in {p}")
            for aname, xyz in zip(("N", "CA", "C", "O"), aligned_bb[r_idx]):
                a = r[aname][0]
                err = float(np.linalg.norm(np.array([a.pos.x, a.pos.y, a.pos.z]) - xyz))
                max_rt_err = max(max_rt_err, err)
            for aname, xyz in zip(sc_names_list[r_idx], sc_xyz_aligned_list[r_idx]):
                a = r[aname][0]
                err = float(np.linalg.norm(np.array([a.pos.x, a.pos.y, a.pos.z]) - xyz))
                max_rt_err = max(max_rt_err, err)
        n_verified += 1

    disk_mib = round(sum(p.stat().st_size for p in out_base.rglob("*.cif.zst")) / (1024 * 1024), 2)
    elapsed = round(time.monotonic() - t0, 2)
    return {
        "pdb": pdb,
        "recovered_files": total_written,
        "n_outer_hotspots": len(hotspots_seen),
        "outer_hotspots": sorted(hotspots_seen, key=lambda h: (h[0], int(h[1:]))),
        "max_kabsch_backbone_err_A": max_kabsch_err,
        "roundtrip_samples_verified": n_verified,
        "max_roundtrip_atom_err_A": round(max_rt_err, 6),
        "disk_MiB": disk_mib,
        "elapsed_s": elapsed,
        "out_dir": str(out_base),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "source_prepare_root": str(RUN1_ROOT / "v3_stitch/arm_c_h8_full_100h"),
        "note": "Recovered from float64 sources.npz + observations.npz + canonical receptor.json via exact Kabsch SE(3) registration; chain A uses canonical reference receptor coordinates.",
        "targets": {},
    }
    for pdb in ("3plu", "2cny"):
        info = recover_target(pdb, workers=args.workers)
        summary["targets"][pdb] = info
        print(
            f"[OK] {pdb}: {info['recovered_files']} outer .cif.zst ({info['n_outer_hotspots']} hotspots), "
            f"max_kabsch={info['max_kabsch_backbone_err_A']:.2e} A, "
            f"max_roundtrip={info['max_roundtrip_atom_err_A']:.4f} A, "
            f"{info['disk_MiB']} MiB in {info['elapsed_s']}s",
            flush=True,
        )
    audit_path = OUT_ROOT / "recovery_audit.json"
    audit_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Wrote audit: {audit_path}")


if __name__ == "__main__":
    main()
