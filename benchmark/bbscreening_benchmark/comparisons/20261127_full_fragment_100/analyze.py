"""Full-fragment donor support, unused positions and generated conformations."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "scripts/benchmark_model"))
import analysis
import benchmark_common as common
import compact_rmsd

CFG = yaml.safe_load((HERE / "config.yaml").read_text())
SOURCE = (HERE / CFG["source_comparison"]).resolve()
OUT = (HERE / CFG["output_dir"]).resolve()
SS_CODES = "HGIEBTS "
SS_NAMES = ["alpha", "helix310", "helix_pi", "strand", "bridge", "turn", "bend", "coil"]


def inputs():
    return [(cohort, entry["length"], (SOURCE.parent / entry["input"]).resolve())
            for cohort, entries in yaml.safe_load(SOURCE.read_text())["datasets"].items() for entry in entries]


def support_rows(bundle, cohort, length):
    with np.load(bundle) as data:
        meta = json.loads(str(data["metadata_json"]))
        hotspots = data["hotspot_id"]
        if not np.array_equal(data["sample_index"], np.arange(CFG["samples_per_hotspot"])):
            raise ValueError(f"Unexpected sample budget: {bundle}")
        valid = data["geometry_status"] == "passed"
        errors, sizes, indices = data["rmsd_A"], data["window_length"], data["native_indices"]
        native = meta["native_records"]
        iface = np.array([r["is_interface"] in (True, "True") for r in native])
        base = dict(cohort=cohort, target=bundle.parent.name, native_length=len(native), length=length)
        coverage, donors, peptide_support, window_support = [], [], [], []
        for w in range(1, min(length, 5) + 1):
            selected = (sizes == w) & (data["interface_count"] > 0)
            windows = indices[selected, :w]
            hit = valid[:, :, None] & (errors[:, :, selected] < (CFG["l1_threshold_A"] if w == 1 else CFG["window_threshold_A"]))
            somewhere = hit.any(axis=2)
            peptide_support.append(dict(**base,window=w,fragments_hitting_any=int(somewhere.sum()),
                                        hotspots_hitting_any=int(somewhere.any(axis=1).sum())))
            for idx, positions in enumerate(windows):
                window_support.append(dict(**base,window=w,native_indices=",".join(str(p+1) for p in positions),
                                           donors=int(hit[:,:,idx].sum()),hotspots=int(hit[:,:,idx].any(axis=1).sum())))
            covered = 0
            for i in np.flatnonzero(iface):
                samples = hit[:, :, (windows == i).any(axis=1)].any(axis=2)
                nh = int(samples.any(axis=1).sum())
                donors.append(dict(**base, window=w, native_index=i + 1, chain=native[i]["chain"],
                                   source_residue=native[i]["source_residue"],
                                   insertion_code=native[i].get("source_insertion_code", ""),
                                   donors=int(samples.sum()), hotspots=nh))
                covered += nh > 0
            coverage.append(dict(**base, window=w, covered=covered, interface=int(iface.sum()),
                                 coverage_pct=100 * covered / iface.sum(), hotspots=len(hotspots),
                                 slots=valid.size, passed=int(valid.sum())))
        signature = (tuple(hotspots), tuple((r["chain"], r["source_residue"], r.get("source_insertion_code",""),
                     bool(inside)) for r, inside in zip(native, iface)))
    return coverage, donors, peptide_support, window_support, signature


def measure_support():
    cover, donors, peptide, windows, references = [], [], [], [], {}
    inventory = inputs()
    for cohort, length, folder in inventory:
        for bundle in sorted(folder.glob("*/complete_rmsd.npz")):
            c, d, p, w, sig = support_rows(bundle, cohort, length)
            key = cohort, bundle.parent.name
            if sig != references.setdefault(key, sig):
                raise ValueError(f"Reference or hotspot mismatch: {bundle}")
            cover.extend(c)
            donors.extend(d)
            peptide.extend(p)
            windows.extend(w)
    c = pd.DataFrame(cover)
    d = pd.DataFrame(donors)
    for cohort in c.cohort.unique():
        rows = c[(c.cohort == cohort) & (c.window == 1)]
        if not (rows.groupby("target").length.nunique() == len(rows.length.unique())).all():
            raise ValueError(f"Incomplete paired targets: {cohort}")
    keys = ["cohort", "length", "window"]
    summary = c.groupby(keys).agg(targets=("target","size"), coverage_pct=("coverage_pct","mean")).reset_index()
    reference = yaml.safe_load(SOURCE.read_text())
    official = []
    for cohort in c.cohort.unique():
        prior = pd.read_csv(SOURCE.parent / reference["output_dir"] / f"{cohort}.csv").query("Samples == 100").copy()
        prior["cohort"] = cohort
        prior["length"] = prior.Model.str.extract(r"_(\d+)mer")[0].astype(int)
        official.append(prior.rename(columns={"Length":"window","Mean_pct":"prior_coverage_pct"}))
    matches = summary.merge(pd.concat(official)[keys+["prior_coverage_pct"]], on=keys, how="outer", validate="one_to_one")
    np.testing.assert_allclose(matches.coverage_pct, matches.prior_coverage_pct, rtol=0, atol=1e-9)
    out = OUT / "results"
    out.mkdir(parents=True, exist_ok=True)
    matches.to_csv(out / "coverage.csv", index=False)
    c.to_csv(out / "coverage_targets.csv", index=False)
    for column, table in (("native_length",c),("native_length_group",c.assign(native_length_group=np.where(c.native_length<10,"<10","≥10")))):
        table.groupby(keys+[column]).agg(targets=("target","size"),coverage_pct=("coverage_pct","mean")).to_csv(out/f"coverage_by_{column}.csv")
    d.to_csv(out / "donors_per_native_residue.csv.gz", index=False)
    pd.DataFrame(peptide).to_csv(out/"donors_per_peptide.csv",index=False)
    pd.DataFrame(windows).to_csv(out/"donors_per_native_window.csv.gz",index=False)
    d["covered_donors"] = d.donors.where(d.donors > 0)
    d["covered_hotspots"] = d.hotspots.where(d.donors > 0)
    for col, condition in (("zero", d.donors == 0), ("one", d.donors == 1), ("multi_hotspot", d.hotspots >= 2)):
        d[col+"_pct"] = 100 * condition
    fields = ["donors","hotspots","covered_donors","covered_hotspots","zero_pct","one_pct","multi_hotspot_pct"]
    by_target = d.groupby(keys+["target","native_length"])[fields].mean().reset_index()
    by_target.to_csv(out / "donors_targets.csv", index=False)
    group = by_target.groupby(keys)
    ds = group[fields].mean()
    ds["n_targets"] = group.size()
    ds["n_targets_with_coverage"] = group.covered_donors.count()
    ds.to_csv(out / "donors.csv")
    print(f"Verified {len(matches)} curve endpoints; {len(references)} matched targets.", flush=True)


def reference_atoms(row, cohort):
    if cohort == "cyclic":
        residues = [r for chain in common.read_structure(row["receptor_pdb"])[0] for r in chain]
    else:
        chain = common.read_structure(row["pdb_path"])[0][row["receptor_chain"]]
        all_res = common.backbone_residues(chain)
        residues = [all_res[i] for i in common.retained_indices(row)]
    return cKDTree([[a.pos.x,a.pos.y,a.pos.z] for r in residues for a in r if not a.element.is_hydrogen])


def dihedral(a, b, c, d):
    axis = c-b
    norm = np.linalg.norm(axis, axis=-1, keepdims=True)
    axis = axis / np.where(norm > 0, norm, np.nan)
    x = a-b
    y = d-c
    x = x - (x*axis).sum(axis=-1,keepdims=True)*axis
    y = y - (y*axis).sum(axis=-1,keepdims=True)*axis
    angle = np.degrees(np.arctan2((np.cross(axis,x)*y).sum(axis=-1),(x*y).sum(axis=-1)))
    return np.where((np.linalg.norm(x,axis=-1)>1e-8)&(np.linalg.norm(y,axis=-1)>1e-8),angle,np.nan)


def coordinates(cohort, length, file):
    from mdtraj.geometry import _geometry

    with np.load(file) as data:
        m = json.loads(str(data["metadata_json"]))
        paths, status, rmsd = data["generated_path"], data["geometry_status"], data["rmsd_A"]
        ref_single = rmsd[:, :, (data["window_length"] == 1) & (data["interface_count"] > 0)]
        seq = data["sequence"]
    row = m["task_rows"][0]
    rec, native, records, _ = compact_rmsd._reference(row, 5.0)
    iface = native[[r["is_interface"] in (True, "True") for r in records]]
    tree = reference_atoms(row, cohort)
    rec_len = len(rec)
    n = rec_len + length
    atoms = np.arange(n * 4, dtype=np.int32).reshape(n, 4)
    nco, ca = np.ascontiguousarray(atoms[:,[0,2,3]]), np.ascontiguousarray(atoms[:,1])
    reference_chains = np.zeros(rec_len, dtype=int)
    if cohort == "cyclic":
        segments = json.loads(row["segments_json"])
        reference_chains = np.repeat(np.arange(len(segments)), [x["length"] for x in segments])
    else:
        reference_chains[1:] = np.cumsum(np.diff(common.retained_indices(row)) != 1)
    source_break = (reference_chains[1:] != reference_chains[:-1]) | (np.linalg.norm(rec[:-1,2]-rec[1:,0], axis=1) >= 2)
    rec_pro = np.array([a=="P" for a in row["receptor_sequence"]], dtype=np.int32)
    counts = np.zeros((2,length,8), dtype=int)
    angular = np.zeros((2,length,3), dtype=int)
    hist = np.zeros((2,12,12), dtype=np.int64)
    quality = np.zeros((length,4), dtype=int)
    eligible, n_all = int((status=="passed").sum()), paths.size
    maps = {}
    for h, task in enumerate(m["task_rows"]):
        path = task.get("model_residue_mapping")
        if path and path not in maps:
            mapping = common.read_csv(path)
            maps[path] = [(x["output_chain"],int(x["output_residue"]),x["output_insertion_code"]) for x in mapping]
        keys = maps.get(path)
        receptor_ids = {k[0] for k in keys} if keys else None
        sample_peptides = []
        for s, structure in enumerate(paths[h]):
            model = common.read_structure(str(structure))[0]
            if receptor_ids is None:
                receptor_ids = {ch.name for ch in model if "".join(common.STANDARD_AA3_TO_AA1.get(r.name,"X") for r in ch)==task["receptor_sequence"]}
                if len(receptor_ids)!=1:
                    raise ValueError(f"Missing unique sequence-matched receptor: {structure}")
            rec_chains = [chain for chain in model if chain.name in receptor_ids]
            pep_chains = [chain for chain in model if chain.name not in receptor_ids]
            if len(pep_chains) != 1:
                raise ValueError(f"Ambiguous peptide chain: {structure}")
            pep_res = list(pep_chains[0])
            if keys:
                lookup = {(ch.name,r.seqid.num,r.seqid.icode.strip()):r for ch in rec_chains for r in ch}
                receptor_res = [lookup[k] for k in keys]
            else:
                receptor_res = common.backbone_residues(rec_chains[0])
            if "".join(common.STANDARD_AA3_TO_AA1[r.name] for r in receptor_res) != task["receptor_sequence"]:
                raise ValueError(f"Generated receptor sequence mismatch: {structure}")
            receptor = common.backbone(receptor_res)
            pep = common.backbone(pep_res)
            if len(pep)!=length or "".join(common.STANDARD_AA3_TO_AA1.get(r.name,"X") for r in pep_res)!=seq[h,s]:
                raise ValueError(f"Generated sequence mismatch: {structure}")
            full = np.concatenate((receptor,pep))
            chain_break = np.linalg.norm(full[:-1,2]-full[1:,0],axis=1)>=2
            chain_break[:rec_len-1] |= source_break
            chain_break[rec_len-1] = True
            chain = np.concatenate(([0],np.cumsum(chain_break))).astype(np.int32)
            pro = np.concatenate((rec_pro,[r.name=="PRO" for r in pep_res])).astype(np.int32)
            # Arrays follow MDTraj compute_dssp's backbone atom order and nanometre units.
            frame = np.ascontiguousarray(full.reshape(1,-1,3) * 0.1,dtype=np.float32)
            ss = _geometry._dssp(frame,nco,ca,pro,chain)[-length:]
            codes = np.array([SS_CODES.index(k) for k in ss])
            ix = np.arange(length)
            counts[0,ix,codes] += 1
            passed = status[h,s] == "passed"
            if passed:
                counts[1,ix,codes] += 1
                aligned, _ = analysis.align_peptide(receptor,rec,pep)
                dist = tree.query(aligned.reshape(-1,3))[0].reshape(length,4).min(axis=1)
                squared = ((aligned[:,None]-iface)**2).sum(axis=-1).mean(axis=-1)
                hit = squared < CFG["l1_threshold_A"]**2
                if not np.array_equal(hit.any(axis=0),ref_single[h,s] < CFG["l1_threshold_A"]):
                    raise ValueError(f"Native L1 reconstruction mismatch: {structure}")
                no_contact = dist > CFG["contact_distance_A"]
                no_match = ~hit.any(axis=1)
                quality += np.column_stack((no_contact,no_match,no_contact & no_match,dist < 1.8))
            sample_peptides.append(pep)
        batch = np.stack(sample_peptides)
        phi = dihedral(batch[:,:-2,2],batch[:,1:-1,0],batch[:,1:-1,1],batch[:,1:-1,2])
        psi = dihedral(batch[:,1:-1,0],batch[:,1:-1,1],batch[:,1:-1,2],batch[:,2:,0])
        bonded = np.linalg.norm(batch[:,:-1,2]-batch[:,1:,0],axis=-1)<2
        finite = np.isfinite(phi+psi) & bonded[:,:-1] & bonded[:,1:]
        alpha = finite & (phi>=-100) & (phi<=-30) & (psi>=-80) & (psi<=-5)
        extended = finite & (phi>=-180) & (phi<=-40) & (psi>=75) & (psi<=180)
        for j, mask in enumerate((np.ones(len(paths[h]),dtype=bool),status[h]=="passed")):
            angular[j,1:-1] += np.stack([x[mask].sum(axis=0) for x in (finite,alpha,extended)],axis=1)
            keep = mask[:,None] & finite
            hist[j] += np.histogram2d(phi[keep],psi[keep],bins=12,range=[[-180,180],[-180,180]])[0].astype(int)
    result = dict(cohort=cohort,length=length,target=file.parent.name,native_length=len(native),slots=n_all,
                  passed=eligible,quality=quality.tolist(),ss=counts.tolist(),angles=angular.tolist(),angle_hist=hist.tolist())
    assert (counts.sum(axis=2)==np.array([n_all,eligible])[:,None]).all()
    return result


def run():
    jobs = [(c,k,p) for c,k,folder in inputs() for p in sorted(folder.glob("*/complete_rmsd.npz"))]
    work = OUT / "_work/targets"
    work.mkdir(parents=True,exist_ok=True)
    common.write_yaml(OUT/"settings.yaml",dict(CFG, source=str(SOURCE), dssp="MDTraj DSSP-2.2.0 implementation", geometry="whole fragment"))
    now = lambda: datetime.now().astimezone().isoformat()
    state = dict(status="running",started=now(),jobs=len(jobs),completed=0)
    common.write_yaml(OUT/"run.yaml",state)
    try:
        with ProcessPoolExecutor(CFG["workers"]) as pool:
            tasks = [pool.submit(coordinates,c,k,p) for c,k,p in jobs if not (work/f"{c}_{k}_{p.parent.name}.json").exists()]
            state["completed"] = len(jobs)-len(tasks)
            for future in as_completed(tasks):
                try:
                    obj = future.result()
                except Exception:
                    for task in tasks:
                        task.cancel()
                    raise
                dest = work / "{cohort}_{length}_{target}.json".format(**obj)
                tmp = dest.with_suffix(".tmp")
                tmp.write_text(json.dumps(obj,separators=(",",":")))
                tmp.replace(dest)
                state["completed"] += 1
                if state["completed"]%40==0:
                    common.write_yaml(OUT/"run.yaml",state)
                    print(state["completed"],"/",len(jobs),flush=True)
        state["status"]="coordinates_complete"
    except Exception as exc:
        state.update(status="failed",error=str(exc))
        raise
    finally:
        state["updated"]=now()
        common.write_yaml(OUT/"run.yaml",state)


if __name__=="__main__":
    if sys.argv[1]=="support":
        measure_support()
    elif sys.argv[1]=="coordinates":
        run()
    else:
        raise SystemExit("Expected support or coordinates")
