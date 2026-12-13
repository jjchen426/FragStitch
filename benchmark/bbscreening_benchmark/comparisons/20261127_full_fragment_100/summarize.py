"""Write target-level, positional and target-weighted coordinate diagnostics."""
import json
import numpy as np
import pandas as pd

from analyze import OUT, SS_NAMES


def summarize():
    results = OUT/"results"
    expected = pd.read_csv(results/"coverage_targets.csv").query("window == 1")
    positions, angle_bins = [], []
    for row in expected.itertuples(index=False):
        stem = f"{row.cohort}_{row.length}_{row.target}"
        data = json.loads((OUT/"_work"/"targets"/(stem+".json")).read_text())
        if (data["slots"],data["passed"],data["native_length"]) != (row.slots,row.passed,row.native_length):
            raise ValueError(f"Inconsistent coordinate and coverage sample counts: {stem}")
        base = dict(cohort=row.cohort,target=row.target,native_length=row.native_length,length=row.length)
        for group, label in enumerate(("all_readable","geometry_passed")):
            pool = dict(**base,pool=label,samples=data["slots"] if group==0 else data["passed"])
            for pos, (ss, ang, qual) in enumerate(zip(data["ss"][group],data["angles"][group],data["quality"]),1):
                counts = dict(zip(SS_NAMES,ss))
                counts.update(helix=ss[0]+ss[1]+ss[2],beta=ss[3]+ss[4],other=ss[6]+ss[7],
                              angle_valid=ang[0],alpha_region=ang[1],extended_region=ang[2])
                if group==1:
                    counts.update(zip(("no_contact","no_match","both","clash"),qual))
                positions.append(dict(**pool,position=pos,terminal=int(pos in (1,row.length)),**counts))
            hist = np.array(data["angle_hist"][group])
            assert hist.sum()==sum(x[0] for x in data["angles"][group])
            for i,j in zip(*hist.nonzero()):
                angle_bins.append(dict(**pool,phi_low=-180+i*30,psi_low=-180+j*30,count=hist[i,j]))
    pos = pd.DataFrame(positions)
    pd.DataFrame(angle_bins).to_csv(results/"dihedral_histograms_by_target.csv.gz",index=False)
    grouping = ["cohort","length","target","native_length","pool"]
    counts = ["helix","alpha","helix310","helix_pi","beta","strand","bridge","turn","other","bend","coil",
              "no_contact","no_match","both","clash"]
    records = []
    for label, rows in (("all",pos),("internal",pos[pos.terminal==0]),("terminal",pos[pos.terminal==1])):
        g = rows.groupby(grouping,sort=False)
        totals = g[counts+["samples","angle_valid","alpha_region","extended_region"]].sum(min_count=1)
        for col in counts:
            totals[col+"_pct"] = 100*totals[col]/totals.samples
        for col in ("alpha_region","extended_region"):
            totals[col+"_pct"] = 100*totals[col]/totals.angle_valid.replace(0,np.nan)
        denominator = g.samples.first()
        for col in ("no_contact","no_match","both","clash"):
            totals[col+"_per_fragment"] = totals[col]/denominator
        totals = totals.rename(columns={"samples":"residue_observations"})
        totals["samples"] = denominator
        totals["region"] = label
        records.append(totals.reset_index())
    target = pd.concat(records,ignore_index=True)
    target.to_csv(results/"diagnostics_targets.csv.gz",index=False)
    measures = [k for k in target if k.endswith("_pct") or k.endswith("_per_fragment")]
    groups = target.groupby(["cohort","length","pool","region"])
    summary = groups[measures].mean()
    summary["n_targets"]=groups.size()
    summary["samples"]=groups.samples.sum()
    summary["residue_observations"]=groups.residue_observations.sum()
    summary.to_csv(results/"diagnostics.csv")
    for col in counts:
        pos[col+"_pct"] = 100*pos[col]/pos.samples
    for col in ("alpha_region","extended_region"):
        pos[col+"_pct"] = 100*pos[col]/pos.angle_valid.replace(0,np.nan)
    pos.to_csv(results/"positions_by_target.csv.gz",index=False,float_format="%.8g")
    pos.groupby(["cohort","length","position","pool"])[[k for k in pos if k.endswith("_pct")]].mean().to_csv(results/"positions.csv")
    np.testing.assert_allclose(target[["helix_pct","beta_pct","turn_pct","other_pct"]].sum(axis=1),100)


if __name__=="__main__":
    summarize()
