"""Reconcile generated residue and donor counts with independent archived endpoints."""
from datetime import datetime
import json

import numpy as np
import pandas as pd
import yaml
from analyze import OUT, common


def verify():
    results=OUT/"results"
    pos=pd.read_csv(results/"positions_by_target.csv.gz").query("pool=='geometry_passed' and length<=8")
    group=pos.groupby(["cohort","length","position"])
    contact=100*group.no_contact.sum()/group.samples.sum()
    match=100*(1-group.no_match.sum()/group.samples.sum())
    old=pd.read_csv(OUT.parent/"20261126_fragment_length/results/position_profile_summary.csv")
    old=old.query("filter=='geom_only'").rename(columns={"position_1based":"position"}).set_index(contact.index.names)
    comp=pd.concat((contact.rename("no_contact_pct"),match.rename("l1_hit_pct")),axis=1).join(old,how="outer")
    differences=comp[["no_contact_pct","l1_hit_pct"]].to_numpy()-comp[["dangling_pct","l1_hit_1p5_pct"]].to_numpy()
    np.testing.assert_allclose(differences,0,rtol=0,atol=0.000051)
    coverage=pd.read_csv(results/"coverage.csv")
    np.testing.assert_allclose(coverage.coverage_pct,coverage.prior_coverage_pct,rtol=0,atol=1e-9)
    targets=pd.read_csv(results/"coverage_targets.csv")
    donors=pd.read_csv(results/"donors_per_native_residue.csv.gz")
    assert ((donors.hotspots<=donors.donors)&(donors.donors<=100*donors.hotspots)).all()
    rec=donors.assign(observed=(donors.donors>0)).groupby(["cohort","target","length","window"])["observed"].sum()
    np.testing.assert_array_equal(rec,targets.set_index(rec.index.names).covered.reindex(rec.index))
    raw=targets[targets.window==1]
    assert ((raw.passed<=raw.slots)&(raw.slots==raw.hotspots*100)).all()
    for name in ["coverage_L1","coverage_L2","coverage_L3","coverage_L4","coverage_L5","no_contact",
                 "no_native_match","donor_count","hotspot_count","generated_helix","secondary_structure_linear",
                 "secondary_structure_cyclic","coverage_L1_native_lt10","coverage_L1_native_ge10",
                 "coverage_L5_native_lt10","coverage_L5_native_ge10"]:
        for ext in (".pdf",".png",".svg"):
            assert (results/(name+ext)).stat().st_size>1000
    state=yaml.safe_load((OUT/"run.yaml").read_text())
    if state["completed"]!=len(raw):
        raise ValueError("Coordinate inventory incomplete")
    state.update(status="complete",completed_at=datetime.now().astimezone().isoformat(),
                 slots=int(raw.slots.sum()),geometry_passed=int(raw.passed.sum()),curve_endpoints=len(coverage),
                 old_position_rows_checked=len(comp),max_old_pos_diff_pp=float(np.abs(differences).max()))
    common.write_yaml(OUT/"run.yaml",state)
    print(json.dumps(state,indent=2))


if __name__=="__main__":
    verify()
