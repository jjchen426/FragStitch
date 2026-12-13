"""Plot full-budget benchmark coverage and whole-fragment length diagnostics."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from analyze import OUT

plt.rcParams.update({"font.family":"sans-serif","font.sans-serif":["DejaVu Sans","Liberation Sans"],
                     "font.size":8,"pdf.fonttype":42,"svg.fonttype":"none",
                     "axes.spines.right":False,"axes.spines.top":False,"axes.linewidth":0.7,
                     "legend.frameon":False,"axes.axisbelow":True})
RESULTS = OUT/"results"
COLORS = {"linear":"#28698B","cyclic":"#AE592E"}
COHORTS = (("linear","Linear",67),("cyclic","Cyclic",24))
LENGTHS = np.arange(3,11)


def save(fig, name):
    fig.canvas.draw()
    try:
        from audit_panel_alignment import require_matplotlib_panel_alignment
    except ImportError:
        pass
    else:
        qa = OUT/"_work"/"figures"
        qa.mkdir(parents=True,exist_ok=True)
        require_matplotlib_panel_alignment(fig,json_out=qa/(name+".alignment.json"),strict=True)
    fig.savefig(RESULTS/(name+".png"),dpi=300,facecolor="white")
    fig.savefig(RESULTS/(name+".pdf"),facecolor="white")
    fig.savefig(RESULTS/(name+".svg"),facecolor="white")
    plt.close(fig)


def pair_chart(data, field, title, ylabel, name, decimals, *, percent=False):
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    fig.subplots_adjust(left=.115, right=.98, top=.75, bottom=.18)
    available = sorted(data.length.unique())
    top = 108 if percent else data[field].max()*1.18
    for index, (cohort, label, n) in enumerate(COHORTS):
        group = data[data.cohort == cohort].sort_values("length")
        if "targets" in group:
            sizes = group.targets.unique()
            if len(sizes) != 1:
                raise ValueError(f"Unpaired cohort in figure: {name}/{cohort}")
            n = sizes[0]
        bars = ax.bar(group.length + (index-.5)*.40, group[field], .36,
                      color=COLORS[cohort], label=f"{label} (n={n})")
        ax.bar_label(bars, labels=[f"{value:.{decimals}f}" for value in group[field]],
                     fontsize=7.5, padding=2, color=COLORS[cohort])
    ax.set(xticks=available, xlim=(min(available)-.57, max(available)+.57), ylim=(0,top),
           xlabel="Generated fragment length (residues)", ylabel=ylabel)
    if percent:
        ax.set_yticks([0,25,50,75,100])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="x",length=0,pad=4)
    ax.tick_params(axis="y",length=2,pad=4,color="#A5AFB3")
    fig.text(.115,.955,title,fontsize=14,weight="semibold",va="top")
    fig.text(.115,.865,"100 samples per hotspot",fontsize=9,color="#515B61",va="center")
    fig.legend(*ax.get_legend_handles_labels(),loc="center right",bbox_to_anchor=(.985,.865),ncol=2,
               handlelength=1,handletextpad=.45,columnspacing=1.3)
    save(fig,name)


def coverage():
    data = pd.read_csv(RESULTS/"coverage.csv")
    for w in range(1,6):
        title = "Backbone coverage per residue" if w==1 else f"Coverage by continuous {w}-residue windows"
        pair_chart(data[data.window==w], "coverage_pct", title, "Interface coverage (%)",
                   f"coverage_L{w}", 1, percent=True)
    by_length = pd.read_csv(RESULTS/"coverage_by_native_length_group.csv")
    for stratum, label, suffix in (("<10","<10","lt10"),("≥10","≥10","ge10")):
        for w, metric in ((1,"Residue coverage"),(5,"5-residue coverage")):
            part = by_length[(by_length.native_length_group==stratum)&(by_length.window==w)]
            pair_chart(part,"coverage_pct",f"{metric} · native length {label} aa",
                       "Interface coverage (%)",f"coverage_L{w}_native_{suffix}",1,percent=True)


def diagnostics():
    data=pd.read_csv(RESULTS/"diagnostics.csv").query("region == 'all'")
    donors=pd.read_csv(RESULTS/"donors.csv").query("window == 1")
    passed=data[data.pool=="geometry_passed"]
    raw=data[data.pool=="all_readable"]
    pair_chart(passed,"no_contact_per_fragment","Generated residues outside receptor contact",
               "Residues per fragment","no_contact",2)
    pair_chart(passed,"no_match_per_fragment","Generated residues without a native interface match",
               "Residues per fragment","no_native_match",2)
    pair_chart(donors,"covered_donors","Fragment donors per covered interface residue",
               "Distinct fragments","donor_count",0)
    pair_chart(donors,"covered_hotspots","Hotspots per covered interface residue",
               "Distinct hotspots","hotspot_count",1)
    pair_chart(raw,"helix_pct","Helical residues in generated fragments",
               "Generated residues (%)","generated_helix",1,percent=True)
    for cohort, label, n in COHORTS:
        group=raw[raw.cohort==cohort].sort_values("length")
        fig, ax=plt.subplots(figsize=(7.2,3.8))
        fig.subplots_adjust(left=.115,right=.98,top=.73,bottom=.18)
        bottom=np.zeros(len(group))
        for column, name, color in (("helix_pct","Helix","#BA694B"),("beta_pct","Strand / bridge","#49879A"),
                                    ("turn_pct","Turn","#D8B45D"),("other_pct","Bend / coil","#D7DCDF")):
            ax.bar(group.length,group[column],.66,bottom=bottom,color=color,label=name)
            bottom+=group[column].to_numpy()
        ax.set(xticks=LENGTHS,yticks=[0,25,50,75,100],ylim=(0,100),ylabel="Generated residues (%)",
               xlabel="Generated fragment length (residues)")
        ax.spines["left"].set_visible(False)
        ax.tick_params(length=0,pad=4)
        fig.text(.115,.955,f"Generated secondary structure · {label} (n={n})",va="top",fontsize=14,weight="semibold")
        fig.legend(*ax.get_legend_handles_labels(),loc="center left",bbox_to_anchor=(.10,.845),
                   ncol=4,handlelength=1,handletextpad=.45,columnspacing=1.3)
        save(fig,f"secondary_structure_{cohort}")


if __name__ == "__main__":
    if sys.argv[1] == "coverage":
        coverage()
    else:
        diagnostics()
