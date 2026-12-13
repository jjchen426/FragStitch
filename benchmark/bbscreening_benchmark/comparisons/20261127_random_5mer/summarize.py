"""Summarize equal-weight target coverage and paired differences by native length."""

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def summarize(results, cfg, metrics):
    targets = pd.read_csv(results / "targets.csv")
    draws = pd.read_csv(results / "random_draws.csv.gz")
    draws = draws.merge(targets[["cohort", "target", "length", "native_length"]],
                        on=["cohort", "target", "length"], validate="many_to_one")
    rng = np.random.default_rng(cfg["seed"])
    summaries, contrasts = [], []
    for cohort, group in targets.groupby("cohort"):
        cohort_draws = draws[draws.cohort == cohort]
        for stratum, selected in (("all", group), ("lt10", group[group.native_length < 10]),
                                  ("ge10", group[group.native_length >= 10])):
            n = selected.target.nunique()
            selected_draws = cohort_draws[cohort_draws.target.isin(selected.target)]
            means = selected_draws.groupby(["length", "draw"])[metrics].mean()
            exact = selected.groupby("length")[metrics].mean().add_prefix("exact_")
            summary = exact.join(means.groupby("length").mean().add_prefix("MC_"))
            summary = summary.join(means.groupby("length").std().add_prefix("draw_SD_"))
            summaries.append(summary.reset_index().assign(cohort=cohort, native_length=stratum, n_targets=n))
            paired = selected.pivot(index="target", columns="length", values="L5_coverage_pct")
            if paired.isna().any().any():
                raise ValueError(f"Incomplete paired targets: {cohort}/{stratum}")
            sampled = rng.integers(n, size=(10000, n))
            for a, b in ((8, 7), (9, 8), (10, 8), (10, 9)):
                delta = (paired[a] - paired[b]).to_numpy()
                lo, hi = np.percentile(delta[sampled].mean(axis=1), [2.5, 97.5])
                contrasts.append(dict(cohort=cohort, native_length=stratum, n_targets=n,
                                      length=a, reference_length=b, mean_difference_pp=delta.mean(),
                                      bootstrap_95_low_pp=lo, bootstrap_95_high_pp=hi))
    summary = pd.concat(summaries, ignore_index=True)
    summary.to_csv(results / "summary.csv", index=False, float_format="%.8f")
    pd.DataFrame(contrasts).to_csv(results / "paired_differences.csv", index=False, float_format="%.8f")

    fig, axes = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True, layout="constrained")
    for ax, cohort in zip(axes, ("linear", "cyclic")):
        for key, label, color, style in (("all", "All", "#172d49", "-o"),
                                         ("lt10", "Native <10 aa", "#af5627", "--s"),
                                         ("ge10", "Native ≥10 aa", "#267e7e", ":^")):
            data = summary[(summary.cohort == cohort) & (summary.native_length == key)]
            ax.plot(data.length, data.MC_L5_coverage_pct, style, color=color, lw=1.8,
                    ms=4, label=f"{label} (n={data.n_targets.iloc[0]})")
        ax.set(title=f"{cohort.capitalize()} references", xlabel="Generated length (aa)",
               xticks=cfg["generated_lengths"], ylim=(20, 102))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.18)
        ax.legend(fontsize=8, loc="lower right", frameon=False)
    axes[0].set_ylabel("Interface coverage by 5mer hits (%)")
    fig.savefig(results / "random_5mer_coverage.png", dpi=180)
    plt.close(fig)
