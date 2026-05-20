"""Plots for the five experiments + the money plot."""
from __future__ import annotations
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


CMAP_ELIM = "viridis"
CMAP_COST = "magma"


def _format_log_ticks(values, ax, which="x"):
    ticks = np.arange(len(values))
    labels = [f"{v:.2g}" for v in values]
    if which == "x":
        ax.set_xticks(ticks)
        ax.set_xticklabels(labels)
    else:
        ax.set_yticks(ticks)
        ax.set_yticklabels(labels)


def plot_phase_diagram(exp1: dict, out_path: str, mark_archs: list | None = None) -> None:
    lambdas = exp1["lambdas"]
    taus = exp1["taus"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    panels = [
        ("p_elim", "P(elim by year 3)", CMAP_ELIM, (0, 1)),
        ("mean_cases", "Mean total cases (5y)", "magma_r", None),
        ("mean_cost", "Mean response cost (5y)", CMAP_COST, None),
    ]
    # Convention: rows = lambda (y-axis), cols = tau (x-axis)
    # exp1["p_elim"] indexing is [i_lambda, j_tau]; so imshow as is.
    for ax, (key, title, cmap, vrange) in zip(axes, panels):
        Z = exp1[key]
        kwargs = {"cmap": cmap, "origin": "lower", "aspect": "auto"}
        if vrange:
            kwargs["vmin"], kwargs["vmax"] = vrange
        im = ax.imshow(Z, **kwargs)
        plt.colorbar(im, ax=ax, fraction=0.045)
        ax.set_title(title)
        ax.set_xlabel("response latency τ (days)")
        ax.set_ylabel("signal sensitivity λ")
        _format_log_ticks(taus, ax, "x")
        _format_log_ticks(lambdas, ax, "y")
        if mark_archs:
            for name, lam, tau, color in mark_archs:
                # nearest grid index
                i = int(np.argmin(np.abs(lambdas - lam)))
                j = int(np.argmin(np.abs(taus - tau)))
                ax.scatter([j], [i], s=80, c=color, edgecolors="white",
                           linewidths=1.5, zorder=5)
                ax.annotate(name, (j, i), xytext=(6, 6), textcoords="offset points",
                            color="white", fontsize=9, fontweight="bold")
    fig.suptitle(f"Experiment 1: (λ, τ) phase diagram, ρ=0.8, {exp1['reps']} reps/cell",
                 y=1.02)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_sensitivity(exp2: dict, out_path: str) -> None:
    results = exp2["results"]
    fig, axes = plt.subplots(1, len(results), figsize=(3.2 * len(results), 3.8), sharey=True)
    if len(results) == 1:
        axes = [axes]
    for ax, (name, d) in zip(axes, results.items()):
        ax.plot(d["values"], d["time_to_elim"], "o-", color="#1f77b4")
        ax.set_xscale("log" if name != "rho" else "linear")
        ax.set_xlabel(name)
        ax.set_title(f"{name}\nelasticity = {exp2['elasticities'].get(name, float('nan')):+.2f}")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("mean time-to-elimination (days)")
    fig.suptitle("Experiment 2: one-at-a-time sensitivity around defaults", y=1.02)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_cost_equivalent(exp3: dict, out_path: str) -> None:
    bu = exp3["bottom_up"]
    td = exp3["top_down"]
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.2))
    # 1. total cases distribution
    ax = axes[0]
    ax.hist([bu["total_cases"], td["total_cases"]], bins=25,
            label=["bottom-up", "top-down"],
            color=["#d95f02", "#1b9e77"], alpha=0.8)
    ax.set_xlabel("total cases over 5 years")
    ax.set_ylabel("replicates")
    ax.set_title(f"Cases: BU mean={exp3['mean_bu_cases']:.0f}, "
                 f"TD mean={exp3['mean_td_cases']:.0f}")
    ax.legend(fontsize=9)
    # 2. total cost distribution
    ax = axes[1]
    ax.boxplot([bu["total_cost"], td["total_cost"]],
               labels=["bottom-up", "top-down"], patch_artist=True,
               boxprops=dict(facecolor="#eeeeee"))
    ax.set_ylabel("response cost (unit doses)")
    ax.set_title(f"Cost: BU mean={exp3['mean_bu_cost']:.0f}, "
                 f"TD mean={exp3['mean_td_cost']:.0f}")
    # 3. cost per case (each arch on its own footing)
    ax = axes[2]
    parts = ax.violinplot([bu["cost_per_case"], td["cost_per_case"]],
                          showmedians=True)
    for body, c in zip(parts["bodies"], ["#d95f02", "#1b9e77"]):
        body.set_facecolor(c)
        body.set_alpha(0.7)
    ax.set_xticks([1, 2])
    ax.set_xticklabels(["bottom-up", "top-down"])
    ax.set_ylabel("doses per case")
    ax.set_title("Cost-per-case (program intensity)")
    # 4. P(sustained elimination) + P(elim by yr3)
    ax = axes[3]
    x = np.arange(2)
    p_elim = [bu["elim_by_yr3"].mean(), td["elim_by_yr3"].mean()]
    p_sus = [bu["sustained"].mean(), td["sustained"].mean()]
    ax.bar(x - 0.2, p_elim, width=0.4, label="elim by yr3",
           color=["#d95f02", "#1b9e77"])
    ax.bar(x + 0.2, p_sus, width=0.4, label="sustained",
           color=["#d95f02", "#1b9e77"], alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["bottom-up", "top-down"])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("probability")
    ax.set_title("Elimination outcomes")
    for xi, p in zip(x - 0.2, p_elim):
        ax.text(xi, p + 0.02, f"{p:.0%}", ha="center", fontsize=8)
    for xi, p in zip(x + 0.2, p_sus):
        ax.text(xi, p + 0.02, f"{p:.0%}", ha="center", fontsize=8)
    ax.legend(fontsize=9)
    fig.suptitle(f"Experiment 3: head-to-head architecture comparison "
                 f"(ICER = {exp3['mean_icer']:.2f} doses per extra case averted)", y=1.02)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_stress(exp4: dict, out_path: str) -> None:
    rates = exp4["rates"]
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    for arch_name, color in [("bottom_up", "#d95f02"), ("top_down", "#1b9e77")]:
        d = exp4[arch_name]
        ax.plot(rates, d["p_elim"], "o-", color=color, label=arch_name)
        if np.isfinite(d["break_rate"]):
            ax.axvline(d["break_rate"], color=color, linestyle="--", alpha=0.5)
    ax.set_xscale("log")
    ax.axhline(0.8, color="grey", linestyle=":", label="80% threshold")
    ax.set_xlabel("importation rate (cases/patch/day)")
    ax.set_ylabel("P(elimination by year 3)")
    ax.set_title("Experiment 4: reintroduction stress test")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_hybrid(exp5: dict, out_path: str) -> None:
    archs = [("bottom_up", "#d95f02"), ("top_down", "#1b9e77"), ("hybrid", "#7570b3")]
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.0))

    # 1. time-to-elim KDE
    ax = axes[0]
    for name, color in archs:
        d = exp5[name]
        ax.hist(d["time_to_elim"], bins=20, alpha=0.5, label=name, color=color)
    ax.set_xlabel("time to elimination (days)")
    ax.set_ylabel("replicates")
    ax.set_title("Time to elimination")
    ax.legend(fontsize=9)
    # 2. P(elim) and P(sustained)
    ax = axes[1]
    x = np.arange(3)
    p_elim = [exp5[n]["elim_by_yr3"].mean() for n, _ in archs]
    p_sus = [exp5[n]["sustained"].mean() for n, _ in archs]
    ax.bar(x - 0.2, p_elim, width=0.4, label="elim by yr3",
           color=[c for _, c in archs])
    ax.bar(x + 0.2, p_sus, width=0.4, label="sustained",
           color=[c for _, c in archs], alpha=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([n for n, _ in archs])
    ax.set_ylim(0, 1)
    ax.set_ylabel("probability")
    ax.set_title("Elimination probabilities")
    ax.legend(fontsize=9)
    # 3. hybrid: deploys by layer
    ax = axes[2]
    hy = exp5["hybrid"]["deploys_by_layer"]  # (reps, n_layers)
    means = hy.mean(axis=0)
    ax.bar(["ento (λ=.05,τ=5)", "facility (λ=.3,τ=30)"], means,
           color=["#7570b3", "#d3c7ff"])
    ax.set_ylabel("mean deployments per replicate")
    ax.set_title("Hybrid: which layer fires?")
    fig.suptitle("Experiment 5: hybrid signal architecture", y=1.02)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_money(exp1: dict, exp3: dict, out_path: str) -> None:
    """Single side-by-side figure for Philip / field conversations."""
    lambdas = exp1["lambdas"]
    taus = exp1["taus"]
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0),
                              gridspec_kw={"width_ratios": [1.05, 1.0]})
    # left: phase diagram with the two arch points marked
    ax = axes[0]
    Z = exp1["p_elim"]
    im = ax.imshow(Z, cmap=CMAP_ELIM, origin="lower", aspect="auto", vmin=0, vmax=1)
    plt.colorbar(im, ax=ax, fraction=0.045, label="P(elim by yr 3)")
    _format_log_ticks(taus, ax, "x")
    _format_log_ticks(lambdas, ax, "y")
    ax.set_xlabel("response latency τ (days)")
    ax.set_ylabel("signal sensitivity λ")
    ax.set_title("Phase diagram of elimination probability\n(ρ=0.8 fixed)")
    # mark archs
    arch_pts = [
        ("bottom-up", 0.4, 45.0, "#d95f02"),
        ("top-down", 0.15, 7.0, "#1b9e77"),
    ]
    for name, lam, tau, color in arch_pts:
        i = int(np.argmin(np.abs(lambdas - lam)))
        j = int(np.argmin(np.abs(taus - tau)))
        ax.scatter([j], [i], s=140, c=color, edgecolors="white",
                   linewidths=2.0, zorder=5)
        ax.annotate(name, (j, i), xytext=(6, 6), textcoords="offset points",
                    color="white", fontsize=11, fontweight="bold")

    # right: cases vs cost scatter, one dot per replicate
    ax = axes[1]
    bu = exp3["bottom_up"]
    td = exp3["top_down"]
    ax.scatter(bu["total_cost"], bu["total_cases"], s=22, alpha=0.5,
               color="#d95f02", label="bottom-up", edgecolor="none")
    ax.scatter(td["total_cost"], td["total_cases"], s=22, alpha=0.5,
               color="#1b9e77", label="top-down", edgecolor="none")
    # centroids
    ax.scatter([exp3["mean_bu_cost"]], [exp3["mean_bu_cases"]],
               s=180, marker="X", color="#7a3300", edgecolor="white",
               linewidth=1.5, zorder=5, label="BU mean")
    ax.scatter([exp3["mean_td_cost"]], [exp3["mean_td_cases"]],
               s=180, marker="X", color="#0e5c4a", edgecolor="white",
               linewidth=1.5, zorder=5, label="TD mean")
    ax.set_xlabel("total response cost (unit doses)")
    ax.set_ylabel("total cases over 5 years")
    ax.set_title(f"Cost vs cases per replicate\n"
                 f"P(elim yr3): BU={bu['elim_by_yr3'].mean():.0%}, "
                 f"TD={td['elim_by_yr3'].mean():.0%}")
    ax.legend(fontsize=9, loc="upper right")
    ax.grid(alpha=0.3)
    fig.suptitle("Money plot: where the elimination payoff lives", y=1.02, fontsize=13)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)


def plot_calibration(calib: dict, out_path: str) -> None:
    sweep = calib["sweep"]
    rates = [d["importation_rate"] for d in sweep]
    p_elim = [d["p_elim_yr3"] for d in sweep]
    fig, ax = plt.subplots(figsize=(6.0, 3.8))
    ax.plot(rates, p_elim, "o-", color="#1f77b4")
    ax.axhline(0.8, color="grey", linestyle=":")
    ax.axvline(calib["selected_importation"], color="red", linestyle="--",
               label=f"selected = {calib['selected_importation']:.4f}")
    ax.set_xscale("log")
    ax.set_xlabel("importation rate")
    ax.set_ylabel("P(elim by yr 3), best-case arch")
    ax.set_title("Importation calibration")
    ax.legend(fontsize=9)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=140, bbox_inches="tight")
    plt.close(fig)
