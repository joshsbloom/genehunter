"""Visualization functions (requires matplotlib)."""

from __future__ import annotations

from typing import Optional

import numpy as np


def _import_plt():
    try:
        import matplotlib.pyplot as plt
        return plt
    except ImportError:
        raise ImportError(
            "matplotlib is required for plotting. "
            "Install it with: pip install pygenehunter[plot]"
        )


def plot_scan(result, what=("lod", "npl", "info"), per_pedigree=False,
              threshold=None, ax=None):
    """Plot linkage scan results."""
    plt = _import_plt()
    if isinstance(what, str):
        what = [what]

    df = result.total
    if not df or not df.get("lod_score"):
        print("No results to plot.")
        return

    is_sp = "marker" in df
    n_panels = len(what)

    if ax is None:
        fig, axes = plt.subplots(n_panels, 1, figsize=(10, 3 * n_panels), squeeze=False)
        axes = axes[:, 0]
    else:
        axes = [ax] * n_panels
        fig = ax.figure

    xvals = list(range(1, len(df["lod_score"]) + 1)) if is_sp else df["position"]

    for i, panel in enumerate(what):
        a = axes[i]
        if panel == "lod":
            yvals = df["lod_score"]
            ylabel, title = "LOD Score", "LOD Score"
        elif panel == "npl":
            yvals = df["npl_score"]
            ylabel, title = "NPL Score", "NPL Score"
        else:
            yvals = df["information"]
            ylabel, title = "Information Content", "Information Content"

        if is_sp:
            a.bar(xvals, yvals, color="steelblue")
            a.set_xticks(xvals)
            a.set_xticklabels(df.get("marker", xvals), rotation=90, fontsize=6)
        else:
            a.plot(xvals, yvals, lw=2, color="steelblue")

        a.set_ylabel(ylabel)
        a.set_title(title)
        if threshold is not None and panel == "lod":
            a.axhline(threshold, color="red", ls="--")
        if panel == "lod":
            a.axhline(0, color="gray", ls=":")

    plt.tight_layout()
    return fig


def plot_hmm(result, what="entropy", n_top=5, ax=None):
    """Plot Lander-Green HMM results."""
    plt = _import_plt()
    n_markers = len(result.markers)

    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 4))
    else:
        fig = ax.figure

    if what == "entropy":
        eff = np.zeros(n_markers)
        for m in range(n_markers):
            p = result.posterior[m]
            p = p[p > 0]
            eff[m] = np.exp(-np.sum(p * np.log(p)))
        ax.bar(range(n_markers), eff, color="steelblue")
        ax.set_xticks(range(n_markers))
        ax.set_xticklabels(result.markers, rotation=90, fontsize=6)
        ax.set_ylabel("Effective # of states")
        ax.set_title("Posterior entropy")
        ax.axhline(result.n_states, ls="--", color="red")

    elif what == "top_states":
        top_mat = np.zeros((n_top, n_markers))
        for m in range(n_markers):
            p = result.posterior[m]
            top_idx = np.argsort(p)[-n_top:][::-1]
            top_mat[:, m] = p[top_idx]
        bottom = np.zeros(n_markers)
        for k in range(n_top):
            ax.bar(range(n_markers), top_mat[k], bottom=bottom, label=f"State {k + 1}")
            bottom += top_mat[k]
        ax.set_ylabel("Cumulative probability")
        ax.set_title(f"Top {n_top} state probabilities")

    elif what == "emission_sparsity":
        sparsity = np.array([np.sum(result.emission[m] > 0) / result.n_states
                             for m in range(n_markers)])
        ax.bar(range(n_markers), sparsity, color="darkorange")
        ax.set_xticks(range(n_markers))
        ax.set_xticklabels(result.markers, rotation=90, fontsize=6)
        ax.set_ylabel("Fraction non-zero")
        ax.set_title("Emission sparsity")

    plt.tight_layout()
    return fig


def plot_haploid_hmm(result, what="haplotypes", progeny_idx=None, ax=None):
    """Plot haploid HMM results."""
    plt = _import_plt()

    if what == "haplotypes":
        n_show = min(result.n_progeny, 40)
        if progeny_idx is None:
            progeny_idx = list(range(n_show))
        mat = result.viterbi[progeny_idx]

        if ax is None:
            fig, ax = plt.subplots(figsize=(10, max(4, len(progeny_idx) * 0.2)))
        else:
            fig = ax.figure

        from matplotlib.colors import ListedColormap
        cmap = ListedColormap(["steelblue", "firebrick"])
        ax.imshow(mat, aspect="auto", cmap=cmap, vmin=1, vmax=2,
                  interpolation="nearest")
        ax.set_xlabel("Marker")
        ax.set_ylabel("Progeny")
        ax.set_title("Haplotype assignments (blue = A, red = B)")

    elif what == "crossover_map":
        xo = result.crossover_map["crossover_rate"]
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 4))
        else:
            fig = ax.figure
        ax.bar(range(len(xo)), xo, color="darkorange")
        ax.axhline(np.mean(xo), color="red", ls="--")
        ax.set_ylabel("Rate")
        ax.set_title("Crossover rate per interval")

    elif what == "theta":
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 4))
        else:
            fig = ax.figure
        ax.plot(range(len(result.theta)), result.theta, "o-", color="steelblue")
        ax.axhline(result.theta.mean(), color="red", ls="--")
        ax.set_xlabel("Interval")
        ax.set_ylabel(r"$\theta$")
        ax.set_title("Estimated recombination fractions")

    elif what == "ll_trace":
        if ax is None:
            fig, ax = plt.subplots(figsize=(10, 4))
        else:
            fig = ax.figure
        if len(result.ll_trace) < 2:
            print("No EM iterations to plot.")
            return fig
        ax.plot(range(1, len(result.ll_trace) + 1), result.ll_trace, "o-",
                color="steelblue")
        ax.set_xlabel("EM iteration")
        ax.set_ylabel("Log-likelihood")
        ax.set_title("EM convergence")

    plt.tight_layout()
    return fig
