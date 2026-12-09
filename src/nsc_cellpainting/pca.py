"""PCA of the analysed, Z-scored well profiles (paper Fig. 1B) and the scores table.

The features (2,341 in the paper) are standardised across wells (missing values -> 0) and
projected on the first two principal components with scikit-learn's ``PCA(n_components=2)``.

Reproducibility note: for a 16 x 2,341 matrix scikit-learn's default ``svd_solver='auto'``
selects the randomized solver without a fixed seed, so scores differ between runs by about
1e-9 to 1e-6 (absolute; scores range about +/-60). Component signs and the explained
variance are stable. The paper call is kept unchanged; see README "Known quirks".
"""

from __future__ import annotations

import pandas as pd

from .analysis import analyse_profiles, load_profiles
from .config import output_path
from .style import CONDITION_COLORS, save_figure

REPLICATE_MARKER = {"S1": "o", "S2": "s", "S3": "^", "S4": "D"}
RC_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "svg.fonttype": "none",
}


def pca_scores(normalized: pd.DataFrame, features: list[str]):
    """Return (wells reset to a 0..n-1 index, 2-column scores, explained variance ratio)."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler

    wells = normalized.reset_index(drop=True)
    X = StandardScaler().fit_transform(wells[features].fillna(0).values)
    pca = PCA(n_components=2)
    coords = pca.fit_transform(X)
    return wells, coords, pca.explained_variance_ratio_


def plot_pca(wells: pd.DataFrame, coords, ev, conditions: list[str]):
    """Scatter of PC1/PC2: colour = condition, marker = biological replicate; equal axis scale."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    markers = REPLICATE_MARKER
    if set(wells["sample"]) != set(markers):
        raise ValueError(f"marker table expects samples {sorted(markers)}, found "
                         f"{sorted(wells['sample'].unique())}")
    colors = {c: CONDITION_COLORS[c] for c in conditions}

    plt.rcParams.update(RC_STYLE)
    fig, ax = plt.subplots(figsize=(2.4, 2.0))
    for cond, color in colors.items():
        for rep, mk in markers.items():
            m = ((wells["condition"] == cond) & (wells["sample"] == rep)).values
            ax.scatter(coords[m, 0], coords[m, 1], marker=mk, s=24, facecolor=color,
                       edgecolor="black", lw=0.5, zorder=3)
    ax.axhline(0, color="0.85", lw=0.5, zorder=0)
    ax.axvline(0, color="0.85", lw=0.5, zorder=0)
    ax.set_aspect("equal", adjustable="datalim")
    ax.margins(0.1)
    ax.set_xlabel(f"PC1 ({ev[0]:.0%})")
    ax.set_ylabel(f"PC2 ({ev[1]:.0%})")

    cond_handles = [Patch(fc=c, ec="black", lw=0.5, label=k) for k, c in colors.items()]
    rep_handles = [Line2D([], [], ls="none", marker=mk, mfc="white", mec="black", ms=4.5,
                          label=f"Replicate {rep[1]}") for rep, mk in markers.items()]
    leg = ax.legend(handles=cond_handles, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.0),
                    handlelength=1.0, handletextpad=0.4, borderaxespad=0)
    ax.add_artist(leg)
    ax.legend(handles=rep_handles, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 0.66),
              handletextpad=0.2, borderaxespad=0)
    return fig


def run(cfg: dict, overwrite: bool = False) -> None:
    """Write <output>/pca/pca_scores.csv and <output>/figures/pca_control_bmp4.*."""
    out_csv = output_path(cfg, "pca", "pca_scores.csv")
    if out_csv.exists() and not overwrite:
        raise SystemExit(f"{out_csv} exists; use --overwrite to replace it")
    res = analyse_profiles(load_profiles(output_path(cfg, "well_profiles.csv")), cfg)
    wells, coords, ev = pca_scores(res.normalized, res.features)
    print(f"{len(res.features)} features, {len(wells)} wells; PC1 {ev[0]:.1%}, PC2 {ev[1]:.1%}")

    fig = plot_pca(wells, coords, ev, cfg["experiment"]["conditions"])
    save_figure(fig, output_path(cfg, "figures", "x").parent, cfg["figures"]["pca"]["stem"],
                overwrite=overwrite)

    out = pd.DataFrame({
        "Well": wells["Well"],
        "Mouse": wells["sample"],
        "Condition": wells["condition"],
        "Technical well": wells["replicate"],
        "PC1": coords[:, 0],
        "PC2": coords[:, 1],
    })
    out["PC1 % variance"] = 100 * ev[0]
    out["PC2 % variance"] = 100 * ev[1]
    out["n features"] = len(res.features)
    out.to_csv(out_csv, index=False)
    print(f"Saved {out_csv}")
