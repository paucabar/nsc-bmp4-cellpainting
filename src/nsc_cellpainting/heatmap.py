"""Heatmap of all significant features grouped by channel and feature type (paper Fig. 1C).

Rows: the 8 biological-replicate means (Control S1-S4, BMP4 S1-S4) of the Z-scored
profiles. Columns: every feature significant at q < 0.05, re-Z-scored across the 8 rows
(population SD) for display and clipped at +/-2.5. Columns are grouped by channel, in
acquisition order DNA, ConA, ActinWGA, Mito, then shape features (no channel).

Channel assignment: the FIRST channel named in the feature, so a colocalisation feature
such as ``..._ConA_Mito`` counts as ConA. This gives 85 Mito columns, whereas the text and
the source data count every feature that involves the Mito channel (99). Within a channel,
columns are ordered by feature type (thin bar above the heatmap; Haralick texture split into
sub-types), then by mean difference (BMP4 - Control), descending, as read from
stats_vs_control.tsv.

Two variants (``figures.heatmap.variants``): ``annotated`` (channel names with column counts,
condition colour bar) and ``journal`` (the design of the published Fig. 1C: channel names in
white on boxes in the channel colour, Vh/BMP4 row labels, no counts).
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .analysis import analyse_profiles, load_profiles
from .config import output_path
from .style import CONDITION_COLORS, save_figure

CHANNELS = [("DNA", "DNA"), ("ConA", "ConA"), ("ActinWGA", "ActinWGA"), ("Mito", "Mito"),
            (None, "Shape")]

# Feature type -> (legend label, colour); dict order = column order within a channel.
TYPES = {
    "intensity":   ("Intensity",                    "#F28E2B"),
    "radial":      ("Radial distribution",          "#59A14F"),
    "coloc":       ("Colocalisation",               "#FF9DA7"),
    "granularity": ("Granularity",                  "#EDC948"),
    "t_corr":      ("Texture correlation",          "#4E79A7"),
    "t_entropy":   ("Texture entropy",              "#B07AA1"),
    "t_info":      ("Texture information measures", "#76B7B2"),
    "t_homog":     ("Texture homogeneity (IDM, ASM)", "#A0CBE8"),
    "t_contrast":  ("Texture contrast & variance",  "#E15759"),
    "t_sumavg":    ("Texture sum average",          "#8CD17D"),
    "shape":       ("Size and shape",               "#FFBE7D"),
}
TEXTURE_SUBTYPE = {
    "Correlation": "t_corr",
    "Entropy": "t_entropy", "SumEntropy": "t_entropy", "DifferenceEntropy": "t_entropy",
    "InfoMeas1": "t_info", "InfoMeas2": "t_info",
    "InverseDifferenceMoment": "t_homog", "AngularSecondMoment": "t_homog",
    "Contrast": "t_contrast", "Variance": "t_contrast", "SumVariance": "t_contrast",
    "DifferenceVariance": "t_contrast",
    "SumAverage": "t_sumavg",
}
MODULE_TYPE = {"Intensity": "intensity", "RadialDistribution": "radial", "Correlation": "coloc",
               "Granularity": "granularity", "AreaShape": "shape"}

ZCLIP = 2.5
GAP = 12            # blank columns between channel blocks
FIGSIZE = (6.8 * 1.15, 2.3)
RC_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "legend.fontsize": 7, "axes.linewidth": 0.6,
    "pdf.fonttype": 42, "svg.fonttype": "none",
}
# Journal variant: sRGB of the published figure's CMYK colours (U.S. Web Coated (SWOP) v2,
# relative colorimetric).
CHANNEL_BOX_COLORS = {"DNA": "#6087C4", "ConA": "#70BF50", "ActinWGA": "#F89C33",
                      "Mito": "#AD519D", "Shape": "#737577"}
JOURNAL_COND_LABELS = {"Control": ("Vh", "#919CAF"), "BMP4": ("BMP4", "#9F66A9")}


def first_channel(feature: str) -> str | None:
    m = re.search(r"(DNA|ActinWGA|ConA|Mito)", feature)
    return m.group(1) if m else None


def feature_type(feature: str) -> str:
    parts = feature.split("_")
    module = parts[1]
    if module == "Texture":
        return TEXTURE_SUBTYPE[parts[2]]
    return MODULE_TYPE[module]


def draw(normalized: pd.DataFrame, features: list[str], stats: pd.DataFrame, journal: bool):
    """Build the heatmap figure. stats = stats_vs_control.tsv as written by `analyse`."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    sig = stats[(stats["condition"] == "BMP4") & stats["significant_q05"]].copy()
    sig["channel"] = sig["feature"].map(first_channel)
    sig["ftype"] = sig["feature"].map(feature_type)          # KeyError = unmapped feature type
    assert set(sig["feature"]) <= set(features)
    print(sig["ftype"].value_counts().to_string())

    # Rows: replicate means, Control 1-4 then BMP4 1-4
    reps = normalized.groupby(["condition", "sample"])[list(sig["feature"])].mean()
    order = [(c, s) for c in ["Control", "BMP4"] for s in sorted(normalized["sample"].unique())]
    reps = reps.loc[order]
    z = (reps - reps.mean()) / reps.std(ddof=0)

    # Columns: channel block -> feature type -> mean difference (descending)
    type_rank = {t: i for i, t in enumerate(TYPES)}
    blocks, col_types, mats, x = [], [], [], 0
    for key, label in CHANNELS:
        sub = sig[sig["channel"].isna()] if key is None else sig[sig["channel"] == key]
        sub = (sub.assign(_r=sub["ftype"].map(type_rank))
                  .sort_values(["_r", "mean_diff"], ascending=[True, False]))
        if x:
            mats.append(np.full((len(z), GAP), np.nan)); col_types += [None] * GAP; x += GAP
        mats.append(z[sub["feature"]].to_numpy())
        col_types += list(sub["ftype"])
        blocks.append((label, x, x + len(sub), len(sub)))
        x += len(sub)
    M = np.hstack(mats)
    print(f"{len(sig)} significant features; blocks: " + ", ".join(f"{b[0]} {b[3]}" for b in blocks))

    plt.rcParams.update(RC_STYLE)
    fig = plt.figure(figsize=FIGSIZE)
    gs = fig.add_gridspec(3, 3, height_ratios=[1.0, 0.45, 8], width_ratios=[0.25, 30, 0.45],
                          hspace=0.05, wspace=0.03)
    ax_l = fig.add_subplot(gs[0, 1])                # channel labels
    ax_t = fig.add_subplot(gs[1, 1])                # feature-type bar
    ax = fig.add_subplot(gs[2, 1])
    ax_c = fig.add_subplot(gs[2, 0])
    ax_cb = fig.add_subplot(gs[2, 2])
    xlim = (-0.5, M.shape[1] - 0.5)

    cmap = plt.get_cmap("RdBu_r").copy(); cmap.set_bad("white")
    im = ax.imshow(np.clip(M, -ZCLIP, ZCLIP), cmap=cmap, vmin=-ZCLIP, vmax=ZCLIP,
                   aspect="auto", interpolation="nearest")
    ax.axhline(3.5, color="white", lw=1.5)
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)

    tkeys = list(TYPES)
    tcmap = ListedColormap([TYPES[k][1] for k in tkeys]); tcmap.set_bad("white")
    tvals = np.array([[np.nan if t is None else tkeys.index(t) for t in col_types]], dtype=float)
    ax_t.imshow(tvals, cmap=tcmap, vmin=-0.5, vmax=len(tkeys) - 0.5, aspect="auto", interpolation="nearest")
    ax_t.set_xlim(xlim); ax_t.axis("off")

    ax_l.set_xlim(xlim); ax_l.set_ylim(0, 1); ax_l.axis("off")
    for label, x0, x1, n in blocks:
        if journal:
            ax_l.add_patch(plt.Rectangle((x0 - 0.5, 0.0), x1 - x0, 0.75,
                                         color=CHANNEL_BOX_COLORS[label], lw=0))
            ax_l.text((x0 + x1 - 1) / 2, 0.375, label, ha="center", va="center", color="white",
                      fontsize=7 if label == "Shape" else 8)
            continue
        ax_l.text((x0 + x1 - 1) / 2, 0.05, f"{label}\n({n})", ha="center", va="bottom", fontsize=8,
                  linespacing=1.0)

    rows = [c for c, _ in order]
    if journal:
        # Row labels only, in the condition colours (no condition bar).
        ax_c.set_ylim(len(rows) - 0.5, -0.5)
        ax_c.set_xlim(0, 1)
        ax_c.axis("off")
        for yc, cond in ((1.5, "Control"), (5.5, "BMP4")):
            text, col = JOURNAL_COND_LABELS[cond]
            ax_c.text(0.5, yc, text, rotation=90, ha="center", va="center", color=col, fontsize=9)
    else:
        ax_c.imshow(np.array([[0 if c == "Control" else 1] for c in rows]),
                    cmap=ListedColormap([CONDITION_COLORS["Control"], CONDITION_COLORS["BMP4"]]),
                    aspect="auto", interpolation="nearest")
        ax_c.set_xticks([])
        ax_c.set_yticks([1.5, 5.5])
        ax_c.set_yticklabels(["Control", "BMP4"], rotation=90, va="center")
        ax_c.tick_params(axis="y", length=0, pad=2)
        for s in ax_c.spines.values():
            s.set_visible(False)

    cb = fig.colorbar(im, cax=ax_cb, ticks=[-ZCLIP, 0, ZCLIP])
    cb.outline.set_linewidth(0.6)
    cb.set_label("Z-score", labelpad=1)

    used = [k for k in tkeys if k in set(sig["ftype"])]

    def legend_label(k):
        label = TYPES[k][0]
        return label.replace("Colocalisation", "Colocalization") if journal else label

    fig.legend(handles=[Patch(fc=TYPES[k][1], ec="none", label=legend_label(k)) for k in used],
               loc="upper center", bbox_to_anchor=(0.5, 0.07), ncol=4, frameon=False,
               handlelength=1.0, handleheight=0.8, handletextpad=0.4, columnspacing=1.2)
    return fig


def run(cfg: dict, overwrite: bool = False) -> None:
    """Write <output>/figures/<stem>.* for each configured variant."""
    res = analyse_profiles(load_profiles(output_path(cfg, "well_profiles.csv")), cfg)
    stats = pd.read_csv(output_path(cfg, "analysis", "stats_vs_control.tsv"), sep="\t")
    out_dir = output_path(cfg, "figures", "x").parent
    for variant, stem in cfg["figures"]["heatmap"]["variants"].items():
        if variant not in ("annotated", "journal"):
            raise SystemExit(f"unknown heatmap variant '{variant}' (annotated or journal)")
        import matplotlib.pyplot as plt
        fig = draw(res.normalized, res.features, stats, journal=(variant == "journal"))
        save_figure(fig, out_dir, stem, overwrite=overwrite)
        plt.close(fig)
