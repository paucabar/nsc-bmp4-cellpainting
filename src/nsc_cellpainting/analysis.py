"""Well profiles -> filtered, Z-scored features -> MAP and paired tests against control.

Steps (paper settings in brackets; numerical code as in archive/paper_snapshot_2026-12/
Results/analysis_cellpainting.py):

1. Feature QC: drop features with > ``max_nan_frac`` missing wells [0.20], then those with
   variance < ``min_variance`` across wells [1e-6]  (3,347 -> 3,136 in the paper).
2. Z-score every feature to the control wells (control mean and SD; mean-centring only if
   the control SD is ~0); infinite values -> NaN.
3. Reproducibility filter: drop features whose within-condition SD (Z units) exceeds
   ``max_within_condition_sd`` in any condition [2.0]  (-> 2,341).
4. MAP of condition-level replicate retrieval.
5. Two-sided paired t test per feature, wells averaged per biological replicate
   (``sample``), BH correction over all features x treatment conditions; q < 0.05.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from . import profiles
from .config import output_path

META_COLS = {"Well", "sample", "condition", "replicate", "cell_count"}
CHANNELS = ["ActinWGA", "ConA", "DNA", "Mito"]
COMPARTMENT_COLORS = {"Nuclei": "#2C3E50", "Cells": "#27AE60", "Cytoplasm": "#E67E22",
                      "n/a": "#BDC3C7"}


@dataclass
class ProfileAnalysis:
    """Result of :func:`analyse_profiles`."""
    wells: pd.DataFrame            # well profiles as read
    features_all: list[str]        # numeric feature columns
    excluded: pd.DataFrame         # step 1 exclusions (feature, nan_frac, variance, status)
    features_qc: list[str]         # after step 1
    normalized: pd.DataFrame       # wells, features_qc Z-scored to control
    within_sd: pd.DataFrame        # step 3: within-condition SD per feature (rows = conditions)
    features: list[str]            # after step 3 (analysed features)
    map_score: float
    map_baseline: float
    stats: pd.DataFrame            # step 5


def load_profiles(path: str | Path) -> pd.DataFrame:
    return pd.read_csv(path, low_memory=False)


def select_features(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns
            if c not in META_COLS and pd.api.types.is_numeric_dtype(df[c])]


def analyse_profiles(wells: pd.DataFrame, cfg: dict) -> ProfileAnalysis:
    """Run steps 1-5 on a well-profile table (see module docstring)."""
    a = cfg["analysis"]
    control = cfg["experiment"]["control"]
    features_all = select_features(wells)
    features_qc, excluded = profiles.filter_features(wells, features_all,
                                                     a["max_nan_frac"], a["min_variance"])
    normalized = profiles.normalize(wells, features_qc, control)
    # Near-zero control SD on features that vary elsewhere can give +/-inf Z-scores.
    normalized[features_qc] = normalized[features_qc].replace([np.inf, -np.inf], np.nan)

    within_sd = normalized.groupby("condition")[features_qc].std(ddof=1)
    if a.get("max_within_condition_sd") is not None:
        max_sd = within_sd.max()      # worst condition per feature
        features = max_sd[max_sd <= a["max_within_condition_sd"]].index.tolist()
    else:
        features = list(features_qc)

    map_score, map_baseline = profiles.compute_map(normalized, features)
    stats = profiles.run_stats(normalized, features, control)
    return ProfileAnalysis(wells, features_all, excluded, features_qc, normalized, within_sd,
                           features, map_score, map_baseline, stats)


# ── Feature annotation ────────────────────────────────────────────────────────

def compartment_of(feature: str) -> str:
    return feature.split("_")[0] if "_" in feature else "Other"


def module_of(feature: str) -> str:
    """CellProfiler measurement module, e.g. Cells_Texture_... -> Texture."""
    parts = feature.split("_")
    return parts[1] if len(parts) > 1 else "Other"


def channel_of(feature: str) -> str:
    """The single channel named in a feature; 'multi' (colocalisation) or 'none'."""
    hits = [ch for ch in CHANNELS if ch in feature.split("_")]
    return hits[0] if len(hits) == 1 else ("multi" if hits else "none")


def is_mito_feature(feature: str) -> bool:
    """Any feature computed on the Mito channel, including Mito colocalisation."""
    return "_Mito" in feature or feature.endswith("_Mito")


def summarise(res: ProfileAnalysis, treatment: str) -> dict:
    """Counts reported in the paper (BMP4 vs Control)."""
    st = res.stats[res.stats["condition"] == treatment]
    sig = st[st["significant_q05"]]
    mito_cols = [c for c in res.features if is_mito_feature(c)]
    m = st[st["feature"].isin(mito_cols)]
    m_sig = m[m["significant_q05"]]
    tex = sig[sig["feature"].map(module_of) == "Texture"]
    return {
        "n_wells": int(len(res.wells)),
        "wells_per_condition": {k: int(v) for k, v in res.wells["condition"].value_counts().items()},
        "cells_per_condition": {k: int(v) for k, v in
                                res.wells.groupby("condition")["cell_count"].sum().items()},
        "n_features_measured": len(res.features_all),
        "n_features_after_nan_variance_filter": len(res.features_qc),
        "n_features_analysed": len(res.features),
        "n_features_analysed_by_compartment": {k: int(v) for k, v in
                                               pd.Series(res.features).map(compartment_of)
                                               .value_counts().sort_index().items()},
        "map": round(res.map_score, 6),
        "map_random_baseline": round(res.map_baseline, 6),
        "treatment": treatment,
        "n_significant_q05": int(len(sig)),
        "n_up": int((sig["mean_diff"] > 0).sum()),
        "n_down": int((sig["mean_diff"] < 0).sum()),
        "significant_by_module": {k: int(v) for k, v in sig["feature"].map(module_of)
                                  .value_counts().items()},
        "significant_texture_by_channel": {k: int(v) for k, v in tex["feature"].map(channel_of)
                                           .value_counts().items()},
        "mito_significant": int(len(m_sig)),
        "mito_tested": int(len(m)),
        "mito_up": int((m_sig["mean_diff"] > 0).sum()),
        "mito_significant_by_module": {k: int(v) for k, v in m_sig["feature"].map(module_of)
                                       .value_counts().items()},
    }


# ── Supporting figure ─────────────────────────────────────────────────────────

def plot_ranked_stats(stats: pd.DataFrame, treatment: str, control: str, out_path: Path,
                      title: str, n_top: int) -> None:
    """Top-n up/down effects, bars coloured by compartment, ✱ = q < 0.05.

    stats must carry the global q values (BH over all analysed features), so the
    significance count in the title matches stats_vs_control.tsv.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt

    full = stats[stats["condition"] == treatment].dropna(subset=["mean_diff"])
    sub = (pd.concat([full.nsmallest(n_top, "mean_diff"), full.nlargest(n_top, "mean_diff")])
           .drop_duplicates().sort_values("mean_diff"))
    colors = [COMPARTMENT_COLORS.get(f.split("_")[0], "#BDC3C7") for f in sub["feature"]]

    fig, ax = plt.subplots(figsize=(10, max(8, n_top * 0.5)))
    ax.barh(range(len(sub)), sub["mean_diff"].values, color=colors, height=0.75)
    for i, (sig, md) in enumerate(zip(sub["significant_q05"], sub["mean_diff"])):
        if sig:
            ax.text(md + (0.05 if md >= 0 else -0.05), i, "✱", va="center",
                    ha="left" if md >= 0 else "right", fontsize=9, fontweight="bold")
    ax.set_yticks(range(len(sub)))
    ax.set_yticklabels(sub["feature"].str[:60].values, fontsize=7)
    ax.axvline(0, color="black", linewidth=0.7)
    ax.set_xlabel(f"Mean difference (Z-score, {treatment} − {control})", fontsize=9)
    ax.set_title(f"{treatment}  —  top {n_top} up/down  "
                 f"({int(full['significant_q05'].sum())}/{len(full)} significant at q<0.05)",
                 fontsize=9)
    ax.legend(handles=[mpatches.Patch(color=c, label=l)
                       for l, c in COMPARTMENT_COLORS.items() if l != "n/a"],
              title="Compartment", fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.suptitle(title, fontsize=11, y=1.01)
    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight")
    plt.close(fig)


# ── Step entry point ──────────────────────────────────────────────────────────

def run(cfg: dict, overwrite: bool = False) -> ProfileAnalysis:
    """Write the analysis tables to <output>/analysis/ and ranked-statistics PDFs."""
    outs = {
        "stats": output_path(cfg, "analysis", "stats_vs_control.tsv"),
        "excluded": output_path(cfg, "analysis", "qc_excluded_features.tsv"),
        "map": output_path(cfg, "analysis", "replicate_map_score.txt"),
        "features": output_path(cfg, "analysis", "features_analysed.tsv"),
        "summary": output_path(cfg, "analysis", "summary.json"),
    }
    for p in outs.values():
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")

    control = cfg["experiment"]["control"]
    treatment = cfg["experiment"]["treatment"]
    res = analyse_profiles(load_profiles(output_path(cfg, "well_profiles.csv")), cfg)

    res.excluded.to_csv(outs["excluded"], sep="\t", index=False)
    res.stats.to_csv(outs["stats"], sep="\t", index=False, float_format="%.6g")
    outs["map"].write_text(
        f"MAP (condition-level): {res.map_score:.3f}  (random baseline ≈ {res.map_baseline:.2f})\n"
        f"  n_wells={len(res.normalized)}, n_features={len(res.features)}", encoding="utf-8")
    max_sd = res.within_sd[res.features_qc].max()
    pd.DataFrame({"feature": res.features_qc,
                  "max_within_condition_sd": max_sd.values,
                  "analysed": [f in set(res.features) for f in res.features_qc]}) \
        .to_csv(outs["features"], sep="\t", index=False, float_format="%.6g")

    summary = summarise(res, treatment)
    outs["summary"].write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    mito = [c for c in res.features if is_mito_feature(c)]
    morph = [c for c in res.features if "AreaShape_" in c]
    # Plot from the table as written (6 significant digits), as the paper scripts did.
    stats_tsv = pd.read_csv(outs["stats"], sep="\t")
    for subset, name, title, n_top in [
        (res.features, "stats_ranked.pdf", "All features — ranked statistics", 30),
        (mito, "mito_stats_ranked.pdf", "MitoTracker features — ranked statistics", 30),
        (morph, "morphology_stats_ranked.pdf",
         "Morphology (AreaShape) features — ranked statistics", 10),
    ]:
        plot_ranked_stats(stats_tsv[stats_tsv["feature"].isin(subset)], treatment, control,
                          output_path(cfg, "analysis", "figures", name), title, n_top)

    print(f"Features: {summary['n_features_measured']} -> {summary['n_features_after_nan_variance_filter']}"
          f" (NaN/variance) -> {summary['n_features_analysed']} (reproducibility)")
    print(f"MAP {res.map_score:.3f} (random baseline {res.map_baseline:.2f})")
    print(f"{treatment} vs {control}: {summary['n_significant_q05']} / {summary['n_features_analysed']}"
          f" significant (q < 0.05), {summary['n_up']} up, {summary['n_down']} down; "
          f"Mito {summary['mito_significant']} / {summary['mito_tested']}")
    print(f"Saved tables in {outs['stats'].parent}")
    return res
