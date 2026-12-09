"""Well-profile statistics: feature filtering, Z-scoring to control, MAP, paired tests.

The five functions below are copied, with their numerical code unchanged, from the
``hcs_analysis`` package of https://github.com/paucabar/incucyte-data-analysis at commit
``3e54dae`` (``filter.py``: ``filter_features``; ``aggregate.py``: ``normalize``;
``stats.py``: ``_bh_fdr``, ``compute_map``, ``run_stats``), which the paper analysis
imported. They are vendored so this repository runs on its own and stays pinned to the
code that produced the published numbers. Only docstrings were shortened.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats


def filter_features(
    df: pd.DataFrame,
    feature_cols: list[str],
    nan_thresh: float = 0.20,
    var_thresh: float = 1e-6,
) -> tuple[list[str], pd.DataFrame]:
    """Drop features with NaN fraction > nan_thresh, then those with variance < var_thresh.

    Returns (kept feature names in original order, table of excluded features with
    columns feature, nan_frac, variance, status).
    """
    nan_frac  = df[feature_cols].isna().mean()
    variances = df[feature_cols].var()

    records = []
    for col in feature_cols:
        nf  = float(nan_frac[col])
        var = float(variances[col])
        if nf > nan_thresh:
            reason = "high NaN fraction"
        elif var < var_thresh:
            reason = "low variance"
        else:
            reason = "kept"
        records.append({"feature": col, "nan_frac": nf, "variance": var, "status": reason})

    df_report   = pd.DataFrame(records)
    kept_cols   = df_report[df_report["status"] == "kept"]["feature"].tolist()
    excluded_df = df_report[df_report["status"] != "kept"].reset_index(drop=True)
    return kept_cols, excluded_df


def normalize(
    df: pd.DataFrame,
    feature_cols: list[str],
    control_label: str,
    condition_col: str = "condition",
) -> pd.DataFrame:
    """Z-score each feature to the control wells (mean, SD with ddof=1).

    Features whose control SD is <= 1e-10 are only mean-centred. Returns a copy.
    """
    df = df.copy()
    ctrl_mask = df[condition_col] == control_label
    ctrl_mean = df.loc[ctrl_mask, feature_cols].mean()
    ctrl_std  = df.loc[ctrl_mask, feature_cols].std(ddof=1)

    for c in feature_cols:
        mu, sigma = ctrl_mean[c], ctrl_std[c]
        df[c] = (df[c] - mu) / sigma if sigma > 1e-10 else df[c] - mu

    return df


def _bh_fdr(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction."""
    n = len(p_values)
    order = np.argsort(p_values)
    adj = p_values[order] * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def compute_map(
    df: pd.DataFrame,
    feature_cols: list[str],
    condition_col: str = "condition",
) -> tuple[float, float]:
    """Mean average precision of retrieving same-condition wells (condition-level MAP).

    For each well, the other wells are ranked by the Pearson correlation of their profiles
    (NaN filled with 0; each profile centred on its own mean, then cosine similarity), and
    the average precision of the same-condition wells is computed.

    Returns (map_score, random_baseline), where the baseline is the mean fraction of
    same-condition wells among the other wells.
    """
    X = df[feature_cols].fillna(0).values.astype(float)
    conditions = df[condition_col].values
    n = len(X)

    centered = X - X.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(centered, axis=1, keepdims=True)
    norms = np.where(norms < 1e-12, 1.0, norms)
    X_n = centered / norms
    corr = X_n @ X_n.T

    aps = []
    for i in range(n):
        sims = np.concatenate([corr[i, :i], corr[i, i + 1:]])
        other = np.concatenate([conditions[:i], conditions[i + 1:]])
        rel = (other == conditions[i]).astype(int)
        n_pos = rel.sum()
        if n_pos == 0:
            continue
        order = np.argsort(-sims)
        rel_s = rel[order]
        cum = np.cumsum(rel_s)
        prec = cum / np.arange(1, n)
        aps.append((prec * rel_s).sum() / n_pos)

    map_score = float(np.mean(aps))
    uniq, cnts = np.unique(conditions, return_counts=True)
    random_bl = float(np.mean((cnts - 1) / (n - 1)))
    return map_score, random_bl


def run_stats(
    df: pd.DataFrame,
    feature_cols: list[str],
    control_label: str,
    condition_col: str = "condition",
    sample_col: str = "sample",
) -> pd.DataFrame:
    """Two-sided paired t test of each non-control condition against control, per feature.

    Wells are first averaged per (sample, condition); samples are paired across
    conditions. BH-FDR is applied jointly over all features x conditions.

    Returns columns feature, condition, mean_diff (treatment - control), p_raw, q_bh,
    significant_q05, sorted by p_raw.
    """
    df_sample = (
        df.groupby([sample_col, condition_col])[feature_cols]
        .mean()
        .reset_index()
    )
    ctrl = df_sample[df_sample[condition_col] == control_label].set_index(sample_col)
    treatments = [c for c in df_sample[condition_col].unique() if c != control_label]

    records = []
    for feat in feature_cols:
        for treat in treatments:
            treat_df = df_sample[df_sample[condition_col] == treat].set_index(sample_col)
            paired = ctrl.index.intersection(treat_df.index)
            a = ctrl.loc[paired, feat].values
            b = treat_df.loc[paired, feat].values
            n = len(a)
            if n < 2:
                records.append({
                    "feature": feat, "condition": treat,
                    "mean_diff": np.nan, "p_raw": np.nan,
                })
                continue
            mean_diff = float(b.mean() - a.mean())
            try:
                _, p = scipy_stats.ttest_rel(a, b)
            except Exception:
                p = np.nan
            records.append({"feature": feat, "condition": treat,
                             "mean_diff": mean_diff, "p_raw": p})

    df_stats = pd.DataFrame(records)
    valid = df_stats["p_raw"].notna()
    df_stats["q_bh"] = np.nan
    if valid.any():
        df_stats.loc[valid, "q_bh"] = _bh_fdr(df_stats.loc[valid, "p_raw"].values)
    df_stats["significant_q05"] = df_stats["q_bh"] < 0.05
    return df_stats.sort_values("p_raw").reset_index(drop=True)
