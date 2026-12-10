"""End-to-end regression against the frozen paper outputs in reference/ (slow, needs the data).

Set NSC_CP_LOCAL_CONFIG to a local config (see config/local.example.yaml) whose data_root
holds the CellProfiler tables of the paper. The test writes into a temporary output folder
(never into paths.output_dir), runs `preprocess`, `analyse` and `pca`, and checks:

* well_profiles.csv, stats_vs_control.tsv, qc_excluded_features.tsv and
  replicate_map_score.txt are byte-identical to reference/;
* the counts quoted in the paper (reference/expected_counts.json), and that `analyse`
  writes no figures;
* PCA scores equal the reference within 1e-6 of each column's largest |value| (the
  default scikit-learn PCA solver is randomized and unseeded; exact identity is impossible).

Needs the `cell-analysis` environment (scikit-learn 1.8.0 for the published PCA signs) and
about 7 GB of free memory for the full-plate tables. Runtime about 3-5 min.
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
REF = REPO / "reference"

try:
    import pytest
    slow = pytest.mark.slow
    skip_without_data = pytest.mark.skipif(not os.environ.get("NSC_CP_LOCAL_CONFIG"),
                                           reason="set NSC_CP_LOCAL_CONFIG to run the regression")
except ImportError:  # tests/run_tests.py runs without pytest
    def slow(f):
        return f
    skip_without_data = slow


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


@slow
@skip_without_data
def test_paper_regression(tmp_path):
    from nsc_cellpainting import analysis, pca, preprocess
    from nsc_cellpainting.config import load_config

    local = os.environ["NSC_CP_LOCAL_CONFIG"]
    cfg = load_config([REPO / "config" / "paper_ctrl_bmp4.yaml", local],
                      {"paths": {"output_dir": str(tmp_path / "out")}})
    out = Path(cfg["paths"]["output_dir"])
    expected = json.loads((REF / "expected_counts.json").read_text(encoding="utf-8"))

    preprocess.run(cfg)
    qc = pd.read_csv(out / "qc" / "wells.tsv", sep="\t")
    assert qc["fields_kept"].sum() == expected["fields_kept"]
    assert qc["fields_acquired"].sum() == expected["fields_acquired"]
    assert qc["cells_kept"].sum() == expected["cells_kept"]
    assert _sha(out / "well_profiles.csv") == _sha(REF / "well_profiles.csv")

    analysis.run(cfg)
    assert not (out / "analysis" / "figures").exists()       # `analyse` writes tables only
    for name in ("stats_vs_control.tsv", "qc_excluded_features.tsv", "replicate_map_score.txt"):
        assert _sha(out / "analysis" / name) == _sha(REF / name), name
    summary = json.loads((out / "analysis" / "summary.json").read_text(encoding="utf-8"))
    for key in ("n_wells", "n_features_measured", "n_features_after_nan_variance_filter",
                "n_features_analysed", "n_features_analysed_by_compartment", "n_significant_q05",
                "n_up", "n_down", "mito_significant", "mito_tested", "mito_up", "cells_per_condition"):
        assert summary[key] == expected[key], key
    assert round(summary["map"], 3) == expected["map"]

    pca.run(cfg)
    new = pd.read_csv(out / "pca" / "pca_scores.csv")
    ref = pd.read_csv(REF / "pca_scores.csv")
    assert new[["Well", "Mouse", "Condition", "Technical well"]].equals(
        ref[["Well", "Mouse", "Condition", "Technical well"]])
    for col in ("PC1", "PC2", "PC1 % variance", "PC2 % variance"):
        scale = np.abs(ref[col]).max()
        assert np.abs(new[col] - ref[col]).max() <= 1e-6 * scale, col
    assert [round(v, 2) for v in new.loc[0, ["PC1 % variance", "PC2 % variance"]]] == \
        expected["pca_explained_variance_pct"]
