"""Fast unit tests (no data needed). Run: python -m pytest tests  or  python tests/run_tests.py"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as scipy_stats

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from nsc_cellpainting import analysis, profiles  # noqa: E402
from nsc_cellpainting.config import load_config  # noqa: E402
from nsc_cellpainting.plate import load_plate_map, well_label  # noqa: E402
from nsc_cellpainting.preprocess import is_feature  # noqa: E402
from nsc_cellpainting.segmentation_benchmark import field_of, summarise  # noqa: E402


# ── plate / naming ────────────────────────────────────────────────────────────

def test_well_label():
    assert well_label(1, 1) == "A1"
    assert well_label(4, 2) == "D2"
    assert well_label(8.0, 10.0) == "H10"


def test_paper_plate_map():
    pm = load_plate_map(REPO / "data" / "plate_map_ctrl_bmp4.csv")
    assert len(pm) == 16
    assert pm.groupby("condition").size().to_dict() == {"BMP4": 8, "Control": 8}
    # rows A/E = S1 ... D/H = S4; columns 1-2 = technical replicates
    for _, r in pm.iterrows():
        row = "ABCDEFGH".index(r["well"][0])
        assert r["sample"] == f"S{row % 4 + 1}"
        assert r["condition"] == ("Control" if row < 4 else "BMP4")
        assert int(r["well"][1:]) == r["replicate"]


def test_field_of():
    assert field_of("130526_NSC_Cellpainting - R01-C06-F20_Projected-Max Intensity") == ("A6", 20)
    assert field_of("x R05-C01-F0_y") == ("E1", 0)


def test_is_feature():
    assert is_feature("AreaShape_Area")
    for c in ["ImageNumber", "ObjectNumber", "Parent_Cells", "Children_Nuclei_Count",
              "Location_Center_X", "Metadata_Well", "ImageQuality_PowerLogLogSlope_DNA"]:
        assert not is_feature(c)


# ── vendored statistics ───────────────────────────────────────────────────────

def test_bh_matches_reference_values():
    p = np.array([0.01, 0.04, 0.03, 0.20])
    # BH: sorted p 0.01, 0.03, 0.04, 0.20 -> 0.04, 0.0533, 0.0533, 0.20
    np.testing.assert_allclose(profiles._bh_fdr(p), [0.04, 0.16 / 3, 0.16 / 3, 0.20])


def test_normalize_zscores_to_control():
    df = pd.DataFrame({"condition": ["C", "C", "C", "T"], "f": [1.0, 2.0, 3.0, 5.0],
                       "const": [4.0, 4.0, 4.0, 6.0]})
    z = profiles.normalize(df, ["f", "const"], "C")
    np.testing.assert_allclose(z["f"], [-1, 0, 1, 3])
    np.testing.assert_allclose(z["const"], [0, 0, 0, 2])     # SD 0 -> mean-centred only


def test_filter_features():
    df = pd.DataFrame({"a": [1.0, 2.0, 3.0, 4.0, 5.0], "nan": [1.0, np.nan, np.nan, 2.0, 3.0],
                       "flat": [1.0] * 5})
    kept, excl = profiles.filter_features(df, ["a", "nan", "flat"], 0.20, 1e-6)
    assert kept == ["a"]
    assert dict(zip(excl["feature"], excl["status"])) == {"nan": "high NaN fraction",
                                                          "flat": "low variance"}


def test_run_stats_is_paired_t_on_sample_means():
    rng = np.random.default_rng(0)
    rows = []
    for s in ["S1", "S2", "S3", "S4"]:
        for cond, shift in (("Control", 0.0), ("BMP4", 1.0)):
            for rep in (1, 2):
                rows.append({"sample": s, "condition": cond, "replicate": rep,
                             "f": rng.normal(shift, 0.3)})
    df = pd.DataFrame(rows)
    st = profiles.run_stats(df, ["f"], "Control")
    means = df.groupby(["sample", "condition"])["f"].mean().unstack()
    expected = scipy_stats.ttest_rel(means["Control"], means["BMP4"]).pvalue
    assert st.loc[0, "p_raw"] == expected
    assert np.isclose(st.loc[0, "mean_diff"], means["BMP4"].mean() - means["Control"].mean())


def test_compute_map_perfect_separation():
    X = np.array([[1, 0, 0], [1.1, 0, 0], [0, 1, 0], [0, 1.1, 0]], dtype=float)
    df = pd.DataFrame(X, columns=["a", "b", "c"])
    df["condition"] = ["C", "C", "T", "T"]
    score, baseline = profiles.compute_map(df, ["a", "b", "c"])
    assert score == 1.0
    assert np.isclose(baseline, 1 / 3)


# ── analysis on a toy profile table ───────────────────────────────────────────

def _toy_cfg():
    return {"experiment": {"control": "Control", "treatment": "BMP4", "conditions": ["Control", "BMP4"]},
            "analysis": {"max_nan_frac": 0.2, "min_variance": 1e-6, "max_within_condition_sd": 2.0}}


def test_analyse_profiles_toy():
    rng = np.random.default_rng(1)
    rows = []
    for s in ["S1", "S2", "S3", "S4"]:
        for cond in ("Control", "BMP4"):
            for rep in (1, 2):
                rows.append({"Well": f"{s}{cond}{rep}", "sample": s, "condition": cond, "replicate": rep,
                             "cell_count": 100,
                             "Cells_Intensity_MeanIntensity_Mito": rng.normal(1 if cond == "BMP4" else 0, 0.1),
                             "Cells_AreaShape_Area": rng.normal(100, 1),
                             "Cells_Flat": 1.0})
    wells = pd.DataFrame(rows)
    res = analysis.analyse_profiles(wells, _toy_cfg())
    assert "Cells_Flat" not in res.features_qc
    assert set(res.features) <= set(res.features_qc)
    s = analysis.summarise(res, "BMP4")
    assert s["mito_tested"] == 1 and s["n_wells"] == 16


def test_analyse_writes_tables_only(tmp_path):
    rng = np.random.default_rng(2)
    rows = [{"Well": f"{s}{cond}{rep}", "sample": s, "condition": cond, "replicate": rep,
             "cell_count": 100, "Cells_Intensity_MeanIntensity_Mito": rng.normal(0, 1),
             "Cells_AreaShape_Area": rng.normal(100, 1)}
            for s in ["S1", "S2", "S3", "S4"] for cond in ("Control", "BMP4") for rep in (1, 2)]
    out = tmp_path / "out"
    out.mkdir()
    pd.DataFrame(rows).to_csv(out / "well_profiles.csv", index=False)
    cfg = _toy_cfg()
    cfg["paths"] = {"output_dir": str(out)}
    analysis.run(cfg)
    written = sorted(p.relative_to(out / "analysis").as_posix()
                     for p in (out / "analysis").rglob("*"))
    assert written == ["features_analysed.tsv", "qc_excluded_features.tsv",
                       "replicate_map_score.txt", "stats_vs_control.tsv", "summary.json"]


def test_feature_annotation():
    f = "Cytoplasm_Correlation_Manders_ConA_Mito"
    assert analysis.module_of(f) == "Correlation"
    assert analysis.channel_of(f) == "multi"
    assert analysis.is_mito_feature(f)
    assert analysis.channel_of("Nuclei_Texture_Entropy_DNA_10_00_256") == "DNA"
    from nsc_cellpainting.heatmap import feature_type, first_channel
    assert first_channel(f) == "ConA"            # heatmap convention (85 vs 99 Mito)
    assert feature_type("Nuclei_Texture_Entropy_DNA_10_00_256") == "t_entropy"
    assert feature_type("Cells_AreaShape_Area") == "shape"


# ── benchmark summary ─────────────────────────────────────────────────────────

def test_benchmark_summary_mean_of_threshold_means():
    rows = pd.DataFrame({"Image_Name": ["a", "b", "a", "b"], "Threshold": [0.5, 0.5, 0.9, 0.9],
                         "F1": [1.0, 0.0, 0.5, 0.5], "Precision": [1, 1, 1, 1], "Recall": [0, 0, 0, 0]})
    s = summarise(rows)
    assert s["F1"] == 0.5 and s["n_images"] == 2


# ── config ────────────────────────────────────────────────────────────────────

def test_config_paths(tmp_path):
    local = tmp_path / "local.yaml"
    local.write_text("paths:\n  data_root: data\n  output_dir: out\n", encoding="utf-8")
    cfg = load_config([REPO / "config" / "paper_ctrl_bmp4.yaml", local])
    assert Path(cfg["paths"]["data_root"]) == (tmp_path / "data").resolve()
    assert Path(cfg["paths"]["output_dir"]) == (tmp_path / "out").resolve()
    assert Path(cfg["paths"]["measurements_dir"]) == (tmp_path / "data" / "measurements").resolve()
    assert Path(cfg["plate_map"]) == (REPO / "data" / "plate_map_ctrl_bmp4.csv").resolve()
    # paper parameters
    assert cfg["analysis"] == {"max_nan_frac": 0.2, "min_variance": 1e-6, "max_within_condition_sd": 2.0}


# ── preprocess on synthetic CellProfiler tables ───────────────────────────────

def _write_tables(folder: Path):
    """Two wells (A1 Control S1, E1 BMP4 S1), 2 fields each; one empty field."""
    img = pd.DataFrame({"ImageNumber": [1, 2, 3, 4], "Metadata_Row": [1, 1, 5, 5],
                        "Metadata_Col": [1, 1, 1, 1], "Count_Cells": [2, 0, 1, 1],
                        "PathName_DNA": ["/x"] * 4})
    img.to_csv(folder / "T_Image.csv", index=False)
    cells = pd.DataFrame({"ImageNumber": [1, 1, 3, 4], "ObjectNumber": [1, 2, 1, 1],
                          "Metadata_Row": [1, 1, 5, 5], "Metadata_Col": [1, 1, 1, 1],
                          "Children_Nuclei_Count": [1, 2, 1, 1],
                          "AreaShape_Area": [10.0, 99.0, 30.0, 50.0]})
    cells.to_csv(folder / "T_Cells.csv", index=False)
    nuclei = pd.DataFrame({"ImageNumber": [1, 1, 1, 3, 4], "ObjectNumber": [1, 2, 3, 1, 1],
                           "Parent_Cells": [1, 2, 2, 1, 1], "AreaShape_Area": [1.0, 9.0, 9.0, 3.0, 5.0]})
    nuclei.to_csv(folder / "T_Nuclei.csv", index=False)
    cyto = pd.DataFrame({"ImageNumber": [1, 1, 3, 4], "ObjectNumber": [1, 2, 1, 1],
                         "AreaShape_Area": [9.0, 90.0, 27.0, 45.0]})
    cyto.to_csv(folder / "T_Cytoplasm.csv", index=False)


def _toy_preprocess_cfg(tmp_path: Path, measurements: Path) -> dict:
    pm = tmp_path / "pm.csv"
    pm.write_text("well,sample,condition,replicate\nA1,S1,Control,1\nE1,S1,BMP4,1\n", encoding="utf-8")
    return {"paths": {"measurements_dir": str(measurements), "measurement_prefix": "T_",
                      "output_dir": str(tmp_path / "out")},
            "plate_map": str(pm),
            "preprocess": {"focus_threshold": None, "filter_zero_cell_fields": True,
                           "max_cells_per_field": None, "nuclei_per_cell": 1, "aggregation": "mean",
                           "min_cells_per_well": 1, "float_format": "%.6g"}}


def test_preprocess_toy(tmp_path):
    from nsc_cellpainting import preprocess
    m = tmp_path / "m"; m.mkdir()
    _write_tables(m)
    df = preprocess.run(_toy_preprocess_cfg(tmp_path, m))
    df = df.set_index("Well")
    assert df.loc["A1", "cell_count"] == 1              # the 2-nucleus cell is dropped
    assert df.loc["A1", "Cells_AreaShape_Area"] == 10.0
    assert df.loc["A1", "Nuclei_AreaShape_Area"] == 1.0
    assert df.loc["E1", "Cells_AreaShape_Area"] == 40.0
    assert df.loc["E1", "Cytoplasm_AreaShape_Area"] == 36.0
    qc = pd.read_csv(tmp_path / "out" / "qc" / "wells.tsv", sep="\t").set_index("well")
    assert qc.loc["A1", "fields_acquired"] == 2 and qc.loc["A1", "fields_kept"] == 1


def test_export_measurements_round_trip(tmp_path):
    from nsc_cellpainting import measurements_export, preprocess
    m = tmp_path / "m"; m.mkdir()
    _write_tables(m)
    # add a well that is not in the plate map
    img = pd.read_csv(m / "T_Image.csv")
    img.loc[len(img)] = [5, 1, 5, 3, "/x"]
    img.to_csv(m / "T_Image.csv", index=False)
    cfg = _toy_preprocess_cfg(tmp_path, m)
    measurements_export.run(cfg)
    sub = tmp_path / "out" / "measurements_subset"
    assert "PathName_DNA" not in pd.read_csv(sub / "T_Image.csv").columns
    assert 5 not in set(pd.read_csv(sub / "T_Image.csv")["ImageNumber"])
    full = preprocess.run(cfg)
    cfg2 = json.loads(json.dumps(cfg))
    cfg2["paths"]["measurements_dir"] = str(sub)
    cfg2["paths"]["output_dir"] = str(tmp_path / "out2")
    pd.testing.assert_frame_equal(preprocess.run(cfg2), full)
