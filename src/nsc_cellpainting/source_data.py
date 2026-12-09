"""
Build the source-data workbook for the Cell Painting and expansion microscopy
(ExM) panels of the mCAT paper (Control vs BMP4).

One sheet per figure panel, laid out so each table can be pasted straight into
GraphPad Prism, plus a README sheet and a long per-well table for the journal's
source-data file. Every value is read from the analysis outputs listed below;
nothing is typed in by hand. The panel definitions (which feature goes in which
panel) are specific to the paper.

Inputs
------
Cell Painting (CellProfiler pipeline v3, 16 wells = 4 mice x 2 wells x 2 conditions)
    <output>/well_profiles.csv                per-well means of single-cell features
    <output>/analysis/stats_vs_control.tsv    paired t + BH on the 2,341 features
    <output>/pca/pca_scores.csv               Fig. 1B scores (step `pca`)
ExM (6 cells: 3 Control, 3 BMP4), from the outputs of the mito-exm-render analysis
(config ``paths.exm_root``; required, because the paper workbook combines both datasets)
    <image>/cell1|cell2/cell_summary.tsv          per-cell mito volume % of cytoplasm
    comparison/size_heterogeneity/size_heterogeneity_percell.tsv  top-5 volume fraction

Statistics
----------
Cell Painting: the pairing unit is the mouse (S1-S4). The two wells of each
mouse are averaged, and Control vs BMP4 is compared with a two-sided paired t
test on the four per-mouse means (n = 4). This is the same test used for the
2,341-feature analysis, so p values of features inside that set match
stats_vs_control.tsv (checked below). BH q values are reported only for
features in that set; the others were removed by the within-condition
variability filter (see Methods) and have uncorrected p values only.
ExM: exact two-sided permutation test on the per-cell values (difference of
means, all 20 ways to split 6 cells into 3 + 3; smallest possible p = 0.10).

Output: <output>/source_data/<workbook name> (refuses to overwrite without --overwrite).
Needs openpyxl (the paper workbook was written from the `base` environment, see envs/).
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from scipy.stats import ttest_rel

from .config import output_path, require_path

# Pixel size, used only to convert areas to um^2: Operetta CLS, 20x, 2x2 binning (Harmony
# images/index.xml: ImageResolutionX 5.9338e-7 m). run() checks it against
# imaging.pixel_size_um of the config.
PIXEL_SIZE_UM = 0.5934
MICE = ["S1", "S2", "S3", "S4"]
CONDS = ["Control", "BMP4"]
COND_LABEL = {"Control": "Control (Vh)", "BMP4": "BMP4"}

# ExM cells in the paper (same list as mito-exm-render/export_bayesian_stats_paper.py)
EXM_CELLS = [
    ("Control", "nmat_cell1", "nmat_nhs_tom20_airyscanprocessing/cell1"),
    ("Control", "nmat_cell2", "nmat_nhs_tom20_airyscanprocessing/cell2"),
    ("Control", "nmat2", "nmat_nhs_tom20_2_airyscanprocessing/cell1"),
    ("BMP4", "nbmp_cx43_1", "nbmp_nhsesterstarred_cx43_488_1_airyscan_processing/cell1"),
    ("BMP4", "nbmp_tom20_2", "nbmp_tom20_2_airyscan_processing/cell1"),
    ("BMP4", "nbmp_tom20_3", "nbmp_tom20_3_airyscan_processing/cell1"),
]

# Panel -> list of (label in figure, CellProfiler feature, unit, scale factor)
UM2 = PIXEL_SIZE_UM ** 2
COLUMN_PANELS = {
    "Fig1D": ("Figure 1D - cell shape", [
        ("Cell area", "Cells_AreaShape_Area", "µm²", UM2),
        ("Cell solidity", "Cells_AreaShape_Solidity", "ratio (0-1)", 1),
        ("Cell form factor", "Cells_AreaShape_FormFactor", "ratio (0-1)", 1),
    ]),
    "Fig1E": ("Figure 1E - nucleus", [
        ("Nuclear eccentricity", "Nuclei_AreaShape_Eccentricity", "ratio (0-1)", 1),
        ("Nuclear DNA texture entropy (Haralick, 10-pixel scale)",
         "Nuclei_Texture_Entropy_DNA_10_00_256", "unitless", 1),
    ]),
    "Fig1F": ("Figure 1F - ConA", [
        ("Median cytoplasmic ConA intensity", "Cytoplasm_Intensity_MedianIntensity_ConA",
         "intensity (a.u., 0-1 scale)", 1),
        ("ConA enrichment, ring 1 (innermost cytoplasmic ring)",
         "Cytoplasm_RadialDistribution_MeanFrac_ConA_1of4",
         "signal fraction / area fraction (1 = uniform)", 1),
    ]),
    "Fig1G": ("Figure 1G - ActinWGA", [
        ("Median cytoplasmic ActinWGA intensity", "Cytoplasm_Intensity_MedianIntensity_ActinWGA",
         "intensity (a.u., 0-1 scale)", 1),
        ("ActinWGA enrichment, ring 1 (innermost cytoplasmic ring)",
         "Cytoplasm_RadialDistribution_MeanFrac_ActinWGA_1of4",
         "signal fraction / area fraction (1 = uniform)", 1),
    ]),
    "Fig2B": ("Figure 2B - Mito intensity and texture", [
        ("Median cytoplasmic Mito intensity", "Cytoplasm_Intensity_MedianIntensity_Mito",
         "intensity (a.u., 0-1 scale)", 1),
        ("Mito texture correlation (scale 10, cytoplasm)",
         "Cytoplasm_Texture_Correlation_Mito_10_00_256", "unitless (-1 to 1)", 1),
    ]),
    "Fig2D": ("Figure 2D - Mito granularity and ConA-Mito overlap", [
        ("Mito granularity (scale 3, whole cell)", "Cells_Granularity_3_Mito",
         "% of signal removed at this scale", 1),
        ("Fraction of cytoplasmic ConA signal overlapping Mito (Manders)",
         "Cytoplasm_Correlation_Manders_ConA_Mito", "fraction (0-1)", 1),
    ]),
}
RING_PANELS = {
    "Fig2C": ("Figure 2C - Mito enrichment per cytoplasmic ring",
              "Cytoplasm_RadialDistribution_MeanFrac_Mito_{r}of4",
              "Mito enrichment", "signal fraction / area fraction (1 = uniform)"),
    "Fig2E": ("Figure 2E - Mito asymmetry (RadialCV) per cytoplasmic ring",
              "Cytoplasm_RadialDistribution_RadialCV_Mito_{r}of4",
              "Mito RadialCV", "coefficient of variation across 8 angular sectors (unitless)"),
}

# Feature types (same grouping as heatmap_types_paper.py, which drew Fig. 1C)
MODULE_LABEL = {"Texture": "Texture", "RadialDistribution": "Radial distribution",
                "Intensity": "Intensity", "AreaShape": "Size and shape",
                "Correlation": "Colocalization", "Granularity": "Granularity",
                "Neighbors": "Neighbours"}
TEXTURE_SUBTYPE = {
    "Correlation": "Texture correlation",
    "Entropy": "Texture entropy", "SumEntropy": "Texture entropy",
    "DifferenceEntropy": "Texture entropy",
    "InfoMeas1": "Texture information measures", "InfoMeas2": "Texture information measures",
    "InverseDifferenceMoment": "Texture homogeneity (IDM, ASM)",
    "AngularSecondMoment": "Texture homogeneity (IDM, ASM)",
    "Contrast": "Texture contrast & variance", "Variance": "Texture contrast & variance",
    "SumVariance": "Texture contrast & variance", "DifferenceVariance": "Texture contrast & variance",
    "SumAverage": "Texture sum average",
}

BOLD = Font(bold=True)
TITLE = Font(bold=True, size=12)
GREY = Font(italic=True, color="666666")
HEAD_FILL = PatternFill("solid", fgColor="DDEBF7")
NOTE_FILL = PatternFill("solid", fgColor="FFF2CC")


# ── helpers ─────────────────────────────────────────────────────────────────

def module_of(feature: str) -> str:
    return feature.split("_")[1]


def subtype_of(feature: str) -> str:
    parts = feature.split("_")
    if parts[1] == "Texture":
        return TEXTURE_SUBTYPE[parts[2]]
    return MODULE_LABEL[parts[1]]


def fmt_p(p: float) -> str:
    return f"{p:.2g}" if p < 0.001 else f"{p:.4f}"


def exact_permutation_p(a: np.ndarray, b: np.ndarray) -> float:
    """Two-sided exact permutation test on the difference of means."""
    pooled = np.concatenate([a, b])
    obs = abs(a.mean() - b.mean())
    n_a = len(a)
    hits = total = 0
    for idx in itertools.combinations(range(len(pooled)), n_a):
        mask = np.zeros(len(pooled), bool)
        mask[list(idx)] = True
        total += 1
        hits += abs(pooled[mask].mean() - pooled[~mask].mean()) >= obs - 1e-12
    return hits / total


class SheetWriter:
    """Writes stacked blocks into one worksheet, tracking the current row."""

    def __init__(self, ws):
        self.ws = ws
        self.row = 1

    def cell(self, r, c, v, font=None, fill=None, fmt=None):
        x = self.ws.cell(row=r, column=c, value=v)
        if font:
            x.font = font
        if fill:
            x.fill = fill
        if fmt:
            x.number_format = fmt
        return x

    def line(self, values, font=None, fill=None, fmt=None):
        for j, v in enumerate(values, start=1):
            if v is not None:
                self.cell(self.row, j, v, font, fill, fmt if isinstance(v, float) else None)
        self.row += 1

    def blank(self, n=1):
        self.row += n


def autosize(ws, min_w=10, max_w=70):
    widths = {}
    for row in ws.iter_rows():
        for c in row:
            if c.value is not None:
                widths[c.column] = max(widths.get(c.column, 0), len(str(c.value)))
    for col, w in widths.items():
        ws.column_dimensions[get_column_letter(col)].width = max(min_w, min(max_w, w + 2))


# ── data ────────────────────────────────────────────────────────────────────

def load_cell_painting(well_profiles: Path, stats_tsv: Path):
    wells = pd.read_csv(well_profiles)
    assert sorted(wells["condition"].unique()) == sorted(CONDS)
    assert sorted(wells["sample"].unique()) == MICE
    assert len(wells) == 16
    stats = pd.read_csv(stats_tsv, sep="\t")
    stats = stats[stats["condition"] == "BMP4"].set_index("feature")
    assert len(stats) == 2341, len(stats)
    return wells, stats


def per_mouse(wells: pd.DataFrame, feature: str, scale: float) -> pd.DataFrame:
    """Rows S1-S4, columns Control/BMP4: mean of the two wells of each mouse."""
    m = wells.groupby(["sample", "condition"])[feature].mean().unstack("condition")
    return m.loc[MICE, CONDS] * scale


def feature_stats(table: pd.DataFrame, feature: str, stats: pd.DataFrame) -> dict:
    p = ttest_rel(table["Control"], table["BMP4"]).pvalue
    out = {"p": p, "in_bh": feature in stats.index}
    if out["in_bh"]:
        q = stats.loc[feature, "q_bh"]
        # same test on the same per-mouse means -> p must match the main analysis
        assert np.isclose(p, stats.loc[feature, "p_raw"], rtol=1e-4), (feature, p, stats.loc[feature, "p_raw"])
        out["q"] = q
    return out


def bh_text(st: dict) -> str:
    if st["in_bh"]:
        return f"q = {fmt_p(st['q'])} ({'significant' if st['q'] < 0.05 else 'not significant'} after BH, q < 0.05)"
    return "not in the 2,341-feature set (removed by the within-condition variability filter); uncorrected p only"


# ── sheets ──────────────────────────────────────────────────────────────────

def write_column_panel(wb, sheet, title, features, wells, stats, long_rows):
    w = SheetWriter(wb.create_sheet(sheet))
    w.line([title], TITLE)
    w.line(["Each table: rows = mice (biological replicates), each value = mean of the 2 wells of that mouse. "
            "Paired values are on the same row. Paste the 4 x 2 block into a GraphPad column table."], GREY)
    w.line(["Use the p values given here (two-sided paired t test, pairing by mouse, n = 4). Do not recompute as unpaired."],
           BOLD, NOTE_FILL)
    w.blank()
    summary = []
    for label, feat, unit, scale in features:
        t = per_mouse(wells, feat, scale)
        st = feature_stats(t, feat, stats)
        w.line([label], BOLD)
        w.line(["CellProfiler feature:", feat], GREY)
        w.line(["Unit:", unit], GREY)
        w.line(["Mouse", COND_LABEL["Control"], COND_LABEL["BMP4"]], BOLD, HEAD_FILL)
        for mouse in MICE:
            w.line([mouse, float(t.loc[mouse, "Control"]), float(t.loc[mouse, "BMP4"])], fmt="0.0000")
        w.line(["Mean", float(t["Control"].mean()), float(t["BMP4"].mean())], GREY, fmt="0.0000")
        w.line(["SEM", float(t["Control"].sem()), float(t["BMP4"].sem())], GREY, fmt="0.0000")
        w.line(["Paired t test (two-sided, n = 4)", f"p = {fmt_p(st['p'])}"], BOLD)
        w.line(["BH correction (2,341 features)", bh_text(st)])
        w.blank()
        summary.append((label, st))
        long_rows.append((sheet, label, feat, unit, scale))
    autosize(w.ws)
    w.ws.column_dimensions["A"].width = 34
    return summary


def write_ring_panel(wb, sheet, title, pattern, label, unit, wells, stats, long_rows):
    w = SheetWriter(wb.create_sheet(sheet))
    w.line([title], TITLE)
    w.line(["Rings are concentric, size-scaled bins of the cytoplasm (cell minus nucleus), centred on the cell "
            "centroid: ring 1 = innermost (next to the nucleus when it is central), ring 4 = cell edge."], GREY)
    w.line(["Compartment: CYTOPLASM. Do not use the Cells_ (whole-cell) features: that ring 1 includes the nuclear area."],
           BOLD, NOTE_FILL)
    w.line(["Use the p values given here (two-sided paired t test, pairing by mouse, n = 4). Do not recompute as unpaired."],
           BOLD, NOTE_FILL)
    w.line(["Unit:", unit], GREY)
    w.blank()

    tables = {r: per_mouse(wells, pattern.format(r=r), 1) for r in range(1, 5)}
    w.line(["GraphPad grouped table: rows = rings, columns = mice within each condition (replicate subcolumns)"], BOLD)
    w.line(["Ring"] + [f"{COND_LABEL['Control']} {m}" for m in MICE] + [f"BMP4 {m}" for m in MICE],
           BOLD, HEAD_FILL)
    for r, t in tables.items():
        w.line([f"Ring {r}"] + [float(v) for v in t["Control"]] + [float(v) for v in t["BMP4"]], fmt="0.0000")
    w.blank()
    w.line(["Statistics per ring"], BOLD)
    w.line(["Ring", "CellProfiler feature", "Mean Control", "SEM Control", "Mean BMP4", "SEM BMP4",
            "Paired t p (two-sided, n = 4)", "BH correction (2,341 features)"], BOLD, HEAD_FILL)
    summary = []
    for r, t in tables.items():
        feat = pattern.format(r=r)
        st = feature_stats(t, feat, stats)
        w.line([f"Ring {r}", feat, float(t["Control"].mean()), float(t["Control"].sem()),
                float(t["BMP4"].mean()), float(t["BMP4"].sem()), fmt_p(st["p"]), bh_text(st)], fmt="0.0000")
        summary.append((f"{label}, ring {r}", st))
        long_rows.append((sheet, f"{label}, ring {r}", feat, unit, 1))
    autosize(w.ws, max_w=45)
    return summary


def write_type_counts(wb, sheet, title, stats, subset_mask, by, note):
    sub = stats[subset_mask]
    w = SheetWriter(wb.create_sheet(sheet))
    w.line([title], TITLE)
    w.line([note], GREY)
    w.line(["Significant = q < 0.05 (two-sided paired t test by mouse, BH across all 2,341 features)."], GREY)
    w.blank()
    w.line(["Feature type", "Significant", "Tested", "% significant", "Up in BMP4", "Down in BMP4"], BOLD, HEAD_FILL)
    types = sub.index.map(by)
    rows = []
    for t in sorted(set(types)):
        s = sub[types == t]
        sig = s[s["significant_q05"]]
        rows.append((t, len(sig), len(s), 100 * len(sig) / len(s),
                     int((sig["mean_diff"] > 0).sum()), int((sig["mean_diff"] < 0).sum())))
    rows.sort(key=lambda x: -x[3])
    for r in rows:
        w.line([r[0], r[1], r[2], float(round(r[3], 1)), r[4], r[5]])
    tot_sig = int(sub["significant_q05"].sum())
    w.line(["Total", tot_sig, len(sub), float(round(100 * tot_sig / len(sub), 1)),
            int(((sub["mean_diff"] > 0) & sub["significant_q05"]).sum()),
            int(((sub["mean_diff"] < 0) & sub["significant_q05"]).sum())], BOLD)
    autosize(w.ws)
    return rows, tot_sig, len(sub)


def write_pca(wb, pca_csv: Path):
    pca = pd.read_csv(pca_csv)
    assert len(pca) == 16
    w = SheetWriter(wb.create_sheet("Fig1B_PCA"))
    w.line(["Figure 1B - PCA of Cell Painting profiles"], TITLE)
    w.line([f"Each row is one well (16 wells). PCA on the {int(pca['n features'][0]):,} quality-controlled features, "
            "each standardised across wells. Marker shape in the figure = mouse."], GREY)
    w.line([f"PC1 explains {pca['PC1 % variance'][0]:.1f} % and PC2 {pca['PC2 % variance'][0]:.1f} % of the variance "
            "(axis labels in the figure: PC1 (62 %), PC2 (13 %))."], BOLD)
    w.line(["The two axes have the same scale in the figure (one PC unit = same length on both axes)."], GREY)
    w.blank()
    cols = ["Well", "Mouse", "Condition", "Technical well", "PC1", "PC2"]
    w.line(cols, BOLD, HEAD_FILL)
    for _, r in pca.sort_values(["Condition", "Mouse", "Technical well"], ascending=[False, True, True]).iterrows():
        w.line([r["Well"], r["Mouse"], COND_LABEL[r["Condition"]], int(r["Technical well"]),
                float(r["PC1"]), float(r["PC2"])], fmt="0.000")
    autosize(w.ws)


def write_exm(wb, exm_root: Path):
    size_het = pd.read_csv(exm_root / "comparison/size_heterogeneity/size_heterogeneity_percell.tsv",
                           sep="\t").set_index("cell")
    rows = []
    for cond, cell, rel in EXM_CELLS:
        cs = pd.read_csv(exm_root / rel / "cell_summary.tsv", sep="\t").iloc[0]
        assert size_het.loc[cell, "condition"] == cond
        assert int(size_het.loc[cell, "n_objects"]) == int(cs["n_objects"])
        rows.append({"Condition": cond, "Cell": cell, "Source image": rel.split("/")[0],
                     "n mitochondria": int(cs["n_objects"]),
                     "Mito volume (% of cytoplasm)": 100 * cs["mito_volume_fraction_cytoplasm"],
                     "Top-5 volume fraction": size_het.loc[cell, "top5_volume_fraction"],
                     "Total mito volume (µm³)": cs["total_mito_volume_um3"],
                     "Cytoplasm volume (µm³)": cs["cytoplasm_volume_um3"]})
    df = pd.DataFrame(rows)
    assert df["n mitochondria"].sum() == 860
    assert np.allclose(df["Mito volume (% of cytoplasm)"],
                       100 * df["Total mito volume (µm³)"] / df["Cytoplasm volume (µm³)"])

    summary = []
    for sheet, title, col, unit, note in [
        ("Fig3G_ExM_volume", "Figure 3G - mitochondrial volume as % of cytoplasmic volume (ExM)",
         "Mito volume (% of cytoplasm)", "% of cytoplasmic volume",
         "Total segmented mitochondrial volume / cytoplasmic volume (cell minus nucleus) x 100, per cell. "
         "Volumes in pre-expansion units."),
        ("Fig3H_ExM_top5", "Figure 3H - fraction of mitochondrial volume in the five largest mitochondria (ExM)",
         "Top-5 volume fraction", "fraction (0-1); NOT a percentage",
         "Summed volume of the 5 largest mitochondria / total mitochondrial volume, per cell. "
         "Values are fractions (0-1): label the axis 'fraction', or multiply by 100 for %."),
    ]:
        w = SheetWriter(wb.create_sheet(sheet))
        w.line([title], TITLE)
        w.line([note], GREY)
        w.line(["Rows = cells (n = 3 per condition). Columns are NOT paired: paste into a GraphPad column table."], GREY)
        w.line(["Use the p value given here (exact two-sided permutation test; with 3 vs 3 cells the smallest possible p is 0.10). "
                "Do not replace with a t test."], BOLD, NOTE_FILL)
        w.line(["Unit:", unit], GREY)
        w.blank()
        w.line(["Cell #", COND_LABEL["Control"], "BMP4"], BOLD, HEAD_FILL)
        a = df.loc[df["Condition"] == "Control", col].to_numpy()
        b = df.loc[df["Condition"] == "BMP4", col].to_numpy()
        for i in range(3):
            w.line([i + 1, float(a[i]), float(b[i])], fmt="0.0000")
        w.line(["Mean", float(a.mean()), float(b.mean())], GREY, fmt="0.0000")
        w.line(["SEM", float(pd.Series(a).sem()), float(pd.Series(b).sem())], GREY, fmt="0.0000")
        p = exact_permutation_p(a, b)
        w.line(["Exact permutation test (two-sided)", f"p = {p:.2f}"], BOLD)
        w.blank()
        w.line(["Cell identity"], BOLD)
        w.line(["Cell #", "Condition", "Cell ID", "Source image", "n mitochondria",
                "Total mito volume (µm³)", "Cytoplasm volume (µm³)"], BOLD, HEAD_FILL)
        for cond in CONDS:
            sub = df[df["Condition"] == cond].reset_index(drop=True)
            for i, r in sub.iterrows():
                w.line([i + 1, COND_LABEL[cond], r["Cell"], r["Source image"], int(r["n mitochondria"]),
                        float(r["Total mito volume (µm³)"]), float(r["Cytoplasm volume (µm³)"])], fmt="0.00")
        autosize(w.ws, max_w=55)
        summary.append((title.split(" - ")[0] + " " + col, p))
    return summary


def write_per_well(wb, wells, long_rows):
    w = SheetWriter(wb.create_sheet("PerWell_values"))
    w.line(["All Cell Painting features shown in the figures, per well (16 wells)"], TITLE)
    w.line(["Per-mouse values in the panel sheets = mean of the two technical wells of each mouse. "
            "Each well value = mean over all single cells in that well that passed QC."], GREY)
    w.blank()
    order = wells.assign(_c=wells["condition"].map({"Control": 0, "BMP4": 1})) \
                 .sort_values(["_c", "sample", "replicate"])
    head = ["Panel", "Measure", "CellProfiler feature", "Unit"] + \
           [f"{COND_LABEL[c]} {s} well {int(r)} ({wl})" for c, s, r, wl in
            zip(order["condition"], order["sample"], order["replicate"], order["Well"])]
    w.line(head, BOLD, HEAD_FILL)
    for sheet, label, feat, unit, scale in long_rows:
        w.line([sheet, label, feat, unit] + [float(v) for v in order[feat] * scale], fmt="0.0000")
    w.line(["Cells per well (n)", "", "cell_count", "cells"] + [int(v) for v in order["cell_count"]])
    autosize(w.ws, max_w=40)


def write_readme(wb, summaries, exm_summary, counts_all, counts_mito):
    ws = wb["README"]
    w = SheetWriter(ws)
    w.line(["Source data - Cell Painting and expansion microscopy panels (mCAT paper, Control vs BMP4)"], TITLE)
    w.blank()
    for text, font in [
        ("What this is", BOLD),
        ("One sheet per figure panel with the exact values plotted, ready to paste into GraphPad Prism, "
         "and the statistics to display. All values were generated by a script from the final analysis files; "
         "nothing was typed in by hand.", None),
        ("", None),
        ("Cell Painting design", BOLD),
        ("4 independent NSC cultures, each from a different mouse (S1-S4). Each culture was split into Control (Vh) "
         "and BMP4 wells, 2 wells per condition. The mouse is therefore the pairing unit: Control and BMP4 values of the "
         "same mouse are matched (same row in every table).", None),
        ("Value plotted = mean of the 2 wells of each mouse (n = 4 per condition). Each well value = mean over all "
         "single cells in that well.", None),
        ("Statistics: two-sided PAIRED t test by mouse (n = 4), the same test used for the 2,341-feature analysis "
         "(Methods). Please display these p values; do not recompute them as unpaired.", BOLD),
        ("BH q values are given for features in the 2,341-feature set. Features outside it (cell area, cell solidity, "
         "ring-wise radial measures) were removed by the within-condition variability filter (large BMP4 effects with "
         "large spread), so only their uncorrected p is available. All p values shown in the figures are uncorrected.", None),
        ("Units: area in µm² (pixel size 0.5934 µm). Intensities are CellProfiler intensities (images scaled 0-1, arbitrary "
         "units). Enrichment = fraction of signal in the ring / fraction of area in the ring (1 = uniform).", None),
        ("Rings (Fig 1F-G, 2C, 2E): CYTOPLASM compartment (cell minus nucleus), 4 concentric bins centred on the cell "
         "centroid, ring 1 innermost. Do not use whole-cell (Cells_) ring features.", None),
        ("", None),
        ("ExM design (Fig 3G-H)", BOLD),
        ("3 Control and 3 BMP4 cells (860 mitochondria: 504 Control, 356 BMP4). Values are per cell, not paired. "
         "Statistics: exact two-sided permutation test on the cell values; with 3 vs 3 cells the smallest possible "
         "p is 0.10.", None),
        ("", None),
        ("Not included", BOLD),
        ("Fig 3A-B (TEM) and Fig 3I (proteomics): not part of this analysis.", None),
        ("", None),
        ("Sheets", BOLD),
    ]:
        w.line([text], font)
    sheets = [
        ("Fig1B_PCA", "PCA scores per well + % variance"),
        ("Fig1D", "Cell area, solidity, form factor"),
        ("Fig1E", "Nuclear eccentricity, nuclear DNA texture entropy"),
        ("Fig1F", "ConA median cytoplasmic intensity, ConA ring-1 enrichment"),
        ("Fig1G", "ActinWGA median cytoplasmic intensity, ActinWGA ring-1 enrichment"),
        ("Fig2A_Mito_types", f"Mito features: significant / tested per feature type ({counts_mito[1]} of {counts_mito[2]})"),
        ("Fig2B", "Mito median cytoplasmic intensity, Mito texture correlation"),
        ("Fig2C", "Mito enrichment per cytoplasmic ring (grouped table)"),
        ("Fig2D", "Mito granularity, ConA-Mito overlap (Manders)"),
        ("Fig2E", "Mito RadialCV per cytoplasmic ring (grouped table)"),
        ("Fig3G_ExM_volume", "ExM mito volume % of cytoplasm, per cell"),
        ("Fig3H_ExM_top5", "ExM top-5 volume fraction, per cell"),
        ("SupplFig1B_types", f"All features: significant / tested per feature type ({counts_all[1]:,} of {counts_all[2]:,})"),
        ("PerWell_values", "All figure features per well (for the journal source-data file)"),
    ]
    w.line(["Sheet", "Content"], BOLD, HEAD_FILL)
    for s, c in sheets:
        w.line([s, c])
    w.blank()
    w.line(["Statistics summary (values to display)"], BOLD)
    w.line(["Measure", "p", "Test", "BH (2,341 features)"], BOLD, HEAD_FILL)
    for label, st in summaries:
        w.line([label, fmt_p(st["p"]), "paired t, n = 4 mice",
                (f"q = {fmt_p(st['q'])}" if st["in_bh"] else "not in BH set")])
    for label, p in exm_summary:
        w.line([label, f"{p:.2f}", "exact permutation, 3 vs 3 cells", "-"])
    ws.column_dimensions["A"].width = 70
    for col in "BCD":
        ws.column_dimensions[col].width = 28
    for row in ws.iter_rows(min_row=1, max_row=22):
        for c in row:
            c.alignment = Alignment(wrap_text=True, vertical="top")


# ── step entry point ────────────────────────────────────────────────────────

def run(cfg: dict, overwrite: bool = False) -> None:
    """Write <output>/source_data/<figures.source_data.workbook>."""
    if cfg["imaging"]["pixel_size_um"] != PIXEL_SIZE_UM:
        raise SystemExit(f"source-data areas are defined for {PIXEL_SIZE_UM} um/px; "
                         f"config has {cfg['imaging']['pixel_size_um']}")
    out_xlsx = output_path(cfg, "source_data", cfg["figures"]["source_data"]["workbook"])
    if out_xlsx.exists() and not overwrite:
        raise SystemExit(f"{out_xlsx} exists; use --overwrite to replace it")
    exm_root = require_path(cfg, "paths", "exm_root")
    wells, stats = load_cell_painting(output_path(cfg, "well_profiles.csv"),
                                      output_path(cfg, "analysis", "stats_vs_control.tsv"))

    wb = Workbook()
    wb.active.title = "README"
    long_rows, summaries = [], []

    write_pca(wb, output_path(cfg, "pca", "pca_scores.csv"))
    for sheet in ["Fig1D", "Fig1E", "Fig1F", "Fig1G"]:
        title, feats = COLUMN_PANELS[sheet]
        summaries += write_column_panel(wb, sheet, title, feats, wells, stats, long_rows)

    is_mito = stats.index.str.contains("Mito")
    counts_mito = write_type_counts(
        wb, "Fig2A_Mito_types",
        "Figure 2A - Mito features: % significant per feature type",
        stats, is_mito, subtype_of,
        "Mito features = every feature computed on the Mito channel, including Mito colocalization with other channels "
        "(any-mention convention; this gives 99 of 329). Texture is split into Haralick sub-types, as in Fig 1C and the Results text.")
    summaries += write_column_panel(wb, "Fig2B", *COLUMN_PANELS["Fig2B"], wells, stats, long_rows)
    title, pattern, label, unit = RING_PANELS["Fig2C"]
    summaries += write_ring_panel(wb, "Fig2C", title, pattern, label, unit, wells, stats, long_rows)
    summaries += write_column_panel(wb, "Fig2D", *COLUMN_PANELS["Fig2D"], wells, stats, long_rows)
    title, pattern, label, unit = RING_PANELS["Fig2E"]
    summaries += write_ring_panel(wb, "Fig2E", title, pattern, label, unit, wells, stats, long_rows)

    exm_summary = write_exm(wb, exm_root)

    counts_all = write_type_counts(
        wb, "SupplFig1B_types",
        "Supplementary Figure 1B - all features: % significant per feature type",
        stats, np.ones(len(stats), bool), lambda f: MODULE_LABEL[module_of(f)],
        "All 2,341 quality-controlled features, grouped by CellProfiler measurement module.")

    write_per_well(wb, wells, long_rows)
    write_readme(wb, summaries, exm_summary, counts_all, counts_mito)

    # sanity checks against numbers already in the manuscript
    assert counts_all[1] == 1277 and counts_all[2] == 2341, counts_all[1:]
    assert counts_mito[1] == 99 and counts_mito[2] == 329, counts_mito[1:]

    wb.save(out_xlsx)
    print(f"Saved {out_xlsx}")
    print("\nStatistics summary:")
    for label, st in summaries:
        print(f"  {label:<70} p = {fmt_p(st['p']):>8}  " + (f"q = {fmt_p(st['q'])}" if st["in_bh"] else "(not in BH set)"))
    for label, p in exm_summary:
        print(f"  {label:<70} p = {p:.2f} (permutation)")
    print("\nAll features by type:", [(r[0], r[1], r[2]) for r in counts_all[0]])
    print("Mito by type:", [(r[0], r[1], r[2]) for r in counts_mito[0]])
