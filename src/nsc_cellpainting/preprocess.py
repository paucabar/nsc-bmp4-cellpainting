"""From CellProfiler single-cell tables to one mean profile per well.

Steps (paper settings in brackets):

1. Fields: keep image sets of the wells in the plate map; optionally drop out-of-focus
   fields [no focus filter]; drop fields without segmented cells [yes]; optionally drop
   very dense fields [no].
2. Cells: keep cells with exactly ``nuclei_per_cell`` child nuclei [1]
   (CellProfiler ``Children_Nuclei_Count``, from RelateObjects Cells -> Nuclei).
3. Aggregate the Cells, Nuclei (parent = a kept cell) and Cytoplasm (same object number as
   a kept cell) tables per well [mean], prefix the features with the compartment, add the
   plate-map columns and drop wells with fewer than ``min_cells_per_well`` cells [10].

The numerical steps are those of the scripts that produced the published outputs; the output
is written with ``float_format="%.6g"`` as there.
The full-plate CellProfiler tables are read whole (peak memory 6.8 GB for the 7.5 GB
paper tables); 16-well subsets made with ``export-measurements`` need far less.
"""

from __future__ import annotations

import pandas as pd

from .config import measurement_table, output_path, require_path
from .plate import load_plate_map, well_label

# Columns that are not image features (identifiers, relationships, locations, file info,
# image-quality metrics). Matched by prefix.
EXCLUDE_PREFIXES = (
    "Metadata_", "ImageNumber", "ObjectNumber",
    "Parent_", "Children_", "Location_", "Number_",
    "FileName_", "PathName_", "URL_", "ExecutionTime_",
    "ImageQuality_",
)


def is_feature(col: str) -> bool:
    return not any(col.startswith(p) for p in EXCLUDE_PREFIXES)


# ── 1. Fields ─────────────────────────────────────────────────────────────────

def select_fields(cfg: dict, plate_map: pd.DataFrame) -> tuple[set[int], pd.DataFrame]:
    """Return the ImageNumbers that pass field QC and a per-well field count table."""
    pp = cfg["preprocess"]
    focus_col = pp.get("focus_column", "ImageQuality_PowerLogLogSlope_DNA")
    cols = ["ImageNumber", "Metadata_Row", "Metadata_Col", "Count_Cells"]
    if pp.get("focus_threshold") is not None:
        cols.append(focus_col)
    img = pd.read_csv(measurement_table(cfg, "Image"), usecols=cols, low_memory=False)
    img["Well"] = [well_label(r, c) for r, c in zip(img["Metadata_Row"], img["Metadata_Col"])]
    img = img[img["Well"].isin(set(plate_map["well"]))]
    n_total = img.groupby("Well").size().rename("fields_acquired")

    keep = pd.Series(True, index=img.index)
    if pp.get("focus_threshold") is not None:
        keep &= img[focus_col] >= pp["focus_threshold"]
    if pp.get("filter_zero_cell_fields", True):
        keep &= img["Count_Cells"] > 0
    if pp.get("max_cells_per_field") is not None:
        keep &= ~(img["Count_Cells"] > pp["max_cells_per_field"])
    kept = img[keep]
    table = pd.concat([n_total, kept.groupby("Well").size().rename("fields_kept")], axis=1)
    table = table.fillna(0).astype(int)
    print(f"Fields: {len(kept):,} of {len(img):,} kept in {img['Well'].nunique()} plate-map wells")
    return set(kept["ImageNumber"]), table


# ── 2. Cells ──────────────────────────────────────────────────────────────────

def load_and_filter_cells(cfg: dict, valid_img: set[int]) -> tuple[pd.DataFrame, list[str], int]:
    """Cells of the kept fields with the required number of nuclei.

    Returns (cells with a 'Well' column, Cells feature columns, number of cells in the
    kept fields before the nucleus filter).
    """
    path = measurement_table(cfg, "Cells")
    header = pd.read_csv(path, nrows=0)
    feat_cols = [c for c in header.columns if is_feature(c)]
    meta_cols = [c for c in header.columns if not is_feature(c)]
    needed = list(set(meta_cols) | set(feat_cols))
    print("Loading the Cells table ...")
    cells = pd.read_csv(path, usecols=needed, low_memory=False)
    print(f"  {len(cells):,} cells, {len(feat_cols)} feature columns")

    cells = cells[cells["ImageNumber"].isin(valid_img)].copy()
    n_in_fields = len(cells)
    n_nuclei = cfg["preprocess"].get("nuclei_per_cell", 1)
    cells = cells[cells["Children_Nuclei_Count"] == n_nuclei].copy()
    print(f"  Cells with {n_nuclei} nucleus/nuclei: {len(cells):,} of {n_in_fields:,} in kept fields")
    cells["Well"] = [well_label(r, c) for r, c in zip(cells["Metadata_Row"].astype(int),
                                                      cells["Metadata_Col"].astype(int))]
    return cells, feat_cols, n_in_fields


# ── 3. Aggregation ────────────────────────────────────────────────────────────

def aggregate_cells(cells: pd.DataFrame, feat_cols: list[str], agg_fn: str) -> pd.DataFrame:
    grp = cells.groupby("Well")
    result = grp[feat_cols].agg(agg_fn)
    result["cell_count"] = grp.size()
    result = result.reset_index()
    return result.rename(columns={c: f"Cells_{c}" for c in feat_cols})


def aggregate_nuclei(cfg: dict, cells: pd.DataFrame, agg_fn: str) -> pd.DataFrame:
    """Nuclei whose parent cell (Parent_Cells) is a kept cell, aggregated per well."""
    path = measurement_table(cfg, "Nuclei")
    header = pd.read_csv(path, nrows=0)
    feat_cols = [c for c in header.columns if is_feature(c)]
    needed = [c for c in ["ImageNumber", "ObjectNumber", "Parent_Cells"] + feat_cols
              if c in header.columns]
    print("Loading the Nuclei table ...")
    nuclei = pd.read_csv(path, usecols=needed, low_memory=False)
    if "Parent_Cells" not in nuclei.columns:
        raise ValueError("Nuclei table has no Parent_Cells column (RelateObjects Cells -> Nuclei "
                         "is required)")

    cells_key = cells[["ImageNumber", "ObjectNumber", "Well"]].copy()
    cells_key.columns = ["ImageNumber", "Parent_Cells", "Well"]
    cells_key["ImageNumber"] = cells_key["ImageNumber"].astype(int)
    cells_key["Parent_Cells"] = cells_key["Parent_Cells"].astype(int)
    nuclei["ImageNumber"] = nuclei["ImageNumber"].astype(int)
    nuclei["Parent_Cells"] = nuclei["Parent_Cells"].astype(int)

    nuclei = nuclei.merge(cells_key, on=["ImageNumber", "Parent_Cells"], how="inner")
    print(f"  {len(nuclei):,} nuclei of kept cells")
    result = nuclei.groupby("Well")[feat_cols].agg(agg_fn).reset_index()
    return result.rename(columns={c: f"Nuclei_{c}" for c in feat_cols})


def aggregate_cytoplasm(cfg: dict, cells: pd.DataFrame, agg_fn: str) -> tuple[pd.DataFrame, int]:
    """Cytoplasm objects with the (ImageNumber, ObjectNumber) of a kept cell, per well.

    Returns (per-well table, number of cytoplasm objects of kept cells).

    IdentifyTertiaryObjects numbers each cytoplasm like its cell. A cell without a
    cytoplasm object (it happens when the nucleus covers the whole cell; one kept cell in
    the paper data, see README) contributes to the Cells and Nuclei means only.
    """
    path = measurement_table(cfg, "Cytoplasm")
    header = pd.read_csv(path, nrows=0)
    feat_cols = [c for c in header.columns if is_feature(c)]
    print("Loading the Cytoplasm table ...")
    cyto = pd.read_csv(path, usecols=["ImageNumber", "ObjectNumber"] + feat_cols, low_memory=False)

    cells_key = cells[["ImageNumber", "ObjectNumber", "Well"]].copy()
    cells_key["ImageNumber"] = cells_key["ImageNumber"].astype(int)
    cells_key["ObjectNumber"] = cells_key["ObjectNumber"].astype(int)
    cyto["ImageNumber"] = cyto["ImageNumber"].astype(int)
    cyto["ObjectNumber"] = cyto["ObjectNumber"].astype(int)

    cyto = cyto.merge(cells_key, on=["ImageNumber", "ObjectNumber"], how="inner")
    print(f"  {len(cyto):,} cytoplasm objects of kept cells")
    result = cyto.groupby("Well")[feat_cols].agg(agg_fn).reset_index()
    return result.rename(columns={c: f"Cytoplasm_{c}" for c in feat_cols}), len(cyto)


def merge_profiles(cells_agg: pd.DataFrame, nuclei_agg: pd.DataFrame, cyto_agg: pd.DataFrame,
                   plate_map: pd.DataFrame, min_cells: int) -> pd.DataFrame:
    """Join the compartments, add the plate-map columns, drop wells with too few cells."""
    df = cells_agg.merge(nuclei_agg, on="Well", how="left")
    df = df.merge(cyto_agg, on="Well", how="left")
    df = df.merge(plate_map.rename(columns={"well": "Well"}), on="Well", how="inner")
    low = df["cell_count"] < min_cells
    if low.any():
        print(f"  Dropping {int(low.sum())} wells with < {min_cells} cells: "
              f"{df.loc[low, 'Well'].tolist()}")
        df = df[~low]
    return df


# ── Step entry point ──────────────────────────────────────────────────────────

def run(cfg: dict, overwrite: bool = False) -> pd.DataFrame:
    """Write <output>/well_profiles.csv and <output>/qc/wells.tsv."""
    out_csv = output_path(cfg, "well_profiles.csv")
    out_qc = output_path(cfg, "qc", "wells.tsv")
    for p in (out_csv, out_qc):
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")

    pp = cfg["preprocess"]
    plate_map = load_plate_map(require_path(cfg, "plate_map"))
    print(f"Plate map: {len(plate_map)} wells {plate_map['condition'].value_counts().to_dict()}")

    valid_img, qc = select_fields(cfg, plate_map)
    cells, feat_cols, n_in_fields = load_and_filter_cells(cfg, valid_img)
    agg = pp.get("aggregation", "mean")
    cells_agg = aggregate_cells(cells, feat_cols, agg)
    nuclei_agg = aggregate_nuclei(cfg, cells, agg)
    cyto_agg, n_cyto = aggregate_cytoplasm(cfg, cells, agg)
    df = merge_profiles(cells_agg, nuclei_agg, cyto_agg, plate_map, pp.get("min_cells_per_well", 10))

    df.to_csv(out_csv, index=False, float_format=pp.get("float_format", "%.6g"))
    print(f"Saved {out_csv} ({len(df)} wells, {len(df.columns)} columns)")

    cells_in_fields = (pd.Series(1, index=cells.index).groupby(cells["Well"]).size()
                       .rename("cells_kept"))
    qc = qc.join(cells_in_fields).fillna(0).astype(int)
    qc = qc.join(plate_map.set_index("well")[["sample", "condition", "replicate"]])
    qc.index.name = "well"
    qc.to_csv(out_qc, sep="\t")
    summary = (f"fields kept {qc['fields_kept'].sum():,} / {qc['fields_acquired'].sum():,}; "
               f"cells kept {len(cells):,} / {n_in_fields:,} in kept fields; "
               f"cytoplasm objects of kept cells {n_cyto:,}")
    print(summary)
    print(df.groupby("condition")["cell_count"].agg(["min", "median", "max", "sum"]).to_string())
    return df
