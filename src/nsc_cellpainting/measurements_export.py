"""Write the plate-map subset of the CellProfiler tables (e.g. for a data deposit).

Rows are copied as text (no float re-formatting), so values read back are identical.
Image sets are selected by well (Metadata_Row/Metadata_Col of the Image table); object
tables by ImageNumber. Columns starting with ``PathName_`` or ``URL_`` hold absolute paths of
the machine that ran CellProfiler and are dropped by default; the analysis does not use them.
The Experiment table is not copied: besides the pipeline text (published as
pipelines/cellprofiler/*.cppipe) it records local folder names.
"""

from __future__ import annotations

import csv
import sys

from .config import measurement_table, output_path, require_path
from .plate import load_plate_map, well_label

OBJECT_TABLES = ("Cells", "Nuclei", "Cytoplasm")
PATH_PREFIXES = ("PathName_", "URL_")


def _filter_table(src, dst, keep_row, drop_paths: bool) -> int:
    csv.field_size_limit(min(sys.maxsize, 2**31 - 1))
    n = 0
    with open(src, newline="", encoding="utf-8") as fi, open(dst, "w", newline="", encoding="utf-8") as fo:
        reader = csv.reader(fi)
        writer = csv.writer(fo, lineterminator="\n")
        header = next(reader)
        keep_cols = [i for i, c in enumerate(header)
                     if not (drop_paths and c.startswith(PATH_PREFIXES))]
        idx = {c: i for i, c in enumerate(header)}
        writer.writerow([header[i] for i in keep_cols])
        for row in reader:
            if keep_row(row, idx):
                writer.writerow([row[i] for i in keep_cols])
                n += 1
    return n


def run(cfg: dict, overwrite: bool = False, drop_paths: bool = True) -> None:
    """Write <output>/measurements_subset/<prefix><table>.csv for the plate-map wells."""
    wells = set(load_plate_map(require_path(cfg, "plate_map"))["well"])
    prefix = cfg["paths"].get("measurement_prefix", "")
    out = {t: output_path(cfg, "measurements_subset", f"{prefix}{t}.csv")
           for t in ("Image",) + OBJECT_TABLES}
    for p in out.values():
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")

    image_numbers: set[str] = set()

    def keep_image(row, idx):
        if well_label(float(row[idx["Metadata_Row"]]), float(row[idx["Metadata_Col"]])) in wells:
            image_numbers.add(str(int(float(row[idx["ImageNumber"]]))))
            return True
        return False

    n = _filter_table(measurement_table(cfg, "Image"), out["Image"], keep_image, drop_paths)
    print(f"Image: {n} image sets in {len(wells)} wells")

    def keep_object(row, idx):
        return str(int(float(row[idx["ImageNumber"]]))) in image_numbers

    for t in OBJECT_TABLES:
        n = _filter_table(measurement_table(cfg, t), out[t], keep_object, drop_paths)
        print(f"{t}: {n:,} objects")
    print(f"Saved in {out['Image'].parent}")
