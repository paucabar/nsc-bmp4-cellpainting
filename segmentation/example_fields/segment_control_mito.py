"""
Cell segmentation of the example Control FOVs with the custom CellposeSAM
model used in the Cell Painting pipeline (cell-painting-pipeline-v3.cpproj).

Outputs per FOV folder:
  <name>_labels.png               RGB instance labels: one colour per cell, black background
  <name>_nuclei_labels.png        RGB nuclei (CellProfiler method), each in its parent cell's colour
  <name>_overlay.png              RGB: ActinWGA grey, DNA blue tint, cell outlines blue

Segmentation settings mirror the pipeline's RunCellpose module: model
cpsam_coculture_cellpainting_v4, input [DNA, ActinWGA], flow threshold 0.4,
cellprob threshold 0.0, min size 30 px, cells touching the image border removed.
Diameter: --diameter (80 = the pipeline setting, used for the paper panel).

Environment: cellpose 4 (the paper panel was made with Cellpose 4.0.8)
Usage: CP_DATA_ROOT=<data folder> python segment_control_mito.py [--diameter 80|none] [--count-only]
Run segment_nuclei_cellprofiler.py first.
"""
import argparse
import colorsys
import csv
import os
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage as ndi

# Data locations: set CP_DATA_ROOT to the data folder (layout as in the repository README).
ROOT = Path(os.environ.get("CP_DATA_ROOT", "."))
SRC = ROOT / "max_projections"
OUT = ROOT / "example_segmentation"
MODEL_PATH = ROOT / "models" / "cpsam_coculture_cellpainting_v4"
NUCLEI_DIR = OUT / "_intermediate"
IMAGE_CSV = ROOT / "measurements" / "CellPainting_Image.csv"

FLOW_THRESHOLD = 0.4
CELLPROB_THRESHOLD = 0.0
MIN_SIZE = 30
OUTLINE_RGB = (31, 119, 180)  # #1f77b4, fine-tuned colour in benchmark_panels
OUTLINE_THICKNESS = 3
LABEL_SEED = 0

# (folder name, file stem, CellProfiler ImageNumber)
FOVS = [
    ("Control_D2_f18_img1120", "r04c02f18", 1120),
    ("Control_D1_f36_img1080", "r04c01f36", 1080),
    ("Control_C2_f23_img777", "r03c02f23", 777),
    ("Control_C2_f45_img799", "r03c02f45", 799),
    ("Control_C2_f24_img778", "r03c02f24", 778),
    ("Control_D1_f17_img1061", "r04c01f17", 1061),
    ("Control_B2_f24_img430", "r02c02f24", 430),
    ("Control_D1_f25_img1069", "r04c01f25", 1069),
    ("Control_C1_f12_img708", "r03c01f12", 708),
    ("Control_B1_f44_img392", "r02c01f44", 392),
]


def clear_edge(mask):
    """Remove labels touching the border without relabelling (keeps touching cells separate)."""
    edge = set(np.unique(np.concatenate([mask[0], mask[-1], mask[:, 0], mask[:, -1]]))) - {0}
    out = mask.copy()
    out[np.isin(out, list(edge))] = 0
    return out


def norm(img, lo_pct=1.0, hi_pct=99.5):
    lo, hi = np.percentile(img.astype(np.float32), (lo_pct, hi_pct))
    if hi <= lo:
        hi = lo + 1
    return np.clip((img.astype(np.float32) - lo) / (hi - lo), 0, 1)


def outline(labels):
    """Inner label boundary (4-neighbour), dilated to OUTLINE_THICKNESS px."""
    edge = np.zeros(labels.shape, dtype=bool)
    for shift in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        edge |= labels != np.roll(labels, shift, axis=(0, 1))
    edge &= labels > 0
    if OUTLINE_THICKNESS > 1:
        edge = ndi.binary_dilation(edge, iterations=OUTLINE_THICKNESS - 1)
    return edge


def render(dna, actin, labels):
    """ActinWGA = grey base, DNA = blue tint (R/G dimmed under nuclei), cell outlines on top."""
    a, d = norm(actin), norm(dna)
    base = a * 255.0
    dim = 1.0 - 0.4 * d
    rgb = np.stack([base * dim, base * dim, np.clip(base * dim + d * 220.0, 0, 255)], -1)
    rgb = rgb.astype(np.uint8)
    rgb[outline(labels)] = OUTLINE_RGB
    return rgb


def label_colors(labels):
    """Colour lookup table (label ID -> RGB): each cell gets a hue evenly spaced around the
    colour wheel, assigned in shuffled order (fixed seed) so neighbouring IDs differ in colour."""
    ids = np.unique(labels)
    ids = ids[ids > 0]
    hues = np.random.default_rng(LABEL_SEED).permutation(len(ids)) / max(len(ids), 1)
    lut = np.zeros((int(labels.max()) + 1, 3), dtype=np.uint8)
    for i, h in zip(ids, hues):
        lut[i] = [round(255 * c) for c in colorsys.hsv_to_rgb(h, 0.85, 1.0)]
    return lut


def nucleus_parents(nuclei, cells):
    """Parent cell of each nucleus = the cell label it overlaps most (as in RelateObjects).
    Returns array indexed by nucleus ID; 0 = no overlapping cell."""
    parents = np.zeros(int(nuclei.max()) + 1, dtype=np.int64)
    inside = (nuclei > 0) & (cells > 0)
    pairs, counts = np.unique(np.stack([nuclei[inside], cells[inside]]), axis=1, return_counts=True)
    best = {}
    for (nuc, cell), c in zip(pairs.T, counts):
        if c > best.get(nuc, (0, 0))[1]:
            best[nuc] = (cell, c)
    for nuc, (cell, _) in best.items():
        parents[nuc] = cell
    return parents


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--diameter", default="80", help="cell diameter in px, or 'none'")
    ap.add_argument("--count-only", action="store_true", help="only print counts, write nothing")
    args = ap.parse_args()
    diameter = None if args.diameter.lower() == "none" else float(args.diameter)

    from cellpose import models
    cp_counts = {int(r["ImageNumber"]): float(r["Count_Cells"])
                 for r in csv.DictReader(open(IMAGE_CSV))}
    model = models.CellposeModel(gpu=True, pretrained_model=str(MODEL_PATH))

    print(f"diameter={diameter}")
    for name, stem, imgnum in FOVS:
        dna = tifffile.imread(SRC / f"{stem}p20-ch01t01.tiff")
        actin = tifffile.imread(SRC / f"{stem}p20-ch03t01.tiff")
        labels, _, _ = model.eval(np.stack([dna, actin]), channel_axis=0, diameter=diameter,
                                  flow_threshold=FLOW_THRESHOLD,
                                  cellprob_threshold=CELLPROB_THRESHOLD, min_size=MIN_SIZE)
        labels = clear_edge(labels.astype(np.uint16))
        n = len(np.unique(labels)) - 1
        print(f"  {name}: {n} cells (CellProfiler Count_Cells = {cp_counts[imgnum]:.0f})")
        if args.count_only:
            continue
        d = OUT / name
        d.mkdir(parents=True, exist_ok=True)
        lut = label_colors(labels)
        Image.fromarray(lut[labels]).save(d / f"{name}_labels.png")

        # nuclei from CellProfiler's IdentifyPrimaryObjects (segment_nuclei_cellprofiler.py),
        # coloured like their parent cell; nuclei with no overlapping cell are left out
        nuclei = tifffile.imread(NUCLEI_DIR / f"{name}_nuclei.tif")
        parents = nucleus_parents(nuclei, labels)
        n_nuc = int(nuclei.max())
        n_orphan = int((parents[1:] == 0).sum())
        n_multi = int((np.bincount(parents[parents > 0]) > 1).sum()) if (parents > 0).any() else 0
        print(f"      nuclei: {n_nuc} total, {n_nuc - n_orphan} in a cell, {n_orphan} left out "
              f"(no cell); {n_multi} cells with >1 nucleus")
        Image.fromarray(lut[parents[nuclei]]).save(d / f"{name}_nuclei_labels.png")
        Image.fromarray(render(dna, actin, labels)).save(d / f"{name}_overlay.png")


if __name__ == "__main__":
    main()
