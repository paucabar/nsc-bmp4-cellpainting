"""Build the two-channel ground-truth images (*_img.tif) that match the ground-truth masks.

The CellposeSAM ground truth consists of image/mask pairs named
'<prefix> - RNN-CNN-FNN_Projected-Max Intensity_{img,mask}.tif'. The masks were drawn in QuPath
on images exported with the PTBIOP Operetta importer for Fiji, whose field label FNN is
0-BASED: 'R04-C01-F35' is Harmony field 36, i.e. the projection files 'r04c01f36p20-ch..t01.tiff'.

Each image is the 2 x 1080 x 1080 uint16 stack [DNA (ch01), ActinWGA (ch03)] of the maximum
projections written by pipelines/cellprofiler/1_max_projection.cppipe for field NN + 1. This
rebuilt all 65 Control/BMP4 ground-truth images pixel for pixel (checked 2026-12-10).

One image is written per '*_mask.tif' found in the masks folder, with the same name ending
in '_img.tif'. Existing files in the output folder are overwritten.

Usage:
  python tools/make_gt_images.py <max_projections dir> <masks dir> <output dir> [--compare DIR ...]

  --compare DIR  folder(s) with existing *_img.tif files; reports how many rebuilt images are
                 pixel-identical to them (a check, nothing is changed there).

Needs numpy and tifffile.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import tifffile

GT_NAME = re.compile(r"R(\d+)-C(\d+)-F(\d+)")


def projection_stem(mask_name: str) -> str:
    """'... - R04-C01-F35_..._mask.tif' -> 'r04c01f36p20' (Harmony field = GT field + 1)."""
    row, col, field = map(int, GT_NAME.search(mask_name).groups())
    return f"r{row:02d}c{col:02d}f{field + 1:02d}p20"


def gt_image(proj_dir: Path, stem: str) -> np.ndarray:
    """[DNA (ch01), ActinWGA (ch03)] stack of one projected field."""
    return np.stack([tifffile.imread(proj_dir / f"{stem}-ch01t01.tiff"),
                     tifffile.imread(proj_dir / f"{stem}-ch03t01.tiff")])


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("max_projections", type=Path, help="folder of rRRcCCfFFp20-chNNt01.tiff projections")
    ap.add_argument("masks", type=Path, help="folder of the ground-truth *_mask.tif files")
    ap.add_argument("out_dir", type=Path, help="output folder for the *_img.tif files")
    ap.add_argument("--compare", type=Path, nargs="+", default=[],
                    help="folder(s) with original *_img.tif files to compare against")
    a = ap.parse_args()

    a.out_dir.mkdir(parents=True, exist_ok=True)
    n = same = 0
    for mask in sorted(a.masks.glob("*_mask.tif")):
        img = gt_image(a.max_projections, projection_stem(mask.name))
        name = mask.name.replace("_mask.tif", "_img.tif")
        tifffile.imwrite(a.out_dir / name, img)
        n += 1
        for d in a.compare:
            if (d / name).exists():
                same += np.array_equal(tifffile.imread(d / name), img)
    print(f"written {n} images" + (f"; pixel-identical to the originals: {same}/{n}" if a.compare else ""))


if __name__ == "__main__":
    main()
