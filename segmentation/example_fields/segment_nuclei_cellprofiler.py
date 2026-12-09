"""
Nuclear segmentation of the example Control FOVs with CellProfiler's own
IdentifyPrimaryObjects module, using the settings of the Cell Painting pipeline
(pipelines/cellprofiler/2_cell_painting_measurement.cppipe). The module block is read
verbatim from that file, so no settings are re-typed here.

Output: <CP_DATA_ROOT>/example_segmentation/_intermediate/<name>_nuclei.tif (uint16 nucleus
labels, used by segment_control_mito.py to colour each nucleus like its parent cell)

Environment: CellProfiler 4.2.8 (same release as the pipeline run)
Usage: CP_DATA_ROOT=<data folder> python segment_nuclei_cellprofiler.py
"""
import csv
import io
import os
import re
from pathlib import Path

import numpy as np
import tifffile

# Data locations: set CP_DATA_ROOT to the data folder (layout as in the repository README).
ROOT = Path(os.environ.get("CP_DATA_ROOT", ".")).resolve()
CPPIPE = Path(__file__).resolve().parents[2] / "pipelines" / "cellprofiler" / "2_cell_painting_measurement.cppipe"
SRC = ROOT / "max_projections"
OUT = ROOT / "example_segmentation" / "_intermediate"
IMAGE_CSV = ROOT / "measurements" / "CellPainting_Image.csv"

# CellProfiler's help loader calls os.path.relpath against the current directory and
# fails on Windows if that is on a different drive than the install (e.g. C: vs D:).
# All paths in this script are absolute, so it is safe to move to the home folder.
_SCRIPT_DIR = Path(__file__).resolve().parent
os.chdir(Path.home())

import cellprofiler_core.preferences as cpprefs
cpprefs.set_headless()

# register the one CellProfiler module we need so the pipeline loader can find it
from cellprofiler.modules.identifyprimaryobjects import IdentifyPrimaryObjects
from cellprofiler_core.utilities.core.modules import add_module_for_tst
add_module_for_tst(IdentifyPrimaryObjects)

from cellprofiler_core.image import Image, ImageSetList
from cellprofiler_core.measurement import Measurements
from cellprofiler_core.object import ObjectSet
from cellprofiler_core.pipeline import Pipeline
from cellprofiler_core.workspace import Workspace

# import FOV list from the cell segmentation script so both stay in sync
import ast
_seg_src = (_SCRIPT_DIR / "segment_control_mito.py").read_text(encoding="utf-8")
FOVS = ast.literal_eval(re.search(r"FOVS = (\[.*?\n\])", _seg_src, re.S).group(1))


def load_nuclei_module():
    text = CPPIPE.read_text(encoding="utf-8")
    header = text.split("\n\n")[0].replace("ModuleCount:21", "ModuleCount:1")
    block = re.search(r"\nIdentifyPrimaryObjects:\[module_num:\d+.*?(?=\n\n)", text, re.S).group(0)
    block = re.sub(r"module_num:\d+", "module_num:1", block, count=1)
    pipe = Pipeline()
    pipe.load(io.StringIO(header + "\n" + block + "\n"))
    module = pipe.modules()[0]
    assert module.module_name == "IdentifyPrimaryObjects"
    assert module.x_name.value == "DNA" and module.y_name.value == "Nuclei"
    return pipe, module


def main():
    pipe, module = load_nuclei_module()
    cp_counts = {int(r["ImageNumber"]): int(float(r["Count_Nuclei"]))
                 for r in csv.DictReader(open(IMAGE_CSV))}
    OUT.mkdir(parents=True, exist_ok=True)
    for name, stem, imgnum in FOVS:
        raw = tifffile.imread(SRC / f"{stem}p20-ch01t01.tiff")
        assert raw.dtype == np.uint16
        # NamesAndTypes "intensity range from image metadata": uint16 -> /65535
        dna = raw.astype(np.float32) / 65535.0
        isl = ImageSetList()
        image_set = isl.get_image_set(0)
        image_set.add("DNA", Image(dna))
        object_set = ObjectSet()
        ws = Workspace(pipe, module, image_set, object_set, Measurements(), isl)
        module.run(ws)
        labels = object_set.get_objects("Nuclei").segmented.astype(np.uint16)
        n = int(labels.max())
        flag = "" if n == cp_counts[imgnum] else "  <-- MISMATCH"
        print(f"  {name}: {n} nuclei (CellProfiler Count_Nuclei = {cp_counts[imgnum]}){flag}")
        tifffile.imwrite(OUT / f"{name}_nuclei.tif", labels)


if __name__ == "__main__":
    main()
