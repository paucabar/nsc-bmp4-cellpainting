"""Summaries of the CellposeSAM segmentation benchmark, overall and for the plate-map wells only.

Input: the per-image, per-IoU-threshold tables written by ``segmentation/benchmark.py``
(``finetuned_results.csv`` and ``pretrained_results.csv``; columns Image_Name, Threshold,
F1, Precision, Recall, TP, FP, FN). The summary is the one benchmark.py prints: metrics
averaged over images at each IoU threshold (0.50-0.90), then over thresholds.

The held-out evaluation set of the paper model (cpsam_coculture_cellpainting_v4) has five
fields; one of them (R01-C06-F20, well A6) comes from a co-culture condition that is not
part of the paper. The ``plate-map wells only`` rows recompute the summary on the evaluation
fields whose well is in the plate map (paper: R04-C01-F35 = Control D1; R05-C01-F36,
R05-C01-F37 = BMP4 E1; R07-C01-F0 = BMP4 G1). No model is re-run.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd

from .config import output_path, require_path
from .plate import load_plate_map, well_label

FIELD_RE = re.compile(r"R(\d+)-C(\d+)-F(\d+)")
METRICS = ["F1", "Precision", "Recall"]


def field_of(image_name: str) -> tuple[str, int]:
    """'..._NSC_Cellpainting - R01-C06-F20_Projected...' -> ('A6', 20)."""
    m = FIELD_RE.search(image_name)
    if not m:
        raise ValueError(f"no R##-C##-F## field id in {image_name!r}")
    return well_label(int(m.group(1)), int(m.group(2))), int(m.group(3))


def summarise(rows: pd.DataFrame) -> dict:
    """Mean over images per IoU threshold, then mean over thresholds (as benchmark.py)."""
    by_thresh = rows.groupby("Threshold")[METRICS].mean()
    out = {m: float(np.mean(by_thresh[m].values)) for m in METRICS}
    out["n_images"] = int(rows["Image_Name"].nunique())
    return out


def run(cfg: dict, overwrite: bool = False) -> pd.DataFrame:
    """Write <output>/segmentation_benchmark/{summary,per_image}.tsv."""
    out_sum = output_path(cfg, "segmentation_benchmark", "summary.tsv")
    out_img = output_path(cfg, "segmentation_benchmark", "per_image.tsv")
    for p in (out_sum, out_img):
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")
    folder = require_path(cfg, "paths", "benchmark_results_dir")
    wells = set(load_plate_map(require_path(cfg, "plate_map"))["well"])

    summary, per_image = [], []
    for model, fname in (("fine-tuned", "finetuned_results.csv"), ("pretrained", "pretrained_results.csv")):
        rows = pd.read_csv(folder / fname)
        rows["well"] = [field_of(n)[0] for n in rows["Image_Name"]]
        rows["in_plate_map"] = rows["well"].isin(wells)
        for subset, sub in (("all evaluation fields", rows),
                            ("plate-map wells only", rows[rows["in_plate_map"]])):
            summary.append({"model": model, "subset": subset, **summarise(sub)})
        img = rows.groupby(["Image_Name", "well", "in_plate_map"])[METRICS].mean().reset_index()
        img.insert(0, "model", model)
        per_image.append(img)

    summary = pd.DataFrame(summary)
    pd.concat(per_image).to_csv(out_img, sep="\t", index=False, float_format="%.4f")
    summary.to_csv(out_sum, sep="\t", index=False, float_format="%.4f")
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print(f"Saved {out_sum}")
    return summary
