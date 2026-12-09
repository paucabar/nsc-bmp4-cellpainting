"""Command-line entry point: ``python -m nsc_cellpainting <step> --config FILE [--config FILE ...]``.

Steps, in pipeline order (each reads the outputs of the previous ones from paths.output_dir):

  preprocess           CellProfiler tables -> well_profiles.csv             (cell-analysis env)
  analyse              feature filters, Z-scores, MAP, paired t + BH         (cell-analysis env)
  pca                  PCA scores + Fig. 1B                                  (cell-analysis env)
  heatmap              Fig. 1C                                               (cell-analysis env)
  panels               Fig. 1A + Suppl. Fig. 1A image panels                 (base env: tifffile,
                                                                              scikit-image)
  source-data          source-data workbook                                  (base env: openpyxl)
  benchmark-f1         CellposeSAM benchmark summary, all / plate-map fields (any env)
  export-measurements  plate-map subset of the CellProfiler tables           (any env)

``all`` runs preprocess, analyse, pca, heatmap, panels, source-data and benchmark-f1 in
one environment (only possible if it has every package; the paper used two, see README).
"""

from __future__ import annotations

import argparse
import sys

from .config import load_config

STEPS = ["preprocess", "analyse", "pca", "heatmap", "panels", "source-data", "benchmark-f1",
         "export-measurements"]
ALL = ["preprocess", "analyse", "pca", "heatmap", "panels", "source-data", "benchmark-f1"]


def _run_step(step: str, cfg: dict, overwrite: bool) -> None:
    if step == "preprocess":
        from . import preprocess as m
    elif step == "analyse":
        from . import analysis as m
    elif step == "pca":
        from . import pca as m
    elif step == "heatmap":
        from . import heatmap as m
    elif step == "panels":
        from . import panels as m
    elif step == "source-data":
        from . import source_data as m
    elif step == "benchmark-f1":
        from . import segmentation_benchmark as m
    elif step == "export-measurements":
        from . import measurements_export as m
    else:  # pragma: no cover - argparse restricts the choices
        raise SystemExit(f"unknown step {step}")
    print(f"\n=== {step} ===")
    m.run(cfg, overwrite=overwrite)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="python -m nsc_cellpainting",
                                description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("step", choices=STEPS + ["all"])
    p.add_argument("--config", action="append", required=True,
                   help="YAML config; repeat to merge (later files override earlier ones)")
    p.add_argument("--data-root", help="override paths.data_root")
    p.add_argument("--output-dir", help="override paths.output_dir")
    p.add_argument("--overwrite", action="store_true", help="replace existing outputs")
    args = p.parse_args(argv)

    overrides: dict = {}
    if args.data_root:
        overrides.setdefault("paths", {})["data_root"] = args.data_root
    if args.output_dir:
        overrides.setdefault("paths", {})["output_dir"] = args.output_dir
    cfg = load_config(args.config, overrides or None)

    for step in (ALL if args.step == "all" else [args.step]):
        _run_step(step, cfg, args.overwrite)
    return 0


if __name__ == "__main__":
    sys.exit(main())
