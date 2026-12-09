# Environments

The paper outputs were produced in two existing conda environments on Windows 11. Their
contents were exported read-only on 2026-12-09, after the paper outputs were made; whether
packages changed in between is not recorded, but the regression run of 2026-12-09 reproduced
the published outputs with exactly these versions (see README). No fresh install from these
files has been tested.

| Steps | Environment | Files |
|---|---|---|
| `preprocess`, `analyse`, `pca`, `heatmap` (and `benchmark-f1`, `export-measurements`) | `cell-analysis`: Python 3.11.15, numpy 2.4.3, pandas 2.3.3, scipy 1.17.1 (pip), scikit-learn 1.8.0, matplotlib 3.10.9 | `../environment.yml` (`conda env export --no-builds`), `cell-analysis.explicit.txt` (`conda list --explicit`; does not include the three pip packages: scipy 1.17.1, palettable 3.3.3, pycomplexheatmap 1.8.5, the last two unused here) |
| `panels`, `source-data` | Anaconda `base`: Python 3.12.7, numpy 1.26.4, pandas 2.2.2, scipy 1.13.1, matplotlib 3.9.2, openpyxl 3.1.5, tifffile 2023.4.12, scikit-image 0.24.0 | `base.full.yml`, `base.explicit.txt`, minimal subset `figures-base.yml` |

Why two: `cell-analysis` lacks openpyxl, tifffile and scikit-image, and no environment was
modified for this release. The PCA must run with scikit-learn 1.8.0 to reproduce the
published component signs exactly; the analysis tables themselves do not depend on it.

One environment for everything: install `environment.yml` and add
`openpyxl tifffile scikit-image` (or `pip install -e ".[figures,test]"`). Expect identical
tables; the image panels and workbook should match too, but this combination was not run.

Segmentation (not needed to reproduce the figures from the CellProfiler tables):
* CellProfiler 4.2.8.1 with the RunCellpose plugin (see `../pipelines/cellprofiler/README.md`).
* Cellpose 4.0.6 inside Docker image `cellpose-custom:4.0.6-cu128` for the pipeline
  (`../docker/`), Cellpose 4.0.8 in a local `cpsam` environment for fine-tuning and the
  benchmark (`../segmentation/README.md`). The `cpsam` environment was not exported here.
