# nsc-bmp4-cellpainting

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25105358.svg)](https://doi.org/10.5281/zenodo.25105358)

Cell Painting profiling of Control vs BMP4-treated adult neural stem cells. The Python
package is imported as `nsc_cellpainting`.

This repository holds the code for the Cell Painting analysis of *<article title>*
(citation to be added on publication): morphological profiles of adult mouse neural stem
cells (NSCs) kept proliferating (Control, vehicle) or made quiescent with BMP4, imaged on an
Operetta CLS and analysed with CellProfiler.

It turns CellProfiler single-cell tables into one profile per well, filters and normalises
the features, tests BMP4 against Control with the mouse as the pairing unit, and plots the
results (PCA and a feature heatmap). The CellProfiler pipelines, the Cellpose
model training/benchmark scripts, the Docker recipe used for segmentation and the scripts
used to prepare the image deposit are included.

## Contents

| Folder | What |
|---|---|
| `src/nsc_cellpainting/` | the analysis package; command line `python -m nsc_cellpainting` |
| `config/` | `paper_ctrl_bmp4.yaml` (all paper parameters), `local.example.yaml` (your paths) |
| `data/plate_map_ctrl_bmp4.csv` | the 16 wells analysed: well, sample (mouse), condition, replicate (well) |
| `pipelines/cellprofiler/` | max-projection and measurement pipelines (`.cppipe`), RunCellpose compatibility patch and notes |
| `docker/` | recipe of the Cellpose 4.0.6 / CUDA 12.8 image used by RunCellpose |
| `segmentation/` | CellposeSAM fine-tuning, split and benchmark scripts |
| `envs/`, `environment.yml` | exported conda environments that produced the outputs |
| `reference/` | frozen paper tables used by the regression test |
| `tests/` | unit tests and the end-to-end regression test |
| `tools/` | deposit preparation (Harmony index filter, ground-truth images); `.cpproj` → `.cppipe` extraction; output comparison used for the regression |

## Install

No package needs to be installed; run from the repository root with `src` on the path, or
`pip install -e .` into an environment.

The paper outputs were made in one conda environment, exported as `environment.yml`
(Python 3.11, numpy 2.4.3, pandas 2.3.3, scipy 1.17.1, scikit-learn 1.8.0, matplotlib 3.10.9);
details and lock files in `envs/`.

```
git clone https://github.com/paucabar/nsc-bmp4-cellpainting
cd nsc-bmp4-cellpainting
conda env create -f environment.yml          # -> env "nsc-cellpainting"
```

Run every command from an activated environment (`conda activate nsc-cellpainting`).
On Windows, calling the environment's `python.exe` directly without activating it can
crash on `import numpy`, because the MKL libraries are only found on the activated `PATH`.

`tools/make_gt_images.py` also needs tifffile (`pip install -e ".[tools]"`). No fresh
installation from these files has been tested; the outputs were reproduced in the original
environment.

## Data

Expected layout of the data folder (`paths.data_root`). The images, tables, ground truth and
model are deposited in public archives: CellposeSAM model and benchmark tables at Zenodo
(https://doi.org/10.5281/zenodo.25074106); images, ground truth and tables at the BioImage Archive (accession to be
added):

```
<data_root>/
  measurements/CellPainting_Image.csv, _Cells.csv, _Nuclei.csv, _Cytoplasm.csv   # CellProfiler tables
  cellpose_benchmark/results_v4/{finetuned,pretrained}_results.csv   # only for benchmark-f1
```

Every input folder can be pointed elsewhere in the local config. The tables may hold the
full plate or only the plate-map wells (`export-measurements` writes such a subset).

What each step needs from the data deposit (everything else is in this repository or is
written by an earlier step):

| Step | Files to download |
|---|---|
| `preprocess` (then `analyse`, `pca`, `heatmap`), regression test | the four CellProfiler tables `CellPainting_{Image,Cells,Nuclei,Cytoplasm}.csv` → `measurements/` |
| `benchmark-f1` | `finetuned_results.csv`, `pretrained_results.csv` → `cellpose_benchmark/results_v4/` |
| `segmentation/` scripts | model weights `cpsam_coculture_cellpainting_v4` (Zenodo, https://doi.org/10.5281/zenodo.25074106); ground-truth image/mask pairs (`*_img.tif`, `*_mask.tif`, deposited ready to use); see `segmentation/README.md` |
| from raw images | Harmony TIFF export of the 16 wells (with the filtered `index.xml`) |

From raw images to tables (not needed to reproduce the figures from the tables):

1. Harmony 5.3 export of the plate as TIFF (20 planes x 4 channels per field; ch01 DNA,
   ch02 ConA, ch03 ActinWGA, ch04 Mito; 0.5934 µm/px, 1080 x 1080 px, 58 fields per well).
2. `pipelines/cellprofiler/1_max_projection.cppipe` → maximum-intensity projections.
3. `pipelines/cellprofiler/2_cell_painting_measurement.cppipe` → the four tables. Cells are
   segmented by RunCellpose with the fine-tuned CellposeSAM model
   `cpsam_coculture_cellpainting_v4` in Docker (`docker/`), nuclei by Otsu thresholding,
   cytoplasm = cell minus nucleus.

### Deposit preparation (`tools/`)

Two helper scripts were used to prepare the image deposit; they are not needed to reproduce
the analysis. Both only read their inputs and write to a separate output folder.

* `tools/filter_harmony_index.py` filters the Harmony `index.xml` (and `image.index.txt`) of
  the full 32-well export to the 16 paper wells, keeping every remaining line byte for byte,
  so that the deposited 16-well image folder opens in Bio-Formats/Fiji as a plate:

  ```
  python tools/filter_harmony_index.py <export>/images <out> --wells r01c01,r01c02,r02c01,r02c02,r03c01,r03c02,r04c01,r04c02,r05c01,r05c02,r06c01,r06c02,r07c01,r07c02,r08c01,r08c02
  ```

* `tools/make_gt_images.py` builds the two-channel ground-truth images (`*_img.tif`: DNA,
  ActinWGA) that go with the hand-drawn masks (`*_mask.tif`) from the maximum projections:

  ```
  python tools/make_gt_images.py <max_projections> <masks folder> <out> [--compare <original *_img.tif folder>]
  ```

  The field numbers in the ground-truth file names are **0-based** (PTBIOP Operetta importer),
  so `R04-C01-F35` is Harmony field 36 (`r04c01f36p20-ch01t01.tiff`, `...-ch03t01.tiff`). The
  rebuilt images were pixel-identical to the annotated ones for all 65 Control/BMP4 pairs
  (2026-12-10). The deposit holds the finished pairs, so users do not need to run this.

## Reproduce the paper

```
cp config/local.example.yaml config/local.yaml     # then set data_root and output_dir
CFG="--config config/paper_ctrl_bmp4.yaml --config config/local.yaml"

python -m nsc_cellpainting preprocess $CFG
python -m nsc_cellpainting analyse    $CFG
python -m nsc_cellpainting pca        $CFG
python -m nsc_cellpainting heatmap    $CFG
python -m nsc_cellpainting benchmark-f1 $CFG
```

(`PYTHONPATH=src` if the package is not installed.) Steps refuse to overwrite existing
outputs unless `--overwrite` is given. `preprocess` reads the full-plate tables (7.5 GB) into
memory (peak 6.8 GB measured); with 16-well tables much less. Everything else takes seconds.

| Step | Output (under `paths.output_dir`) | Paper |
|---|---|---|
| `preprocess` | `well_profiles.csv`, `qc/wells.tsv` | Methods counts (683/928 fields, 8,538/9,442 cells) |
| `analyse` | tables only: `analysis/stats_vs_control.tsv`, `qc_excluded_features.tsv`, `features_analysed.tsv`, `replicate_map_score.txt`, `summary.json` | 3,136 → 2,341 features, MAP 0.812, 1,277 significant (491 up), Mito 99/329 |
| `pca` | `pca/pca_scores.csv` (scores and % variance), `figures/pca_control_bmp4.{pdf,svg,png}` | PCA (PC1 62 %, PC2 13 %) |
| `heatmap` | `figures/heatmap_by_channel_types_wavelength{,_fig}.{pdf,svg,png}` | feature heatmap (`_fig` = design used in the article) |
| `benchmark-f1` | `segmentation_benchmark/summary.tsv`, `per_image.tsv` | segmentation F1 (Methods) |
| `export-measurements` | `measurements_subset/*.csv` | 16-well tables for deposit |

## Method (paper settings; all in `config/paper_ctrl_bmp4.yaml`)

1. **Fields**: image sets of the 16 plate-map wells; fields without segmented cells are
   dropped (no focus or density filter).
2. **Cells**: only cells with exactly one nucleus (`Children_Nuclei_Count == 1`).
3. **Well profiles**: mean of every feature over the kept cells of a well, separately for
   Cells, Nuclei (nucleus of a kept cell) and Cytoplasm (same object number); wells with
   < 10 cells would be dropped (none are).
4. **Feature filters**: features missing in > 20 % of wells or with variance < 1e-6 are
   removed (3,347 → 3,136).
5. **Normalisation**: each feature Z-scored to the Control wells (Control mean and SD);
   features with Control SD ≈ 0 are only mean-centred; ±inf → missing.
6. **Reproducibility filter**: features whose within-condition SD exceeds 2 (Z units) in
   either condition are removed (→ 2,341).
7. **MAP**: mean average precision of retrieving same-condition wells by profile correlation.
8. **Statistics**: the 2 wells of each mouse are averaged; two-sided paired t test of BMP4 vs
   Control across the 4 mice; Benjamini–Hochberg over all 2,341 features; q < 0.05.
9. **PCA**: features standardised across the 16 wells (missing → 0), first two components.

## Use on your own data

* Write a plate map (`well, sample, condition, replicate`): `sample` is the biological
  replicate used for pairing; every sample needs wells in the control and each treatment.
* Copy `config/paper_ctrl_bmp4.yaml`, set `experiment.control` / `treatment` /
  `conditions`, `plate_map`, the table prefix and, if needed, the thresholds.
* The tables must come from a pipeline with objects named `Cells`, `Nuclei` (child of Cells
  via RelateObjects) and `Cytoplasm` (IdentifyTertiaryObjects), and the Image table must have
  `Metadata_Row`, `Metadata_Col` and `Count_Cells`.
* `preprocess`, `analyse` and `export-measurements` are generic; `pca` expects samples named
  S1–S4 for its marker shapes; `heatmap` expects the four channel names DNA, ConA, ActinWGA,
  Mito and conditions Control/BMP4.
  More than one treatment works in `analyse` (BH over all features x treatments, as in the
  original code), but the summary and the plots report `experiment.treatment` only.

## Known quirks (kept so the published numbers are reproduced)

* **PCA is not bit-reproducible.** For a 16 x 2,341 matrix scikit-learn's default solver is
  a randomized SVD without a fixed seed, so PCA scores change between runs by ~1e-9 to 1e-6
  (scores range ±60); the figure PNG does not change. The component signs in the article were
  obtained with scikit-learn 1.8.0.
* **Heatmap channel blocks** assign each feature to the *first* channel in its name, so
  colocalisation features such as `ConA_Mito` count under ConA: 85 Mito columns, while the
  text counts all features that involve Mito (99 of 329).
* **One kept cell has no cytoplasm** (well D2, field 56: a 102-px cell inside its 851-px
  nucleus), so Cytoplasm means use 8,537 cells and Cells/Nuclei means 8,538.
* `well_profiles.csv` is written with 6 significant digits and the analysis reads it back, as
  in the paper; the heatmap orders columns by the 6-digit `mean_diff` of
  `stats_vs_control.tsv`.
* `mean_diff` is in Control-SD units (difference of Z-score means), not in raw units.
* The segmentation benchmark (`segmentation/README.md`) used Cellpose defaults
  (`diameter=None`) rather than the pipeline settings, and one of its 5 evaluation fields is
  from a co-culture condition outside the paper (F1 0.702 on 5 fields; 0.684 on the 4
  Control/BMP4 fields; pretrained 0.611 / 0.578).

## Tests and regression

```
python -m pytest tests                       # unit tests (or: python tests/run_tests.py)
NSC_CP_LOCAL_CONFIG=config/local.yaml python tests/run_tests.py -k regression
```

The regression test reruns `preprocess`, `analyse` and `pca` on the paper tables into a
temporary folder and checks that `well_profiles.csv`, `stats_vs_control.tsv`,
`qc_excluded_features.tsv` and the MAP report are byte-identical to `reference/`, that all
counts match, that `analyse` writes no figures, and that PCA scores agree within 1e-6 of
their range. The PCA and heatmap figures can be compared with `tools/compare_outputs.py` (PNG
pixels; PDF/SVG content ignoring timestamps and random ids). On 2026-12-09 every paper output
was reproduced this way (tables byte-identical; figures identical apart from embedded
dates/ids; PCA coordinates within 2e-6 pt).

## Provenance

* The numerical functions in `src/nsc_cellpainting/profiles.py` are copied unchanged from
  `hcs_analysis` (https://github.com/paucabar/incucyte-data-analysis, commit `3e54dae`).
* Pixel size: Harmony `images/index.xml` (`ImageResolutionX` 5.93376e-7 m, `BinningX` 2).
* Plate layout (rows A–D Control, E–H BMP4; rows A/E = mouse S1 … D/H = S4; columns 1–2 =
  technical replicate wells): the plate map of the first analysis of this plate
  (2026-05-15) and the experiment notes ("4 biological samples, 2 technical replicates each").
* CellposeSAM v4 training: see `segmentation/README.md`.

## Citation

See `CITATION.cff`. Release v1.0.0 is archived on Zenodo, https://doi.org/10.5281/zenodo.25105359
(all versions: https://doi.org/10.5281/zenodo.25105358). Please also cite the article (reference to be
added on publication).

## Related repositories

- [exm-mito-analysis](https://github.com/paucabar/exm-mito-analysis): the
  expansion-microscopy mitochondria analysis of the same paper.
- [exmseg](https://github.com/paucabar/exmseg): the 3D segmentation models used to
  pre-annotate the expansion-microscopy volumes before manual curation.

## License

Apache License 2.0 (see `LICENSE`).
