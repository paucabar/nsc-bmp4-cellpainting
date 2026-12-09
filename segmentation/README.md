# Cell segmentation model (CellposeSAM fine-tuning and benchmark)

Scripts used to make and evaluate the custom CellposeSAM model
`cpsam_coculture_cellpainting_v4` that segments cells in the CellProfiler pipeline. None of
this is needed to reproduce the figures from the CellProfiler tables. Paths that were
hard-coded for the analysis machine were replaced by arguments; otherwise the code is as run.

| File | Purpose | Environment |
|---|---|---|
| `qupath/export_labels_for_cellpose.groovy` | QuPath script template that exports an image (`*_img.tif`) and its annotated cells as an instance mask (`*_mask.tif`); set `downsample = 1.0` for full resolution (the settings used for the paper export were not recorded; the exported pairs are full resolution) | QuPath |
| `split_data.py` | split image/mask pairs into train/test/eval folders | any Python |
| `setup_benchmark.py` | link the pairs into `data/` and run `split_data.py` | any Python |
| `train_cpsam.py` | fine-tune CellposeSAM on `data/splits/train` (validation loss on `data/splits/test`) | Cellpose 4 |
| `benchmark.py`, `segmentation_evaluator.py` | F1 / precision / recall at IoU 0.50-0.90 on `data/splits/eval`, fine-tuned vs pretrained | Cellpose 4 |
| `example_fields/segment_nuclei_cellprofiler.py`, `example_fields/segment_control_mito.py` | segment the example Control fields shown in Suppl. Fig. 1A (cells with the model, nuclei with the pipeline's IdentifyPrimaryObjects settings) | CellProfiler 4.2.8; Cellpose 4 |

## What was done (sources: project notes and `methods` text of the analysis; checks noted)

* **Ground truth**: 96 fields of the same plate, two-channel images (DNA, ActinWGA; maximum
  projections prepared with the PTBIOP Operetta importer for Fiji), cells outlined by hand in
  QuPath and exported as 1080 x 1080 instance masks. Counted from the 96 image/mask pairs of
  the split folders: 45 Control, 20 BMP4 and 31 fields from co-culture conditions of the same
  plate that are not part of the paper (19 NSC + BEND endothelial cells, 12 NSC + BEND +
  Noggin). (The annotation log lists 46 Control fields, i.e. 97 in total.) The GT images are a separate export of the same fields, not the
  CellProfiler projections; their file names use the Harmony row/column (`R05-C01` = well E1)
  but the field numbering may not match the projection file names (project notes).
* **Split**: `setup_benchmark.py --eval_fraction 0.05 --test_fraction 0.05 --seed 7`
  (re-derived 2026-12-09: this call reproduces the published split exactly): 86 train /
  5 test / 5 eval. Cellpose skipped 3 training images with fewer than 5 masks (83 used).
* **Training**: `train_cpsam.py` (learning rate 1e-5, weight decay 0.1, 200 epochs, from
  the CellposeSAM base model), Cellpose 4.0.8 (confirmed by the author). The exact command
  line was not recorded; the equivalent is
  `python train_cpsam.py --model_name cpsam_coculture_cellpainting_v4 --n_epochs 200`
  run from this folder after `setup_benchmark.py` (train/test folders under `data/splits/`;
  the script's default is 400 epochs).
* **Benchmark** (`benchmark.py --also_pretrained`): mean F1 over IoU 0.50-0.90 on the 5 eval
  fields 0.702 fine-tuned vs 0.611 pretrained (`python -m nsc_cellpainting benchmark-f1`
  recomputes this from the saved per-image tables; 0.7025 has been quoted as 0.703).
  **Caveat:** one of the 5 eval fields (R01-C06-F20, well A6) is a co-culture field. On the 4
  Control/BMP4 eval fields only: F1 0.684 fine-tuned vs 0.578 pretrained.
  Also note that `benchmark.py` runs Cellpose with `diameter=None` and default settings,
  not with the pipeline settings (diameter 80, minimum size 30, border objects removed), and
  locally (Cellpose 4.0.8) rather than in the pipeline's Docker image (Cellpose 4.0.6).
* **Pipeline**: the model file used by CellProfiler is byte-identical to the trained
  `cpsam_coculture_cellpainting_v4` (checked 2026-12-09).

## Reproducing from a paper-only data deposit

The paper deposit is planned to contain the Control and BMP4 ground truth only (65 fields).
With it you can re-run `benchmark.py` on the 4 Control/BMP4 eval fields, but not retrain the
model exactly (31 training/test/eval fields come from conditions outside the paper). The model
weights themselves are deposited (Zenodo).

## Example fields (Suppl. Fig. 1A inputs)

```
CP_DATA_ROOT=<data folder> python example_fields/segment_nuclei_cellprofiler.py   # CellProfiler env
CP_DATA_ROOT=<data folder> python example_fields/segment_control_mito.py --diameter 80   # Cellpose env, GPU
```

`<data folder>` needs `max_projections/`, `measurements/CellPainting_Image.csv` and
`models/cpsam_coculture_cellpainting_v4`; output goes to `<data folder>/example_segmentation/`.
Checked 2026-12-09: both scripts, as committed here, reproduce the published label PNGs and
nucleus label images pixel for pixel (Cellpose 4.0.8, CellProfiler 4.2.8.1). The
`<name>_composite.tif` files of the original folder came from a separate helper script and
are not needed for the figure.
