# CellProfiler pipelines (CellProfiler 4.2.8.1)

| File | Input | Output |
|---|---|---|
| `1_max_projection.cppipe` | Harmony TIFF export `images/rRRcCCfFFpPP-chNNt01.tiff` (20 planes x 4 channels per field) | maximum-intensity projections `rRRcCCfFFp20-chNNt01.tiff` (16-bit) in `<Default Output Folder>/max_projections` |
| `2_cell_painting_measurement.cppipe` | the projections | `CellPainting_{Image,Cells,Nuclei,Cytoplasm,Experiment}.csv` in `<Default Output Folder>/measurements`, outline overlays in `<Default Output Folder>/outlines` |

Channels: ch01 DNA (Hoechst), ch02 ConA, ch03 ActinWGA (phalloidin + WGA), ch04 Mito.

## Provenance

Both files were extracted with `tools/cpproj_to_cppipe.py --portable` from the CellProfiler
projects used for the paper (`max-projection-pipeline.cpproj`,
`cell-painting-pipeline-v3.cpproj`; the image file lists stored in the projects are not
included). The pipeline text stored in the measurement project is identical to the one
recorded by the run itself in `CellPainting_Experiment.csv` (CellProfiler_Version 4.2.8.1;
SHA-256 of the text `36b38210...8c81`). Projection pipeline text SHA-256: `b2392784...0f32`.

`--portable` changed only folder settings (everything else is verbatim):

| Module | Setting | As run | Here |
|---|---|---|---|
| SaveImages x4 (pipeline 1) | Output file location | absolute folder `.../max_projections` | Default Output Folder sub-folder `max_projections` |
| RunCellpose | Location of the pre-trained model file | Default Input Folder sub-folder on the analysis machine | Default Input Folder sub-folder `models` |
| SaveImages | Output file location | absolute folder `.../Results_v3/outlines` | Default Output Folder sub-folder `outlines` |
| ExportToSpreadsheet | Output file location | absolute folder `.../Results_v3/measurements` | Default Output Folder sub-folder `measurements` |

Both portable files load without errors in CellProfiler 4.2.8.1 with the plugin below
(checked 2026-12-09); they were not re-run on images.

## RunCellpose plugin

RunCellpose comes from CellProfiler-plugins (`active_plugins/runcellpose.py`): upstream
[CellProfiler/CellProfiler-plugins](https://github.com/CellProfiler/CellProfiler-plugins)
commit `2a17dffe13de8f5e397f42ce2cc38f772d84fe21` (2025-12-18, "fix cellpose GPU flags (#269)",
on `master`) with two local compatibility edits, stored here as `runcellpose_compat.patch`:

1. **numpy `_core` shim.** Cellpose 4 (numpy 2.x) writes its output with pickle references to
   `numpy._core`, a module that does not exist in numpy 1.x, which CellProfiler 4.2.8 uses.
   The edit maps `numpy._core` to `numpy.core` at import so that the output can be read.
2. **Local Docker images.** Adds `cellpose-pretrained:4.0.6-cu128` and
   `cellpose-custom:4.0.6-cu128` to the selectable Cellpose v4 Docker images. These are local
   builds of Cellpose 4.0.6 with PyTorch for CUDA 12.8, needed for NVIDIA Blackwell
   (RTX 50-series, sm_120) GPUs; the recipe of the custom image is in `../../docker/`.

Neither edit changes the segmentation: the first only lets the result be unpickled, the second
only adds image names to a list. Apply the patch to a clone of CellProfiler-plugins:

```
git clone https://github.com/CellProfiler/CellProfiler-plugins
cd CellProfiler-plugins
git checkout 2a17dffe13de8f5e397f42ce2cc38f772d84fe21
git apply <this repository>/pipelines/cellprofiler/runcellpose_compat.patch
```

The patch file keeps the original line endings (`.gitattributes`); `git apply --check` succeeds
on that commit (checked 2026-12-10).

RunCellpose settings used: Cellpose v4 in Docker (`cellpose-custom:4.0.6-cu128`, see `docker/`),
custom model `cpsam_coculture_cellpainting_v4`, input ActinWGA with DNA as the nuclei image,
diameter 80 px, flow threshold 0.4, cell probability threshold 0.0, minimum size 30 px,
objects touching the border removed, GPU on.

## Running

Set the Default Input Folder so that `models/cpsam_coculture_cellpainting_v4` exists in it
(the model is in the Zenodo record https://doi.org/10.5281/zenodo.25074106), the Default Output Folder to where results should go,
drag the images into the Images module, then e.g.

```
cellprofiler -c -r -p 2_cell_painting_measurement.cppipe -i <input folder> -o <output folder> --plugins-directory <CellProfiler-plugins>/active_plugins
```

Other settings (thresholds, sizes, measurements) are in the files; `IdentifyPrimaryObjects`
(nuclei) uses global two-class Otsu thresholding, diameter 10-200 px, border objects removed.
