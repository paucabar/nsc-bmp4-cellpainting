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

RunCellpose comes from CellProfiler-plugins (`active_plugins/runcellpose.py`) at commit
`9a19e1a` of the author's local clone: upstream `CellProfiler/CellProfiler-plugins` commit
`2a17dff` plus one local commit that (1) maps `numpy._core` to `numpy.core` so CellProfiler
(numpy 1.x) can read Cellpose 4 output written with numpy 2.x, and (2) adds the local Docker
images `cellpose-custom:4.0.6-cu128` / `cellpose-pretrained:4.0.6-cu128` to the v4 image list.
**This commit is not published yet**; until it is (e.g. on a fork), apply the same two changes
to `runcellpose.py` by hand.

RunCellpose settings used: Cellpose v4 in Docker (`cellpose-custom:4.0.6-cu128`, see `docker/`),
custom model `cpsam_coculture_cellpainting_v4`, input ActinWGA with DNA as the nuclei image,
diameter 80 px, flow threshold 0.4, cell probability threshold 0.0, minimum size 30 px,
objects touching the border removed, GPU on.

## Running

Set the Default Input Folder so that `models/cpsam_coculture_cellpainting_v4` exists in it
(the model is in the Zenodo record), the Default Output Folder to where results should go,
drag the images into the Images module, then e.g.

```
cellprofiler -c -r -p 2_cell_painting_measurement.cppipe -i <input folder> -o <output folder> --plugins-directory <CellProfiler-plugins>/active_plugins
```

Other settings (thresholds, sizes, measurements) are in the files; `IdentifyPrimaryObjects`
(nuclei) uses global two-class Otsu thresholding, diameter 10-200 px, border objects removed.
