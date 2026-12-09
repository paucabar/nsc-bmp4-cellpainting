# Cellpose Docker image used by the CellProfiler pipeline

The RunCellpose module of `pipelines/cellprofiler/2_cell_painting_measurement.cppipe` runs
Cellpose in Docker, image `cellpose-custom:4.0.6-cu128` (Cellpose 4.0.6, PyTorch 2.11.0 built
for CUDA 12.8, needed for RTX 50-series GPUs). The image was built locally; it is not on a
registry.

`Dockerfile.cellpose-custom` is a copy of the recipe for that image, `docker/Dockerfile.custom`
in https://github.com/paucabar/nsc-live-cell-analysis (commit `3e80275`, MIT licence, same
author). Per the project notes this is the recipe of the image used for the paper run; the
image itself was not re-inspected for this release (Docker was not running). The recipe
file was committed to that repository on 2026-11-28.

Build:

```
docker build -f docker/Dockerfile.cellpose-custom -t cellpose-custom:4.0.6-cu128 .
```

Windows set-up of CellProfiler 4.2.8 + RunCellpose + Docker GPU, step by step:
`docker/SETUP_CELLPROFILER.md` in the same nsc-live-cell-analysis repository.

On older GPUs the official image `cellprofiler/runcellpose_with_pretrained:4.0.6` (Cellpose
4.0.6, CUDA 11.8) should give the same model; it was not used for the paper.
