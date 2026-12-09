"""Image panels: representative fields per channel (Fig. 1A) and the workflow panel (Suppl. Fig. 1A).

Both read the maximum-intensity projections written by the CellProfiler projection pipeline
(``r{row}c{col}f{field}p20-ch{channel}t01.tiff``) and need ``tifffile``; the workflow panel
also needs ``scikit-image`` and ``Pillow`` and the example segmentation PNGs (see
``segmentation/example_fields/``).

Display: linear, no gamma. Channel panel: the same display range per channel in both
rows (1st-99.8th percentile of both crops pooled), so brightness is comparable between
conditions. Workflow panel: 1st-99.8th percentile of the crop.

Scale bars have no text; their length in micrometres is given in the figure legend. The
bar length in pixels is ``scale_bar_um / imaging.pixel_size_um``. The paper panels were drawn
with a pixel size of 0.2982 um and a 20 um setting, i.e. a 67.07-pixel bar, which at the
true pixel size (0.5934 um, Harmony index.xml) is 39.80 um; the legends state 40 um. The
paper config therefore sets ``scale_bar_um: 39.798792756539235`` so the bar is drawn exactly
as published; use 40 for new figures.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .config import output_path, require_path
from .style import save_figure


def _rc():
    import matplotlib
    matplotlib.rcParams.update({"font.family": "sans-serif",
                                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                                "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none"})


def projection_path(src: Path, stem: str, channel_suffix: str) -> Path:
    return src / f"{stem}p20-{channel_suffix}t01.tiff"


# ── Fig. 1A ───────────────────────────────────────────────────────────────────

def channels_panel(cfg: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import tifffile

    pc = cfg["figures"]["channels_panel"]
    src = require_path(cfg, "paths", "max_projections_dir")
    crop = pc["crop_px"]
    fields = [(f["label"], f["stem"], tuple(f["origin_xy"])) for f in pc["fields"]]
    channels = [(c["suffix"], c["title"], tuple(c["rgb"])) for c in pc["channels"]]
    pct = tuple(pc["percentiles"])

    def load_crop(stem, ch, origin):
        x0, y0 = origin
        img = tifffile.imread(projection_path(src, stem, ch)).astype(float)
        assert 0 <= x0 and 0 <= y0 and x0 + crop <= img.shape[1] and y0 + crop <= img.shape[0], \
            f"crop {origin} + {crop} px outside {stem} ({img.shape})"
        return img[y0:y0 + crop, x0:x0 + crop]

    crops = {(r, ch): load_crop(stem, ch, origin)
             for r, stem, origin in fields for ch, _, _ in channels}
    ranges = {}
    for ch, _, _ in channels:
        both = np.concatenate([crops[(r, ch)].ravel() for r, *_ in fields])
        ranges[ch] = np.percentile(both, pct)
        print(f"{ch} display range: {ranges[ch][0]:.0f}-{ranges[ch][1]:.0f}")

    _rc()
    fig, axs = plt.subplots(len(fields), len(channels), figsize=tuple(pc["figsize_in"]),
                            gridspec_kw={"wspace": 0.03, "hspace": 0.03})
    for i, (row, *_rest) in enumerate(fields):
        for j, (ch, title, rgb) in enumerate(channels):
            ax = axs[i, j]
            lo, hi = ranges[ch]
            x = np.clip((crops[(row, ch)] - lo) / (hi - lo), 0, 1)
            ax.imshow(x[..., None] * np.array(rgb), interpolation="nearest")
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            if i == 0:
                ax.set_title(title, fontsize=8, pad=3)
            if j == 0:
                ax.set_ylabel(row, fontsize=8, labelpad=3)
    # scale bar on the bottom-left tile, 18 px from the bottom-right corner
    ax = axs[-1, 0]
    n = crop
    L = pc["scale_bar_um"] / cfg["imaging"]["pixel_size_um"]
    ax.plot([n - 18 - L, n - 18], [n - 18, n - 18], color="white", lw=2, solid_capstyle="butt")
    return fig


# ── Suppl. Fig. 1A ────────────────────────────────────────────────────────────

def labels_from_rgb(rgb: np.ndarray) -> np.ndarray:
    """Integer labels from an RGB label image (each object has a unique colour; black = 0)."""
    flat = rgb.reshape(-1, 3).astype(np.int64)
    key = flat[:, 0] * 65536 + flat[:, 1] * 256 + flat[:, 2]
    _, lab = np.unique(key, return_inverse=True)
    lab = lab.reshape(rgb.shape[:2])
    lab[(rgb == 0).all(axis=2)] = 0
    return lab


def workflow_panel(cfg: dict):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import tifffile
    from PIL import Image
    from skimage.segmentation import find_boundaries

    pc = cfg["figures"]["workflow_panel"]
    src = require_path(cfg, "paths", "max_projections_dir")
    seg = require_path(cfg, "paths", "segmentation_examples_dir")
    stem, folder = pc["field"], pc["segmentation_folder"]
    x0, y0 = pc["origin_xy"]
    crop_px = pc["crop_px"]
    channels = [(c["suffix"], c["title"], tuple(c["rgb"])) for c in pc["channels"]]
    pct = tuple(pc["percentiles"])
    outline_rgb = np.array(pc["outline_rgb"]) / 255

    def crop(a):
        return a[y0:y0 + crop_px, x0:x0 + crop_px]

    def channel(suffix):
        img = tifffile.imread(projection_path(src, stem, suffix)).astype(float)
        assert x0 + crop_px <= img.shape[1] and y0 + crop_px <= img.shape[0]
        return crop(img)

    def scaled(x):
        lo, hi = np.percentile(x, pct)
        return np.clip((x - lo) / (hi - lo), 0, 1)

    def rgb_png(name):
        return crop(np.asarray(Image.open(seg / folder / f"{folder}_{name}.png").convert("RGB")))

    chans = {s: channel(s) for s, _, _ in channels}
    cells_rgb = rgb_png("labels")
    nuclei_rgb = rgb_png("nuclei_labels")
    cyto_rgb = cells_rgb.copy()
    cyto_rgb[(nuclei_rgb > 0).any(axis=2)] = 0

    # Overlay: ActinWGA (ch03) grey + DNA (ch01) blue, cell outlines on top
    overlay = scaled(chans["ch03"])[..., None] * np.array([0.85, 0.85, 0.85])
    overlay += scaled(chans["ch01"])[..., None] * np.array([0.35, 0.35, 1.0]) * 0.8
    overlay = np.clip(overlay, 0, 1)
    edge = find_boundaries(labels_from_rgb(cells_rgb), mode="outer")
    overlay[edge] = outline_rgb

    _rc()
    fig, axs = plt.subplots(2, 4, figsize=tuple(pc["figsize_in"]),
                            gridspec_kw={"wspace": 0.03, "hspace": 0.22})
    for j, (s, title, col) in enumerate(channels):
        axs[0, j].imshow(scaled(chans[s])[..., None] * np.array(col), interpolation="nearest")
        axs[0, j].set_title(title, fontsize=7, pad=3, linespacing=1.1)
    for ax, img, title in zip(axs[1], [overlay, nuclei_rgb, cells_rgb, cyto_rgb],
                              ["Overlay", "Nuclei", "Cells", "Cytoplasm"]):
        ax.imshow(img, interpolation="nearest")
        ax.set_title(title, fontsize=7, pad=3)
    axs[1, 0].text(10, 30, "ActinWGA", color="white", fontsize=6, va="center")
    axs[1, 0].text(10, 62, "DNA", color=(0.55, 0.55, 1.0), fontsize=6, va="center")
    for ax in axs.ravel():
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
    L = pc["scale_bar_um"] / cfg["imaging"]["pixel_size_um"]
    axs[0, 0].plot([crop_px - 18 - L, crop_px - 18], [crop_px - 18] * 2, color="white", lw=2,
                   solid_capstyle="butt")
    return fig


def run(cfg: dict, overwrite: bool = False) -> None:
    """Write <output>/figures/<stem>.* for both panels (600 dpi for every format)."""
    import matplotlib.pyplot as plt
    out_dir = output_path(cfg, "figures", "x").parent
    for key, builder in (("channels_panel", channels_panel), ("workflow_panel", workflow_panel)):
        fig = builder(cfg)
        save_figure(fig, out_dir, cfg["figures"][key]["stem"], overwrite=overwrite, dpi_all=600)
        plt.close(fig)
