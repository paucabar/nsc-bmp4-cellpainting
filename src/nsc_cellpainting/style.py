"""Colours and file output shared by the PCA and heatmap figures."""

# Okabe-Ito blue (Control) / vermillion (BMP4)
CONDITION_COLORS = {"Control": "#0072B2", "BMP4": "#D55E00"}

# Formats written for every figure; PNG at 600 dpi.
FIGURE_FORMATS = ("pdf", "svg", "png")


def save_figure(fig, out_dir, stem, overwrite=False):
    """Save fig as <stem>.pdf/.svg/.png in out_dir (PNG at 600 dpi, vector formats at the default)."""
    from pathlib import Path
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / f"{stem}.{ext}" for ext in FIGURE_FORMATS]
    for p in paths:
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")
    for p, ext in zip(paths, FIGURE_FORMATS):
        fig.savefig(p, bbox_inches="tight", dpi=600 if ext == "png" else None)
        print(f"Saved {p}")
    return paths
