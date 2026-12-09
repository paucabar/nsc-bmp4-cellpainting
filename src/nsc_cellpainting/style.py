"""Figure style shared by the paper figures (Arial 8 pt, editable text in PDF/SVG)."""

RC_BASE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
}

# Okabe-Ito blue (Control) / vermillion (BMP4)
CONDITION_COLORS = {"Control": "#0072B2", "BMP4": "#D55E00"}

# Formats written for every figure; PNG at 600 dpi.
FIGURE_FORMATS = ("pdf", "svg", "png")


def save_figure(fig, out_dir, stem, overwrite=False, dpi_all=None):
    """Save fig as <stem>.pdf/.svg/.png in out_dir.

    dpi_all=None: 600 dpi for PNG only (vector formats at the default); otherwise the given
    dpi is passed for every format (as the image-panel scripts did).
    """
    from pathlib import Path
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = [out_dir / f"{stem}.{ext}" for ext in FIGURE_FORMATS]
    for p in paths:
        if p.exists() and not overwrite:
            raise SystemExit(f"{p} exists; use --overwrite to replace it")
    for p, ext in zip(paths, FIGURE_FORMATS):
        if dpi_all is None:
            fig.savefig(p, bbox_inches="tight", dpi=600 if ext == "png" else None)
        else:
            fig.savefig(p, bbox_inches="tight", dpi=dpi_all)
        print(f"Saved {p}")
    return paths
