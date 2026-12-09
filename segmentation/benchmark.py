"""
Benchmark a CellposeSAM model on the held-out eval split, optionally comparing
against the pretrained CellposeSAM weights (cyto3, no fine-tuning).

Usage:
    python benchmark.py --model_path path/to/cpsam_coculture_cellpainting_v4 --also_pretrained

Run setup_benchmark.py first to populate data/splits/eval/.

Note: images are segmented with model.eval(img, diameter=None) and Cellpose defaults
(flow 0.4, cellprob 0.0, min_size 15, no border removal), not with the CellProfiler
pipeline settings (diameter 80, min size 30, border objects removed).

Outputs (in results/):
    finetuned_results.csv    — per-image metrics at IoU thresholds 0.5–0.9
    pretrained_results.csv   — same, for baseline (if --also_pretrained)
    benchmark_curves.pdf     — F1 / Precision / Recall vs IoU threshold curves

Environment: cpsam
Note: channels parameter is deprecated in Cellpose v4.0.1+; images are passed
as-is and channel_axis is auto-detected. Works correctly for both grayscale (H,W)
and multi-channel (C,H,W) inputs.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from cellpose import models
from tqdm import tqdm

from segmentation_evaluator import SegmentationEvaluator

BENCHMARK_DIR = Path(__file__).parent
DEFAULT_BENCH_DIR = BENCHMARK_DIR / "data" / "splits" / "eval"
RESULTS_DIR = BENCHMARK_DIR / "results"

FIELDNAMES = ["Image_Name", "Threshold", "F1", "Precision", "Recall", "TP", "FP", "FN"]
THRESHOLDS = np.round(np.arange(0.5, 0.95, 0.05), 2)


def load_image_mask(img_path: Path) -> tuple[np.ndarray, np.ndarray]:
    stem = img_path.name[: -len("_img.tif")]
    mask_path = img_path.parent / f"{stem}_mask.tif"
    if not mask_path.exists():
        raise FileNotFoundError(f"No mask found for {img_path.name}")
    return tifffile.imread(str(img_path)), tifffile.imread(str(mask_path))


def run_cellpose(model: models.CellposeModel, img: np.ndarray) -> np.ndarray:
    # channels param deprecated in Cellpose v4.0.1+; channel_axis auto-detected
    pred_masks, _, _ = model.eval(img, diameter=None)
    return pred_masks.astype(np.int32)


def save_csv(rows: list[dict], path: Path) -> None:
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)


def summarise(rows: list[dict]) -> dict:
    """
    Mean metrics per threshold (averaged across images) and overall.
    """
    by_thresh: dict[float, dict] = {}
    for thresh in THRESHOLDS:
        thresh_rows = [r for r in rows if abs(r["Threshold"] - thresh) < 1e-6]
        if not thresh_rows:
            continue
        by_thresh[float(thresh)] = {
            m: float(np.mean([r[m] for r in thresh_rows]))
            for m in ["F1", "Precision", "Recall"]
        }

    overall = {
        m: float(np.mean([by_thresh[t][m] for t in by_thresh]))
        for m in ["F1", "Precision", "Recall"]
    }

    by_image: dict[str, list] = {}
    for r in rows:
        by_image.setdefault(r["Image_Name"], []).append(r)
    per_image_f1 = {
        img: float(np.mean([r["F1"] for r in img_rows]))
        for img, img_rows in by_image.items()
    }

    return {"by_thresh": by_thresh, "overall": overall, "per_image_f1": per_image_f1}


def benchmark_model(
    model: models.CellposeModel,
    img_paths: list[Path],
    label: str,
) -> list[dict]:
    rows = []
    for img_path in tqdm(img_paths, desc=f"  [{label}]"):
        img, gt_mask = load_image_mask(img_path)
        pred_mask = run_cellpose(model, img)
        evaluator = SegmentationEvaluator(gt_mask, pred_mask)
        image_name = img_path.name[: -len("_img.tif")]
        rows.extend(evaluator.evaluate_multiple_thresholds(image_name))
    return rows


def plot_curves(
    ft_summary: dict,
    pt_summary: dict | None,
    ft_label: str,
    out_path: Path,
) -> None:
    thresholds = sorted(ft_summary["by_thresh"].keys())
    metrics = ["F1", "Precision", "Recall"]
    colors = {"fine-tuned": "#1f77b4", "pretrained": "#ff7f0e"}

    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    fig.suptitle("CellposeSAM segmentation performance vs IoU threshold", fontsize=12)

    for ax, metric in zip(axes, metrics):
        ft_vals = [ft_summary["by_thresh"][t][metric] for t in thresholds]
        ax.plot(thresholds, ft_vals, marker="o", color=colors["fine-tuned"],
                label=f"Fine-tuned ({ft_label})", linewidth=2, markersize=5)

        if pt_summary:
            pt_vals = [pt_summary["by_thresh"][t][metric] for t in thresholds]
            ax.plot(thresholds, pt_vals, marker="s", color=colors["pretrained"],
                    linestyle="--", label="Pretrained (cyto3)", linewidth=2, markersize=5)

        ax.set_title(metric)
        ax.set_xlabel("IoU threshold")
        ax.set_xlim(0.48, 0.92)
        ax.set_ylim(0, 1)
        ax.set_xticks(thresholds)
        ax.set_xticklabels([f"{t:.2f}" for t in thresholds], rotation=45, fontsize=8)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)

    axes[0].set_ylabel("Score")
    fig.tight_layout()
    fig.savefig(out_path, format="pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Curves saved → {out_path}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Benchmark CellposeSAM model on the eval split.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--model_path", type=Path, required=True,
                        help="Path to the fine-tuned CellposeSAM model file")
    parser.add_argument("--bench_dir", type=Path, default=DEFAULT_BENCH_DIR,
                        help="Directory with *_img.tif/*_mask.tif benchmark pairs")
    parser.add_argument("--also_pretrained", action="store_true",
                        help="Also run pretrained CellposeSAM (cyto3) as baseline")
    parser.add_argument("--results_dir", type=Path, default=None,
                        help="Output directory for CSVs and PDF (default: results/ next to this script)")
    parser.add_argument("--no_gpu", action="store_true")
    args = parser.parse_args()

    results_dir = (args.results_dir or RESULTS_DIR).resolve()

    bench_dir = args.bench_dir.resolve()
    if not bench_dir.is_dir():
        raise SystemExit(f"ERROR: bench_dir '{bench_dir}' not found.\nRun setup_benchmark.py first.")

    img_paths = sorted(bench_dir.glob("*_img.tif"))
    if not img_paths:
        raise SystemExit(f"ERROR: no *_img.tif files in '{bench_dir}'")

    model_path = args.model_path.resolve()
    if not model_path.exists():
        raise SystemExit(f"ERROR: model not found at '{model_path}'")

    print(f"Bench dir: {bench_dir}  ({len(img_paths)} images)")
    results_dir.mkdir(parents=True, exist_ok=True)

    # Fine-tuned model
    print(f"\nLoading fine-tuned model: {model_path.name}")
    ft_model = models.CellposeModel(gpu=not args.no_gpu, pretrained_model=str(model_path))
    ft_rows = benchmark_model(ft_model, img_paths, label="fine-tuned")
    save_csv(ft_rows, results_dir / "finetuned_results.csv")
    ft_summary = summarise(ft_rows)

    # Pretrained baseline
    pt_summary = None
    if args.also_pretrained:
        print(f"\nLoading pretrained CellposeSAM (cyto3)")
        pt_model = models.CellposeModel(gpu=not args.no_gpu, model_type="cyto3")
        pt_rows = benchmark_model(pt_model, img_paths, label="pretrained")
        save_csv(pt_rows, results_dir / "pretrained_results.csv")
        pt_summary = summarise(pt_rows)

    # PDF curves
    plot_curves(ft_summary, pt_summary, model_path.name, results_dir / "benchmark_curves.pdf")

    # Console summary
    w = 55
    print(f"\n{'='*w}")
    print(f"  Summary — mean over all images and IoU thresholds 0.5–0.9")
    print(f"{'='*w}")
    print(f"  {'Metric':<14}  {'Fine-tuned':>12}", end="")
    if pt_summary:
        print(f"  {'Pretrained':>12}  {'Delta':>8}", end="")
    print()
    for metric in ["F1", "Precision", "Recall"]:
        ft_val = ft_summary["overall"][metric]
        line = f"  {metric:<14}  {ft_val:>12.4f}"
        if pt_summary:
            pt_val = pt_summary["overall"][metric]
            delta = ft_val - pt_val
            sign = "+" if delta >= 0 else ""
            line += f"  {pt_val:>12.4f}  {sign}{delta:>7.4f}"
        print(line)

    print(f"\n  Per-image mean F1:")
    print(f"  {'Image':<60}  {'Fine-tuned':>10}", end="")
    if pt_summary:
        print(f"  {'Pretrained':>10}  {'Delta':>8}", end="")
    print()
    for img_name in sorted(ft_summary["per_image_f1"]):
        ft_val = ft_summary["per_image_f1"][img_name]
        line = f"  {img_name:<60}  {ft_val:>10.4f}"
        if pt_summary and img_name in pt_summary["per_image_f1"]:
            pt_val = pt_summary["per_image_f1"][img_name]
            delta = ft_val - pt_val
            sign = "+" if delta >= 0 else ""
            line += f"  {pt_val:>10.4f}  {sign}{delta:>7.4f}"
        print(line)


if __name__ == "__main__":
    main()
