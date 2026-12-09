"""
Populate data/ (next to this script) with hard links or copies of the annotated
image/mask pairs and create a train/test/eval split (eval = benchmark holdout).

Usage (the split of the paper model cpsam_coculture_cellpainting_v4):
    python setup_benchmark.py --training_data path/to/annotated_pairs \
        --eval_fraction 0.05 --test_fraction 0.05 --seed 7

With the 96 annotated fields this reproduces the published split exactly (86 train /
5 test / 5 eval; checked against the original split folders). The source folder is not
modified. The paper model was trained on the train/test folders of this split, so the
eval fields were not seen in training.
"""
import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

BENCHMARK_DIR = Path(__file__).parent
SPLIT_SCRIPT = BENCHMARK_DIR / "split_data.py"
LOCAL_DATA = (BENCHMARK_DIR / "data").resolve()


def link_or_copy(src: Path, dst: Path) -> None:
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def populate_data_dir(src: Path, dst: Path) -> int:
    pairs_linked = 0
    for img_path in sorted(src.glob("*_img.tif")):
        stem = img_path.name[: -len("_img.tif")]
        mask_path = src / f"{stem}_mask.tif"
        if not mask_path.exists():
            print(f"  WARNING: no mask for {img_path.name} — skipped")
            continue
        link_or_copy(img_path, dst / img_path.name)
        link_or_copy(mask_path, dst / mask_path.name)
        pairs_linked += 1
    return pairs_linked


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Set up benchmark data directory with fresh splits.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--training_data", type=Path, required=True,
                        help="Folder with the annotated *_img.tif / *_mask.tif pairs")
    parser.add_argument("--eval_fraction", type=float, default=0.10,
                        help="Fraction of data reserved for the benchmark eval set")
    parser.add_argument("--test_fraction", type=float, default=0.10,
                        help="Fraction of data reserved for test during training")
    parser.add_argument("--seed", type=int, default=7,
                        help="Random seed (different from training seed=42 to get a fresh split)")
    parser.add_argument("--overwrite", action="store_true",
                        help="Remove existing data/ contents and re-link")
    args = parser.parse_args()

    splits_dir = LOCAL_DATA / "splits"
    if splits_dir.exists():
        if args.overwrite:
            shutil.rmtree(splits_dir)
            print(f"Removed existing splits/")
        else:
            sys.exit(
                "ERROR: data/splits/ already exists. Use --overwrite to replace it."
            )

    existing_imgs = list(LOCAL_DATA.glob("*_img.tif"))
    if not existing_imgs:
        print(f"Copying files from {args.training_data} ...")
        LOCAL_DATA.mkdir(parents=True, exist_ok=True)
        n = populate_data_dir(args.training_data, LOCAL_DATA)
        print(f"  {n} pairs copied")
    else:
        print(f"  data/ already populated ({len(existing_imgs)} images found), skipping copy step")

    cmd = [
        sys.executable, str(SPLIT_SCRIPT),
        str(LOCAL_DATA),
        "--eval_fraction", str(args.eval_fraction),
        "--test_fraction", str(args.test_fraction),
        "--seed", str(args.seed),
    ]
    print(f"\nRunning split_data.py ...")
    subprocess.run(cmd, check=True)
    print(f"\nDone. Benchmark images are in: {splits_dir / 'eval'}")


if __name__ == "__main__":
    main()
