"""Extract the pipeline of a CellProfiler project (.cpproj, HDF5) as a .cppipe text file.

The pipeline text is stored verbatim in the project (Measurements/<run>/Experiment/
Pipeline_Pipeline); the image file list is NOT copied. Optional --portable rewrites
absolute output/model folders (machine-specific) to folders relative to CellProfiler's
Default Input/Output Folder; every rewritten line is printed.

Usage: python tools/cpproj_to_cppipe.py project.cpproj out.cppipe [--portable]
Needs h5py.
"""
import argparse
import hashlib
import re

import h5py

# (regex on one settings line, replacement) - applied only with --portable
PORTABLE_RULES = [
    # SaveImages / ExportToSpreadsheet: absolute output folder -> Default Output Folder sub-folder
    (re.compile(r"^(\s*Output file location:)Elsewhere\.\.\.\|.*[\\/]([^\\/]+)$"),
     r"\1Default Output Folder sub-folder|\2"),
    # RunCellpose: custom model folder -> Default Input Folder sub-folder 'models'
    (re.compile(r"^(\s*Location of the pre-trained model file:)Default Input Folder sub-folder\|.*$"),
     r"\1Default Input Folder sub-folder|models"),
]


def read_pipeline(path):
    with h5py.File(path, "r") as f:
        runs = list(f["Measurements"].keys())
        texts = {f[f"Measurements/{r}/Experiment/Pipeline_Pipeline/data"][()][0] for r in runs}
    texts = {t.decode() if isinstance(t, bytes) else t for t in texts}
    if len(texts) != 1:
        raise SystemExit(f"{path}: {len(texts)} different pipeline texts stored")
    return texts.pop()


def make_portable(text):
    out = []
    for line in text.split("\n"):
        new = line
        for rx, repl in PORTABLE_RULES:
            new = rx.sub(repl, new)
        if new != line:
            print(f"  - {line.strip()}\n  + {new.strip()}")
        out.append(new)
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cpproj")
    ap.add_argument("out")
    ap.add_argument("--portable", action="store_true")
    a = ap.parse_args()
    text = read_pipeline(a.cpproj)
    print(f"{a.cpproj}: pipeline text sha256 {hashlib.sha256(text.encode()).hexdigest()}")
    if a.portable:
        text = make_portable(text)
    with open(a.out, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
    print(f"wrote {a.out}")


if __name__ == "__main__":
    main()
