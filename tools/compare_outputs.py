"""Compare two output trees file by file (regression check of the paper outputs).

Every file is first compared byte for byte. If the bytes differ:
  PNG:  decoded pixels compared exactly.
  PDF:  bytes compared again without /CreationDate and /ModDate, then the inflated content
        streams; as a last resort, streams that differ only in numbers by <= GEOM_TOL points.
  SVG:  text compared without <dc:date> and with matplotlib's per-run random element ids
        (clip paths, markers, images) renamed in order of appearance; as a last resort,
        numbers may differ by <= GEOM_TOL.
  CSV:  numeric columns may differ by <= TOL x the column's largest |value|.
  XLSX: every non-empty cell (value, type, number format); float cells may differ by
        <= TOL x XLSX_SCALE.
TSV/TXT must be byte-identical. The tolerances exist only for the PCA outputs: scikit-learn's
default PCA solver is an unseeded randomized SVD for 16 x 2,341 data, so PCA scores vary
between runs by ~1e-9 to 1e-6 (scores range about +/-60).

Usage: python tools/compare_outputs.py REF_DIR NEW_DIR rel1 [rel2 ...]
       (relX may be 'path_in_ref=path_in_new'); exit status 1 if anything differs.
"""
import hashlib
import re
import sys
import zlib
from pathlib import Path

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def norm_pdf(b):
    return re.sub(rb"/(CreationDate|ModDate) \(D:[^)]*\)", b"", b)

def pdf_streams(b):
    out = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", b, re.S):
        s = m.group(1)
        try:
            out.append(zlib.decompress(s))
        except Exception:
            out.append(s)
    return out

GEOM_TOL = 1e-3   # PDF points / SVG pixels
_NUM = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")

def numeric_tokens_close(xs, ys):
    """Max |diff| of numeric tokens if all non-numeric text is identical and every diff <= GEOM_TOL, else None."""
    m = 0.0
    for x, y in zip(xs, ys):
        if _NUM.split(x) != _NUM.split(y):
            return None
        nx, ny = _NUM.findall(x), _NUM.findall(y)
        if len(nx) != len(ny):
            return None
        for u, v in zip(nx, ny):
            if u != v:
                d = abs(float(u) - float(v))
                if d > GEOM_TOL:
                    return None
                m = max(m, d)
    return m

def norm_svg(t):
    t = re.sub(r"<dc:date>.*?</dc:date>", "", t)
    ids = {}
    def sub(m):
        return ids.setdefault(m.group(0), f"ID{len(ids)}")
    # matplotlib ids salted per run: clip paths 'p', markers 'm', images 'image' + 10 hex digits
    return re.sub(r"(?<![0-9a-zA-Z])(p|m|image)[0-9a-f]{10}(?![0-9a-zA-Z])", sub, t)

TOL = 1e-6   # CSV/XLSX: allowed |difference| relative to the largest |value| of the column

def cmp_csv_numeric(a, b):
    import pandas as pd, numpy as np
    A, B = pd.read_csv(a), pd.read_csv(b)
    if list(A.columns) != list(B.columns) or A.shape != B.shape:
        return "CSV DIFFERS (shape/columns)"
    num = A.select_dtypes("number").columns
    if not A.drop(columns=num).equals(B.drop(columns=num)):
        return "CSV DIFFERS (non-numeric columns)"
    scale = np.maximum(np.nanmax(np.abs(A[num].values), axis=0), 1e-300)
    rel = np.abs(A[num].values - B[num].values) / scale
    m = float(np.nanmax(rel))
    return (f"numeric values equal within rtol {TOL:g} of column scale (max {m:.2e})" if m <= TOL
            else f"CSV DIFFERS: max diff / column scale {m:.2e}")

def cmp_png(a, b):
    from PIL import Image
    import numpy as np
    A = np.asarray(Image.open(a)); B = np.asarray(Image.open(b))
    if A.shape != B.shape:
        return f"PNG shape differs {A.shape} vs {B.shape}"
    d = (A.astype(int) != B.astype(int)).any(axis=-1) if A.ndim == 3 else (A != B)
    return "PNG pixel-identical" if not d.any() else f"PNG pixels differ: {int(d.sum())} px"

XLSX_SCALE = 100.0   # PCA scores are of order 10-60

def cmp_xlsx(a, b):
    import openpyxl
    wa, wb = openpyxl.load_workbook(a), openpyxl.load_workbook(b)
    if wa.sheetnames != wb.sheetnames:
        return f"XLSX sheet names differ {wa.sheetnames} vs {wb.sheetnames}"
    n = 0; diffs = []
    for name in wa.sheetnames:
        sa, sb = wa[name], wb[name]
        ca = {c.coordinate: (type(c.value).__name__, c.value, c.number_format) for r in sa.iter_rows() for c in r if c.value is not None}
        cb = {c.coordinate: (type(c.value).__name__, c.value, c.number_format) for r in sb.iter_rows() for c in r if c.value is not None}
        n += len(ca)
        for k in sorted(set(ca) | set(cb)):
            if ca.get(k) != cb.get(k):
                diffs.append((name, k, ca.get(k), cb.get(k)))
    if diffs:
        tol_ok = all(isinstance(x[2], tuple) and isinstance(x[3], tuple) and x[2][0] == x[3][0] == "float"
                     and x[2][2] == x[3][2] and abs(x[2][1] - x[3][1]) <= TOL * XLSX_SCALE for x in diffs)
        sheets = sorted({x[0] for x in diffs})
        if tol_ok:
            m = max(abs(x[2][1] - x[3][1]) for x in diffs)
            return (f"XLSX {n} cells: all identical except {len(diffs)} float cells in {sheets} equal within "
                    f"rtol {TOL:g} (max abs diff {m:.2e}); number formats identical")
        return f"XLSX {len(diffs)} cell differences in {sheets}, e.g. {diffs[:5]}"
    return f"XLSX all {n} non-empty cells identical (value, type, number format) in {len(wa.sheetnames)} sheets"

def compare(ref, new):
    if not new.exists():
        return "MISSING in new"
    if sha(ref) == sha(new):
        return "byte-identical"
    ext = ref.suffix.lower()
    if ext == ".png":
        return "bytes differ; " + cmp_png(ref, new)
    if ext == ".pdf":
        a, b = ref.read_bytes(), new.read_bytes()
        if norm_pdf(a) == norm_pdf(b):
            return "identical except PDF creation timestamp"
        sa, sb = pdf_streams(a), pdf_streams(b)
        if sa == sb:
            return "all PDF streams identical (object/xref layout differs)"
        nd = sum(x != y for x, y in zip(sa, sb)) + abs(len(sa) - len(sb))
        if len(sa) == len(sb):
            r = numeric_tokens_close([x.decode("latin1") for x in sa], [y.decode("latin1") for y in sb])
            if r is not None:
                return f"PDF {nd} stream(s) differ only in coordinates, max |diff| {r:.1e} pt (<= {GEOM_TOL} pt)"
        return f"PDF DIFFERS: {nd} of {max(len(sa), len(sb))} streams differ"
    if ext == ".svg":
        a, b = norm_svg(ref.read_text(encoding="utf-8")), norm_svg(new.read_text(encoding="utf-8"))
        if a == b:
            return "identical except SVG date and random element ids"
        r = numeric_tokens_close([a], [b])
        if r is not None:
            return f"SVG identical except date/ids and coordinates, max |diff| {r:.1e} px (<= {GEOM_TOL})"
        return "SVG DIFFERS"
    if ext == ".csv":
        return "bytes differ; " + cmp_csv_numeric(ref, new)
    if ext == ".xlsx":
        return "bytes differ (zip timestamps); " + cmp_xlsx(ref, new)
    return "DIFFERS"

if __name__ == "__main__":
    ref, new = Path(sys.argv[1]), Path(sys.argv[2])
    bad = 0
    for rel in sys.argv[3:]:
        rel_ref, _, rel_new = rel.partition("=")
        r = compare(ref / rel_ref, new / (rel_new or rel_ref))
        ok = any(k in r for k in ("byte-identical", "pixel-identical", "except", "streams identical", "cells identical", "within rtol", "only in coordinates"))
        bad += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {rel}: {r}")
    print(f"\n{len(sys.argv) - 3 - bad} OK, {bad} FAIL")
    sys.exit(1 if bad else 0)
