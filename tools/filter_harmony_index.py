"""Filter a Harmony (Operetta CLS) TIFF export's index files to a subset of wells.

Writes, for the selected wells only:
  index.xml         - Harmony 'EvaluationInputData' index read by Bio-Formats (OperettaReader).
                      Removed: the plate-level <Well id=.../> references, the <Wells><Well> blocks
                      and the <Images><Image> entries of all other wells. Everything else (header,
                      <Plates>, <Maps> with channel/acquisition metadata) is copied byte for byte,
                      including the UTF-8 BOM and CRLF line endings.
  image.index.txt   - Harmony per-file table (Row, Column, Field, Plane, Channel, ..., __URL,
                      __Size, __Checksum = SHA-1 of the TIFF). Header copied; data rows filtered;
                      the trailing 'Timestamp'/'Checksum' lines are dropped because that checksum
                      covers the unfiltered file.
The source folder is only read; the TIFF files are not touched (copy the well folders
separately).

Used to prepare the raw-image deposit of the paper: the plate holds 32 wells, the paper
analyses 16 (data/plate_map_ctrl_bmp4.csv: rows A-H, columns 1-2).

Usage:
  python tools/filter_harmony_index.py <harmony images folder> <output folder> --wells r01c01,r01c02,...

  <harmony images folder>  the Harmony export's images folder holding index.xml and image.index.txt
  <output folder>          where the filtered index.xml and image.index.txt are written (must differ)
  --wells                  comma-separated well keys rRRcCC (Harmony row/column, 1-based)

Paper wells (one line):
  python tools/filter_harmony_index.py <export>/images <out> --wells r01c01,r01c02,r02c01,r02c02,r03c01,r03c02,r04c01,r04c02,r05c01,r05c02,r06c01,r06c02,r07c01,r07c02,r08c01,r08c02
"""
import argparse
import re
from pathlib import Path


def well_key(row: int, col: int) -> str:
    """Harmony row/column (1-based) -> well key 'rRRcCC', as in the TIFF file names."""
    return f"r{row:02d}c{col:02d}"


def filter_index_xml(src: Path, dst: Path, wells: set) -> dict:
    """Copy index.xml keeping only the given wells; return counts of kept/dropped entries.

    Line-based on purpose (not an XML parser), so every kept line is written byte for byte.
    Assumes the Harmony layout: CRLF line endings, one tag per line.
    """
    data = src.read_bytes()
    lines = data.split(b"\r\n")
    out, i, n = [], 0, len(lines)
    kept = {"plate_well_refs": 0, "well_blocks": 0, "image_entries": 0}
    dropped = {"plate_well_refs": 0, "well_blocks": 0, "image_entries": 0}
    plate_ref = re.compile(rb'^\s*<Well id="(\d{2})(\d{2})" />$')
    while i < n:
        line = lines[i]
        m = plate_ref.match(line)
        if m:                                             # <Well id="0101" /> in <Plate>
            k = well_key(int(m.group(1)), int(m.group(2)))
            (kept if k in wells else dropped)["plate_well_refs"] += 1
            if k in wells:
                out.append(line)
            i += 1
            continue
        stripped = line.strip()
        if stripped in (b"<Well>", b'<Image Version="1">'):
            end_tag = b"</Well>" if stripped == b"<Well>" else b"</Image>"
            j = i
            while lines[j].strip() != end_tag:
                j += 1
            block = lines[i:j + 1]
            text = b"\n".join(block)
            row = int(re.search(rb"<Row>(\d+)</Row>", text).group(1))
            col = int(re.search(rb"<Col>(\d+)</Col>", text).group(1))
            kind = "well_blocks" if stripped == b"<Well>" else "image_entries"
            if well_key(row, col) in wells:
                out.extend(block)
                kept[kind] += 1
            else:
                dropped[kind] += 1
            i = j + 1
            continue
        out.append(line)
        i += 1
    dst.write_bytes(b"\r\n".join(out))
    return {"kept": kept, "dropped": dropped}


def filter_image_index(src: Path, dst: Path, wells: set) -> dict:
    """Copy image.index.txt keeping the header and the data rows of the given wells."""
    lines = src.read_bytes().split(b"\r\n")
    header_end = next(i for i, l in enumerate(lines) if l.startswith(b"Row\tColumn\tField"))
    out = lines[:header_end + 1]
    kept = dropped = trailer = 0
    for l in lines[header_end + 1:]:
        if not l:
            continue
        f = l.split(b"\t")
        if not f[0].isdigit():                            # Timestamp / Checksum trailer
            trailer += 1
            continue
        if well_key(int(f[0]), int(f[1])) in wells:
            out.append(l); kept += 1
        else:
            dropped += 1
    dst.write_bytes(b"\r\n".join(out) + b"\r\n")
    return {"kept": kept, "dropped": dropped, "trailer_lines_dropped": trailer}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("images_dir", type=Path, help="Harmony folder with index.xml and image.index.txt")
    ap.add_argument("out_dir", type=Path, help="output folder (must differ from images_dir)")
    ap.add_argument("--wells", required=True, help="comma-separated rRRcCC well folders to keep")
    a = ap.parse_args()
    wells = set(a.wells.split(","))
    a.out_dir.mkdir(parents=True, exist_ok=True)
    if a.out_dir.resolve() == a.images_dir.resolve():
        raise SystemExit("refusing to write into the source folder")
    print("index.xml:", filter_index_xml(a.images_dir / "index.xml", a.out_dir / "index.xml", wells))
    print("image.index.txt:", filter_image_index(a.images_dir / "image.index.txt", a.out_dir / "image.index.txt", wells))


if __name__ == "__main__":
    main()
