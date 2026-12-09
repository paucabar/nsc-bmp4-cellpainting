"""Plate map and well naming."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

PLATE_MAP_COLUMNS = ["well", "sample", "condition", "replicate"]


def well_label(row: int, col: int) -> str:
    """Operetta/Harmony row and column numbers (1-based) to a well name, e.g. (4, 1) -> 'D1'."""
    return chr(ord("A") + int(row) - 1) + str(int(col))


def load_plate_map(path: str | Path) -> pd.DataFrame:
    """Read a plate map CSV with columns well, sample, condition, replicate.

    ``sample`` is the biological replicate (pairing unit of the statistics, e.g. the mouse
    a culture came from); ``replicate`` numbers the technical replicate wells of a sample
    within a condition. Only wells listed here are analysed.
    """
    pm = pd.read_csv(path)
    missing = [c for c in PLATE_MAP_COLUMNS if c not in pm.columns]
    if missing:
        raise ValueError(f"plate map {path} lacks columns {missing}")
    if pm["well"].duplicated().any():
        raise ValueError(f"plate map {path} lists a well twice: "
                         f"{pm.loc[pm['well'].duplicated(), 'well'].tolist()}")
    return pm
