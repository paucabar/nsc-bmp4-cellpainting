"""Configuration: YAML files merged in order, with paths resolved to absolute paths.

A run is described by one or more YAML files (``--config a.yaml --config b.yaml``); later
files override earlier ones key by key. The committed ``config/paper_ctrl_bmp4.yaml`` holds
every parameter of the paper analysis; a local, git-ignored file (see
``config/local.example.yaml``) adds the machine-specific data and output locations.

Path rules
----------
* ``paths.data_root``: absolute, or relative to the directory of the config file that sets it.
* Input folders/files under ``paths`` (measurements, max projections, ...): relative to
  ``paths.data_root`` unless absolute.
* ``paths.output_dir``, ``paths.exm_root`` and ``plate_map``: absolute, or relative to the
  directory of the config file that sets them.
"""

from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import yaml

# Keys under `paths` that point into the data deposit (resolved against data_root).
DATA_PATH_KEYS = ("measurements_dir", "max_projections_dir", "segmentation_examples_dir",
                  "benchmark_results_dir")
# Keys resolved against the directory of the config file that defines them.
CONFIG_RELATIVE_KEYS = (("paths", "data_root"), ("paths", "output_dir"), ("paths", "exm_root"),
                        ("plate_map",))


def _deep_merge(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = _deep_merge(out[key], value)
        else:
            out[key] = copy.deepcopy(value)
    return out


def _get(d: dict, keys: tuple[str, ...]) -> Any:
    for k in keys:
        if not isinstance(d, dict) or k not in d:
            return None
        d = d[k]
    return d


def _set(d: dict, keys: tuple[str, ...], value: Any) -> None:
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value


def _resolve(path: str | None, base: Path) -> Path | None:
    if path is None:
        return None
    p = Path(path).expanduser()
    return p if p.is_absolute() else (base / p).resolve()


def load_config(files: list[str | Path], overrides: dict | None = None) -> dict:
    """Load and merge YAML config files; return a dict with absolute paths.

    Parameters
    ----------
    files:
        Config files, merged in order (later wins).
    overrides:
        Optional nested dict applied last (e.g. ``{"paths": {"output_dir": "..."}}`` from the
        command line). Relative paths in it are resolved against the current directory.
    """
    if not files:
        raise ValueError("at least one config file is required")
    merged: dict = {}
    for f in files:
        f = Path(f).resolve()
        with open(f, encoding="utf-8") as fh:
            data = yaml.safe_load(fh) or {}
        # Resolve config-relative paths now, while we know which file set them.
        for keys in CONFIG_RELATIVE_KEYS:
            value = _get(data, keys)
            if value is not None:
                _set(data, keys, str(_resolve(value, f.parent)))
        merged = _deep_merge(merged, data)
    if overrides:
        overrides = copy.deepcopy(overrides)
        for keys in CONFIG_RELATIVE_KEYS:
            value = _get(overrides, keys)
            if value is not None:
                _set(overrides, keys, str(_resolve(value, Path.cwd())))
        merged = _deep_merge(merged, overrides)

    paths = merged.setdefault("paths", {})
    root = paths.get("data_root")
    for key in DATA_PATH_KEYS:
        if paths.get(key) is not None:
            p = Path(paths[key]).expanduser()
            if not p.is_absolute():
                if root is None:
                    p = None
                else:
                    p = Path(root) / p
            paths[key] = None if p is None else str(p)
    return merged


def require_path(cfg: dict, *keys: str) -> Path:
    """Return a configured path, with a clear error if it is missing."""
    value = _get(cfg, keys)
    if value is None:
        dotted = ".".join(keys)
        hint = (" (relative input paths need paths.data_root; set it in your local config)"
                if keys[0] == "paths" and keys[-1] in DATA_PATH_KEYS else "")
        raise SystemExit(f"Config value '{dotted}' is not set{hint}.")
    return Path(value)


def measurement_table(cfg: dict, table: str) -> Path:
    """Path of a CellProfiler ExportToSpreadsheet table, e.g. table='Cells'."""
    folder = require_path(cfg, "paths", "measurements_dir")
    prefix = cfg["paths"].get("measurement_prefix", "")
    return folder / f"{prefix}{table}.csv"


def output_path(cfg: dict, *parts: str) -> Path:
    """Path under paths.output_dir (parent folders are created)."""
    p = require_path(cfg, "paths", "output_dir").joinpath(*parts)
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def output_dir(cfg: dict, *parts: str) -> Path:
    """Folder under paths.output_dir (created if needed)."""
    p = require_path(cfg, "paths", "output_dir").joinpath(*parts)
    p.mkdir(parents=True, exist_ok=True)
    return p
