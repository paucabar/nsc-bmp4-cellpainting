"""Minimal test runner for environments without pytest (e.g. the cell-analysis env).

Runs every ``test_*`` function in tests/test_*.py; a function with a ``tmp_path`` argument
gets a fresh temporary folder. The regression test runs only if NSC_CP_LOCAL_CONFIG is set.

Usage: python tests/run_tests.py [-k substring]
"""

from __future__ import annotations

import importlib.util
import inspect
import os
import sys
import tempfile
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> int:
    pattern = sys.argv[sys.argv.index("-k") + 1] if "-k" in sys.argv else ""
    passed = failed = skipped = 0
    for path in sorted(HERE.glob("test_*.py")):
        spec = importlib.util.spec_from_file_location(path.stem, path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        for name, fn in inspect.getmembers(mod, inspect.isfunction):
            if not name.startswith("test_") or pattern not in name or fn.__module__ != mod.__name__:
                continue
            if name == "test_paper_regression" and not os.environ.get("NSC_CP_LOCAL_CONFIG"):
                print(f"SKIP {path.name}::{name} (NSC_CP_LOCAL_CONFIG not set)")
                skipped += 1
                continue
            try:
                if "tmp_path" in inspect.signature(fn).parameters:
                    with tempfile.TemporaryDirectory() as d:
                        fn(Path(d))
                else:
                    fn()
                print(f"PASS {path.name}::{name}")
                passed += 1
            except Exception:
                print(f"FAIL {path.name}::{name}")
                traceback.print_exc()
                failed += 1
    print(f"\n{passed} passed, {failed} failed, {skipped} skipped")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
