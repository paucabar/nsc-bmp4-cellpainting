# Frozen reference outputs (paper, 2026)

Small tables copied on 2026-12-09 from the outputs the paper used, for the regression test
(`tests/test_regression.py`). Not inputs.

| File | Origin (original analysis folder) |
|---|---|
| `well_profiles.csv` | 16-well profiles (`preprocess`) |
| `stats_vs_control.tsv`, `replicate_map_score.txt`, `qc_excluded_features.tsv` | `analyse` |
| `pca_scores.csv` | PCA scores behind Fig. 1B (`pca`) |
| `expected_counts.json` | counts quoted in the paper/methods |
| `paper_files.sha256` | SHA-256 of the published PNG figures of the PCA (Fig. 1B) and the heatmap (Fig. 1C) |

PDF/SVG figures embed their creation date and random element ids, so they are compared with
`tools/compare_outputs.py`, which ignores exactly those.
