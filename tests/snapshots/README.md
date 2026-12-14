# Snapshot & Baseline Tests (`tests/snapshots/`)

- **Update formulary snapshots** (after intentional formula fixes in `src/`):
  `pytest tests/snapshots/test_formulary_snapshots.py --snapshot-update`
- **Regenerate `.npy` diffraction baselines** (after intentional diffraction changes):
  `UPDATE_BASELINES=1 pytest tests/snapshots/test_diffraction_baselines.py`
