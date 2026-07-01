"""Unit tests for the coffee-ring analysis core.

Run with:  python -m pytest   (or)   python tests/test_core.py
"""

from __future__ import annotations

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from coffee_ring.core import (  # noqa: E402
    GridSpec,
    analyze_image,
    compute_areas,
    fit_logistic,
    otsu_threshold,
    ring_metric,
)


def _synthetic_plate():
    """3x8 grid of bright squares whose *area* grows with column index.

    Every column (including the blank at index 0) has a nonzero deposit, so the
    blank normalization is well defined; higher-index columns fill more of the
    cell and therefore clear more pixels above the threshold.
    """
    h, w = 60, 160
    gray = np.zeros((h, w), dtype=np.float64)
    x_bounds = tuple(range(0, w + 1, 20))          # 8 columns of width 20
    y_bounds = (0, 18, 21, 39, 42, 60)             # 3 rows
    grid = GridSpec(x_bounds, y_bounds)
    for i, (y0, y1) in enumerate(grid.row_spans()):
        for j, (x0, x1) in enumerate(grid.column_spans()):
            pad = 8 - j                            # smaller pad -> bigger bright square
            gray[y0 + pad:y1 - pad, x0 + pad:x1 - pad] = 0.9
    return gray, grid


def test_integral_matches_naive():
    gray, grid = _synthetic_plate()
    t = 0.35
    fast = compute_areas(gray, grid, t)
    mask = gray > t
    naive = np.zeros((grid.n_rows, grid.n_cols), dtype=int)
    for i, j, x0, x1, y0, y1 in grid.cells():
        naive[i, j] = mask[y0:y1, x0:x1].sum()
    assert np.array_equal(fast, naive)


def test_areas_increase_with_column():
    gray, grid = _synthetic_plate()
    areas = compute_areas(gray, grid, 0.35)
    # brighter (higher-index) columns should have >= area than the blank
    assert np.all(areas[:, -1] >= areas[:, 0])


def test_grid_shapes():
    grid = GridSpec()
    assert grid.n_cols == 8
    assert grid.n_rows == 3
    assert len(list(grid.cells())) == 24


def test_otsu_bimodal():
    gray = np.concatenate([np.full(5000, 0.1), np.full(5000, 0.9)])
    gray = gray.reshape(100, 100)
    t = otsu_threshold(gray)
    assert 0.2 < t < 0.8


def test_logistic_recovers_params():
    L, k, x0 = 5.0, 2.0, 1.0
    x = np.linspace(0.01, 8, 12)
    y = L / (1 + np.exp(-k * (x - x0)))
    fit = fit_logistic(x, y)
    assert fit.success
    assert abs(fit.L - L) < 0.2
    assert abs(fit.x0 - x0) < 0.2
    assert fit.r2 > 0.999          # perfect logistic data -> R^2 ~ 1
    assert abs(fit.ec50 - x0) < 0.2


def test_intensity_metric_scales_with_brightness():
    gray, grid = _synthetic_plate()
    counts = compute_areas(gray, grid, 0.35, metric="count")
    inten = compute_areas(gray, grid, 0.35, metric="intensity")
    # Same pixels, but intensity weights each by its 0.9 brightness -> smaller,
    # and both should be positive and monotonic in column.
    assert np.all(inten <= counts + 1e-9)
    assert np.all(inten[:, -1] >= inten[:, 0])


def test_adaptive_threshold_runs():
    gray, grid = _synthetic_plate()
    areas = compute_areas(gray, grid, 0.5, adaptive=True)
    assert areas.shape == (3, 8)
    assert np.all(areas >= 0)


def test_ring_metric_flags_ring_vs_disc():
    """A hollow ring should score higher than a filled disc."""
    h, w = 40, 80
    gray = np.zeros((h, w))
    gy, gx = np.indices((h, 40))
    # cell 0: filled disc; cell 1: hollow ring
    r0 = np.sqrt((gy - 20) ** 2 + (gx - 20) ** 2)
    gray[:, :40][r0 < 15] = 0.9
    r1 = np.sqrt((gy - 20) ** 2 + (gx - 20) ** 2)
    ring_band = (r1 > 10) & (r1 < 15)
    gray[:, 40:][ring_band] = 0.9
    grid = GridSpec((0, 40, 80), (0, 40))
    ring = ring_metric(gray, grid)
    assert np.isfinite(ring[0, 0]) and np.isfinite(ring[0, 1])
    assert ring[0, 1] > ring[0, 0]   # hollow ring scores higher than filled disc
    assert -1.0 <= ring[0, 0] <= 1.0 and -1.0 <= ring[0, 1] <= 1.0


def test_lod_and_quality_fields():
    gray, grid = _synthetic_plate()
    res = analyze_image(gray, grid=grid, threshold=0.35,
                        concentrations=list(range(1, 8)), ring_analysis=True)
    assert np.isfinite(res.r2)
    assert res.fit_quality in {"good", "poor", "unknown", "unconverged"}
    assert res.ring is not None and res.ring.shape == (3, 8)


def test_analyze_pipeline_end_to_end():
    gray, grid = _synthetic_plate()
    res = analyze_image(gray, grid=grid, threshold=0.35,
                        concentrations=list(range(1, 8)))
    assert res.areas.shape == (3, 8)
    assert res.ratios.shape == (3, 7)
    assert res.means.shape == (7,)
    assert np.all(res.means >= 0)


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    for fn in fns:
        fn()
        print(f"PASS {fn.__name__}")
    print(f"\nAll {len(fns)} tests passed.")
