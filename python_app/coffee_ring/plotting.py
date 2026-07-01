"""Matplotlib rendering helpers for the coffee-ring analysis.

Kept separate from :mod:`coffee_ring.core` so the numeric pipeline has no hard
dependency on a plotting backend and stays easy to unit-test.
"""

from __future__ import annotations

import numpy as np
from matplotlib.figure import Figure

from .core import AnalysisResult, GridSpec


def _draw_grid(ax, grid: GridSpec, color: str = "red", lw: float = 0.8) -> None:
    for x in grid.x_bounds:
        ax.axvline(x, color=color, lw=lw)
    for y in grid.y_bounds:
        ax.axhline(y, color=color, lw=lw)


def figure_with_grid(
    gray: np.ndarray,
    grid: GridSpec,
    title: str = "Grayscale with grid",
    cmap: str = "gray",
) -> Figure:
    """Grayscale (or mask) image with the grid boundary lines overlaid."""
    fig = Figure(figsize=(8, 3.2))
    ax = fig.subplots()
    ax.imshow(gray, cmap=cmap, vmin=0, vmax=1)
    _draw_grid(ax, grid)
    ax.set_title(title)
    ax.set_xlabel("x (px)")
    ax.set_ylabel("y (px)")
    fig.tight_layout()
    return fig


def figure_threshold(result: AnalysisResult, annotate: bool = True) -> Figure:
    """Binary threshold mask with the grid and (optionally) per-cell counts."""
    fig = Figure(figsize=(8, 3.2))
    ax = fig.subplots()
    ax.imshow(result.mask, cmap="gray", vmin=0, vmax=1)
    _draw_grid(ax, result.grid)
    ax.set_title(f"Thresholded rings (t = {result.threshold:.3f}, "
                 f"{result.threshold_source})")
    if annotate:
        for i, j, x0, x1, y0, y1 in result.grid.cells():
            ax.text((x0 + x1) / 2, (y0 + y1) / 2, str(int(result.areas[i, j])),
                    color="#ff5555", ha="center", va="center", fontsize=7)
    ax.set_xlabel("x (px)")
    ax.set_ylabel("y (px)")
    fig.tight_layout()
    return fig


def figure_calibration(result: AnalysisResult) -> Figure:
    """Log-x calibration curve: mean ratio +/- SE with the logistic fit."""
    fig = Figure(figsize=(7, 5))
    ax = fig.subplots()

    conc = result.concentrations
    ax.errorbar(conc, result.means, yerr=result.ses, fmt="o", color="black",
                ecolor="red", capsize=3, label="mean +/- SE")

    # Faint individual replicate points for context.
    for r in range(result.ratios.shape[0]):
        ax.plot(conc, result.ratios[r], ".", color="0.7", ms=5, zorder=1)

    fit = result.fit
    if np.isfinite(fit.L) and conc.size:
        xs = np.linspace(conc.min(), conc.max(), 500)
        ax.plot(xs, fit.predict(xs), "-", color="red",
                label="logistic fit" if fit.success else "logistic (guess)")

    # Mark EC50 and LOD on the curve when available.
    if fit.success and np.isfinite(fit.ec50) and conc.size and conc.min() <= fit.ec50 <= conc.max():
        ax.axvline(fit.ec50, color="steelblue", ls="--", lw=1, label=f"EC50 = {fit.ec50:.2g}")
    if np.isfinite(result.lod) and conc.size and conc.min() <= result.lod <= conc.max():
        ax.axvline(result.lod, color="green", ls=":", lw=1, label=f"LOD = {result.lod:.2g}")

    ax.set_xscale("log")
    ax.set_xlabel("Concentration")
    ylab = "Intensity / Intensity(blank)"
    ax.set_ylabel(ylab)
    ax.set_title(f"Calibration curve ({result.metric})")
    ax.grid(True, which="both", ls=":", alpha=0.4)

    txt = "y = L / (1 + exp(-k(x - x0)))"
    if np.isfinite(fit.L):
        txt += f"\nL = {fit.L:.2f}   k = {fit.k:.2f}   x0 = {fit.x0:.2f}"
        if np.isfinite(fit.r2):
            txt += f"\nR2 = {fit.r2:.3f}  ({result.fit_quality})"
        if np.isfinite(result.lod):
            txt += f"\nEC50 = {fit.ec50:.3g}   LOD = {result.lod:.3g}"
        if not fit.success:
            txt += "  (unconverged)"
    ax.text(0.02, 0.98, txt, transform=ax.transAxes, va="top", fontsize=9,
            bbox=dict(boxstyle="round", fc="white", alpha=0.8))
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    return fig


def figure_multi_calibration(results, labels) -> Figure:
    """Overlay several analyses' mean +/- SE calibration curves for comparison."""
    fig = Figure(figsize=(7, 5))
    ax = fig.subplots()
    cmap = __import__("matplotlib.cm", fromlist=["get_cmap"])
    colors = cmap.get_cmap("tab10")

    for idx, (res, label) in enumerate(zip(results, labels)):
        color = colors(idx % 10)
        conc = res.concentrations
        ax.errorbar(conc, res.means, yerr=res.ses, fmt="o", ms=5, color=color,
                    ecolor=color, capsize=2, label=label)
        if np.isfinite(res.fit.L) and conc.size:
            xs = np.linspace(conc.min(), conc.max(), 400)
            ax.plot(xs, res.fit.predict(xs), "-", color=color, lw=1.2, alpha=0.8)

    ax.set_xscale("log")
    ax.set_xlabel("Concentration")
    ax.set_ylabel("Intensity / Intensity(blank)")
    ax.set_title("Calibration curves (overlay)")
    ax.grid(True, which="both", ls=":", alpha=0.4)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    return fig


def figure_ring(result) -> Figure:
    """Heat-map of the ring-vs-interior brightness ratio per cell."""
    fig = Figure(figsize=(8, 3.2))
    ax = fig.subplots()
    ring = result.ring
    im = ax.imshow(ring, cmap="viridis", aspect="auto", vmin=-1, vmax=1)
    ax.set_title("Ring contrast index  (edge - interior)/(edge + interior)")
    ax.set_xlabel("column (0 = blank)")
    ax.set_ylabel("replicate row")
    for i in range(ring.shape[0]):
        for j in range(ring.shape[1]):
            v = ring[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:.2f}", ha="center", va="center",
                        color="white", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.025)
    fig.tight_layout()
    return fig
