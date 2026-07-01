"""Command-line batch analyzer for coffee-ring assay images.

Examples
--------
Analyze one image with the default grid and save all outputs::

    python cli.py ../Coffee_Ring_Shiny_APP/Figure11A.jpg -o out/

Let the tool pick the threshold (Otsu) and detect the grid automatically::

    python cli.py image.jpg --auto-threshold --auto-grid -o out/

Batch a whole folder::

    python cli.py "images/*.jpg" -o out/
"""

from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

from coffee_ring.core import (
    DEFAULT_CONCENTRATIONS,
    DEFAULT_THRESHOLD,
    DEFAULT_X_BOUNDS,
    DEFAULT_Y_BOUNDS,
    GridSpec,
    analyze_image,
    auto_detect_grid,
    load_grayscale,
)
from coffee_ring.plotting import (
    figure_calibration,
    figure_multi_calibration,
    figure_ring,
    figure_threshold,
    figure_with_grid,
)


def _parse_ints(text: str) -> tuple[int, ...]:
    return tuple(int(v) for v in text.replace(" ", "").split(","))


def _parse_floats(text: str) -> tuple[float, ...]:
    return tuple(float(v) for v in text.replace(" ", "").split(","))


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Coffee-ring thrombin-assay analyzer")
    p.add_argument("images", nargs="+", help="image file(s) or glob pattern(s)")
    p.add_argument("-o", "--outdir", default="coffee_ring_out", help="output directory")
    p.add_argument("--threshold", type=float, default=DEFAULT_THRESHOLD,
                   help=f"grayscale threshold 0..1 (default {DEFAULT_THRESHOLD})")
    p.add_argument("--auto-threshold", action="store_true", help="use Otsu threshold")
    p.add_argument("--auto-grid", action="store_true", help="auto-detect the grid")
    p.add_argument("--x-bounds", type=_parse_ints, default=DEFAULT_X_BOUNDS,
                   help="comma-separated column boundaries")
    p.add_argument("--y-bounds", type=_parse_ints, default=DEFAULT_Y_BOUNDS,
                   help="comma-separated row boundaries (pairs)")
    p.add_argument("--concentrations", type=_parse_floats, default=None,
                   help="comma-separated concentrations for non-blank columns")
    p.add_argument("--metric", choices=["count", "intensity"], default="count",
                   help="cell measurement: thresholded pixel count or integrated intensity")
    p.add_argument("--adaptive", action="store_true",
                   help="per-cell Otsu threshold (handles uneven illumination)")
    p.add_argument("--ring", action="store_true",
                   help="also compute the ring-contrast metric per cell")
    p.add_argument("--no-figures", action="store_true", help="skip PNG output")
    return p


def _expand(patterns: list[str]) -> list[str]:
    files: list[str] = []
    for pat in patterns:
        hits = glob.glob(pat)
        files.extend(hits if hits else [pat])
    return [f for f in files if os.path.isfile(f)]


def analyze_one(path: str, args, outdir: str):
    gray = load_grayscale(path)
    grid = GridSpec(tuple(args.x_bounds), tuple(args.y_bounds))
    if args.auto_grid:
        detected = auto_detect_grid(gray, n_rows=grid.n_rows, n_cols=grid.n_cols)
        if detected is not None:
            grid = detected
            print(f"  auto-grid: x={grid.x_bounds} y={grid.y_bounds}")
        else:
            print("  auto-grid failed; using provided/default boundaries")

    threshold = None if args.auto_threshold else args.threshold
    result = analyze_image(gray, grid=grid, threshold=threshold,
                           concentrations=args.concentrations,
                           metric=args.metric, adaptive=args.adaptive,
                           ring_analysis=args.ring)

    stem = os.path.splitext(os.path.basename(path))[0]
    col_labels = ["blank"] + [f"{c:g}" for c in result.concentrations]
    area_df = pd.DataFrame(result.areas,
                           index=[f"row{i+1}" for i in range(grid.n_rows)],
                           columns=col_labels)
    area_df.to_csv(os.path.join(outdir, f"{stem}_areas.csv"))

    if args.ring and result.ring is not None:
        pd.DataFrame(result.ring,
                     index=[f"row{i+1}" for i in range(grid.n_rows)],
                     columns=col_labels).to_csv(
            os.path.join(outdir, f"{stem}_ring.csv"))

    if not args.no_figures:
        figure_with_grid(gray, grid).savefig(
            os.path.join(outdir, f"{stem}_grid.png"), dpi=150, bbox_inches="tight")
        figure_threshold(result).savefig(
            os.path.join(outdir, f"{stem}_threshold.png"), dpi=150, bbox_inches="tight")
        figure_calibration(result).savefig(
            os.path.join(outdir, f"{stem}_calibration.png"), dpi=150, bbox_inches="tight")
        if args.ring and result.ring is not None:
            figure_ring(result).savefig(
                os.path.join(outdir, f"{stem}_ring.png"), dpi=150, bbox_inches="tight")

    fit = result.fit
    print(f"  threshold={result.threshold:.3f} ({result.threshold_source}) metric={result.metric}  "
          f"fit L={fit.L:.3f} k={fit.k:.3f} x0={fit.x0:.3f} R2={fit.r2:.3f} "
          f"EC50={fit.ec50:.3g} LOD={result.lod:.3g} [{result.fit_quality}]")
    summary = {"image": stem, "threshold": round(result.threshold, 4),
               "metric": result.metric, "L": fit.L, "k": fit.k, "x0": fit.x0,
               "R2": fit.r2, "EC50": fit.ec50, "LOD": result.lod,
               "quality": result.fit_quality}
    return summary, result


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    files = _expand(args.images)
    if not files:
        print("No input images found.", file=sys.stderr)
        return 1
    os.makedirs(args.outdir, exist_ok=True)

    rows, results, labels = [], [], []
    for path in files:
        print(f"Analyzing {path}")
        try:
            summary, result = analyze_one(path, args, args.outdir)
            rows.append(summary)
            results.append(result)
            labels.append(summary["image"])
        except Exception as exc:  # keep batch going on a bad image
            print(f"  ERROR: {exc}", file=sys.stderr)

    if rows:
        summary = pd.DataFrame(rows)
        summary_path = os.path.join(args.outdir, "summary.csv")
        summary.to_csv(summary_path, index=False)
        print(f"\nWrote {len(rows)} result(s) to {args.outdir!r} (summary: {summary_path})")

    # Overlay calibration curves when more than one image was analyzed.
    if len(results) > 1 and not args.no_figures:
        overlay_path = os.path.join(args.outdir, "overlay_calibration.png")
        figure_multi_calibration(results, labels).savefig(
            overlay_path, dpi=150, bbox_inches="tight")
        print(f"Wrote calibration overlay: {overlay_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
