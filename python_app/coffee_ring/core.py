"""Core image-analysis routines for the coffee-ring thrombin assay.

A clean, vectorized Python re-implementation of the original R/Shiny app
(``coffee_ring_shiny_v5.R`` / ``v9``).  Pipeline:

1. Load an image of a spotted array and convert it to a 0..1 grayscale plane.
2. Threshold the grayscale to isolate the bright "coffee ring" deposits.
3. Measure each cell of an ``n_rows x n_cols`` grid.  Column 0 is the
   blank/reference; the remaining columns are increasing analyte (thrombin)
   concentrations; rows are replicates.
4. Normalize each concentration by the blank in the same row, average the
   replicates, and fit a 3-parameter logistic dose-response curve, reporting
   R^2, EC50 and an estimated limit of detection (LOD).

Optimizations / features beyond the R version:

* All cell measurements are read off a single summed-area table (integral
  image): thresholding happens once and each cell is an O(1) rectangle query.
* ``metric="count"`` (thresholded pixel count, the paper's "coffee-ring area")
  or ``metric="intensity"`` (integrated brightness above threshold).
* Optional ``adaptive`` per-cell Otsu thresholding for uneven illumination
  (important for phone photos).
* Otsu global auto-threshold and automatic grid detection.
* Ring-specific metric (bright-ring vs. interior brightness) that targets the
  coffee-ring morphology directly.
* Robust logistic fit with data-driven starts, bounds and graceful fallback.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

import numpy as np
from PIL import Image
from scipy.optimize import curve_fit

# --- Defaults carried over from the original R app -------------------------

DEFAULT_X_BOUNDS: tuple[int, ...] = (0, 60, 140, 220, 290, 360, 440, 520, 583)
DEFAULT_Y_BOUNDS: tuple[int, ...] = (0, 50, 75, 130, 155, 211)
DEFAULT_CONCENTRATIONS: tuple[float, ...] = (0.01, 0.09, 0.23, 0.46, 0.91, 3.63, 7.27)
DEFAULT_THRESHOLD: float = 0.43

# ITU-R 601-2 luma weights (matches PIL "L" and R's imager grayscale closely).
_LUMA = np.array([0.299, 0.587, 0.114], dtype=np.float64)


def load_grayscale(source) -> np.ndarray:
    """Load an image and return a float grayscale array in ``[0, 1]``.

    ``source`` may be a path, file-like object, PIL ``Image`` or numpy array
    (H x W, or H x W x {3,4}).  Returned array is indexed ``[y, x]``.
    """
    if isinstance(source, np.ndarray):
        arr = source
    elif isinstance(source, Image.Image):
        arr = np.asarray(source)
    else:
        with Image.open(source) as im:
            arr = np.asarray(im.convert("RGB"))

    arr = np.asarray(arr, dtype=np.float64)
    if arr.ndim == 3:
        arr = arr[..., :3] @ _LUMA
    elif arr.ndim != 2:
        raise ValueError(f"Unsupported image shape {arr.shape!r}")

    peak = float(arr.max()) if arr.size else 0.0
    if peak > 1.0:
        arr = arr / (65535.0 if peak > 255.0 else 255.0)
    return np.clip(arr, 0.0, 1.0)


def otsu_threshold(gray: np.ndarray, bins: int = 256) -> float:
    """Return an Otsu threshold in ``[0, 1]`` for a 0..1 grayscale array."""
    gray = np.asarray(gray, dtype=np.float64)
    if gray.size == 0:
        return 0.5
    hist, edges = np.histogram(gray.ravel(), bins=bins, range=(0.0, 1.0))
    hist = hist.astype(np.float64)
    total = hist.sum()
    if total == 0:
        return 0.5
    centers = (edges[:-1] + edges[1:]) / 2.0
    w0 = np.cumsum(hist)
    w1 = total - w0
    cum_mean = np.cumsum(hist * centers)
    total_mean = cum_mean[-1]
    with np.errstate(divide="ignore", invalid="ignore"):
        mu0 = cum_mean / w0
        mu1 = (total_mean - cum_mean) / w1
        between = w0 * w1 * (mu0 - mu1) ** 2
    between[~np.isfinite(between)] = 0.0
    # Centre of the maximal plateau (robust to gaps in bimodal histograms).
    best = np.flatnonzero(between >= between.max() - 1e-12)
    return float(centers[best[len(best) // 2]])


@dataclass(frozen=True)
class GridSpec:
    """Column boundaries and per-row ``(top, bottom)`` bands.

    ``x_bounds`` has ``n_cols + 1`` entries (adjacent columns).  ``y_bounds``
    is a flat list of ``2 * n_rows`` entries read as ``(y0,y1),(y2,y3),...``,
    so replicate rows may have gaps between them (as in the original app).
    """

    x_bounds: tuple[int, ...] = DEFAULT_X_BOUNDS
    y_bounds: tuple[int, ...] = DEFAULT_Y_BOUNDS

    def __post_init__(self) -> None:
        if len(self.x_bounds) < 2:
            raise ValueError("x_bounds needs at least two entries")
        if len(self.y_bounds) < 2 or len(self.y_bounds) % 2 != 0:
            raise ValueError("y_bounds needs an even number of entries (>= 2)")

    @property
    def n_cols(self) -> int:
        return len(self.x_bounds) - 1

    @property
    def n_rows(self) -> int:
        return len(self.y_bounds) // 2

    def column_spans(self) -> list[tuple[int, int]]:
        xs = self.x_bounds
        return [(int(xs[j]), int(xs[j + 1])) for j in range(self.n_cols)]

    def row_spans(self) -> list[tuple[int, int]]:
        ys = self.y_bounds
        return [(int(ys[2 * i]), int(ys[2 * i + 1])) for i in range(self.n_rows)]

    def cells(self):
        """Yield ``(row, col, x0, x1, y0, y1)`` for every grid cell."""
        for i, (y0, y1) in enumerate(self.row_spans()):
            for j, (x0, x1) in enumerate(self.column_spans()):
                yield i, j, x0, x1, y0, y1


def _clip_box(x0, x1, y0, y1, w, h):
    x0, x1 = sorted((max(0, min(int(x0), w)), max(0, min(int(x1), w))))
    y0, y1 = sorted((max(0, min(int(y0), h)), max(0, min(int(y1), h))))
    return x0, x1, y0, y1


def _integral_image(values: np.ndarray) -> np.ndarray:
    """Zero-padded summed-area table so a rectangle sum is four lookups."""
    ii = values.astype(np.float64).cumsum(0).cumsum(1)
    return np.pad(ii, ((1, 0), (1, 0)), mode="constant")


def compute_areas(
    gray: np.ndarray,
    grid: GridSpec,
    threshold: float,
    metric: str = "count",
    adaptive: bool = False,
) -> np.ndarray:
    """Return an ``n_rows x n_cols`` array of per-cell measurements.

    metric : ``"count"`` (thresholded pixel count) or ``"intensity"``
        (sum of grayscale values above threshold).
    adaptive : if True, ignore ``threshold`` and pick a per-cell Otsu value,
        which corrects for uneven illumination across the plate.
    """
    if metric not in ("count", "intensity"):
        raise ValueError("metric must be 'count' or 'intensity'")
    h, w = gray.shape

    if adaptive:
        areas = np.zeros((grid.n_rows, grid.n_cols), dtype=np.float64)
        for i, j, x0, x1, y0, y1 in grid.cells():
            x0, x1, y0, y1 = _clip_box(x0, x1, y0, y1, w, h)
            sub = gray[y0:y1, x0:x1]
            if sub.size == 0:
                continue
            m = sub > otsu_threshold(sub)
            areas[i, j] = float(m.sum()) if metric == "count" else float(sub[m].sum())
        return areas

    mask = gray > threshold
    vals = mask.astype(np.float64) if metric == "count" else np.where(mask, gray, 0.0)
    ii = _integral_image(vals)

    areas = np.zeros((grid.n_rows, grid.n_cols), dtype=np.float64)
    for i, j, x0, x1, y0, y1 in grid.cells():
        x0, x1, y0, y1 = _clip_box(x0, x1, y0, y1, w, h)
        areas[i, j] = float(ii[y1, x1] - ii[y0, x1] - ii[y1, x0] + ii[y0, x0])
    return areas


def ring_metric(gray: np.ndarray, grid: GridSpec, inner_frac: float = 0.55) -> np.ndarray:
    """Ring-vs-interior *contrast index* per cell (coffee-ring strength).

    For every cell the bright deposit is isolated with a local Otsu threshold;
    its centroid and typical radius define an outer *ring* (the bright pixels)
    and an *interior* disc (radius < ``inner_frac`` * ring radius).  The score

        (mean(ring) - mean(interior)) / (mean(ring) + mean(interior))

    is a bounded contrast index in ``[-1, 1]``: ~0 for a uniformly filled spot
    and near +1 for a strong hollow coffee-ring (bright edge, dark centre).
    Using a contrast index instead of a raw ratio keeps the metric finite when
    the interior is nearly background.  Returns NaN where no deposit is found.
    """
    h, w = gray.shape
    out = np.full((grid.n_rows, grid.n_cols), np.nan)
    for i, j, x0, x1, y0, y1 in grid.cells():
        x0, x1, y0, y1 = _clip_box(x0, x1, y0, y1, w, h)
        sub = gray[y0:y1, x0:x1]
        if sub.size < 25:
            continue
        mask = sub > otsu_threshold(sub)
        if mask.sum() < 5:
            continue
        yy, xx = np.nonzero(mask)
        cy, cx = yy.mean(), xx.mean()
        gy, gx = np.indices(sub.shape)
        radial = np.sqrt((gy - cy) ** 2 + (gx - cx) ** 2)
        ring_radius = float(np.median(radial[mask]))
        interior = sub[radial < inner_frac * ring_radius]
        ring = sub[mask]
        if interior.size == 0 or ring.size == 0:
            continue
        rm, im = float(ring.mean()), float(interior.mean())
        denom = rm + im
        out[i, j] = (rm - im) / denom if denom > 1e-9 else np.nan
    return out


@dataclass(frozen=True)
class LogisticFit:
    """3-parameter logistic fit ``y = L / (1 + exp(-k(x-x0)))``.

    ``x0`` is the inflection point; for a logistic in linear concentration it
    is the EC50.  ``r2`` is the coefficient of determination on the fitted
    points (NaN if unavailable).
    """

    L: float
    k: float
    x0: float
    success: bool
    message: str = ""
    r2: float = float("nan")

    @property
    def ec50(self) -> float:
        return self.x0

    def predict(self, x) -> np.ndarray:
        x = np.asarray(x, dtype=np.float64)
        return self.L / (1.0 + np.exp(-self.k * (x - self.x0)))

    def concentration_at(self, y: float) -> float:
        """Inverse logistic: concentration giving response ``y`` (NaN if none)."""
        if not np.isfinite(self.L) or self.k == 0 or y <= 0 or y >= self.L:
            return float("nan")
        return float(self.x0 - np.log(self.L / y - 1.0) / self.k)


def _logistic(x, L, k, x0):
    return L / (1.0 + np.exp(-k * (x - x0)))


def fit_logistic(conc: Sequence[float], means: Sequence[float]) -> LogisticFit:
    """Fit a logistic dose-response curve with data-driven initial guesses."""
    x = np.asarray(conc, dtype=np.float64)
    y = np.asarray(means, dtype=np.float64)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 3:
        return LogisticFit(float("nan"), float("nan"), float("nan"), False,
                           "need at least 3 finite points to fit")
    p0 = [max(float(y.max()), 1e-6), 1.0, float(np.median(x))]
    bounds = ([0.0, -np.inf, x.min() - 1.0], [np.inf, np.inf, x.max() + 1.0])
    try:
        popt, _ = curve_fit(_logistic, x, y, p0=p0, bounds=bounds, maxfev=10000)
        resid = y - _logistic(x, *popt)
        ss_res = float(np.sum(resid ** 2))
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else float("nan")
        return LogisticFit(float(popt[0]), float(popt[1]), float(popt[2]), True, "", r2)
    except (RuntimeError, ValueError) as exc:
        return LogisticFit(p0[0], p0[1], p0[2], False, str(exc))


@dataclass
class AnalysisResult:
    """Everything downstream code (GUI / CLI) needs from one analysis run."""

    gray: np.ndarray
    grid: GridSpec
    threshold: float
    areas: np.ndarray                 # n_rows x n_cols measurements
    concentrations: np.ndarray        # length n_cols - 1
    ratios: np.ndarray                # n_rows x (n_cols - 1), area / blank
    means: np.ndarray                 # length n_cols - 1
    ses: np.ndarray                   # standard error per concentration
    fit: LogisticFit
    metric: str = "count"
    adaptive: bool = False
    threshold_source: str = "manual"  # "manual", "otsu" or "adaptive"
    lod: float = float("nan")         # estimated limit of detection (conc units)
    ring: np.ndarray | None = None    # optional ring/interior ratios

    @property
    def mask(self) -> np.ndarray:
        return self.gray > self.threshold

    @property
    def r2(self) -> float:
        return self.fit.r2

    @property
    def ec50(self) -> float:
        return self.fit.ec50

    @property
    def fit_quality(self) -> str:
        """Human-readable flag; low R^2 warns of a model/data mismatch."""
        if not self.fit.success:
            return "unconverged"
        if not np.isfinite(self.fit.r2):
            return "unknown"
        return "good" if self.fit.r2 >= 0.9 else "poor"


def analyze_image(
    source,
    grid: GridSpec | None = None,
    threshold: float | None = None,
    concentrations: Sequence[float] | None = None,
    metric: str = "count",
    adaptive: bool = False,
    ring_analysis: bool = False,
) -> AnalysisResult:
    """Full pipeline: load -> measure -> ratios -> logistic fit (+ EC50/LOD).

    ``threshold`` may be ``None`` for a global Otsu threshold.  ``adaptive``
    overrides both with a per-cell Otsu threshold.  ``metric`` selects pixel
    count vs. integrated intensity.  Set ``ring_analysis`` to also compute the
    ring-vs-interior brightness ratio per cell.
    """
    gray = load_grayscale(source)
    grid = grid or GridSpec()

    if adaptive:
        thr_source = "adaptive"
        threshold = otsu_threshold(gray)  # kept only for the display mask
    elif threshold is None:
        threshold = otsu_threshold(gray)
        thr_source = "otsu"
    else:
        thr_source = "manual"

    areas = compute_areas(gray, grid, float(threshold), metric=metric, adaptive=adaptive)

    n_conc = grid.n_cols - 1
    if concentrations is None:
        concentrations = (DEFAULT_CONCENTRATIONS[:n_conc]
                          if n_conc <= len(DEFAULT_CONCENTRATIONS)
                          else tuple(range(1, n_conc + 1)))
    conc = np.asarray(concentrations, dtype=np.float64)
    if conc.size != n_conc:
        raise ValueError(f"expected {n_conc} concentrations, got {conc.size}")

    blank = areas[:, [0]].astype(np.float64).copy()
    blank[blank == 0] = np.nan
    ratios = areas[:, 1:].astype(np.float64) / blank

    means = np.nanmean(ratios, axis=0) if ratios.size else np.array([])
    n_rep = np.sum(~np.isnan(ratios), axis=0)
    if ratios.shape[0] > 1:
        stdev = np.nanstd(ratios, axis=0, ddof=1)
    else:
        stdev = np.zeros(n_conc)
    with np.errstate(invalid="ignore"):
        ses = np.where(n_rep > 0, stdev / np.sqrt(np.maximum(n_rep, 1)), 0.0)

    fit = fit_logistic(conc, means)

    # Estimated LOD: concentration where response = baseline + 3*sigma, with the
    # baseline the fitted response near zero and sigma the pooled replicate SE.
    lod = float("nan")
    if fit.success and np.isfinite(fit.L):
        baseline = float(fit.predict(np.array([conc.min()]))[0])
        sigma = float(np.nanmean(ses)) if np.any(ses > 0) else 0.0
        lod = fit.concentration_at(baseline + 3.0 * sigma)

    ring = ring_metric(gray, grid) if ring_analysis else None

    return AnalysisResult(
        gray=gray, grid=grid, threshold=float(threshold), areas=areas,
        concentrations=conc, ratios=ratios, means=means, ses=ses, fit=fit,
        metric=metric, adaptive=adaptive, threshold_source=thr_source,
        lod=lod, ring=ring,
    )


# --- Optional automatic grid detection -------------------------------------

def auto_detect_grid(
    gray: np.ndarray,
    n_rows: int = 3,
    n_cols: int = 8,
    threshold: float | None = None,
    min_spot_frac: float = 5e-4,
) -> GridSpec | None:
    """Best-effort detection of the spot grid from the image itself.

    Thresholds the image, labels bright blobs, then clusters their centroids
    into ``n_rows`` bands and ``n_cols`` columns to derive boundary lines.
    Returns ``None`` if too few blobs are found; callers should fall back to
    the default boundaries.
    """
    from scipy import ndimage

    h, w = gray.shape
    thr = otsu_threshold(gray) if threshold is None else threshold
    mask = gray > thr
    labels, n = ndimage.label(mask)
    if n == 0:
        return None

    sizes = ndimage.sum(np.ones_like(labels), labels, index=np.arange(1, n + 1))
    keep = np.where(sizes >= max(1.0, min_spot_frac * h * w))[0] + 1
    if keep.size < max(n_rows, n_cols):
        return None

    centroids = np.array(ndimage.center_of_mass(mask, labels, keep))  # (k, 2)=(y, x)
    boxes = ndimage.find_objects(labels)
    cy, cx = centroids[:, 0], centroids[:, 1]

    row_centers, row_labels = _cluster_1d(cy, n_rows)
    col_centers, _ = _cluster_1d(cx, n_cols)

    col_centers = np.sort(col_centers)
    pitch = np.mean(np.diff(col_centers)) if col_centers.size > 1 else w / n_cols
    x_bounds = [max(0, col_centers[0] - pitch / 2)]
    x_bounds += [(col_centers[j] + col_centers[j + 1]) / 2 for j in range(n_cols - 1)]
    x_bounds.append(min(w, col_centers[-1] + pitch / 2))

    order = np.argsort(row_centers)
    y_bounds: list[float] = []
    for r in order:
        members = np.where(row_labels == r)[0]
        tops, bots = [], []
        for m in members:
            sl = boxes[keep[m] - 1]
            if sl is not None:
                tops.append(sl[0].start)
                bots.append(sl[0].stop)
        if tops:
            y_bounds += [min(tops), max(bots)]
        else:
            c = row_centers[r]
            y_bounds += [max(0, c - 15), min(h, c + 15)]

    return GridSpec(
        x_bounds=tuple(int(round(v)) for v in x_bounds),
        y_bounds=tuple(int(round(v)) for v in y_bounds),
    )


def _cluster_1d(values: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """Tiny deterministic 1-D k-means; returns ``(centers, labels)``."""
    values = np.asarray(values, dtype=np.float64)
    lo, hi = values.min(), values.max()
    centers = np.linspace(lo, hi, k) if hi > lo else np.full(k, lo)
    labels = np.zeros(values.shape[0], dtype=int)
    for _ in range(50):
        labels = np.argmin(np.abs(values[:, None] - centers[None, :]), axis=1)
        new = centers.copy()
        for c in range(k):
            sel = values[labels == c]
            if sel.size:
                new[c] = sel.mean()
        if np.allclose(new, centers):
            break
        centers = new
    return centers, labels
