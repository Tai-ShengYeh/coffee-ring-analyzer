"""Coffee-ring effect analysis toolkit (Python port of the R/Shiny app).

Public API re-exported from :mod:`coffee_ring.core` for convenience::

    from coffee_ring import analyze_image, GridSpec, DEFAULT_CONCENTRATIONS
"""

from .core import (
    DEFAULT_CONCENTRATIONS,
    DEFAULT_X_BOUNDS,
    DEFAULT_Y_BOUNDS,
    AnalysisResult,
    GridSpec,
    LogisticFit,
    analyze_image,
    auto_detect_grid,
    compute_areas,
    fit_logistic,
    load_grayscale,
    otsu_threshold,
    ring_metric,
)

__all__ = [
    "DEFAULT_CONCENTRATIONS",
    "DEFAULT_X_BOUNDS",
    "DEFAULT_Y_BOUNDS",
    "AnalysisResult",
    "GridSpec",
    "LogisticFit",
    "analyze_image",
    "auto_detect_grid",
    "compute_areas",
    "fit_logistic",
    "load_grayscale",
    "otsu_threshold",
    "ring_metric",
]

__version__ = "1.0.0"
