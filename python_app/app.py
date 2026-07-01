"""Streamlit GUI for coffee-ring thrombin-assay analysis.

Python/Streamlit rewrite of the original R/Shiny app.  Run with::

    streamlit run app.py

Improvements over the Shiny version:
* One-click Otsu auto-threshold and automatic grid detection.
* Live per-cell area annotations on the threshold image.
* Editable concentration list and CSV/PNG downloads of every result.
* Vectorized area computation (integral image) -- instant recompute.
"""

from __future__ import annotations

import io

import numpy as np
import pandas as pd
import streamlit as st

from coffee_ring.core import (
    DEFAULT_CONCENTRATIONS,
    DEFAULT_THRESHOLD,
    DEFAULT_X_BOUNDS,
    DEFAULT_Y_BOUNDS,
    GridSpec,
    analyze_image,
    auto_detect_grid,
    load_grayscale,
    otsu_threshold,
)
from coffee_ring.plotting import (
    figure_calibration,
    figure_multi_calibration,
    figure_ring,
    figure_threshold,
    figure_with_grid,
)

st.set_page_config(page_title="Coffee Ring Effect Analysis", layout="wide")
st.title("Coffee Ring Effect Analysis")
st.caption("Thrombin coffee-ring assay — Python/Streamlit port of the R/Shiny app")


def _fig_png_bytes(fig) -> bytes:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=150, bbox_inches="tight")
    return buf.getvalue()


# --- Sidebar: inputs -------------------------------------------------------

with st.sidebar:
    st.header("1. Image")
    source_kind = st.radio("Image source", ["Upload file", "Webcam"], horizontal=True,
                           help="Webcam uses your browser camera to take a photo")
    uploaded = None
    camera_shot = None
    if source_kind == "Upload file":
        uploaded = st.file_uploader("Select figure",
                                    type=["jpg", "jpeg", "png", "bmp", "tif", "tiff"])
    else:
        camera_shot = st.camera_input("Take a photo of the assay plate")

    st.header("2. Threshold & metric")
    auto_thr = st.checkbox("Auto (Otsu)", value=False)
    adaptive = st.checkbox("Adaptive per-cell threshold", value=False,
                           help="Per-cell Otsu; corrects uneven lighting (good for phone photos)")
    metric = st.radio("Cell metric", ["count", "intensity"], horizontal=True,
                      help="count = thresholded pixels (paper's area); intensity = summed brightness")
    ring_on = st.checkbox("Ring contrast analysis", value=False,
                          help="Edge-vs-interior contrast index per spot")

    st.header("3. Grid")
    n_cols = st.number_input("Columns (incl. blank)", 2, 20, 8)
    n_rows = st.number_input("Replicate rows", 1, 10, 3)
    do_autogrid = st.button("Auto-detect grid")

# Load grayscale once (cached in session) so widgets recompute cheaply.
# A webcam snapshot and an uploaded file are both file-like -> same code path.
gray = None
image_source = uploaded if uploaded is not None else camera_shot
if image_source is not None:
    gray = load_grayscale(image_source)

# Resolve default/auto grid boundaries, kept in session so edits persist.
if "x_bounds" not in st.session_state:
    st.session_state.x_bounds = list(DEFAULT_X_BOUNDS)
    st.session_state.y_bounds = list(DEFAULT_Y_BOUNDS)

if do_autogrid and gray is not None:
    detected = auto_detect_grid(gray, n_rows=int(n_rows), n_cols=int(n_cols))
    if detected is not None:
        st.session_state.x_bounds = list(detected.x_bounds)
        st.session_state.y_bounds = list(detected.y_bounds)
        st.sidebar.success("Grid detected from image.")
    else:
        st.sidebar.warning("Could not detect grid; keeping current values.")

# Keep boundary lists the right length when the user changes row/col counts.
def _resize(lst, length, fill_hi):
    lst = list(lst)
    if len(lst) < length:
        lst += list(np.linspace(lst[-1] if lst else 0, fill_hi, length - len(lst) + 1))[1:]
    return [int(v) for v in lst[:length]]

want_x = int(n_cols) + 1
want_y = int(n_rows) * 2
w_hi = gray.shape[1] if gray is not None else 583
h_hi = gray.shape[0] if gray is not None else 211
st.session_state.x_bounds = _resize(st.session_state.x_bounds, want_x, w_hi)
st.session_state.y_bounds = _resize(st.session_state.y_bounds, want_y, h_hi)

with st.sidebar:
    if auto_thr and gray is not None:
        threshold = otsu_threshold(gray)
        st.info(f"Otsu threshold = {threshold:.3f}")
    else:
        threshold = st.number_input("Threshold (0–1)", 0.0, 1.0, DEFAULT_THRESHOLD, 0.01)

    with st.expander("Column boundaries (x)", expanded=False):
        st.session_state.x_bounds = [
            st.number_input(f"x{i+1}", 0, max(w_hi, 10000),
                            int(st.session_state.x_bounds[i]), key=f"x_{i}")
            for i in range(want_x)
        ]
    with st.expander("Row boundaries (y)", expanded=False):
        st.session_state.y_bounds = [
            st.number_input(f"y{i+1}", 0, max(h_hi, 10000),
                            int(st.session_state.y_bounds[i]), key=f"y_{i}")
            for i in range(want_y)
        ]

    st.header("4. Concentrations")
    default_conc = ", ".join(str(c) for c in DEFAULT_CONCENTRATIONS[: int(n_cols) - 1])
    conc_text = st.text_area("One per non-blank column (comma-separated)", default_conc)


# --- Main panel ------------------------------------------------------------

if gray is None:
    st.info("⬅ Upload an assay image — or switch the source to *Webcam* and take a photo — to begin.")
    st.stop()

st.write(f"**Image dimensions:** {gray.shape[1]} × {gray.shape[0]} (W × H)")

grid = GridSpec(tuple(st.session_state.x_bounds), tuple(st.session_state.y_bounds))

try:
    concentrations = [float(v) for v in conc_text.replace("\n", ",").split(",") if v.strip()]
except ValueError:
    st.error("Concentrations must be numbers separated by commas.")
    st.stop()

if len(concentrations) != grid.n_cols - 1:
    st.error(f"Need {grid.n_cols - 1} concentrations (one per non-blank column); "
             f"got {len(concentrations)}.")
    st.stop()

result = analyze_image(gray, grid=grid,
                       threshold=None if adaptive else float(threshold),
                       concentrations=concentrations, metric=metric,
                       adaptive=adaptive, ring_analysis=ring_on)

col_a, col_b = st.columns(2)
with col_a:
    st.subheader("Grayscale + grid")
    st.pyplot(figure_with_grid(gray, grid))
with col_b:
    st.subheader("Threshold mask")
    st.pyplot(figure_threshold(result))

st.subheader("Coffee-ring areas (thresholded pixel counts)")
col_labels = ["blank"] + [f"{c:g}" for c in concentrations]
area_df = pd.DataFrame(result.areas,
                       index=[f"row {i+1}" for i in range(grid.n_rows)],
                       columns=col_labels)
st.dataframe(area_df, use_container_width=True)

st.subheader("Intensity ratios (area / blank)")
ratio_df = pd.DataFrame(result.ratios,
                        index=[f"row {i+1}" for i in range(grid.n_rows)],
                        columns=[f"{c:g}" for c in concentrations])
summary = pd.DataFrame({"mean": result.means, "SE": result.ses},
                       index=[f"{c:g}" for c in concentrations]).T
st.dataframe(pd.concat([ratio_df, summary]), use_container_width=True)

if ring_on and result.ring is not None:
    st.subheader("Ring contrast index (edge vs interior)")
    st.pyplot(figure_ring(result))

st.subheader("Calibration curve")
cal_fig = figure_calibration(result)
st.pyplot(cal_fig)

fit = result.fit
m1, m2, m3, m4 = st.columns(4)
m1.metric("R²", f"{fit.r2:.3f}" if np.isfinite(fit.r2) else "—")
m2.metric("EC50", f"{fit.ec50:.3g}" if np.isfinite(fit.ec50) else "—")
m3.metric("LOD", f"{result.lod:.3g}" if np.isfinite(result.lod) else "—")
m4.metric("Fit quality", result.fit_quality)

if not fit.success:
    st.warning(f"Logistic fit did not converge ({fit.message}); showing initial guess.")
elif result.fit_quality == "poor":
    st.warning("Low R² — the logistic model / concentration mapping may not "
               "match this plate. Check the grid, threshold, and concentrations.")
else:
    st.success(f"Logistic fit: L = {fit.L:.3f}, k = {fit.k:.3f}, x0 = {fit.x0:.3f}")

# --- Downloads -------------------------------------------------------------

st.subheader("Export")
export_df = area_df.copy()
csv_bytes = export_df.to_csv().encode("utf-8")
d1, d2 = st.columns(2)
with d1:
    st.download_button("Download areas (CSV)", csv_bytes, "coffee_ring_areas.csv", "text/csv")
with d2:
    st.download_button("Download calibration curve (PNG)",
                       _fig_png_bytes(cal_fig), "calibration_curve.png", "image/png")


# --- Batch overlay (compare several plates) --------------------------------

st.divider()
st.subheader("Batch overlay — compare multiple plates")
st.caption("Analyzes each image with the current grid, threshold and metric, "
           "then overlays their calibration curves.")
batch_files = st.file_uploader(
    "Upload several assay images", type=["jpg", "jpeg", "png", "bmp", "tif", "tiff"],
    accept_multiple_files=True, key="batch")

if batch_files:
    results, labels = [], []
    for f in batch_files:
        try:
            g = load_grayscale(f)
            res = analyze_image(
                g, grid=grid, threshold=None if adaptive else float(threshold),
                concentrations=concentrations, metric=metric, adaptive=adaptive)
            results.append(res)
            labels.append(f.name)
        except Exception as exc:  # noqa: BLE001
            st.warning(f"{f.name}: {exc}")
    if results:
        st.pyplot(figure_multi_calibration(results, labels))
        st.dataframe(pd.DataFrame([
            {"image": lbl, "R2": r.fit.r2, "EC50": r.fit.ec50,
             "LOD": r.lod, "quality": r.fit_quality}
            for lbl, r in zip(labels, results)
        ]).set_index("image"), use_container_width=True)
