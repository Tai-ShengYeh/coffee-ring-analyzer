# Coffee Ring Effect Analysis — Python edition

An optimized Python rewrite of the original R/Shiny thrombin coffee-ring assay
app (`coffee_ring_shiny_v5.R` / `v9`). It thresholds a grayscale image of a
spotted array, counts the bright "coffee ring" pixels in each grid cell,
normalizes each analyte spot to the in-row blank, and fits a logistic
dose–response calibration curve.

## What's in the box

| File | Purpose |
|------|---------|
| `coffee_ring/core.py` | Pure, vectorized analysis pipeline (no UI dependency) |
| `coffee_ring/plotting.py` | Matplotlib figures (grid overlay, mask, calibration) |
| `app.py` | Streamlit GUI — the interactive equivalent of the Shiny app |
| `cli.py` | Command-line batch analyzer |
| `tests/test_core.py` | Unit tests |

## Install

```bash
cd python_app
pip install -r requirements.txt
```

## Run the GUI

```bash
streamlit run app.py
```

Then upload an assay image (e.g. `../Coffee_Ring_Shiny_APP/Figure11A.jpg`),
adjust the threshold and grid, and read off the areas and calibration curve.

**Webcam capture:** in the sidebar switch *Image source* to **Webcam** to take
a photo with your computer's camera (`st.camera_input`) instead of uploading a
file — handy for capturing a plate straight from the bench. (The browser will
ask for camera permission; it needs `localhost` or an HTTPS URL.)

## Run from the command line

```bash
# default 3x8 grid + fixed threshold
python cli.py ../Coffee_Ring_Shiny_APP/Figure11A.jpg -o out/

# let the tool choose the threshold and find the grid
python cli.py ../Coffee_Ring_Shiny_APP/Figure11A.jpg --auto-threshold --auto-grid -o out/

# integrated-intensity metric + ring analysis, batch several plates with an
# overlaid calibration comparison
python cli.py ../Coffee_Ring_Shiny_APP/Figure*.jpg \
    --auto-threshold --auto-grid --metric intensity --ring -o out/
```

Flags: `--metric {count,intensity}`, `--adaptive` (per-cell Otsu),
`--ring` (ring-contrast metric), `--auto-threshold`, `--auto-grid`.

Outputs per image: `<name>_areas.csv`, `<name>_grid.png`,
`<name>_threshold.png`, `<name>_calibration.png` (with R²/EC50/LOD),
optional `<name>_ring.{csv,png}`, plus a batch `summary.csv` and, for multiple
images, an `overlay_calibration.png`.

## Datasets to test with

These reference assay images were used during development. They are **not
included in the public repository** (they are unpublished research data); use
your own plate photos, or the mobile app's built-in **🧪 load sample** button:

| Image | Layout | Notes |
|-------|--------|-------|
| `Coffee_Ring_Shiny_APP/Figure11A.jpg` | 8×3 | Thrombin series — fits well (R² ≈ 0.95) |
| `Coffee_Ring_Shiny_APP/Figure10B.jpg` | 8×3 | Different plate — flagged "poor" fit |
| `Coffee_Ring_Shiny_APP/Figure11C.jpg` | 8×3 | Control-like — flagged "poor" fit |
| `coffee_ring/Fig15S.jpg` | ~12×3 | Larger grid; set `--x-bounds`/cols accordingly |
| `coffee_ring/Yang_beta-lactoglobulin_2023.jpg` | 1×9 | Single-row assay (crop the spot strip first) |

## Use as a library

```python
from coffee_ring import analyze_image, GridSpec

result = analyze_image("Figure11A.jpg", threshold=0.43)
print(result.areas)          # 3 x 8 pixel counts
print(result.means, result.ses)
print(result.fit.L, result.fit.k, result.fit.x0)
```

## Key improvements over the R/Shiny version

- **Vectorized areas** — a single threshold mask + integral image gives every
  cell area as an O(1) rectangle query (the R app re-sliced and re-summed a
  sub-image per cell).
- **Auto threshold** (Otsu) and **auto grid detection** remove manual
  coordinate tuning.
- **Two metrics** — thresholded pixel `count` (the paper's coffee-ring area) or
  integrated `intensity` (summed brightness above threshold).
- **Adaptive per-cell thresholding** for uneven illumination — useful for phone
  photos. (Note: for assays where brightness *is* the signal, a single global
  threshold usually gives the cleaner dose-response.)
- **Fit diagnostics** — R², EC50 and an estimated LOD, plus a good/poor quality
  flag that warns when the model or concentration mapping doesn't match a plate.
- **Ring-contrast metric** — an edge-vs-interior contrast index that targets the
  coffee-ring morphology directly, independent of raw pixel count.
- **Batch overlay** — analyze many plates and overlay their calibration curves.
- **Not hard-coded to 3×8** — grid size follows the boundary lists; the
  concentration series is editable.
- **Robust logistic fit** — data-driven starting values and bounds, graceful
  fallback instead of an error when the curve won't converge.
- **Reusable core** separated from the UI, with unit tests and CSV/PNG export.

## Mobile version

A self-contained, offline single-file web app lives in
[`../mobile_app/index.html`](../mobile_app/index.html): open it on a phone,
shoot or upload a photo, auto-detect the grid and threshold, and read off the
same calibration curve (R²/EC50/LOD) — all in the browser, no server, no
upload. See `../mobile_app/README.md`.

## Grid convention

`x_bounds` has `n_cols + 1` entries (adjacent columns; column 0 is the blank).
`y_bounds` is read in pairs `(y1,y2),(y3,y4),…` so replicate rows may have gaps
between them — matching the original app's defaults.
