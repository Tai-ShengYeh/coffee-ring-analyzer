# ☕ Coffee Ring Analyzer

[![Live Demo](https://img.shields.io/badge/live%20demo-online-brightgreen?logo=github)](https://tai-shengyeh.github.io/coffee-ring-analyzer/)
[![Deploy Pages](https://github.com/Tai-ShengYeh/coffee-ring-analyzer/actions/workflows/pages.yml/badge.svg)](https://github.com/Tai-ShengYeh/coffee-ring-analyzer/actions/workflows/pages.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue?logo=python&logoColor=white)](python_app)
[![Streamlit](https://img.shields.io/badge/Streamlit-GUI-ff4b4b?logo=streamlit&logoColor=white)](python_app)
[![No dependencies](https://img.shields.io/badge/mobile-single--file%20HTML-e8a34d?logo=html5&logoColor=white)](mobile_app)
[![License: MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](LICENSE)

Quantify the **coffee-ring effect** in spotted assay arrays: threshold a photo
of a plate, count the bright-ring pixels per cell, normalize to the blank, and
fit a logistic dose–response calibration curve (**R² / EC50 / LOD**).

> 咖啡環效應 (coffee-ring effect) 樣點陣列定量工具。把一排樣點的照片，自動量化成
> 面積數據並繪出濃度–訊號校正曲線。所有運算都在本機/瀏覽器完成。

## Two ways to use it

| | 📱 Mobile / browser | 🖥️ Desktop (Python) |
|---|---|---|
| Folder | [`mobile_app/`](mobile_app) | [`python_app/`](python_app) |
| Run | **[Open the live app ▶](https://tai-shengyeh.github.io/coffee-ring-analyzer/)** (or open `index.html`) | `streamlit run app.py` / `python cli.py …` |
| Best for | Quick capture at the bench, phone camera, offline, sharing | Batch processing, overlays, scripting, unit-tested core |
| Highlights | Live webcam preview, auto grid + Otsu, in-page demo, CSV export | `count`/`intensity` metrics, adaptive threshold, ring-contrast, multi-plate overlay |

**📖 使用教學 (usage tutorial):**
<https://tai-shengyeh.github.io/coffee-ring-analyzer/tutorial.html>

## Quick start

### Mobile / browser (no install)
Open **<https://tai-shengyeh.github.io/coffee-ring-analyzer/>** on a phone or
desktop browser, tap **🧪 載入範例圖** to try the built-in demo, then use your own
photo. Everything runs client-side — **images are never uploaded**.

### Desktop (Python)
```bash
cd python_app
pip install -r requirements.txt
streamlit run app.py                    # GUI (file upload or webcam)
python cli.py path/to/*.jpg --auto-threshold --auto-grid -o out/   # batch
python tests/test_core.py               # run the tests
```

## How it works

1. Grayscale (ITU-R 601) → threshold (manual, Otsu, or adaptive per-cell).
2. Per-cell measurement over a grid: thresholded pixel **count** (the coffee-ring
   area) or integrated **intensity**. Column 0 is the blank/reference.
3. Ratio to the in-row blank → replicate mean ± SE.
4. Three-parameter logistic fit `y = L / (1 + exp(-k·(x - x0)))` with R², EC50,
   and an estimated LOD; a quality flag warns on poor fits.

The mobile app and the Python core implement the **same algorithm** and give
matching results (e.g. on the reference thrombin plate: EC50 ≈ 0.19, R² ≈ 0.95).

## Repository layout

```
mobile_app/     single-file offline web app (index.html) + tutorial.html  → GitHub Pages
python_app/     reusable coffee_ring/ core + Streamlit app + CLI + tests
.github/        Pages deploy workflow
```

> Note: the reference assay images and unpublished research data used during
> development are **not** included in this public repository.

## License

MIT — see [LICENSE](LICENSE). (Change this if your project needs a different
license.)

Origin: a Python re-implementation and optimization of an R/Shiny coffee-ring
analysis app.
