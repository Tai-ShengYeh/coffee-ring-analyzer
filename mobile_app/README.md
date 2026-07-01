# Coffee Ring Analyzer — 手機版 (single-file HTML)

**🚀 線上使用：** https://tai-shengyeh.github.io/coffee-ring-analyzer/
· **📖 使用教學：** https://tai-shengyeh.github.io/coffee-ring-analyzer/tutorial.html

`index.html` 是一個**單檔、離線可用**的手機網頁程式，用來分析咖啡環效應
(coffee-ring effect) 樣點陣列。所有影像運算都在手機瀏覽器內完成，**影像不會
上傳到任何伺服器**。用手機瀏覽器開啟上面的網址即可，或按頁面的「🧪 載入範例圖」直接試跑。

## 功能

- 🎥 **即時預覽** — 頁內開啟相機串流 (`getUserMedia`)，即時對準後按「擷取此畫面」；
  多鏡頭可下拉切換 (前/後鏡頭)。**需 https 或 localhost 環境**。
- 📷 **拍照或上傳** — 「拍照」直接開系統相機 (`capture=environment`)，或上傳既有圖片。
- 🎯 **自動偵測方框** + ✨ **自動閾值 (Otsu)** — 免手動輸入座標。
- 拖曳四角調整 ROI 方框，自動平均分割成「欄 × 列」網格。
- 閾值滑桿 + 原圖／閾值遮罩即時切換。
- 量測指標：**像素數 (area)** 或 **積分強度 (intensity)**。
- 三參數 logistic 校正曲線 (Levenberg–Marquardt 擬合)，顯示
  **R²、EC50、LOD、L、k**，並標示擬合品質 (good / poor)。
- 面積表格 + ratio 平均，一鍵 **匯出 CSV**。

## 使用方式

**方法 1：直接開檔**
把 `index.html` 傳到手機 (LINE / email / USB)，用瀏覽器開啟即可，完全離線。

**方法 2：GitHub Pages / 任意靜態主機**
把這個資料夾推到 GitHub 並開啟 Pages，就能用網址分享給實驗室同仁。
（純靜態，不需後端。）

**方法 3：本機測試**
```bash
cd mobile_app
python -m http.server 8000
# 瀏覽器開 http://localhost:8000/index.html
```

## 操作流程

1. 「即時預覽」對準後擷取，或「拍照」/「上傳圖片」。
2. 按「自動偵測方框」「自動閾值」，或手動拖曳四角、拉閾值滑桿。
3. 設定欄數 (含空白參考欄)、列數 (重複)、以及各非空白欄的濃度。
4. 按「分析並繪製校正曲線」→ 看 R²/EC50/LOD 與曲線 → 匯出 CSV。

## 與桌面／Python 版的對應

演算法與 `../python_app` 一致：ITU-R 601 灰階、Otsu 自動閾值、
逐格 count / intensity、blank 正規化、三參數 logistic 擬合。
以 `Figure11A.jpg` 實測，手機版與 Python 版結果幾乎相同
(EC50 ≈ 0.19、R² ≈ 0.95)。

> 差異：手機版把 ROI 方框「平均分割」成網格 (欄等寬、列等高)，
> 桌面版可指定不等間距的列邊界。對規則排列的樣點兩者結果一致。

## 相容性

需要支援 Canvas 與 Pointer Events 的現代瀏覽器
(iOS Safari 13+、Android Chrome)。無任何外部函式庫或網路需求。
