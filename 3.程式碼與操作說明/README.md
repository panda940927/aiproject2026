# 程式碼與操作說明

## 檔案介紹

| 檔案 | 用途 |
|---|---|
| `aco_tsp_all_in_one.py` | **主程式**：一次完成實驗、統計與繪圖 |
| `ant.py` | 分開版：只執行實驗 |
| `chart.py` | 分開版：讀取 `convergence_rep.csv` 繪圖 |
| `exact_check.py` | 以 Held-Karp 動態規劃求精確最短解 |
| `testdata.csv` | 20 個城市的座標 |

## 資料夾結構

```text
3.程式碼與操作說明/
├── README.md                  # 本說明文件
├── aco_tsp_all_in_one.py      # 主程式：實驗＋繪圖
├── ant.py                     # 分開版：實驗
├── chart.py                   # 分開版：繪圖
├── exact_check.py             # 精確解查核
├── testdata.csv               # 20 個城市座標
└── result/                    # 執行主程式或精確解查核後產生
```

## 環境需求

- Python 3.9 以上
- 主程式的實驗部分只用標準函式庫
- `matplotlib`（選用）：輸出 PNG 圖表，未安裝時改輸出 SVG
- `numpy`：只有 `exact_check.py` 需要

```bash
pip install matplotlib numpy
```

## 執行方式

以下指令請在本資料夾（`3.程式碼與操作說明`）內執行。部分系統需將 `python` 改為 `python3`。

### 方式一：一鍵執行（建議）

```bash
python aco_tsp_all_in_one.py testdata.csv
```

不加檔名時，程式會提示輸入路徑；可將 CSV 拖曳進終端機，或按 Enter 自動載入。結果輸出至 `result/`。

### 方式二：分開執行

```bash
python ant.py testdata.csv
python chart.py
```

此方式的結果直接輸出在目前資料夾，不會放進 `result/`。

### 查核精確解

```bash
python exact_check.py testdata.csv
```

結果輸出至 `result/exact_check.csv`。20 城市的計算時間較長，視電腦效能而定。

## 輸入格式

UTF-8 編碼的 CSV，欄位名稱必須是 `地點,x,y`：

```csv
地點,x,y
1,37,17
2,21,13
3,65,26
```

第一個城市固定為起點。預設測試前 10、15、20 個城市，因此主程式至少需要 20 筆資料。

## 輸出檔案

| 檔案 | 內容 |
|---|---|
| `distance_matrix.csv` | 城市兩兩之間的歐幾里得距離 |
| `summary_results.csv` | 12 組條件的最佳值、平均、標準差、可行次數與耗時 |
| `raw_runs.csv` | 120 次執行的原始紀錄與最佳路徑 |
| `convergence_rep.csv` | 代表執行（20 城市、seed=1）的收斂數據 |
| `convergence_chart.png` / `.svg` | 收斂曲線圖 |
| `exact_check.csv` | 精確最短長度與路線 |

## 參數調整

修改程式開頭的 `CONFIG`：

| 參數 | 預設值 | 說明 |
|---|---|---|
| `problem_sizes` | `[10, 15, 20]` | 測試的城市數 |
| `rho_list` | `[0.1, 0.3, 0.5]` | 費洛蒙揮發率 |
| `num_ants` / `max_rounds` | `20` / `100` | 螞蟻數 / 輪數 |
| `alpha` / `beta` | `1.0` / `2.0` | 費洛蒙 / 距離的影響程度 |
| `q_deposit` | `100.0` | 費洛蒙釋放常數 |
| `seeds` | `1～10` | 亂數種子 |
| `rep_problem_size` / `rep_seed` | `20` / `1` | 繪製收斂曲線的代表執行 |

注意：`exact_check.py` 的城市數另由 `SIZES` 設定；`chart.py` 的圖表標題另由 `PLOT_CONFIG` 設定，修改實驗參數時需一併更新。

## 演算法流程

1. 初始化所有道路的費洛蒙。
2. 每隻螞蟻從起點出發，依「費洛蒙^α × (1/距離)^β」的權重，以輪盤法挑選下一個未拜訪城市。
3. 計算含返回起點的總長度，更新目前最佳解。
4. 每輪結束後，費洛蒙先乘上 `(1 - rho)`，再讓每隻螞蟻在走過的道路增加 `Q / 路線長度`。
5. 重複到設定的輪數為止。
