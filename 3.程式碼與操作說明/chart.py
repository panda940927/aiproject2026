#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ACO 期末專題第六節：「評估次數對目前最佳值」收斂曲線自動繪圖程式
------------------------------------------------------------
功能：
1. 自動讀取 aco_tsp_experiment_v2.py 產生的 convergence_rep.csv。
2. 自動在圖表標題與副標題標示「問題規模」、「參數設定」與「隨機種子」。
3. 優先使用 matplotlib 產出高解析度 PNG（convergence_chart.png）；
   若電腦未安裝 matplotlib，會自動改用內建標準函式庫產出可直接在瀏覽器開啟/列印的 SVG 向量圖（convergence_chart.svg）。
"""

import csv
import os

# =====================================================================
# 【圖表標示設定】可依你的實驗調整（預設對應 aco_tsp_experiment_v2.py）
# =====================================================================
PLOT_CONFIG = {
    "input_csv": "convergence_rep.csv",
    "output_png": "convergence_chart.png",
    "output_svg": "convergence_chart.svg",
    "problem_label": "20 城市 (problem 20)",
    "seed_label": "seed = 1 (第 1 次執行)",
    "setting_label": "ACO (alpha=1, beta=2, 20蟻×100輪=2000次評估) vs 隨機方法",
}


def load_convergence_data(csv_path):
    if not os.path.exists(csv_path):
        raise FileNotFoundError(
            f"找不到「{csv_path}」！請先執行 aco_tsp_experiment_v2.py 產生該檔案。"
        )
    evals = []
    series = {}
    with open(csv_path, mode="r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        cols = [c for c in reader.fieldnames if c != "評估次數"]
        for c in cols:
            series[c] = []
        for row in reader:
            evals.append(int(row["評估次數"]))
            for c in cols:
                series[c].append(float(row[c]))
    return evals, series


def format_legend_name(col_name):
    if col_name.startswith("ACO_"):
        return f"ACO ({col_name.replace('ACO_', '')})"
    if col_name == "Random":
        return "隨機方法 (Random)"
    return col_name


def plot_with_matplotlib(evals, series, cfg):
    import matplotlib.pyplot as plt

    # 設定中文字體（自動相容 Windows / macOS / Linux 常見字型）
    plt.rcParams["font.sans-serif"] = [
        "Microsoft JhengHei", "PingFang TC", "Noto Sans CJK TC",
        "Heiti TC", "SimHei", "Arial Unicode MS", "DejaVu Sans"
    ]
    plt.rcParams["axes.unicode_minus"] = False

    fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)

    # 配色與線條樣式（對齊範例圖風格：ACO 用實線、Random 用虛線）
    palette = ["#2b2d42", "#1d6996", "#b5651d", "#2a9d8f", "#6a4c93"]
    color_idx = 0

    for col_name, values in series.items():
        label = f"{format_legend_name(col_name)} [終值: {values[-1]:.2f}]"
        if col_name == "Random":
            ax.step(
                evals, values, where="post",
                label=label, color="#7f8c8d", linestyle="--", linewidth=1.8
            )
        else:
            c = palette[color_idx % len(palette)]
            color_idx += 1
            ax.step(
                evals, values, where="post",
                label=label, color=c, linestyle="-", linewidth=2.0
            )

    # 主標題與副標題：明確標示問題、設定、種子
    main_title = f"評估次數對目前最佳值收斂曲線｜問題：{cfg['problem_label']}｜種子：{cfg['seed_label']}"
    sub_title = f"設定：{cfg['setting_label']}"
    fig.suptitle(main_title, fontsize=13, fontweight="bold", y=0.97)
    ax.set_title(sub_title, fontsize=10, color="#444444", pad=10)

    ax.set_xlabel("完整候選解評估次數 (Complete candidate evaluations)", fontsize=11, labelpad=8)
    ax.set_ylabel("目前最佳值 (Best value so far，越小越好)", fontsize=11, labelpad=8)

    ax.set_xlim(0, max(evals))
    ax.grid(True, linestyle=":", alpha=0.5, color="#cccccc")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=9.5)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    plt.savefig(cfg["output_png"], dpi=200)
    plt.close(fig)
    print(f"[繪圖完成] 已產出高解析度圖表：{cfg['output_png']}")


def plot_fallback_svg(evals, series, cfg):
    """無 matplotlib 時的純標準函式庫 SVG 向量圖備援"""
    w, h = 960, 500
    pad_l, pad_r, pad_t, pad_b = 80, 40, 85, 65
    plot_w = w - pad_l - pad_r
    plot_h = h - pad_t - pad_b

    all_vals = [v for vals in series.values() for v in vals]
    min_y, max_y = min(all_vals) * 0.95, max(all_vals) * 1.03
    max_x = max(evals)

    def sx(x):
        return pad_l + (x / max_x) * plot_w

    def sy(y):
        return pad_t + plot_h - ((y - min_y) / (max_y - min_y)) * plot_h

    colors = ["#2b2d42", "#1d6996", "#b5651d", "#2a9d8f"]
    lines_svg = []
    legend_svg = []
    c_idx = 0

    for idx, (col_name, vals) in enumerate(series.items()):
        is_rand = (col_name == "Random")
        color = "#7f8c8d" if is_rand else colors[c_idx % len(colors)]
        if not is_rand:
            c_idx += 1
        dash = ' stroke-dasharray="6,4"' if is_rand else ""

        pts = []
        for i in range(len(evals)):
            x1 = sx(evals[i])
            y1 = sy(vals[i])
            pts.append(f"{x1:.1f},{y1:.1f}")
            if i + 1 < len(evals):
                x2 = sx(evals[i + 1])
                pts.append(f"{x2:.1f},{y1:.1f}")

        lines_svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="2"{dash} points="{" ".join(pts)}" />'
        )
        lx = pad_l + idx * 210
        legend_svg.append(
            f'<rect x="{lx}" y="52" width="14" height="14" fill="{color}" />'
            f'<text x="{lx + 20}" y="63" font-size="12" font-family="sans-serif">{format_legend_name(col_name)} ({vals[-1]:.2f})</text>'
        )

    svg_content = f"""<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
  <rect width="100%" height="100%" fill="white" />
  <text x="{w/2}" y="24" text-anchor="middle" font-size="15" font-weight="bold" font-family="sans-serif">
    評估次數對目前最佳值｜問題：{cfg['problem_label']}｜種子：{cfg['seed_label']}
  </text>
  <text x="{w/2}" y="42" text-anchor="middle" font-size="11" fill="#555" font-family="sans-serif">
    設定：{cfg['setting_label']}
  </text>
  {"".join(legend_svg)}
  <line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.5" />
  <line x1="{pad_l}" y1="{pad_t+plot_h}" x2="{pad_l+plot_w}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.5" />
  {"".join(lines_svg)}
  <text x="{pad_l + plot_w/2}" y="{h - 18}" text-anchor="middle" font-size="13" font-family="sans-serif">完整候選解評估次數 (Complete candidate evaluations)</text>
  <text x="22" y="{pad_t + plot_h/2}" text-anchor="middle" font-size="13" font-family="sans-serif" transform="rotate(-90, 22, {pad_t + plot_h/2})">目前最佳值 (Best value so far)</text>
</svg>"""

    with open(cfg["output_svg"], "w", encoding="utf-8") as f:
        f.write(svg_content)
    print(f"[繪圖完成] 未偵測到 matplotlib，已自動產出向量圖：{cfg['output_svg']}（可用瀏覽器開啟或貼入簡報）")


def main():
    evals, series = load_convergence_data(PLOT_CONFIG["input_csv"])
    try:
        plot_with_matplotlib(evals, series, PLOT_CONFIG)
    except ImportError:
        plot_fallback_svg(evals, series, PLOT_CONFIG)


if __name__ == "__main__":
    main()
