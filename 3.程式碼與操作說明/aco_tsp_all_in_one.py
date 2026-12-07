#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ACO 螞蟻演算法 TSP 期末專題「一站式」自動化實驗與繪圖程式
------------------------------------------------------------
功能特色：
1. 啟動後提示輸入城市座標 CSV 檔路徑（支援直接拖曳檔案進終端機，或按 Enter 自動偵測同資料夾 CSV）。
2. 內建三角形小測資驗證（A(0,0), B(3,0), C(3,4) -> 12.0）與路徑合法性檢查。
3. 自動計算並匯出任兩點二維歐幾里得距離矩陣（result/distance_matrix.csv）。
4. 嚴格對齊計算預算（預設 100 輪 x 20 隻螞蟻 = 2000 次完整候選解評估），執行過程即時回報進度。
5. 實驗完成後自動在 result/ 資料夾（若不存在則自動建立）產出全部 4 份 CSV 報告檔 + 1 張收斂曲線圖：
   - result/distance_matrix.csv   （任兩點二維歐幾里得距離矩陣表）
   - result/summary_results.csv   （第五節：12 列彙整統計表）
   - result/raw_runs.csv          （第七節：120 次完整執行原始紀錄、最佳路徑與最佳路徑距離）
   - result/convergence_rep.csv   （第六節：代表執行之收斂曲線數據）
   - result/convergence_chart.png （第六節：自動繪製之「評估次數對目前最佳值」圖表，無 matplotlib 時自動產出 .svg）
"""

import csv
import glob
import math
import os
import random
import statistics
import sys
import time

# =====================================================================
# 【參數設定區】所有實驗條件皆可在此自由調整
# =====================================================================
CONFIG = {
    # 問題規模（取 CSV 前 N 個城市，起點固定為索引 0）
    "problem_sizes": [10, 15, 20],

    # 要比較的揮發率 rho 設定清單
    "rho_list": [0.1, 0.3, 0.5],

    # ACO 固定超參數
    "num_ants": 20,          # 每輪螞蟻數量
    "max_rounds": 100,       # 執行輪數（20 * 100 = 2000 次完整評估）
    "alpha": 1.0,            # 費洛蒙重要程度次方
    "beta": 2.0,             # 啟發式資訊（距離倒數）重要程度次方
    "init_pheromone": 1.0,   # 初始費洛蒙濃度
    "q_deposit": 100.0,      # 費洛蒙釋放常數（Q / 路線長度）

    # 重複實驗與亂數種子設定
    "seeds": list(range(1, 11)),  # 種子 1 至 10（共 10 次獨立重複實驗）

    # 實驗前指定的「代表圖」設定（第六節收斂曲線用）
    "rep_problem_size": 20,  # 指定觀察的問題規模
    "rep_seed": 1,           # 指定觀察的隨機種子（第 1 次執行）

    # 即時回報頻率（每完成幾輪印出一次進度，設為 0 則僅在每次實驗結束時回報）
    "report_every_rounds": 25,

    # 輸出資料夾（若不存在會自動建立）與圖表檔名
    "output_dir": "result",
    "output_png": "convergence_chart.png",
    "output_svg": "convergence_chart.svg",
}


# =====================================================================
# 1. 路徑輸入、資料讀取與查證模組
# =====================================================================
def resolve_csv_path():
    """取得使用者輸入的 CSV 路徑（支援命令列參數、互動輸入拖曳路徑、或自動偵測）"""
    excluded = {
        "distance_matrix.csv",
        "summary_results.csv",
        "raw_runs.csv",
        "convergence_rep.csv",
        "exact_check.csv",
    }
    auto_candidates = [
        f for f in sorted(glob.glob("*.csv"))
        if os.path.basename(f) not in excluded
    ]

    if len(sys.argv) > 1:
        raw_path = sys.argv[1]
    else:
        hint = f"（直接按 Enter 可自動載入：{auto_candidates[0]}）" if auto_candidates else ""
        print(f"請輸入城市座標 CSV 檔路徑，或直接將檔案拖曳至此視窗後按 Enter{hint}：")
        raw_path = input("> ").strip()

    # 去除拖曳檔案至終端機時常附帶的單引號或雙引號
    cleaned_path = raw_path.strip().strip('"').strip("'")

    if not cleaned_path:
        if auto_candidates:
            return auto_candidates[0]
        raise FileNotFoundError("未輸入路徑，且目前資料夾中找不到任何城市座標 CSV 檔！")

    if not os.path.exists(cleaned_path):
        raise FileNotFoundError(f"找不到指定的檔案路徑：{cleaned_path}")

    return cleaned_path


def load_cities(filepath):
    """讀取格式為 '地點,x,y' 的 CSV 檔"""
    names = []
    coords = []
    with open(filepath, mode="r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or not {"地點", "x", "y"}.issubset(set(k.strip() for k in reader.fieldnames)):
            raise ValueError(f"CSV 欄位格式錯誤，偵測到的欄位為：{reader.fieldnames}，應包含「地點,x,y」")
        for row in reader:
            clean_row = {k.strip(): v.strip() for k, v in row.items()}
            if not clean_row.get("地點"):
                continue
            names.append(clean_row["地點"])
            coords.append((float(clean_row["x"]), float(clean_row["y"])))
    return names, coords


def build_distance_matrix(coords):
    """建立 N x N 對稱二維歐幾里得距離矩陣"""
    n = len(coords)
    dist = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            d = math.hypot(coords[i][0] - coords[j][0], coords[i][1] - coords[j][1])
            dist[i][j] = d
            dist[j][i] = d
    return dist


def export_distance_matrix_csv(filepath, names, dist_matrix):
    """匯出任兩點二維歐幾里得距離矩陣 CSV 檔"""
    with open(filepath, mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["地點"] + names)
        for i, name in enumerate(names):
            row = [name] + [round(dist_matrix[i][j], 6) for j in range(len(names))]
            writer.writerow(row)


def is_valid_tour(tour, num_cities):
    """驗證候選解合法性：固定從 0 出發、包含所有城市各一次、無重複無遺漏"""
    if len(tour) != num_cities:
        return False
    if tour[0] != 0:
        return False
    return set(tour) == set(range(num_cities))


def calc_tour_length(tour, dist_matrix):
    """計算完整巡迴總長度（含最後返回起點 0 的距離）"""
    total = 0.0
    n = len(tour)
    for i in range(n):
        u = tour[i]
        v = tour[(i + 1) % n]
        total += dist_matrix[u][v]
    return total


def get_tour_segment_distances(tour, dist_matrix):
    """取得完整巡迴中每一段相鄰城市的距離清單"""
    n = len(tour)
    return [round(dist_matrix[tour[i]][tour[(i + 1) % n]], 4) for i in range(n)]


def verify_sanity():
    """執行三角形小測資驗證（A(0,0), B(3,0), C(3,4) 應為 12.0）"""
    tri_coords = [(0.0, 0.0), (3.0, 0.0), (3.0, 4.0)]
    tri_dist = build_distance_matrix(tri_coords)
    tri_tour = [0, 1, 2]
    assert is_valid_tour(tri_tour, 3), "三角形測資合法性檢查失敗"
    length = calc_tour_length(tri_tour, tri_dist)
    assert math.isclose(length, 12.0, rel_tol=1e-9), f"三角形測資距離錯誤：{length} != 12.0"
    print("[查證通過] 三角形小測資 A(0,0)->B(3,0)->C(3,4)->A 總長 = 12.0000")


# =====================================================================
# 2. 演算法核心：ACO 螞蟻演算法 & 隨機方法
# =====================================================================
def run_aco(dist_matrix, rho, seed, cfg, label=""):
    """執行單次 ACO 實驗並回傳最佳解與收斂歷程"""
    rng = random.Random(seed)
    n = len(dist_matrix)
    num_ants = cfg["num_ants"]
    max_rounds = cfg["max_rounds"]
    alpha = cfg["alpha"]
    beta = cfg["beta"]
    q_deposit = cfg["q_deposit"]
    report_step = cfg["report_every_rounds"]

    pheromone = [[cfg["init_pheromone"]] * n for _ in range(n)]
    heuristic = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i != j and dist_matrix[i][j] > 0:
                heuristic[i][j] = (1.0 / dist_matrix[i][j]) ** beta

    best_tour = None
    best_length = float("inf")
    eval_count = 0
    feasible = True
    history_best = []

    start_time = time.perf_counter()

    for r in range(1, max_rounds + 1):
        round_tours = []
        round_lengths = []

        for _ in range(num_ants):
            current = 0
            tour = [0]
            unvisited = list(range(1, n))

            while unvisited:
                weights = []
                total_w = 0.0
                for nxt in unvisited:
                    tau = pheromone[current][nxt] ** alpha if alpha != 1.0 else pheromone[current][nxt]
                    w = tau * heuristic[current][nxt]
                    weights.append(w)
                    total_w += w

                if total_w <= 0.0:
                    chosen_idx = rng.randrange(len(unvisited))
                else:
                    pick = rng.uniform(0.0, total_w)
                    acc = 0.0
                    chosen_idx = len(unvisited) - 1
                    for idx, w in enumerate(weights):
                        acc += w
                        if acc >= pick:
                            chosen_idx = idx
                            break

                nxt_city = unvisited.pop(chosen_idx)
                tour.append(nxt_city)
                current = nxt_city

            valid = is_valid_tour(tour, n)
            if not valid:
                feasible = False
            length = calc_tour_length(tour, dist_matrix)
            eval_count += 1

            # 無效解仍計入評估次數，但不得成為「目前最佳解」
            if valid and length < best_length:
                best_length = length
                best_tour = tour[:]

            history_best.append(best_length)
            round_tours.append(tour)
            round_lengths.append(length)

        evap_factor = 1.0 - rho
        for i in range(n):
            for j in range(n):
                pheromone[i][j] *= evap_factor

        for tour, length in zip(round_tours, round_lengths):
            deposit = q_deposit / length
            for idx in range(n):
                u = tour[idx]
                v = tour[(idx + 1) % n]
                pheromone[u][v] += deposit
                pheromone[v][u] += deposit

        if report_step > 0 and (r % report_step == 0):
            print(f"    -> {label} | 進度: {r:3d}/{max_rounds} 輪 (評估 {eval_count:4d} 次) | 目前最佳: {best_length:.4f}")

    elapsed = time.perf_counter() - start_time
    return {
        "best_length": best_length,
        "best_tour": best_tour,
        "eval_count": eval_count,
        "elapsed": elapsed,
        "feasible": feasible,
        "history_best": history_best,
    }


def run_random_search(dist_matrix, seed, cfg, label=""):
    """執行單次隨機方法對照組（與 ACO 相同評估預算）"""
    rng = random.Random(seed)
    n = len(dist_matrix)
    total_budget = cfg["num_ants"] * cfg["max_rounds"]
    report_eval_step = cfg["report_every_rounds"] * cfg["num_ants"]

    best_tour = None
    best_length = float("inf")
    eval_count = 0
    feasible = True
    history_best = []

    base_others = list(range(1, n))
    start_time = time.perf_counter()

    for step in range(1, total_budget + 1):
        others = base_others[:]
        rng.shuffle(others)
        tour = [0] + others

        valid = is_valid_tour(tour, n)
        if not valid:
            feasible = False
        length = calc_tour_length(tour, dist_matrix)
        eval_count += 1

        # 無效解仍計入評估次數，但不得成為「目前最佳解」
        if valid and length < best_length:
            best_length = length
            best_tour = tour[:]

        history_best.append(best_length)

        if report_eval_step > 0 and (step % report_eval_step == 0):
            print(f"    -> {label} | 進度: 評估 {step:4d}/{total_budget} 次 | 目前最佳: {best_length:.4f}")

    elapsed = time.perf_counter() - start_time
    return {
        "best_length": best_length,
        "best_tour": best_tour,
        "eval_count": eval_count,
        "elapsed": elapsed,
        "feasible": feasible,
        "history_best": history_best,
    }


# =====================================================================
# 3. 收斂曲線自動繪圖模組（內建於主程式，實驗結束直接產圖）
# =====================================================================
def format_legend_name(col_name):
    if col_name.startswith("ACO_"):
        return f"ACO ({col_name.replace('ACO_', '')})"
    if col_name == "Random":
        return "隨機方法 (Random)"
    return col_name


def generate_convergence_chart(evals, series, cfg):
    """根據實驗設定自動生成標示『問題、設定、種子』的收斂曲線圖"""
    os.makedirs(cfg["output_dir"], exist_ok=True)
    budget = cfg["num_ants"] * cfg["max_rounds"]
    seed_idx = cfg["seeds"].index(cfg["rep_seed"]) + 1 if cfg["rep_seed"] in cfg["seeds"] else cfg["rep_seed"]

    problem_label = f"{cfg['rep_problem_size']} 城市 (problem {cfg['rep_problem_size']})"
    seed_label = f"seed = {cfg['rep_seed']} (第 {seed_idx} 次執行)"
    setting_label = (
        f"ACO (alpha={cfg['alpha']}, beta={cfg['beta']}, "
        f"{cfg['num_ants']}蟻×{cfg['max_rounds']}輪={budget}次評估) vs 隨機方法"
    )

    try:
        import matplotlib.pyplot as plt

        plt.rcParams["font.sans-serif"] = [
            "Microsoft JhengHei", "PingFang TC", "Noto Sans CJK TC",
            "Heiti TC", "SimHei", "Arial Unicode MS", "DejaVu Sans"
        ]
        plt.rcParams["axes.unicode_minus"] = False

        fig, ax = plt.subplots(figsize=(10, 5.2), dpi=200)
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

        main_title = f"評估次數對目前最佳值收斂曲線 | 問題：{problem_label} | 種子：{seed_label}"
        sub_title = f"設定：{setting_label}"
        fig.suptitle(main_title, fontsize=12.5, fontweight="bold", y=0.97)
        ax.set_title(sub_title, fontsize=9.8, color="#444444", pad=10)

        ax.set_xlabel("完整候選解評估次數 (Complete candidate evaluations)", fontsize=11, labelpad=8)
        ax.set_ylabel("目前最佳值 (Best value so far，越小越好)", fontsize=11, labelpad=8)
        ax.set_xlim(0, max(evals))
        ax.grid(True, linestyle=":", alpha=0.5, color="#cccccc")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=9.5)

        plt.tight_layout(rect=[0, 0, 1, 0.93])
        out_png = os.path.join(cfg["output_dir"], cfg["output_png"])
        plt.savefig(out_png, dpi=200)
        plt.close(fig)
        return out_png

    except ImportError:
        # 若環境未安裝 matplotlib，自動改用內建標準庫輸出 SVG 向量圖
        w, h = 960, 500
        pad_l, pad_r, pad_t, pad_b = 80, 40, 85, 65
        plot_w = w - pad_l - pad_r
        plot_h = h - pad_t - pad_b

        all_vals = [v for vals in series.values() for v in vals]
        min_y, max_y = min(all_vals) * 0.95, max(all_vals) * 1.03
        if math.isclose(min_y, max_y):
            max_y = min_y + 1.0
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
    評估次數對目前最佳值 | 問題：{problem_label} | 種子：{seed_label}
  </text>
  <text x="{w/2}" y="42" text-anchor="middle" font-size="11" fill="#555" font-family="sans-serif">
    設定：{setting_label}
  </text>
  {"".join(legend_svg)}
  <line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.5" />
  <line x1="{pad_l}" y1="{pad_t+plot_h}" x2="{pad_l+plot_w}" y2="{pad_t+plot_h}" stroke="#333" stroke-width="1.5" />
  {"".join(lines_svg)}
  <text x="{pad_l + plot_w/2}" y="{h - 18}" text-anchor="middle" font-size="13" font-family="sans-serif">完整候選解評估次數 (Complete candidate evaluations)</text>
  <text x="22" y="{pad_t + plot_h/2}" text-anchor="middle" font-size="13" font-family="sans-serif" transform="rotate(-90, 22, {pad_t + plot_h/2})">目前最佳值 (Best value so far)</text>
</svg>"""

        out_svg = os.path.join(cfg["output_dir"], cfg["output_svg"])
        with open(out_svg, "w", encoding="utf-8") as f:
            f.write(svg_content)
        return out_svg


# =====================================================================
# 4. 實驗主控台與報告匯出
# =====================================================================
def main():
    print("=" * 72)
    print("  ACO 螞蟻演算法 TSP 專題「一站式」自動化實驗與繪圖系統")
    print("=" * 72)

    # 步驟 1：取得輸入 CSV 路徑並載入資料
    csv_path = resolve_csv_path()
    verify_sanity()
    city_names, all_coords = load_cities(csv_path)
    print(f"[載入檔案] 成功讀取「{csv_path}」，共 {len(all_coords)} 個城市，起點為「{city_names[0]}」")

    max_req_size = max(CONFIG["problem_sizes"])
    if len(all_coords) < max_req_size:
        raise ValueError(f"CSV 僅有 {len(all_coords)} 個城市，不足實驗設定的最大規模 {max_req_size}！")

    # 步驟 2：建立輸出資料夾 result/（若不存在則自動建立）並匯出 distance_matrix.csv
    out_dir = CONFIG["output_dir"]
    os.makedirs(out_dir, exist_ok=True)
    full_dist_matrix = build_distance_matrix(all_coords)
    dist_csv_path = os.path.join(out_dir, "distance_matrix.csv")
    export_distance_matrix_csv(dist_csv_path, city_names, full_dist_matrix)
    print(f"[距離矩陣] 已計算並匯出任兩點二維歐幾里得距離矩陣至「{dist_csv_path}」")

    # 步驟 3：執行實驗
    methods = [("ACO", rho) for rho in CONFIG["rho_list"]] + [("Random", None)]
    total_runs = len(CONFIG["problem_sizes"]) * len(methods) * len(CONFIG["seeds"])
    budget = CONFIG["num_ants"] * CONFIG["max_rounds"]
    print(f"[實驗規模] 問題規模={CONFIG['problem_sizes']} | 參數={CONFIG['rho_list']}+Random | 每組重複={len(CONFIG['seeds'])}次 | 總計={total_runs}次執行 (每次 {budget} 評估)")
    print("-" * 72)

    raw_records = []
    summary_records = []
    rep_histories = {}
    run_counter = 0

    for size in CONFIG["problem_sizes"]:
        sub_names = city_names[:size]
        dist_matrix = [row[:size] for row in full_dist_matrix[:size]]
        print(f"\n>>> 開始執行【{size} 城市】實驗組（起點：{sub_names[0]}）")

        for method_name, rho in methods:
            param_str = f"rho={rho}" if method_name == "ACO" else "隨機方法"
            run_bests = []
            run_times = []
            feasible_count = 0

            for idx, seed in enumerate(CONFIG["seeds"], start=1):
                run_counter += 1
                tag = f"[{run_counter:3d}/{total_runs}] {size}城市 | {param_str} | 第{idx}次(seed={seed})"

                if method_name == "ACO":
                    res = run_aco(dist_matrix, rho, seed, CONFIG, label=tag)
                else:
                    res = run_random_search(dist_matrix, seed, CONFIG, label=tag)

                if res["best_tour"] is not None:      # 只有找到合法最佳解的執行才納入統計
                    run_bests.append(res["best_length"])
                run_times.append(res["elapsed"])
                if res["feasible"]:
                    feasible_count += 1

                if res["best_tour"] is not None:
                    route_names = " -> ".join(sub_names[i] for i in res["best_tour"]) + f" -> {sub_names[0]}"
                    best_path_dist = round(res["best_length"], 6)
                    seg_dists = get_tour_segment_distances(res["best_tour"], dist_matrix)
                    seg_dists_str = " + ".join(f"{d:.2f}" for d in seg_dists)
                else:
                    route_names = "無合法解"
                    best_path_dist = "無合法解"
                    seg_dists_str = "無合法解"

                raw_records.append({
                    "問題規模": f"{size}城市",
                    "方法": method_name,
                    "參數": param_str,
                    "執行編號": idx,
                    "隨機種子": seed,
                    "最佳值": round(res["best_length"], 6),
                    "實際評估次數": res["eval_count"],
                    "執行時間_秒": round(res["elapsed"], 4),
                    "可行性": "合法" if res["feasible"] else "不合法",
                    "最佳路徑索引": str(res["best_tour"] + [0]) if res["best_tour"] is not None else "無合法解",
                    "最佳路徑名稱": route_names,
                    "最佳路徑距離": best_path_dist,
                    "最佳路徑各段距離": seg_dists_str,
                })

                if size == CONFIG["rep_problem_size"] and seed == CONFIG["rep_seed"]:
                    col_key = f"ACO_rho={rho}" if method_name == "ACO" else "Random"
                    rep_histories[col_key] = res["history_best"]

                print(f"  ✓ 完成 {tag} => 最佳長度: {res['best_length']:.4f} (耗時 {res['elapsed']:.3f}s, 評估 {res['eval_count']} 次)")

            if run_bests:
                best_overall = min(run_bests)
                mean_val = statistics.mean(run_bests)
                stdev_val = statistics.stdev(run_bests) if len(run_bests) > 1 else 0.0
            else:  # 該條件完全沒有合法結果
                best_overall = mean_val = stdev_val = float("nan")
            mean_time = statistics.mean(run_times)

            summary_records.append({
                "問題": f"{size}城市",
                "方法與參數": param_str,
                "最佳值": round(best_overall, 2),
                "平均值": round(mean_val, 2),
                "標準差": round(stdev_val, 2),
                "可行次數": f"{feasible_count}/{len(CONFIG['seeds'])}",
                "平均耗時_秒": round(mean_time, 4),
                "原始最佳值": best_overall,
                "原始平均值": mean_val,
                "原始標準差": stdev_val,
            })

            print(f"  ★ 【{size}城市 | {param_str}】10次統計 => 最佳: {best_overall:.2f} | 平均: {mean_val:.2f} | 標準差: {stdev_val:.2f} | 可行: {feasible_count}/{len(CONFIG['seeds'])}")

    # 步驟 4：匯出統計與原始紀錄 CSV 至 result/
    summary_csv_path = os.path.join(out_dir, "summary_results.csv")
    with open(summary_csv_path, mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_records[0].keys()))
        writer.writeheader()
        writer.writerows(summary_records)

    raw_csv_path = os.path.join(out_dir, "raw_runs.csv")
    with open(raw_csv_path, mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(raw_records[0].keys()))
        writer.writeheader()
        writer.writerows(raw_records)

    chart_file = None
    conv_csv_path = os.path.join(out_dir, "convergence_rep.csv")
    if rep_histories:
        cols = ["評估次數"] + list(rep_histories.keys())
        with open(conv_csv_path, mode="w", encoding="utf-8-sig", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(cols)
            for step_idx in range(budget):
                row = [step_idx + 1] + [round(rep_histories[k][step_idx], 6) for k in rep_histories]
                writer.writerow(row)

        # 步驟 5：直接呼叫繪圖模組產出收斂曲線圖至 result/
        evals = list(range(1, budget + 1))
        chart_file = generate_convergence_chart(evals, rep_histories, CONFIG)

    print("\n" + "=" * 72)
    print("  所有實驗與繪圖執行完畢！結果彙整表預覽：")
    print("=" * 72)
    print(f"{'問題':<8} | {'方法與參數':<12} | {'最佳值':>10} | {'平均值':>10} | {'標準差':>10} | {'可行次數':>8}")
    print("-" * 72)
    for row in summary_records:
        print(f"{row['問題']:<8} | {row['方法與參數']:<12} | {row['最佳值']:>10.2f} | {row['平均值']:>10.2f} | {row['標準差']:>10.2f} | {row['可行次數']:>8}")
    print("=" * 72)
    print(f"已自動建立「{out_dir}/」資料夾並生成以下報告專用檔案：")
    print(f"  1. {dist_csv_path:<28} -> 任兩點二維歐幾里得距離矩陣表")
    print(f"  2. {summary_csv_path:<28} -> 第五節統計彙整表")
    print(f"  3. {raw_csv_path:<28} -> 第七節 {total_runs} 次原始執行紀錄、最佳路徑與距離")
    print(f"  4. {conv_csv_path:<28} -> 第六節代表執行（收斂曲線）數據")
    if chart_file:
        print(f"  5. {chart_file:<28} -> 第六節「評估次數對目前最佳值」收斂曲線圖")


if __name__ == "__main__":
    main()
