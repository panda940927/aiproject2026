#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ACO 螞蟻演算法 TSP 期末專題自動化實驗程式
------------------------------------------------------------
功能特色：
1. 自動偵測同資料夾下的城市座標 CSV 檔（格式：地點,x,y），放入即執行。
2. 內建三角形小測資驗證（A(0,0), B(3,0), C(3,4) -> 12.0）與路徑合法性檢查。
3. 嚴格對齊計算預算（預設 100 輪 x 20 隻螞蟻 = 2000 次完整候選解評估）。
4. 執行過程即時回報進度、目前最佳解、耗時與統計摘要。
5. 自動匯出四份報告用數據檔：
   - distance_matrix.csv（任兩點二維歐幾里得距離矩陣表）
   - summary_results.csv（第五節：12 列彙整統計表，含最佳值、平均、樣本標準差、可行次數）
   - raw_runs.csv（第七節：120 次完整執行原始紀錄與最佳路徑）
   - convergence_rep.csv（第六節：代表執行之收斂曲線數據，可直接用 Excel 畫圖）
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
    # 檔案設定：設為 None 會自動抓取當前資料夾中的第一個 .csv 檔（排除程式自動產生的結果檔）
    "csv_filename": None,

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
}


# =====================================================================
# 1. 資料讀取與查證模組
# =====================================================================
def find_input_csv(configured_name=None):
    """自動尋找輸入的城市座標 CSV 檔"""
    if configured_name and os.path.exists(configured_name):
        return configured_name

    excluded = {
        "distance_matrix.csv",
        "summary_results.csv",
        "raw_runs.csv",
        "convergence_rep.csv",
    }
    csv_files = [
        f for f in sorted(glob.glob("*.csv"))
        if os.path.basename(f) not in excluded
    ]
    if not csv_files:
        raise FileNotFoundError(
            "找不到城市座標 CSV 檔！請將包含「地點,x,y」的 CSV 檔放在與本程式相同的資料夾中。"
        )
    return csv_files[0]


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

    # 初始化費洛蒙矩陣與預計算啟發式資訊 (1 / d)^beta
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
    history_best = []  # 記錄每次完整評估後的目前最佳值（共 2000 筆）

    start_time = time.perf_counter()

    for r in range(1, max_rounds + 1):
        round_tours = []
        round_lengths = []

        # 每輪派出 num_ants 隻螞蟻，皆從城市 0 出發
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

                # 依機率輪盤法抽樣下一座城市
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

            # 走完全部城市並接回城市 0，完成 1 次候選解評估
            if not is_valid_tour(tour, n):
                feasible = False
            length = calc_tour_length(tour, dist_matrix)
            eval_count += 1

            if length < best_length:
                best_length = length
                best_tour = tour[:]

            history_best.append(best_length)
            round_tours.append(tour)
            round_lengths.append(length)

        # 每輪結束後：舊費洛蒙揮發 (1 - rho)
        evap_factor = 1.0 - rho
        for i in range(n):
            for j in range(n):
                pheromone[i][j] *= evap_factor

        # 本輪每隻螞蟻在所經雙向道路增加 Q / 完整路線長度
        for tour, length in zip(round_tours, round_lengths):
            deposit = q_deposit / length
            for idx in range(n):
                u = tour[idx]
                v = tour[(idx + 1) % n]
                pheromone[u][v] += deposit
                pheromone[v][u] += deposit

        # 隨時回報進度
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

        if not is_valid_tour(tour, n):
            feasible = False
        length = calc_tour_length(tour, dist_matrix)
        eval_count += 1

        if length < best_length:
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
# 3. 實驗主控台與報告匯出
# =====================================================================
def main():
    print("=" * 68)
    print("  ACO 螞蟻演算法 TSP 專題自動化實驗系統啟動")
    print("=" * 68)

    # 步驟 1：驗證程式計算邏輯
    verify_sanity()

    # 步驟 2：自動偵測並讀取 CSV
    cli_csv = sys.argv[1] if len(sys.argv) > 1 else CONFIG["csv_filename"]
    csv_path = find_input_csv(cli_csv)
    city_names, all_coords = load_cities(csv_path)
    print(f"[載入檔案] 成功讀取「{csv_path}」，共 {len(all_coords)} 個城市，起點為「{city_names[0]}」")

    max_req_size = max(CONFIG["problem_sizes"])
    if len(all_coords) < max_req_size:
        raise ValueError(f"CSV 僅有 {len(all_coords)} 個城市，不足實驗設定的最大規模 {max_req_size}！")

    # 建立完整距離矩陣並匯出 distance_matrix.csv
    full_dist_matrix = build_distance_matrix(all_coords)
    export_distance_matrix_csv("distance_matrix.csv", city_names, full_dist_matrix)
    print(f"[距離矩陣] 已計算並匯出任兩點二維歐幾里得距離矩陣至「distance_matrix.csv」")

    # 計算總實驗次數
    methods = [("ACO", rho) for rho in CONFIG["rho_list"]] + [("Random", None)]
    total_runs = len(CONFIG["problem_sizes"]) * len(methods) * len(CONFIG["seeds"])
    budget = CONFIG["num_ants"] * CONFIG["max_rounds"]
    print(f"[實驗規模] 問題規模={CONFIG['problem_sizes']} | 參數={CONFIG['rho_list']}+Random | 每組重複={len(CONFIG['seeds'])}次 | 總計={total_runs}次執行 (每次 {budget} 評估)")
    print("-" * 68)

    raw_records = []
    summary_records = []
    rep_histories = {}  # 儲存代表執行（例如 20 城市 seed=1）的收斂曲線

    run_counter = 0

    for size in CONFIG["problem_sizes"]:
        sub_names = city_names[:size]
        # 直接從完整距離矩陣切出前 size x size 子矩陣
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

                run_bests.append(res["best_length"])
                run_times.append(res["elapsed"])
                if res["feasible"]:
                    feasible_count += 1

                # 格式化最佳路徑名稱
                route_names = " -> ".join(sub_names[i] for i in res["best_tour"]) + f" -> {sub_names[0]}"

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
                    "最佳路徑索引": str(res["best_tour"] + [0]),
                    "最佳路徑名稱": route_names,
                })

                # 若為實驗前指定的代表執行，保存其 2000 步收斂歷程
                if size == CONFIG["rep_problem_size"] and seed == CONFIG["rep_seed"]:
                    col_key = f"ACO_rho={rho}" if method_name == "ACO" else "Random"
                    rep_histories[col_key] = res["history_best"]

                print(f"  ✓ 完成 {tag} => 最佳長度: {res['best_length']:.4f} (耗時 {res['elapsed']:.3f}s, 評估 {res['eval_count']} 次)")

            # 計算該條件 10 次實驗的彙整統計（採未四捨五入原始值計算）
            best_overall = min(run_bests)
            mean_val = statistics.mean(run_bests)
            stdev_val = statistics.stdev(run_bests) if len(run_bests) > 1 else 0.0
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

    # 步驟 3：匯出結果檔案
    with open("summary_results.csv", mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_records[0].keys()))
        writer.writeheader()
        writer.writerows(summary_records)

    with open("raw_runs.csv", mode="w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(raw_records[0].keys()))
        writer.writeheader()
        writer.writerows(raw_records)

    if rep_histories:
        cols = ["評估次數"] + list(rep_histories.keys())
        with open("convergence_rep.csv", mode="w", encoding="utf-8-sig", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(cols)
            for step_idx in range(budget):
                row = [step_idx + 1] + [round(rep_histories[k][step_idx], 6) for k in rep_histories]
                writer.writerow(row)

    print("\n" + "=" * 68)
    print("  所有實驗執行完畢！結果彙整表預覽：")
    print("=" * 68)
    print(f"{'問題':<8} | {'方法與參數':<12} | {'最佳值':>10} | {'平均值':>10} | {'標準差':>10} | {'可行次數':>8}")
    print("-" * 68)
    for row in summary_records:
        print(f"{row['問題']:<8} | {row['方法與參數']:<12} | {row['最佳值']:>10.2f} | {row['平均值']:>10.2f} | {row['標準差']:>10.2f} | {row['可行次數']:>8}")
    print("=" * 68)
    print("已自動生成以下四份檔案，可直接用於專題報告與繪圖：")
    print("  1. distance_matrix.csv  -> 任兩點二維歐幾里得距離矩陣表")
    print("  2. summary_results.csv  -> 第五節統計彙整表")
    print("  3. raw_runs.csv         -> 第七節 120 次原始執行紀錄與路徑")
    print("  4. convergence_rep.csv  -> 第六節代表執行（收斂曲線）數據")


if __name__ == "__main__":
    main()
