#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
精確解查核程式（Held-Karp 動態規劃）
------------------------------------------------------------
用途：
  對 10、15、20 城市求出「已證明的全域最短巡迴長度」，
  用來檢查 ACO 找到的「目前最佳解」是否真的是全域最佳（專題要求需區分兩者）。

執行方式（請在專案根目錄）：
  python code/exact_check.py testdata.csv

說明：
  - 與主程式相同：取 CSV 前 N 個城市、起點為第 1 個城市（程式索引 0）、
    以二維歐幾里得距離計算、最後返回起點。
  - Held-Karp 時間複雜度約 O(n^2 * 2^n)，20 城市約需數十秒至數分鐘（需 numpy）。
  - 本程式只用於「查核答案」，不屬於 ACO 或隨機方法的 2000 次評估預算。
  - 結果輸出至 result/exact_check.csv。
"""

import csv
import math
import os
import sys
import time

import numpy as np

SIZES = [10, 15, 20]
OUTPUT_DIR = "result"


def load_coords(path):
    names, coords = [], []
    with open(path, encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            row = {k.strip(): v.strip() for k, v in row.items()}
            if not row.get("地點"):
                continue
            names.append(row["地點"])
            coords.append((float(row["x"]), float(row["y"])))
    return names, coords


def dist_matrix(coords):
    n = len(coords)
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            d[i, j] = math.hypot(coords[i][0] - coords[j][0], coords[i][1] - coords[j][1])
    return d


def held_karp(d):
    """回傳 (最短巡迴長度, 最佳路線索引list)；起點固定為索引 0。"""
    n = d.shape[0]
    m = n - 1                      # 除起點外的城市數（對應索引 1..n-1）
    full = (1 << m) - 1
    inf = float("inf")
    dp = np.full((1 << m, m), inf)
    parent = np.full((1 << m, m), -1, dtype=np.int8)
    inner = d[1:, 1:]              # 非起點城市之間的距離
    bits = 1 << np.arange(m)
    idx = np.arange(m)

    for j in range(m):
        dp[1 << j, j] = d[0, j + 1]

    for mask in range(1, 1 << m):
        cur = dp[mask]
        if not np.isfinite(cur).any():
            continue
        cand = cur[:, None] + inner            # cand[j, k]：從 j 走到 k
        best_j = cand.argmin(axis=0)
        best_v = cand[best_j, idx]
        free = (bits & mask) == 0              # 尚未拜訪的 k
        if not free.any():
            continue
        ks = idx[free]
        tgt = mask | bits[free]
        better = best_v[free] < dp[tgt, ks]
        dp[tgt[better], ks[better]] = best_v[free][better]
        parent[tgt[better], ks[better]] = best_j[free][better]

    total = dp[full] + d[1:, 0]
    last = int(total.argmin())
    best = float(total[last])

    # 還原路線
    route = []
    mask = full
    k = last
    while k != -1:
        route.append(k + 1)
        pk = int(parent[mask, k])
        mask ^= 1 << k
        k = pk
    route.reverse()
    return best, [0] + route + [0]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "testdata.csv"
    names, coords = load_coords(path)
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    rows = []
    for size in SIZES:
        d = dist_matrix(coords[:size])
        t0 = time.perf_counter()
        best, route = held_karp(d)
        sec = time.perf_counter() - t0
        route_names = " -> ".join(names[i] for i in route)
        print(f"[{size}城市] 全域最短長度 = {best:.6f}（耗時 {sec:.1f}s）")
        print(f"          路線：{route_names}")
        rows.append({
            "問題": f"{size}城市",
            "全域最短長度": round(best, 6),
            "最佳路線名稱": route_names,
            "計算秒數": round(sec, 1),
        })

    out = os.path.join(OUTPUT_DIR, "exact_check.csv")
    with open(out, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"已輸出：{out}")


if __name__ == "__main__":
    main()
