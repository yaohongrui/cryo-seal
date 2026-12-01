"""L1 求解驱动:转速 continuation,每级保存并记录性能指标到 results_L1.csv。

用法:
  python run_solve_L1.py --model zhang2023_L1_sector_v5.mph
  python run_solve_L1.py --model xxx.mph --rpm 8000          # 只算 8000
  python run_solve_L1.py --model xxx.mph --rpm 0.1,2000,5000,8000

对每级:求解 → 保存 → 调 l1_metrics.compute() → 追加一行 CSV(可断点续跑,
CSV 已存在的 (model, rpm) 行会被跳过,除非加 --force)。
"""

import argparse
import csv
import os
import time

import mph

import l1_metrics

D = r"D:\comsol\干气密封\复现_张国渊2023"
CSV = D + r"\results_L1.csv"
LOG = D + r"\solve_L1_log.txt"
BUILD_LOG = D + r"\build_log.csv"

COLS = ["model", "film_um", "hmax_mm", "rpm", "elems", "pmin_MPa", "pmax_MPa",
        "F_gauge_N", "F_abs_N", "Q1_g_s", "Q2_g_s", "Q_g_s",
        "mass_balance_rel", "solve_s", "ok"]


def free_mem_gb():
    import ctypes

    class M(ctypes.Structure):
        _fields_ = [("l", ctypes.c_ulong), ("load", ctypes.c_ulong),
                    ("tot", ctypes.c_ulonglong), ("avail", ctypes.c_ulonglong),
                    ("tp", ctypes.c_ulonglong), ("ap", ctypes.c_ulonglong),
                    ("tv", ctypes.c_ulonglong), ("av", ctypes.c_ulonglong),
                    ("ae", ctypes.c_ulonglong)]
    s = M()
    s.l = ctypes.sizeof(s)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
    return s.avail / 2 ** 30


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def build_info(model_path):
    """从 build_log.csv 查 film/hmax/elems。"""
    if os.path.exists(BUILD_LOG):
        for r in csv.DictReader(open(BUILD_LOG, encoding="utf-8")):
            if os.path.abspath(r.get("model", "")) == os.path.abspath(model_path):
                return float(r["film_um"]), float(r["hmax_mm"]), int(r["elems"])
    return "", "", ""


def existing_keys():
    if not os.path.exists(CSV):
        return set()
    # 只把 ok=1 的行当作已完成(失败行下次会重算)
    return {(r["model"], r["rpm"]) for r in csv.DictReader(open(CSV, encoding="utf-8"))
            if r.get("ok") == "1"}


def append_row(row):
    new = not os.path.exists(CSV)
    with open(CSV, "a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=COLS)
        if new:
            w.writeheader()
        w.writerow(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=D + r"\zhang2023_L1_sector_v5.mph")
    ap.add_argument("--rpm", default="0.1,2000,5000,8000")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--maxiter", type=int, default=0,
                    help=">0 时显式建求解序列并把牛顿最大迭代次数调高(难收敛转速用)")
    args = ap.parse_args()

    model_path = args.model if os.path.isabs(args.model) else D + "\\" + args.model
    rpms = [s.strip() for s in args.rpm.split(",") if s.strip()]
    film, hmax, elems_build = build_info(model_path)
    done = set() if args.force else existing_keys()
    todo = [r for r in rpms if (os.path.basename(model_path), r) not in done]
    if not todo:
        log(f"all levels already in CSV, nothing to do: {rpms}")
        return

    if free_mem_gb() < 4.0:
        log(f"ABORT: free mem {free_mem_gb():.1f} GB < 4 GB")
        return
    log(f"model={model_path} rpm={todo} free={free_mem_gb():.1f} GB film={film} hmax={hmax}")

    c = mph.start(cores=2)
    m = c.load(model_path)
    j = m.java
    for t in list(j.sol().tags()):
        j.sol().remove(t)
    for t in list(j.study().tags()):
        j.study().remove(t)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    if args.maxiter > 0:
        j.sol().create("sol1").createAutoSequence("std1")
        # 逐层试探常见节点:全耦合 fc1 / 分离 se1(二者都带 maxiter)
        for soltag in j.sol().tags():
            sol = j.sol(soltag)
            for st in list(sol.feature().tags()):
                for leaf in ("fc1", "se1"):
                    try:
                        f = sol.feature(st).feature(leaf)
                        cur = f.getInt("maxiter")
                        f.set("maxiter", args.maxiter)
                        log(f"  {soltag}/{st}/{leaf} maxiter {cur} -> {args.maxiter}")
                    except Exception:
                        pass
    log("study ready")

    faces = model_path.rsplit(".", 1)[0] + "_faces.csv"
    if not os.path.exists(faces):
        raise SystemExit(f"face table missing: {faces}")
    groups = l1_metrics.load_groups(faces)

    for rpm in todo:
        t0 = time.time()
        j.param().set("omega_rpm", rpm)
        log(f"=== level omega_rpm={rpm} begin ===")
        row = dict.fromkeys(COLS, "")
        row.update(model=os.path.basename(model_path), film_um=film, hmax_mm=hmax,
                   rpm=rpm, elems=elems_build)
        try:
            std.run()
            dt = time.time() - t0
            met = l1_metrics.compute(j, m, groups)
            p = m.evaluate("p", "Pa")
            row.update(pmin_MPa=float(min(p)) / 1e6, pmax_MPa=float(max(p)) / 1e6,
                       F_gauge_N=met["F_gauge_N"], F_abs_N=met["F_abs_N"],
                       Q1_g_s=met["Q1_g_s"], Q2_g_s=met["Q2_g_s"], Q_g_s=met["Q_g_s"],
                       mass_balance_rel=met["mass_balance_rel"],
                       solve_s=round(dt, 1), ok=1)
            m.save()
            append_row(row)
            log(f"=== level {rpm} OK {dt:.0f}s | p[{row['pmin_MPa']:.3f},"
                f"{row['pmax_MPa']:.3f}] MPa F_abs={met['F_abs_N']:.0f}N "
                f"Q1={met['Q1_g_s']:.2f} Q2={met['Q2_g_s']:.2f} g/s "
                f"mass_err={met['mass_balance_rel']*100:.2f}% ===")
            log(f"    Q1: +face={met['Q1_plus_kg_s']:.3e} -face={met['Q1_minus_kg_s']:.3e} "
                f"pair_sum={met['Q1_pair_sum_kg_s']:.3e} kg/s")
        except Exception as e:
            row.update(solve_s=round(time.time() - t0, 1), ok=0)
            append_row(row)
            m.save()
            log(f"=== level {rpm} FAIL: {str(e).replace(chr(10), ' ')[:300]} ===")
            log("saved after failure; stopping continuation")
            break
    c.clear()
    log(f"DONE {os.path.basename(model_path)} {todo}")


if __name__ == "__main__":
    main()
