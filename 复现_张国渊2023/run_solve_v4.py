"""L1 v4 求解:转速 continuation 0→2000→5000→8000 rpm,逐级保存。

带守护:
- 跑前检查空闲内存 >=4 GB,不足直接退出;
- 每级完成后 model.save();
- 日志实时落盘(每级一个段标记),由外部监控脚本盯空转/内存。

用法: python run_solve_v4.py [8000]   # 参数=目标转速(默认 8000)
"""

import math
import sys
import time

import jpype
import numpy as np
import mph

D = r"D:\comsol\干气密封\复现_张国渊2023"
OUT = D + r"\zhang2023_L1_sector_v4.mph"
LOG = D + r"\solve_v4_log.txt"

LEVELS = [0.0, 2000.0, 5000.0, 8000.0]
PIN, POUT = 1.0e6, 0.1e6


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(line + "\n")


def free_mem_gb():
    import ctypes
    class MEMORYSTATUSEX(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
    st = MEMORYSTATUSEX(); st.dwLength = ctypes.sizeof(st)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
    return st.ullAvailPhys / 2**30


def main():
    target = float(sys.argv[1]) if len(sys.argv) > 1 else 8000.0
    levels = [v for v in LEVELS if v <= target]
    if free_mem_gb() < 4.0:
        log(f"ABORT: free mem {free_mem_gb():.1f} GB < 4 GB")
        return
    log(f"start target={target} levels={levels} free={free_mem_gb():.1f} GB")

    c = mph.start(cores=2)
    m = c.load(OUT)
    j = m.java
    for t in list(j.sol().tags()):
        j.sol().remove(t)
    for t in list(j.study().tags()):
        j.study().remove(t)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    log("study ready")

    ok_levels = []
    for rpm in levels:
        t0 = time.time()
        j.param().set("omega_rpm", str(rpm))
        if rpm == 0.0:
            # 第一级:低速微扰避免全零场,0.1 rpm 数值上≈纯压差流
            j.param().set("omega_rpm", "0.1")
        log(f"=== level omega_rpm={j.param().get('omega_rpm')} begin ===")
        # 求解器序列:每级重建,用上一级解作初值(v1 会从当前解取)
        try:
            std.run()
            code = "OK"
        except Exception as e:
            code = "FAIL: " + str(e).replace("\n", " ")[:250]
        dt = time.time() - t0
        try:
            p = np.asarray(m.evaluate("p", "Pa"), float)
            info = f"p [{p.min():.4g},{p.max():.4g}] Pa"
        except Exception as e:
            info = "eval fail " + str(e)[:80]
        log(f"=== level {rpm} {code} {dt:.0f}s | {info} ===")
        if code != "OK":
            m.save()
            log("saved after failure; stopping continuation")
            return
        ok_levels.append(rpm)
        m.save()
        log(f"saved (level {rpm} done)")
    log(f"ALL_LEVELS_OK {ok_levels}")
    # 物理校验:开启力 + 入口/出口质量流量守恒
    try:
        JArr = jpype.JArray(jpype.JInt)
        for t in list(j.result().numerical().tags()):
            j.result().numerical().remove(t)
        num = j.result().numerical().create("is1", "IntSurface")
        groups = {}
        import csv as _csv
        for r in _csv.DictReader(open(D + r"\faces_v4.csv", encoding="utf-8")):
            groups.setdefault(r["group"], []).append(int(r["bnd"]))
        # 开启力
        num.selection().set(JArr(groups["stator"]))
        num.set("expr", "p")
        f = float(list(num.getReal()[0])[0])
        log(f"opening_force sector={f:.3f} N full_ring_x30={f*30:.1f} N")
        # 质量守恒:入口 spf.tflux 面积分(法向质量通量,外法向为正)
        for name in ("in", "out"):
            num.selection().set(JArr(groups[name]))
            num.set("expr", "spf.tflux")
            q = float(list(num.getReal()[0])[0])
            log(f"mass_flux_{name}={q:.6e} kg/s")
    except Exception as e:
        log("postprocess fail: " + str(e)[:150])
    c.clear()


if __name__ == "__main__":
    main()
