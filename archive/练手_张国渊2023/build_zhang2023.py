"""复现 张国渊 2023《低温高速动静结合型机械密封两相流仿真与实验》
参数化建模脚本（COMSOL 6.3 + mph）

用法：
    python build_zhang2023.py geom     # 只建几何并存盘
    python build_zhang2023.py mesh     # 几何 + 网格
    python build_zhang2023.py l1       # 几何 + 网格 + 单相层流 + 求解

几何约定（论文图1/表1）：
    Ri=45.5, Rdi=49, Rdo=51, Ro=55.5 mm；人字槽中心 Rhg=47.4 mm
    内区 45.5~49 mm：人字槽；坝区 49~51 mm：无槽；外区 51~55.5 mm：螺旋槽
    周期扇区 12°（30 槽）
论文未给的参数（假设值，见 params.csv）：
    alpha 螺旋角（相对圆周方向）、gamma 槽宽比、beta 人字槽角
"""

import math
import os
import sys

import numpy as np
import mph

# ---------------- 参数（mm / deg） ----------------
Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
N_GROOVES = 30
DTHETA = 360.0 / N_GROOVES          # 12 deg
H_FILM = 3.0e-3                      # 液膜厚度 mm（3 um）
H_GROOVE = 5.0e-3                    # 槽深 mm（5 um）
ALPHA = 40.0                         # 螺旋角（相对圆周方向），假设
GAMMA = 0.3                          # 槽宽比，假设
BETA = 40.0                          # 人字槽角（相对圆周方向），假设

MPH_OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "zhang2023_geom.mph")


def arc_points(r, th0, th1, n=60):
    th = np.linspace(th0, th1, n)
    return np.column_stack([r * np.cos(np.radians(th)), r * np.sin(np.radians(th))])


def sector_polygon():
    """12° 环形扇区，θ ∈ [-Δ/2, +Δ/2]。外弧正向 + 内弧反向。"""
    half = DTHETA / 2.0
    outer = arc_points(Ro, -half, +half)
    inner = arc_points(Ri, +half, -half)
    return np.vstack([outer, inner])


def groove_band(r_in, r_out, theta_c, width_deg, n=60):
    """由中心线函数 theta_c(r) 生成槽带多边形；θ 裁剪到扇区内。"""
    half = DTHETA / 2.0
    rs = np.linspace(r_in, r_out, n)
    th1 = np.clip(theta_c(rs) - width_deg / 2.0, -half, +half)
    th2 = np.clip(theta_c(rs) + width_deg / 2.0, -half, +half)
    # 完全在扇区外则丢弃
    if np.all(th1 >= half - 1e-9) or np.all(th2 <= -half + 1e-9):
        return None
    p1 = np.column_stack([rs * np.cos(np.radians(th1)), rs * np.sin(np.radians(th1))])
    p2 = np.column_stack([rs * np.cos(np.radians(th2)), rs * np.sin(np.radians(th2))])
    return np.vstack([p1, p2[::-1]])


def herringbone_polygon():
    """内区人字槽：一条连续的 V 形槽带，顶点在 Rhg。"""
    k = 1.0 / math.tan(math.radians(BETA))
    w = GAMMA * DTHETA

    def th(r):
        r = np.asarray(r, dtype=float)
        return np.where(r <= Rhg, k * np.log(r / Rhg), -k * np.log(r / Rhg))

    return groove_band(Ri, Rdi, th, w)


def spiral_polygon():
    """外区螺旋槽。"""
    k = 1.0 / math.tan(math.radians(ALPHA))
    w = GAMMA * DTHETA

    def th(r):
        return k * np.log(r / Rdo)

    return groove_band(Rdo, Ro, th, w)


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


def build_geometry(model):
    j = model.java
    j.component().create("comp1", True)
    g = j.component("comp1").geom().create("geom1", 3)
    g.lengthUnit("mm")

    # 液膜扇区
    wp1 = g.create("wp1", "WorkPlane")
    wp1.set("quickplane", "xy")
    wp1.set("quickx", "70")
    wp1.set("quicky", "70")
    pol = wp1.geom().create("pol1", "Polygon")
    pol.set("source", "table")
    pol.set("table", to_table(sector_polygon()))

    ext1 = g.create("ext1", "Extrude")
    ext1.selection("input").set(["wp1"])
    ext1.set("distance", f"{H_FILM}")

    # 槽区（抬高的流体体积）
    wp2 = g.create("wp2", "WorkPlane")
    wp2.set("quickplane", "xy")
    wp2.set("quickx", "70")
    wp2.set("quicky", "70")
    wp2.set("quickz", f"{H_FILM}")

    herr = herringbone_polygon()
    spir = spiral_polygon()
    if herr is not None:
        p1 = wp2.geom().create("pol1", "Polygon")
        p1.set("source", "table")
        p1.set("table", to_table(herr))
    if spir is not None:
        p2 = wp2.geom().create("pol2", "Polygon")
        p2.set("source", "table")
        p2.set("table", to_table(spir))

    ext2 = g.create("ext2", "Extrude")
    ext2.selection("input").set(["wp2"])
    ext2.set("distance", f"{H_GROOVE}")

    uni = g.create("uni1", "Union")
    uni.selection("input").set(["ext1", "ext2"])
    try:
        uni.set("keepinterior", "off")
        print("union keepinterior=off", flush=True)
    except Exception as e:
        print("keepinterior not settable:", str(e)[:80], flush=True)

    g.run()
    print("after union: domains", g.getNDomains(), "bnd", g.getNBoundaries(), flush=True)
    return g


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "geom"
    client = mph.start(cores=4)
    model = client.create("zhang2023")
    g = build_geometry(model)
    print("domains:", g.getNDomains(), "boundaries:", g.getNBoundaries(), flush=True)
    print("bbox:", list(g.getBoundingBox()), flush=True)
    model.save(MPH_OUT)
    print("saved", MPH_OUT, flush=True)
    client.clear()


if __name__ == "__main__":
    main()
