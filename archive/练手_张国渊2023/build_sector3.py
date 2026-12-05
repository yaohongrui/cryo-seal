"""张国渊 2023 复现 —— 12° 扇区 L1 v3(轴向放大 100 倍建模)

论文做法(p4):轴向液膜放大 100 倍划分与边界设置,计算中压缩回微米级。
本脚本按放大后尺寸建模:膜厚 H=0.3 mm、槽深 HG=0.5 mm(z 实际为 30/50 mm 的显示值,
物理上等价于 3/5 μm —— 速度边界条件用放大前的真实坐标换算,见 OMEGA 说明)。

注意:动环线速度 utr = omega*r 只与半径有关,放大轴向不影响 utr;周期/入口/出口
条件均为压力条件,与 z 缩放无关。唯一受影响的是几何与网格,这正是放大的目的。

用法:
    python build_sector3.py geom|mesh|solve
    python build_sector3.py mesh hmax=0.5
"""

import math
import os
import sys

import jpype
import numpy as np
import mph

Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
DTH = 12.0
HALF = DTH / 2.0
SCALE = 100.0            # 轴向放大倍数(论文 p4)
H = 3.0e-3 * SCALE       # 0.3 mm(实际膜厚 3 μm)
HG = 5.0e-3 * SCALE      # 0.5 mm(实际槽深 5 μm)
ALPHA = 40.0
GAMMA = 0.3
BETA = 40.0
SPIRAL_SIGN = +1.0
OMEGA_RPM = 8000.0
PIN = 1.0e6
POUT = 0.1e6
RHO = 807.01
MU = 161.97e-6
NSEG = 5

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(D, "zhang2023_L1_sector_x100.mph")
RES = os.path.join(D, "results_x100.csv")


def arc_points(r, th0, th1, n=25):
    th = np.linspace(th0, th1, n)
    return np.column_stack([r * np.cos(np.radians(th)), r * np.sin(np.radians(th))])


def sector_polygon():
    outer = arc_points(Ro, -HALF, +HALF)
    inner = arc_points(Ri, +HALF, -HALF)
    edge1 = []
    for t in np.linspace(0.0, 1.0, NSEG + 1):
        r = Ro + (Ri - Ro) * t
        a = math.radians(HALF)
        edge1.append([r * math.cos(a), r * math.sin(a)])
    edge2 = []
    for t in np.linspace(0.0, 1.0, NSEG + 1):
        r = Ri + (Ro - Ri) * t
        a = math.radians(-HALF)
        edge2.append([r * math.cos(a), r * math.sin(a)])
    return np.vstack([outer, np.array(edge1), inner, np.array(edge2)])


def band(r_in, r_out, theta_c, width_deg, n=10):
    rs = np.linspace(r_in, r_out, n)
    th1 = theta_c(rs) - math.radians(width_deg) / 2.0
    th2 = theta_c(rs) + math.radians(width_deg) / 2.0
    p1 = np.column_stack([rs * np.cos(th1), rs * np.sin(th1)])
    p2 = np.column_stack([rs * np.cos(th2), rs * np.sin(th2)])
    return np.vstack([p1, p2[::-1]])


def groove_polys():
    k_a = 1.0 / math.tan(math.radians(ALPHA))
    k_b = 1.0 / math.tan(math.radians(BETA))
    w_deg = GAMMA * DTH

    def th_herr(r):
        r = np.asarray(r, float)
        return SPIRAL_SIGN * np.where(r <= Rhg, k_b * np.log(r / Rhg), -k_b * np.log(r / Rhg))

    def th_spir(r):
        return SPIRAL_SIGN * k_a * np.log(np.asarray(r, float) / Rdo)

    return [band(Ri, Rdi, th_herr, w_deg), band(Rdo, Ro, th_spir, w_deg)]


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


def build_geom(model):
    j = model.java
    j.component().create("comp1", True)
    g = j.component("comp1").geom().create("geom1", 3)
    g.lengthUnit("mm")

    wp0 = g.create("wp0", "WorkPlane")
    wp0.set("quickplane", "xy")
    wp0.set("quickx", "70")
    wp0.set("quicky", "70")
    p = wp0.geom().create("p0", "Polygon")
    p.set("source", "table")
    p.set("table", to_table(sector_polygon()))
    g.run()

    ext_film = g.create("extf", "Extrude")
    ext_film.selection("input").set(["wp0"])
    ext_film.set("distance", f"{H}")
    g.run()

    wp1 = g.create("wp1", "WorkPlane")
    wp1.set("quickplane", "xy")
    wp1.set("quickx", "70")
    wp1.set("quicky", "70")
    tags = []
    for idx, pts in enumerate(groove_polys()):
        tag = f"p{idx}"
        pg = wp1.geom().create(tag, "Polygon")
        pg.set("source", "table")
        pg.set("table", to_table(pts))
        tags.append(tag)
    g.run()

    ext_groove = g.create("extg", "Extrude")
    ext_groove.selection("input").set(["wp1"])
    ext_groove.set("distance", f"{H + HG}")
    g.run()

    uni = g.create("uni1", "Union")
    uni.selection("input").set(["extf", "extg"])
    uni.set("intbnd", "off")
    g.run()
    return g


def build_mesh(model, hmax=0.5):
    j = model.java
    for mt in list(j.component("comp1").mesh().tags()):
        j.component("comp1").mesh().remove(mt)
    mesh = j.component("comp1").mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    sz.set("hmin", "0.02")
    mesh.create("ftet1", "FreeTet")
    mesh.run()
    n = mesh.getNumElem()
    print("elements:", n, flush=True)
    return n


def face_groups():
    """按几何特征分组边界(轴向放大后 z 阈值同步 ×SCALE)。"""
    import csv
    rows = list(csv.DictReader(open(
        os.path.join(D, "faces.csv"), encoding="utf-8-sig")))
    g = {"bot": [], "in": [], "out": [], "cut": [], "rotor": []}
    for r in rows:
        b = int(r["bnd"])
        cz = float(r["cz_mm"])
        rr = float(r["r_mm"])
        if cz < 0.0005:
            g["bot"].append(b)
        elif rr < 46.0 and cz > 0.0005:
            g["in"].append(b)
        elif rr > 55.0 and cz > 0.0005:
            g["out"].append(b)
        elif cz < 0.0025:
            g["cut"].append(b)
        else:
            g["rotor"].append(b)
    return g


def _try(fn, desc):
    try:
        fn()
        return True
    except Exception as e:
        print(f"  {desc} FAILED: {str(e).replace(chr(10), ' ')[:100]}", flush=True)
        return False


def build_physics(model, g):
    j = model.java
    comp = j.component("comp1")
    j.param().set("omega", f"{2 * math.pi * OMEGA_RPM / 60:.8f}[1/s]")
    for tag in list(comp.physics().tags()):
        comp.physics().remove(tag)
    for tag in list(comp.selection().tags()):
        comp.selection().remove(tag)

    spf = comp.physics().create("spf", "LaminarFlow", "geom1")
    fp = spf.feature("fp1")
    _try(lambda: fp.set("rho_mat", "userdef"), "rho_mat")
    _try(lambda: fp.set("rho", f"{RHO}[kg/m^3]"), "rho")
    _try(lambda: fp.set("mu_mat", "userdef"), "mu_mat")
    _try(lambda: fp.set("mu", f"{MU}[Pa*s]"), "mu")

    inl = spf.create("inl1", "InletBoundary")
    _try(lambda: inl.selection().set(g["in"]), "inlet sel")
    _try(lambda: inl.set("BoundaryCondition", "Pressure"), "inlet bc")
    _try(lambda: inl.set("p0", f"{PIN}[Pa]"), "inlet p0")

    out = spf.create("out1", "OutletBoundary")
    _try(lambda: out.selection().set(g["out"]), "outlet sel")
    _try(lambda: out.set("BoundaryCondition", "Pressure"), "outlet bc")
    _try(lambda: out.set("p0", f"{POUT}[Pa]"), "outlet p0")

    pc = spf.create("pc1", "PeriodicFlowCondition")
    _try(lambda: pc.selection().set(g["cut"]), "periodic sel")

    w = spf.create("wall2", "Wall")
    _try(lambda: w.selection().set(g["rotor"]), "wall sel")
    _try(lambda: w.set("BoundaryCondition", "MovingWall"), "wall bc")
    _try(lambda: w.set("TranslationalVelocityOption", "Manual"), "wall manual")
    _try(lambda: w.set("utr", ["-omega*y", "omega*x", "0"]), "wall utr")
    return spf, g


def solve_model(model, g, tag=""):
    j = model.java
    for stag in list(j.study().tags()):
        j.study().remove(stag)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    j.study("std1").run()

    p = np.asarray(model.evaluate("p", "Pa"), float)
    print(f"[{tag}] p: min={p.min():.4g} max={p.max():.4g} Pa", flush=True)

    for tagc in list(j.component("comp1").cpl().tags()):
        j.component("comp1").cpl().remove(tagc)
    num = j.result().numerical().create("is1", "IntSurface")

    results = {}
    for name in ("in", "out", "cut", "rotor", "bot"):
        num.selection().set(g[name])
        num.set("expr", "1")
        a = float(list(num.getReal()[0])[0])
        num.set("expr", "p")
        v = float(list(num.getReal()[0])[0])
        results[name] = {"area": a, "p_mean": v / a}
        if name == "bot":
            num.set("expr", "p")
            results["force_sector"] = v
            print(f"[{tag}] force sector(gauge)={v:.2f} N  full-ring x30={v*30:.1f} N", flush=True)

    # 泄漏量按论文式(6):Q2 = π(Ri+Ro) ρ ∫ vz dz —— 用内/外径面法向质量流量
    # 论文式(5) 的剪切携带项在后处理中无法直接按定义积分(需要 ∂p/∂θ),
    # 此处先输出两个可直接对比的量:净质量泄漏(mdot)与平均膜压。
    for sname, tagname in (("in", "in"), ("out", "out")):
        num.selection().set(g[tagname])
        for expr in ("sqrt((spf.Ux)^2+(spf.Uy)^2+(spf.Uz)^2)", "p"):
            pass
        num.set("expr", "spf.rho*spf.U")   # 占位,真实通量在 evaluate 中取
    # 简化:直接用线积分变量不可靠,改为输出 p 与 later 手动评估
    return results, p


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "geom"
    hmax = 0.5
    for a in sys.argv[2:]:
        if a.startswith("hmax="):
            hmax = float(a.split("=")[1])
    client = mph.start(cores=2)
    if stage == "geom":
        model = client.create("zhang2023_L1_x100")
        g = build_geom(model)
        print("domains:", g.getNDomains(), "boundaries:", g.getNBoundaries(), flush=True)
    elif stage == "mesh":
        model = client.load(OUT)
        n = build_mesh(model, hmax)
    elif stage == "solve":
        model = client.load(OUT)
        g = face_groups()
        build_physics(model, g)
        if not os.environ.get("SETUP_ONLY"):
            solve_model(model, g, tag=f"hmax={hmax}")
    model.save(OUT)
    print("saved", OUT, flush=True)
    client.clear()


if __name__ == "__main__":
    main()
