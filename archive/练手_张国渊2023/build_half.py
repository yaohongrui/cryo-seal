"""张国渊 2023 复现 —— 180° 半环 L1 模型（轻量版）

为什么是 180°：30 槽 → 12° 周期；180° = 15 个周期，且两条切割面都落在 y=0 平面，
可以用一个薄 Box 精确选中，从而施加 Periodic Flow Condition。
计算量是整环的 1/2，几何/网格比整环轻得多。

用法：
    python build_half.py geom
    python build_half.py mesh
    python build_half.py solve
"""

import math
import os
import sys

import numpy as np
import mph

Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
N = 30
DTH = 360.0 / N
NP = 15                    # 180° 内的周期数
H = 3.0e-3                 # 膜厚 mm (3 um)
HG = 5.0e-3                # 槽深 mm (5 um)
ALPHA = 40.0               # 螺旋角（相对圆周），假设
GAMMA = 0.3                # 槽宽比，假设
BETA = 40.0                # 人字槽角，假设
OMEGA_RPM = 8000.0
PIN = 1.0e6
POUT = 0.1e6
RHO = 807.01
MU = 161.97e-6

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "zhang2023_L1_half.mph")


def rot(pts, deg):
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    return np.column_stack([c * pts[:, 0] - s * pts[:, 1], s * pts[:, 0] + c * pts[:, 1]])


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
        return np.where(r <= Rhg, k_b * np.log(r / Rhg), -k_b * np.log(r / Rhg))

    def th_spir(r):
        return k_a * np.log(np.asarray(r, float) / Rdo)

    herr = band(Ri - 0.2, Rdi, th_herr, w_deg)
    spir = band(Rdo, Ro + 0.2, th_spir, w_deg)
    polys = []
    for i in range(NP):
        ang = i * DTH
        polys.append(rot(herr, ang))
        polys.append(rot(spir, ang))
    return polys


def half_annulus():
    """θ ∈ [0, 180°] 的环形半环多边形。"""
    th = np.linspace(0.0, math.pi, 30)
    outer = np.column_stack([Ro * np.cos(th), Ro * np.sin(th)])
    inner = np.column_stack([Ri * np.cos(th[::-1]), Ri * np.sin(th[::-1])])
    return np.vstack([outer, inner])


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


def build_geom(model):
    j = model.java
    j.component().create("comp1", True)
    g = j.component("comp1").geom().create("geom1", 3)
    g.lengthUnit("mm")

    # 薄膜棱柱：半环 × H
    wp0 = g.create("wp0", "WorkPlane")
    wp0.set("quickplane", "xy")
    wp0.set("quickx", "130")
    wp0.set("quicky", "130")
    p = wp0.geom().create("p0", "Polygon")
    p.set("source", "table")
    p.set("table", to_table(half_annulus()))
    g.run()

    ext_film = g.create("extf", "Extrude")
    ext_film.selection("input").set(["wp0"])
    ext_film.set("distance", f"{H}")
    g.run()

    # 槽区棱柱：槽多边形 × (H+HG)
    wp1 = g.create("wp1", "WorkPlane")
    wp1.set("quickplane", "xy")
    wp1.set("quickx", "130")
    wp1.set("quicky", "130")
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

    # 合并并去掉内部边界 → 单连通流体域（轻量做法，不做布尔差集）
    uni = g.create("uni1", "Union")
    uni.selection("input").set(["extf", "extg"])
    uni.set("intbnd", "off")
    g.run()
    return g


def build_mesh(model, hmax=1.5, hmin=None):
    j = model.java
    mesh = j.component("comp1").mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    mesh.create("ftet1", "FreeTet")
    mesh.run()
    print("elements:", mesh.getNumElem(), flush=True)
    return mesh


def _try_set(feature, name, value):
    try:
        feature.set(name, value)
        return True
    except Exception as e:
        print(f"  set {name}={value!r} FAILED: {str(e).replace(chr(10), ' ')[:90]}", flush=True)
        return False


def build_physics(model):
    j = model.java
    comp = j.component("comp1")
    j.param().set("omega", f"{2 * math.pi * OMEGA_RPM / 60:.8f}[1/s]")
    spf = comp.physics().create("spf", "LaminarFlow", "geom1")
    print("spf default features:", list(spf.feature().tags()), flush=True)
    fp = spf.feature("fp1")
    _try_set(fp, "rho_mat", "userdef")
    _try_set(fp, "rho", f"{RHO}[kg/m^3]")
    _try_set(fp, "mu_mat", "userdef")
    _try_set(fp, "mu", f"{MU}[Pa*s]")

    sel = comp.selection()

    s_in = sel.create("sel_in", "Cylinder")
    _try_set(s_in, "entitydim", 2)
    _try_set(s_in, "r", f"{Ri + 0.05}")
    _try_set(s_in, "rin", "0")
    _try_set(s_in, "top", "0.02")
    _try_set(s_in, "bottom", "-0.02")

    s_out = sel.create("sel_out", "Cylinder")
    _try_set(s_out, "entitydim", 2)
    _try_set(s_out, "r", f"{Ro + 0.05}")
    _try_set(s_out, "rin", f"{Ro - 0.05}")
    _try_set(s_out, "top", "0.02")
    _try_set(s_out, "bottom", "-0.02")

    # 两条切割面都在 y=0 平面 → 薄盒精确选中
    s_cut = sel.create("sel_cut", "Box")
    _try_set(s_cut, "entitydim", 2)
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-0.01"), ("ymax", "0.01"),
                 ("zmin", "-0.01"), ("zmax", "0.02")):
        _try_set(s_cut, k, v)

    s_bot = sel.create("sel_bot", "Box")
    _try_set(s_bot, "entitydim", 2)
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", "-0.0005"), ("zmax", "0.0005")):
        _try_set(s_bot, k, v)

    s_top = sel.create("sel_top", "Box")
    _try_set(s_top, "entitydim", 2)
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", str(H - 0.0005)), ("zmax", str(H + 0.0005))):
        _try_set(s_top, k, v)

    s_topg = sel.create("sel_topg", "Box")
    _try_set(s_topg, "entitydim", 2)
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", str(H + HG - 0.0005)), ("zmax", str(H + HG + 0.0005))):
        _try_set(s_topg, k, v)

    s_rot = sel.create("sel_rotor", "Union")
    _try_set(s_rot, "entitydim", 2)
    try:
        s_rot.selection("input").set(["sel_top", "sel_topg"])
    except Exception as e:
        print("union input fail", str(e).replace("\n", " ")[:100], flush=True)

    inl = spf.create("inl1", "InletBoundary")
    try:
        inl.selection().named("sel_in")
    except Exception as e:
        print("inlet named fail", str(e).replace("\n", " ")[:100], flush=True)
    _try_set(inl, "BoundaryCondition", "Pressure")
    _try_set(inl, "p0", f"{PIN}[Pa]")

    out = spf.create("out1", "OutletBoundary")
    try:
        out.selection().named("sel_out")
    except Exception as e:
        print("outlet named fail", str(e).replace("\n", " ")[:100], flush=True)
    _try_set(out, "BoundaryCondition", "Pressure")
    _try_set(out, "p0", f"{POUT}[Pa]")

    try:
        pc = spf.create("pc1", "PeriodicFlowCondition")
        try:
            pc.selection().named("sel_cut")
        except Exception as e:
            print("periodic named fail", str(e).replace("\n", " ")[:100], flush=True)
    except Exception as e:
        print("periodic create fail", str(e).replace("\n", " ")[:150], flush=True)

    w = spf.create("wall2", "Wall")
    try:
        w.selection().named("sel_rotor")
    except Exception as e:
        print("wall named fail", str(e).replace("\n", " ")[:100], flush=True)
    print("wall props:", list(w.properties()), flush=True)
    for name in ("WallCondition", "BoundaryCondition"):
        if _try_set(w, name, "MovingWall"):
            print("moving wall via", name, flush=True)
            break
    for name in ("WallTranslation", "TranslationalVelocity"):
        if _try_set(w, name, "Manual"):
            print("manual translation via", name, flush=True)
            break
    _try_set(w, "utr", ["-omega*y", "omega*x", "0"])
    return spf


def solve_model(model):
    j = model.java
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    model.solve("std1")
    p = np.asarray(model.evaluate("p", "Pa"), float)
    print(f"p: min={p.min():.4g} max={p.max():.4g} Pa", flush=True)
    try:
        iop = j.component("comp1").cpl().create("intop1", "Integration")
        iop.selection().named("sel_bot")
        f = np.asarray(model.evaluate("intop1(p)", "N"), float)
        print("opening force:", float(np.ravel(f)[0]), "N", flush=True)
    except Exception as e:
        print("force eval fail", str(e).replace("\n", " ")[:150], flush=True)


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "geom"
    client = mph.start(cores=2)
    if stage == "solve" and os.path.exists(OUT):
        print("loading", OUT, flush=True)
        model = client.load(OUT)
        build_physics(model)
        solve_model(model)
        model.save(OUT)
        print("saved", OUT, flush=True)
        client.clear()
        return
    model = client.create("zhang2023_L1_half")
    g = build_geom(model)
    print("domains:", g.getNDomains(), "boundaries:", g.getNBoundaries(), flush=True)
    print("bbox:", [round(v, 4) for v in g.getBoundingBox()], flush=True)
    if stage in ("mesh", "solve"):
        build_mesh(model)
    if stage == "solve":
        build_physics(model)
        solve_model(model)
    model.save(OUT)
    print("saved", OUT, flush=True)
    client.clear()


if __name__ == "__main__":
    main()
