"""张国渊 2023 复现 —— 整环 L1 模型（单相、等温、层流、液氮）

整环建模：30 组（人字槽 + 螺旋槽），避免周期边界选择问题。
几何：圆环 45.5~55.5 mm，膜厚 h，槽深 Hg，槽区抬高。
物理：层流，内径压力入口，外径压力出口，动环侧 Moving Wall，静环侧 no-slip。

用法：
    python build_full.py geom
    python build_full.py mesh
    python build_full.py solve
"""

import math
import os
import sys

import numpy as np
import mph

Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
N = 30
DTH = 360.0 / N
H = 3.0e-3          # 膜厚 mm (3 um)
HG = 5.0e-3         # 槽深 mm (5 um)
ALPHA = 40.0        # 螺旋角（相对圆周），假设
GAMMA = 0.3         # 槽宽比，假设
BETA = 40.0         # 人字槽角，假设
OMEGA_RPM = 8000.0
PIN = 1.0e6         # Pa
POUT = 0.1e6        # Pa
RHO = 807.01        # kg/m3
MU = 161.97e-6      # Pa*s

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "zhang2023_L1.mph")


def rot(pts, deg):
    a = math.radians(deg)
    c, s = math.cos(a), math.sin(a)
    return np.column_stack([c * pts[:, 0] - s * pts[:, 1], s * pts[:, 0] + c * pts[:, 1]])


def band(r_in, r_out, theta_c, width_deg, n=40):
    rs = np.linspace(r_in, r_out, n)
    th1 = theta_c(rs) - math.radians(width_deg) / 2.0
    th2 = theta_c(rs) + math.radians(width_deg) / 2.0
    p1 = np.column_stack([rs * np.cos(th1), rs * np.sin(th1)])
    p2 = np.column_stack([rs * np.cos(th2), rs * np.sin(th2)])
    return np.vstack([p1, p2[::-1]])


def groove_polys():
    """返回 60 个槽多边形（30 人字 + 30 螺旋），已旋转到各自扇区。"""
    k_a = 1.0 / math.tan(math.radians(ALPHA))
    k_b = 1.0 / math.tan(math.radians(BETA))
    w_deg = GAMMA * DTH

    def th_herr(r):
        r = np.asarray(r, float)
        return np.where(r <= Rhg, k_b * np.log(r / Rhg), -k_b * np.log(r / Rhg))

    def th_spir(r):
        return k_a * np.log(np.asarray(r, float) / Rdo)

    # 槽沿半径方向略微伸出圆环边界，便于布尔差集干净切割
    herr = band(Ri - 0.2, Rdi, th_herr, w_deg)
    spir = band(Rdo, Ro + 0.2, th_spir, w_deg)
    polys = []
    for i in range(N):
        ang = i * DTH
        polys.append(rot(herr, ang))
        polys.append(rot(spir, ang))
    return polys


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


def build_geom(model):
    j = model.java
    j.component().create("comp1", True)
    g = j.component("comp1").geom().create("geom1", 3)
    g.lengthUnit("mm")

    # 1) 全环棱柱：外圆 - 内圆，z = 0..H+HG
    wp0 = g.create("wp0", "WorkPlane")
    wp0.set("quickplane", "xy")
    wp0.set("quickx", "120")
    wp0.set("quicky", "120")
    c1 = wp0.geom().create("c1", "Circle")
    c1.set("r", f"{Ro}")
    c1.set("pos", ["0", "0"])
    c2 = wp0.geom().create("c2", "Circle")
    c2.set("r", f"{Ri}")
    c2.set("pos", ["0", "0"])
    ann = wp0.geom().create("ann", "Difference")
    ann.selection("input").set(["c1"])
    ann.selection("input2").set(["c2"])
    g.run()  # 定型工作平面

    ext_a = g.create("exta", "Extrude")
    ext_a.selection("input").set(["wp0"])
    ext_a.set("distance", f"{H + HG}")
    g.run()

    # 2) 陆地棱柱：工作平面放在 z = H，(圆环 - 槽) 拉伸 HG
    wp1 = g.create("wp1", "WorkPlane")
    wp1.set("quickplane", "xy")
    wp1.set("quickx", "120")
    wp1.set("quicky", "120")
    wp1.set("quickz", f"{H}")
    d1 = wp1.geom().create("d1", "Circle")
    d1.set("r", f"{Ro}")
    d1.set("pos", ["0", "0"])
    d2 = wp1.geom().create("d2", "Circle")
    d2.set("r", f"{Ri}")
    d2.set("pos", ["0", "0"])
    ann2 = wp1.geom().create("ann2", "Difference")
    ann2.selection("input").set(["d1"])
    ann2.selection("input2").set(["d2"])

    tags = []
    for idx, pts in enumerate(groove_polys()):
        tag = f"p{idx}"
        p = wp1.geom().create(tag, "Polygon")
        p.set("source", "table")
        p.set("table", to_table(pts))
        tags.append(tag)

    land = wp1.geom().create("land", "Difference")
    land.selection("input").set(["ann2"])
    land.selection("input2").set(tags)
    g.run()

    ext_b = g.create("extb", "Extrude")
    ext_b.selection("input").set(["wp1"])
    ext_b.set("distance", f"{HG}")
    g.run()

    # 3) 流体 = 全环棱柱 - 陆地棱柱（单连通域）
    dif = g.create("dif1", "Difference")
    dif.selection("input").set(["exta"])
    dif.selection("input2").set(["extb"])
    g.run()
    return g


def build_mesh(model, hmax=0.5, hmin=0.02):
    j = model.java
    mesh = j.component("comp1").mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    sz.set("hmin", str(hmin))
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
    fp = spf.feature("fp1")
    _try_set(fp, "rho_mat", "userdef")
    _try_set(fp, "rho", f"{RHO}[kg/m^3]")
    _try_set(fp, "mu_mat", "userdef")
    _try_set(fp, "mu", f"{MU}[Pa*s]")

    sel = comp.selection()
    s_in = sel.create("sel_in", "Cylinder")
    _try_set(s_in, "entitydim", 2)
    _try_set(s_in, "r", f"{Ri + 0.02}")
    _try_set(s_in, "rin", "0")
    _try_set(s_in, "top", "0.02")
    _try_set(s_in, "bottom", "-0.02")

    s_out = sel.create("sel_out", "Cylinder")
    _try_set(s_out, "entitydim", 2)
    _try_set(s_out, "r", f"{Ro + 0.02}")
    _try_set(s_out, "rin", f"{Ro - 0.02}")
    _try_set(s_out, "top", "0.02")
    _try_set(s_out, "bottom", "-0.02")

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

    w = spf.create("wall2", "Wall")
    try:
        w.selection().named("sel_rotor")
    except Exception as e:
        print("wall named fail", str(e).replace("\n", " ")[:100], flush=True)
    print("wall props:", list(w.properties()), flush=True)
    for name, val in (("WallCondition", "MovingWall"), ("BoundaryCondition", "MovingWall")):
        if _try_set(w, name, val):
            print("moving wall set via", name, flush=True)
            break
    for name in ("WallTranslation", "TranslationalVelocity"):
        if _try_set(w, name, "Manual"):
            print("translation manual via", name, flush=True)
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
    client = mph.start(cores=4)
    model = client.create("zhang2023_L1")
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
