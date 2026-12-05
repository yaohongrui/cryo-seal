"""张国渊 2023 复现 —— 12° 扇区 L1 模型（最轻量）

12° 扇区（1 个周期），2 条槽（人字 + 螺旋）。
周期面选择：把两条切割边分成 5 段，用 10 个 Ball 选择（每段一个）拼出两条切割面，
避免在斜面上用 Box 选择。

用法：
    python build_sector.py geom|mesh|solve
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
H = 3.0e-3
HG = 5.0e-3
ALPHA = 40.0
GAMMA = 0.3
BETA = 40.0
SPIRAL_SIGN = +1.0   # 槽向符号：+1 原向，-1 翻转
OMEGA_RPM = 8000.0
PIN = 1.0e6
POUT = 0.1e6
RHO = 807.01
MU = 161.97e-6
NSEG = 5          # 每条切割边分几段

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(D, "zhang2023_L1_sector.mph")


def arc_points(r, th0, th1, n=20):
    th = np.linspace(th0, th1, n)
    return np.column_stack([r * np.cos(np.radians(th)), r * np.sin(np.radians(th))])


def sector_polygon():
    """12° 扇区，两条径向切割边各插入 NSEG 段。"""
    outer = arc_points(Ro, -HALF, +HALF, 25)
    inner = arc_points(Ri, +HALF, -HALF, 25)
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
    mesh = j.component("comp1").mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    sz.set("hmin", "0.05")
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
    for tag in list(comp.physics().tags()):
        comp.physics().remove(tag)
    for tag in list(comp.selection().tags()):
        comp.selection().remove(tag)
    spf = comp.physics().create("spf", "LaminarFlow", "geom1")
    fp = spf.feature("fp1")
    _try_set(fp, "rho_mat", "userdef")
    _try_set(fp, "rho", f"{RHO}[kg/m^3]")
    _try_set(fp, "mu_mat", "userdef")
    _try_set(fp, "mu", f"{MU}[Pa*s]")

    sel = comp.selection()

    s_in = sel.create("sel_in", "Cylinder")
    _try_set(s_in, "entitydim", jpype.JInt(2))
    _try_set(s_in, "condition", "inside")
    _try_set(s_in, "r", f"{Ri + 0.05}")
    _try_set(s_in, "rin", "0")
    _try_set(s_in, "top", "0.02")
    _try_set(s_in, "bottom", "-0.02")

    s_out = sel.create("sel_out", "Cylinder")
    _try_set(s_out, "entitydim", jpype.JInt(2))
    _try_set(s_out, "condition", "inside")
    _try_set(s_out, "r", f"{Ro + 0.05}")
    _try_set(s_out, "rin", f"{Ro - 0.05}")
    _try_set(s_out, "top", "0.02")
    _try_set(s_out, "bottom", "-0.02")

    s_bot = sel.create("sel_bot", "Box")
    _try_set(s_bot, "entitydim", jpype.JInt(2))
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", "-0.0005"), ("zmax", "0.0005")):
        _try_set(s_bot, k, v)

    # 动环面：陆地顶面 + 槽顶面 + 槽侧壁（z 从 h 到 h+Hg）
    s_rot = sel.create("sel_rotor", "Box")
    _try_set(s_rot, "entitydim", jpype.JInt(2))
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", str(H - 0.0005)), ("zmax", str(H + HG + 0.0005))):
        _try_set(s_rot, k, v)

    # 切割面 = 全部面 − 底面 − 动环面 − 内径 − 外径
    s_all = sel.create("sel_all", "Box")
    _try_set(s_all, "entitydim", jpype.JInt(2))
    for k, v in (("xmin", "-60"), ("xmax", "60"), ("ymin", "-60"), ("ymax", "60"),
                 ("zmin", "-0.01"), ("zmax", "0.02")):
        _try_set(s_all, k, v)
    s_cut = sel.create("sel_cut", "Difference")
    _try_set(s_cut, "entitydim", jpype.JInt(2))
    try:
        s_cut.set("add", ["sel_all"])
        s_cut.set("subtract", ["sel_bot", "sel_rotor", "sel_in", "sel_out"])
    except Exception as e:
        print("cut diff fail", str(e).replace("\n", " ")[:120], flush=True)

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
    _try_set(w, "TranslationalVelocityOption", "Manual")
    _try_set(w, "utr", ["-omega*y", "omega*x", "0"])
    return spf


def solve_model(model):
    j = model.java
    for tag in list(j.study().tags()):
        j.study().remove(tag)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    j.study("std1").run()
    p = np.asarray(model.evaluate("p", "Pa"), float)
    print(f"p: min={p.min():.4g} max={p.max():.4g} Pa", flush=True)
    try:
        iop = j.component("comp1").cpl().create("intop1", "Integration")
        iop.selection().named("sel_bot")
        f = np.asarray(model.evaluate("intop1(p)", "N"), float)
        print("opening force (sector):", float(np.ravel(f)[0]), "N", flush=True)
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
    model = client.create("zhang2023_L1_sector")
    g = build_geom(model)
    print("domains:", g.getNDomains(), "boundaries:", g.getNBoundaries(), flush=True)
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
