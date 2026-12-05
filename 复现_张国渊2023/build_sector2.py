"""张国渊 2023 复现 —— 12° 扇区 L1（按面编号建边界条件）

几何/网格复用 build_sector.py；边界条件用 faces.csv 里的面编号直接指定，
绕开 Cylinder/Box 组件选择的匹配问题。
"""

import csv
import importlib.util
import math
import os
import sys

import jpype
import numpy as np
import mph

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "bs", os.path.join(HERE, "build_sector.py"))
bs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bs)

H, HG = bs.H, bs.HG
RHO, MU = bs.RHO, bs.MU
PIN, POUT = bs.PIN, bs.POUT
OMEGA_RPM = bs.OMEGA_RPM
OUT = bs.OUT
FACES = os.path.join(HERE, "faces.csv")


def face_groups():
    rows = list(csv.DictReader(open(FACES, encoding="utf-8-sig")))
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


def build_physics(model):
    j = model.java
    comp = j.component("comp1")
    j.param().set("omega", f"{2 * math.pi * OMEGA_RPM / 60:.8f}[1/s]")
    for tag in list(comp.physics().tags()):
        comp.physics().remove(tag)
    for tag in list(comp.selection().tags()):
        comp.selection().remove(tag)

    g = face_groups()
    print({k: len(v) for k, v in g.items()}, flush=True)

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


def solve_model(model, g):
    j = model.java
    for tag in list(j.study().tags()):
        j.study().remove(tag)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    j.study("std1").run()

    p = np.asarray(model.evaluate("p", "Pa"), float)
    print(f"p: min={p.min():.4g} max={p.max():.4g} Pa", flush=True)

    for tag in list(j.component("comp1").cpl().tags()):
        j.component("comp1").cpl().remove(tag)
    for tag in list(j.result().numerical().tags()):
        j.result().numerical().remove(tag)
    num = j.result().numerical().create("is1", "IntSurface")
    for name in ("in", "out", "cut", "rotor", "bot"):
        num.selection().set(g[name])
        num.set("expr", "1")
        a = list(num.getReal()[0])[0]
        num.set("expr", "p")
        v = list(num.getReal()[0])[0]
        print(f"{name}: n={len(g[name])} area={a*1e6:.4f} mm2 mean p(gauge)={v/a/1e6:.4f} MPa", flush=True)
        if name == "bot":
            num.set("expr", "p+101325[Pa]")
            fa = list(num.getReal()[0])[0]
            print(f"force sector: gauge={v:.3f} N, abs={fa:.3f} N", flush=True)
            print(f"full ring x30: gauge={v*30:.1f} N, abs={fa*30:.1f} N", flush=True)


def main():
    stage = sys.argv[1] if len(sys.argv) > 1 else "solve"
    client = mph.start(cores=2)
    print("loading", OUT, flush=True)
    model = client.load(OUT)
    spf, g = build_physics(model)
    solve_model(model, g)
    model.save(OUT)
    print("saved", OUT, flush=True)
    client.clear()


if __name__ == "__main__":
    main()
