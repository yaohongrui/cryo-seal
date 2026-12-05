#!/usr/bin/env python3
"""P1: Parametric 30-deg periodic sector geometry & zscale mesh for LH2 spiral-groove seal.

Geometry follows Ref. 3 (Table 1):
  - Ri = 60 mm (inlet), Rg = 66 mm (groove root), Ro = 70 mm (outlet)
  - Ng = 12 grooves (30-deg sector), groove-to-land ratio = 1 (W = 15 deg at Rg)
  - Combined logarithmic spiral: r = Rg * exp(theta * tan(alpha))
    * alpha1 = 15 deg (windward / leading edge)
    * alpha2 = 12, 15, or 18 deg (leeward / trailing edge; default 15 deg Model II)
  - Groove depth hg = 20 um, film thickness h0 = 6 um (default; sweep 3/5/7 um)

Usage:
  python3 scripts/build_geometry.py
  python3 scripts/build_geometry.py --film 6 --alpha2 15 --hmax 0.5 --hmin 0.05
"""

import argparse
import csv
import math
import time
from pathlib import Path

import jpype
import mph
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# ---- Ref. 3 Table 1 Geometry Parameters (mm) ----
RI = 60.0
RG = 66.0
RO = 70.0
NG = 12
DTH = 360.0 / NG          # 30.0 deg
HALF = DTH / 2.0          # 15.0 deg
GROOVE_LAND_RATIO = 1.0
W_DEG = DTH * GROOVE_LAND_RATIO / (1.0 + GROOVE_LAND_RATIO)  # 15.0 deg at Rg
HG_MM = 0.020             # 20 um

# Sector arc angular grid (shared between sector outer arc and groove outlet arc)
GRID_T = np.linspace(-HALF, HALF, 45)
ZSCALE = 100.0


def polar(r: float, th_deg: float):
    a = math.radians(th_deg)
    return (r * math.cos(a), r * math.sin(a))


def spiral_theta_deg(r: float, r_root: float, alpha_deg: float, th0_deg: float) -> float:
    """Logarithmic spiral r = r_root * exp((theta - th0) * tan(alpha))."""
    return th0_deg + math.degrees(math.log(r / r_root) / math.tan(math.radians(alpha_deg)))


def _arc_pts(r: float, t0: float, t1: float):
    """Arc polyline points along t0 -> t1 sharing vertices with GRID_T."""
    lo, hi = min(t0, t1), max(t0, t1)
    ts = [float(t) for t in GRID_T if lo < t < hi]
    ts.sort(reverse=(t1 < t0))
    return [(r, t) for t in [t0] + ts + [t1]]


def groove_layout(alpha1: float, alpha2: float):
    """Compute start angles at Rg so the entire groove [Rg, Ro] stays strictly inside (-HALF, +HALF)."""
    dth1 = spiral_theta_deg(RO, RG, alpha1, 0.0)
    dth2 = spiral_theta_deg(RO, RG, alpha2, 0.0)
    # Left edge uses alpha2, right edge uses alpha1 (or vice versa):
    # At Rg: left = th_start, right = th_start + W_DEG
    # At Ro: left = th_start + dth2, right = th_start + W_DEG + dth1
    min_th = min(0.0, dth2)
    max_th = max(W_DEG, W_DEG + dth1)
    span = max_th - min_th
    if span >= DTH - 0.5:
        raise ValueError(f"Groove angular span {span:.2f} deg >= sector {DTH:.2f} deg")
    # Center the groove span inside [-HALF, +HALF]
    th_start = -0.5 * (min_th + max_th)
    return th_start, th_start + W_DEG


def groove_poly(alpha1: float, alpha2: float, th_left0: float, th_right0: float):
    """Closed polygon for the groove cap [Rg, Ro] with shared Ro arc vertices."""
    rs = np.linspace(RG, RO, 40)
    left_pts = [(r, spiral_theta_deg(r, RG, alpha2, th_left0)) for r in rs]
    right_pts = [(r, spiral_theta_deg(r, RG, alpha1, th_right0)) for r in rs[::-1]]
    bridge_out = _arc_pts(RO, left_pts[-1][1], right_pts[0][1])
    pts = left_pts + bridge_out[1:] + right_pts[1:]
    return [polar(r, t) for r, t in pts]


def sector_poly(alpha1: float, alpha2: float, th_left0: float, th_right0: float):
    """30-deg sector polygon with groove outlet corner vertices inserted on Ro."""
    th_out_l = spiral_theta_deg(RO, RG, alpha2, th_left0)
    th_out_r = spiral_theta_deg(RO, RG, alpha1, th_right0)
    outer = np.sort(np.unique(np.concatenate([GRID_T, np.array([th_out_l, th_out_r])])))
    pts = [polar(RO, t) for t in outer]
    pts += [polar(RI, t) for t in GRID_T[::-1]]
    pts += [polar(RO, outer[0])]
    return pts, abs(th_out_r - th_out_l)


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


def build_geom(j, h_mm: float, alpha1: float, alpha2: float):
    comp = j.component("comp1")
    g = comp.geom("geom1")

    th_l0, th_r0 = groove_layout(alpha1, alpha2)
    sec_pts, w_out_deg = sector_poly(alpha1, alpha2, th_l0, th_r0)
    grv_pts = groove_poly(alpha1, alpha2, th_l0, th_r0)

    def prism(tag, poly, z0, dz):
        wp = g.create(f"wp_{tag}", "WorkPlane")
        wp.set("quickplane", "xy")
        wp.set("quickz", str(z0))
        p = wp.geom().create(f"p_{tag}", "Polygon")
        p.set("source", "table")
        p.set("table", to_table(poly))
        ex = g.create(f"ex_{tag}", "Extrude")
        ex.selection("input").set([f"wp_{tag}"])
        ex.set("distance", str(dz))

    prism("f", sec_pts, 0.0, h_mm)
    prism("c", grv_pts, h_mm, HG_MM)

    uni = g.create("uni1", "Union")
    uni.selection("input").set(["ex_f", "ex_c"])
    uni.set("intbnd", "off")  # Single simply-connected fluid domain
    g.run()
    return g, w_out_deg


def build_mesh(model, hmax: float, hmin: float, zscale: float = ZSCALE):
    j = model.java
    comp = j.component("comp1")
    mesh = comp.mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    sz.set("hmin", str(hmin))
    sz.set("hgrad", "1.35")

    ft = mesh.create("ftet1", "FreeTet")
    ft.selection().geom(3)
    ft.selection().all()
    ft.set("zscale", str(zscale))

    t0 = time.time()
    mesh.run()
    elapsed = time.time() - t0
    n_elem = int(mesh.getNumElem())
    return n_elem, elapsed


def enforce_periodic_mesh(model, grp, zscale: float = ZSCALE):
    """Rebuild mesh1 with 1:1 matched periodic faces (Map + Convert + CopyFace) before FreeTet."""
    j = model.java
    mesh = j.component("comp1").mesh("mesh1")
    mesh.feature().remove("ftet1")
    JArr = jpype.JArray(jpype.JInt)

    mp = mesh.create("map1", "Map")
    mp.selection().set(JArr(grp["cutm"]))
    conv = mesh.create("conv1", "Convert")
    conv.selection().geom(2)
    conv.selection().set(JArr(grp["cutm"]))
    cpf = mesh.create("cpf1", "CopyFace")
    cpf.selection("source").set(JArr(grp["cutm"]))
    cpf.selection("destination").set(JArr(grp["cutp"]))

    ftet = mesh.create("ftet1", "FreeTet")
    ftet.selection().geom(3)
    ftet.selection().all()
    ftet.set("zscale", str(zscale))

    t0 = time.time()
    mesh.run()
    elapsed = time.time() - t0
    return int(mesh.getNumElem()), elapsed


def measure_and_classify_faces(j, nb: int, h_mm: float):
    g = j.component("comp1").geom("geom1")
    m = g.measureFinal()
    m.selection().geom(2)
    JArr = jpype.JArray(jpype.JInt)
    faces = {}
    for b in range(1, nb + 1):
        m.selection().set(JArr([b]))
        bb = [float(v) for v in m.getBoundingBox()]
        faces[b] = {"bbox": bb, "area": float(m.getArea())}

    # Mesh-integrated centroids & outward normals (preserve any existing solution datasets!)
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)
    if "msh1" in [str(t) for t in j.result().dataset().tags()]:
        j.result().dataset().remove("msh1")
    ds = j.result().dataset().create("msh1", "Mesh")
    ds.set("mesh", "mesh1")
    num = j.result().numerical().create("cm1", "IntSurface")
    num.set("data", "msh1")

    for b, f in faces.items():
        num.selection().set(JArr([b]))
        vals = {}
        for e in ("1", "x", "y", "nx", "ny"):
            num.set("expr", e)
            vals[e] = float(list(num.getReal()[0])[0])
        a_m2 = vals["1"]
        f["xc"] = vals["x"] / a_m2 * 1e3
        f["yc"] = vals["y"] / a_m2 * 1e3
        f["nx"] = vals["nx"] / a_m2
        f["ny"] = vals["ny"] / a_m2

    j.result().numerical().remove("cm1")
    j.result().dataset().remove("msh1")

    tol = 1e-4
    grp = {
        "stator": [], "groovetop": [], "rotor_flat": [],
        "in": [], "out": [], "cutm": [], "cutp": [], "sidewall": []
    }
    for b, f in sorted(faces.items()):
        _, _, _, _, z1, z2 = f["bbox"]
        rc = math.hypot(f["xc"], f["yc"])
        thc = math.degrees(math.atan2(f["yc"], f["xc"]))
        nrad = (f["nx"] * f["xc"] + f["ny"] * f["yc"]) / max(rc, 1e-12)
        at_ri = abs(rc - RI) < 0.05 and nrad < -0.7
        at_ro = abs(rc - RO) < 0.05 and nrad > 0.7

        if z2 < h_mm / 2.0:
            grp["stator"].append(b)
        elif z1 > (h_mm + HG_MM) - tol:
            grp["groovetop"].append(b)
        elif abs(z1 - h_mm) < tol and abs(z2 - h_mm) < tol:
            grp["rotor_flat"].append(b)
        elif z1 > h_mm - tol:
            if at_ro:
                grp["out"].append(b)
            else:
                grp["sidewall"].append(b)
        else:
            if at_ri:
                grp["in"].append(b)
            elif at_ro:
                grp["out"].append(b)
            elif abs(thc - HALF) < 1.5:
                grp["cutp"].append(b)
            elif abs(thc + HALF) < 1.5:
                grp["cutm"].append(b)
            else:
                grp["sidewall"].append(b)
    return grp, faces


def verify_groups(grp, faces, h_mm: float, w_out_deg: float):
    am = lambda k: sum(faces[b]["area"] for b in grp[k])
    ap, amm = am("cutp"), am("cutm")
    errs = []
    if ap <= 0 or amm <= 0:
        errs.append("Missing periodic faces")
    elif abs(ap - amm) / ap > 1e-3:
        errs.append(f"Periodic area mismatch: {abs(ap-amm)/ap*100:.3f}%")

    a_in_theo = 2.0 * math.pi * RI * h_mm / NG
    a_out_theo = 2.0 * math.pi * RO * h_mm / NG + math.radians(w_out_deg) * RO * HG_MM
    err_in = abs(am("in") - a_in_theo) / a_in_theo
    err_out = abs(am("out") - a_out_theo) / a_out_theo
    if err_in > 0.02:
        errs.append(f"Inlet area error {err_in*100:.2f}% (actual {am('in'):.5f} vs theo {a_in_theo:.5f})")
    if err_out > 0.02:
        errs.append(f"Outlet area error {err_out*100:.2f}% (actual {am('out'):.5f} vs theo {a_out_theo:.5f})")
    if errs:
        raise RuntimeError("Geometry/face check failed: " + "; ".join(errs))
    return {
        "area_in": am("in"), "area_in_theo": a_in_theo,
        "area_out": am("out"), "area_out_theo": a_out_theo,
        "area_cutp": ap, "area_cutm": amm,
    }


def get_mem_rss_gb() -> float:
    """Read current process + children RSS or system used memory approximation."""
    with open("/proc/meminfo", "r", encoding="utf-8") as f:
        info = {}
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                info[parts[0].rstrip(":")] = float(parts[1])
    used_kb = info["MemTotal"] - info["MemAvailable"]
    return used_kb / (1024.0 * 1024.0)


def main():
    ap = argparse.ArgumentParser(description="P1: Build LH2 30-deg sector geometry & mesh")
    ap.add_argument("--film", type=float, default=6.0, help="Film thickness in um (default 6)")
    ap.add_argument("--alpha1", type=float, default=15.0, help="Spiral angle I in deg (default 15)")
    ap.add_argument("--alpha2", type=float, default=15.0, help="Spiral angle II in deg (default 15)")
    ap.add_argument("--hmax", type=float, default=0.5, help="Mesh hmax in mm (default 0.5)")
    ap.add_argument("--hmin", type=float, default=0.05, help="Mesh hmin in mm (default 0.05)")
    ap.add_argument("--out", default=str(RES_DIR / "p1_sector_h6_a15.mph"), help="Output .mph path")
    args = ap.parse_args()

    h_mm = args.film / 1000.0
    out_path = Path(args.out)
    faces_csv = out_path.with_name(out_path.stem + "_faces.csv")

    client = mph.start(cores=4)
    try:
        model = client.create("lh2_sector")
        j = model.java
        comp = j.component().create("comp1", True)
        g0 = comp.geom().create("geom1", 3)
        g0.lengthUnit("mm")

        g, w_out_deg = build_geom(j, h_mm, args.alpha1, args.alpha2)
        nd, nb = int(g.getNDomains()), int(g.getNBoundaries())
        assert nd == 1, f"Expected 1 simply-connected domain, got {nd}"

        n_elem, mesh_time = build_mesh(model, args.hmax, args.hmin)
        grp, faces = measure_and_classify_faces(j, nb, h_mm)
        area_stats = verify_groups(grp, faces, h_mm, w_out_deg)
        mem_used_gb = get_mem_rss_gb()

        with open(faces_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["bnd", "group", "area_mm2"])
            for k, v in grp.items():
                for b in v:
                    w.writerow([b, k, faces[b]["area"]])

        model.save(str(out_path))

        summary_csv = RES_DIR / "p1_geometry_check.csv"
        with open(summary_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow([
                "film_um", "alpha1_deg", "alpha2_deg", "hmax_mm", "hmin_mm",
                "n_domains", "n_boundaries", "n_elements", "mesh_time_s", "sys_used_gb",
                "area_in_mm2", "area_in_theo_mm2", "area_out_mm2", "area_out_theo_mm2",
                "area_cutp_mm2", "area_cutm_mm2"
            ])
            w.writerow([
                args.film, args.alpha1, args.alpha2, args.hmax, args.hmin,
                nd, nb, n_elem, round(mesh_time, 2), round(mem_used_gb, 2),
                round(area_stats["area_in"], 6), round(area_stats["area_in_theo"], 6),
                round(area_stats["area_out"], 6), round(area_stats["area_out_theo"], 6),
                round(area_stats["area_cutp"], 6), round(area_stats["area_cutm"], 6),
            ])

        print(f"Domains: {nd} (simply-connected), Boundaries: {nb}, Elements: {n_elem}")
        print(f"Mesh time: {mesh_time:.2f} s, System used RAM: {mem_used_gb:.2f} GB")
        print(f"Inlet area: {area_stats['area_in']:.5f} vs {area_stats['area_in_theo']:.5f} mm^2")
        print(f"Outlet area: {area_stats['area_out']:.5f} vs {area_stats['area_out_theo']:.5f} mm^2")
        print(f"Periodic cutp/cutm: {area_stats['area_cutp']:.5f} vs {area_stats['area_cutm']:.5f} mm^2")
        print(f"Saved: {out_path}, {faces_csv}, {summary_csv}")
    finally:
        client.clear()


if __name__ == "__main__":
    main()
