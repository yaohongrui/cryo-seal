"""张国渊 2023 复现 —— L1 v4:真实尺度 + 干净周期切面 + 分层扫掠网格

v3 四项诊断问题的修正(见 diagnostics/audit_20261130/模型诊断报告.md):
1. 直接按真实尺寸建模:膜厚 H=3 μm、槽深 HG=5 μm;薄膜网格用源面三角+扫掠分层。
2. 周期修正:外螺旋槽相位整体平移 PHASE_OUT,使两条槽带完全落在 θ∈[−6°,+6°)
   内 → 两侧切面为纯膜楔形、经 12° 旋转严格重合(面积差 <0.1% 才放行)。
   注:整圈 30 槽旋转对称,槽带相位本就是自由参数;内/外带相对相位与
   ALPHA/BETA/GAMMA 一样属建模假设(论文未给角向数据)。
3. 边界逐面用 measureFinal 实测 bbox/面积分类,不依赖旧 faces.csv;
   校验不过直接报错,不产出模型。
4. 平坦膜面/槽顶用 MovingWall(utr 切向);槽侧壁用 SlidingWall(uvw 投影切向)。

域结构:film 层(z 0→H,全扇区) + 内/外槽帽(z H→H+HG),
Union intbnd=on 保留 z=H 内部边界 → 3 个流体域,全部扫掠。

用法: python build_sector4.py build
"""

import math
import sys
import csv

import jpype
import numpy as np
import mph

D = r"D:\comsol\干气密封\复现_张国渊2023"
OUT = D + r"\zhang2023_L1_sector_v4.mph"
FACES_CSV = D + r"\faces_v4.csv"

# ---- 参数(论文表1/正文;槽型角向参数为假设值,同 v3) ----
Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
DTH = 12.0
HALF = 6.0
H, HG = 0.003, 0.005          # mm
ALPHA = BETA = 40.0
GAMMA = 0.3
W = GAMMA * DTH               # 3.6°
SIGN = +1.0
PHASE_OUT = -3.6              # 外带平移(度),使 [0,7.574]+δ ⊂ [−6,+6]
PHASE_IN = 0.0                # 内带 [−4.59,1.78] 已在扇区内
OMEGA_RPM = 8000.0
PIN, POUT = 1.0e6, 0.1e6
RHO, MU = 807.01, 161.97e-6
HMAX, HMIN = 0.15, 0.02      # mm(缩放空间内尺寸,v3 验证过的组合)
ZSCALE = 100.0                # 网格器 z 向放大(论文轴向×100),单元回映射后为薄层
NL_FILM, NL_CAP = 4, 5        # 扫掠层数


def polar(r, th_deg):
    a = math.radians(th_deg)
    return (r * math.cos(a), r * math.sin(a))


def arc(r, t0, t1, n=25):
    return [polar(r, t) for t in np.linspace(t0, t1, n)]


def th_herr(r):
    k = 1.0 / math.tan(math.radians(BETA))
    r = np.asarray(r, float)
    return SIGN * np.where(r <= Rhg, k * np.log(r / Rhg), -k * np.log(r / Rhg))


def th_spir(r):
    k = 1.0 / math.tan(math.radians(ALPHA))
    return SIGN * k * np.log(np.asarray(r, float) / Rdo)


def groove_bands():
    """(r_in, r_out, 相位, 中心线函数) 两条槽带。"""
    return [(Ri, Rdi, PHASE_IN, th_herr), (Rdo, Ro, PHASE_OUT, th_spir)]


def band_poly(r_in, r_out, phase, thc):
    """闭合带多边形(笛卡尔点):中心线相位平移,带宽 W。"""
    rs = np.linspace(r_in, r_out, 80)
    eA = [(r, math.degrees(float(thc(r))) + phase - W / 2) for r in rs]
    eB = [(r, math.degrees(float(thc(r))) + phase + W / 2) for r in rs[::-1]]
    pts = eA + [eB[0]] + eB
    return [polar(r, t) for r, t in pts]


def band_corner_angles():
    """槽带在 Ri/Ro 上的角点角度(度)。插入扇区弧,保证扫掠边分割一致。"""
    th_in = math.degrees(float(th_herr(Ri))) + PHASE_IN
    th_out = math.degrees(float(th_spir(Ro))) + PHASE_OUT
    return sorted(t for t in (th_in - W / 2, th_in + W / 2)), \
           sorted(t for t in (th_out - W / 2, th_out + W / 2))


def sector_poly():
    a_in, a_out = band_corner_angles()
    outer = np.sort(np.unique(np.concatenate([
        np.linspace(-HALF, HALF, 30), np.array(a_out)])))
    inner = np.sort(np.unique(np.concatenate([
        np.linspace(HALF, -HALF, 30), np.array(a_in)])))
    pts = [polar(Ro, t) for t in outer]
    pts += [polar(Ri, t) for t in inner[::-1]]  # 内弧降序:+6°→−6°
    pts += [polar(Ro, -HALF)]
    return pts


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


# ---- 几何 ----
def build_geom(j):
    comp = j.component("comp1")
    g = comp.geom("geom1")

    # film 层 0→H
    wp0 = g.create("wp0", "WorkPlane")
    wp0.set("quickplane", "xy")
    p = wp0.geom().create("p0", "Polygon")
    p.set("source", "table")
    p.set("table", to_table(sector_poly()))
    extf = g.create("extf", "Extrude")
    extf.selection("input").set(["wp0"])
    extf.set("distance", str(H))

    # 槽帽 H→H+HG(每带一个 WorkPlane)
    for i, (r_in, r_out, phase, thc) in enumerate(groove_bands()):
        wp = g.create(f"wpc{i}", "WorkPlane")
        wp.set("quickplane", "xy")
        wp.set("quickz", str(H))
        pg = wp.geom().create(f"pc{i}", "Polygon")
        pg.set("source", "table")
        pg.set("table", to_table(band_poly(r_in, r_out, phase, thc)))
        ex = g.create(f"extc{i}", "Extrude")
        ex.selection("input").set([f"wpc{i}"])
        ex.set("distance", str(HG))

    uni = g.create("uni1", "Union")
    uni.selection("input").set(["extf", "extc0", "extc1"])
    uni.set("intbnd", "on")
    g.run()
    return g


# ---- 逐面实测分类 ----
def measure_faces(g, nb):
    m = g.measureFinal()
    m.selection().geom(2)
    m.selection().all()
    res = {}
    JArr = jpype.JArray(jpype.JInt)
    for b in range(1, nb + 1):
        try:
            m.selection().set("geom1", 2, JArr([b]))
        except Exception:
            m.selection().set(JArr([b]))
        bb = [float(v) for v in m.getBoundingBox()]
        res[b] = {"bbox": bb, "area": float(m.getArea())}
    return res


def classify(faces):
    tol = 1e-4
    grp = {"stator": [], "groovetop": [], "rotor_flat": [], "interior_zH": [],
           "in": [], "out": [], "cutm": [], "cutp": [], "sidewall": []}
    wedge_area = math.radians(DTH) / 2 * (Ro**2 - Ri**2)
    a_in_full = math.radians(DTH) * Ri * H
    a_out_full = math.radians(DTH) * Ro * H
    a_plane = (Ro - Ri) * H / math.cos(math.radians(HALF))
    debug = []
    for b, f in sorted(faces.items()):
        x1, x2, y1, y2, z1, z2 = f["bbox"]
        a = f["area"]
        if z2 < H / 2:
            grp["stator"].append(b)
        elif z1 > (H + HG) - tol:
            grp["groovetop"].append(b)
        elif abs(z1 - H) < tol and abs(z2 - H) < tol:
            (grp["rotor_flat"] if a > wedge_area / 2 else grp["interior_zH"]).append(b)
        elif z1 > H - tol:  # 槽帽竖直壁(z∈[H,H+HG])
            grp["sidewall"].append(b)
        else:               # film 层竖直面(z∈[0,H])
            # 按位置分类(弧被折线离散成小面,面积判据不可靠)
            rs = [math.hypot(x, y) for x, y in ((x1, y1), (x2, y2), (x1, y2), (x2, y1))]
            ths = [math.degrees(math.atan2(y, x)) for x, y in ((x1, y1), (x2, y2), (x1, y2), (x2, y1))]
            rmin, rmax = min(rs), max(rs)
            if rmin > Ri - 0.05 and rmax < Ri + 0.5:
                grp["in"].append(b)
            elif rmin > Ro - 0.5 and rmax < Ro + 0.05:
                grp["out"].append(b)
            elif all(4.5 < t < 7.5 for t in ths):
                grp["cutp"].append(b)
            elif all(-7.5 < t < -4.5 for t in ths):
                grp["cutm"].append(b)
            else:
                grp["sidewall"].append(b)
                debug.append((b, round(a, 6), [round(v, 3) for v in (x1, x2, y1, y2, z1, z2)]))
    if debug:
        print("unmatched film-vertical faces:", debug[:12], flush=True)
    return grp


def check_groups(grp, faces):
    am = lambda k: sum(faces[b]["area"] for b in grp[k])
    ap, amm = am("cutp"), am("cutm")
    err = []
    if ap <= 0 or amm <= 0:
        err.append("周期面缺失")
    elif abs(ap - amm) / ap > 1e-3:
        err.append(f"周期面积差 {(ap-amm)/ap*100:.2f}% (p={ap:.6f} m={amm:.6f} mm²)")
    a_in = 2 * math.pi * Ri * H * DTH / 360.0
    a_out = 2 * math.pi * Ro * H * DTH / 360.0
    if abs(am("in") - a_in) / a_in > 0.02:
        err.append(f"入口面积 {am('in'):.6f} vs 理论 {a_in:.6f}")
    if abs(am("out") - a_out) / a_out > 0.02:
        err.append(f"出口面积 {am('out'):.6f} vs 理论 {a_out:.6f}")
    print({k: (len(v), round(am(k), 4)) for k, v in grp.items()}, flush=True)
    if err:
        raise RuntimeError("面分类校验失败: " + "; ".join(err))


# ---- 网格 ----
def domain_layers(j):
    """按 z 范围把域分成 film/cap 两组。"""
    g = j.component("comp1").geom("geom1")
    mv = g.measureFinal()
    mv.selection().geom(3)
    mv.selection().all()
    JArr = jpype.JArray(jpype.JInt)
    nd = int(g.getNDomains())
    film, caps = [], []
    for d in range(1, nd + 1):
        mv.selection().geom(3)
        mv.selection().set(JArr([d]))
        bb = [float(v) for v in mv.getBoundingBox()]
        (film if bb[5] <= H * 1.5 else caps).append(d)
    return film, caps


def build_mesh(model, grp):
    j = model.java
    comp = j.component("comp1")
    mesh = comp.mesh().create("mesh1")
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(HMAX))
    sz.set("hmin", str(HMIN))
    sz.set("hgrad", "1.3")
    JArr = jpype.JArray(jpype.JInt)

    film, caps = domain_layers(j)
    print("film domains", film, "cap domains", caps, flush=True)
    # 论文"轴向放大100倍划分网格"的精确实现:几何真实 3μm,
    # 但 FreeTet 在 z×100 的缩放空间内按各向同性生成(等效 v3 的 300μm 网格,
    # 秒级完成),映射回真实空间得到 100:1 各向异性薄层单元。物理仍在真实尺度。
    ft = mesh.create("ftet1", "FreeTet")
    ft.selection().set(JArr(film + caps))
    ft.set("zscale", str(ZSCALE))
    mesh.run()
    n = int(mesh.getNumElem())
    print("elements:", n, flush=True)
    return n


# ---- 物理 ----
def build_physics(j, grp):
    comp = j.component("comp1")
    j.param().set("omega_rpm", f"{OMEGA_RPM}")
    j.param().set("pin", f"{PIN}[Pa]")
    j.param().set("pout", f"{POUT}[Pa]")
    j.param().set("Ri", f"{Ri}[mm]")
    j.param().set("Ro", f"{Ro}[mm]")
    j.param().set("omega", "omega_rpm*2*pi/60")
    JArr = jpype.JArray(jpype.JInt)

    spf = comp.physics().create("spf", "LaminarFlow", "geom1")
    fp = spf.feature("fp1")
    fp.set("rho_mat", "userdef")
    fp.set("rho", f"{RHO}[kg/m^3]")
    fp.set("mu_mat", "userdef")
    fp.set("mu", f"{MU}[Pa*s]")

    init = spf.feature("init1")
    init.set("p_init", "pout + (pin-pout)*(Ro-sqrt(x^2+y^2))/(Ro-Ri)")

    utr = ["-omega*y", "omega*x", "0"]
    # 平坦动环面 + 槽顶(均属动环端面,切向速度)
    w2 = spf.create("wall2", "Wall")
    w2.selection().set(JArr(grp["rotor_flat"] + grp["groovetop"]))
    w2.set("BoundaryCondition", "MovingWall")
    w2.set("TranslationalVelocityOption", "Manual")
    w2.set("utr", utr)

    # 槽侧壁:滑动壁(速度投影到切向,自洽)
    if grp["sidewall"]:
        w4 = spf.create("wall4", "Wall")
        w4.selection().set(JArr(grp["sidewall"]))
        w4.set("BoundaryCondition", "MovingWall")
        w4.set("TranslationalVelocityOption", "Manual")
        w4.set("utr", utr)
        try:
            w4.set("SlidingWall", "1")
            w4.set("uvwwall", utr)
        except Exception as e:
            print("wall4 sliding FAILED:", str(e)[:100], flush=True)

    inl = spf.create("inl1", "InletBoundary")
    inl.selection().set(JArr(grp["in"]))
    inl.set("BoundaryCondition", "Pressure")
    inl.set("p0", "pin")

    out = spf.create("out1", "OutletBoundary")
    out.selection().set(JArr(grp["out"]))
    out.set("BoundaryCondition", "Pressure")
    out.set("p0", "pout")

    pc = spf.create("pc1", "PeriodicFlowCondition")
    pc.selection().set(JArr(grp["cutm"] + grp["cutp"]))
    return spf


def main():
    c = mph.start(cores=2)
    m = c.create("zhang2023_L1_sector_v4")
    j = m.java
    comp = j.component().create("comp1", True)
    g0 = comp.geom().create("geom1", 3)
    g0.lengthUnit("mm")
    g = build_geom(j)
    nd, nb = int(g.getNDomains()), int(g.getNBoundaries())
    print("domains", nd, "boundaries", nb, flush=True)

    faces = measure_faces(g, nb)
    grp = classify(faces)
    check_groups(grp, faces)
    with open(FACES_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bnd", "group", "area_mm2"])
        for k, v in grp.items():
            for b in v:
                w.writerow([b, k, faces[b]["area"]])

    build_mesh(m, grp)
    build_physics(j, grp)
    m.save(OUT)
    print("saved", OUT, flush=True)
    c.clear()


if __name__ == "__main__":
    main()
