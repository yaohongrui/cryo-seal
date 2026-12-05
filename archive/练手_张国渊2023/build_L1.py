"""张国渊 2023 复现 —— L1 建模脚本(真实尺度 3 μm 膜 + zscale=100 网格)

v4 相对 v3 的修正(见 diagnostics/audit_20261130/模型诊断报告.md):
1. 直接按真实尺寸建模:膜厚 H(默认 3 μm)、槽深 HG=5 μm。
2. 周期修正:外螺旋槽相位整体平移 PHASE_OUT,使两条槽带完全落在 θ∈[−6°,+6°)
   内 → 两侧切面为纯膜楔形、经 12° 旋转严格重合(面积差 <0.1% 才放行)。
   注:整圈 30 槽旋转对称,槽带相位本就是自由参数;内/外带相对相位与
   ALPHA/BETA/GAMMA 一样属建模假设(论文未给角向数据)。
3. 边界逐面用 measureFinal 实测 bbox/面积分类,不依赖旧 faces.csv;
   校验不过直接报错,不产出模型。
4. 平坦膜面/槽顶用 MovingWall(utr 切向);槽侧壁用 SlidingWall(uvw 投影切向)。

v5(2026-12-01)修正边界分类缺陷:内外径处的**槽口**(槽帽在 r=Ri/r=Ro 的
竖直薄条,面积 2·R·sin(W/2)·HG)此前被归入 sidewall 当成滑移壁堵死,
现在按半径归入 in/out(压力入口/出口)。槽的另两端(Rdi/Rdo 的封闭端)
仍是壁面。

域结构:film 层(z 0→H,全扇区) + 内/外槽帽(z H→H+HG),
Union intbnd=on 保留 z=H 内部边界 → 3 个流体域,FreeTet zscale=100 划分。

用法:
  python build_sector4.py                       # 默认:v5 基线 3 μm / hmax 0.15
  python build_sector4.py --film 5 --hmax 0.1 --out xxx.mph --rpm 16000
"""

import argparse
import math
import csv
import os

import jpype
import numpy as np
import mph

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(D, "zhang2023_L1_sector_v5.mph")
FACES_CSV = os.path.join(D, "faces_v5.csv")
BUILD_LOG = os.path.join(D, "build_log.csv")

# ---- 参数(论文表1/正文;槽型角向参数为假设值,同 v3) ----
Ri, Rdi, Rdo, Ro, Rhg = 45.5, 49.0, 51.0, 55.5, 47.4
DTH = 12.0
HALF = 6.0
H, HG = 0.003, 0.005          # mm
ALPHA = BETA = 40.0
GAMMA = 0.3
W = GAMMA * DTH               # 3.6°
GRID_T = np.linspace(-HALF, HALF, 30)   # 扇区弧的角度网格(槽口端边共用)
SIGN = +1.0
PHASE_OUT = -3.6              # 外带平移(度):th_spir∈[0,5.77]+PHASE_OUT ⊂ [−5.4,3.97]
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


def _arc_pts(r, t0, t1):
    """沿角度 t0→t1(保持方向,可为降序)的圆弧折线点,与扇区弧共用顶点。"""
    lo, hi = min(t0, t1), max(t0, t1)
    ts = [float(t) for t in GRID_T if lo < t < hi]
    ts.sort(reverse=(t1 < t0))
    return [(r, t) for t in [t0] + ts + [t1]]


def band_poly(r_in, r_out, phase, thc):
    """闭合带多边形(笛卡尔点):中心线相位平移,带宽 W。

    落在 Ri / Ro 的端边必须与扇区弧共用同一套顶点,否则 union 会在槽口留下
    弦/折线不一致的薄楔缝(残条面),槽口就漏不出去。
    """
    rs = np.linspace(r_in, r_out, 80)
    extra = [r for r in (Ri, Ro, Rdi, Rdo) if r_in < r < r_out]
    if extra:
        rs = np.sort(np.concatenate([rs, extra]))
    eA = [(r, math.degrees(float(thc(r))) + phase - W / 2) for r in rs]
    eB = [(r, math.degrees(float(thc(r))) + phase + W / 2) for r in rs[::-1]]
    bridge = _arc_pts(r_out, eA[-1][1], eB[0][1]) if abs(r_out - Ro) < 1e-9 else [eB[0]]
    close = _arc_pts(r_in, eB[-1][1], eA[0][1]) if abs(r_in - Ri) < 1e-9 else []
    pts = eA + bridge + eB + close
    return [polar(r, t) for r, t in pts]


def band_corner_angles():
    """槽带在 Ri/Ro 上的角点角度(度);插入扇区弧,保证弧面分割一致。"""
    th_in = math.degrees(float(th_herr(Ri))) + PHASE_IN
    th_out = math.degrees(float(th_spir(Ro))) + PHASE_OUT
    return sorted(t for t in (th_in - W / 2, th_in + W / 2)),            sorted(t for t in (th_out - W / 2, th_out + W / 2))


def sector_poly():
    """扇区多边形:外弧(GRID_T + 槽口角点) + 内弧(同) + 首点闭合。"""
    a_in, a_out = band_corner_angles()
    outer = np.sort(np.unique(np.concatenate([GRID_T, np.array(a_out)])))
    inner = np.sort(np.unique(np.concatenate([GRID_T, np.array(a_in)])))
    pts = [polar(Ro, t) for t in outer]
    pts += [polar(Ri, t) for t in inner[::-1]]
    pts += [polar(Ro, outer[0])]
    return pts


def to_table(pts):
    return [[float(x), float(y)] for x, y in pts]


# ---- 几何 ----
def build_geom(j):
    comp = j.component("comp1")
    g = comp.geom("geom1")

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

    prism("f", sector_poly(), 0.0, H)                       # film 0→H
    for i, (r_in, r_out, phase, thc) in enumerate(groove_bands()):
        prism(f"c{i}", band_poly(r_in, r_out, phase, thc), H, HG)   # 槽帽 H→H+HG

    uni = g.create("uni1", "Union")
    uni.selection("input").set(["ex_f", "ex_c0", "ex_c1"])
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


def add_centroids(j, faces):
    """给 measure_faces 的结果补上面质心 xy(网格上 ∫x dA / A,几何面坐标不可靠)。

    bbox 角点求半径对斜向小面误差可达 0.02 mm(扇区边缘尤其),这是 v4
    把内径槽口误划为 sidewall 的直接原因;面积分质心是精确的。
    """
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)
    for t in list(j.result().dataset().tags()):
        j.result().dataset().remove(t)
    ds = j.result().dataset().create("msh1", "Mesh")
    try:
        ds.set("mesh", "mesh1")
    except Exception as e:
        print("dataset mesh set skipped:", str(e)[:80], flush=True)
    num = j.result().numerical().create("cm1", "IntSurface")
    num.set("data", "msh1")
    JArr = jpype.JArray(jpype.JInt)
    for b, f in faces.items():
        num.selection().set(JArr([b]))
        vals = {}
        for e in ("1", "x", "y", "nx", "ny"):
            num.set("expr", e)
            vals[e] = float(list(num.getReal()[0])[0])   # SI: m², m³
        a_m2 = vals["1"]
        f["area_m2"] = a_m2
        f["xc"] = vals["x"] / a_m2 * 1e3                # → mm
        f["yc"] = vals["y"] / a_m2 * 1e3
        f["nx"] = vals["nx"] / a_m2                     # 单位外法向
        f["ny"] = vals["ny"] / a_m2
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)
    for t in list(j.result().dataset().tags()):
        j.result().dataset().remove(t)
    return faces


def classify(faces):
    tol = 1e-4
    grp = {"stator": [], "groovetop": [], "rotor_flat": [], "interior_zH": [],
           "in": [], "out": [], "cutm": [], "cutp": [], "sidewall": []}
    wedge_area = math.radians(DTH) / 2 * (Ro**2 - Ri**2)
    debug = []
    for b, f in sorted(faces.items()):
        x1, x2, y1, y2, z1, z2 = f["bbox"]
        a = f["area"]
        rc = math.hypot(f["xc"], f["yc"])          # 面积加权质心的半径
        thc = math.degrees(math.atan2(f["yc"], f["xc"]))
        nrad = (f["nx"] * f["xc"] + f["ny"] * f["yc"]) / max(rc, 1e-12)  # n·e_r
        at_ri = abs(rc - Ri) < 0.05 and nrad < -0.7   # 内径面(法向朝轴)
        at_ro = abs(rc - Ro) < 0.05 and nrad > 0.7    # 外径面(法向朝外)
        if z2 < H / 2:
            grp["stator"].append(b)
        elif z1 > (H + HG) - tol:
            grp["groovetop"].append(b)
        elif abs(z1 - H) < tol and abs(z2 - H) < tol:
            (grp["rotor_flat"] if a > wedge_area / 2 else grp["interior_zH"]).append(b)
        elif z1 > H - tol:  # 槽帽竖直面(z∈[H,H+HG])
            if at_ri:       # 内径槽口 → 入口
                grp["in"].append(b)
            elif at_ro:     # 外径槽口 → 出口
                grp["out"].append(b)
            else:           # 槽的封闭端(Rdi/Rdo)+ 槽侧壁
                grp["sidewall"].append(b)
        else:               # film 层竖直面(z∈[0,H]): 只有内/外弧和两条周期切面
            if at_ri:
                grp["in"].append(b)
            elif at_ro:
                grp["out"].append(b)
            elif 4.5 < thc < 7.5:
                grp["cutp"].append(b)
            elif -7.5 < thc < -4.5:
                grp["cutm"].append(b)
            else:
                grp["sidewall"].append(b)
                debug.append((b, round(a, 6), round(rc, 4), round(thc, 2)))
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
    # 入口/出口面积 = 膜层整圈条带 + 槽帽在 Ri/Ro 处的槽口(弧长 × HG)
    a_in = 2 * math.pi * Ri * H * DTH / 360.0 + math.radians(W) * Ri * HG
    a_out = 2 * math.pi * Ro * H * DTH / 360.0 + math.radians(W) * Ro * HG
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


def build_mesh(model):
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


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description="张国渊2023 L1 建模")
    ap.add_argument("--film", type=float, default=3.0, help="液膜厚度 μm(默认 3)")
    ap.add_argument("--hmax", type=float, default=0.15, help="网格 hmax mm(默认 0.15)")
    ap.add_argument("--hmin", type=float, default=0.02, help="网格 hmin mm(默认 0.02)")
    ap.add_argument("--rpm", type=float, default=8000.0, help="建模转速 r/min(默认 8000)")
    ap.add_argument("--out", default=None, help="输出 mph 路径")
    return ap.parse_args(argv)


def set_case(film_um, hmax, hmin, rpm, out, faces_csv):
    global H, HMAX, HMIN, OMEGA_RPM, OUT, FACES_CSV
    H = film_um / 1000.0
    HMAX, HMIN = hmax, hmin
    OMEGA_RPM = rpm
    OUT = out
    FACES_CSV = faces_csv


def default_paths(film_um, hmax):
    tag = "v5" if abs(film_um - 3.0) < 1e-9 and abs(hmax - 0.15) < 1e-9 else \
        f"h{film_um:g}um_hmax{hmax:g}"
    return os.path.join(D, f"zhang2023_L1_sector_{tag}.mph"), os.path.join(D, f"faces_{tag}.csv")


def main(argv=None):
    args = parse_args(argv)
    out, faces_csv = default_paths(args.film, args.hmax)
    out = args.out or out
    # 统一命名:<model>_faces.csv,供 run_solve_L1.py / l1_metrics.py 直接读取
    faces_csv = os.path.splitext(out)[0] + "_faces.csv"
    set_case(args.film, args.hmax, args.hmin, args.rpm, out, faces_csv)
    print(f"case: film={args.film} μm  hmax={args.hmax} hmin={args.hmin} "
          f"rpm={args.rpm}  out={OUT}", flush=True)

    c = mph.start(cores=2)
    m = c.create("zhang2023_L1_sector")
    j = m.java
    comp = j.component().create("comp1", True)
    g0 = comp.geom().create("geom1", 3)
    g0.lengthUnit("mm")
    g = build_geom(j)
    nd, nb = int(g.getNDomains()), int(g.getNBoundaries())
    print("domains", nd, "boundaries", nb, flush=True)

    faces = measure_faces(g, nb)
    # 先划网格:面质心靠网格上的 ∫x dA 得到(几何 bbox 对斜向小面不准)
    n = build_mesh(m)
    add_centroids(j, faces)
    grp = classify(faces)
    with open(FACES_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bnd", "group", "area_mm2"])
        for k, v in grp.items():
            for b in v:
                w.writerow([b, k, faces[b]["area"]])
    dbg = FACES_CSV.replace(".csv", "_debug.csv")
    with open(dbg, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["bnd", "group", "area_mm2", "rc_mm", "theta_deg", "z1", "z2",
                    "x1", "x2", "y1", "y2", "nrad"])
        gmap = {b: k for k, v in grp.items() for b in v}
        for b, ff in sorted(faces.items()):
            w.writerow([b, gmap.get(b, ""), round(ff["area"], 6),
                        round(math.hypot(ff["xc"], ff["yc"]), 4),
                        round(math.degrees(math.atan2(ff["yc"], ff["xc"])), 3),
                        round(ff["bbox"][4], 5), round(ff["bbox"][5], 5),
                        round(ff["bbox"][0], 4), round(ff["bbox"][1], 4),
                        round(ff["bbox"][2], 4), round(ff["bbox"][3], 4),
                        round((ff["nx"] * ff["xc"] + ff["ny"] * ff["yc"])
                              / max(math.hypot(ff["xc"], ff["yc"]), 1e-12), 3)])
    for k in ("in", "out"):
        big = sorted(((faces[b]["area"], b) for b in grp[k]), reverse=True)[:5]
        print(f"{k} 最大面:", [(b, round(a, 6)) for a, b in big], flush=True)
    tot = sum(ff["area"] for ff in faces.values())
    print("total face area", round(tot, 4), flush=True)
    for a, b, gg in sorted(((faces[b]["area"], b, gmap0) for b, gmap0 in
                            ((bb, {q: k for k, v in grp.items() for q in v}.get(bb, "?"))
                             for bb in faces)), reverse=True)[:10]:
        print(f"  bnd {b} area {a:.4f} {gg}", flush=True)
    check_groups(grp, faces)

    build_physics(j, grp)
    m.save(OUT)
    new = not os.path.exists(BUILD_LOG)
    with open(BUILD_LOG, "a", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["model", "film_um", "hmax_mm", "hmin_mm", "rpm", "elems"])
        w.writerow([OUT, args.film, args.hmax, args.hmin, args.rpm, n])
    print("saved", OUT, "elements", n, flush=True)
    c.clear()


if __name__ == "__main__":
    main()
