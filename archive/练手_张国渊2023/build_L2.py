"""张国渊 2023 复现 —— L2 两相空化建模脚本(在 L1 v5 几何/网格上换物理场)

L2 目标:用 COMSOL 的 Mixture Model (LaminarMixtureModel) + 式(7)质量源,
复现论文的液氮空化两相流,看:
  1) 负压是否被截断在 P_sat 附近;
  2) 开启力是否从 L1 的 ~1300 N 回升到论文 ~2050 N;
  3) 气相体积分数分布是否出现在槽区/外径。

实现要点
--------
* 连续相 = 液氮(rho_c=807.01, mu_c=161.97e-6),离散相 = 氮气气泡
  (rho_d 按 P_sat/T 理想气体 17.35 kg/m3, mu_d=5e-6)。
* 混合物黏度：论文式(3) 是线性混合 mu_m = alpha*mu_v + (1-alpha)*mu_l，
  但直接实现时空化区接近无黏，cav_scale>=100 会在外径/槽缘 NaN。因此默认用
  Krieger(mp1.phimax=0.95) 作数值正则化;--visc linear 可切到论文式(3)做对比
  (通常只能算到 cav_scale≈30)。
* 论文式(7)(MinerU 解析版原文):
    psi = 12*sig*phi*T~ / ((2*dP~ - sig*T~)*d)
          * sqrt(M/(2*pi*R)) * |P_sat(Tf)-P| / sqrt(Tf)
  phi = 气泡质量分数 = phid*rho_d/rho_m; d = 气泡/相界面直径。
  COMSOL Mass Transfer 的 mdc 定义为"离散相->连续相"的质量传递率,
  故空化(连续相->离散相)取 mdc = -cav_scale*psi。
* 论文式(7)只给 |P_sat-P| 的幅值;Fluent 中按 P<P_sat 蒸发、P>P_sat 凝聚
  分支施加。这里用带符号的 (P_sat-P)(等效于两个分支),并在文档中注明。
* sigma(修正系数)、d、dP~(平均压力梯度)论文未给数值,取可标定的假设值;
  直接按这些值算出的 psi_max 约 0.02 kg/(m3*s),比把液膜在 1e-3 s 内
  汽化所需量级小约 5 个数量级,phid 会停在 1e-4。因此把式(7)前置系数
  整体吸收进 cav_scale,以"出现稳定空化分支且开启力与论文同量级"
  标定为 cav_scale = 150(这是 L2 最大不确定来源)。
* 空化多解:cav_scale 100–170 在空化分支,170→180 跳回"无空化"平凡解
  (开启力 1821→1267 N);高 cav_scale 必须用 run_seq_L2.py 逐级单点续算,
  不要用一次性参数扫描。

用法
----
  python build_L2.py --base zhang2023_L1_sector_v5.mph \\
      --rpm 8000 --cav-scale 150 --visc krieger --out zhang2023_L2_mix_v3.mph
  python run_seq_L2.py zhang2023_L2_mix_v3.mph --scales 0,1,3,10,30,100,120,150 --out zhang2023_L2_seq.mph
"""

import argparse
import csv
import os

import mph

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- 液氮/氮气物性(论文表 1 + 假设;温度 -180 ℃) ----
RHO_L = 807.01          # kg/m3  液氮
MU_L = 161.97e-6        # Pa*s
T_FILM = 93.15          # K      -180 ℃
P_SAT = 0.48e6          # Pa     论文图 5,-180 ℃ 液氮饱和压力
RHO_V = 17.35           # kg/m3  P_sat, T_film 下 N2 理想气体密度
MU_V = 5.0e-6           # Pa*s   氮气黏度量级
M_N2 = 0.028            # kg/mol
R_GAS = 8.314           # J/(mol*K)
D_INT = 1.0e-6          # m      相界面/气泡直径(论文未给,假设 1 μm)
SIGMA_CORR = 1.0        # -      式(7) 修正系数(假设 1)
DP_BAR = 9.0e7          # Pa/m   平均压力梯度(由 L1 压差/径向跨度估算)
SEED_PHID = 1.0e-3      # -      初始气泡体积分数(式(7)与 phi 成正比,需种子)


def read_faces(path):
    grp = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            grp.setdefault(row["group"], []).append(int(row["bnd"]))
    return grp


def build(base, out, rpm, seed, tfilm, psat, dint, sigma, dpbar, cav_scale,
          visc="krieger"):
    c = mph.start(cores=2)
    import jpype
    jarr = jpype.JArray(jpype.JInt)
    m = c.load(base)
    j = m.java
    comp = j.component("comp1")

    # 清空旧物理场/研究/解,保留几何+网格
    for t in list(comp.physics().tags()):
        comp.physics().remove(t)
    for t in list(j.study().tags()):
        j.study().remove(t)
    for t in list(j.sol().tags()):
        j.sol().remove(t)

    # 参数
    prm = {
        "Tfilm": f"{tfilm}[K]",
        "Psat": f"{psat}[Pa]",
        "dint": f"{dint}[m]",
        "sigc": f"{sigma}",
        "dPbar": f"{dpbar}[Pa/m]",
        "Mmol": f"{M_N2}[kg/mol]",
        "Rgas": f"{R_GAS}[J/(mol*K)]",
        "rhod_gas": f"{RHO_V}[kg/m^3]",
        "mud_gas": f"{MU_V}[Pa*s]",
        "cav_scale": f"{cav_scale}",
        "seed_phid": f"{seed}",
        "omega_rpm": f"{rpm}",
        "omega": "omega_rpm*2*pi/60",
        "pin": "1.0[MPa]",
        "pout": "0.1[MPa]",
        "Ri": "45.5[mm]",
        "Ro": "55.5[mm]",
    }
    for k, v in prm.items():
        j.param().set(k, v)

    faces_path = os.path.splitext(base)[0] + "_faces.csv"
    grp = read_faces(faces_path)

    # 式(7)质量源(带符号),写成组件变量便于阅读/后处理
    var = comp.variable().create("var_cav")
    # phid 限幅,避免式(7) 的 phi 自催化导致数值发散
    var.set("phid_s", "max(min(phid,0.9),1e-8)")
    var.set("phi_g", "phid_s*rhod_gas/mm.rho")
    var.set("Kcav", "12*sigc*Tfilm/((2*dPbar-sigc*Tfilm)*dint)"
                     "*sqrt(Mmol/(2*pi*Rgas))/sqrt(Tfilm)")
    # 蒸发(p<Psat)按 (1-phid/phimax) 饱和;凝聚(p>Psat)按 phi 线性
    var.set("psi_eq7", "Kcav*phi_g*(Psat-p)")
    var.set("psi_lim", "if(p<Psat, psi_eq7*(1-phid_s/phimax), psi_eq7)")
    var.set("B_gas", "phid")  # 气相体积分数(混合物模型 phid 即气泡体积分数)

    # ---- Mixture Model, Laminar Flow ----
    mm = comp.physics().create("mm", "LaminarMixtureModel", "geom1")
    mp = mm.feature("mp1")
    mp.set("rhoc_mat", "userdef"); mp.set("rhoc", f"{RHO_L}[kg/m^3]")
    mp.set("muc_mat", "userdef");  mp.set("muc", f"{MU_L}[Pa*s]")
    mp.set("rhod_mat", "userdef"); mp.set("rhod", f"{RHO_V}[kg/m^3]")
    mp.set("mud_mat", "userdef");  mp.set("mud", f"{MU_V}[Pa*s]")
    mp.set("diam", f"{D_INT}[m]")
    j.param().set("phimax", "0.95")   # 源项限幅
    if visc == "linear":
        # 论文式(3): mu_m = alpha*mu_v + (1-alpha)*mu_l
        mp.set("MixtureViscosityModel", "userdef")
        mp.set("mu", f"phid*{MU_V}[Pa*s]+(1-phid)*{MU_L}[Pa*s]")
    elif visc == "krieger":
        # 数值正则化: 报告中的结果用 phimax=0.95
        mp.set("MixtureViscosityModel", "KriegerType")
        mp.set("phimax", "0.95")
    else:
        raise ValueError(f"unknown viscosity model: {visc}")

    # 初值
    init = mm.feature("init1")
    init.set("p", "pout + (pin-pout)*(Ro-sqrt(x^2+y^2))/(Ro-Ri)")
    init.set("phid", "seed_phid")

    # 动环面 + 槽顶:MovingWall,切向速度
    utr = ["-omega*y", "omega*x", "0"]
    w2 = mm.create("wall2", "WallBC")
    w2.selection().set(jarr(grp["rotor_flat"] + grp["groovetop"]))
    w2.set("MixtureBoundaryCondition", "MovingWall")
    w2.set("TranslationalVelocityOption", "Manual")
    w2.set("utr", utr)

    # 槽侧壁:滑动壁
    if grp.get("sidewall"):
        w4 = mm.create("wall4", "WallBC")
        w4.selection().set(jarr(grp["sidewall"]))
        w4.set("MixtureBoundaryCondition", "MovingWall")
        w4.set("TranslationalVelocityOption", "Manual")
        w4.set("utr", utr)
        try:
            w4.set("SlidingWall", "1"); w4.set("uvwwall", utr)
        except Exception as e:
            print("sliding wall warn:", str(e)[:80], flush=True)

    inl = mm.create("inl1", "InletBoundary")
    inl.selection().set(jarr(grp["in"]))
    inl.set("MixtureBoundaryCondition", "Pressure")
    inl.set("p0", "pin")

    outb = mm.create("out1", "OutletBoundary")
    outb.selection().set(jarr(grp["out"]))
    outb.set("MixtureBoundaryCondition", "Pressure")
    outb.set("p0", "pout")

    pc = mm.create("pc1", "PeriodicFlowCondition")
    pc.selection().set(jarr(grp["cutm"] + grp["cutp"]))

    # 式(7)空化质量源:连续相->离散相,故 mdc = -cav_scale*psi
    mt = mm.create("mt1", "MassTransfer")
    mt.selection().all()          # 新建域节点默认不选域,必须显式全选
    mt.set("MassTransferModel", "userdef")
    mt.set("mdc", "-cav_scale*psi_lim")

    # 稳态 + cav_scale 参数扫描(续算用)
    std = j.study().create("std1")
    st = std.create("stat", "Stationary")
    sw = std.create("sw1", "Parametric")
    sw.set("pname", ["cav_scale"])
    sw.set("plistarr", ["0 1 10 30"])   # 高 cav_scale 用 run_seq_L2.py,一次扫会崩
    sw.set("punit", ["1"])

    m.save(out)
    print("saved", out, flush=True)
    print("elements", int(comp.mesh("mesh1").getNumElem()), flush=True)
    print("physics", [str(x) for x in comp.physics().tags()], flush=True)
    c.clear()


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description="张国渊2023 L2 两相空化建模")
    ap.add_argument("--base", default=os.path.join(HERE, "zhang2023_L1_sector_v5.mph"))
    ap.add_argument("--out", default=os.path.join(HERE, "zhang2023_L2_mix_v1.mph"))
    ap.add_argument("--rpm", type=float, default=8000.0)
    ap.add_argument("--seed", type=float, default=SEED_PHID)
    ap.add_argument("--tfilm", type=float, default=T_FILM)
    ap.add_argument("--psat", type=float, default=P_SAT)
    ap.add_argument("--dint", type=float, default=D_INT)
    ap.add_argument("--sigma", type=float, default=SIGMA_CORR)
    ap.add_argument("--dpbar", type=float, default=DP_BAR)
    ap.add_argument("--cav-scale", type=float, default=150.0)
    ap.add_argument("--visc", choices=["linear", "krieger"], default="krieger",
                    help="混合物黏度: krieger=φmax0.95 正则化(默认,可复现报告), linear=论文式(3)(高 cav_scale 会 NaN)")
    return ap.parse_args(argv)


if __name__ == "__main__":
    a = parse_args()
    build(a.base, a.out, a.rpm, a.seed, a.tfilm, a.psat,
          a.dint, a.sigma, a.dpbar, a.cav_scale, a.visc)
