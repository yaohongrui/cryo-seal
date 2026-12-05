"""L1 性能指标后处理:开启力 + 泄漏量(论文式 5/6 口径)+ 质量守恒。

论文式(4)(5)(6)的定义:
  F_o = ∫∫ p r dr dθ                      (对绝对压力积分,全环)
  Q1  = ∫( -h³/(12μr)·∂p/∂θ + r·h·Ω/2 ) dr   (参与润滑的周向流量,含剪切携带项)
  Q2  = π(Ri+Ro)ρ∫ v_r dz                (内外压差侧泄,全环质量流量)
  Q   = Q1 + Q2

本模型的算法(严格等价、不依赖润滑近似):
  - Q1** : 直接取 12° 周期切面上的周向质量通量 ρ∫v_θ dA,×30 即全环。
           润滑近似下 ρ∫₀ʰv_θ dz ≡ -h³/(12μr)∂p/∂θ + rhΩ/2,所以这是式(5)
           在三维 N-S 解上的精确对应量(槽区 h=H+HG 自动包含)。
  - Q2** : 直接取外径边界(含槽口)的质量通量 ρ∫v_r dA,×30。
  - F_o  : 底面 (z=0,静环面) 压力面积分,×30;同时给表压/绝压两种口径。
"""

import csv
import jpype

RHO = 807.01
PATM = 101325.0
NSEC = 30  # 12° 扇区 → 全环 30 份
QEXPR = "spf.rho*(u*nx+v*ny+w*nz)"


def load_groups(faces_csv):
    groups = {}
    with open(faces_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            groups.setdefault(r["group"], []).append(int(r["bnd"]))
    return groups


def compute(j, m, groups):
    """在当前解上算全部指标,返回 dict。"""
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)
    num = j.result().numerical().create("is_l1", "IntSurface")

    def integ(sel, expr):
        num.selection().set(jpype.JArray(jpype.JInt)(sel))
        num.set("expr", expr)
        return float(list(num.getReal()[0])[0])

    d = {}
    # ---- 开启力(全环) ----
    d["F_gauge_N"] = integ(groups["stator"], "p") * NSEC
    d["F_abs_N"] = integ(groups["stator"], f"p+{PATM}[Pa]") * NSEC
    d["A_stator_mm2"] = integ(groups["stator"], "1") * NSEC

    # ---- 质量流量(全环) ----
    q_in = integ(groups["in"], QEXPR) * NSEC
    q_out = integ(groups["out"], QEXPR) * NSEC
    d["Q2_leak_out_kg_s"] = q_out          # 式(6)口径:外径侧泄
    d["Q_in_kg_s"] = q_in
    d["mass_balance_rel"] = abs(q_in + q_out) / max(abs(q_in), abs(q_out))

    # ---- Q1:周期切面周向通量(式5口径) ----
    qp = integ(groups["cutp"], QEXPR) * NSEC
    qm = integ(groups["cutm"], QEXPR) * NSEC
    d["Q1_plus_kg_s"] = qp
    d["Q1_minus_kg_s"] = qm
    d["Q1_pair_sum_kg_s"] = qp + qm
    d["Q1_kg_s"] = 0.5 * (abs(qp) + abs(qm))   # 取两侧平均幅值
    d["Q_total_kg_s"] = d["Q1_kg_s"] + abs(q_out)
    d["Q2_g_s"] = abs(q_out) * 1e3
    d["Q1_g_s"] = d["Q1_kg_s"] * 1e3
    d["Q_g_s"] = d["Q_total_kg_s"] * 1e3
    return d
