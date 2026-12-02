"""L2 两相指标后处理:开启力、压力范围、气相体积分数、泄漏量(式5/6 口径)。"""

import csv
import json
import os

import jpype
import mph

PATM = 101325.0
NSEC = 30
QEXPR = "mm.rho*(u*nx+v*ny+w*nz)"
QEXPR_LIQ = "mm.rhoc*(1-phid)*(u*nx+v*ny+w*nz)"


def load_groups(faces_csv):
    groups = {}
    with open(faces_csv, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            groups.setdefault(r["group"], []).append(int(r["bnd"]))
    return groups


def compute(j, groups, solnum=1):
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)

    def surf(sel, expr):
        n = j.result().numerical().create("is", "IntSurface")
        n.selection().set(jpype.JArray(jpype.JInt)(sel))
        n.set("solnum", str(solnum))
        n.set("expr", expr)
        v = float(list(n.getReal()[0])[0])
        j.result().numerical().remove("is")
        return v

    def vol(kind, expr):
        n = j.result().numerical().create("vv", kind)
        n.selection().geom(3); n.selection().all()
        n.set("solnum", str(solnum))
        n.set("expr", expr)
        v = float(list(n.getReal()[0])[0])
        j.result().numerical().remove("vv")
        return v

    d = {}
    d["F_gauge_N"] = surf(groups["stator"], "p") * NSEC
    d["F_abs_N"] = surf(groups["stator"], f"p+{PATM}[Pa]") * NSEC
    d["p_min_MPa"] = vol("MinVolume", "p") / 1e6
    d["p_max_MPa"] = vol("MaxVolume", "p") / 1e6
    d["phid_max"] = vol("MaxVolume", "phid")
    d["phid_avg"] = vol("AvVolume", "phid")
    d["gas_volume_fraction"] = vol("IntVolume", "phid")

    q_in = surf(groups["in"], QEXPR) * NSEC
    q_out = surf(groups["out"], QEXPR) * NSEC
    d["Q2_g_s"] = abs(q_out) * 1e3
    d["Q_in_g_s"] = q_in * 1e3
    d["mass_balance_rel"] = abs(q_in + q_out) / max(abs(q_in), abs(q_out))

    qp = surf(groups["cutp"], QEXPR) * NSEC
    qm = surf(groups["cutm"], QEXPR) * NSEC
    d["Q1_g_s"] = 0.5 * (abs(qp) + abs(qm)) * 1e3
    d["Q_g_s"] = d["Q1_g_s"] + d["Q2_g_s"]
    d["Q1_pair_sum_g_s"] = (qp + qm) * 1e3

    # 液相密度口径（用于核对“空化区密度低是否拉低 Q”）
    q_out_l = surf(groups["out"], QEXPR_LIQ) * NSEC
    qp_l = surf(groups["cutp"], QEXPR_LIQ) * NSEC
    qm_l = surf(groups["cutm"], QEXPR_LIQ) * NSEC
    d["Q1_liq_g_s"] = 0.5 * (abs(qp_l) + abs(qm_l)) * 1e3
    d["Q2_liq_g_s"] = abs(q_out_l) * 1e3
    return d


def main():
    import argparse

    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="L2 后处理：开启力/压力/φ/泄漏")
    ap.add_argument("model")
    ap.add_argument("--faces", default=os.path.join(here, "zhang2023_L1_sector_v5_faces.csv"))
    ap.add_argument("--solnum", type=int, default=1)
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args()

    c = mph.start(cores=2)
    try:
        m = c.load(a.model)
        d = compute(m.java, load_groups(a.faces), a.solnum)
    finally:
        c.clear()

    if a.json:
        print(json.dumps(d, ensure_ascii=False, indent=2))
    else:
        for k, v in d.items():
            print(f"{k:22s} {v:.6g}")


if __name__ == "__main__":
    main()
