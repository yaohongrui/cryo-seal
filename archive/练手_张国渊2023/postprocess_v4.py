"""v4 后处理:质量守恒 + 开启力(表压/绝压)。加载已保存的 8000rpm 解。"""
import csv
import math
import os
import jpype
import numpy as np
import mph

D = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(D, "zhang2023_L1_sector_v4.mph")
LOG = os.path.join(D, "solve_v4_log.txt")

c = mph.start(cores=2)
j = c.load(OUT).java
JArr = jpype.JArray(jpype.JInt)
m = c.models()[0]

groups = {}
for r in csv.DictReader(open(os.path.join(D, "faces_v4.csv"), encoding="utf-8")):
    groups.setdefault(r["group"], []).append(int(r["bnd"]))

for t in list(j.result().numerical().tags()):
    j.result().numerical().remove(t)
num = j.result().numerical().create("is1", "IntSurface")

def integ(sel, expr):
    num.selection().set(JArr(sel))
    num.set("expr", expr)
    return float(list(num.getReal()[0])[0])

lines = []
lines.append(f"opening_force_gauge_sector_N={integ(groups['stator'], 'p'):.3f}")
lines.append(f"opening_force_abs_sector_N={integ(groups['stator'], 'p+101325[Pa]'):.3f}")
# 质量流量:rho*(u·n),nx/ny/nz 为边界外法向
qexpr = "spf.rho*(u*nx+v*ny+w*nz)"
qin = integ(groups["in"], qexpr)
qout = integ(groups["out"], qexpr)
lines.append(f"mass_flux_in_kg_s={qin:.6e}")
lines.append(f"mass_flux_out_kg_s={qout:.6e}")
lines.append(f"mass_balance_rel={(qin+qout)/max(abs(qin),abs(qout)):.4f}")
# 周期两侧法向通量
qc = integ(groups["cutm"] + groups["cutp"], qexpr)
lines.append(f"mass_flux_periodic_pair_kg_s={qc:.6e}")

with open(LOG, "a", encoding="utf-8") as f:
    for ln in lines:
        print(ln, flush=True)
        f.write("[post] " + ln + "\n")
c.clear()
