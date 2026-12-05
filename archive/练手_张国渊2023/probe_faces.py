"""诊断:重建几何(不划网格),逐个打印 r≈Ri / r≈Ro 的竖直面 bbox+面积,核对槽口分类。"""
import math
import os
import mph
import jpype

import build_L1 as B

B.set_case(3.0, 0.15, 0.02, 8000.0,
           os.path.join(B.D, "probe.mph"), os.path.join(B.D, "probe_faces.csv"))
c = mph.start(cores=2)
m = c.create("probe")
j = m.java
comp = j.component().create("comp1", True)
g0 = comp.geom().create("geom1", 3)
g0.lengthUnit("mm")
g = B.build_geom(j)
nb = int(g.getNBoundaries())
print("boundaries", nb, flush=True)
faces = B.measure_faces(g, nb)
grp = B.classify(faces)

Ri, Ro, H = B.Ri, B.Ro, B.H
print("\n=== 所有 z1 > H-tol 的竖直面(r 在 Ri/Ro 附近或大面) ===", flush=True)
for b, f in sorted(faces.items()):
    x1, x2, y1, y2, z1, z2 = f["bbox"]
    rs = [math.hypot(x, y) for x, y in ((x1, y1), (x2, y2), (x1, y2), (x2, y1))]
    a = f["area"]
    if a > 0.005 and z1 > -1e-9:
        tag = [k for k, v in grp.items() if b in v]
        print(f"bnd={b:4d} area={a:.5f} r=[{min(rs):.3f},{max(rs):.3f}] "
              f"z=[{z1:.5f},{z2:.5f}] -> {tag}", flush=True)

am = lambda k: sum(faces[b]["area"] for b in grp[k])
chord = 2 * math.sin(math.radians(B.W / 2))
print("\nsummary:", {k: (len(v), round(am(k), 5)) for k, v in grp.items()}, flush=True)
print("theory in", round(2 * math.pi * Ri * H * B.DTH / 360 + chord * Ri * B.HG, 5),
      "out", round(2 * math.pi * Ro * H * B.DTH / 360 + chord * Ro * B.HG, 5), flush=True)
c.clear()
