"""L1 验证：网格无关性 + 泄漏量

对同一几何重划三档网格（hmax 0.5 / 0.35 / 0.25 mm），各自求解，
输出：单元数、压力范围、全环开启力、全环泄漏量（g/s）。

用法：python validate.py
"""

import importlib.util
import math
import os

import numpy as np
import mph

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "bs2", os.path.join(HERE, "build_sector2.py"))
bs2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bs2)

OUT = bs2.OUT
groups = bs2.face_groups()


def run_case(client, hmax):
    model = client.load(OUT)
    j = model.java
    mesh = j.component("comp1").mesh("mesh1")
    mesh.clearMesh()
    sz = mesh.feature("size")
    sz.set("custom", "on")
    sz.set("hmax", str(hmax))
    sz.set("hmin", "0.05")
    mesh.run()
    nelem = mesh.getNumElem()
    for tag in list(j.study().tags()):
        j.study().remove(tag)
    std = j.study().create("std1")
    std.create("stat", "Stationary")
    j.study("std1").run()

    p = np.asarray(model.evaluate("p", "Pa"), float)
    for tag in list(j.result().numerical().tags()):
        j.result().numerical().remove(tag)
    num = j.result().numerical().create("is1", "IntSurface")

    num.selection().set(groups["bot"])
    num.set("expr", "1")
    a = list(num.getReal()[0])[0]
    num.set("expr", "p")
    fg = list(num.getReal()[0])[0]
    num.set("expr", "p+101325[Pa]")
    fa = list(num.getReal()[0])[0]

    num.selection().set(groups["out"])
    num.set("expr", "spf.rho*(u*nx+v*ny+w*nz)")
    mdot = list(num.getReal()[0])[0]

    print(f"hmax={hmax}: elems={nelem} p=[{p.min():.3g},{p.max():.3g}] Pa "
          f"F_gauge={fg*30:.0f} N F_abs={fa*30:.0f} N leak={mdot*30*1000:.1f} g/s",
          flush=True)
    return dict(hmax=hmax, elems=nelem, pmin=float(p.min()), pmax=float(p.max()),
                F_gauge=fg * 30, F_abs=fa * 30, leak_g_s=mdot * 30 * 1000)


def main():
    client = mph.start(cores=2)
    results = []
    for hmax in (0.5, 0.35, 0.25):
        try:
            results.append(run_case(client, hmax))
        except Exception as e:
            print(f"hmax={hmax} FAILED: {str(e).replace(chr(10), ' ')[:200]}", flush=True)
    print("summary:", results, flush=True)
    client.clear()


if __name__ == "__main__":
    main()
