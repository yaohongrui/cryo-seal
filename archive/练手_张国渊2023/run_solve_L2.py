"""L2 一次性参数扫描(仅用于低 cav_scale)。

注意: 参数扫描默认 pcontinuationmode=no,每个点从零初值独立求解;
cav_scale>=100 很容易 NaN/发散。高 cav_scale 请用 run_seq_L2.py
(上一步解作初值,逐级续算)。
"""

import argparse
import os
import time

import mph


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("--scales", default="0,1,10,30")
    ap.add_argument("--rpm", type=float, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    out = a.out or a.model.replace(".mph", "_solved.mph")
    c = mph.start(cores=2)
    t0 = time.time()
    m = c.load(a.model)
    j = m.java
    if a.rpm is not None:
        j.param().set("omega_rpm", f"{a.rpm}")
    sw = j.study("std1").feature("sw1")
    sw.set("plistarr", [a.scales.replace(",", " ")])
    print("scales:", a.scales, "rpm:", a.rpm, flush=True)
    try:
        m.solve()
    finally:
        m.save(out)
    print("solved+saved", out, "in", round(time.time() - t0, 1), "s", flush=True)
    c.clear()


if __name__ == "__main__":
    main()
