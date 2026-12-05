"""L2 逐级求解:每个 cav_scale 单点稳态,用上一步解作初值,逐步保存。

用法:
  python3 run_seq_L2.py base.mph --scales 0,1,3,10 --out out.mph
"""

import argparse
import time

import mph


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("--scales", default="0,1,3,10")
    ap.add_argument("--rpm", type=float, default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()

    out = a.out or a.model.replace(".mph", "_seq.mph")
    c = mph.start(cores=2)
    m = c.load(a.model)
    j = m.java
    if a.rpm is not None:
        j.param().set("omega_rpm", f"{a.rpm}")

    st = j.study("std1").feature("stat")
    sw = j.study("std1").feature("sw1")

    for k, s in enumerate(a.scales.split(",")):
        s = s.strip()
        t0 = time.time()
        j.param().set("cav_scale", s)
        sw.set("plistarr", [s])
        if k > 0:
            st.set("initmethod", "sol")
            st.set("initsol", "sol1")
            st.set("solnum", "1")
        print(f"[{k}] cav_scale={s} start", flush=True)
        try:
            m.solve()
        except Exception as e:
            print(f"[{k}] cav_scale={s} FAILED: {str(e).splitlines()[0]}", flush=True)
            raise
        m.save(out)
        m.save(out.replace(".mph", f"_s{s}.mph"))
        print(f"[{k}] cav_scale={s} ok in {time.time()-t0:.0f}s -> {out}", flush=True)

    c.clear()


if __name__ == "__main__":
    main()
