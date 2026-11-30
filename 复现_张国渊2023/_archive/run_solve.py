import sys, time
import mph
OUT = r"D:\comsol\干气密封\复现_张国渊2023\zhang2023_L1_sector_x100_ready.mph"
c = mph.start(cores=2)
m = c.load(OUT)
j = m.java
for t in list(j.sol().tags()):
    j.sol().remove(t)
st = j.study("std1")
t0 = time.time()
try:
    st.run()
    print("SOLVE_OK", flush=True)
except Exception as e:
    print("SOLVE_FAIL:", str(e).replace(chr(10), " ")[:300], flush=True)
print(f"elapsed {time.time()-t0:.0f}s", flush=True)
try:
    p = m.evaluate("p", "Pa")
    import numpy as np
    p = np.asarray(p, float)
    print(f"p min={p.min():.4g} max={p.max():.4g}", flush=True)
except Exception as e:
    print("eval fail", str(e)[:100], flush=True)
m.save(OUT)
c.clear()
print("saved", flush=True)
