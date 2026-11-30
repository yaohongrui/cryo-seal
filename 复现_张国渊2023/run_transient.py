import time
import numpy as np
import mph

OUT = r"D:\comsol\干气密封\复现_张国渊2023\zhang2023_L1_sector_x100_ready.mph"
c = mph.start(cores=2)
m = c.load(OUT)
j = m.java
comp = j.component("comp1")
spf = comp.physics("spf")

# 清掉上次失败留下的解/求解器序列
for t in list(j.sol().tags()):
    j.sol().remove(t)
for t in list(j.study().tags()):
    j.study().remove(t)

# 瞬态研究:0 -> 0.5 s,输出步 0.05 s
std = j.study().create("stdt", "Transient")
step = std.create("time", "Transient")
step.set("tlist", "range(0,0.05,0.5)")
print("study created", flush=True)

t0 = time.time()
try:
    std.run()
    print("SOLVE_OK", flush=True)
except Exception as e:
    print("SOLVE_FAIL:", str(e).replace(chr(10), " ")[:300], flush=True)
print(f"elapsed {time.time()-t0:.0f}s", flush=True)

try:
    p = np.asarray(m.evaluate("p", "Pa"), float)
    print(f"p min={p.min():.4g} max={p.max():.4g}", flush=True)
except Exception as e:
    print("eval fail:", str(e)[:150], flush=True)

m.save(OUT)
c.clear()
print("saved", flush=True)
