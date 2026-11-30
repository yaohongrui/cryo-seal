"""修补 v4 模型:补 Ri/Ro 参数,使 p_init 表达式可计算。"""
import mph

OUT = r"D:\comsol\干气密封\复现_张国渊2023\zhang2023_L1_sector_v4.mph"
c = mph.start(cores=2)
m = c.load(OUT)
j = m.java
j.param().set("Ri", "45.5[mm]")
j.param().set("Ro", "55.5[mm]")
for t in list(j.sol().tags()):
    j.sol().remove(t)
for t in list(j.study().tags()):
    j.study().remove(t)
m.save(OUT)
print("patched", flush=True)
c.clear()
