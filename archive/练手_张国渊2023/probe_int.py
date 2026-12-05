import os
import jpype, mph
D = os.path.dirname(os.path.abspath(__file__))
c = mph.start(cores=2); m = c.load(os.path.join(D, "zhang2023_L1_sector_v4.mph")); j = m.java
JArr = jpype.JArray(jpype.JInt)
print("datasets:", list(j.result().dataset().tags()), flush=True)
ds = j.result().dataset().create("msh1", "Mesh")
num = j.result().numerical().create("cm1", "IntSurface")
for data in ["dset1", "msh1"]:
    num.set("data", data)
    for b in [3, 1, 2]:
        num.selection().set(JArr([b]))
        row = []
        for e in ("1", "x", "y", "z", "nx"):
            num.set("expr", e)
            try:
                row.append(f"{e}={float(list(num.getReal()[0])[0]):.6g}")
            except Exception as ex:
                row.append(f"{e}=ERR {str(ex)[:40]}")
        print(data, "bnd", b, " ".join(row), flush=True)
c.clear()
