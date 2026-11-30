"""小探针:测试 WorkPlane z 偏移属性与分层拉伸,1 分钟内完成。"""
import mph, jpype

c = mph.start(cores=1)
m = c.create("probe")
j = m.java
comp = j.component().create("comp1", True)
g = comp.geom().create("geom1", 3)
g.lengthUnit("mm")

wp = g.create("wp", "WorkPlane")
wp.set("quickplane", "xy")
JArr = jpype.JArray(jpype.JInt)
for prop in ("quickz", "z", "planepos", "posz"):
    try:
        wp.set(prop, "0.005")
        print("WP-PROP-OK", prop, flush=True)
        break
    except Exception as e:
        print("WP-PROP-FAIL", prop, str(e)[:80], flush=True)

pg = wp.geom().create("p", "Polygon")
pg.set("source", "table")
pg.set("table", [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
ex = g.create("ex", "Extrude")
ex.selection("input").set(["wp"])
ex.set("distance", "0.003")
g.run()
bb = None
try:
    mv = g.measureFinal()
    mv.selection().geom(3); mv.selection().all()
    bb = [float(v) for v in mv.getBoundingBox()]
except Exception:
    pass
print("DOM", g.getNDomains(), "BB", bb, flush=True)
c.clear()
