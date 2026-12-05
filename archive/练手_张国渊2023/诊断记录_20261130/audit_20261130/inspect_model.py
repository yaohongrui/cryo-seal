"""Read a temporary model copy; do not solve or save the original."""
import hashlib
import json
import pathlib
import shutil
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile

import mph
import numpy as np
import jpype

source = pathlib.Path(sys.argv[1]).resolve()
output = pathlib.Path(sys.argv[2]).resolve()
report = {"source": str(source), "sha256_before": hashlib.sha256(source.read_bytes()).hexdigest()}
with zipfile.ZipFile(source) as z:
    root = ET.fromstring(z.read("dmodel.xml"))
    evidence = []
    for e in root.iter():
        if e.tag in ("PhysicsFeature", "PhysicsProp", "GeomFeature", "MeshFeature", "MeshProblemFeature", "SolverProblemFeature", "Frame"):
            values = {p.get("param"): p.get("value") for p in e.findall("param")}
            values.update({p.get("name"): p.get("value", p.get("valueMatrix")) for p in e.findall("propertyValue")})
            evidence.append({"class": e.tag, "tag": e.get("tag"), "op": e.get("op"), "values": values,
                             "selection": [x.attrib for x in e.findall("selection/explicit")]})
    report["archive_settings"] = evidence

mph.option("session", "stand-alone")
client = mph.start(cores=1)
try:
    with tempfile.TemporaryDirectory(prefix="mph_readonly_", ignore_cleanup_errors=True) as td:
        copy = pathlib.Path(td) / source.name
        shutil.copy2(source, copy)
        model = client.load(str(copy))
        j = model.java
        comp = j.component("comp1")
        geom = comp.geom("geom1")
        mesh = comp.mesh("mesh1")
        report["geometry"] = {"unit": str(geom.lengthUnit()), "domains": int(geom.getNDomains()), "boundaries": int(geom.getNBoundaries())}
        print("LOADED", report["geometry"], flush=True)
        try:
            vertices = np.asarray(mesh.getVertex(), dtype=float)
            report["mesh"] = {"vertex_shape": list(vertices.shape), "min": vertices.min(axis=1).tolist(), "max": vertices.max(axis=1).tolist(), "elements": int(mesh.getNumElem())}
            print("MESH", report["mesh"], flush=True)
        except Exception as e:
            report["mesh_error"] = str(e)
        measure = geom.measureFinal()
        report["measure_methods"] = sorted(set(str(m.getName()) for m in measure.getClass().getMethods()))
        faces = []
        for b in range(1, int(geom.getNBoundaries()) + 1):
            measure.selection().geom(2)
            measure.selection().set(jpype.JArray(jpype.JInt)([b]))
            f = {"id": b}
            for key, method in (("bbox", "getBoundingBox"), ("area", "getArea")):
                try:
                    value = getattr(measure, method)()
                    f[key] = [float(v) for v in value] if key == "bbox" else float(value)
                except Exception as e:
                    f[key + "_error"] = str(e)[:250]
            faces.append(f)
        report["faces"] = faces
        spf = comp.physics("spf")
        report["boundary_selections"] = {tag: [int(x) for x in spf.feature(tag).selection().entities(2)] for tag in ("wallbc1", "wall2", "pc1", "inl1", "out1")}
        for tag in ("wall2", "pc1"):
            f = spf.feature(tag)
            report[tag + "_settings"] = {}
            for p in ("BoundaryCondition", "TranslationalVelocityOption", "utr", "uvwwall", "SlidingWall", "pdiff", "TransformationMethod"):
                try:
                    report[tag + "_settings"][p] = [str(v) for v in f.getStringArray(p)]
                except Exception:
                    try:
                        report[tag + "_settings"][p] = str(f.getString(p))
                    except Exception:
                        pass
        report["initial_pressure"] = str(spf.feature("init1").getString("p_init"))
        client.clear()
finally:
    client.clear()
    report["sha256_after"] = hashlib.sha256(source.read_bytes()).hexdigest()
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print("REPORT", str(output), "UNCHANGED", report["sha256_before"] == report["sha256_after"], flush=True)
