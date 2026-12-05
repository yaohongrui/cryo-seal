#!/usr/bin/env python3
"""P3: Single-phase LH2 + Energy equation + Viscous dissipation + 2D (p, T) property tables.

Continues from P2 solution (p2_sector_h6_a15_coarse.mph) via initmethod=sol.

Outputs:
  - results/p3_energy.csv
  - results/p3_temp_field.png
  - results/p3_sector_h6_a15.mph (gitignored)
"""

import csv
import time
from pathlib import Path

import jpype
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mph
import numpy as np

from build_geometry import RI, RO, NG, measure_and_classify_faces, get_mem_rss_gb
from solve_p2 import PATM, T_IN, FILM_UM, RHO_LH2, extract_metrics

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def add_liquid_interpolation(comp):
    """Load 2D (p, T) liquid property table into COMSOL Interpolation node."""
    fn = comp.func().create("int_liq", "Interpolation")
    fn.set("source", "file")
    fn.set("filename", str(DATA_DIR / "物性_LH2_液相_2D.csv"))
    fn.set("struct", "spreadsheet")
    fn.set("nargs", "2")
    fn.set("funcs", [["rho_l", "1"], ["mu_l", "2"], ["k_l", "3"], ["cp_l", "4"]])
    fn.set("interp", "linear")
    fn.set("extrap", "const")
    fn.set("argunit", ["Pa", "K"])
    fn.set("fununit", ["kg/m^3", "Pa*s", "W/(m*K)", "J/(kg*K)"])
    fn.importData()
    return fn


def setup_p3_physics(j, grp):
    comp = j.component("comp1")
    j.param().set("T_in", f"{T_IN}[K]")
    add_liquid_interpolation(comp)

    # Update spf viscosity to (p_abs, T)-dependent mu_l; keep rho constant for incompressible SST stability
    spf = comp.physics("spf")
    fp = spf.feature("fp1")
    p_abs_expr = f"p+{PATM}[Pa]"
    fp.set("rho_mat", "userdef")
    fp.set("rho", f"{RHO_LH2}[kg/m^3]")
    fp.set("mu_mat", "userdef")
    fp.set("mu", f"mu_l({p_abs_expr},T)")

    # Add HeatTransferInFluids
    ht = comp.physics().create("ht", "HeatTransferInFluids", "geom1")
    ht.feature("init1").set("Tinit", "T_in")

    fluid1 = ht.feature("fluid1")
    fluid1.set("k_mat", "userdef")
    fluid1.set("k", f"k_l({p_abs_expr},T)")
    fluid1.set("Cp_mat", "userdef")
    fluid1.set("Cp", f"cp_l({p_abs_expr},T)")
    fluid1.set("rho_mat", "userdef")
    fluid1.set("rho", f"{RHO_LH2}[kg/m^3]")

    JArr = jpype.JArray(jpype.JInt)
    tb = ht.create("temp1", "TemperatureBoundary")
    tb.selection().set(JArr(grp["in"]))
    tb.set("T0", "T_in")

    ofl = ht.create("ofl1", "ConvectiveOutflow")
    ofl.selection().set(JArr(grp["out"]))

    pc_ht = ht.create("pc_ht1", "PeriodicHeat")
    pc_ht.selection().set(JArr(grp["cutm"] + grp["cutp"]))

    # NonIsothermalFlow multiphysics coupling (with viscous dissipation from spf.Qvd)
    nitf = comp.multiphysics().create("nitf1", "NonIsothermalFlow", "geom1")
    nitf.set("includeViscousDissipation", "1")
    nitf.set("Qvd_src", "root.comp1.spf.Qvd")
    return ht, nitf


def solve_with_p2_init(j):
    """Create std2 continuing from P2's sol1 via initmethod=sol on the study step."""
    std2 = j.study().create("std2")
    st = std2.create("stat", "Stationary")
    st.set("initmethod", "sol")
    st.set("initsol", "sol1")
    st.set("solnum", "1")
    std2.run()
    return [str(s) for s in j.sol().tags()][-1]


def extract_p3_metrics(j, grp, dset_tag: str):
    # First update datasets/metrics on the new dset
    for t in list(j.result().numerical().tags()):
        j.result().numerical().remove(t)
    JArr = jpype.JArray(jpype.JInt)

    def eval_surf(op_type, sel, expr):
        tag = f"tmp_{op_type}"
        n = j.result().numerical().create(tag, op_type)
        n.set("data", dset_tag)
        n.selection().set(JArr(sel))
        n.set("expr", expr)
        val = float(list(n.getReal()[0])[0])
        j.result().numerical().remove(tag)
        return val

    def eval_vol(op_type, expr):
        tag = f"tmpv_{op_type}"
        n = j.result().numerical().create(tag, op_type)
        n.set("data", dset_tag)
        n.selection().geom(3)
        n.selection().all()
        n.set("expr", expr)
        val = float(list(n.getReal()[0])[0])
        j.result().numerical().remove(tag)
        return val

    f_abs = eval_surf("IntSurface", grp["stator"], f"p+{PATM}[Pa]") * NG
    q_in = eval_surf("IntSurface", grp["in"], "spf.rho*(u*nx+v*ny+w*nz)") * NG
    q_out = eval_surf("IntSurface", grp["out"], "spf.rho*(u*nx+v*ny+w*nz)") * NG
    mass_err = abs(q_in + q_out) / max(abs(q_in), abs(q_out), 1e-18)

    t_min = eval_vol("MinVolume", "T")
    t_max = eval_vol("MaxVolume", "T")
    t_out_avg = eval_surf("AvSurface", grp["out"], "T")

    return {
        "F_abs_N": f_abs,
        "Q_in_kg_s": q_in,
        "Q_out_kg_s": q_out,
        "mass_err_pct": mass_err * 100.0,
        "T_min_K": t_min,
        "T_max_K": t_max,
        "T_out_avg_K": t_out_avg,
        "dT_max_K": t_max - T_IN,
        "dT_out_K": t_out_avg - T_IN,
    }


def plot_radial_temp(model, out_png: Path):
    dset_display = [d for d in model.datasets() if "研究 2" in d or "Study 2" in d][-1]
    x, y, z, t_val = model.evaluate(["x", "y", "z", "T"], dataset=dset_display)
    r = np.hypot(x, y)
    th = np.degrees(np.arctan2(y, x))
    mask = (np.abs(th) < 1.0) & (z * 1e3 <= FILM_UM + 0.01)
    order = np.argsort(r[mask])

    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(r[mask][order], t_val[mask][order], "r.", ms=3.5, label="P3 Energy + Viscous Diss. (|theta|<1°)")
    ax.axvline(66.0, color="gray", ls="--", lw=1.2, label="Groove root Rg = 66 mm")
    ax.axhline(20.23, color="b", ls=":", lw=1.2, label="T_sat(0.1 MPa) = 20.23 K")
    ax.set_xlabel("Radius r (mm)")
    ax.set_ylabel("Temperature T (K)")
    ax.set_title("P3 Single-Phase LH2 Radial Temperature Profile (h0=6 um)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close(fig)


def main():
    p2_mph = RES_DIR / "p2_sector_h6_a15_coarse.mph"
    out_mph = RES_DIR / "p3_sector_h6_a15.mph"

    client = mph.start(cores=8)
    try:
        model = client.load(str(p2_mph))
        j = model.java
        nb = int(j.component("comp1").geom("geom1").getNBoundaries())
        grp, _ = measure_and_classify_faces(j, nb, FILM_UM / 1000.0)

        setup_p3_physics(j, grp)
        t0 = time.time()
        sol_tag = solve_with_p2_init(j)
        solve_time = time.time() - t0

        dsets = [str(d) for d in j.result().dataset().tags()]
        dset_tag = [d for d in dsets if d != "dset1"][-1]
        metrics = extract_p3_metrics(j, grp, dset_tag)
        metrics["solve_time_s"] = round(solve_time, 2)
        metrics["sys_used_gb"] = round(get_mem_rss_gb(), 2)

        model.save(str(out_mph))
        try:
            plot_radial_temp(model, RES_DIR / "p3_temp_field.png")
        except Exception as e:
            print("Note: plot_radial_temp fallback:", str(e)[:120], flush=True)

        csv_path = RES_DIR / "p3_energy.csv"
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(metrics.keys()))
            w.writeheader()
            w.writerow(metrics)

        print(
            f"[P3] solve={solve_time:.1f}s ({sol_tag}/{dset_tag}), F_abs={metrics['F_abs_N']:.1f} N, "
            f"Q_out={metrics['Q_out_kg_s']*1e3:.3f} g/s, mass_err={metrics['mass_err_pct']:.4f}%, "
            f"T_max={metrics['T_max_K']:.3f} K (dT={metrics['dT_max_K']:.3f} K), T_out={metrics['T_out_avg_K']:.3f} K",
            flush=True,
        )
    finally:
        client.clear()


if __name__ == "__main__":
    main()
