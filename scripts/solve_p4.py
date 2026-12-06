#!/usr/bin/env python3
"""P4: Steady-state phase change (continuous boiling + flashing) for LH2 via Route B.

Route B: TurbulentFlowSST (spf) + HeatTransferInFluids (ht) + ConvectionDiffusionEquation (cdeq)
for vapor volume fraction `phiv`, coupled with Lee evaporation-condensation mass transfer
and latent heat sink/source, continuing from P3 solution via step-by-step `initmethod=sol`.

Outputs:
  - results/p4_phase_change.csv
  - results/p4_phase_profile.png
  - results/p4_sector_h6_a15.mph (gitignored)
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

from build_geometry import NG, measure_and_classify_faces, get_mem_rss_gb
from solve_p2 import PATM, T_IN, FILM_UM, RHO_LH2

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)


def add_p4_interpolations(comp):
    """Load 1D saturation curve and 2D (p, T) vapor property tables."""
    fn_sat = comp.func().create("int_sat", "Interpolation")
    fn_sat.set("source", "file")
    fn_sat.set("filename", str(DATA_DIR / "物性_LH2_饱和线_1D.csv"))
    fn_sat.set("struct", "spreadsheet")
    fn_sat.set("nargs", "1")
    fn_sat.set("funcs", [
        ["T_sat", "1"], ["h_fg", "2"], ["sigma_lh2", "3"],
        ["rho_lsat", "4"], ["rho_vsat", "5"],
    ])
    fn_sat.set("interp", "cubicspline")
    fn_sat.set("extrap", "const")
    fn_sat.set("argunit", ["Pa"])
    fn_sat.set("fununit", ["K", "J/kg", "N/m", "kg/m^3", "kg/m^3"])
    fn_sat.importData()

    fn_vap = comp.func().create("int_vap", "Interpolation")
    fn_vap.set("source", "file")
    fn_vap.set("filename", str(DATA_DIR / "物性_LH2_气相_2D.csv"))
    fn_vap.set("struct", "spreadsheet")
    fn_vap.set("nargs", "2")
    fn_vap.set("funcs", [["rho_v", "1"], ["mu_v", "2"], ["k_v", "3"], ["cp_v", "4"]])
    fn_vap.set("interp", "linear")
    fn_vap.set("extrap", "const")
    fn_vap.set("argunit", ["Pa", "K"])
    fn_vap.set("fununit", ["kg/m^3", "Pa*s", "W/(m*K)", "J/(kg*K)"])
    fn_vap.importData()


def setup_p4_physics(j, grp):
    comp = j.component("comp1")
    add_p4_interpolations(comp)

    j.param().set("C_lee", "0.01[1/s]")
    j.param().set("rho_l_ref", f"{RHO_LH2}[kg/m^3]")

    var = comp.variable().create("var_pc")
    var.set("p_abs", f"p+{PATM}[Pa]")
    var.set("Tsat_loc", "T_sat(p_abs)")
    var.set("hfg_loc", "h_fg(p_abs)")
    var.set("y_c", "min(1,max(0,yv))")  # vapor MASS fraction, bounded
    var.set("dT_pos", "0.5*((T-Tsat_loc)+sqrt((T-Tsat_loc)^2+0.01[K^2]))")
    var.set("dT_neg", "0.5*((Tsat_loc-T)+sqrt((Tsat_loc-T)^2+0.01[K^2]))")
    var.set("rho_v_loc", "rho_v(p_abs,T)")
    var.set("rho_mix", "1/(y_c/rho_v_loc+(1-y_c)/rho_l_ref)")
    var.set("alphav", "min(1,max(0,y_c*rho_mix/rho_v_loc))")
    var.set("mu_mix", "(1-alphav)*mu_l(p_abs,T)+alphav*mu_v(p_abs,T)")
    var.set("k_mix", "(1-alphav)*k_l(p_abs,T)+alphav*k_v(p_abs,T)")
    var.set("cp_mix", "(1-y_c)*cp_l(p_abs,T)+y_c*cp_v(p_abs,T)")
    # mass sources [kg/m3/s]; both vanish smoothly as y->1 (evap) / y->0 (cond)
    var.set("m_evap", "C_lee*(1-y_c)*rho_l_ref*dT_pos/Tsat_loc")
    var.set("m_cond", "C_lee*y_c*rho_l_ref*dT_neg/Tsat_loc")
    var.set("m_dot", "m_evap-m_cond")

    # Update spf & ht to mixture properties
    spf = comp.physics("spf")
    fp = spf.feature("fp1")
    fp.set("mu_mat", "userdef")
    fp.set("mu", "mu_mix")

    ht = comp.physics("ht")
    fluid1 = ht.feature("fluid1")
    fluid1.set("k_mat", "userdef")
    fluid1.set("k", "k_mix")
    fluid1.set("Cp_mat", "userdef")
    fluid1.set("Cp", "cp_mix")

    hs_lat = ht.create("hs_lat", "HeatSource")
    hs_lat.selection().geom(3)
    hs_lat.selection().all()
    hs_lat.set("Q0", "-m_dot*hfg_loc")

    # Add ConvectionDiffusionEquation for vapor volume fraction phiv
    cdeq = comp.physics().create("cdeq", "ConvectionDiffusionEquation", "geom1")
    cdeq.field("dimensionless").field("yv")
    cdeq.field("dimensionless").component(["yv"])
    cdeq.prop("Units").set("DependentVariableQuantity", "none")

    eq = cdeq.feature("cdeq1")
    eq.set("c", "max(1e-6[m^2/s],spf.nuT)")
    eq.set("be", ["u", "v", "w"])
    eq.set("f", "m_dot/rho_l_ref")
    eq.set("da", "0")

    cdeq.feature("init1").set("yv", "0")

    JArr = jpype.JArray(jpype.JInt)
    db = cdeq.create("db1", "DirichletBoundary")
    db.selection().set(JArr(grp["in"]))
    db.set("r", "0")

    pc_phi = cdeq.create("pc_phi1", "PeriodicCondition")
    pc_phi.selection().set(JArr(grp["cutm"] + grp["cutp"]))
    return cdeq


def extract_p4_metrics(j, grp, dset_tag: str, c_lee_val: float):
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
    q_in = eval_surf("IntSurface", grp["in"], "rho_l_ref*(u*nx+v*ny+w*nz)") * NG
    q_out = eval_surf("IntSurface", grp["out"], "rho_l_ref*(u*nx+v*ny+w*nz)") * NG
    mass_err = abs(q_in + q_out) / max(abs(q_in), abs(q_out), 1e-18)

    t_min = eval_vol("MinVolume", "T")
    t_max = eval_vol("MaxVolume", "T")
    t_out_avg = eval_surf("AvSurface", grp["out"], "T")
    phi_avg = eval_vol("AvVolume", "alphav")
    phi_max = eval_vol("MaxVolume", "alphav")
    phi_out = eval_surf("AvSurface", grp["out"], "alphav")
    m_evap_tot = eval_vol("IntVolume", "m_evap") * NG
    m_net_tot = eval_vol("IntVolume", "m_dot") * NG
    y_max = eval_vol("MaxVolume", "yv")
    y_min = eval_vol("MinVolume", "yv")
    y_out_mflux = eval_surf("IntSurface", grp["out"], "rho_l_ref*yv*(u*nx+v*ny+w*nz)") * NG
    q_lat = eval_vol("IntVolume", "m_dot*hfg_loc") * NG

    return {
        "C_lee_1_s": c_lee_val,
        "F_abs_N": f_abs,
        "Q_in_kg_s": q_in,
        "Q_out_kg_s": q_out,
        "mass_err_pct": mass_err * 100.0,
        "T_min_K": t_min,
        "T_max_K": t_max,
        "T_out_avg_K": t_out_avg,
        "phi_avg": phi_avg,
        "phi_max": phi_max,
        "phi_out": phi_out,
        "m_evap_tot_kg_s": m_evap_tot,
        "m_net_kg_s": m_net_tot,
        "y_max_raw": y_max,
        "y_min_raw": y_min,
        "vapor_outflux_kg_s": y_out_mflux,
        "Q_latent_W": q_lat,
    }


def plot_radial_phase(model, dset_display: str, out_png: Path):
    x, y, z, phiv, T, p = model.evaluate(["x", "y", "z", "alphav", "T", "p"], dataset=dset_display)
    r = np.hypot(x, y)
    th = np.degrees(np.arctan2(y, x))
    mask = (np.abs(th) < 1.0) & (z * 1e3 <= FILM_UM + 0.01)
    order = np.argsort(r[mask])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))
    ax1.plot(r[mask][order], phiv[mask][order], "b.", ms=3.5, label="Vapor vol. frac. alphav")
    ax1.axvline(66.0, color="gray", ls="--", lw=1.2, label="Rg = 66 mm")
    ax1.set_xlabel("Radius r (mm)")
    ax1.set_ylabel("Vapor Volume Fraction (-)")
    ax1.set_title("P4 Radial Vapor Fraction (|theta|<1°)")
    ax1.set_ylim(-0.05, 1.05)
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(r[mask][order], T[mask][order], "r.", ms=3.5, label="Temperature T (K)")
    ax2.axvline(66.0, color="gray", ls="--", lw=1.2, label="Rg = 66 mm")
    ax2.axhline(20.23, color="b", ls=":", lw=1.2, label="T_sat(0.1 MPa)=20.23 K")
    ax2.set_xlabel("Radius r (mm)")
    ax2.set_ylabel("Temperature T (K)")
    ax2.set_title("P4 Radial Temperature with Latent Heat")
    ax2.grid(True, alpha=0.3)
    ax2.legend()

    plt.tight_layout()
    plt.savefig(out_png, dpi=180)
    plt.close(fig)


def main():
    p3_mph = RES_DIR / "p3_sector_h6_a15.mph"
    out_mph = RES_DIR / "p4_sector_h6_a15.mph"
    import os, sys
    resume = os.environ.get("P4_RESUME") == "1"
    c_lee_ladder = [float(x) for x in os.environ.get("P4_LADDER", "0.01,0.02").split(",")]

    client = mph.start(cores=8)
    try:
        model = client.load(str(out_mph if resume else p3_mph))
        j = model.java
        nb = int(j.component("comp1").geom("geom1").getNBoundaries())
        grp, _ = measure_and_classify_faces(j, nb, FILM_UM / 1000.0)
        if not resume:
            setup_p4_physics(j, grp)

        rows = []
        prev_sol = "sol2"  # P3 solution
        start = 3
        if resume:
            prev_sol = [str(t) for t in j.sol().tags()][-1]
            start = len(list(j.study().tags())) + 1
            with open(RES_DIR / "p4_phase_change.csv", encoding="utf-8") as f:
                rows = [{k: float(v) for k, v in r.items() if v not in ("", None)} for r in csv.DictReader(f)]
        for idx, c_val in enumerate(c_lee_ladder, start=start):
            j.param().set("C_lee", f"{c_val}[1/s]")
            std_tag = f"std{idx}"
            std = j.study().create(std_tag)
            st = std.create("stat", "Stationary")
            st.set("initmethod", "sol")
            st.set("initsol", prev_sol)
            st.set("solnum", "1")

            t0 = time.time()
            std.run()
            solve_t = time.time() - t0

            sol_tag = [str(s) for s in j.sol().tags()][-1]
            dset_tag = [str(d) for d in j.result().dataset().tags()][-1]
            met = extract_p4_metrics(j, grp, dset_tag, c_val)
            met["solve_time_s"] = round(solve_t, 2)
            met["sys_used_gb"] = round(get_mem_rss_gb(), 2)
            rows.append(met)
            prev_sol = sol_tag
            with open(RES_DIR / "p4_phase_change.csv", "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
            if met["T_max_K"] > 27.0 or met["T_min_K"] < 15.0:
                print("WARN: T out of physical range (diverged); stop ladder, result discarded", flush=True)
                rows.pop()
                break
            model.save(str(out_mph))
            if met["y_max_raw"] > 1.05 or met["y_min_raw"] < -0.05:
                print("WARN: y out of [0,1]; stop ladder", flush=True)
                break

            print(
                f"[P4 C_lee={c_val}] solve={solve_t:.1f}s ({sol_tag}/{dset_tag}), "
                f"F_abs={met['F_abs_N']:.1f} N, Q_out={met['Q_out_kg_s']*1e3:.3f} g/s, "
                f"mass_err={met['mass_err_pct']:.4f}%, phi_avg={met['phi_avg']:.4f}, "
                f"phi_max={met['phi_max']:.4f}, y=[{met['y_min_raw']:.3g},{met['y_max_raw']:.3g}], Qlat={met['Q_latent_W']:.3g} W, T_max={met['T_max_K']:.3f} K",
                flush=True,
            )

        model.save(str(out_mph))
        dset_disp = model.datasets()[-1]
        plot_radial_phase(model, dset_disp, RES_DIR / "p4_phase_profile.png")

        csv_path = RES_DIR / "p4_phase_change.csv"
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print("Saved:", csv_path)
    finally:
        client.clear()


if __name__ == "__main__":
    main()
