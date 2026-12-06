#!/usr/bin/env python3
"""P4b: frozen-flow T–yv phase-change solve (one-way coupling), robust high-C_lee ladder.

Flow fields (u,p,k,om) are frozen at a converged P4 solution (spf deactivated in the study
step, 'values of variables not solved for' taken from that solution); only T and yv are solved
(fully coupled).  Lets C_lee be raised to physically relevant values (~1e3 1/s) without the
segregated-solver divergence seen at C_lee>=0.03.

Env: P4B_LADDER="0.05,0.2,1,..."  P4B_RESUME=1 to continue from results/p4b_sector_h6_a15.mph
"""
import csv, os, time
from pathlib import Path
import mph
from build_geometry import measure_and_classify_faces, get_mem_rss_gb
from solve_p2 import FILM_UM
from solve_p4 import extract_p4_metrics, plot_radial_phase, RES_DIR

def main():
    ladder = [float(x) for x in os.environ.get("P4B_LADDER", "0.05,0.2,1").split(",")]
    resume = os.environ.get("P4B_RESUME") == "1"
    src = RES_DIR / ("p4b_sector_h6_a15.mph" if resume else "p4_sector_h6_a15.mph")
    out_mph = RES_DIR / "p4b_sector_h6_a15.mph"
    csv_path = RES_DIR / "p4b_phase_change.csv"
    client = mph.start(cores=8)
    try:
        model = client.load(str(src)); j = model.java
        nb = int(j.component("comp1").geom("geom1").getNBoundaries())
        grp, _ = measure_and_classify_faces(j, nb, FILM_UM / 1000.0)
        sol_tags = [str(t) for t in j.sol().tags()]
        flow_sol = sol_tags[-1] if resume else "sol4"   # frozen-flow reference (and T/yv initial guess)
        prev_sol = flow_sol
        rows = []
        if resume and csv_path.exists():
            rows = [{k: float(v) for k, v in r.items() if v not in ("", None)} for r in csv.DictReader(open(csv_path, encoding="utf-8"))]
        n0 = len(list(j.study().tags()))
        # widen the Lee-source smoothing window (default 0.01[K^2] is too sharp for large C_lee)
        vpc = j.component("comp1").variable("var_pc")
        vpc.set("dT_pos", "0.5*((T-Tsat_loc)+sqrt((T-Tsat_loc)^2+dT_sm^2))")
        vpc.set("dT_neg", "0.5*((Tsat_loc-T)+sqrt((Tsat_loc-T)^2+dT_sm^2))")
        j.param().set("dT_sm", "0.1[K]")
        for i, c in enumerate(ladder, start=n0 + 1):
            j.param().set("C_lee", f"{c}[1/s]")
            std = j.study().create(f"std{i}")
            st = std.create("stat", "Stationary")
            st.set("activate", ["spf", "off", "ht", "on", "cdeq", "on"])
            sol_tag = f"solM{i}"
            sol = j.sol().create(sol_tag)
            sol.study(f"std{i}")
            sst = sol.create("st1", "StudyStep"); sst.set("study", f"std{i}"); sst.set("studystep", "stat")
            v = sol.create("v1", "Variables")
            v.set("control", "stat")
            v.set("initmethod", "sol"); v.set("initsol", prev_sol); v.set("solnum", "auto")
            v.set("notsolmethod", "sol"); v.set("notsol", flow_sol); v.set("notsolnum", "auto")
            s1 = sol.create("s1", "Stationary")
            s1.set("stol", "5e-3")
            fc = s1.create("fc1", "FullyCoupled")
            d1 = s1.create("d1", "Direct"); d1.set("linsolver", "pardiso")
            fc.set("linsolver", "d1"); fc.set("maxiter", "300")
            fc.set("initstep", "0.01"); fc.set("minstep", "1e-8")
            fc.set("damp", "0.8")
            dset = f"dsetM{i}"
            ds = j.result().dataset().create(dset, "Solution"); ds.set("solution", sol_tag)
            t0 = time.time()
            try:
                sol.runAll()
            except Exception as e:
                print(f"[P4b C_lee={c}] runAll failed: {str(e)[:300]}", flush=True)
                # clean rollback: drop the failed study/solver/dataset so resume stays consistent
                for tag in (f"std{i}", sol_tag, dset):
                    try:
                        node = (j.study() if tag.startswith("std") else
                                j.sol() if tag.startswith("sol") else j.result().dataset())
                        node.remove(tag)
                    except Exception as ce:
                        print(f"  cleanup {tag}: {str(ce)[:120]}", flush=True)
                model.save(str(out_mph))
                raise SystemExit(2)
            dt = time.time() - t0
            met = extract_p4_metrics(j, grp, dset, c)
            met["solve_time_s"] = round(dt, 2); met["sys_used_gb"] = round(get_mem_rss_gb(), 2)
            print(f"[P4b C_lee={c}] {dt:.0f}s F={met['F_abs_N']:.1f} Q={met['Q_out_kg_s']*1e3:.3f} g/s "
                  f"y=[{met['y_min_raw']:.3g},{met['y_max_raw']:.3g}] alpha_max={met['phi_max']:.3g} "
                  f"vap_out={met['vapor_outflux_kg_s']*1e3:.3g} g/s Qlat={met['Q_latent_W']:.3g} W "
                  f"T=[{met['T_min_K']:.2f},{met['T_max_K']:.2f}]", flush=True)
            if met["T_max_K"] > 27.0 or met["T_min_K"] < 15.0 or met["y_max_raw"] > 1.05:
                print("WARN: out of physical range; stop ladder, result discarded", flush=True); break
            rows.append(met); prev_sol = sol_tag
            with open(csv_path, "w", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[-1].keys())); w.writeheader(); w.writerows(rows)
            model.save(str(out_mph))
        try:
            plot_radial_phase(model, model.datasets()[-1], RES_DIR / "p4b_phase_profile.png")
        except Exception as e:
            print("plot failed:", e)
    finally:
        client.clear()

if __name__ == "__main__":
    main()
