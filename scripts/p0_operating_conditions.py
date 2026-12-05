#!/usr/bin/env python3
"""P0.2: Operating condition analysis, dimensionless numbers, and p-T phase diagram (LH2 vs LOX).

Outputs:
  - results/p0_无量纲数对比.csv
  - results/p0_pT相图_LH2_vs_LOX.png
"""

from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)

# Geometry from 文献3 (Table 1)
R_O = 70e-3       # m
R_I = 60e-3       # m
R_G = 66e-3       # m
R_M = 0.5 * (R_O + R_I)  # 65 mm mean radius
DR = R_O - R_I    # 10 mm sealing dam + groove radial width
N_RPM = 12000.0
OMEGA = 2.0 * np.pi * N_RPM / 60.0  # 1256.64 rad/s
U_MEAN = OMEGA * R_M                # 81.68 m/s


def eval_case(name: str, fluid: str, p_in: float, p_out: float, t_in: float, h_film: float, h_groove: float = 20e-6):
    """Compute thermophysical properties and dimensionless numbers for a seal operating point."""
    rho = CP.PropsSI("D", "P", p_in, "T", t_in, fluid)
    mu = CP.PropsSI("V", "P", p_in, "T", t_in, fluid)
    k = CP.PropsSI("L", "P", p_in, "T", t_in, fluid)
    cp = CP.PropsSI("C", "P", p_in, "T", t_in, fluid)

    t_sat_in = CP.PropsSI("T", "P", p_in, "Q", 0, fluid)
    t_sat_out = CP.PropsSI("T", "P", p_out, "Q", 0, fluid)
    h_fg_out = CP.PropsSI("H", "P", p_out, "Q", 1, fluid) - CP.PropsSI("H", "P", p_out, "Q", 0, fluid)
    rho_l_out = CP.PropsSI("D", "P", p_out, "Q", 0, fluid)
    rho_v_out = CP.PropsSI("D", "P", p_out, "Q", 1, fluid)

    # Couette & Poiseuille Reynolds numbers on sealing land (h_film) and groove (h_film + h_groove)
    re_c_land = rho * U_MEAN * h_film / mu
    h_tot = h_film + h_groove
    re_c_groove = rho * U_MEAN * h_tot / mu

    # Radial Poiseuille velocity estimate: v_r ~ (dp/dr) * h^2 / (12 * mu)
    dp_dr = (p_in - p_out) / DR
    v_r_land = dp_dr * (h_film ** 2) / (12.0 * mu)
    re_p_land = rho * v_r_land * h_film / mu

    # Brunetiere flow regime factor zeta = sqrt((Re_c/1600)^2 + (Re_p/2300)^2)
    zeta_land = np.sqrt((re_c_land / 1600.0) ** 2 + (re_p_land / 2300.0) ** 2)

    pr = mu * cp / k
    phi_visc = mu * (U_MEAN / h_film) ** 2          # W/m^3
    dt_visc = phi_visc * (h_film ** 2) / (2.0 * k)  # K (adiabatic-wall upper bound)
    ja_visc = cp * dt_visc / h_fg_out

    dt_sub_in = t_sat_in - t_in
    dt_flash_out = t_in - t_sat_out  # > 0 means T_in already exceeds T_sat(p_out)

    return {
        "name": name,
        "fluid": fluid,
        "p_in_MPa": p_in / 1e6,
        "p_out_MPa": p_out / 1e6,
        "T_in_K": t_in,
        "h_um": h_film * 1e6,
        "T_sat_in_K": t_sat_in,
        "T_sat_out_K": t_sat_out,
        "subcool_in_K": dt_sub_in,
        "flash_margin_out_K": dt_flash_out,
        "rho_kg_m3": rho,
        "mu_uPa_s": mu * 1e6,
        "k_W_mK": k,
        "cp_J_kgK": cp,
        "h_fg_out_kJ_kg": h_fg_out / 1e3,
        "density_ratio_out": rho_l_out / rho_v_out,
        "Re_c_land": re_c_land,
        "Re_c_groove": re_c_groove,
        "Re_p_land": re_p_land,
        "zeta_land": zeta_land,
        "Pr": pr,
        "Phi_GW_m3": phi_visc / 1e9,
        "dT_visc_K": dt_visc,
        "Ja_visc": ja_visc,
    }


def make_phase_diagram():
    """Plot p-T phase diagram comparing LOX (文献3) and candidate LH2 operating conditions."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    # --- Left: Oxygen (LOX) ---
    p_crit_o2 = CP.PropsSI("Pcrit", "Oxygen")
    t_crit_o2 = CP.PropsSI("Tcrit", "Oxygen")
    p_o2 = np.linspace(0.05e6, 0.99 * p_crit_o2, 200)
    t_o2 = [CP.PropsSI("T", "P", p, "Q", 0, "Oxygen") for p in p_o2]

    ax1.plot(t_o2, p_o2 / 1e6, "b-", lw=2.2, label="LOX T_sat(p)")
    ax1.plot(t_crit_o2, p_crit_o2 / 1e6, "ko", ms=6, label=f"Critical ({t_crit_o2:.1f} K, {p_crit_o2/1e6:.2f} MPa)")
    # 文献3 LOX operating line: 3.0 -> 0.1 MPa at ~80 K
    ax1.plot([80, 80], [3.0, 0.1], "r-o", lw=2, ms=6, label="Ref.3 LOX (80 K, 3.0->0.1 MPa)")
    ax1.annotate("Inlet (80 K, 3.0 MPa)\nSubcooled 61.7 K", xy=(80, 3.0), xytext=(86, 3.4),
                 arrowprops=dict(arrowstyle="->", color="r"), fontsize=8.5, color="r")
    ax1.annotate("Outlet (80 K, 0.1 MPa)\nT_sat=90.2 K", xy=(80, 0.1), xytext=(86, 0.5),
                 arrowprops=dict(arrowstyle="->", color="r"), fontsize=8.5, color="r")
    ax1.set_xlabel("Temperature T (K)")
    ax1.set_ylabel("Pressure p (MPa)")
    ax1.set_title("LOX (Ref. 3 Baseline): Subcritical High-Pressure")
    ax1.set_xlim(65, 165)
    ax1.set_ylim(0, 5.6)
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper left", fontsize=8)

    # --- Right: ParaHydrogen (LH2) ---
    p_crit_h2 = CP.PropsSI("Pcrit", "ParaHydrogen")
    t_crit_h2 = CP.PropsSI("Tcrit", "ParaHydrogen")
    p_h2 = np.linspace(0.05e6, 0.99 * p_crit_h2, 200)
    t_h2 = [CP.PropsSI("T", "P", p, "Q", 0, "ParaHydrogen") for p in p_h2]

    ax2.plot(t_h2, p_h2 / 1e6, "b-", lw=2.2, label="ParaH2 T_sat(p)")
    ax2.plot(t_crit_h2, p_crit_h2 / 1e6, "ko", ms=6, label=f"Critical ({t_crit_h2:.2f} K, {p_crit_h2/1e6:.3f} MPa)")
    ax2.axhline(p_crit_h2 / 1e6, color="gray", ls="--", lw=1, alpha=0.7)
    ax2.text(16.5, p_crit_h2 / 1e6 + 0.03, "Supercritical region (no phase change)", fontsize=8, color="gray")

    # Proposed LH2 baseline: 0.5 -> 0.1 MPa at T_in = 22 K
    ax2.plot([22, 22], [0.5, 0.1], "g-s", lw=2.2, ms=6, label="Proposed LH2 Base (22 K, 0.5->0.1 MPa)")
    # Alternative LH2: 0.8 -> 0.1 MPa at T_in = 24 K
    ax2.plot([24, 24], [0.8, 0.1], "m--^", lw=1.8, ms=6, label="Alt LH2 High-P (24 K, 0.8->0.1 MPa)")
    # Show Ref.3 pressure level note
    ax2.annotate("22 K crosses T_sat(p)!\n(Flashing + Boiling)", xy=(22, 0.17), xytext=(24.5, 0.25),
                 arrowprops=dict(arrowstyle="->", color="g"), fontsize=8.5, color="g")

    ax2.set_xlabel("Temperature T (K)")
    ax2.set_ylabel("Pressure p (MPa)")
    ax2.set_title("ParaHydrogen (LH2): Proposed Subcritical Operating Window")
    ax2.set_xlim(16, 36)
    ax2.set_ylim(0, 1.55)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper left", fontsize=8)

    plt.tight_layout()
    fig_path = RES_DIR / "p0_pT相图_LH2_vs_LOX.png"
    plt.savefig(fig_path, dpi=180)
    plt.close(fig)
    return fig_path


def main():
    cases = [
        eval_case("LOX_Ref3_h6", "Oxygen", 3.0e6, 0.1e6, 80.0, 6e-6),
        eval_case("LH2_0.3MPa_21K_h6", "ParaHydrogen", 0.3e6, 0.1e6, 21.0, 6e-6),
        eval_case("LH2_0.5MPa_22K_h3", "ParaHydrogen", 0.5e6, 0.1e6, 22.0, 3e-6),
        eval_case("LH2_0.5MPa_22K_h6", "ParaHydrogen", 0.5e6, 0.1e6, 22.0, 6e-6),
        eval_case("LH2_0.5MPa_22K_h7", "ParaHydrogen", 0.5e6, 0.1e6, 22.0, 7e-6),
        eval_case("LH2_0.8MPa_24K_h6", "ParaHydrogen", 0.8e6, 0.1e6, 24.0, 6e-6),
    ]

    csv_path = RES_DIR / "p0_无量纲数对比.csv"
    fieldnames = list(cases[0].keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(cases)

    fig_path = make_phase_diagram()

    print("Saved CSV:", csv_path)
    print("Saved Plot:", fig_path)
    print("\n--- Summary ---")
    for c in cases:
        print(
            f"{c['name']:20s} | Re_c_land={c['Re_c_land']:7.0f} | Re_c_grv={c['Re_c_groove']:7.0f} | "
            f"zeta={c['zeta_land']:5.2f} | Pr={c['Pr']:4.2f} | Phi={c['Phi_GW_m3']:5.2f} GW/m3 | "
            f"dT_visc={c['dT_visc_K']:5.2f} K | sub_in={c['subcool_in_K']:5.2f} K | flash_out={c['flash_margin_out_K']:+5.2f} K"
        )


if __name__ == "__main__":
    main()
