#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "cantera>=3.1",
#     "CoolProp>=6.6",
# ]
# ///
"""
Generate the CH4/O2 chemical-equilibrium combustion tables used by GaSdf
(src/physics/data/combustion_ch4_o2.csv), and optionally answer live single-point
rocket equilibrium queries (chamber + shifting/frozen isentropic nozzle expansion).

Uses Cantera's built-in `gri30_highT.yaml` mechanism (53 species, NASA-9 thermo
polynomials valid to 6000 K + Chapman-Enskog transport properties) combined with
exact CoolProp reactant inlet enthalpies Δh(p_inj, T_inj) relative to 298.15 K
ideal gas (identical to NASA CEA enthalpy bookkeeping).

Examples:
    uv run scripts/combustion_tables.py
    uv run scripts/combustion_tables.py --check
    uv run scripts/combustion_tables.py --query --pc-bar 20 --of 3.2 --t-ox 245 --t-fuel 492 --eps 10

Note (minimal Linux / NixOS): if `cantera` fails to find `libz.so.1`, prepend
`LD_LIBRARY_PATH=<dir-containing-64bit-libz.so.1>` (for example Julia's `Zlib_jll`
lib directory, as done automatically by `cantera_combustion` in `combustion.jl`).
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import cantera as ct
import CoolProp
from CoolProp.CoolProp import PropsSI

OUT = Path(__file__).resolve().parent.parent / "src" / "physics" / "data" / "combustion_ch4_o2.csv"
MECH = "gri30_highT.yaml"
R_UNIV = 8314.46261815324  # J / (kmol·K)
G0 = 9.80665

# Three representative propellant inlet thermal states for Methalox engines:
#   cryo_liquid : liquid LOX (90 K) + liquid LCH4 (114 K)  [NASA CEA liquid baseline]
#   bell_regen  : liquid LOX (90 K) + warm CH4 (340 K)     [rocket_engine.jl regen bell]
#   dual_regen  : warm O2 (245 K)   + warm CH4 (492 K)     [aerospike_engine.jl dual-regen]
INLETS = {
    "cryo_liquid": (90.0, 114.0),
    "bell_regen": (90.0, 340.0),
    "dual_regen": (245.0, 492.0),
}
PRESSURES_BAR = [10.0, 15.0, 20.0, 30.0, 40.0, 60.0, 100.0]
OF_RATIOS = [2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.5, 3.6, 3.8, 4.0, 4.2, 4.5]


def _dh_coolprop(fluid: str, p_pa: float, t_k: float) -> float:
    """Enthalpy offset h_real(p, T) - h_ideal(1 atm, 298.15 K) [J/kg]."""
    return float(PropsSI("H", "P", p_pa, "T", t_k, fluid) - PropsSI("H", "P", 101325.0, "T", 298.15, fluid))


class MethaloxEquilibrium:
    def __init__(self, mech: str = MECH) -> None:
        self.g = ct.Solution(mech)
        self.g2 = ct.Solution(mech)
        self.g.TPY = 298.15, 101325.0, "O2:1"
        self.h_o2_ref = float(self.g.enthalpy_mass)
        self.g.TPY = 298.15, 101325.0, "CH4:1"
        self.h_ch4_ref = float(self.g.enthalpy_mass)

    def chamber_state(
        self,
        p_c_pa: float,
        of_ratio: float,
        t_ox_k: float,
        t_fuel_k: float,
        p_ox_inj_pa: float | None = None,
        p_fuel_inj_pa: float | None = None,
    ) -> dict[str, float]:
        p_ox = p_ox_inj_pa if p_ox_inj_pa is not None else 1.2 * p_c_pa
        p_f = p_fuel_inj_pa if p_fuel_inj_pa is not None else 1.15 * p_c_pa
        h_ox = self.h_o2_ref + _dh_coolprop("Oxygen", p_ox, t_ox_k)
        h_f = self.h_ch4_ref + _dh_coolprop("Methane", p_f, t_fuel_k)
        h_mix = (of_ratio * h_ox + h_f) / (1.0 + of_ratio)

        # Equilibrate at 300 K first so target cryogenic enthalpy is imposed on hot products
        self.g.TPY = 300.0, p_c_pa, f"O2:{of_ratio}, CH4:1"
        self.g.equilibrate("HP")
        self.g.HP = h_mix, p_c_pa
        self.g.equilibrate("HP")
        if abs(self.g.enthalpy_mass - h_mix) > 5.0:
            raise RuntimeError(f"Enthalpy mismatch at pc={p_c_pa}, OF={of_ratio}")

        tc = float(self.g.T)
        m_mol = float(self.g.mean_molecular_weight) * 1e-3  # kg/mol
        cp_f = float(self.g.cp_mass)
        cv_f = float(self.g.cv_mass)
        gam_f = cp_f / cv_f
        mu = float(self.g.viscosity)
        k_f = float(self.g.thermal_conductivity)
        pr_f = mu * cp_f / k_f
        s_c = float(self.g.entropy_mass)
        h_c = float(self.g.enthalpy_mass)
        rho_c = float(self.g.density_mass)
        x_c = self.g.X.copy()

        # Shifting-equilibrium isentropic exponent γ_eq = (d ln p / d ln ρ)_{s,eq}
        self.g2.SPX = s_c, p_c_pa * 0.99, x_c
        self.g2.equilibrate("SP")
        gam_eq = math.log(1.0 / 0.99) / math.log(rho_c / float(self.g2.density_mass))

        # Shifting-equilibrium specific heat cp_eq = (dh / dT)_{p,eq}
        dt = 1.0
        self.g2.TPX = tc + dt, p_c_pa, x_c
        self.g2.equilibrate("TP")
        cp_eq = (float(self.g2.enthalpy_mass) - h_c) / dt

        # Shifting-equilibrium sonic throat via golden-section maximization of G = ρ √(2(h_c - h))
        def mass_flux(p_ratio: float) -> tuple[float, float]:
            self.g2.SPX = s_c, p_c_pa * p_ratio, x_c
            self.g2.equilibrate("SP")
            dh = h_c - float(self.g2.enthalpy_mass)
            if dh <= 0.0:
                return 0.0, float(self.g2.T)
            return float(self.g2.density_mass) * math.sqrt(2.0 * dh), float(self.g2.T)

        lo, hi = 0.48, 0.64
        phi = 0.5 * (math.sqrt(5.0) - 1.0)
        x1 = hi - phi * (hi - lo)
        x2 = lo + phi * (hi - lo)
        f1, _ = mass_flux(x1)
        f2, _ = mass_flux(x2)
        for _ in range(28):
            if f1 < f2:
                lo = x1
                x1, f1 = x2, f2
                x2 = lo + phi * (hi - lo)
                f2, _ = mass_flux(x2)
            else:
                hi = x2
                x2, f2 = x1, f1
                x1 = hi - phi * (hi - lo)
                f1, _ = mass_flux(x1)
        p_th_ratio = 0.5 * (lo + hi)
        g_max, t_th = mass_flux(p_th_ratio)
        cstar_eq = p_c_pa / g_max

        # Ideal frozen c* at chamber (Tc, M, γ_f)
        r_g = R_UNIV / (m_mol * 1e3)
        gamma_fun = math.sqrt(gam_f) * (2.0 / (gam_f + 1.0)) ** ((gam_f + 1.0) / (2.0 * (gam_f - 1.0)))
        cstar_frz = math.sqrt(r_g * tc) / gamma_fun

        idx = self.g.species_index
        return {
            "T_c_K": tc,
            "M_mol": m_mol,
            "gamma_frozen": gam_f,
            "gamma_eq": gam_eq,
            "cp_frozen": cp_f,
            "cp_eq": cp_eq,
            "mu_g": mu,
            "k_frozen": k_f,
            "Pr_frozen": pr_f,
            "c_star_eq": cstar_eq,
            "c_star_frozen": cstar_frz,
            "T_throat_K": t_th,
            "p_throat_ratio": p_th_ratio,
            "X_CO2": float(x_c[idx("CO2")]),
            "X_CO": float(x_c[idx("CO")]),
            "X_H2O": float(x_c[idx("H2O")]),
            "X_H2": float(x_c[idx("H2")]),
            "X_OH": float(x_c[idx("OH")]),
            "X_O2": float(x_c[idx("O2")]),
            "_s_c": s_c,
            "_h_c": h_c,
            "_g_max": g_max,
        }

    def nozzle_expansion(
        self,
        p_c_pa: float,
        of_ratio: float,
        t_ox_k: float,
        t_fuel_k: float,
        expansion_ratio: float,
        p_amb_pa: float = 101325.0,
    ) -> dict[str, float]:
        st = self.chamber_state(p_c_pa, of_ratio, t_ox_k, t_fuel_k)
        s_c = st.pop("_s_c")
        h_c = st.pop("_h_c")
        g_max = st.pop("_g_max")
        x_c = self.g.X.copy()

        # Bisect supersonic exit pressure p_e < p_th so G_max / G(p_e) == expansion_ratio
        lo_log = math.log(p_c_pa * 1e-5)
        hi_log = math.log(p_c_pa * st["p_throat_ratio"] * 0.999)
        for _ in range(45):
            mid = 0.5 * (lo_log + hi_log)
            p_e = math.exp(mid)
            self.g2.SPX = s_c, p_e, x_c
            self.g2.equilibrate("SP")
            dh = max(h_c - float(self.g2.enthalpy_mass), 1e-9)
            v_e = math.sqrt(2.0 * dh)
            eps_here = g_max / (float(self.g2.density_mass) * v_e)
            if eps_here > expansion_ratio:
                lo_log = mid
            else:
                hi_log = mid

        p_e = math.exp(0.5 * (lo_log + hi_log))
        self.g2.SPX = s_c, p_e, x_c
        self.g2.equilibrate("SP")
        v_e = math.sqrt(max(2.0 * (h_c - float(self.g2.enthalpy_mass)), 0.0))
        t_e = float(self.g2.T)
        # Equilibrium sound speed at exit via small isentropic step
        rho_e = float(self.g2.density_mass)
        x_e = self.g2.X.copy()
        self.g2.SPX = s_c, p_e * 0.99, x_e
        self.g2.equilibrate("SP")
        gam_e = math.log(1.0 / 0.99) / math.log(rho_e / float(self.g2.density_mass))
        a_e = math.sqrt(gam_e * p_e / rho_e)
        m_e = v_e / a_e

        cf_vac = v_e / st["c_star_eq"] + expansion_ratio * (p_e / p_c_pa)
        cf_amb = v_e / st["c_star_eq"] + expansion_ratio * ((p_e - p_amb_pa) / p_c_pa)
        if p_e < p_amb_pa:
            self.g2.SPX = s_c, p_amb_pa, x_c
            self.g2.equilibrate("SP")
            v_adapt = math.sqrt(max(2.0 * (h_c - float(self.g2.enthalpy_mass)), 0.0))
            isp_sl_adapted = v_adapt / G0
        else:
            isp_sl_adapted = cf_amb * st["c_star_eq"] / G0
        st.update(
            {
                "expansion_ratio": expansion_ratio,
                "p_amb_Pa": p_amb_pa,
                "p_exit_Pa": p_e,
                "T_exit_K": t_e,
                "v_exit_m_s": v_e,
                "M_exit_eq": m_e,
                "C_F_vac_eq": cf_vac,
                "Isp_vac_eq_s": cf_vac * st["c_star_eq"] / G0,
                "Isp_amb_eq_s": cf_amb * st["c_star_eq"] / G0,
                "Isp_sl_adapted_eq_s": isp_sl_adapted,
            }
        )
        return st


def generate_table() -> None:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    solver = MethaloxEquilibrium()
    cols = [
        "inlet", "p_bar", "OF", "T_c_K", "M_mol", "gamma_frozen", "gamma_eq",
        "cp_frozen", "cp_eq", "mu_g", "k_frozen", "Pr_frozen",
        "c_star_eq", "c_star_frozen", "T_throat_K", "p_throat_ratio",
        "X_CO2", "X_CO", "X_H2O", "X_H2", "X_OH", "X_O2",
    ]
    with OUT.open("w") as f:
        f.write(
            f"# Cantera {ct.__version__} ({MECH}) + CoolProp {CoolProp.__version__}: "
            "CH4/O2 chemical equilibrium (shifting + frozen chamber & sonic throat)\n"
        )
        f.write(",".join(cols) + "\n")
        n_rows = 0
        for inlet_name, (t_ox, t_fuel) in INLETS.items():
            for p_bar in PRESSURES_BAR:
                for of in OF_RATIOS:
                    st = solver.chamber_state(p_bar * 1e5, of, t_ox, t_fuel)
                    row = [
                        inlet_name,
                        f"{p_bar:g}",
                        f"{of:g}",
                        f"{st['T_c_K']:.3f}",
                        f"{st['M_mol']:.6f}",
                        f"{st['gamma_frozen']:.5f}",
                        f"{st['gamma_eq']:.5f}",
                        f"{st['cp_frozen']:.2f}",
                        f"{st['cp_eq']:.2f}",
                        f"{st['mu_g']:.6e}",
                        f"{st['k_frozen']:.6f}",
                        f"{st['Pr_frozen']:.5f}",
                        f"{st['c_star_eq']:.3f}",
                        f"{st['c_star_frozen']:.3f}",
                        f"{st['T_throat_K']:.3f}",
                        f"{st['p_throat_ratio']:.6f}",
                        f"{st['X_CO2']:.5f}",
                        f"{st['X_CO']:.5f}",
                        f"{st['X_H2O']:.5f}",
                        f"{st['X_H2']:.5f}",
                        f"{st['X_OH']:.5f}",
                        f"{st['X_O2']:.5f}",
                    ]
                    f.write(",".join(row) + "\n")
                    n_rows += 1
    print(f"wrote {OUT} ({n_rows} rows)")


def check_against_nasa_gas() -> None:
    """Consistency check of gri30_highT.yaml (53 sp) vs Cantera's nasa_gas.yaml (C/H/O).

    Note: both run inside Cantera's Gibbs minimizer with related NASA-9 databases;
    this verifies species-set completeness and high-T polynomial consistency, not
    an independent code validation against a published NASA CEA run.
    """
    all_sp = ct.Species.list_from_file("nasa_gas.yaml")
    cho_sp = [
        sp for sp in all_sp
        if set(sp.composition.keys()).issubset({"C", "H", "O"}) and sp.charge == 0
    ]
    g_n = ct.Solution(thermo="ideal-gas", species=cho_sp)
    g_n2 = ct.Solution(thermo="ideal-gas", species=cho_sp)
    g_n.TPY = 298.15, 101325.0, "O2:1"
    h_o2_n = float(g_n.enthalpy_mass)
    g_n.TPY = 298.15, 101325.0, "CH4:1"
    h_ch4_n = float(g_n.enthalpy_mass)

    s_gri = MethaloxEquilibrium()
    cases = [
        ("20 bar OF=3.2 cryo",       20.0,     3.2, 90.0,  114.0),
        ("20 bar OF=3.2 dual_regen", 20.0,     3.2, 245.0, 492.0),
        ("20 bar OF=3.8 dual_regen", 20.0,     3.8, 245.0, 492.0),
        ("30 bar OF=3.2 bell_regen", 30.0,     3.2, 90.0,  340.0),
        ("68.95 bar OF=3.2 NBP",     68.94757, 3.2, 90.17, 111.66),
        ("68.95 bar OF=3.5 NBP",     68.94757, 3.5, 90.17, 111.66),
    ]
    print(f"Consistency check: {MECH} ({s_gri.g.n_species} sp) vs nasa_gas.yaml ({len(cho_sp)} C/H/O neutral sp)")
    for label, pc_bar, of, tox, tf in cases:
        r1 = s_gri.chamber_state(pc_bar * 1e5, of, tox, tf)
        p_ox, p_f = 1.2 * pc_bar * 1e5, 1.15 * pc_bar * 1e5
        h_mix = (
            of * (h_o2_n + _dh_coolprop("Oxygen", p_ox, tox))
            + (h_ch4_n + _dh_coolprop("Methane", p_f, tf))
        ) / (1.0 + of)
        g_n.TPY = 300.0, pc_bar * 1e5, f"O2:{of}, CH4:1"
        g_n.equilibrate("HP")
        g_n.HP = h_mix, pc_bar * 1e5
        g_n.equilibrate("HP")
        tc2 = float(g_n.T)
        m2 = float(g_n.mean_molecular_weight) * 1e-3
        rho2 = float(g_n.density_mass)
        g_n2.SPX = float(g_n.entropy_mass), pc_bar * 1e5 * 0.99, g_n.X.copy()
        g_n2.equilibrate("SP")
        gam2 = math.log(1.0 / 0.99) / math.log(rho2 / float(g_n2.density_mass))
        print(
            f"  {label:26s} | dTc={r1['T_c_K']-tc2:+5.2f} K ({r1['T_c_K']:.1f} vs {tc2:.1f}) "
            f"| dM={1e3*(r1['M_mol']-m2):+6.4f} g/mol | dgam_eq={r1['gamma_eq']-gam2:+.5f}"
        )


def main() -> None:
    ap = argparse.ArgumentParser(description="Cantera CH4/O2 equilibrium table generator & live query tool.")
    ap.add_argument("--query", action="store_true", help="Run a live single-point equilibrium + nozzle expansion query (JSON).")
    ap.add_argument("--check", action="store_true", help="Cross-check gri30_highT.yaml against Cantera nasa_gas.yaml (C/H/O).")
    ap.add_argument("--pc-bar", type=float, default=20.0)
    ap.add_argument("--of", type=float, default=3.2)
    ap.add_argument("--t-ox", type=float, default=90.0)
    ap.add_argument("--t-fuel", type=float, default=114.0)
    ap.add_argument("--eps", type=float, default=10.0)
    ap.add_argument("--pa-bar", type=float, default=1.01325)
    args = ap.parse_args()

    if args.check:
        check_against_nasa_gas()
    elif args.query:
        solver = MethaloxEquilibrium()
        out = solver.nozzle_expansion(
            args.pc_bar * 1e5, args.of, args.t_ox, args.t_fuel, args.eps, args.pa_bar * 1e5
        )
        print(json.dumps(out, indent=2))
    else:
        generate_table()


if __name__ == "__main__":
    main()
