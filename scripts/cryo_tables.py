#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11,<3.14"
# dependencies = [
#     "CoolProp>=6.6",
# ]
# ///
"""
Generate the cryogenic coolant property tables used by GaSdf (src/physics/data/).

Single-phase states of methane and oxygen on a (p, T) grid, plus saturation lines,
from CoolProp's reference equations of state (Setzmann & Wagner for CH4,
Schmidt & Wagner for O2) and their transport correlations. Julia only reads the
CSV files; this script documents their provenance and regenerates them.

    uv run scripts/cryo_tables.py
"""
from pathlib import Path

import CoolProp
from CoolProp.CoolProp import PropsSI

OUT = Path(__file__).resolve().parent.parent / "src" / "physics" / "data"
# Extended to 1200 K so supercritical film/wall corrections (Jackson-Hall) can evaluate
# ρ(p, T_wc) and h(p, T_wc) at hot-channel wall temperatures. Note: CH4 above 625 K
# extrapolates smoothly beyond Setzmann & Wagner's nominal fit (ideal-gas limit).
FLUIDS = {"ch4": ("Methane", 96.0, 1200.0), "o2": ("Oxygen", 70.0, 1200.0)}
PRESSURES_MPA = [1.0, 2.0, 3.0, 4.0, 4.5, 5.0, 6.0, 8.0, 10.0, 12.0]


def temperatures(t_lo, t_hi):
    # 2 K across liquid/saturation/pseudo-critical, 5 K up to 520 K, 20 K above (smooth gas).
    ts = [t_lo + 2.0 * i for i in range(int((250.0 - t_lo) // 2) + 1)]
    t = ts[-1] + 5.0
    while t <= min(520.0, t_hi) + 1e-9:
        ts.append(t)
        t += 5.0
    t = ts[-1] + 20.0
    while t <= t_hi + 1e-9:
        ts.append(t)
        t += 20.0
    return ts


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    states = OUT / "cryo_states.csv"
    sat = OUT / "cryo_saturation.csv"
    with states.open("w") as fs, sat.open("w") as fsat:
        fs.write(f"# CoolProp {CoolProp.__version__}: single-phase states. gas=1 above Tsat (p < p_crit) or supercritical\n")
        fs.write("fluid,p_MPa,T_K,rho_kg_m3,cp_J_kgK,mu_Pa_s,k_W_mK,h_J_kg,gas\n")
        fsat.write(f"# CoolProp {CoolProp.__version__}: saturation line\n")
        fsat.write("fluid,p_MPa,Tsat_K,h_liq_J_kg,h_vap_J_kg,p_crit_MPa,T_crit_K\n")
        for key, (name, t_lo, t_hi) in FLUIDS.items():
            pc = PropsSI("pcrit", name) / 1e6
            tc = PropsSI("Tcrit", name)
            for p in PRESSURES_MPA:
                pa = p * 1e6
                tsat = PropsSI("T", "P", pa, "Q", 0, name) if p < pc else None
                if tsat is not None:
                    hl = PropsSI("H", "P", pa, "Q", 0, name)
                    hv = PropsSI("H", "P", pa, "Q", 1, name)
                    fsat.write(f"{key},{p},{tsat:.4f},{hl:.6g},{hv:.6g},{pc:.5f},{tc:.4f}\n")
                for t in temperatures(t_lo, t_hi):
                    if tsat is not None and abs(t - tsat) < 0.05:
                        continue  # avoid evaluating exactly on the saturation line
                    vals = [PropsSI(q, "P", pa, "T", t, name) for q in ("D", "C", "V", "L", "H")]
                    gas = int(tsat is None and t > tc or tsat is not None and t > tsat)
                    fs.write(f"{key},{p},{t:g},{vals[0]:.6g},{vals[1]:.6g},{vals[2]:.6g},"
                             f"{vals[3]:.6g},{vals[4]:.6g},{gas}\n")
    print(f"wrote {states} and {sat}")


if __name__ == "__main__":
    main()
