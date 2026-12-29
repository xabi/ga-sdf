#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "matplotlib"]
# ///
"""
Post-process the 2D axisymmetric OpenFOAM study of heat flux under the 20 bar
aerospike blunt cooled lip & outer LOX collector rim.

Reports:
  - Time-averaged (second half of run) wall heat flux q'' [MW/m²] and full-360°
    power Q [kW] on cowlWall (throat reference), cowlLipInnerWall (5.5 mm skirt),
    cowlLipNoseWall (4 mm nose), cowlCollectorRimWall (19.4 mm collector underside),
    and cowlOuterWall.
  - Ratios q_rim / q_bartz_lip(z=0) AND q_rim / q_cfd_cowl_throat (internal CFD ratio).
  - Near-wall recirculation gas temperature & speed from probes (2 mm below rim).
  - Patch y+ ranges and inlet mass-flow check vs 1D sizing (3.06 kg/s).
  - Diagnostic figure showing Mach, temperature, recirculation flow, and radial q''(r).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

WEDGE_MULT = 360.0 / 5.0  # 5-deg wedge -> full 360-deg annulus
BASE_DIR = Path("output/openfoam/aerospike_rim")


def latest_time_dir(case_dir: Path) -> str | None:
    times = []
    for entry in case_dir.iterdir():
        if not entry.is_dir():
            continue
        try:
            t = float(entry.name)
        except ValueError:
            continue
        if t > 0 and (entry / "Ma").exists():
            times.append((t, entry.name))
    if not times:
        return None
    times.sort()
    return times[-1][1]


def parse_wall_heat_flux_dat(case_dir: Path) -> dict[str, dict[str, np.ndarray]]:
    path = case_dir / "postProcessing" / "wallHeatFlux" / "0" / "wallHeatFlux.dat"
    if not path.exists():
        return {}
    by_patch: dict[str, list[tuple[float, float, float, float]]] = {}
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 5:
                continue
            t = float(parts[0])
            patch = parts[1]
            # OpenFOAM wallHeatFlux is negative for heat INTO the wall; negate so >0 = heating wall
            q_min = float(parts[2])
            q_max = float(parts[3])
            q_int = float(parts[4])
            by_patch.setdefault(patch, []).append((t, -q_min, -q_max, -q_int))
    out = {}
    for patch, rows in by_patch.items():
        arr = np.array(rows, dtype=np.float64)
        out[patch] = {
            "t": arr[:, 0],
            "q_peak_MW": arr[:, 1] * 1e-6,   # max heating flux into wall
            "q_low_MW": arr[:, 2] * 1e-6,    # min heating flux into wall
            "Q_360_kW": arr[:, 3] * WEDGE_MULT * 1e-3,
        }
    return out


def parse_yplus_dat(case_dir: Path) -> dict[str, tuple[float, float, float]]:
    path = case_dir / "postProcessing" / "yPlus" / "0" / "yPlus.dat"
    if not path.exists():
        return {}
    last: dict[str, tuple[float, float, float]] = {}
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 5:
                last[parts[1]] = (float(parts[2]), float(parts[4]), float(parts[3]))  # min, avg, max
    return last


def parse_massflow_dat(case_dir: Path, name: str = "massFlowThroat") -> tuple[float, float]:
    path = case_dir / "postProcessing" / name / "0" / "surfaceFieldValue.dat"
    if not path.exists():
        return math.nan, math.nan
    ts, vals = [], []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2:
                ts.append(float(parts[0]))
                vals.append(abs(float(parts[1])) * WEDGE_MULT)
    if not ts:
        return math.nan, math.nan
    t = np.array(ts)
    v = np.array(vals)
    mask = t >= max(0.5 * t[-1], t[-1] - 0.0003)
    return float(np.mean(v[mask])), float(np.std(v[mask]))


def parse_probes_scalar(case_dir: Path, field: str) -> tuple[np.ndarray, np.ndarray]:
    path = case_dir / "postProcessing" / "rimProbes" / "0" / field
    if not path.exists():
        return np.array([]), np.array([])
    ts, rows = [], []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            ts.append(float(parts[0]))
            rows.append([float(x) for x in parts[1:]])
    return np.array(ts), np.array(rows)


def parse_probes_vector(case_dir: Path) -> tuple[np.ndarray, np.ndarray]:
    path = case_dir / "postProcessing" / "rimProbes" / "0" / "U"
    if not path.exists():
        return np.array([]), np.array([])
    ts, rows = [], []
    with path.open() as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            m = re.match(r"^(\S+)\s+(.*)$", s)
            if not m:
                continue
            ts.append(float(m.group(1)))
            vecs = re.findall(r"\(([^)]+)\)", m.group(2))
            rows.append([[float(x) for x in v.split()] for v in vecs])
    return np.array(ts), np.array(rows)


def read_patch_field(field_path: Path, patch_name: str) -> np.ndarray | None:
    if not field_path.exists():
        return None
    txt = field_path.read_text()
    m = re.search(rf"\b{re.escape(patch_name)}\s*\{{([^{{}}]*)\}}", txt, re.S)
    if not m:
        return None
    body = m.group(1)
    mu = re.search(r"value\s+uniform\s+([^\s;]+)\s*;", body)
    if mu:
        return np.array([float(mu.group(1))])
    mn = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)\s*;", body, re.S)
    if mn:
        return np.fromstring(mn.group(2), sep="\n", dtype=np.float64)
    return None


def read_patch_centres(c_path: Path, patch_name: str) -> np.ndarray | None:
    if not c_path.exists():
        return None
    txt = c_path.read_text()
    m = re.search(rf"\b{re.escape(patch_name)}\s*\{{([^{{}}]*)\}}", txt, re.S)
    if not m:
        return None
    body = m.group(1)
    mn = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\)\s*;", body, re.S)
    if not mn:
        return None
    n = int(mn.group(1))
    nums = np.fromstring(mn.group(2).replace("(", " ").replace(")", " "), sep=" ", dtype=np.float64)
    return nums.reshape((n, 3))


def patch_areas_360_m2(meta: dict) -> dict[str, float]:
    r_e = meta["R_e_mm"] * 1e-3
    r_nose = meta["R_nose_mm"] * 1e-3
    r_col = meta["R_col_out_mm"] * 1e-3
    h_sk = abs(meta["z_bot_mm"]) * 1e-3
    return {
        "cowlLipInnerWall": 2.0 * math.pi * r_e * h_sk,
        "cowlLipNoseWall": math.pi * (r_nose**2 - r_e**2),
        "cowlCollectorRimWall": math.pi * (r_col**2 - r_nose**2),
    }


def summarize_case(case_dir: Path) -> dict | None:
    meta_path = case_dir / "case_meta.json"
    if not meta_path.exists():
        return None
    meta = json.loads(meta_path.read_text())
    tname = latest_time_dir(case_dir)
    if tname is None:
        return None
    tdir = case_dir / tname
    whf = parse_wall_heat_flux_dat(case_dir)
    yp = parse_yplus_dat(case_dir)
    mdot_th_mean, mdot_th_std = parse_massflow_dat(case_dir, "massFlowThroat")
    mdot_in_mean, mdot_in_std = parse_massflow_dat(case_dir, "massFlowInlet")
    areas = patch_areas_360_m2(meta)
    run_status = (case_dir / "run_status.txt").read_text().strip() if (case_dir / "run_status.txt").exists() else ""

    # Extract CFD throat-lip reference flux on cowlWall near z ∈ [0, 5] mm (X ∈ [-0.005, 0])
    q_cowl_cfd = read_patch_field(tdir / "wallHeatFlux", "cowlWall")
    c_cowl = read_patch_centres(tdir / "C", "cowlWall")
    q_cfd_throat_lip_MW = math.nan
    if q_cowl_cfd is not None and c_cowl is not None and len(q_cowl_cfd) == len(c_cowl):
        near_lip = c_cowl[:, 0] >= -0.005
        if np.any(near_lip):
            q_cfd_throat_lip_MW = float(np.mean(-q_cowl_cfd[near_lip])) * 1e-6

    # Time-average over trailing 0.30 ms window (matching convergence criterion)
    q_bartz_lip = meta["bartz_lip_q_MW_m2"]
    q_bartz_rim = meta["bartz_rim_q_MW_m2"]
    patch_stats = {}
    for pname in ("cowlWall", "cowlLipInnerWall", "cowlLipNoseWall", "cowlCollectorRimWall", "cowlOuterWall"):
        if pname not in whf:
            continue
        d = whf[pname]
        mask = d["t"] >= max(0.5 * d["t"][-1], d["t"][-1] - 0.0003)
        Q_mean = float(np.mean(d["Q_360_kW"][mask]))
        Q_std = float(np.std(d["Q_360_kW"][mask]))
        q_pk_mean = float(np.mean(d["q_peak_MW"][mask]))
        q_avg_MW = (Q_mean * 1e-3) / areas[pname] if pname in areas else math.nan
        patch_stats[pname] = {
            "Q_360_kW": Q_mean,
            "Q_std_kW": Q_std,
            "q_avg_MW": q_avg_MW,
            "q_peak_MW": q_pk_mean,
            "frac_bartz_lip": q_avg_MW / q_bartz_lip if not math.isnan(q_avg_MW) else math.nan,
            "frac_bartz_rim": q_avg_MW / q_bartz_rim if not math.isnan(q_avg_MW) else math.nan,
            "frac_cfd_lip": q_avg_MW / q_cfd_throat_lip_MW if (not math.isnan(q_avg_MW) and not math.isnan(q_cfd_throat_lip_MW) and q_cfd_throat_lip_MW > 0) else math.nan,
            "yplus": yp.get(pname, (math.nan, math.nan, math.nan)),
        }

    # Probes 2 mm below rim (tail average)
    tp, Tpr = parse_probes_scalar(case_dir, "T")
    _, Upr = parse_probes_vector(case_dir)
    probe_T, probe_U = [], []
    if len(tp) > 0:
        pmask = tp >= 0.5 * tp[-1]
        probe_T = [float(np.mean(Tpr[pmask, j])) for j in range(Tpr.shape[1])]
        if len(Upr) == len(tp):
            spd = np.linalg.norm(Upr[pmask], axis=2)
            probe_U = [float(np.mean(spd[:, j])) for j in range(spd.shape[1])]

    # Adiabatic patch temperature if adiabatic
    rim_Taw_mean = math.nan
    rim_Taw_max = math.nan
    if meta.get("adiabatic", False):
        Tr = read_patch_field(tdir / "T", "cowlCollectorRimWall")
        if Tr is not None:
            rim_Taw_mean = float(np.mean(Tr))
            rim_Taw_max = float(np.max(Tr))

    # Radial profile along z = z_bot (nose + rim) at latest time
    r_prof, q_prof = np.array([]), np.array([])
    rs_list, qs_list = [], []
    for pname in ("cowlLipNoseWall", "cowlCollectorRimWall"):
        qf = read_patch_field(tdir / "wallHeatFlux", pname)
        cf = read_patch_centres(tdir / "C", pname)
        if qf is not None and cf is not None and len(qf) == len(cf):
            rs_list.append(cf[:, 1] * 1e3)
            qs_list.append(-qf * 1e-6)
    if rs_list:
        r_prof = np.concatenate(rs_list)
        q_prof = np.concatenate(qs_list)
        order = np.argsort(r_prof)
        r_prof, q_prof = r_prof[order], q_prof[order]

    return {
        "name": case_dir.name,
        "meta": meta,
        "t_latest": float(tname),
        "run_status": run_status,
        "mdot_th_mean": mdot_th_mean,
        "mdot_th_std": mdot_th_std,
        "mdot_in_mean": mdot_in_mean,
        "mdot_in_std": mdot_in_std,
        "q_cfd_throat_lip_MW": q_cfd_throat_lip_MW,
        "patches": patch_stats,
        "probe_T": probe_T,
        "probe_U": probe_U,
        "rim_Taw_mean": rim_Taw_mean,
        "rim_Taw_max": rim_Taw_max,
        "r_prof_mm": r_prof,
        "q_prof_MW": q_prof,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=str(BASE_DIR))
    ap.add_argument("--plot", default="")
    args = ap.parse_args()
    base = Path(args.base)
    if not base.exists():
        print(f"No cases directory found at {base}")
        return

    cases = []
    for d in sorted(base.iterdir()):
        if d.is_dir() and not d.name.startswith("smoke") and not d.name.startswith("sl_coarse"):
            s = summarize_case(d)
            if s is not None:
                cases.append(s)

    if not cases:
        print(f"No completed cases found in {base}")
        return

    print("=" * 124)
    print("  OpenFOAM 2D Axisymmetric Aerospike Blunt Lip & Collector Rim Heat-Flux Summary (20 bar master)")
    print("=" * 124)
    for s in cases:
        m = s["meta"]
        md_str = (f"m_dot_throat={s['mdot_th_mean']:.2f}±{s['mdot_th_std']:.2f}"
                  if not math.isnan(s["mdot_th_mean"]) else f"m_dot_in={s['mdot_in_mean']:.2f}±{s['mdot_in_std']:.2f}")
        print(f"\n[{s['name']}]  P_amb={m['p_amb_Pa']/1e3:.2f} kPa  mesh={m['mesh_level']} ({m['n_cells_est']} cells)  "
              f"t_end={s['t_latest']*1e3:.2f} ms  {md_str} kg/s (1D={m['m_dot_1d_kg_s']:.2f})  {s['run_status']}")
        if m["adiabatic"]:
            print(f"  Adiabatic rim T_aw: mean={s['rim_Taw_mean']:.1f} K, max={s['rim_Taw_max']:.1f} K")
        else:
            print(f"  Bartz ref @ z=0: q_lip({m['bartz_lip_T_wall_K']:.0f}K)={m['bartz_lip_q_MW_m2']:.2f} MW/m², "
                  f"q_rim_ref({m['bartz_rim_T_wall_K']:.0f}K)={m['bartz_rim_q_MW_m2']:.2f} MW/m² | "
                  f"CFD cowlWall(z∈[0,5]mm)={s['q_cfd_throat_lip_MW']:.2f} MW/m²")
            for pname in ("cowlWall", "cowlLipInnerWall", "cowlLipNoseWall", "cowlCollectorRimWall", "cowlOuterWall"):
                if pname not in s["patches"]:
                    continue
                ps = s["patches"][pname]
                y0, ya, y1 = ps["yplus"]
                q_str = f"{ps['q_avg_MW']:6.2f}" if not math.isnan(ps["q_avg_MW"]) else "   n/a"
                fb_str = f"{100*ps['frac_bartz_rim']:5.1f}%" if not math.isnan(ps["frac_bartz_rim"]) else "   n/a"
                fc_str = f"{100*ps['frac_cfd_lip']:5.1f}%" if not math.isnan(ps["frac_cfd_lip"]) else "   n/a"
                print(f"  {pname:22s} | Q_360={ps['Q_360_kW']:6.1f}±{ps['Q_std_kW']:4.1f} kW | "
                      f"q_avg={q_str} MW/m² (pk {ps['q_peak_MW']:5.2f}) | "
                      f"/Bartz={fb_str} | /CFD_lip={fc_str} | y+={y0:4.1f}/{ya:4.1f}/{y1:5.1f}")
        if s["probe_T"]:
            pts_lbl = ["nose+2mm", "rim_in", "rim_mid", "rim_out", "rim_15mm"]
            p_str = ", ".join(f"{l}:{T:.0f}K/{U:.0f}m/s" for l, T, U in zip(pts_lbl, s["probe_T"], s["probe_U"]))
            print(f"  Probes (2 mm below rim): {p_str}")

    if args.plot:
        fig, ax = plt.subplots(figsize=(8, 4.5), dpi=150)
        for s in cases:
            if not s["meta"]["adiabatic"] and len(s["r_prof_mm"]) > 0:
                qref = s["meta"]["bartz_rim_q_MW_m2"]
                ax.plot(s["r_prof_mm"], 100.0 * s["q_prof_MW"] / qref, "-o", ms=3, label=s["name"])
        ax.axvline(cases[0]["meta"]["R_nose_mm"], color="k", ls="--", lw=1, label="lip nose / collector rim (R_e+4mm)")
        ax.axhline(25.0, color="tab:red", ls=":", lw=1, label="25% worst-case assumption")
        ax.axhline(11.0, color="tab:orange", ls=":", lw=1, label="11% unfavorable hand-estimate")
        ax.set_xlabel("Radius r [mm] along z = -5.5 mm bottom face")
        ax.set_ylabel("Local wall heat flux [% of Bartz lip z=0]")
        ax.set_title("OpenFOAM 2D RANS: Heat flux along aerospike blunt lip & collector rim")
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
        fig.tight_layout()
        Path(args.plot).parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(args.plot)
        print(f"\nSaved plot to {args.plot}")


if __name__ == "__main__":
    main()
