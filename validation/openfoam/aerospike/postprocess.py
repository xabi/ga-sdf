#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "matplotlib"]
# ///
"""
Post-processing and exact wedgeFront PolyCollection visualization for the
OpenFOAM 2D axisymmetric supersonic aerospike CFD validation (rhoCentralFoam, k-omega SST).

Usage:
    uv run validation/openfoam/aerospike/postprocess.py [--plot output/openfoam/aerospike/aerospike_validation.png]
"""
import argparse
import math
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.patches import Polygon

WEDGE_MULT = 360.0 / 5.0  # 5-deg wedge -> 72x full annulus
G0 = 9.80665
A_T_REF = 1.91317e-3      # m^2
P_C_REF = 3.0e6           # Pa

# Known cases: (dir_name, label, p_amb_Pa, R_ch_in_m, R_ch_out_m, R_cowl_out_mm)
KNOWN_CASES = [
    ("case_fixed_code_design",   "fixed_code_design   (p_a=37.6 kPa)",  37611.8,  0.057748, 0.087537, 95.24),
    ("case_fixed_code_sealevel", "fixed_code_sealevel (p_a=101.3 kPa)", 101325.0, 0.057748, 0.087537, 95.24),
    ("case_tilted_design",       "tilted_design       (p_a=37.6 kPa)",  37611.8,  0.057748, 0.094037, 101.74),
    ("case_tilted_sealevel",     "tilted_sealevel     (p_a=101.3 kPa)", 101325.0, 0.057748, 0.094037, 101.74),
    ("case_as_built_design",     "as_built_legacy     (p_a=37.6 kPa)",  37611.8,  0.057748, 0.084537, 92.24),
]


def latest_time_dir(case_dir):
    times = []
    for entry in os.listdir(case_dir):
        full = os.path.join(case_dir, entry)
        if not os.path.isdir(full):
            continue
        try:
            t = float(entry)
        except ValueError:
            continue
        if t > 0 and os.path.exists(os.path.join(full, "Ma")):
            times.append((t, entry))
    if not times:
        return None
    times.sort()
    return times[-1][1]


def read_foam_scalar(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    return np.fromstring(m.group(2), sep="\n", dtype=np.float64)


def read_foam_vector(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    n = int(m.group(1))
    nums = np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ", dtype=np.float64)
    return nums.reshape((n, 3))


def read_polymesh(case_dir):
    pm = os.path.join(case_dir, "constant", "polyMesh")
    txt = open(os.path.join(pm, "points")).read()
    m = re.search(r"\n(\d+)\s*\(\s*\n(.*?)\n\)", txt, re.S)
    n_pts = int(m.group(1))
    pts = np.fromstring(m.group(2).replace("(", " ").replace(")", " "), sep=" ", dtype=np.float64).reshape((n_pts, 3))

    faces = []
    in_list = False
    with open(os.path.join(pm, "faces")) as f:
        for line in f:
            s = line.strip()
            if not in_list:
                if s == "(":
                    in_list = True
                continue
            if s == ")":
                break
            m2 = re.match(r"\d+\(([^)]+)\)", s)
            if m2:
                faces.append([int(v) for v in m2.group(1).split()])

    txt_o = open(os.path.join(pm, "owner")).read()
    mo = re.search(r"\n(\d+)\s*\(\s*\n(.*?)\n\)", txt_o, re.S)
    owner = np.fromstring(mo.group(2), sep="\n", dtype=np.int64)

    txt_b = open(os.path.join(pm, "boundary")).read()
    patches = {}
    for mp in re.finditer(r"(\w+)\s*\{([^{}]*)\}", txt_b):
        name, body = mp.group(1), mp.group(2)
        nf = re.search(r"nFaces\s+(\d+)\s*;", body)
        sf = re.search(r"startFace\s+(\d+)\s*;", body)
        if nf and sf:
            patches[name] = (int(sf.group(1)), int(nf.group(1)))
    return pts, faces, owner, patches


def load_case_cells(case_dir, time_name=None):
    if time_name is None:
        time_name = latest_time_dir(case_dir)
    pts, faces, owner, patches = read_polymesh(case_dir)
    tdir = os.path.join(case_dir, time_name)
    Ma = read_foam_scalar(os.path.join(tdir, "Ma"))
    p  = read_foam_scalar(os.path.join(tdir, "p"))
    T  = read_foam_scalar(os.path.join(tdir, "T"))
    U  = read_foam_vector(os.path.join(tdir, "U"))

    sf, nf = patches["wedgeFront"]
    polys = []
    cids = np.empty(nf, dtype=np.int64)
    for k in range(nf):
        fid = sf + k
        cids[k] = owner[fid]
        polys.append(pts[faces[fid], :2] * 1e3)

    sf_s, nf_s = patches["spikeWall"]
    xs_w, rs_w, ps_w = [], [], []
    for k in range(nf_s):
        fid = sf_s + k
        cid = owner[fid]
        fc = pts[faces[fid], :2].mean(axis=0) * 1e3
        xs_w.append(fc[0]); rs_w.append(fc[1]); ps_w.append(p[cid])
    order = np.argsort(xs_w)
    spike_wall = (np.array(xs_w)[order], np.array(rs_w)[order], np.array(ps_w)[order])

    sf_c, nf_c = patches["cowlWall"]
    xc_w, rc_w = [], []
    for k in range(nf_c):
        fc = pts[faces[sf_c + k], :2].mean(axis=0) * 1e3
        xc_w.append(fc[0]); rc_w.append(fc[1])
    oc = np.argsort(xc_w)
    cowl_wall = (np.array(xc_w)[oc], np.array(rc_w)[oc])

    return {
        "time": time_name, "polys": polys, "cids": cids,
        "Ma": Ma, "p": p, "T": T, "U": U,
        "spike_wall": spike_wall, "cowl_wall": cowl_wall,
    }


def prandtl_meyer(M, g=1.20):
    if M <= 1.0:
        return 0.0
    r = math.sqrt((g + 1) / (g - 1))
    return r * math.atan(math.sqrt((g - 1) / (g + 1) * (M * M - 1))) - math.atan(math.sqrt(M * M - 1))


def area_mach_ratio(M, g=1.20):
    ex = (g + 1) / (2 * (g - 1))
    return (1.0 / M) * ((2.0 / (g + 1)) * (1.0 + 0.5 * (g - 1) * M * M)) ** ex


def angelino_profile(R_e_mm=78.037, eps=10.0, g=1.20, M_e=3.281, p_c=P_C_REF):
    nu_e = prandtl_meyer(M_e, g)
    xs, rs, ps, Ms = [], [], [], []
    for M in np.linspace(1.0001, M_e, 600):
        nu = prandtl_meyer(M, g)
        mu = math.asin(1.0 / M)
        al = nu_e - nu
        ar = area_mach_ratio(M, g)
        term = min(max((ar / eps) * math.sin(al + mu) / math.sin(mu), 0.0), 1.0)
        r = R_e_mm * math.sqrt(1.0 - term)
        x = (R_e_mm - r) / math.tan(al + mu)
        p_ratio = (1.0 + 0.5 * (g - 1) * M * M) ** (-g / (g - 1))
        xs.append(x); rs.append(r); ps.append(p_c * p_ratio); Ms.append(M)
        if x >= 102.33:
            break
    return np.array(xs), np.array(rs), np.array(ps), np.array(Ms)


def time_avg_stats(cdir, pa, rin, rout, t0=0.00030):
    pp = os.path.join(cdir, "postProcessing")

    def read_sfv(name):
        ts, vs = [], []
        for line in open(os.path.join(pp, name, "0", "surfaceFieldValue.dat")):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            n = [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", s)]
            ts.append(n[0]); vs.append(n[1:])
        return np.array(ts), np.array(vs)

    def read_f(name):
        ts, fx, fxv = [], [], []
        for line in open(os.path.join(pp, name, "0", "force.dat")):
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            n = [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", s)]
            ts.append(n[0]); fx.append(n[1]); fxv.append(n[7])
        return np.array(ts), np.array(fx), np.array(fxv)

    tm, vm = read_sfv("massFlowInlet")
    _,  vp = read_sfv("pInletAvg")
    _,  vb = read_sfv("pBaseAvg")
    _, fsp, fspv = read_f("forcesSpike")
    _, fbs, _    = read_f("forcesBase")
    _, fcw, _    = read_f("forcesCowl")

    sel = tm >= t0
    if sel.sum() < 5:
        sel = np.arange(len(tm)) >= int(0.6 * len(tm))

    mdot = -vm[sel, 0] * WEDGE_MULT
    p_in, ux_in, rho_in = vp[sel, 0], vp[sel, 1], vp[sel, 4]
    A_in = math.pi * (rout**2 - rin**2)

    Fin  = ((p_in - pa) + rho_in * ux_in**2) * A_in
    Fsp  = -fsp[sel] * WEDGE_MULT
    Fspv = -fspv[sel] * WEDGE_MULT
    Fbs  = -fbs[sel] * WEDGE_MULT
    Fcw  = -fcw[sel] * WEDGE_MULT
    Ftot = Fin + Fsp + Fbs + Fcw
    pb   = vb[sel, 0]

    return {
        "t_range_ms": (tm[sel][0] * 1e3, tm[sel][-1] * 1e3),
        "m_dot": mdot.mean(), "m_std": mdot.std(),
        "p_base": pb.mean(), "p_base_std": pb.std(),
        "F_in": Fin.mean(), "F_cowl": Fcw.mean(),
        "F_spike": Fsp.mean(), "F_spike_visc": Fspv.mean(),
        "F_base": Fbs.mean(), "F_tot": Ftot.mean(), "F_std": Ftot.std(),
        "Isp": Ftot.mean() / (mdot.mean() * G0),
        "CF": Ftot.mean() / (P_C_REF * A_T_REF),
    }


def draw_solid_body(ax, spike_wall, cowl_wall, R_cowl_out_mm, mirror=1.0):
    xs, rs, _ = spike_wall
    sp_poly = np.vstack([[[xs[0], 0.0]], np.column_stack([xs, rs]), [[102.329, 23.723], [102.329, 0.0]]])
    sp_poly[:, 1] *= mirror
    ax.add_patch(Polygon(sp_poly, closed=True, facecolor="#2b303a", edgecolor="#9aa4b2", lw=0.9, zorder=5))

    xc, rc = cowl_wall
    cw_poly = np.vstack([np.column_stack([xc, rc]), [[0.0, 78.037], [0.0, R_cowl_out_mm], [xc[0], R_cowl_out_mm]]])
    cw_poly[:, 1] *= mirror
    ax.add_patch(Polygon(cw_poly, closed=True, facecolor="#2b303a", edgecolor="#9aa4b2", lw=0.9, zorder=5))


def plot_polys(ax, data, field_vals, cmap, vmin, vmax, mirror=1.0):
    polys = [np.column_stack([p[:, 0], p[:, 1] * mirror]) for p in data["polys"]]
    pc = PolyCollection(polys, array=field_vals[data["cids"]], cmap=cmap,
                        edgecolor="none", antialiased=False, zorder=2)
    pc.set_clim(vmin, vmax)
    ax.add_collection(pc)
    return pc


def make_comparison_plot(base, found_stats, out_path):
    # Pick design + sea-level pair (prefer fixed_code if both exist, else tilted)
    if "case_fixed_code_design" in found_stats and "case_fixed_code_sealevel" in found_stats:
        k_des, k_sl = "case_fixed_code_design", "case_fixed_code_sealevel"
    elif "case_tilted_design" in found_stats and "case_tilted_sealevel" in found_stats:
        k_des, k_sl = "case_tilted_design", "case_tilted_sealevel"
    else:
        print("Skipping 3-row figure (need both a design and sea-level case in", base, ")")
        return

    meta = {c[0]: c for c in KNOWN_CASES}
    d_des = load_case_cells(os.path.join(base, k_des))
    d_sl  = load_case_cells(os.path.join(base, k_sl))
    s_des, s_sl = found_stats[k_des], found_stats[k_sl]
    rc_des, rc_sl = meta[k_des][5], meta[k_sl][5]

    has_asb = "case_as_built_design" in found_stats
    d_asb = load_case_cells(os.path.join(base, "case_as_built_design")) if has_asb else None
    s_asb = found_stats.get("case_as_built_design")

    fig = plt.figure(figsize=(14, 12.5), dpi=160, facecolor="#0f1117")
    gs = fig.add_gridspec(3, 2, height_ratios=[1.35, 1.05, 1.0], hspace=0.34, wspace=0.22)

    ax1 = fig.add_subplot(gs[0, :])
    ax1.set_facecolor("#0f1117")
    pc_top = plot_polys(ax1, d_des, d_des["Ma"], "inferno", 0.0, 3.8, mirror=+1.0)
    plot_polys(ax1, d_sl, d_sl["Ma"], "inferno", 0.0, 3.8, mirror=-1.0)
    draw_solid_body(ax1, d_des["spike_wall"], d_des["cowl_wall"], rc_des, mirror=+1.0)
    draw_solid_body(ax1, d_sl["spike_wall"],  d_sl["cowl_wall"],  rc_sl,  mirror=-1.0)
    ax1.axhline(0, color="#6ee7b7", ls="--", lw=0.9, alpha=0.8, zorder=6)
    ax1.set_xlim(-108, 360); ax1.set_ylim(-145, 145); ax1.set_aspect("equal")
    ax1.text(-102, 120, f"HAUT : Altitude nominale (37,6 kPa) — F = {s_des['F_tot']:.0f} N, Isp = {s_des['Isp']:.1f} s",
             color="white", fontsize=8.8, fontweight="bold", bbox=dict(facecolor="#181c26", alpha=0.88, edgecolor="#4b5563"))
    ax1.text(-102, -135, f"BAS : Niveau mer (101,3 kPa) — F = {s_sl['F_tot']:.0f} N, Isp = {s_sl['Isp']:.1f} s (base +{s_sl['F_base']:.0f} N)",
             color="#fde68a", fontsize=8.8, fontweight="bold", bbox=dict(facecolor="#181c26", alpha=0.88, edgecolor="#92400e"))
    ax1.set_title("Aérospike toroïdal 10 kN Methalox — Champ de Mach (OpenFOAM rhoCentralFoam k-ω SST)",
                  color="white", fontsize=11.5, fontweight="bold", pad=8)
    ax1.set_ylabel("Rayon r [mm]", color="#d1d5db")
    ax1.set_xlabel("x [mm] (lèvre sonique à x = 0, troncature 42 % à x = 102,3 mm)", color="#d1d5db")
    ax1.tick_params(colors="#d1d5db")
    cb1 = plt.colorbar(pc_top, ax=ax1, pad=0.015, fraction=0.025)
    cb1.set_label("Nombre de Mach", color="#d1d5db"); cb1.ax.tick_params(colors="#d1d5db")

    ax2 = fig.add_subplot(gs[1, 0])
    ax2.set_facecolor("#0f1117")
    if has_asb:
        plot_polys(ax2, d_asb, d_asb["Ma"], "inferno", 0.0, 3.8, mirror=+1.0)
        draw_solid_body(ax2, d_asb["spike_wall"], d_asb["cowl_wall"], 92.24, mirror=+1.0)
        ax2.set_title(f"Avant correction (col pincé 1,46 mm = 37 % A_t)\nṁ = {s_asb['m_dot']:.2f} kg/s | F = {s_asb['F_tot']:.0f} N | Isp = {s_asb['Isp']:.1f} s",
                      color="#fca5a5", fontsize=10, fontweight="bold")
    else:
        plot_polys(ax2, d_des, d_des["T"], "magma", 300.0, 3500.0, mirror=+1.0)
        draw_solid_body(ax2, d_des["spike_wall"], d_des["cowl_wall"], rc_des, mirror=+1.0)
        ax2.set_title("Température statique T [K] — Altitude nominale", color="white", fontsize=10, fontweight="bold")
    ax2.set_xlim(-60, 220); ax2.set_ylim(0, 130); ax2.set_aspect("equal")
    ax2.set_xlabel("x [mm]", color="#d1d5db"); ax2.set_ylabel("r [mm]", color="#d1d5db")
    ax2.tick_params(colors="#d1d5db")

    ax3 = fig.add_subplot(gs[1, 1])
    ax3.set_facecolor("#0f1117")
    pc_p = plot_polys(ax3, d_des, np.log10(np.clip(d_des["p"] / 1e5, 0.08, 32)), "viridis", -1.0, 1.5, mirror=+1.0)
    plot_polys(ax3, d_sl, np.log10(np.clip(d_sl["p"] / 1e5, 0.08, 32)), "viridis", -1.0, 1.5, mirror=-1.0)
    draw_solid_body(ax3, d_des["spike_wall"], d_des["cowl_wall"], rc_des, mirror=+1.0)
    draw_solid_body(ax3, d_sl["spike_wall"],  d_sl["cowl_wall"],  rc_sl,  mirror=-1.0)
    ax3.axhline(0, color="#6ee7b7", ls="--", lw=0.8, zorder=6)
    ax3.set_xlim(-40, 220); ax3.set_ylim(-115, 115); ax3.set_aspect("equal")
    ax3.set_title("Pression statique log10(p [bar]) — Haut: 37,6 kPa | Bas: 101,3 kPa", color="white", fontsize=10, fontweight="bold")
    ax3.set_xlabel("x [mm]", color="#d1d5db"); ax3.set_ylabel("r [mm]", color="#d1d5db")
    ax3.tick_params(colors="#d1d5db")
    cb3 = plt.colorbar(pc_p, ax=ax3, pad=0.02, fraction=0.04)
    cb3.set_label("log10(p [bar])", color="#d1d5db"); cb3.ax.tick_params(colors="#d1d5db")

    ax4 = fig.add_subplot(gs[2, 0])
    ax4.set_facecolor("#161922")
    xa, _, pa_an, _ = angelino_profile()
    ax4.semilogy(xa, pa_an / 1e5, color="#38bdf8", lw=2.2, ls="--", label="Angelino 1964 (isentropique 1D)")
    curves = [
        (d_des, "#fb923c", f"OpenFOAM — Altitude 37,6 kPa (Isp {s_des['Isp']:.0f} s)"),
        (d_sl,  "#facc15", f"OpenFOAM — Niveau mer 101,3 kPa (Isp {s_sl['Isp']:.0f} s)"),
    ]
    if has_asb:
        curves.append((d_asb, "#f87171", f"Avant correction (col pincé 37 % A_t, Isp {s_asb['Isp']:.0f} s)"))
    for d, col, lbl in curves:
        xw, _, pw = d["spike_wall"]
        sel = xw >= -3.7
        ax4.semilogy(xw[sel], pw[sel] / 1e5, color=col, lw=1.8, label=lbl)
    ax4.axhline(0.3761, color="#94a3b8", ls=":", lw=1.0, label="p_e = 0,376 bar")
    ax4.axhline(1.01325, color="#fde68a", ls=":", lw=1.0, label="p_SL = 1,013 bar")
    ax4.set_xlim(-4, 104); ax4.set_ylim(0.15, 35)
    ax4.set_xlabel("Position axiale le long du spike x [mm]", color="#d1d5db")
    ax4.set_ylabel("Pression pariétale p [bar] (log)", color="#d1d5db")
    ax4.set_title("Pression sur la rampe Prandtl-Meyer : Théorie Angelino vs OpenFOAM", color="white", fontsize=10, fontweight="bold")
    ax4.grid(True, which="both", color="#2d3343", lw=0.5)
    ax4.tick_params(colors="#d1d5db")
    ax4.legend(fontsize=7.5, facecolor="#1f2430", edgecolor="#374151", labelcolor="white", loc="upper right")

    ax5 = fig.add_subplot(gs[2, 1])
    ax5.set_facecolor("#161922")
    cats = ["Idéal 1D\nAltitude", "OF Incliné\nAltitude", "Idéal Aéro\nMer", "Idéal Cloche\nMer", "OF Incliné\nMer"]
    isps = [308.9, s_des["Isp"], 281.9, 268.3, s_sl["Isp"]]
    cols = ["#38bdf8", "#fb923c", "#60a5fa", "#94a3b8", "#facc15"]
    if has_asb:
        cats.append("OF Avant\n(pincé)")
        isps.append(s_asb["Isp"])
        cols.append("#f87171")
    bars = ax5.bar(cats, isps, color=cols, edgecolor="#e5e7eb", linewidth=0.6, width=0.62)
    for b, val in zip(bars, isps):
        ax5.text(b.get_x() + b.get_width() / 2, val + 5, f"{val:.1f} s", ha="center", va="bottom",
                 color="white", fontsize=8.5, fontweight="bold")
    ax5.set_ylim(0, 355)
    ax5.set_ylabel("Impulsion spécifique Isp [s]", color="#d1d5db")
    ax5.set_title("Synthèse Isp : Modèle 1D vs CFD OpenFOAM (troncature 42 %)", color="white", fontsize=10, fontweight="bold")
    ax5.grid(True, axis="y", color="#2d3343", lw=0.5)
    ax5.tick_params(colors="#d1d5db", labelsize=8)

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    plt.savefig(out_path, dpi=160, bbox_inches="tight", facecolor=fig.get_facecolor())
    print("Saved plot:", out_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="output/openfoam/aerospike", help="Base directory containing OpenFOAM cases")
    ap.add_argument("--plot", default="output/openfoam/aerospike/aerospike_validation.png", help="Output PNG path")
    ap.add_argument("--no-plot", action="store_true", help="Print table only, do not write PNG")
    args = ap.parse_args()

    found = {}
    print("\n================ OPENFOAM AEROSPIKE SUMMARY (t in [0.30, 0.55] ms) ================")
    for dname, label, pa, rin, rout, _ in KNOWN_CASES:
        cdir = os.path.join(args.base, dname)
        dat = os.path.join(cdir, "postProcessing", "massFlowInlet", "0", "surfaceFieldValue.dat")
        if not os.path.exists(dat):
            continue
        s = time_avg_stats(cdir, pa, rin, rout)
        found[dname] = s
        print(f"{label:38s} | m_dot={s['m_dot']:.3f}±{s['m_std']:.3f} kg/s | "
              f"F={s['F_tot']:.0f}±{s['F_std']:.0f} N | Isp={s['Isp']:.1f} s | "
              f"C_F={s['CF']:.3f} | p_base={s['p_base']/1e3:.1f} kPa ({s['p_base']/pa:.2f}×p_a, F_base={s['F_base']:+.0f} N)")
    print("===================================================================================\n")

    if not found:
        print("No completed cases found in", args.base)
        return
    if not args.no_plot:
        make_comparison_plot(args.base, found, args.plot)


if __name__ == "__main__":
    main()
