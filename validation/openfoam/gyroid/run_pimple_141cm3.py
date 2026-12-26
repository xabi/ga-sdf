#!/usr/bin/env python3
"""
Transient laminar pimpleFoam + coupled scalarTransport runner for the 141 cm^3
gyroid heat exchanger cell on a 1:1 conformal periodic mesh (`type cyclic;` +
`type uniformJump;`).

Supports:
  - Pilot mode (`--pilot-steps 200`): starts from a steady snapshot (e.g.
    c32_L3_sst_cold/1000), runs N time steps at CFL <= maxCo, verifies exact
    transient energy balance (with storage term), continuity, dt, s/step, and
    extrapolates total duration for discard + 2 equal windows of >= 5 FT.
  - Extend / full mode (`--end-time <sec>`): continues seamlessly from
    latestTime in the same case directory, then computes exact time-averaged
    integrals over two equal consecutive windows, writes:
      - `<case>/timeseries.csv` (t, dt, Co_max, dp_cell_Pa, h_wall_W_m2K, ...)
      - `<case>/windows_cold.csv` (2-row CSV for `check_141cm3.py cold <csv>`)
"""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import textwrap

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
BASE = os.path.join(REPO_ROOT, "output", "openfoam", "gyroid_141cm3")
OF_IMAGE = os.environ.get("OPENFOAM_IMAGE", "opencfd/openfoam-run:2406")
NP = int(os.environ.get("OPENFOAM_NP", "6"))
HOST_UID = os.getuid()
HOST_GID = os.getgid()

L_CELL = 0.008
A_WET_EXACT = 1.8413959313804396e-4
D_H = 3.3973885753674445e-3

COLD_PROPS = dict(
    name="pimple_cold",
    side="cold",
    Q=4.969215519457448e-6,
    rho=998.2,
    mu=0.001002,
    nu=1.0038068523342016e-6,
    cp=4182.0,
    k_th=0.598,
    alpha=1.432516358234875e-7,
    path=0.07604437157138403,
    header=80.61547151484159,
)

HOT_PROPS = dict(
    name="pimple_hot",
    side="hot",
    Q=5.1042096434682285e-6,
    rho=971.8,
    mu=0.000354,
    nu=3.642724840502161e-7,
    cp=4197.0,
    k_th=0.67,
    alpha=1.642702578204534e-7,
    path=0.091088,
    header=82.80547814994327,
)

SIDE_PROPS = {"cold": COLD_PROPS, "hot": HOT_PROPS}


def wf(cdir, rel, content):
    p = os.path.join(cdir, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(textwrap.dedent(content).lstrip())


def docker_of(case_dir, script):
    abs_dir = os.path.abspath(case_dir)
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{abs_dir}:/case",
        OF_IMAGE,
        "bash", "-lc",
        f"trap 'chown -R {HOST_UID}:{HOST_GID} /case' EXIT; set -e; cd /case; {script}",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"OpenFOAM failed in {case_dir}:\n{res.stderr}\n{res.stdout[-3000:]}")
    return res.stdout


def get_mesh_volume(mesh_case):
    for fn in ("log.checkMesh", "log.cm"):
        p = os.path.join(mesh_case, fn)
        if os.path.exists(p):
            cm = open(p).read()
            return float(re.search(r"Total volume\s*=\s*([0-9.eE+-]+)", cm).group(1).rstrip("."))
    raise FileNotFoundError(f"No checkMesh log in {mesh_case}")


def load_gyroid_wall_areas(case_dir):
    mesh = os.path.join(case_dir, "constant", "polyMesh")
    pt_txt = open(os.path.join(mesh, "points")).read().split("\n(\n", 1)[1].split("\n)", 1)[0]
    pts = [tuple(map(float, line.strip()[1:-1].split())) for line in pt_txt.splitlines() if line.strip()]
    fc_txt = open(os.path.join(mesh, "faces")).read().split("\n(\n", 1)[1].split("\n)", 1)[0]
    faces = [list(map(int, line.split("(", 1)[1].rstrip(")").split())) for line in fc_txt.splitlines() if "(" in line]
    bnd = open(os.path.join(mesh, "boundary")).read()
    m = re.search(r"\bgyroidWall\s*\{([^}]*)\}", bnd)
    start = int(re.search(r"startFace\s+(\d+);", m.group(1)).group(1))
    count = int(re.search(r"nFaces\s+(\d+);", m.group(1)).group(1))
    areas = []
    for f_idx in range(start, start + count):
        poly = [pts[i] for i in faces[f_idx]]
        edges = list(zip(poly, poly[1:] + poly[:1]))
        a = 0.5 * math.hypot(*(math.fsum(p[i] * q[j] - p[j] * q[i] for p, q in edges) for i, j in ((1, 2), (2, 0), (0, 1))))
        areas.append(a)
    return areas


def yplus_gt1_stats(case_dir, time_str, wall_areas):
    yp_path = os.path.join(case_dir, time_str, "yPlus")
    if not os.path.exists(yp_path):
        return float("nan"), float("nan"), float("nan"), float("nan")
    yp_txt = open(yp_path).read()
    ym = re.search(r"\bgyroidWall\s*\{[\s\S]*?List<scalar>\s+(\d+)\s*\((.*?)\)", yp_txt, re.S)
    if not ym:
        return float("nan"), float("nan"), float("nan"), float("nan")
    yvals = [float(x) for x in ym.group(2).split()]
    if len(yvals) != len(wall_areas):
        return float("nan"), float("nan"), float("nan"), float("nan")
    tot_a = math.fsum(wall_areas)
    gt1_a = math.fsum(a for a, y in zip(wall_areas, yvals) if y > 1.0)
    gt1_n = sum(1 for y in yvals if y > 1.0)
    avg_a = math.fsum(a * y for a, y in zip(wall_areas, yvals)) / tot_a
    return gt1_a / tot_a, gt1_n / len(yvals), avg_a, max(yvals)


def write_control_dict(cdir, cfg, *, start_from, stop_at, end_time, delta_t, max_co,
                       write_control, write_interval, purge_write=0):
    alpha_d = cfg["alpha"] / cfg["nu"]  # laminar: DT = alphaD * nu = alpha_mol
    wf(cdir, "system/controlDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
    application     pimpleFoam;
    startFrom       {start_from};
    startTime       0;
    stopAt          {stop_at};
    endTime         {end_time};
    deltaT          {delta_t:.8e};
    adjustTimeStep  yes;
    maxCo           {max_co};
    maxDeltaT       5e-4;
    writeControl    {write_control};
    writeInterval   {write_interval};
    purgeWrite      {purge_write};
    writeFormat     ascii;
    writePrecision  10;
    writeCompression off;
    timeFormat      general;
    timePrecision   8;
    runTimeModifiable true;

    functions
    {{
        scalarTransport
        {{
            type            scalarTransport;
            libs            (solverFunctionObjects);
            field           T;
            resetOnStartUp  false;
            alphaD          {alpha_d:.10f};
            alphaDt         0.0;
            nCorr           2;
            executeControl  timeStep;
            executeInterval 1;
            writeControl    writeTime;
        }}
        calcGradT
        {{
            type            grad;
            libs            (fieldFunctionObjects);
            field           T;
            result          gradT;
            executeControl  timeStep;
            executeInterval 1;
            writeControl    none;
        }}
        wallGradInt
        {{
            type            surfaceFieldValue;
            libs            (fieldFunctionObjects);
            regionType      patch;
            name            gyroidWall;
            operation       areaNormalIntegrate;
            fields          (gradT);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        fluxZMin
        {{
            type            surfaceFieldValue;
            libs            (fieldFunctionObjects);
            regionType      patch;
            name            zMin;
            operation       sum;
            fields          (phi);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        fluxZMax
        {{
            type            surfaceFieldValue;
            libs            (fieldFunctionObjects);
            regionType      patch;
            name            zMax;
            operation       sum;
            fields          (phi);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        volIntU
        {{
            type            volFieldValue;
            libs            (fieldFunctionObjects);
            regionType      all;
            operation       volIntegrate;
            fields          (U);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        volIntT
        {{
            type            volFieldValue;
            libs            (fieldFunctionObjects);
            regionType      all;
            operation       volIntegrate;
            fields          (T);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        calcUzZ
        {{
            type            exprField;
            libs            (fieldFunctionObjects);
            field           UzZ;
            expression      "U.z() * pos().z()";
            autowrite       false;
            executeControl  timeStep;
            executeInterval 1;
            writeControl    none;
        }}
        volIntUzZ
        {{
            type            volFieldValue;
            libs            (fieldFunctionObjects);
            regionType      all;
            operation       volIntegrate;
            fields          (UzZ);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        calcUzT
        {{
            type            exprField;
            libs            (fieldFunctionObjects);
            field           UzT;
            expression      "U.z() * T";
            autowrite       false;
            executeControl  timeStep;
            executeInterval 1;
            writeControl    none;
        }}
        volIntUzT
        {{
            type            volFieldValue;
            libs            (fieldFunctionObjects);
            regionType      all;
            operation       volIntegrate;
            fields          (UzT);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    timeStep;
            writeInterval   1;
            writeFields     false;
            log             false;
        }}
        yPlus
        {{
            type            yPlus;
            libs            (fieldFunctionObjects);
            executeControl  timeStep;
            executeInterval 1;
            writeControl    writeTime;
            log             false;
        }}
    }}
    """)


def setup_case(cdir, mesh_case, init_dir, cfg, *, delta_t, max_co):
    if os.path.exists(cdir):
        shutil.rmtree(cdir)
    os.makedirs(cdir)
    shutil.copytree(os.path.join(mesh_case, "constant", "polyMesh"), os.path.join(cdir, "constant", "polyMesh"))
    os.makedirs(os.path.join(cdir, "0"))
    for fld in ("U", "p", "T"):
        shutil.copy2(os.path.join(init_dir, fld), os.path.join(cdir, "0", fld))
    msp = os.path.join(init_dir, "uniform", "momentumSourceProperties")
    if os.path.exists(msp):
        os.makedirs(os.path.join(cdir, "0", "uniform"), exist_ok=True)
        shutil.copy2(msp, os.path.join(cdir, "0", "uniform", "momentumSourceProperties"))

    V_mesh = get_mesh_volume(mesh_case)
    A_fluid = V_mesh / L_CELL
    Ubar = cfg["Q"] / A_fluid

    wf(cdir, "constant/transportProperties", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object transportProperties; }}
    transportModel Newtonian;
    nu [0 2 -1 0 0 0 0] {cfg['nu']:.10e};
    """)

    wf(cdir, "constant/turbulenceProperties", """
    FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
    simulationType laminar;
    """)

    wf(cdir, "system/fvOptions", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object fvOptions; }}
    momentumSource
    {{
        type            meanVelocityForce;
        active          true;
        selectionMode   all;
        fields          (U);
        Ubar            (0 0 {Ubar:.10e});
        relaxation      1.0;
    }}
    """)

    wf(cdir, "system/fvSchemes", """
    FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
    ddtSchemes { default backward; }
    gradSchemes
    {
        default         cellLimited Gauss linear 1;
        grad(U)         cellLimited Gauss linear 1;
        grad(T)         cellLimited Gauss linear 1;
    }
    divSchemes
    {
        default         none;
        div(phi,U)      Gauss linearUpwind grad(U);
        div(phi,T)      Gauss linearUpwind grad(T);
        div((nuEff*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear limited corrected 0.5; }
    interpolationSchemes { default linear; }
    snGradSchemes { default limited corrected 0.5; }
    wallDist { method meshWave; }
    """)

    wf(cdir, "system/fvSolution", """
    FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
    solvers
    {
        p
        {
            solver          GAMG;
            smoother        GaussSeidel;
            tolerance       1e-7;
            relTol          0.01;
            maxIter         60;
        }
        pFinal
        {
            $p;
            tolerance       1e-7;
            relTol          0;
        }
        U
        {
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-8;
            relTol          0.01;
            maxIter         60;
        }
        UFinal
        {
            $U;
            tolerance       1e-8;
            relTol          0;
        }
        T
        {
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-10;
            relTol          0;
            maxIter         100;
        }
        TFinal
        {
            $T;
        }
    }
    PIMPLE
    {
        momentumPredictor        yes;
        nOuterCorrectors         1;
        nCorrectors              2;
        nNonOrthogonalCorrectors 1;
        pRefCell                 0;
        pRefValue                0;
    }
    relaxationFactors
    {
        fields    { p 1; }
        equations { U 1; T 1; ".*" 1; }
    }
    """)

    wf(cdir, "system/decomposeParDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object decomposeParDict; }}
    numberOfSubdomains {NP};
    method scotch;
    constraints
    {{
        preserveZ
        {{
            type    preservePatches;
            patches (zMin zMax);
            enabled true;
        }}
    }}
    """)

    return V_mesh, Ubar


def read_pp_series(cdir, fo_name, filename):
    """Read time-sorted (t, fields) across all postProcessing/<fo>/<t0>/<filename> dirs.
    When a continuation restarts from an earlier checkpoint t_restart, truncate any
    stale entries from the previous run with t >= t_restart so trajectories never interleave.
    """
    root = os.path.join(cdir, "postProcessing", fo_name)
    if not os.path.isdir(root):
        return {}
    tdirs = sorted(os.listdir(root), key=float)
    data = {}
    for td in tdirs:
        fp = os.path.join(root, td, filename)
        if not os.path.exists(fp):
            continue
        entries = []
        with open(fp) as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                parts = s.replace("(", " ").replace(")", " ").split()
                entries.append((float(parts[0]), parts[1:]))
        if not entries:
            continue
        t_first = entries[0][0]
        if data:
            for old_t in [k for k in data if k >= t_first - 1e-12]:
                del data[old_t]
        for t, vals in entries:
            data[t] = vals
    return data


def read_log_steps(cdir):
    """Parse all log.pimple* files in chronological order of their start time for
    dt, Co_max, accel, cont, ExecTime, truncating overlapping restart tails cleanly.
    """
    logs = [f for f in os.listdir(cdir) if f.startswith("log.pimple")]
    parsed_logs = []
    for lf in logs:
        txt = open(os.path.join(cdir, lf)).read()
        blocks = re.split(r"(?=^Courant Number |^Time = )", txt, flags=re.M)
        cur_co_max = float("nan")
        cur_dt = float("nan")
        log_steps = []
        for b in blocks:
            m_co = re.search(r"Courant Number mean:\s*([0-9.eE+-]+)\s+max:\s*([0-9.eE+-]+)", b)
            if m_co:
                cur_co_max = float(m_co.group(2))
            m_dt = re.search(r"deltaT\s*=\s*([0-9.eE+-]+)", b)
            if m_dt:
                cur_dt = float(m_dt.group(1))
            m_t = re.match(r"^Time = ([0-9.eE+-]+)\s*$", b.splitlines()[0] if b.splitlines() else "")
            if not m_t:
                continue
            t = float(m_t.group(1))
            grads = re.findall(r"pressure gradient\s*=\s*([+-]?[0-9.eE+-]+)", b)
            conts = re.findall(
                r"time step continuity errors : sum local = ([0-9.eE+-]+), global = ([+-]?[0-9.eE+-]+), cumulative = ([+-]?[0-9.eE+-]+)",
                b,
            )
            et = re.findall(r"ExecutionTime\s*=\s*([0-9.eE+-]+)\s*s", b)
            if grads:
                log_steps.append(dict(
                    t=t,
                    dt=cur_dt,
                    co_max=cur_co_max,
                    accel=float(grads[-1]),
                    cont_loc=float(conts[-1][0]) if conts else float("nan"),
                    cont_glob=float(conts[-1][1]) if conts else float("nan"),
                    cont_cum=float(conts[-1][2]) if conts else float("nan"),
                    exec_s=float(et[-1]) if et else float("nan"),
                ))
        if log_steps:
            parsed_logs.append((log_steps[0]["t"], log_steps[-1]["t"], lf, log_steps))
    parsed_logs.sort(key=lambda x: (x[0], x[1]))
    steps = {}
    for t_first, _, _, log_steps in parsed_logs:
        if steps:
            for old_t in [k for k in steps if k >= t_first - 1e-12]:
                del steps[old_t]
        for s in log_steps:
            steps[s["t"]] = s
    return steps


def analyze_case(cdir, mesh_case, cfg, t_discard=None):
    V_mesh = get_mesh_volume(mesh_case)
    wall_areas = load_gyroid_wall_areas(cdir)
    A_wall = math.fsum(wall_areas)

    wg = read_pp_series(cdir, "wallGradInt", "surfaceFieldValue.dat")
    fzmin = read_pp_series(cdir, "fluxZMin", "surfaceFieldValue.dat")
    fzmax = read_pp_series(cdir, "fluxZMax", "surfaceFieldValue.dat")
    vu = read_pp_series(cdir, "volIntU", "volFieldValue.dat")
    vt = read_pp_series(cdir, "volIntT", "volFieldValue.dat")
    vuzz = read_pp_series(cdir, "volIntUzZ", "volFieldValue.dat")
    vuzt = read_pp_series(cdir, "volIntUzT", "volFieldValue.dat")
    yp = read_pp_series(cdir, "yPlus", "yPlus.dat")
    lsteps = read_log_steps(cdir)

    # Match common times (allow tiny float formatting differences via rounding key)
    def by_key(d):
        return {round(t, 10): (t, v) for t, v in d.items()}

    m_wg, m_zmin, m_zmax = by_key(wg), by_key(fzmin), by_key(fzmax)
    m_vu, m_vt, m_vuzz, m_vuzt = by_key(vu), by_key(vt), by_key(vuzz), by_key(vuzt)
    m_yp, m_ls = by_key(yp), by_key(lsteps)

    keys = sorted(set(m_wg) & set(m_zmin) & set(m_zmax) & set(m_vu) & set(m_vt) & set(m_vuzz) & set(m_vuzt) & set(m_ls))
    rows = []
    for idx, k in enumerate(keys):
        t = m_ls[k][0]
        ls = m_ls[k][1]
        grad_int = float(m_wg[k][1][0])
        z_min = float(m_zmin[k][1][0])
        z_max = float(m_zmax[k][1][0])
        int_uz = float(m_vu[k][1][2])  # z component of vector
        int_T = float(m_vt[k][1][0])
        int_uz_theta = float(m_vuzz[k][1][0]) - float(m_vuzt[k][1][0])
        # yPlus.dat columns: patch min max average
        yp_vals = m_yp[k][1] if k in m_yp else []
        yp_max = float(yp_vals[2]) if len(yp_vals) >= 4 else float("nan")
        yp_avg = float(yp_vals[3]) if len(yp_vals) >= 4 else float("nan")

        wall_W = cfg["k_th"] * grad_int
        source_W = cfg["rho"] * cfg["cp"] * int_uz
        source_phi_W = cfg["rho"] * cfg["cp"] * z_max * L_CELL
        theta_bulk = int_uz_theta / int_uz
        h_wall = wall_W / (A_wall * theta_bulk)
        dp_cell = ls["accel"] * cfg["rho"] * L_CELL
        dt_actual = (t - rows[-1]["t"]) if rows else ls["dt"]
        storage_W = -cfg["rho"] * cfg["cp"] * (int_T - rows[-1]["int_T"]) / dt_actual if rows else 0.0
        bal_phi = (source_phi_W - wall_W - storage_W) / source_phi_W if rows else float("nan")
        bal_src = (source_W - wall_W - storage_W) / source_W if rows else float("nan")

        rows.append(dict(
            t=t, dt=dt_actual, co_max=ls["co_max"], accel=ls["accel"], dp_cell_Pa=dp_cell,
            int_uz=int_uz, int_uz_theta=int_uz_theta, int_T=int_T,
            theta_bulk_K=theta_bulk, wall_W=wall_W, source_W=source_W,
            source_phi_W=source_phi_W, storage_W=storage_W,
            h_wall_W_m2K=h_wall, z_min=z_min, z_max=z_max,
            y_plus_avg=yp_avg, y_plus_max=yp_max,
            bal_phi=bal_phi, bal_src=bal_src,
            cont_loc=ls["cont_loc"], cont_glob=ls["cont_glob"], cont_cum=ls["cont_cum"],
            exec_s=ls["exec_s"],
        ))

    ts_csv = os.path.join(cdir, "timeseries.csv")
    if rows:
        with open(ts_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    # Summary stats
    n = len(rows)
    if n < 2:
        print(f"Only {n} steps parsed!", flush=True)
        return rows, None

    t0, t1 = rows[0]["t"], rows[-1]["t"]
    dts = [r["dt"] for r in rows[1:]]
    dt_mean = math.fsum(dts) / len(dts)
    dt_min, dt_max = min(dts), max(dts)
    co_max_all = max(r["co_max"] for r in rows if math.isfinite(r["co_max"]))
    cont_loc_max = max(r["cont_loc"] for r in rows if math.isfinite(r["cont_loc"]))
    cont_glob_max = max(abs(r["cont_glob"]) for r in rows if math.isfinite(r["cont_glob"]))
    # Execution time rate from last 80% of steps in latest log
    exec_valid = [r["exec_s"] for r in rows if math.isfinite(r["exec_s"])]
    # Note: exec_s resets if extended; estimate s/step from monotonic last segment
    seg = []
    for e in exec_valid:
        if seg and e < seg[-1]:
            seg = [e]
        else:
            seg.append(e)
    s_per_step = (seg[-1] - seg[0]) / max(len(seg) - 1, 1) if len(seg) >= 2 else float("nan")

    # Windowed integral check over entire run [t0, t1]
    def window_integrals(sub):
        # Trapezoidal integration for fluxes/rates; exact endpoint difference for storage_W
        dur = sub[-1]["t"] - sub[0]["t"]
        def trap(key):
            return math.fsum(
                0.5 * (sub[i][key] + sub[i - 1][key]) * (sub[i]["t"] - sub[i - 1]["t"])
                for i in range(1, len(sub))
            ) / dur
        int_uz = trap("int_uz")
        int_uz_theta = trap("int_uz_theta")
        wall_W = trap("wall_W")
        accel = trap("accel")
        z_min = trap("z_min")
        z_max = trap("z_max")
        storage_W = -cfg["rho"] * cfg["cp"] * (sub[-1]["int_T"] - sub[0]["int_T"]) / dur
        yp_valid_max = [r["y_plus_max"] for r in sub if math.isfinite(r["y_plus_max"])]
        yp_valid_avg = [r["y_plus_avg"] for r in sub if math.isfinite(r["y_plus_avg"])]
        yp_max = max(yp_valid_max) if yp_valid_max else float("nan")
        yp_avg = (math.fsum(yp_valid_avg) / len(yp_valid_avg)) if yp_valid_avg else float("nan")
        src_W = cfg["rho"] * cfg["cp"] * int_uz
        src_phi_W = cfg["rho"] * cfg["cp"] * z_max * L_CELL
        h_w = wall_W / (A_wall * (int_uz_theta / int_uz))
        dp = accel * cfg["rho"] * L_CELL
        return dict(
            t_start=sub[0]["t"], t_end=sub[-1]["t"], duration=dur, n_steps=len(sub) - 1,
            volume=V_mesh, area=A_wall, int_uz=int_uz, int_uz_theta=int_uz_theta,
            wall_W=wall_W, acceleration=accel, storage_W=storage_W,
            z_min=z_min, z_max=z_max, y_plus_max=yp_max, y_plus_avg=yp_avg,
            dp_cell_Pa=dp, h_W_m2K=h_w,
            bal_src=(src_W - wall_W - storage_W) / src_W,
            bal_phi=(src_phi_W - wall_W - storage_W) / src_phi_W,
            z_closure=(z_min + z_max) / cfg["Q"],
            flow_err=(int_uz / L_CELL) / cfg["Q"] - 1.0,
        )

    w_all = window_integrals(rows)
    ft_s = L_CELL / (cfg["Q"] / (V_mesh / L_CELL))
    print(f"\n=== Transient summary ({cdir}) ===", flush=True)
    print(
        f"  Steps={n} | t=[{t0:.6f}, {t1:.6f}] s ({(t1-t0)/ft_s:.3f} FT, 1 FT={1000*ft_s:.2f} ms) | "
        f"dt mean={1e6*dt_mean:.2f} us [{1e6*dt_min:.2f}, {1e6*dt_max:.2f}] | Co_max={co_max_all:.3f}",
        flush=True,
    )
    print(
        f"  Speed={s_per_step:.3f} s/step -> 1 FT ({ft_s/dt_mean:.0f} steps) ~ {s_per_step*(ft_s/dt_mean)/60:.1f} min | "
        f"14 FT (4+5+5) ~ {s_per_step*(14*ft_s/dt_mean)/3600:.2f} h | "
        f"15 FT (5+5+5) ~ {s_per_step*(15*ft_s/dt_mean)/3600:.2f} h",
        flush=True,
    )
    print(
        f"  Continuity max: local={cont_loc_max:.2e}, global={cont_glob_max:.2e}, cum_end={rows[-1]['cont_cum']:.2e}",
        flush=True,
    )
    print(
        f"  Whole [{t0:.5f}..{t1:.5f}]: dp={w_all['dp_cell_Pa']:.2f} Pa | h={w_all['h_W_m2K']:.1f} W/(m^2*K) | "
        f"wall_W={w_all['wall_W']:.5f}, storage_W={w_all['storage_W']:+.5f} | "
        f"bal_phi={100*w_all['bal_phi']:+.4f}%, bal_src={100*w_all['bal_src']:+.3f}% | "
        f"z_max={w_all['z_max']:.6e} (err {100*(w_all['z_max']/cfg['Q']-1):+.3f}%), z_clos={w_all['z_closure']:.2e} | "
        f"y+_max={w_all['y_plus_max']:.3f}",
        flush=True,
    )

    win_csv = None
    if t_discard is not None and t1 > t_discard + 1e-6:
        t_mid = 0.5 * (t_discard + t1)
        sub1 = [r for r in rows if r["t"] >= t_discard - 1e-12 and r["t"] <= t_mid + 1e-12]
        sub2 = [r for r in rows if r["t"] >= t_mid - 1e-12]
        # Ensure exact boundary sharing
        if sub1 and sub2 and sub1[-1]["t"] != sub2[0]["t"]:
            sub2.insert(0, sub1[-1])
        w1 = window_integrals(sub1)
        w2 = window_integrals(sub2)
        win_csv = os.path.join(cdir, f"windows_{cfg['side']}.csv")
        cols = ["volume", "area", "int_uz", "int_uz_theta", "wall_W", "acceleration", "storage_W", "z_min", "z_max", "y_plus_max"]
        with open(win_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerow({c: w1[c] for c in cols})
            w.writerow({c: w2[c] for c in cols})
        print(f"  Window 1 [{w1['t_start']:.5f}..{w1['t_end']:.5f}] ({w1['duration']/ft_s:.2f} FT): "
              f"dp={w1['dp_cell_Pa']:.2f} Pa, h={w1['h_W_m2K']:.1f}, bal_src={100*w1['bal_src']:+.3f}%, "
              f"bal_phi={100*w1['bal_phi']:+.4f}%, y+_max={w1['y_plus_max']:.3f}", flush=True)
        print(f"  Window 2 [{w2['t_start']:.5f}..{w2['t_end']:.5f}] ({w2['duration']/ft_s:.2f} FT): "
              f"dp={w2['dp_cell_Pa']:.2f} Pa, h={w2['h_W_m2K']:.1f}, bal_src={100*w2['bal_src']:+.3f}%, "
              f"bal_phi={100*w2['bal_phi']:+.4f}%, y+_max={w2['y_plus_max']:.3f}", flush=True)
        print(f"  Wrote {win_csv}", flush=True)

    # Check y+>1 area fraction on any reconstructed time folders
    tdirs = sorted(
        [d for d in os.listdir(cdir) if re.fullmatch(r"\d+(\.\d+)?", d) and float(d) > 0 and os.path.exists(os.path.join(cdir, d, "yPlus"))],
        key=float,
    )
    if tdirs:
        print("  Reconstructed yPlus snapshots:", flush=True)
        for td in tdirs:
            fa, fn, ya, ym = yplus_gt1_stats(cdir, td, wall_areas)
            print(f"    t={td}: y+_avg(area)={ya:.3f}, y+_max={ym:.3f}, area(y+>1)={100*fa:.2f}% (faces {100*fn:.2f}%)", flush=True)

    return rows, win_csv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--side", choices=["cold", "hot"], default="cold", help="Circuit side (cold or hot)")
    ap.add_argument("--case-dir", type=str, default=None)
    ap.add_argument("--mesh-case", type=str, default=os.path.join(BASE, "mesh_c32_L3"))
    ap.add_argument("--init-dir", type=str, default=None)
    ap.add_argument("--mode", choices=["setup", "pilot", "extend", "analyze"], required=True)
    ap.add_argument("--pilot-steps", type=int, default=200)
    ap.add_argument("--end-time", type=float, default=0.4725, help="Physical end time in seconds for extend mode")
    ap.add_argument("--write-interval", type=float, default=0.05, help="Physical time writeInterval in extend mode")
    ap.add_argument("--delta-t", type=float, default=2e-5)
    ap.add_argument("--max-co", type=float, default=0.9)
    ap.add_argument("--t-discard", type=float, default=None, help="Transient discard time (s) for 2-window CSV")
    ap.add_argument("--log-suffix", type=str, default="full", help="Log suffix for extend mode (avoids overwriting previous log)")
    args = ap.parse_args()

    cfg = SIDE_PROPS[args.side]
    cdir = args.case_dir or os.path.join(BASE, f"c32_L3_pimple_{args.side}")
    init_dir = args.init_dir or os.path.join(BASE, f"c32_L3_sst_{args.side}", "1000")

    if args.mode == "setup":
        V_mesh, Ubar = setup_case(cdir, args.mesh_case, init_dir, cfg, delta_t=args.delta_t, max_co=args.max_co)
        write_control_dict(
            cdir, cfg,
            start_from="startTime",
            stop_at="nextWrite",
            end_time=10.0,
            delta_t=args.delta_t,
            max_co=args.max_co,
            write_control="timeStep",
            write_interval=args.pilot_steps,
            purge_write=0,
        )
        ft_s = L_CELL / Ubar
        print(
            f"Prepared {cdir} (side={args.side}, init={init_dir}, Ubar={Ubar:.6f} m/s, "
            f"1 FT={1000*ft_s:.3f} ms, 30 FT={30*ft_s:.4f} s, pilot={args.pilot_steps} steps, NOT launched).",
            flush=True,
        )

    elif args.mode == "pilot":
        V_mesh, Ubar = setup_case(cdir, args.mesh_case, init_dir, cfg, delta_t=args.delta_t, max_co=args.max_co)
        # In pilot mode, stop after N time steps via endTime? Use writeControl timeStep + run with stopAt endTime?
        # OpenFOAM doesn't have stopAt N steps with adjustTimeStep, so run with large endTime or fixed?
        # Wait: controlDict `stopAt` only supports endTime/writeNow/noWriteNow/nextWrite.
        # Cleanest way for EXACT N steps with adjustTimeStep: set writeControl timeStep, writeInterval N, stopAt nextWrite!
        write_control_dict(
            cdir, cfg,
            start_from="startTime",
            stop_at="nextWrite",
            end_time=10.0,
            delta_t=args.delta_t,
            max_co=args.max_co,
            write_control="timeStep",
            write_interval=args.pilot_steps,
            purge_write=0,
        )
        print(f"=== Starting pimpleFoam pilot ({args.pilot_steps} steps, maxCo={args.max_co}) in {cdir} ===", flush=True)
        docker_of(
            cdir,
            f"decomposePar -force > log.decompose 2>&1; "
            f"mpirun --allow-run-as-root -np {NP} pimpleFoam -parallel > log.pimple_pilot 2>&1; "
            f"reconstructPar -latestTime > log.reconstruct_pilot 2>&1",
        )
        analyze_case(cdir, args.mesh_case, cfg, t_discard=args.t_discard)

    elif args.mode == "extend":
        write_control_dict(
            cdir, cfg,
            start_from="latestTime",
            stop_at="endTime",
            end_time=args.end_time,
            delta_t=args.delta_t,
            max_co=args.max_co,
            write_control="adjustableRunTime",
            write_interval=args.write_interval,
            purge_write=0,
        )
        print(f"=== Extending pimpleFoam to t={args.end_time} s (maxCo={args.max_co}, log=log.pimple_{args.log_suffix}) in {cdir} ===", flush=True)
        docker_of(
            cdir,
            f"mpirun --allow-run-as-root -np {NP} pimpleFoam -parallel > log.pimple_{args.log_suffix} 2>&1; "
            f"reconstructPar -newTimes > log.reconstruct_{args.log_suffix} 2>&1",
        )
        analyze_case(cdir, args.mesh_case, cfg, t_discard=args.t_discard)

    elif args.mode == "analyze":
        analyze_case(cdir, args.mesh_case, cfg, t_discard=args.t_discard)


if __name__ == "__main__":
    main()
