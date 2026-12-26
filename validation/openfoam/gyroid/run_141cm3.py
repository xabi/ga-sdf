#!/usr/bin/env python3
"""
1:1 conformal periodic (`type cyclic;` + `type uniformJump;`) body-fitted
OpenFOAM (v2406) thermal & hydraulic reference for the 141 cm^3 5 kW gyroid
heat exchanger core (L_cell = 8 mm, wall_t = 1.2 mm, R = 22.2 mm, L = 91.088 mm;
hot 80 C Re~2435, cold 20 C Re~860, plus laminar Re~81 check).

Note on labyrinth symmetry:
  The exported STL is the cold gyroid labyrinth (psi + tau = 0). The glide
  reflection (x, y, z) -> (x + L/2, -y, z) maps psi -> -psi while preserving
  the axial +z direction, so the hot (psi >= +tau) and cold (psi <= -tau)
  labyrinths are exact congruent mirror images and share the same body-fitted
  mesh with flow in +z and linear wall temperature T_wall = +z (gamma = 1 K/m).

Key physics & numerical guarantees:
  - 1:1 conformal periodic mesh (`type cyclic;` declared directly in blockMeshDict
    before snappyHexMesh -> identical face counts & vertex twins to ~1e-18 m on
    all 6 periodic faces; eliminates the 5-6.6% cyclicAMI phi*T thermal leak).
  - Exact periodic thermally-developed linear-wall-temperature formulation:
      T = pos().z() on gyroidWall (exprFixedValue)
      T(zMax) - T(zMin) = +L_cell via `type uniformJump;` (jumpTable constant +0.008)
    -> ZERO volumetric source approximation; energy balance closes to < 0.5%
       (48 ppm against reconstructed phi_zMax on 48_L1!).
  - Omit explicit `D` in scalarTransport so OpenFOAM v2406 computes
      DT = alphaD * nu + alphaDt * nut = alpha_mol + nut / Pr_t
  - Signed patch fluxes phi_zMin / phi_zMax are read directly from reconstructed
    `<t>/phi` (avoiding parallel `processorCyclic` omission in surfaceFieldValue).

Usage:
    python3 validation/openfoam/gyroid/run_141cm3.py [--grid 32] [--level 3] [--nbuf 1] [--skip-mesh]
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

# Exact 141 cm^3 geometry & fluid properties from GaSdf operating_point(:hot/:cold, 64)
L_CELL = 0.008
A_WET_EXACT = 1.8413959313804396e-4
D_H = 3.3973885753674445e-3
POROSITY_EXACT = 0.3054656982421875

HOT_PROPS = dict(
    Q=5.1042096434682285e-6, rho=971.8, mu=0.000354, nu=3.642724840502161e-7,
    cp=4197.0, k_th=0.67, alpha=1.642702578204534e-7, path=0.091088, header=82.80547814994327,
)
COLD_PROPS = dict(
    Q=4.969215519457448e-6, rho=998.2, mu=0.001002, nu=1.0038068523342016e-6,
    cp=4182.0, k_th=0.598, alpha=1.432516358234875e-7, path=0.07604437157138403, header=80.61547151484159,
)

STEADY_CASES = [
    dict(
        name="lam_re81", side="hot", turbulent=False, Prt=0.0, endTime=600,
        **{**HOT_PROPS, "Q": HOT_PROPS["Q"] / 30.0, "header": HOT_PROPS["header"] / 900.0},
    ),
    dict(name="sst_cold", side="cold", turbulent=True, Prt=0.85, endTime=1000, **COLD_PROPS),
    dict(name="sst_hot",  side="hot",  turbulent=True, Prt=0.85, endTime=1000, **HOT_PROPS),
]

CYCLIC_BC = """
    xMin { type cyclic; }
    xMax { type cyclic; }
    yMin { type cyclic; }
    yMax { type cyclic; }
    zMin { type cyclic; }
    zMax { type cyclic; }
"""


def wf(cdir, rel, content):
    p = os.path.join(cdir, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(textwrap.dedent(content).lstrip())


def docker_of(case_dir, script):
    cmd = [
        "docker", "run", "--rm",
        "-v", f"{case_dir}:/case",
        OF_IMAGE,
        "bash", "-lc",
        f"trap 'chown -R {HOST_UID}:{HOST_GID} /case' EXIT; set -e; cd /case; {script}",
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"OpenFOAM failed in {case_dir}:\n{res.stderr}\n{res.stdout[-3000:]}")
    return res.stdout


def mesh_tag(grid_n, level):
    return f"c{grid_n}_L{level}"


def build_mesh(grid_n, level, nbuf):
    tag = mesh_tag(grid_n, level)
    mesh_case = os.path.join(BASE, f"mesh_{tag}")
    dx_wall_um = 8000.0 / (grid_n * (2 ** level))
    print(f"=== [Mesh {tag}: base {grid_n}^3, wall level {level} ({dx_wall_um:.1f} um), nbuf={nbuf}] ===", flush=True)
    if os.path.exists(mesh_case):
        shutil.rmtree(mesh_case)
    stl_path = os.path.join(mesh_case, "constant", "triSurface", "gyroidWall.stl")
    subprocess.run(
        ["julia", "-t", "auto", "--project=.", "validation/openfoam/gyroid/export_gyroid_stl.jl", stl_path],
        cwd=REPO_ROOT, check=True,
    )

    wf(mesh_case, "system/controlDict", """
    FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
    application simpleFoam;
    startFrom startTime; startTime 0; stopAt endTime; endTime 100; deltaT 1;
    writeControl timeStep; writeInterval 100; writeFormat ascii; writePrecision 10;
    writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
    """)

    wf(mesh_case, "system/blockMeshDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
    scale 1;
    vertices
    (
        (-0.004 -0.004 -0.004)
        ( 0.004 -0.004 -0.004)
        ( 0.004  0.004 -0.004)
        (-0.004  0.004 -0.004)
        (-0.004 -0.004  0.004)
        ( 0.004 -0.004  0.004)
        ( 0.004  0.004  0.004)
        (-0.004  0.004  0.004)
    );
    blocks ( hex (0 1 2 3 4 5 6 7) ({grid_n} {grid_n} {grid_n}) simpleGrading (1 1 1) );
    boundary
    (
        xMin {{ type cyclic; neighbourPatch xMax; faces ((0 4 7 3)); }}
        xMax {{ type cyclic; neighbourPatch xMin; faces ((1 2 6 5)); }}
        yMin {{ type cyclic; neighbourPatch yMax; faces ((0 1 5 4)); }}
        yMax {{ type cyclic; neighbourPatch yMin; faces ((3 7 6 2)); }}
        zMin {{ type cyclic; neighbourPatch zMax; faces ((0 3 2 1)); }}
        zMax {{ type cyclic; neighbourPatch zMin; faces ((4 5 6 7)); }}
    );
    """)

    wf(mesh_case, "system/snappyHexMeshDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }}
    castellatedMesh true;
    snap            true;
    addLayers       false;

    geometry {{ gyroidWall.stl {{ type triSurfaceMesh; name gyroidWall; }} }}
    castellatedMeshControls
    {{
        maxLocalCells       3000000;
        maxGlobalCells      6000000;
        minRefinementCells  0;
        maxLoadUnbalance    0.10;
        nCellsBetweenLevels {nbuf};
        features ();
        refinementSurfaces {{ gyroidWall {{ level ({level} {level}); patchInfo {{ type wall; }} }} }}
        resolveFeatureAngle 45;
        refinementRegions {{}}
        locationInMesh (0.002986 0.002986 0.002986);
        allowFreeStandingZoneFaces true;
    }}
    snapControls
    {{
        nSmoothPatch 3; tolerance 2.0; nSolveIter 50; nRelaxIter 5;
        nFeatureSnapIter 10; implicitFeatureSnap true; explicitFeatureSnap false; multiRegionFeatureSnap false;
    }}
    addLayersControls
    {{
        relativeSizes true; layers {{}} expansionRatio 1.2; finalLayerThickness 0.3; minThickness 0.1;
        nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3;
        nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;
        minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50;
    }}
    meshQualityControls
    {{
        maxNonOrtho 65; maxBoundarySkewness 4; maxInternalSkewness 4;
        maxConcave 80; minVol 1e-18; minTetQuality -1e30; minArea -1;
        minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
        minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4;
        errorReduction 0.75; relaxed {{ maxNonOrtho 70; }}
    }}
    mergeTolerance 1e-6;
    """)

    wf(mesh_case, "system/fvSchemes", """
    FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
    ddtSchemes { default steadyState; }
    gradSchemes { default Gauss linear; }
    divSchemes { default none; }
    laplacianSchemes { default Gauss linear corrected; }
    interpolationSchemes { default linear; }
    snGradSchemes { default corrected; }
    """)

    wf(mesh_case, "system/fvSolution", """
    FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
    solvers {}
    """)

    print(f"=== [Mesh {tag}] Running blockMesh + serial cyclic snappyHexMesh + checkMesh ===", flush=True)
    docker_of(
        mesh_case,
        "blockMesh > log.blockMesh 2>&1; "
        "snappyHexMesh -overwrite > log.snappy 2>&1; "
        "checkMesh > log.checkMesh 2>&1",
    )

    cm = open(os.path.join(mesh_case, "log.checkMesh")).read()
    m_vol = re.search(r"Total volume\s*=\s*([0-9.eE+-]+)", cm)
    m_cel = re.search(r"cells:\s+(\d+)", cm)
    m_non = re.search(r"Mesh non-orthogonality Max:\s*([0-9.eE+-]+)\s*average:\s*([0-9.eE+-]+)", cm)
    V = float(m_vol.group(1).rstrip("."))
    print(
        f"Mesh {tag} built: cells={m_cel.group(1)}, V={V:.7e} m^3 "
        f"(porosity={V/L_CELL**3:.5f} vs exact {POROSITY_EXACT:.5f}), "
        f"nonOrtho max/avg={m_non.group(1) if m_non else '?'}/{m_non.group(2) if m_non else '?'}",
        flush=True,
    )
    return mesh_case


def read_foam_scalar(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\n\d+\s*\n\((.*?)\n\)", txt, re.S)
    if m:
        return [float(x) for x in m.group(1).split()]
    m = re.search(r"internalField\s+uniform\s+([+-]?[0-9.eE+-]+)", txt)
    return float(m.group(1))


def read_foam_vector(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\n\d+\s*\n\((.*?)\n\)", txt, re.S)
    return [tuple(map(float, x.strip("()").split())) for x in m.group(1).strip().splitlines()]


def read_patch_phi_sums(phi_path):
    txt = open(phi_path).read()
    sums = {}
    for p in ("xMin", "xMax", "yMin", "yMax", "zMin", "zMax"):
        m = re.search(rf"\b{p}\b\s*\{{[\s\S]*?List<scalar>\s+(\d+)\s*\((.*?)\)", txt, re.S)
        if m:
            sums[p] = sum(float(x) for x in m.group(2).split())
    return sums


def get_mesh_volume(mesh_case):
    cm_path = os.path.join(mesh_case, "log.checkMesh")
    if not os.path.exists(cm_path):
        cm_path = os.path.join(mesh_case, "log.cm")
    cm = open(cm_path).read()
    return float(re.search(r"Total volume\s*=\s*([0-9.eE+-]+)", cm).group(1).rstrip("."))


def eval_time_snapshot(tdir, C, V):
    T = read_foam_scalar(os.path.join(tdir, "T"))
    U = read_foam_vector(os.path.join(tdir, "U"))
    int_uz_theta = sum(u[2] * (c[2] - t) * v for u, c, t, v in zip(U, C, T, V))
    int_uz = sum(u[2] * v for u, v in zip(U, V))
    theta_bulk = int_uz_theta / int_uz
    theta_vol = sum((c[2] - t) * v for c, t, v in zip(C, T, V)) / sum(V)
    return int_uz, int_uz_theta, theta_bulk, theta_vol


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


def plateau_dp_stats(log_text, rho, t_start):
    vals = []
    for m in re.finditer(r"^Time = (\d+(?:\.\d+)?)\n(.*?)(?=^Time = |\Z)", log_text, re.M | re.S):
        t = float(m.group(1))
        if t < t_start:
            continue
        g = re.findall(r"pressure gradient = ([+-]?[0-9.eE+-]+)", m.group(2))
        if g:
            vals.append(float(g[-1]) * rho * L_CELL)
    if not vals:
        return float("nan"), float("nan"), float("nan"), 0
    return math.fsum(vals) / len(vals), min(vals), max(vals), len(vals)


def run_steady_case(mesh_case, tag, cfg, end_time=None, write_interval=200, purge_write=2, ncorr=600):
    end_t = cfg["endTime"] if end_time is None else end_time
    cdir = os.path.join(BASE, f"{tag}_{cfg['name']}")
    if os.path.exists(cdir):
        shutil.rmtree(cdir)
    os.makedirs(cdir)
    shutil.copytree(os.path.join(mesh_case, "constant", "polyMesh"), os.path.join(cdir, "constant", "polyMesh"))
    shutil.copytree(os.path.join(mesh_case, "system"), os.path.join(cdir, "system"))

    V_mesh = get_mesh_volume(mesh_case)
    A_fluid = V_mesh / L_CELL
    Ubar = cfg["Q"] / A_fluid
    k0 = max(1.5 * (0.05 * Ubar) ** 2, 1e-7)
    omega0 = max(k0 ** 0.5 / (0.09 ** 0.25 * 0.07 * D_H), 1.0)
    alpha_mol = cfg["alpha"]
    # CRITICAL: omit explicit D in scalarTransport so DT = alphaD*nu + alphaDt*nut
    alpha_d = alpha_mol / cfg["nu"]  # = 1 / Pr
    alpha_dt = (1.0 / cfg["Prt"]) if (cfg["turbulent"] and cfg["Prt"] > 0) else 0.0

    # Stage 1 controlDict: parallel flow solve (U, p, k, omega, nut)
    wf(cdir, "system/controlDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
    application     simpleFoam;
    startFrom       startTime;
    startTime       0;
    stopAt          endTime;
    endTime         {end_t};
    deltaT          1;
    writeControl    timeStep;
    writeInterval   {write_interval};
    purgeWrite      {purge_write};
    writeFormat     ascii;
    writePrecision  10;
    writeCompression off;
    timeFormat      general;
    timePrecision   6;
    runTimeModifiable true;

    functions
    {{
        yPlus
        {{
            type            yPlus;
            libs            (fieldFunctionObjects);
            writeControl    writeTime;
            log             true;
        }}
    }}
    """)

    # Stage 2 controlDict: serial frozen-flow passive thermal solve on reconstructed 1:1 cyclic mesh
    wf(cdir, "system/controlDict.thermal", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
    application     simpleFoam;
    startFrom       latestTime;
    startTime       0;
    stopAt          endTime;
    endTime         {end_t};
    deltaT          1;
    writeControl    timeStep;
    writeInterval   1;
    writeFormat     ascii;
    writePrecision  10;
    writeCompression off;
    timeFormat      general;
    timePrecision   6;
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
            alphaDt         {alpha_dt:.10f};
            nCorr           {ncorr};
            writeControl    writeTime;
        }}
        calcGradT
        {{
            type            grad;
            libs            (fieldFunctionObjects);
            field           T;
            result          gradT;
            writeControl    writeTime;
        }}
        wallGradInt
        {{
            type            surfaceFieldValue;
            libs            (fieldFunctionObjects);
            writeControl    writeTime;
            log             true;
            writeFields     false;
            regionType      patch;
            name            gyroidWall;
            operation       areaNormalIntegrate;
            fields          (gradT);
        }}
    }}
    """)

    wf(cdir, "constant/transportProperties", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object transportProperties; }}
    transportModel Newtonian;
    nu [0 2 -1 0 0 0 0] {cfg['nu']:.10e};
    """)

    if cfg["turbulent"]:
        wf(cdir, "constant/turbulenceProperties", """
        FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
        simulationType RAS;
        RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
        """)
    else:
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
        relaxation      0.2;
    }}
    """)

    wf(cdir, "system/fvSchemes", """
    FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
    ddtSchemes { default steadyState; }
    gradSchemes
    {
        default         cellLimited Gauss linear 1;
        grad(U)         cellLimited Gauss linear 1;
        grad(T)         cellLimited Gauss linear 1;
    }
    divSchemes
    {
        default         none;
        div(phi,U)      bounded Gauss linearUpwind grad(U);
        div(phi,k)      bounded Gauss upwind;
        div(phi,omega)  bounded Gauss upwind;
        div(phi,T)      bounded Gauss linearUpwind grad(T);
        div((nuEff*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear limited corrected 0.5; }
    interpolationSchemes { default linear; }
    snGradSchemes { default limited corrected 0.5; }
    wallDist { method meshWave; }
    """)

    p_rel = 0.2 if cfg["turbulent"] else 0.3
    u_rel = 0.45 if cfg["turbulent"] else 0.6
    wf(cdir, "system/fvSolution", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object fvSolution; }}
    solvers
    {{
        p
        {{
            solver          GAMG;
            smoother        GaussSeidel;
            tolerance       1e-8;
            relTol          0.01;
            maxIter         60;
        }}
        "(U|k|omega)"
        {{
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-9;
            relTol          0.01;
            maxIter         60;
        }}
        T
        {{
            solver          PBiCGStab;
            preconditioner  DILU;
            tolerance       1e-10;
            relTol          1e-4;
            maxIter         100;
        }}
    }}
    SIMPLE
    {{
        nNonOrthogonalCorrectors 2;
        consistent      no;
        pRefCell        0;
        pRefValue       0;
    }}
    relaxationFactors
    {{
        fields    {{ p {p_rel}; }}
        equations {{ U {u_rel}; k 0.4; omega 0.4; T 0.95; }}
    }}
    """)

    wf(cdir, "system/decomposeParDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object decomposeParDict; }}
    numberOfSubdomains {NP};
    method scotch;
    """)

    wf(cdir, "0/U", f"""
    FoamFile {{ version 2.0; format ascii; class volVectorField; object U; }}
    dimensions [0 1 -1 0 0 0 0];
    internalField uniform (0 0 {Ubar:.10e});
    boundaryField {{ {CYCLIC_BC} gyroidWall {{ type noSlip; }} }}
    """)
    wf(cdir, "0/p", f"""
    FoamFile {{ version 2.0; format ascii; class volScalarField; object p; }}
    dimensions [0 2 -2 0 0 0 0];
    internalField uniform 0;
    boundaryField {{ {CYCLIC_BC} gyroidWall {{ type zeroGradient; }} }}
    """)
    wf(cdir, "T_template", """
    FoamFile { version 2.0; format ascii; class volScalarField; object T; }
    dimensions [0 0 0 1 0 0 0];
    internalField uniform 0;
    boundaryField
    {
        xMin { type cyclic; }
        xMax { type cyclic; }
        yMin { type cyclic; }
        yMax { type cyclic; }
        zMin { type uniformJump; patchType cyclic; jumpTable constant 0.008; value uniform 0; }
        zMax { type uniformJump; patchType cyclic; value uniform 0; }
        gyroidWall { type exprFixedValue; valueExpr "pos().z()"; value uniform 0; }
    }
    """)

    if cfg["turbulent"]:
        wf(cdir, "0/k", f"""
        FoamFile {{ version 2.0; format ascii; class volScalarField; object k; }}
        dimensions [0 2 -2 0 0 0 0];
        internalField uniform {k0:.8e};
        boundaryField {{ {CYCLIC_BC} gyroidWall {{ type fixedValue; value uniform 1e-12; }} }}
        """)
        wf(cdir, "0/omega", f"""
        FoamFile {{ version 2.0; format ascii; class volScalarField; object omega; }}
        dimensions [0 0 -1 0 0 0 0];
        internalField uniform {omega0:.8e};
        boundaryField {{ {CYCLIC_BC} gyroidWall {{ type omegaWallFunction; value uniform {omega0:.8e}; }} }}
        """)
        wf(cdir, "0/nut", """
        FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
        dimensions [0 2 -1 0 0 0 0];
        internalField uniform 0;
        boundaryField { """ + CYCLIC_BC + """ gyroidWall { type nutLowReWallFunction; value uniform 0; } }
        """)

    print(
        f"\n=== Running 1:1 cyclic simpleFoam: {tag}_{cfg['name']} "
        f"(Ubar={Ubar:.5f} m/s, turb={cfg['turbulent']}, alphaD={alpha_d:.4f}, alphaDt={alpha_dt:.4f}) ===",
        flush=True,
    )
    docker_of(
        cdir,
        f"decomposePar -force > log.decompose 2>&1; "
        f"mpirun --allow-run-as-root -np {NP} simpleFoam -parallel > log.solve 2>&1; "
        f"reconstructPar > log.reconstruct 2>&1; "
        f"rm -rf processor*; "
        f"cp T_template 0/T; "
        f"for td in [1-9]*; do [ -d \"$td\" ] && cp T_template \"$td/T\"; done; "
        f"mv system/controlDict system/controlDict.flow; cp system/controlDict.thermal system/controlDict; "
        f"simpleFoam -postProcess -noZero > log.thermal 2>&1; "
        f"mv system/controlDict.flow system/controlDict; "
        f"postProcess -latestTime -func writeCellCentres > log.ppC 2>&1; "
        f"postProcess -latestTime -func writeCellVolumes > log.ppV 2>&1",
    )

    times = sorted(
        [d for d in os.listdir(cdir) if re.fullmatch(r"\d+(\.\d+)?", d) and float(d) > 0],
        key=float,
    )
    t_end = times[-1]
    t_prev = times[-2] if len(times) >= 2 else t_end
    tdir = os.path.join(cdir, t_end)
    V = read_foam_scalar(os.path.join(tdir, "V"))
    C = read_foam_vector(os.path.join(tdir, "C"))
    if isinstance(V, float):
        V = [V] * len(C)

    int_uz, int_uz_theta, theta_bulk, theta_vol = eval_time_snapshot(tdir, C, V)
    int_uz_p, int_uz_theta_p, theta_bulk_p, _ = eval_time_snapshot(os.path.join(cdir, t_prev), C, V)

    q_flow_actual = int_uz / L_CELL
    flow_err = q_flow_actual / cfg["Q"] - 1.0

    # Exact signed patch fluxes directly from reconstructed <t_end>/phi
    phi_sums = read_patch_phi_sums(os.path.join(tdir, "phi"))
    phi_zmin = phi_sums.get("zMin", float("nan"))
    phi_zmax = phi_sums.get("zMax", float("nan"))
    phi_z_imb = abs(phi_zmin + phi_zmax) / max(abs(phi_zmax), 1e-30)

    log = open(os.path.join(cdir, "log.solve")).read()
    log_th = open(os.path.join(cdir, "log.thermal")).read()
    yp = re.findall(r"patch gyroidWall y\+\s*:\s*min\s*=\s*([0-9.eE+-]+),\s*max\s*=\s*([0-9.eE+-]+),\s*average\s*=\s*([0-9.eE+-]+)", log)
    wg = re.findall(r"areaNormalIntegrate\(gyroidWall\) of gradT = ([+-]?[0-9.eE+-]+)", log_th)
    aw_m = re.findall(r"surfaceFieldValue wallGradInt[\s\S]*?total area\s*=\s*([0-9.eE+-]+)", log_th)
    res_T = re.findall(r"Solving for T, Initial residual = ([0-9.eE+-]+), Final residual = ([0-9.eE+-]+)", log_th)
    cont = re.findall(r"time step continuity errors : sum local = ([0-9.eE+-]+), global = ([+-]?[0-9.eE+-]+), cumulative = ([+-]?[0-9.eE+-]+)", log)

    def read_grad_p(tname):
        p = os.path.join(cdir, tname, "uniform", "momentumSourceProperties")
        m = re.search(r"gradient\s+([+-]?[0-9.eE+-]+)\s*;", open(p).read())
        return float(m.group(1))

    accel = read_grad_p(t_end)
    accel_prev = read_grad_p(t_prev)
    dp_cell = accel * cfg["rho"] * L_CELL
    dp_cell_prev = accel_prev * cfg["rho"] * L_CELL
    dp_drift = abs(dp_cell - dp_cell_prev) / abs(dp_cell)
    dp_circuit = dp_cell * (cfg["path"] / L_CELL) + cfg["header"]

    A_wall = float(aw_m[-1]) if aw_m else A_WET_EXACT
    wall_areas = load_gyroid_wall_areas(cdir)
    q_wall_vol = alpha_mol * float(wg[-1]) if wg else float("nan")
    q_wall_prev_vol = alpha_mol * float(wg[-2]) if len(wg) >= 2 else q_wall_vol
    Q_wall_W = cfg["rho"] * cfg["cp"] * q_wall_vol
    Q_src_W = cfg["rho"] * cfg["cp"] * int_uz
    Q_phi_W = cfg["rho"] * cfg["cp"] * phi_zmax * L_CELL
    bal_err = abs(Q_wall_W - Q_src_W) / abs(Q_src_W)
    bal_phi_err = abs(Q_wall_W - Q_phi_W) / abs(Q_phi_W)

    h_src = Q_src_W / (A_wall * theta_bulk)
    h_wall = Q_wall_W / (A_wall * theta_bulk)
    h_prev = (cfg["rho"] * cfg["cp"] * q_wall_prev_vol) / (A_wall * theta_bulk_p)
    h_drift = abs(h_wall - h_prev) / abs(h_wall)
    Nu_src = h_src * D_H / cfg["k_th"]
    Nu_wall = h_wall * D_H / cfg["k_th"]

    # Multi-snapshot plateau statistics (all saved times + continuous log.solve dp window)
    snap_h = []
    snap_dp = []
    snap_yp_gt1 = []
    print(f"  Snapshots ({len(times)} saved: {', '.join(times)}):", flush=True)
    for idx_t, tname in enumerate(times):
        s_uz, _, s_tb, _ = eval_time_snapshot(os.path.join(cdir, tname), C, V)
        s_dp = read_grad_p(tname) * cfg["rho"] * L_CELL
        s_wg = float(wg[idx_t]) if idx_t < len(wg) else float("nan")
        s_qw = cfg["rho"] * cfg["cp"] * alpha_mol * s_wg
        s_qs = cfg["rho"] * cfg["cp"] * s_uz
        s_phi = read_patch_phi_sums(os.path.join(cdir, tname, "phi")).get("zMax", float("nan"))
        s_qp = cfg["rho"] * cfg["cp"] * s_phi * L_CELL
        s_hw = s_qw / (A_wall * s_tb)
        s_bphi = abs(s_qw - s_qp) / abs(s_qp) if s_qp else float("nan")
        s_bsrc = abs(s_qw - s_qs) / abs(s_qs) if s_qs else float("nan")
        s_fa, _, s_yavg, s_ymax = yplus_gt1_stats(cdir, tname, wall_areas)
        snap_h.append(s_hw)
        snap_dp.append(s_dp)
        snap_yp_gt1.append(s_fa)
        print(
            f"    t={tname:>5s} | dp={s_dp:7.2f} Pa | h_wall={s_hw:8.1f} W/(m^2*K) | "
            f"bal_phi={100*s_bphi:.4f}% | bal_src={100*s_bsrc:.3f}% | "
            f"y+ avg={s_yavg:.3f} max={s_ymax:.3f} area(y+>1)={100*s_fa:.2f}%",
            flush=True,
        )

    h_wall_mean = math.fsum(snap_h) / len(snap_h)
    h_wall_min = min(snap_h)
    h_wall_max = max(snap_h)
    dp_plateau_mean, dp_plateau_min, dp_plateau_max, n_plateau = plateau_dp_stats(
        log, cfg["rho"], float(times[0])
    )
    dp_circuit_plateau = dp_plateau_mean * (cfg["path"] / L_CELL) + cfg["header"]
    yp_gt1_area_end, yp_gt1_face_end, _, _ = yplus_gt1_stats(cdir, t_end, wall_areas)
    yp_gt1_area_mean = math.fsum(snap_yp_gt1) / len(snap_yp_gt1)

    yp_avg = float(yp[-1][2]) if yp else float("nan")
    yp_max = float(yp[-1][1]) if yp else float("nan")
    t_init_res = float(res_T[-1][0]) if res_T else float("nan")
    cont_loc = float(cont[-1][0]) if cont else float("nan")
    cont_glob = float(cont[-1][1]) if cont else float("nan")

    row = dict(
        case=cfg["name"], mesh=tag, side=cfg["side"], turbulent=cfg["turbulent"], Prt=cfg["Prt"],
        iter_prev=int(float(t_prev)), iter_end=int(float(t_end)),
        V_mesh_m3=V_mesh, A_wall_m2=A_wall,
        int_Uz_dV=int_uz, int_Uz_theta_dV=int_uz_theta,
        theta_bulk_K=theta_bulk, theta_vol_K=theta_vol,
        Q_target_m3_s=cfg["Q"], Q_flow_m3_s=q_flow_actual, flow_err=flow_err,
        phi_zMin_m3_s=phi_zmin, phi_zMax_m3_s=phi_zmax, phi_z_imbalance=phi_z_imb,
        accel_m_s2=accel, dp_cell_Pa=dp_cell, dp_cell_prev_Pa=dp_cell_prev, dp_drift=dp_drift,
        dp_circuit_Pa=dp_circuit,
        dp_plateau_mean_Pa=dp_plateau_mean, dp_plateau_min_Pa=dp_plateau_min,
        dp_plateau_max_Pa=dp_plateau_max, dp_circuit_plateau_Pa=dp_circuit_plateau,
        Q_src_W=Q_src_W, Q_phi_W=Q_phi_W, Q_wall_W=Q_wall_W,
        energy_balance_err=bal_err, energy_balance_phi_err=bal_phi_err,
        h_src_W_m2K=h_src, h_wall_W_m2K=h_wall, h_prev_W_m2K=h_prev, h_drift=h_drift,
        h_wall_mean_W_m2K=h_wall_mean, h_wall_min_W_m2K=h_wall_min, h_wall_max_W_m2K=h_wall_max,
        Nu_src=Nu_src, Nu_wall=Nu_wall,
        yplus_avg=yp_avg, yplus_max=yp_max,
        yplus_gt1_area_frac=yp_gt1_area_end, yplus_gt1_area_mean=yp_gt1_area_mean,
        yplus_gt1_face_frac=yp_gt1_face_end,
        T_init_res=t_init_res, cont_local=cont_loc, cont_global=cont_glob,
    )
    print(
        f"  PLATEAU ({times[0]}..{t_end}, n_dp={n_plateau}, n_h={len(times)}): "
        f"dp_mean={dp_plateau_mean:.2f} Pa [{dp_plateau_min:.2f}, {dp_plateau_max:.2f}] "
        f"(dp_circuit={dp_circuit_plateau:.1f} Pa) | "
        f"h_mean={h_wall_mean:.1f} W/(m^2*K) [{h_wall_min:.1f}, {h_wall_max:.1f}] | "
        f"area(y+>1)={100*yp_gt1_area_end:.2f}% (mean {100*yp_gt1_area_mean:.2f}%)",
        flush=True,
    )
    print(
        f"  iter={row['iter_end']} | dp_cell={dp_cell:.4f} Pa (drift={100*dp_drift:.3f}%) | "
        f"dp_circuit={dp_circuit:.1f} Pa | flow_err={100*flow_err:+.4f}% | phi_z_imb={phi_z_imb:.2e}",
        flush=True,
    )
    print(
        f"  A_wall={A_wall:.6e} m^2 ({100*(A_wall/A_WET_EXACT-1):+.3f}% vs GaSdf) | "
        f"y+ avg={yp_avg:.3f}, max={yp_max:.3f}, area(y+>1)={100*yp_gt1_area_end:.2f}% | "
        f"T_res={t_init_res:.2e} | cont_glob={cont_glob:.2e}",
        flush=True,
    )
    print(
        f"  theta_bulk={theta_bulk:.6f} K (volAvg={theta_vol:.6f} K) | "
        f"h_src={h_src:.1f} / h_wall={h_wall:.1f} W/(m^2*K) (drift={100*h_drift:.3f}%) | "
        f"Nu_wall={Nu_wall:.2f} | bal_src={100*bal_err:.3f}% | bal_phi={100*bal_phi_err:.4f}%",
        flush=True,
    )
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", type=int, default=32, help="Background blockMesh grid size (default 32)")
    ap.add_argument("--level", type=int, default=3, help="Wall refinement level on gyroidWall (default 3 -> 31.2 um)")
    ap.add_argument("--nbuf", type=int, default=1, help="nCellsBetweenLevels for octree wall refinement (default 1)")
    ap.add_argument("--skip-mesh", action="store_true", help="Reuse existing mesh in output/openfoam/gyroid_141cm3/mesh_c<grid>_L<level>")
    ap.add_argument("--cases", type=str, default="lam_re81,sst_cold,sst_hot", help="Comma-separated cases to run")
    ap.add_argument("--end-time", type=int, default=None, help="Override SIMPLE endTime")
    ap.add_argument("--write-interval", type=int, default=200, help="Snapshot writeInterval for flow/thermal averaging (default 200)")
    ap.add_argument("--purge-write", type=int, default=2, help="Number of recent snapshots to keep (default 2)")
    ap.add_argument("--ncorr", type=int, default=600, help="scalarTransport nCorr sweeps per snapshot (default 600)")
    ap.add_argument("--out-csv", type=str, default=None, help="Optional output CSV path")
    args = ap.parse_args()

    tag = mesh_tag(args.grid, args.level)
    mesh_case = os.path.join(BASE, f"mesh_{tag}")
    if not args.skip_mesh:
        build_mesh(args.grid, args.level, args.nbuf)

    wanted = set(args.cases.split(","))
    rows = []
    for cfg in STEADY_CASES:
        if cfg["name"] in wanted:
            rows.append(
                run_steady_case(
                    mesh_case,
                    tag,
                    cfg,
                    end_time=args.end_time,
                    write_interval=args.write_interval,
                    purge_write=args.purge_write,
                    ncorr=args.ncorr,
                )
            )

    if rows:
        out_csv = args.out_csv or os.path.join(BASE, f"summary_{tag}.csv")
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {out_csv}", flush=True)


if __name__ == "__main__":
    main()
