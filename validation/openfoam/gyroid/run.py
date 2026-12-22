#!/usr/bin/env python3
"""
Reproducible OpenFOAM 3D periodic gyroid CFD validation (snappyHexMesh + simpleFoam):
  1. Exports smooth periodic 8 mm / 1.2 mm gyroid STL in meters from GaSdf.
  2. Builds a body-fitted 64^3 + 4 prism-layer mesh with cyclicAMI periodic faces.
  3. Runs three steady cases in Docker (opencfd/openfoam-run:2406):
     - of_re105_lam  : Re = 105 laminar cross-check vs GaSdf TRT LBM
     - of_hx5kw_cold : 5 kW cold circuit (20 C, Re = 1424, k-omega SST + passive scalarTransport)
     - of_hx5kw_hot  : 5 kW hot  circuit (80 C, Re = 4030, k-omega SST + passive scalarTransport)

All heavy meshes & fields are written to output/openfoam/gyroid/ (gitignored).

Usage:
    python3 validation/openfoam/gyroid/run.py [--mesh-only | --skip-mesh]
"""
import argparse
import os
import re
import shutil
import subprocess
import textwrap

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
BASE = os.path.join(REPO_ROOT, "output", "openfoam", "gyroid")
MESH_CASE = os.path.join(BASE, "mesh")
OF_IMAGE = os.environ.get("OPENFOAM_IMAGE", "opencfd/openfoam-run:2406")
NP = int(os.environ.get("OPENFOAM_NP", "6"))
HOST_UID = os.getuid()
HOST_GID = os.getgid()

L_CELL = 0.008  # 8 mm period
D_H = 0.00340   # 3.40 mm hydraulic diameter (measured by GaSdf)

CASES = [
    dict(name="of_re105_lam",  turbulent=False, Q=6.065082e-7, nu=1.003807e-6, rho=998.20, cp=4182.0, k_th=0.598, path=0.008,   endTime=400),
    dict(name="of_hx5kw_cold", turbulent=True,  Q=8.223487e-6, nu=1.003807e-6, rho=998.20, cp=4182.0, k_th=0.598, path=0.06984, endTime=500),
    dict(name="of_hx5kw_hot",  turbulent=True,  Q=8.446887e-6, nu=3.642725e-7, rho=971.80, cp=4196.0, k_th=0.670, path=0.08735, endTime=500),
]

CYCLIC_BC = """
    xMin { type cyclicAMI; }
    xMax { type cyclicAMI; }
    yMin { type cyclicAMI; }
    yMax { type cyclicAMI; }
    zMin { type cyclicAMI; }
    zMax { type cyclicAMI; }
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
        raise RuntimeError(f"OpenFOAM failed in {case_dir}:\n{res.stderr}\n{res.stdout}")
    return res.stdout


def build_mesh():
    print("=== [1/2] Exporting periodic gyroidWall.stl from GaSdf ===", flush=True)
    if os.path.exists(MESH_CASE):
        shutil.rmtree(MESH_CASE)
    stl_path = os.path.join(MESH_CASE, "constant", "triSurface", "gyroidWall.stl")
    subprocess.run(
        ["julia", "-t", "auto", "--project=.", "validation/openfoam/gyroid/export_gyroid_stl.jl", stl_path],
        cwd=REPO_ROOT, check=True,
    )

    wf(MESH_CASE, "system/controlDict", """
    FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
    application     simpleFoam;
    startFrom       startTime;
    startTime       0;
    stopAt          endTime;
    endTime         500;
    deltaT          1;
    writeControl    timeStep;
    writeInterval   500;
    writeFormat     binary;
    writePrecision  8;
    writeCompression off;
    timeFormat      general;
    timePrecision   6;
    runTimeModifiable true;
    """)

    wf(MESH_CASE, "system/blockMeshDict", """
    FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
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
    blocks ( hex (0 1 2 3 4 5 6 7) (64 64 64) simpleGrading (1 1 1) );
    boundary
    (
        xMin { type patch; faces ((0 4 7 3)); }
        xMax { type patch; faces ((1 2 6 5)); }
        yMin { type patch; faces ((0 1 5 4)); }
        yMax { type patch; faces ((3 7 6 2)); }
        zMin { type patch; faces ((0 3 2 1)); }
        zMax { type patch; faces ((4 5 6 7)); }
    );
    """)

    wf(MESH_CASE, "system/createPatchDict", """
    FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
    pointSync false;
    patches
    (
        { name xMin; patchInfo { type cyclicAMI; neighbourPatch xMax; transform translational; separationVector ( 0.008 0 0); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (xMin); }
        { name xMax; patchInfo { type cyclicAMI; neighbourPatch xMin; transform translational; separationVector (-0.008 0 0); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (xMax); }
        { name yMin; patchInfo { type cyclicAMI; neighbourPatch yMax; transform translational; separationVector (0  0.008 0); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (yMin); }
        { name yMax; patchInfo { type cyclicAMI; neighbourPatch yMin; transform translational; separationVector (0 -0.008 0); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (yMax); }
        { name zMin; patchInfo { type cyclicAMI; neighbourPatch zMax; transform translational; separationVector (0 0  0.008); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (zMin); }
        { name zMax; patchInfo { type cyclicAMI; neighbourPatch zMin; transform translational; separationVector (0 0 -0.008); matchTolerance 0.05; AMIMethod faceAreaWeightAMI; } constructFrom patches; patches (zMax); }
    );
    """)

    wf(MESH_CASE, "system/snappyHexMeshDict", """
    FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }
    castellatedMesh true;
    snap            true;
    addLayers       true;

    geometry { gyroidWall.stl { type triSurfaceMesh; name gyroidWall; } }
    castellatedMeshControls
    {
        maxLocalCells       1000000;
        maxGlobalCells      4000000;
        minRefinementCells  0;
        maxLoadUnbalance    0.10;
        nCellsBetweenLevels 2;
        features ();
        refinementSurfaces { gyroidWall { level (0 0); patchInfo { type wall; } } }
        resolveFeatureAngle 45;
        refinementRegions {}
        locationInMesh (0.002986 0.002986 0.002986);
        allowFreeStandingZoneFaces true;
    }
    snapControls
    {
        nSmoothPatch 3; tolerance 2.0; nSolveIter 50; nRelaxIter 5;
    }
    addLayersControls
    {
        relativeSizes             true;
        layers                    { gyroidWall { nSurfaceLayers 4; } }
        expansionRatio            1.25;
        finalLayerThickness       0.40;
        minThickness              0.05;
        nGrow                     0;
        featureAngle              120;
        nRelaxIter                5;
        nSmoothSurfaceNormals     2;
        nSmoothNormals            3;
        nSmoothThickness          10;
        maxFaceThicknessRatio     0.5;
        maxThicknessToMedialRatio 0.3;
        minMedialAxisAngle        90;
        nBufferCellsNoExtrude     0;
        nLayerIter                50;
        nRelaxedIter              20;
    }
    meshQualityControls
    {
        maxNonOrtho 65; maxBoundarySkewness 4; maxInternalSkewness 4;
        maxConcave 80; minVol 1e-18; minTetQuality -1e30; minArea -1;
        minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;
        minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4;
        errorReduction 0.75; relaxed { maxNonOrtho 70; }
    }
    mergeTolerance 1e-6;
    """)

    wf(MESH_CASE, "system/decomposeParDict", f"""
    FoamFile {{ version 2.0; format ascii; class dictionary; object decomposeParDict; }}
    numberOfSubdomains {NP};
    method          scotch;
    """)

    print("=== [2/2] Running blockMesh + snappyHexMesh + createPatch + checkMesh ===", flush=True)
    docker_of(
        MESH_CASE,
        f"blockMesh > log.blockMesh 2>&1; "
        f"decomposePar -force > log.decompose 2>&1; "
        f"mpirun --allow-run-as-root -np {NP} snappyHexMesh -parallel -overwrite > log.snappy 2>&1; "
        f"reconstructParMesh -constant > log.reconstructMesh 2>&1; "
        f"rm -rf processor*; "
        f"createPatch -overwrite > log.createPatch 2>&1; "
        f"checkMesh > log.checkMesh 2>&1",
    )

    cm = open(os.path.join(MESH_CASE, "log.checkMesh")).read()
    m_vol = re.search(r"Total volume\s*=\s*([0-9.eE+-]+)", cm)
    m_cel = re.search(r"cells:\s+(\d+)", cm)
    print(f"Mesh built: cells={m_cel.group(1) if m_cel else '?'}, V_mesh={m_vol.group(1) if m_vol else '?'} m^3", flush=True)


def get_mesh_volume():
    cm = open(os.path.join(MESH_CASE, "log.checkMesh")).read()
    m = re.search(r"Total volume\s*=\s*([0-9.eE+-]+)", cm)
    return float(m.group(1)) if m else 1.5637621e-7


def run_cases():
    V_mesh = get_mesh_volume()
    A_fluid = V_mesh / L_CELL
    print(f"Using mesh V = {V_mesh:.7e} m^3 (porosity = {V_mesh / L_CELL**3:.4f})", flush=True)

    for cfg in CASES:
        cdir = os.path.join(BASE, cfg["name"])
        if os.path.exists(cdir):
            shutil.rmtree(cdir)
        os.makedirs(cdir)
        shutil.copytree(os.path.join(MESH_CASE, "constant", "polyMesh"), os.path.join(cdir, "constant", "polyMesh"))
        shutil.copytree(os.path.join(MESH_CASE, "system"), os.path.join(cdir, "system"))

        Ubar = cfg["Q"] / A_fluid
        k0 = max(1.5 * (0.05 * Ubar) ** 2, 1e-6)
        omega0 = max(k0 ** 0.5 / (0.09 ** 0.25 * 0.07 * D_H), 1.0)
        alpha_mol = cfg["k_th"] / (cfg["rho"] * cfg["cp"])

        st_block = ""
        if cfg["turbulent"]:
            st_block = f"""
    scalarTransport
    {{
        type            scalarTransport;
        libs            (solverFunctionObjects);
        field           T;
        resetOnStartUp  false;
        D               {alpha_mol:.8e};
        alphaD          1.0;
        alphaDt         1.1764706;
        nCorr           2;
        writeControl    writeTime;
        fvOptions
        {{
            heatSource
            {{
                type            scalarSemiImplicitSource;
                selectionMode   all;
                volumeMode      specific;
                injectionRateSuSp {{ T ({Ubar:.8e} 0); }}
            }}
        }}
    }}
    TbulkVol
    {{
        type            volFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
        log             true;
        writeFields     false;
        regionType      all;
        operation       volAverage;
        fields          (T U);
    }}
    wallArea
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        writeControl    writeTime;
        log             true;
        writeFields     false;
        regionType      patch;
        name            gyroidWall;
        operation       areaNormalIntegrate;
        fields          (U);
    }}
"""

        wf(cdir, "system/controlDict", f"""
        FoamFile {{ version 2.0; format ascii; class dictionary; object controlDict; }}
        application     simpleFoam;
        startFrom       startTime;
        startTime       0;
        stopAt          endTime;
        endTime         {cfg['endTime']};
        deltaT          1;
        writeControl    timeStep;
        writeInterval   {cfg['endTime']};
        purgeWrite      1;
        writeFormat     binary;
        writePrecision  8;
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
        {st_block}
        }}
        """)

        wf(cdir, "constant/transportProperties", f"""
        FoamFile {{ version 2.0; format ascii; class dictionary; object transportProperties; }}
        transportModel  Newtonian;
        nu              [0 2 -1 0 0 0 0] {cfg['nu']:.8e};
        """)

        if cfg["turbulent"]:
            wf(cdir, "constant/turbulenceProperties", """
            FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
            simulationType  RAS;
            RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
            """)
        else:
            wf(cdir, "constant/turbulenceProperties", """
            FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
            simulationType  laminar;
            """)

        wf(cdir, "system/fvOptions", f"""
        FoamFile {{ version 2.0; format ascii; class dictionary; object fvOptions; }}
        momentumSource
        {{
            type            meanVelocityForce;
            active          true;
            selectionMode   all;
            fields          (U);
            Ubar            (0 0 {Ubar:.8e});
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
                maxIter         50;
            }
            "(U|k|omega|T)"
            {
                solver          PBiCGStab;
                preconditioner  DILU;
                tolerance       1e-7;
                relTol          0.01;
                maxIter         50;
            }
        }
        SIMPLE
        {
            nNonOrthogonalCorrectors 1;
            consistent      no;
            pRefCell        0;
            pRefValue       0;
            residualControl { p 1e-5; U 1e-5; k 1e-5; omega 1e-5; }
        }
        relaxationFactors
        {
            fields    { p 0.3; }
            equations { U 0.5; k 0.5; omega 0.5; T 0.7; }
        }
        """)

        wf(cdir, "system/decomposeParDict", f"""
        FoamFile {{ version 2.0; format ascii; class dictionary; object decomposeParDict; }}
        numberOfSubdomains {NP};
        method          scotch;
        """)

        wf(cdir, "0/U", f"""
        FoamFile {{ version 2.0; format ascii; class volVectorField; object U; }}
        dimensions      [0 1 -1 0 0 0 0];
        internalField   uniform (0 0 {Ubar:.8e});
        boundaryField {{ {CYCLIC_BC} gyroidWall {{ type noSlip; }} }}
        """)
        wf(cdir, "0/p", f"""
        FoamFile {{ version 2.0; format ascii; class volScalarField; object p; }}
        dimensions      [0 2 -2 0 0 0 0];
        internalField   uniform 0;
        boundaryField {{ {CYCLIC_BC} gyroidWall {{ type zeroGradient; }} }}
        """)

        if cfg["turbulent"]:
            wf(cdir, "0/T", f"""
            FoamFile {{ version 2.0; format ascii; class volScalarField; object T; }}
            dimensions      [0 0 0 1 0 0 0];
            internalField   uniform 0.005;
            boundaryField {{ {CYCLIC_BC} gyroidWall {{ type fixedValue; value uniform 0; }} }}
            """)
            wf(cdir, "0/k", f"""
            FoamFile {{ version 2.0; format ascii; class volScalarField; object k; }}
            dimensions      [0 2 -2 0 0 0 0];
            internalField   uniform {k0:.6e};
            boundaryField {{ {CYCLIC_BC} gyroidWall {{ type kLowReWallFunction; value uniform 1e-10; }} }}
            """)
            wf(cdir, "0/omega", f"""
            FoamFile {{ version 2.0; format ascii; class volScalarField; object omega; }}
            dimensions      [0 0 -1 0 0 0 0];
            internalField   uniform {omega0:.6e};
            boundaryField {{ {CYCLIC_BC} gyroidWall {{ type omegaWallFunction; value uniform {omega0:.6e}; }} }}
            """)
            wf(cdir, "0/nut", f"""
            FoamFile {{ version 2.0; format ascii; class volScalarField; object nut; }}
            dimensions      [0 2 -1 0 0 0 0];
            internalField   uniform 0;
            boundaryField {{ {CYCLIC_BC} gyroidWall {{ type nutkWallFunction; value uniform 0; }} }}
            """)

        print(f"\n=== Running OpenFOAM simpleFoam: {cfg['name']} (Ubar={Ubar:.5f} m/s) ===", flush=True)
        docker_of(
            cdir,
            f"decomposePar -force > log.decompose 2>&1; "
            f"mpirun --allow-run-as-root -np {NP} simpleFoam -parallel > log.solve 2>&1; "
            f"reconstructPar -latestTime > log.reconstruct 2>&1; rm -rf processor*",
        )

        log = open(os.path.join(cdir, "log.solve")).read()
        grads = re.findall(r"pressure gradient\s*=\s*([+-]?[0-9.eE+-]+)", log)
        yp = re.findall(r"patch gyroidWall y\+\s*:\s*min\s*=\s*([0-9.eE+-]+),\s*max\s*=\s*([0-9.eE+-]+),\s*average\s*=\s*([0-9.eE+-]+)", log)
        tvol = re.findall(r"volAverage\(region0\)\s+of\s+T\s*=\s*([+-]?[0-9.eE+-]+)", log)
        area_m = re.findall(r"total area\s*=\s*([0-9.eE+-]+)", log)
        cont = re.findall(r"time step continuity errors :.*", log)
        if grads:
            g_last = float(grads[-1])
            g_prev = float(grads[max(0, len(grads) - 100)])
            dp_cell = g_last * cfg["rho"] * L_CELL
            dp_core = dp_cell * (cfg["path"] / L_CELL)
            print(f"  gradP/rho = {g_last:.4f} (100 ago: {g_prev:.4f}) | dp_cell = {dp_cell:.3f} Pa | dp_core = {dp_core/1e3:.3f} kPa")
        if yp:
            print(f"  y+ on gyroidWall: min={float(yp[-1][0]):.3f}, avg={float(yp[-1][2]):.3f}, max={float(yp[-1][1]):.3f}")
        if cont:
            print(f"  {cont[-1]}")
        if tvol:
            T_avg = float(tvol[-1])
            A_w = float(area_m[-1]) if area_m else 1.841396e-4
            Q_cell_W = cfg["rho"] * cfg["cp"] * cfg["Q"] * L_CELL
            h_est = Q_cell_W / (A_w * T_avg)
            Nu_est = h_est * D_H / cfg["k_th"]
            print(f"  T_volAvg = {T_avg:.6f} K | A_wall = {A_w:.6e} m^2 | h = {h_est:.1f} W/(m^2*K) | Nu = {Nu_est:.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh-only", action="store_true", help="Only export STL and build snappyHexMesh")
    ap.add_argument("--skip-mesh", action="store_true", help="Reuse existing mesh in output/openfoam/gyroid/mesh")
    args = ap.parse_args()

    if not args.skip_mesh:
        build_mesh()
    if not args.mesh_only:
        run_cases()


if __name__ == "__main__":
    main()
