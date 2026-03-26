# ============================================================
#  demo_topopt_hx.jl — Structure optimisée autour d'un échangeur de chaleur
#
#  Pipeline :
#    1. HeatExchangerProblem → HeatExchangerSolution
#       HX cylindrique (fiable pour le path planner).
#    2. TopOptProblem (upstream = RectDomain du bracket)
#       - passive_void_sdf = hx_sol.sdf_tube  → canaux forcés vides
#       - passive_solid_sdf = hx_sol.problem.solid → corps HX forcé solide
#       Le topopt optimise uniquement le matériau du BRACKET autour du HX.
#
#  Géométrie (monde, centré sur le HX) :
#    - HX   : cylindre R_mm × L_mm, centré à (0,0,0)
#    - Bracket : boîte (bw×bw×bl) contenant le HX + marges
#
#  BC       : face z=−bl/2 encastrée (face montage)
#  Charge   : force −y répartie sur la face z=+bl/2 (extrémité libre)
#
#  Usage :
#    include("examples/demo_topopt_hx.jl")
#    sol = demo_topopt_hx()                     # ~5-10 min
#    sol = demo_topopt_hx(resolution_topopt=3.0, maxiter=150)  # rapide
# ============================================================

using GaSdf, Printf
import Ferrite: ConstraintHandler, Dirichlet, add!, close!, update!,
                getfacetset, ndofs
import Meshing: isosurface, MarchingCubes
import GeometryBasics, FileIO

mkpath("output")

_slab_hx(p::Vec3, z0::Float32, dz::Float32) = abs(p[3] - z0) - dz

function demo_topopt_hx(;
        # ── HX cylindrique ──────
        R_mm            = 20.0,    # rayon HX [mm]
        L_mm            = 60.0,    # longueur HX [mm]
        Q_W             = 1_500.0,
        dp_max_hot      = 40_000.0,
        dp_max_cold     = 25_000.0,
        k_wall          = 16.0,
        r_lobe          = 2.0,
        w_wall          = 0.35,
        wall_t          = 0.5,
        resolution_hx   = 1.5f0,   # path planning [mm]
        pitch_factor    = 2.5,
        # ── Bracket (boîte autour du HX) ──
        # Garder les marges petites : chaque +1mm ajoute ~2×(nx×ny) éléments
        margin_xy       = 8.0,     # marge radiale bracket [mm]
        margin_z        = 5.0,     # marge longitudinale   [mm]
        # ── TopOpt ──────────────
        # resolution_topopt contrôle directement la taille du système FEM :
        #   2mm → ~160k DOFs (UMFPACK ~200MB)   ← à éviter sans 8GB+ RAM
        #   3mm → ~38k  DOFs (UMFPACK ~20MB)    ← par défaut
        #   4mm → ~15k  DOFs (UMFPACK ~5MB)     ← rapide / test
        volfrac         = 0.35,
        rmin            = 3.0,
        resolution_topopt = 3.0,
        maxiter         = 200,
        verbose         = true)

    # ── 1. HeatExchangerProblem (cylindre centré à l'origine) ─
    R  = Float32(R_mm)
    Lh = Float32(L_mm / 2)

    hx_prob = HeatExchangerProblem(
        Float64(Q_W),
        fluid(:rp1), 350.0, Float64(dp_max_hot),
        fluid(:lox),  90.0, Float64(dp_max_cold),
        Float64(k_wall);
        solid       = p -> sdf_cylinder(p, R, Lh),
        lateral_sdf = let R=R; p -> R - sqrt(p[1]^2 + p[2]^2) end,
        entry_sdf   = p -> _slab_hx(p, -Lh, 3f0),
        exit_sdf    = p -> _slab_hx(p,  Lh, 3f0),
        bbox_min    = Vec3(-R - 2f0, -R - 2f0, -Lh - 2f0),
        bbox_max    = Vec3( R + 2f0,  R + 2f0,  Lh + 2f0),
        r_lobe      = Float64(r_lobe),
        w_wall      = Float64(w_wall),
        wall_t      = Float64(wall_t),
        resolution  = Float32(resolution_hx),
        pitch_factor= Float64(pitch_factor))

    verbose && println("\n── Étape 1 : HeatExchangerProblem ──────────────────────")
    hx_sol = solve(hx_prob; verbose=verbose)
    verbose && println(hx_sol)

    # ── 2. Bracket (RectDomain centré sur le HX) ─────────────
    # Le bracket englobe le HX avec une marge de matière structurelle.
    bw = Float32(R_mm + margin_xy)    # demi-largeur (x et y)
    bl = Float32(L_mm / 2 + margin_z) # demi-longueur (z)
    bmin = Vec3(-bw, -bw, -bl)
    bmax = Vec3( bw,  bw,  bl)
    bracket = RectDomain(bmin, bmax)

    # Estimation mémoire avant de lancer le topopt
    let r  = Float64(resolution_topopt),
        nx = max(2, round(Int, 2*bw / r)),
        ny = max(2, round(Int, 2*bw / r)),
        nz = max(2, round(Int, 2*bl / r)),
        ne = nx*ny*nz,
        nd = (nx+1)*(ny+1)*(nz+1)*3
        @printf("\nBracket : %.0f×%.0f×%.0f mm  (HX R=%.0f L=%.0f mm)\n",
                2*bw, 2*bw, 2*bl, R_mm, L_mm)
        @printf("Mesh    : %d×%d×%d = %d éléments  %d DOFs\n", nx, ny, nz, ne, nd)
        umf_mb = nd * 50 / 1e6   # ~50 octets/DOF pour UMFPACK LU (heuristique)
        filt_mb = ne * 113 * 8 / 1e6  # rmin=3 → ~113 voisins/élément
        @printf("RAM est.: UMFPACK ~%.0f MB  filtre ~%.0f MB  total ~%.0f MB\n",
                umf_mb, filt_mb, umf_mb + filt_mb + 50)
        nd > 200_000 &&
            @printf("⚠  DOFs > 200k — risque OOM. Augmenter resolution_topopt ou réduire les marges.\n")
    end

    # ── 3. Contraintes passives ───────────────────────────────
    # passive_void  : intérieur des canaux (sdf_tube < 0 → fluide)
    # passive_solid : corps du HX (sdf_cylinder < 0 → on force solide
    #                 pour que la structure s'appuie dessus)
    hx_tube  = hx_sol.sdf_tube
    hx_solid = let R=R, Lh=Lh; p -> sdf_cylinder(p, R, Lh) end

    # ── 4. TopOptProblem ──────────────────────────────────────
    params = SIMPParams(
        physics = :mechanical,
        volfrac = Float64(volfrac),
        rmin    = Float64(rmin),
        maxiter = maxiter,
        verbose = verbose)

    # BCs en coords locales [0, 2bw]×[0, 2bw]×[0, 2bl] du mesh Ferrite
    function setup_fn(m, grid, dh)
        ch = ConstraintHandler(dh)
        # Encastrement : face "front" (z=0 local = z=−bl monde) → face montage
        add!(ch, Dirichlet(:u, getfacetset(grid, "front"),
                           (x, t) -> zeros(3)))
        close!(ch); update!(ch, 0.0)

        # Charge −y répartie sur la face "back" (z=2bl local = z=+bl monde)
        f = zeros(ndofs(dh))
        back_nodes = [node_id(m, i, j, m.nz)
                      for i in 0:m.nx for j in 0:m.ny]
        w = 1.0 / length(back_nodes)
        for nid in back_nodes
            f[3*nid - 1] -= w
        end
        ch, f
    end

    verbose && println("\n── Étape 2 : TopOptProblem ──────────────────────────────")
    topopt_pr = TopOptProblem(bracket, params, setup_fn;
                              resolution_mm    = resolution_topopt,
                              passive_void_sdf = hx_tube,
                              passive_solid_sdf= hx_solid)

    topopt_sol = solve(topopt_pr; verbose=verbose)
    result     = topopt_sol.result

    @printf("\nRésultat topopt : %s en %d itérations  C_final=%.4f\n",
            result.converged ? "convergé" : "max iter atteint",
            result.iter, result.compliance[end])
    @printf("Thermique HX   : Q=%.0f W  ε=%.3f  ΔP_hot=%.0f Pa\n",
            hx_sol.Q_W, hx_sol.ε, hx_sol.dp_hot)

    # ── Export ────────────────────────────────────────────────
    write_vtk(result, "output/topopt_hx.vtk")
    _topopt_hx_to_stl(result, "output/topopt_hx_structure.stl")
    render_hx(hx_sol; prefix="topopt_hx_channels",
              resolution=0.8f0, output_dir="output")

    topopt_sol
end

function _topopt_hx_to_stl(result::TopOptResult, path::String; threshold=0.5)
    m  = result.mesh
    ρ  = result.ρ_grid

    xs = Float32[i * m.hx for i in 0:m.nx]
    ys = Float32[j * m.hy for j in 0:m.ny]
    zs = Float32[k * m.hz for k in 0:m.nz]

    nx, ny, nz = m.nx, m.ny, m.nz
    nodegrid = zeros(Float32, nx+1, ny+1, nz+1)
    cnt      = zeros(Int,    nx+1, ny+1, nz+1)
    for k in 1:nz, j in 1:ny, i in 1:nx
        v = Float32(threshold - ρ[i,j,k])
        for dk in 0:1, dj in 0:1, di in 0:1
            nodegrid[i+di, j+dj, k+dk] += v
            cnt[      i+di, j+dj, k+dk] += 1
        end
    end
    nodegrid ./= max.(cnt, 1)

    verts, tris = isosurface(nodegrid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [GeometryBasics.Point3f(v...) for v in verts],
        [GeometryBasics.TriangleFace{Int}(t...) for t in tris])
    FileIO.save(path, mesh)
    @printf("STL structure : %s  (%d faces)\n", path,
            length(GeometryBasics.faces(mesh)))
end
