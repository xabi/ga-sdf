# ============================================================
#  demo_topopt_plate.jl — Plaque cantilever avec trous forcés vides
#
#  Démontre TopOptProblem + passive_void_sdf automatique.
#
#  Domaine  : lx × ly × lz mm (défaut 120 × 40 × 8)
#  Trous    : grille nx_holes × ny_holes de cylindres (demi-axe selon z)
#             → forcés vides via passive_void_sdf, sans intervention manuelle
#  BC       : encastrement face gauche (x=0)
#  Charge   : force -y répartie sur la face droite (x=lx)
#
#  La topologie optimale doit :
#    - contourner les trous (éléments passifs vides)
#    - relier l'encastrement au point de charge
#    - respecter la fraction volumique cible
# ============================================================

using GaSdf, Printf
import Ferrite: ConstraintHandler, Dirichlet, add!, close!, update!,
                getfacetset, ndofs
import Meshing: isosurface, MarchingCubes
import GeometryBasics, FileIO

mkpath("output")

function demo_topopt_plate(;
        lx           = 120.0,   # longueur [mm]
        ly           =  40.0,   # hauteur  [mm]
        lz           =   8.0,   # épaisseur [mm]
        hole_r       =   4.0,   # rayon des trous [mm]
        nx_holes     =   4,     # colonnes de trous
        ny_holes     =   2,     # rangées de trous
        volfrac      =   0.4,
        rmin         =   2.5,
        resolution_mm =  1.0,
        maxiter      = 300,
        verbose      = true)

    # ── Upstream : plaque pleine ──────────────────────────────
    bmin   = Vec3(0f0, 0f0, 0f0)
    bmax   = Vec3(Float32(lx), Float32(ly), Float32(lz))
    domain = RectDomain(bmin, bmax)

    # ── Trous : grille régulière de cylindres selon z ────────
    # Positions régulièrement espacées, décalées de la face d'encastrement
    # (1ère colonne à lx/(nx+1) pour ne pas toucher l'encastrement)
    xs = Float32[lx * i / (nx_holes + 1) for i in 1:nx_holes]
    ys = Float32[ly * j / (ny_holes + 1) for j in 1:ny_holes]
    centers = [Vec3(x, y, Float32(lz/2)) for x in xs for y in ys]
    r_hole  = Float32(hole_r)
    h_hole  = Float32(lz/2 + 2.0)   # dépasse de ±2 mm de part et d'autre

    # SDF union des trous (coords monde, ici = coords locales car bmin=0)
    holes_sdf = let cs=centers, r=r_hole, h=h_hole
        function (p::Vec3)
            d = Inf32
            for c in cs
                d = min(d, sdf_cylinder(p .- c, r, h))
            end
            d
        end
    end

    # ── SIMP params ──────────────────────────────────────────
    params = SIMPParams(
        physics = :mechanical,
        volfrac = Float64(volfrac),
        rmin    = Float64(rmin),
        maxiter = maxiter,
        verbose = verbose)

    # ── BCs et charges (coords locales [0,lx]×[0,ly]×[0,lz]) ─
    function setup_fn(m, grid, dh)
        ch = ConstraintHandler(dh)
        # Encastrement : face gauche
        add!(ch, Dirichlet(:u, getfacetset(grid, "left"),
                           (x, t) -> zeros(3)))
        close!(ch); update!(ch, 0.0)

        # Charge -y répartie sur les nœuds de la face droite
        f = zeros(ndofs(dh))
        right_nodes = [node_id(m, m.nx, j, k)
                       for j in 0:m.ny for k in 0:m.nz]
        w = 1.0 / length(right_nodes)
        for nid in right_nodes
            f[3*nid - 1] -= w   # composante y (dof 2)
        end
        ch, f
    end

    # ── TopOptProblem ─────────────────────────────────────────
    @printf("\nPlaque %g×%g×%g mm  —  %d×%d trous r=%.1f mm\n",
            lx, ly, lz, nx_holes, ny_holes, hole_r)
    @printf("volfrac=%.2f  rmin=%.1f  résolution=%.1f mm\n\n",
            volfrac, rmin, resolution_mm)

    topopt_pr = TopOptProblem(domain, params, setup_fn;
                              resolution_mm    = resolution_mm,
                              passive_void_sdf = holes_sdf)

    topopt_sol = solve(topopt_pr; verbose=verbose)
    result     = topopt_sol.result

    @printf("\nRésultat : %s en %d itérations  C_final=%.4f\n",
            result.converged ? "convergé" : "max iter atteint",
            result.iter, result.compliance[end])

    # ── Export ────────────────────────────────────────────────
    write_vtk(result, "output/plate_holes.vtk")
    _plate_to_stl(result, "output/plate_holes.stl")

    topopt_sol
end

function _plate_to_stl(result::TopOptResult, path::String; threshold=0.5)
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
    @printf("STL : %s  (%d faces)\n", path, length(GeometryBasics.faces(mesh)))
end
