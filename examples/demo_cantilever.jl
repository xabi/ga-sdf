# ============================================================
#  demo_cantilever.jl — Cantilever 3D classique (SIMP + OC)
#
#  Domaine : 60×30×4 éléments
#  BC      : face gauche (x=0) encastrée
#  Charge  : force ponctuelle -Y au milieu de la face droite
# ============================================================

using GaSdf, Printf
import Ferrite: ConstraintHandler, Dirichlet, add!, close!, update!,
                getfacetset, ndofs
import Meshing: isosurface, MarchingCubes
import GeometryBasics, FileIO

mkpath("output")

function demo_cantilever(;
        nx       = 60,
        ny       = 30,
        nz       = 4,
        volfrac  = 0.3,
        rmin     = 2.5,
        maxiter  = 100,
        verbose  = true)

    m  = TopOptMesh(nx, ny, nz)
    pr = SIMPParams(physics=:mechanical, volfrac=volfrac, rmin=rmin,
                    maxiter=maxiter, verbose=verbose)

    grid = ferrite_grid(m)
    dh   = setup_dofhandler(pr, grid)

    # ── Boundary conditions : encastrement face gauche ──────────
    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(grid, "left"), (x,t) -> zeros(3)))
    close!(ch)
    update!(ch, 0.0)

    # ── Charge : force -Y sur le nœud central de la face droite ─
    f = zeros(ndofs(dh))

    # Face droite = x = nx*hx, cherche les nœuds à mi-hauteur et mi-profondeur
    # node_id(m, ix, iy, iz) avec ix,iy,iz indices 0-based des nœuds
    mid_y = ny ÷ 2
    mid_z = nz ÷ 2
    nid   = node_id(m, nx, mid_y, mid_z)   # nœud (nx, ny/2, nz/2)
    # DOFs : 3 par nœud (u_x, u_y, u_z) → u_y = dof 3*nid-1
    f[3*nid - 1] = -1.0

    @printf("\nCantilever %d×%d×%d  volfrac=%.2f  rmin=%.1f\n",
            nx, ny, nz, volfrac, rmin)
    @printf("Charge appliquée au nœud %d (y-direction)\n\n", nid)

    # ── SIMP ────────────────────────────────────────────────────
    result = simp_solve(pr, m, ch, f)

    @printf("\nRésultat : %s en %d itérations  C_final=%.4f\n",
            result.converged ? "convergé" : "max iter atteint",
            result.iter, result.compliance[end])

    # ── Export STL ─────────────────────────────────────────────
    stl_path = "output/cantilever.stl"
    _topopt_to_stl(result, stl_path; threshold=0.5)

    result
end

function _topopt_to_stl(result::TopOptResult, path::String; threshold=0.5)
    m  = result.mesh
    ρ  = result.ρ_grid   # nx × ny × nz

    # Grille de coordonnées (centres des éléments)
    xs = Float32[i * m.hx for i in 0:m.nx]
    ys = Float32[j * m.hy for j in 0:m.ny]
    zs = Float32[k * m.hz for k in 0:m.nz]

    # SDF : ρ - threshold (positif = matière)
    # On interpole aux nœuds par moyenne des 8 éléments voisins
    nx, ny, nz = m.nx, m.ny, m.nz
    grid = zeros(Float32, nx+1, ny+1, nz+1)
    cnt  = zeros(Int,    nx+1, ny+1, nz+1)
    for k in 1:nz, j in 1:ny, i in 1:nx
        v = Float32(ρ[i,j,k] - threshold)
        for dk in 0:1, dj in 0:1, di in 0:1
            grid[i+di, j+dj, k+dk] += v
            cnt[ i+di, j+dj, k+dk] += 1
        end
    end
    grid ./= max.(cnt, 1)

    verts, tris = isosurface(grid, MarchingCubes(iso=0.0f0), xs, ys, zs)
    mesh = GeometryBasics.Mesh(
        [GeometryBasics.Point3f(v...) for v in verts],
        [GeometryBasics.TriangleFace{Int}(t...) for t in tris])
    FileIO.save(path, mesh)
    @printf("STL : %s  (%d faces)\n", path, length(GeometryBasics.faces(mesh)))
end
