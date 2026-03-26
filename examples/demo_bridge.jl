# ============================================================
#  demo_bridge.jl — Pont 3D simplement appuyé (SIMP + OC)
#
#  Domaine : 120×40×4 éléments
#  BC      : - rouleau gauche  : nœuds (x=0,   y=0) → uy=uz=0
#             - rouleau droit  : nœuds (x=lx,  y=0) → uy=uz=0
#             - anti-glissement: nœuds (x=lx/2,y=0) → ux=0
#               (axe de symétrie → ne brise pas la symétrie du problème)
#  Charge  : force -Y répartie sur les nœuds (x=lx/2, y=ly)
# ============================================================

using GaSdf, Printf
import Ferrite: ConstraintHandler, Dirichlet, add!, close!, update!,
                addnodeset!, getnodeset, ndofs
import Meshing: isosurface, MarchingCubes
import GeometryBasics, FileIO

mkpath("output")

function demo_bridge(;
        nx       = 120,
        ny       = 40,
        nz       = 4,
        volfrac  = 0.4,
        rmin     = 3.0,
        maxiter  = 150,
        verbose  = true)

    m  = TopOptMesh(nx, ny, nz)
    pr = SIMPParams(physics=:mechanical, volfrac=volfrac, rmin=rmin,
                    maxiter=maxiter, verbose=verbose)

    grid = ferrite_grid(m)
    dh   = setup_dofhandler(pr, grid)

    lx = m.hx * nx
    ly = m.hy * ny

    # ── Supports symétriques ─────────────────────────────────
    addnodeset!(grid, "support_left",
                x -> abs(x[1]) < 1e-10 && abs(x[2]) < 1e-10)
    addnodeset!(grid, "support_right",
                x -> abs(x[1] - lx) < 1e-10 && abs(x[2]) < 1e-10)
    # Contrainte anti-mode-rigide en x sur l'axe de symétrie (x=lx/2, y=0)
    addnodeset!(grid, "midspan_base",
                x -> abs(x[1] - lx/2) < m.hx/2 && abs(x[2]) < 1e-10)

    ch = ConstraintHandler(dh)
    # Deux rouleaux identiques : uy=0, uz=0 (libres en x)
    add!(ch, Dirichlet(:u, getnodeset(grid, "support_left"),
                       (x,t) -> [0.0, 0.0], [2, 3]))
    add!(ch, Dirichlet(:u, getnodeset(grid, "support_right"),
                       (x,t) -> [0.0, 0.0], [2, 3]))
    # Élimination du mode rigide en x sur l'axe de symétrie
    add!(ch, Dirichlet(:u, getnodeset(grid, "midspan_base"),
                       (x,t) -> [0.0], [1]))
    close!(ch)
    update!(ch, 0.0)

    # ── Charge : force -Y répartie sur les nœuds haut-centre ─
    f = zeros(ndofs(dh))
    # Nœuds à x = lx/2, y = ly (arête haut-centre, tous z)
    top_nodes = [node_id(m, nx÷2, ny, k) for k in 0:nz]
    for nid in top_nodes
        f[3*nid - 1] -= 1.0 / length(top_nodes)
    end

    @printf("\nPont %d×%d×%d  volfrac=%.2f  rmin=%.1f\n",
            nx, ny, nz, volfrac, rmin)
    @printf("Appuis : rouleaux x=0 et x=%.0f (y=0, symétrique)  ux=0 à x=%.0f\n", lx, lx/2)
    @printf("Charge : %d nœuds à x=%.0f, y=%.0f\n\n",
            length(top_nodes), lx/2, ly)

    # ── SIMP ─────────────────────────────────────────────────
    result = simp_solve(pr, m, ch, f)

    @printf("\nRésultat : %s en %d itérations  C_final=%.4f\n",
            result.converged ? "convergé" : "max iter atteint",
            result.iter, result.compliance[end])

    write_vtk(result, "output/bridge.vtk")
    _bridge_to_stl(result, "output/bridge.stl")

    result
end

function _bridge_to_stl(result::TopOptResult, path::String; threshold=0.5)
    m  = result.mesh
    ρ  = result.ρ_grid

    xs = Float32[i * m.hx for i in 0:m.nx]
    ys = Float32[j * m.hy for j in 0:m.ny]
    zs = Float32[k * m.hz for k in 0:m.nz]

    nx, ny, nz = m.nx, m.ny, m.nz
    nodegrid = zeros(Float32, nx+1, ny+1, nz+1)
    cnt       = zeros(Int,    nx+1, ny+1, nz+1)
    for k in 1:nz, j in 1:ny, i in 1:nx
        v = Float32(threshold - ρ[i,j,k])   # convention ga-sdf : négatif = matière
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
