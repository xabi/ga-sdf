# ============================================================
#  topopt/topopt.jl — Module d'optimisation topologique SIMP
# ============================================================
#
#  Méthode  : SIMP (Solid Isotropic Material with Penalization)
#  Mise à jour : OC (Optimality Criteria) + bisection
#  FEM      : Ferrite.jl — éléments Q1 hexaédriques, Gauss 2×2×2
#  Filtre   : filtre de densité spatial (évite le damier)
#
#  Physiques : :mechanical (compliance min) | :thermal (conductivité max)
#
#  ── Usage rapide (cantilever 3D mécanique) ──────────────────
#
#    m    = TopOptMesh(60, 20, 4)
#    pr   = SIMPParams(volfrac=0.3, rmin=2.0)
#    grid = ferrite_grid(m)
#    dh   = setup_dofhandler(pr, grid)
#
#    ch = ConstraintHandler(dh)
#    add!(ch, Dirichlet(:u, getfacetset(grid, "left"), (x,t) -> zeros(3)))
#    close!(ch); update!(ch, 0.0)
#
#    f = zeros(ndofs(dh))
#    f[3 * node_id(m, m.nx, m.ny÷2, m.nz÷2) - 1] = -1.0
#
#    result = simp_solve(pr, m, ch, f)
#    write_vtk(result, "cantilever.vtk")
#    sdf    = density_to_sdf(result)
# ============================================================

using Ferrite

include("params.jl")
include("mesh.jl")
include("fem.jl")
include("sensitivity.jl")
include("filter.jl")
include("oc.jl")
include("solve.jl")
include("export.jl")
