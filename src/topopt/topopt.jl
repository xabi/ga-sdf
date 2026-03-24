# ============================================================
#  topopt/topopt.jl — Module d'optimisation topologique SIMP
# ============================================================
#
#  Optimisation topologique sur grille voxel hexaédrique.
#  Méthode : SIMP (Solid Isotropic Material with Penalization)
#  Mise à jour : OC (Optimality Criteria) avec bisection
#  Filtre : filtre de densité spatial (évite le damier)
#
#  Physiques supportées :
#    :mechanical  — minimisation de la compliance (raideur max)
#    :thermal     — minimisation de la compliance thermique (conductivité max)
#
#  Usage rapide (cantilever 3D mécanique) :
#
#    m  = TopOptMesh(60, 20, 4)
#    pr = SIMPParams(volfrac=0.3, rmin=2.0)
#
#    dpn = 3  # mécanique
#    fixed = face_dofs(m, :x0, dpn)
#    load_node = node_id(m, m.nx, m.ny÷2, m.nz÷2)
#    load_dofs   = [3*load_node - 1]   # force en y
#    load_values = [-1.0]
#
#    result = simp_solve(pr, m, fixed, load_dofs, load_values)
#    write_vtk(result, "cantilever.vtk")
#    sdf = density_to_sdf(result)
# ============================================================

include("params.jl")
include("mesh.jl")
include("fem.jl")
include("sensitivity.jl")
include("filter.jl")
include("oc.jl")
include("solve.jl")
include("export.jl")
