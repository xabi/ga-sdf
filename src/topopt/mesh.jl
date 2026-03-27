# ============================================================
#  topopt/mesh.jl — Maillage hexaédrique régulier (Ferrite)
# ============================================================

"""
    TopOptMesh

Dimensions du domaine pour l'optimisation topologique.
Le maillage Ferrite est généré via `ferrite_grid(m)`.

- Éléments : nx × ny × nz hexaèdres de taille hx × hy × hz
- Nœuds    : (nx+1) × (ny+1) × (nz+1)
"""
struct TopOptMesh
    nx ::Int
    ny ::Int
    nz ::Int
    hx ::Float64
    hy ::Float64
    hz ::Float64
end

"""
    TopOptMesh(nx, ny, nz; lx, ly, lz)

Construit les dimensions du maillage sur [0,lx]×[0,ly]×[0,lz].
"""
function TopOptMesh(nx::Int, ny::Int, nz::Int;
                    lx::Float64 = Float64(nx),
                    ly::Float64 = Float64(ny),
                    lz::Float64 = Float64(nz))
    TopOptMesh(nx, ny, nz, lx/nx, ly/ny, lz/nz)
end

nelems(m::TopOptMesh) = m.nx * m.ny * m.nz
nnodes_mesh(m::TopOptMesh) = (m.nx+1) * (m.ny+1) * (m.nz+1)

"""
    ferrite_grid(m::TopOptMesh) -> Ferrite.Grid

Génère le maillage Ferrite correspondant au TopOptMesh.

Ferrite crée automatiquement les facesets suivants :
  `"left"`, `"right"` → x=0, x=lx
  `"bottom"`, `"top"` → y=0, y=ly
  `"front"`, `"back"` → z=0, z=lz
"""
function ferrite_grid(m::TopOptMesh)
    generate_grid(Hexahedron, (m.nx, m.ny, m.nz),
                  Ferrite.Vec{3}((0.0, 0.0, 0.0)),
                  Ferrite.Vec{3}((m.hx * m.nx, m.hy * m.ny, m.hz * m.nz)))
end

"""
    setup_dofhandler(pr::SIMPParams, grid) -> DofHandler

Crée et ferme le DofHandler Ferrite selon la physique :
- `:mechanical` → champ `:u`, 3 dof/nœud (Q1³)
- `:thermal`    → champ `:T`, 1 dof/nœud (Q1)
"""
function setup_dofhandler(pr::SIMPParams, grid)
    dh = DofHandler(grid)
    if pr.physics === :mechanical
        add!(dh, :u, Lagrange{RefHexahedron, 1}()^3)
    else
        add!(dh, :T, Lagrange{RefHexahedron, 1}())
    end
    close!(dh)
    dh
end

"""
    node_id(m, grid, i, j, k) -> Int

Index global Ferrite du nœud de coin (i,j,k) en base 0.
Ferrite ordonne les nœuds dans le même ordre que `generate_grid` :
  id = i + (nx+1)*j + (nx+1)*(ny+1)*k + 1
"""
@inline node_id(m::TopOptMesh, i::Int, j::Int, k::Int) =
    i + (m.nx+1)*j + (m.nx+1)*(m.ny+1)*k + 1
