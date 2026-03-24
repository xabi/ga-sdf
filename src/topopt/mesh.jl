# ============================================================
#  topopt/mesh.jl — Maillage hexaédrique régulier
# ============================================================

"""
    TopOptMesh

Maillage hexaédrique régulier aligné sur la grille voxel.

- Éléments : nx × ny × nz cubes de taille hx × hy × hz
- Nœuds    : (nx+1) × (ny+1) × (nz+1) coins
- Indices  : 1-based dans tout le module

L'élément (ie, je, ke) correspond au voxel (ie, je, ke) de la grille SDF.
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

Construit un maillage nx×ny×nz sur un domaine [0,lx]×[0,ly]×[0,lz].
"""
function TopOptMesh(nx::Int, ny::Int, nz::Int;
                    lx::Float64 = Float64(nx),
                    ly::Float64 = Float64(ny),
                    lz::Float64 = Float64(nz))
    TopOptMesh(nx, ny, nz, lx/nx, ly/ny, lz/nz)
end

nelems(m::TopOptMesh) = m.nx * m.ny * m.nz
nnodes(m::TopOptMesh) = (m.nx+1) * (m.ny+1) * (m.nz+1)

"""
    node_id(m, i, j, k) -> Int

Index global du nœud de coin (i, j, k) en base 0.
"""
@inline node_id(m::TopOptMesh, i::Int, j::Int, k::Int) =
    i + (m.nx+1)*j + (m.nx+1)*(m.ny+1)*k + 1

"""
    elem_nodes(m, ie, je, ke) -> SVector{8,Int}

Indices globaux des 8 nœuds de l'élément (ie, je, ke) en base 1.
Ordre isoparamétrique standard :
  1:(ie-1, je-1, ke-1)  2:(ie, je-1, ke-1)  3:(ie, je, ke-1)  4:(ie-1, je, ke-1)
  5:(ie-1, je-1, ke  )  6:(ie, je-1, ke  )  7:(ie, je, ke  )  8:(ie-1, je, ke  )
"""
function elem_nodes(m::TopOptMesh, ie::Int, je::Int, ke::Int)
    i, j, k = ie-1, je-1, ke-1
    SVector{8,Int}(
        node_id(m, i,   j,   k  ),
        node_id(m, i+1, j,   k  ),
        node_id(m, i+1, j+1, k  ),
        node_id(m, i,   j+1, k  ),
        node_id(m, i,   j,   k+1),
        node_id(m, i+1, j,   k+1),
        node_id(m, i+1, j+1, k+1),
        node_id(m, i,   j+1, k+1),
    )
end

"""
    elem_index(m, ie, je, ke) -> Int

Index linéaire 1-based de l'élément (ie, je, ke).
"""
@inline elem_index(m::TopOptMesh, ie::Int, je::Int, ke::Int) =
    ie + m.nx*(je-1) + m.nx*m.ny*(ke-1)

"""
    elem_ijk(m, e) -> (ie, je, ke)

Inverse de elem_index : retourne les coordonnées 3D de l'élément e.
"""
function elem_ijk(m::TopOptMesh, e::Int)
    e1  = e - 1
    ie  = e1 % m.nx + 1
    tmp = e1 ÷ m.nx
    je  = tmp % m.ny + 1
    ke  = tmp ÷ m.ny + 1
    ie, je, ke
end

"""
    elem_center(m, ie, je, ke) -> (x, y, z)

Coordonnées du centre de l'élément (ie, je, ke).
"""
elem_center(m::TopOptMesh, ie, je, ke) =
    ((ie-0.5)*m.hx, (je-0.5)*m.hy, (ke-0.5)*m.hz)
