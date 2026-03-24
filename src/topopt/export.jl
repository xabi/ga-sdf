# ============================================================
#  topopt/export.jl — Conversion densité → pipeline ga-sdf
# ============================================================

"""
    density_to_sdf(result::TopOptResult; threshold=0.5) -> Array{Float64,3}

Convertit le champ de densité optimisé en un champ SDF binaire
utilisable par le pipeline ga-sdf.

Le SDF est positif à l'intérieur de la matière et négatif à l'extérieur.
La géométrie binaire est `ρ > threshold`.

Compatible avec `voxelize` / `marching_cubes` / `sdf_adaptive_lattice`.
"""
function density_to_sdf(result::TopOptResult; threshold::Float64 = 0.5)
    ρ = result.ρ_grid   # nx × ny × nz
    m = result.mesh

    # Distance signée approchée : valeur ρ récentrée autour du seuil
    # sdf > 0 → solide, sdf < 0 → vide
    sdf = ρ .- threshold

    # Normaliser pour que la valeur max soit ≈ 1 et que les unités
    # correspondent à la résolution physique du maillage
    h = min(m.hx, m.hy, m.hz)
    sdf .*= h

    return sdf
end

"""
    density_as_modulation(result::TopOptResult) -> Function

Retourne une fonction `density_fn(x, y, z) -> Float64` qui interpole
le champ de densité optimisé en tout point de l'espace.

Utilisable comme `density_fn` dans `sdf_adaptive_lattice` pour moduler
l'épaisseur d'un lattice selon la carte de densité.

```julia
density_fn = density_as_modulation(result)
sdf_adaptive_lattice(sdf_outer, density_fn; ...)
```
"""
function density_as_modulation(result::TopOptResult)
    ρ = result.ρ_grid
    m = result.mesh

    nx, ny, nz = m.nx, m.ny, m.nz
    hx, hy, hz = m.hx, m.hy, m.hz

    function density_fn(x::Float64, y::Float64, z::Float64)
        # Coordonnées dans l'espace élément (0-based, centre du premier = hx/2)
        ix = (x - hx/2) / hx
        iy = (y - hy/2) / hy
        iz = (z - hz/2) / hz

        i0 = floor(Int, ix) + 1
        j0 = floor(Int, iy) + 1
        k0 = floor(Int, iz) + 1

        # Clamp aux bords
        i0 = clamp(i0, 1, nx)
        j0 = clamp(j0, 1, ny)
        k0 = clamp(k0, 1, nz)

        # Interpolation trilinéaire
        i1 = min(i0+1, nx); j1 = min(j0+1, ny); k1 = min(k0+1, nz)
        fx = clamp(ix - (i0-1), 0.0, 1.0)
        fy = clamp(iy - (j0-1), 0.0, 1.0)
        fz = clamp(iz - (k0-1), 0.0, 1.0)

        c000 = ρ[i0,j0,k0]; c100 = ρ[i1,j0,k0]
        c010 = ρ[i0,j1,k0]; c110 = ρ[i1,j1,k0]
        c001 = ρ[i0,j0,k1]; c101 = ρ[i1,j0,k1]
        c011 = ρ[i0,j1,k1]; c111 = ρ[i1,j1,k1]

        (1-fz)*((1-fy)*((1-fx)*c000 + fx*c100) + fy*((1-fx)*c010 + fx*c110)) +
            fz*((1-fy)*((1-fx)*c001 + fx*c101) + fy*((1-fx)*c011 + fx*c111))
    end

    density_fn
end

"""
    write_vtk(result::TopOptResult, path::String)

Exporte le champ de densité en format VTK (ASCII legacy) pour visualisation
dans ParaView ou VisIt.
"""
function write_vtk(result::TopOptResult, path::String)
    m  = result.mesh
    ρ  = result.ρ_grid
    nx, ny, nz = m.nx, m.ny, m.nz
    nn = (nx+1)*(ny+1)*(nz+1)
    ne = nx*ny*nz

    open(path, "w") do io
        println(io, "# vtk DataFile Version 3.0")
        println(io, "TopOpt density field")
        println(io, "ASCII")
        println(io, "DATASET STRUCTURED_GRID")
        println(io, "DIMENSIONS $(nx+1) $(ny+1) $(nz+1)")
        println(io, "POINTS $nn float")

        for k in 0:nz, j in 0:ny, i in 0:nx
            @printf(io, "%.6f %.6f %.6f\n", i*m.hx, j*m.hy, k*m.hz)
        end

        println(io, "CELL_DATA $ne")
        println(io, "SCALARS density float 1")
        println(io, "LOOKUP_TABLE default")
        for k in 1:nz, j in 1:ny, i in 1:nx
            @printf(io, "%.6f\n", ρ[i,j,k])
        end
    end

    @printf("VTK écrit : %s\n", path)
end
