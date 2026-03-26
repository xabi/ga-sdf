# ============================================================
#  topopt/export.jl — Conversion densité → pipeline ga-sdf
# ============================================================

"""
    density_to_sdf(result::TopOptResult; threshold=0.5) -> Array{Float32,3}

Convertit le champ de densité optimisé en un champ SDF binaire
utilisable par le pipeline ga-sdf (Float32, convention ga-sdf : négatif = matière).

La géométrie binaire est `ρ > threshold`.

Compatible avec `voxelize` / `marching_cubes`. Pour moduler un lattice, voir `density_as_modulation`.
"""
function density_to_sdf(result::TopOptResult; threshold::Float64 = 0.5)
    ρ = result.ρ_grid   # nx × ny × nz, Float64
    m = result.mesh
    h = Float32(min(m.hx, m.hy, m.hz))
    # Convention ga-sdf : négatif à l'intérieur → -(ρ - threshold) * h
    return @. Float32(-(ρ - threshold) * h)
end

"""
    density_as_modulation(result::TopOptResult) -> Function

Retourne une fonction `density_fn(p::Vec3) -> Float32` qui interpole
le champ de densité optimisé en tout point de l'espace.

Utilisable directement comme `density_fn` dans `sdf_adaptive_lattice` :

```julia
density_fn = density_as_modulation(result)
sdf = p -> sdf_adaptive_lattice(p, sdf_octet_truss, density_fn, -1.5f0, 0.5f0)
```
"""
function density_as_modulation(result::TopOptResult)
    ρ = result.ρ_grid
    m = result.mesh

    nx, ny, nz = m.nx, m.ny, m.nz
    hx, hy, hz = Float32(m.hx), Float32(m.hy), Float32(m.hz)

    function density_fn(p::Vec3)
        x, y, z = p[1], p[2], p[3]

        # Coordonnées dans l'espace élément (0-based, centre du premier = hx/2)
        ix = (x - hx/2f0) / hx
        iy = (y - hy/2f0) / hy
        iz = (z - hz/2f0) / hz

        i0 = floor(Int, ix) + 1
        j0 = floor(Int, iy) + 1
        k0 = floor(Int, iz) + 1

        # Clamp aux bords
        i0 = clamp(i0, 1, nx)
        j0 = clamp(j0, 1, ny)
        k0 = clamp(k0, 1, nz)

        # Interpolation trilinéaire
        i1 = min(i0+1, nx); j1 = min(j0+1, ny); k1 = min(k0+1, nz)
        fx = clamp(ix - (i0-1), 0f0, 1f0)
        fy = clamp(iy - (j0-1), 0f0, 1f0)
        fz = clamp(iz - (k0-1), 0f0, 1f0)

        c000 = Float32(ρ[i0,j0,k0]); c100 = Float32(ρ[i1,j0,k0])
        c010 = Float32(ρ[i0,j1,k0]); c110 = Float32(ρ[i1,j1,k0])
        c001 = Float32(ρ[i0,j0,k1]); c101 = Float32(ρ[i1,j0,k1])
        c011 = Float32(ρ[i0,j1,k1]); c111 = Float32(ρ[i1,j1,k1])

        (1f0-fz)*((1f0-fy)*((1f0-fx)*c000 + fx*c100) + fy*((1f0-fx)*c010 + fx*c110)) +
              fz*((1f0-fy)*((1f0-fx)*c001 + fx*c101) + fy*((1f0-fx)*c011 + fx*c111))
    end

    density_fn
end

"""
    passive_from_sdf(m, sdf_solid, sdf_void=nothing) -> (passive_solid, passive_void)

Détermine les indices d'éléments passifs en évaluant une ou deux SDF sur les centres
des éléments du maillage `m`.

- `sdf_solid(p::Vec3) < 0` → élément forcé solide (ρ = 1)
- `sdf_void(p::Vec3)  < 0` → élément forcé vide   (ρ ≈ 0)

Permet de contraindre le domaine topopt depuis une géométrie SDF existante :
paroi externe d'un composant CEM, canaux de refroidissement à vider, etc.

# Exemple
```julia
outer_shell = p -> sdf_sphere(p, 40f0)          # force solide : sphère
cooling_ch  = p -> sdf_cylinder(p, 2f0, 60f0)   # force vide   : cylindre

passive_solid, passive_void = passive_from_sdf(m, outer_shell, cooling_ch)
result = simp_solve(pr, m, ch, f; passive_solid, passive_void)
```
"""
function passive_from_sdf(m::TopOptMesh,
                          sdf_solid,
                          sdf_void = nothing)
    ne = nelems(m)
    passive_solid = Int[]
    passive_void  = Int[]

    for e in 1:ne
        e1 = e - 1
        ix = e1 % m.nx
        iy = (e1 ÷ m.nx) % m.ny
        iz = e1 ÷ (m.nx * m.ny)
        p  = Vec3((ix + 0.5f0) * Float32(m.hx),
                  (iy + 0.5f0) * Float32(m.hy),
                  (iz + 0.5f0) * Float32(m.hz))

        if sdf_solid !== nothing && sdf_solid(p) < 0
            push!(passive_solid, e)
        elseif sdf_void !== nothing && sdf_void(p) < 0
            push!(passive_void, e)
        end
    end

    passive_solid, passive_void
end

"""
    topopt_to_sdf_fn(result::TopOptResult; threshold=0.5) -> Function

Retourne une closure `Vec3 → Float32` représentant la géométrie optimisée
en convention SDF ga-sdf (négatif = matière, positif = vide).

Contrairement à `density_to_sdf` qui retourne un tableau discret, cette closure
est continue (interpolation trilinéaire) et s'intègre directement dans les
booleans ga-sdf sans conversion intermédiaire :

```julia
struct_sdf = topopt_to_sdf_fn(result)
final_geom = p -> sdf_intersect(shell_sdf(p), struct_sdf(p))
vox = voxelize(final_geom, bbox_min, bbox_max, 1.0f0)
```

La valeur SDF est approximative (unités : fraction de la taille de maille minimale).
"""
function topopt_to_sdf_fn(result::TopOptResult; threshold::Float64 = 0.5)
    ρ  = result.ρ_grid
    m  = result.mesh
    nx, ny, nz = m.nx, m.ny, m.nz
    hx = Float32(m.hx)
    hy = Float32(m.hy)
    hz = Float32(m.hz)
    h  = min(hx, hy, hz)
    thr = Float32(threshold)

    function sdf_fn(p::Vec3)
        ix = (p[1] - hx/2f0) / hx
        iy = (p[2] - hy/2f0) / hy
        iz = (p[3] - hz/2f0) / hz

        i0 = clamp(floor(Int, ix) + 1, 1, nx)
        j0 = clamp(floor(Int, iy) + 1, 1, ny)
        k0 = clamp(floor(Int, iz) + 1, 1, nz)
        i1 = min(i0+1, nx); j1 = min(j0+1, ny); k1 = min(k0+1, nz)

        fx = clamp(ix - Float32(i0-1), 0f0, 1f0)
        fy = clamp(iy - Float32(j0-1), 0f0, 1f0)
        fz = clamp(iz - Float32(k0-1), 0f0, 1f0)

        c000 = Float32(ρ[i0,j0,k0]); c100 = Float32(ρ[i1,j0,k0])
        c010 = Float32(ρ[i0,j1,k0]); c110 = Float32(ρ[i1,j1,k0])
        c001 = Float32(ρ[i0,j0,k1]); c101 = Float32(ρ[i1,j0,k1])
        c011 = Float32(ρ[i0,j1,k1]); c111 = Float32(ρ[i1,j1,k1])

        ρ_interp =
            (1f0-fz)*((1f0-fy)*((1f0-fx)*c000 + fx*c100) + fy*((1f0-fx)*c010 + fx*c110)) +
                  fz*((1f0-fy)*((1f0-fx)*c001 + fx*c101) + fy*((1f0-fx)*c011 + fx*c111))

        # Convention SDF ga-sdf : négatif = matière (ρ > threshold)
        -(ρ_interp - thr) * h
    end

    sdf_fn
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
