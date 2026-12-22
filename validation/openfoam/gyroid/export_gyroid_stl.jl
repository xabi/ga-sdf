#!/usr/bin/env julia
# Export the periodic 8 mm / 1.2 mm gyroid cold-labyrinth wall STL (in meters)
# directly from GaSdf for OpenFOAM snappyHexMesh.
#
# Usage:
#   julia --project=. validation/openfoam/gyroid/export_gyroid_stl.jl [out_stl]

using GaSdf, LinearAlgebra, Printf

const OUT_STL   = length(ARGS) >= 1 ? ARGS[1] : "output/openfoam/gyroid/mesh/constant/triSurface/gyroidWall.stl"
const L_CELL_MM = 8.0f0
const WALL_T_MM = 1.2f0
const PAD_MM    = 1.0f0   # Extend 1 mm past [-4, +4] mm so snappyHexMesh slices clean periodic faces
const N_GRID    = 100     # 0.10 mm resolution over [-5, +5] mm

(; k, tau, is_sd) = GaSdf._tpms_cell_parameters(:gyroid, L_CELL_MM, WALL_T_MM)

lo = -0.5f0 * L_CELL_MM - PAD_MM
hi =  0.5f0 * L_CELL_MM + PAD_MM
axis = Float32.(collect(range(lo, hi; length=N_GRID + 1)))

# Evaluate cold-labyrinth surface: psi + tau = 0 (fluid region is psi <= -tau)
field = Array{Float32, 3}(undef, N_GRID + 1, N_GRID + 1, N_GRID + 1)
Threads.@threads for iz in eachindex(axis)
    z = axis[iz]
    for iy in eachindex(axis)
        y = axis[iy]
        for ix in eachindex(axis)
            field[ix, iy, iz] = GaSdf._tpms_scalar(Vec3(axis[ix], y, z), k, is_sd) + tau
        end
    end
end

# Extract mesh directly in meters (1e-3 * mm)
axis_m = axis .* 1f-3
verts, tris = extract_mesh(field, axis_m, axis_m, axis_m; iso=0f0)

mkpath(dirname(OUT_STL))
open(OUT_STL, "w") do io
    hdr = Vector{UInt8}(undef, 80)
    fill!(hdr, 0x20)
    msg = codeunits("GaSdf gyroidWall (meters)")
    hdr[1:length(msg)] .= msg
    write(io, hdr)
    write(io, UInt32(length(tris)))
    for (i1, i2, i3) in tris
        v1, v2, v3 = verts[i1], verts[i2], verts[i3]
        n = cross(v2 - v1, v3 - v1)
        nl = norm(n)
        n = nl > 1f-12 ? n / nl : Vec3(0f0, 0f0, 1f0)
        write(io, n[1], n[2], n[3],
                  v1[1], v1[2], v1[3],
                  v2[1], v2[2], v2[3],
                  v3[1], v3[2], v3[3],
                  UInt16(0))
    end
end

@printf("Exported %s (%d triangles, bbox [%.4f, %.4f] m, tau=%.4f)\n",
        OUT_STL, length(tris), lo * 1e-3, hi * 1e-3, tau)
