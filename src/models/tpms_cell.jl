# Area inside an open slab. Marching Cubes adds no caps at the cell boundaries.
function _cell_area_mm2(field, xs, ys, zs, level)
    verts, tris = extract_mesh(field, xs, ys, zs; iso=level)
    area = 0.0
    for (i, j, k) in tris
        ab = Vec3(verts[j] - verts[i])
        ac = Vec3(verts[k] - verts[i])
        area += 0.5 * norm(cross(ab, ac))
    end
    area
end

"""
    measure_tpms_cell(sizing::CompactHXSizing; samples_per_axis=128)
    measure_tpms_cell(tpms::Symbol; L_cell_mm, wall_t_mm, samples_per_axis=128)

Measure one periodic cell of the compact HX core, excluding seals, ports and shell.
Use `:schwartz_d` or `:gyroid`. Volume fractions are midpoint counts on an N³ grid.
`porosity_hot` and `porosity_cold` each refer to the full cell volume.

Marching Cubes measures three separate level sets. Compare `a_mid_m2_m3` (the
zero level, counted once) to the sizing estimate `a_surf_m2_m3`. The two wetted
areas `a_hot_m2_m3` and `a_cold_m2_m3` include wall thickness. All three are
normalized by total cell volume. No sizing parameters are changed.
"""
measure_tpms_cell(s::CompactHXSizing; samples_per_axis::Int=128) =
    measure_tpms_cell(s.spec.tpms; L_cell_mm=s.L_cell_mm, wall_t_mm=s.spec.wall_t_mm,
                      samples_per_axis)

function measure_tpms_cell(tpms::Symbol; L_cell_mm::Real, wall_t_mm::Real,
                           samples_per_axis::Int=128)
    tpms in (:schwartz_d, :gyroid) || throw(ArgumentError("unknown TPMS: $tpms"))
    isfinite(L_cell_mm) && L_cell_mm > 0 || throw(ArgumentError("expected finite L_cell_mm > 0"))
    isfinite(wall_t_mm) && wall_t_mm > 0 || throw(ArgumentError("expected finite wall_t_mm > 0"))
    n = samples_per_axis
    n >= 4 || throw(ArgumentError("samples_per_axis must be at least 4"))
    (; k, tau, is_sd) = _tpms_cell_parameters(tpms, L_cell_mm, wall_t_mm)

    # One period starting at a voxel center. Repeat the first values on the
    # far faces for interpolation, keeping the mesh coordinates unwrapped.
    L = Float64(L_cell_mm)
    axis = Float32[L * ((i + 0.5) / n - 0.5) for i in 0:n]
    samples = copy(axis)
    samples[end] = samples[1]
    hot = cold = 0
    mid_area = hot_area = cold_area = 0.0
    # Adjacent slabs share one plane of samples, never a cube or a volume count.
    for z0 in 1:16:n
        zs = z0:min(z0 + 16, n + 1)
        field = [_tpms_scalar(Vec3(x, y, z), k, is_sd)
                 for x in samples, y in samples, z in view(samples, zs)]
        for psi in view(field, 1:n, 1:n, 1:length(zs)-1)
            hot  += psi >= tau
            cold += psi <= -tau
        end
        zaxis = view(axis, zs)
        mid_area  += _cell_area_mm2(field, axis, axis, zaxis, 0f0)
        hot_area  += _cell_area_mm2(field, axis, axis, zaxis, tau)
        cold_area += _cell_area_mm2(field, axis, axis, zaxis, -tau)
    end

    scale = 1e3 / L^3  # mm²/mm³ → m²/m³
    (; samples_per_axis=n, porosity_hot=hot/n^3, porosity_cold=cold/n^3,
       porosity_total=(hot + cold)/n^3, solid_fraction=1 - (hot + cold)/n^3,
       a_mid_m2_m3=mid_area * scale, a_hot_m2_m3=hot_area * scale,
       a_cold_m2_m3=cold_area * scale)
end

"""
    tpms_cell_mask(tpms; L_cell_mm, wall_t_mm, n, side=:cold) → BitArray{3}

Voxel mask (`n³`, cell centres) of one labyrinth of a periodic TPMS cell:
`side=:hot` selects `ψ ≥ τ`, `side=:cold` selects `ψ ≤ -τ`. The wall is always
excluded, even on grids coarser than the sheet. Used as the fluid domain of the
periodic LBM (`lbm_mean_flow`).
"""
function tpms_cell_mask(tpms::Symbol; L_cell_mm::Real, wall_t_mm::Real, n::Int, side::Symbol=:cold)
    tpms in (:schwartz_d, :gyroid) || throw(ArgumentError("unknown TPMS: $tpms"))
    side in (:hot, :cold) || throw(ArgumentError("side must be :hot or :cold (got :$side)"))
    n >= 8 && L_cell_mm > 0 && wall_t_mm > 0 || throw(ArgumentError("invalid cell geometry"))
    (; k, tau, is_sd) = _tpms_cell_parameters(tpms, L_cell_mm, wall_t_mm)
    axis = Float32[L_cell_mm * ((i + 0.5) / n - 0.5) for i in 0:n-1]
    sgn = side === :hot ? 1f0 : -1f0
    BitArray(sgn * _tpms_scalar(Vec3(x, y, z), k, is_sd) >= tau for x in axis, y in axis, z in axis)
end
