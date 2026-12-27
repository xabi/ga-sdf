module TPMSFields
using GaSdf, Printf

# One low-flow water passage. Coordinates are voxel centres in mm.
const PITCH = 8.0
const WALL = 1.2
const FLOW = 6e-8  # m³/s per cell
const FACES = (CartesianIndex(1,0,0), CartesianIndex(0,1,0), CartesianIndex(0,0,1),
               CartesianIndex(-1,0,0), CartesianIndex(0,-1,0), CartesianIndex(0,0,-1))

wrap(I, n) = CartesianIndex(mod1.(Tuple(I), n))
point(g, I) = Vec3(g.xs[I[1]], g.ys[I[2]], g.zs[I[3]])
wall_T(g, I) = 293.15 + 1e-3 * g.zs[I[3]]  # 1 K/m, as in periodic_heat

function gyroid(n)
    axis = Float32[PITCH*((i+0.5)/n-0.5) for i in 0:n-1]
    g = SparseGrid((n,n,n), axis, axis, axis)
    (; k, g_base, tau, is_sd) = GaSdf._tpms_cell_parameters(:gyroid, PITCH, WALL)
    for I in CartesianIndices(axes(g))
        ψ = GaSdf._tpms_scalar(point(g,I), k, is_sd)
        g[Tuple(I)...] = (abs(ψ) - tau)/g_base
    end
    g
end

# Rebuild the masks from the actual voxel signs. The original hot passage
# must remain entirely open. Check all 26 neighbours across periodic seams.
function passages(g, hot)
    n = size(g,1)
    cold = falses(size(g))
    for I in CartesianIndices(hot)
        open = g[Tuple(I)...] >= 0
        hot[I] && !open && error("hot passage changed")
        cold[I] = open && !hot[I]
    end
    for I in findall(cold), d in CartesianIndices((-1:1,-1:1,-1:1))
        hot[wrap(I+d, n)] && error("cross-leak between passages")
    end
    # Flood fill with unwrapped axial coordinate, including periodic seams.
    # lbm_flow checks the same connectivity and winding for the cold side.
    GaSdf._lbm_check_path(GaSdf._lbm_links(hot, findall(hot)))
    cold
end

function simulate(g, hot)
    n = size(g,1)
    mask = passages(g, hot)
    dx_m = PITCH * 1e-3/n
    water = fluid(:water_20C)
    flow = lbm_flow(mask; dx_m, water, target_flow_m3_s=FLOW, trt_tau=0.54)
    flow.converged || error("LBM did not converge: $(flow.residual)")
    # Recount exposed voxel faces after changing the solid. Use the same
    # stair-step area convention in both runs and compare h*A, not h alone.
    faces = [count(d -> !mask[wrap(I+d,n)], FACES) for I in flow.sites]
    wet_area_m2 = sum(faces)*dx_m^2
    Dh_m = 4length(flow.sites)*dx_m^3/wet_area_m2
    heat = periodic_heat(mask, flow; water, wet_area_m2, Dh_m)
    heat.converged || error("energy balance failed: $(heat.energy_error)")

    T = ScalarField(g)
    velocity = VectorField(g)
    for (j,I) in enumerate(flow.sites)
        T[I] = wall_T(g,I) - heat.deficit_K[j]
        velocity[I] = flow.velocity_m_s[j]
    end
    # Remove the imposed axial ramp before comparing near-wall temperatures.
    target = argmax(I -> wall_T(g,I) - T[I],
                    (I for (j,I) in enumerate(flow.sites) if faces[j] > 0))
    (; grid=g, mask, T, velocity, target, flow, heat, wet_area_m2,
       conductance_W_K=heat.h_W_m2K * wet_area_m2)
end

function thicken(result)
    g = copy(result.grid)
    center = point(g, result.target)
    for I in findall(result.mask)
        delta = abs.(point(g,I) - center)
        r2 = sum(abs2, min.(delta, PITCH .- delta))
        r2 < 1.5^2 || continue
        # A compact 0.35 mm offset into the cold side, never remove material.
        g[Tuple(I)...] -= 0.35 * (1 - r2/1.5^2)^2
    end
    g
end

function run_demo()
    n = 32
    hot = tpms_cell_mask(:gyroid; L_cell_mm=PITCH, wall_t_mm=WALL, n, side=:hot)
    before = simulate(gyroid(n), hot)
    after = simulate(thicken(before), hot)
    count(after.mask) < count(before.mask) || error("no resolved geometry change")
    (; before, after, hot)
end

if abspath(PROGRAM_FILE) == @__FILE__
    (; before, after) = run_demo()
    println("Point froid proche de la paroi (mm) : ", point(before.grid, before.target))
    for (name, r) in (("Avant", before), ("Après", after))
        T = field_stats(r.T; mask=r.mask)
        @printf("%s : %d voxels froids, T moyenne %.6f K, Δp %.7f Pa, hA %.7f W/K\n",
                name, T.count, T.mean, r.flow.dp_Pa, r.conductance_W_K)
    end
end
end
