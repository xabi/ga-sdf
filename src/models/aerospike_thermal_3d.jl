# ============================================================
#  aerospike_thermal_3d.jl — Temperature map of the real aerospike voxels
#
#  An enlarged sector (±30° by default) of the built SparseGrid, conduction
#  solved in 3D and read on the central 45° window (|θ| ≤ 22.5°), away from the
#  adiabatic cuts. Open voxels are labelled by flood fill (hot gas, vented bays);
#  the rest are coolant passages. Film coefficients come from the 1D march, not
#  from a flow solution.
# ============================================================

const _AERO_GAS = UInt8(1)
const _AERO_BAY = UInt8(2)

function _flood_label!(labels, g, seeds, value, open_at)
    queue = NTuple{3,Int}[]
    for s in seeds
        g[s...] >= 0 && labels[s...] == 0 && open_at(s) || continue
        labels[s...] = value
        push!(queue, s)
    end
    head = 1
    while head <= length(queue)
        I = queue[head]; head += 1
        for e in _FACE_STEPS
            J = I .+ e
            all(a -> 1 <= J[a] <= g.dims[a], 1:3) || continue
            (g[J...] < 0 || labels[J...] != 0 || !open_at(J)) && continue
            labels[J...] = value
            push!(queue, J)
        end
    end
    length(queue)
end

# Rough or smooth film of a straight LOX passage of radius `r_mm` carrying `m` kg/s,
# before the wall correction.
function _aerospike_lox_feed_htc(p, m, r_mm, T; smooth::Bool)
    D = 2e-3r_mm
    s = cryo_props(:o2, p.p_ox_cool_in_Pa, T)
    v = m / (s.ρ * π * D^2 / 4)
    Re = reynolds(s.ρ, v, D, s.μ)
    h = gnielinski(Re, s.Pr, s.k, D)
    smooth && return h
    h * norris_roughness_factor(colebrook_friction(Re, 1e-6p.roughness_um / D),
                                colebrook_friction(Re, 0.0), s.Pr)
end

# Law seen by the metal behind a tile of areal resistance R [m²·K/W], contact included.
# The hot face settles where gas film and tile carry the same flux (no radiation loss).
function _shielded_law(gas::WallLaw, R)
    h, T_gas = similar(gas.h), similar(gas.T_fluid)
    for (i, Tw) in enumerate(_WALL_T_K)
        flux(Ts) = _wall_value(gas.h, Ts) * (_wall_value(gas.T_fluid, Ts) - Ts)
        lo, hi = Float64(Tw), 5000.0
        for _ in 1:60
            Ts = 0.5(lo + hi)
            flux(Ts) > (Ts - Tw) / R ? (lo = Ts) : (hi = Ts)
        end
        Ts = 0.5(lo + hi)
        T_gas[i] = _wall_value(gas.T_fluid, Ts)
        h[i] = flux(Ts) / (T_gas[i] - Tw)
    end
    WallLaw(h, T_gas)
end

# Wall laws of the engine and the rule that assigns one to each open voxel.
# `T_col` and `T_jet` are the LOX temperatures in the lip collector and in its jets,
# `lox_loop` the jacket fed by them.
function _aerospike_wall_laws(a, labels, dx, T_col, T_jet, lox_loop; smooth::Bool,
                              plume::Float64, rim_plume::Float64, rim_tile_R::Float64=0.0)
    p = a.spec
    cooling = smooth ? a.cooling_smooth : a.cooling
    lip = _aerospike_lip_geom(a, p)
    col = _aerospike_lip_collector_geom(a, p)
    zf, z_tip, z_split = a.z_face_mm, a.z_tip_mm, _aerospike_spike_split_z(a, p)
    laws = WallLaw[]
    add(law) = (push!(laws, law); length(laws))

    # Hot gas: Bartz with the local wall temperature.
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    D_t = 2a.throat_gap_mm * 1e-3
    mach = _aerospike_spike_mach(a, p)
    area = (spike=_aerospike_subsonic_area(a, true), cowl=_aerospike_subsonic_area(a, false))
    function gas(z, spike, factor; R=0.0)
        s = _aerospike_gas_state(a, p, mach, spike ? area.spike : area.cowl, z, spike)
        b = [_bartz_film(p, D_t, c_star, s, T) for T in _WALL_T_K]
        law = WallLaw(factor .* Float64.(first.(b)), Float64.(getindex.(b, 2)))
        add(R > 0 ? _shielded_law(law, R) : law)
    end
    zg = range(z_tip, zf; length=1200)
    n_z(z) = clamp(round(Int, (z - z_tip) / (zf - z_tip) * 1199) + 1, 1, 1200)
    spike_gas = [gas(z, true, 1.0) for z in zg]
    cowl_gas = [gas(max(z, 0.0), false, z >= 0 ? 1.0 : plume) for z in zg]
    face_gas = gas(zf, false, 1.0)
    base_gas = gas(z_tip, true, 0.25)
    lip_gas = gas(0.0, false, plume)
    rim_gas = rim_plume > 0 ? gas(0.0, false, rim_plume; R=rim_tile_R) : 0

    # Coolants: film of the 1D march, corrected by the local wall temperature.
    film(fluid, P, T, h) = add(WallLaw(
        Tw -> h * jackson_hall_factor(fluid, P, T, max(Tw, T + 0.5)).factor, T))
    function channel(fluid, march)
        profile = march.profile[1:2:end]
        ids = [film(fluid, s.p_Pa, s.T_cool_K, s.h_c / s.jh_factor) for s in profile]
        [ids[argmin(abs(s.z_mm - z) for s in profile)] for z in zg]
    end
    up = channel(:ch4, cooling.fuel_up)
    down = channel(:ch4, cooling.fuel_down)
    lox = channel(:o2, lox_loop.ox)
    ox_in = lox_loop.ox.profile[1]
    swirl = lox_loop.lip_swirl
    torus = film(:o2, ox_in.p_Pa, ox_in.T_cool_K, smooth ? swirl.h_c_min_smooth : swirl.h_c_min_rough)
    # Lip feed: mean collector flow (half of a quadrant's), then feeders and jets.
    feed(m, r, T) = film(:o2, p.p_ox_cool_in_Pa, T, _aerospike_lox_feed_htc(p, m, r, T; smooth))
    m_jet = a.m_dot_ox_kg_s / p.n_cowl_downcomers
    collector = feed(0.25a.m_dot_ox_kg_s / col.n_ports, col.r_col, T_col)
    feeder = feed(m_jet, col.r_feed, T_jet)
    jet = feed(m_jet, col.r_jet, T_jet)
    # Plenums and feed passages: rounded assumptions, far from the hot walls.
    T_ox, T_fuel = a.ox_injection.T_K, a.fuel_injection.T_K
    ox_plenum = add(WallLaw(2e3, T_ox)); ox_post = add(WallLaw(1.2e4, T_ox))
    core = add(WallLaw(8e3, p.T_fuel_in_K)); fuel_plenum = add(WallLaw(2e3, T_fuel))
    annulus = add(WallLaw(1.5e4, T_fuel)); base_cavity = add(WallLaw(5e3, cooling.fuel_down.T_out_K))

    r_spike(z) = Float64(_aerospike_spike_r(a, clamp(z, z_tip, zf)))
    r_cowl(z) = Float64(_aerospike_cowl_in_r(a, clamp(z, 0.0, zf)))
    slope(f, z) = hypot(1.0, (f(z + 0.05) - f(z - 0.05)) / 0.1)
    Rs, Rc = r_spike.(zg), r_cowl.(zg)
    Ss, Sc = slope.(r_spike, zg), slope.(r_cowl, zg)
    z_fuel_top = zf + a.t_face_mm + a.h_fuel_plenum_mm
    r_ch_out, r_ch_in = a.R_ch_out_mm, a.R_ch_in_mm

    function gas_law(r, z, n)
        z > zf - 1.2dx && r_ch_in - 1 < r < r_ch_out + 1 && return face_gas
        z > zf && return 0
        z <= lip.z_bot + 0.35 && r > a.R_e_mm + 4 && return r < col.R_col_out - 0.6 ? rim_gas : 0
        r > a.R_cowl_out_mm - 0.6 && return 0
        z < z_tip + 0.35 && r < Rs[1] - 0.35 && return base_gas
        if z < 0
            r < Rs[n] + 1.2 && return spike_gas[n]
            z <= lip.z_bot + 0.35 && return lip_gas
            return cowl_gas[n]
        end
        abs(r - Rs[n]) / Ss[n] < abs(r - Rc[n]) / Sc[n] ? spike_gas[n] : cowl_gas[n]
    end
    function head_law(x, y, r, z)
        pitch = 2π / p.n_elements
        th = atan(y, x); th -= round(th / pitch) * pitch
        r_el = hypot(r * cos(th) - a.R_inj_ring_mm, r * sin(th))
        r_el < a.r_ox_mm + 0.35 && return ox_post
        if z > z_fuel_top + 1.5
            r < 60 && return core
            r > r_ch_out + 0.9 && return lox[end]
            return ox_plenum
        end
        r > r_ch_out + 0.2 && return lox[end]
        r < r_ch_in - 6 && return core
        r_el < a.r_fuel_out_mm + 0.35 && z < zf + a.t_face_mm + 3 && return annulus
        z < zf + a.t_face_mm + 0.1 && return up[end]
        fuel_plenum
    end
    function coolant_law(r, z, n)
        if r > Rc[n] && z > lip.z_bot
            z < 0.3 && hypot(r - lip.r_lip_c, z - lip.z_lip) < 2.3 && return torus
            if z < col.z_col + col.r_col + 0.6 && r > col.R_col - col.r_col - 0.6
                z > -1.0 && return collector
                return r > col.R_col - col.r_feed - 0.4 ? feeder : jet
            end
            return z < -0.9 ? jet : lox[n]
        end
        depth = (Rs[n] - r) / Ss[n]
        if z > z_split + 2.3
            reach = -10 < z < 14 ? 7.0 : p.t_hot_mm + 2_aerospike_spike_ch_r(a, p, z) + 0.8
            return depth < reach ? up[n] : core
        end
        z > z_split - 2.4 && return depth < p.t_hot_mm + 1.3 ? down[n] : core
        depth < p.t_hot_mm + 2_aerospike_lower_ch_r(a, p, z) + 0.6 && return down[n]
        z < z_tip + 25 ? base_cavity : core
    end
    function law_at(q, I)
        x, y, z = Float64.(q)
        label = labels[I...]
        label == _AERO_BAY && return 0
        r = hypot(x, y); n = n_z(z)
        label == _AERO_GAS ? gas_law(r, z, n) :
            z > zf + 0.2 ? head_law(x, y, r, z) : coolant_law(r, z, n)
    end
    # Wall families, to report hot spots by part.
    part = fill(:coolant, length(laws))
    for (z, s, c) in zip(zg, spike_gas, cowl_gas)
        part[s] = z > z_split ? :spike_upper : :spike_lower
        part[c] = z > 1.5 ? :cowl : :lip
    end
    part[lip_gas] = :lip; rim_gas > 0 && (part[rim_gas] = :lip_rim)
    part[face_gas] = :injector_face; part[base_gas] = :base
    (; laws, law_at, part, rim_gas, collector, jet_ids=(feeder, jet), torus, lox_ids=unique(lox))
end

"""
    aerospike_temperature_map(model; smooth=false, plume=0.25, rim_plume=0,
                              rim_tile=nothing, limit_K=900, k_W_mK=320,
                              couple_lox=true, sector_half_deg=30.0, verbose=true)

Metal temperature of the built aerospike `model.solid`, by 3D conduction on the
voxels of an enlarged sector (`±sector_half_deg`, default `±30°`, adiabatic cuts)
centred on `y = 0`, while hot spots (`parts`), areas over `limit_K`, tile
temperatures and `×8` scaled LOX heat loads are read strictly on the central 45°
window (`|θ| ≤ 22.5°`).

Solving wider than 45° is required because the helical channels (64 upper, 48 lower,
64 cowl) and tangential lip jets (24) break mirror symmetry: an adiabatic cut placed
directly at `±22.5°` blocks real azimuthal heat flow and creates an artificial wall
peak on the cut. The central 45° window is the common angular period of the 64/48/24
patterns (6 lower channels, 8 upper/cowl channels, 3 lip jets) and stays away from
the cuts. Solver convergence (`energy_error`, `balance_K`, `heat_in_W`, `heat_out_W`)
is judged on the full solved sector (`±sector_half_deg`), while `read_heat_in_W`,
`read_heat_out_W` and `read_energy_error` report the heat balance of the 45° read
window (small non-zero net azimuthal conduction across `±22.5°`).

`smooth=true` uses the smooth-channel films instead of the rough LPBF ones; `plume`
is the unmeasured fraction of the throat heat flux reaching the lip below `z = 0`,
and `rim_plume` the fraction reaching the flat rim of the lip collector, outside the
jet (`r > R_e + 4 mm`, adiabatic by default). `rim_tile=(; t_mm, k_W_mK, R_contact)`
puts an insulating tile (areal contact resistance in m²·K/W) on that rim: it is a
resistance in the wall law, not voxels, without side heating nor radiation loss.
The result then has `tile=(; T_hot_max_K, T_back_max_K, heat_W)`, the heat being
that of the whole rim (`×8` from the 45° read window).

Returns the `solve_solid_conduction` result with `parts` (peak temperature,
position and area over `limit_K` for each wall family inside `|θ| ≤ 22.5°`),
`T_max_K`, `over_mm2` (45° read window), `passes`, `sector_half_deg`,
`read_heat_in_W`, `read_heat_out_W`, `read_energy_error`, and `lox`: the 3D heat
taken by the LOX on its way (collector, feeders and jets, torus, jacket, `×8` from
the 45° read window), its torus temperature and jacket exit state, next to the exit
state of the 1D sizing, which assumes `spec.Q_ox_feed_W + spec.Q_ox_torus_W`.
`lox.trim_flow_ratio` is the share of the nominal LOX flow that the built exit trims
pass in that state; `passes` also requires it to reach 98 %.

With `couple_lox=true` the LOX temperature follows that heat. If the jacket can no
longer deliver the nominal flow (`lox.status !== :ok`), the iteration stops:
`converged` and `passes` are false and the temperatures are those of the last
feasible pass. `couple_lox=false` keeps the LOX temperatures of the 1D sizing.

Geometry in the solved `±30°` sector: the 2 LOX ports on `±Y` (`±90°`) remain far
outside (`> 50°` clear), the 18 injectors (`0°, ±20°`) and 6 vented bays are
symmetric across `±30°`, 1 of the 6 spokes sits at `0°`, and 2 of the 6 CH₄ return
risers lie on the `±30°` cut planes (outside the 45° read window, deep inside the
core ribs and assigned the `core` law). The map is only as good as its film
coefficients: it locates hot spots, it does not demonstrate a margin.
"""
function aerospike_temperature_map(model; smooth::Bool=false, plume::Real=0.25,
                                   rim_plume::Real=0.0, rim_tile=nothing,
                                   limit_K::Real=900.0, k_W_mK::Real=320.0,
                                   couple_lox::Bool=true,
                                   sector_half_deg::Real=30.0,
                                   verbose::Bool=true, kwargs...)
    plume > 0 || throw(ArgumentError("expected a positive plume fraction"))
    rim_plume >= 0 || throw(ArgumentError("expected a non-negative rim_plume"))
    rim_tile === nothing || rim_plume > 0 || throw(ArgumentError("a rim_tile needs rim_plume > 0"))
    22.5 <= sector_half_deg <= 45.0 ||
        throw(ArgumentError("expected sector_half_deg in [22.5, 45.0]"))
    tile_R = rim_tile === nothing ? 0.0 : 1e-3rim_tile.t_mm / rim_tile.k_W_mK + rim_tile.R_contact
    rim_tile === nothing || (isfinite(tile_R) && tile_R > 0) ||
        throw(ArgumentError("expected a positive tile resistance"))
    a = model.sizing
    g = model.solid
    p = a.spec
    zf, zt, z_tip = a.z_face_mm, a.z_top_mm, a.z_tip_mm
    half_read  = tand(22.5)
    half_solve = tand(Float64(sector_half_deg))
    in_read(q)   = q[1] >= 0 && abs(q[2]) <= q[1] * half_read + 0.01
    in_sector(q) = q[1] >= 0 && abs(q[2]) <= q[1] * half_solve + 0.01
    region(q) = in_sector(q) && q[3] < zt
    y_max = half_solve * last(g.xs) + voxel_size(g)
    ranges = (searchsortedfirst(g.xs, 0f0):g.dims[1],
              searchsortedfirst(g.ys, -y_max):searchsortedlast(g.ys, y_max), 1:g.dims[3])

    at_xy(x, y, z) = (argmin(abs.(g.xs .- x)), argmin(abs.(g.ys .- y)), argmin(abs.(g.zs .- z)))
    at(x, z) = at_xy(x, 0.0, z)
    labels = SparseField{UInt8}(g)
    # Stop the gas at the injector ports (chamber radii only) and at the top flange.
    function gas_open(I)
        q = _voxel_point(g, I)
        port = zf <= q[3] <= zf + 2.2 && hypot(q[1], q[2]) < a.R_ch_out_mm + 2
        !port && q[3] < zt - 0.7 && in_sector(q)
    end
    n_gas = _flood_label!(labels, g, [at(0.5 * (a.R_ch_in_mm + a.R_ch_out_mm), zf - 12), at(100, -60),
                                      (g.dims[1] - 1, at(0, 0)[2], at(0, 60)[3])], _AERO_GAS, gas_open)
    r_bay = min(0.5 * (a.r_core_supply_mm + a.R_ch_in_mm - 0.3 - p.t_hot_mm - 2p.r_ch_base_mm), 32.0)
    bay_seeds = [at(r_bay, zf - 15), at(18, max(z_tip + 40, -45.0))]
    if sector_half_deg > 29.5
        # Past ±30° the solved sector crosses the 6 radial ribs into the adjacent vented bays:
        # seed those pockets away from the risers (r ≈ 58-64 mm) so they stay adiabatic.
        r_bay_out = min(a.R_ch_in_mm - p.t_hot_mm - 2p.r_ch_base_mm - 6.8, 64.0)
        for sgn in (-1.0, 1.0)
            θs = deg2rad(sgn * (Float64(sector_half_deg) - 0.25))
            for (rb, zb) in ((r_bay_out, zf - 15.0), (min(r_bay_out, 58.0), 50.0))
                rb > r_bay && push!(bay_seeds, at_xy(rb * cos(θs), rb * sin(θs), zb))
            end
        end
    end
    n_bay = _flood_label!(labels, g, bay_seeds, _AERO_BAY,
                          I -> g.zs[I[3]] < zt - 0.7 && in_sector(_voxel_point(g, I)))
    n_gas > 0 && n_bay > 0 || error("hot gas or bay seed is not in an open voxel")

    read_face(face) = in_read(_voxel_point(g, face.solid))

    # The LOX warms up in the collector and its jets before it cools the lip: iterate.
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    sized = smooth ? a.cooling_smooth : a.cooling
    T_col = T_jet = T_torus = sized.T_ox_torus_K
    T_jacket = sized.T_ox_jacket_K
    scale = 1.0
    h_in = cryo_props(:o2, p.p_ox_cool_in_Pa, p.T_ox_in_K).h
    T_after(q_W) = cryo_temperature(:o2, p.p_ox_cool_in_Pa, h_in + q_W / a.m_dot_ox_kg_s)
    Q = (; collector=0.0, jets=0.0, torus=0.0, jacket=0.0)
    local result, part, rim_gas, lox_loop, lox_status
    start = nothing; coupled = false; n_loops = 0; p_out = Inf
    while !coupled && n_loops < 25
        n_loops += 1
        lox_loop = _aerospike_lox_loop(a, p, c_star; T_torus_K=T_torus, T_jacket_K=T_jacket,
                                       heat_scale=scale, allow_gas=true, rough_htc=!smooth)
        lox_status = lox_loop.ox.status
        # The jacket must still feed the injector: below p_c the flow cannot exist.
        lox_status === :ok && lox_loop.ox.p_out_Pa <= p.p_c_Pa + a.dp_ox_Pa && (lox_status = :pressure_lost)
        if lox_status !== :ok
            n_loops == 1 && error("the LOX jacket cannot feed the injector even with the lip heat of the sizing ($lox_status)")
            break
        end
        w = _aerospike_wall_laws(a, labels, voxel_size(g), T_col, T_jet, lox_loop; smooth,
                                 plume=Float64(plume), rim_plume=Float64(rim_plume), rim_tile_R=tile_R)
        rim_gas = w.rim_gas
        part = w.part
        result = solve_solid_conduction(g, w.laws, w.law_at; k_W_mK, region, ranges, verbose, start, kwargs...)
        start = result
        heat = zeros(length(w.laws))
        for face in result.walls
            read_face(face) || continue
            heat[face.law] -= 8face.heat_W          # 45° read window → engine
        end
        Q = (; collector=heat[w.collector], jets=sum(i -> heat[i], w.jet_ids),
             torus=heat[w.torus], jacket=sum(heat[w.lox_ids]))
        couple_lox || (coupled = true; break)
        T_torus_new = T_after(Q.collector + Q.jets)
        h_jacket = h_in + (Q.collector + Q.jets + Q.torus) / a.m_dot_ox_kg_s
        T_jacket_new = cryo_temperature(:o2, lox_loop.p_jacket_in_Pa, h_jacket)
        scale_new = scale * Q.jacket / (lox_loop.ox.Q_channel_W * p.n_cowl_channels)
        verbose && @printf("  LOX : %.0f kW collecteur et jets, %.0f kW tore, %.0f kW canaux ; tore %.1f K, sortie %.1f K, %.2f MPa\n",
                           1e-3(Q.collector + Q.jets), 1e-3Q.torus, 1e-3Q.jacket, T_torus_new,
                           lox_loop.ox.T_out_K, 1e-6lox_loop.ox.p_out_Pa)
        coupled = abs(T_jacket_new - T_jacket) < 0.5 && abs(scale_new - scale) < 0.005 &&
                  abs(lox_loop.ox.p_out_Pa - p_out) < 2e4
        p_out = lox_loop.ox.p_out_Pa
        # Under-relax: near 154 K the film and the density change fast.
        T_col = 0.5 * (T_col + T_after(0.5Q.collector))
        T_jet = 0.5 * (T_jet + T_after(Q.collector + 0.5Q.jets))
        T_torus = 0.5 * (T_torus + T_torus_new)
        T_jacket = 0.5 * (T_jacket + T_jacket_new)
        scale = 0.5 * (scale + scale_new)
    end
    parts = Dict{Symbol,Any}()
    for name in (:spike_upper, :spike_lower, :cowl, :lip, :injector_face, :base)
        hot = conduction_hotspots(result, g; limit_K, count=1,
                                  select=w -> part[w.law] === name && read_face(w))
        parts[name] = (; T_K=hot.T_max_K, hot.spots[1].point, hot.over_mm2)
    end
    T_max = maximum(q -> q.T_K, values(parts))
    over = sum(q -> q.over_mm2, values(parts))
    read_heat_in = 0.0; read_heat_out = 0.0
    for face in result.walls
        read_face(face) || continue
        face.heat_W >= 0 ? (read_heat_in += face.heat_W) : (read_heat_out -= face.heat_W)
    end
    read_energy_error = abs(read_heat_in - read_heat_out) / max(read_heat_in, read_heat_out, 1.0)
    if verbose
        a.spec.hot_gas_factor == 1.0 || println(_hot_gas_note(a.spec))
        for (name, q) in sort!(collect(parts); by=x -> -x[2].T_K)
            @printf("  %-14s %6.0f K  r=%.1f z=%.1f mm  %.1f mm² > %.0f K\n", name, q.T_K,
                    hypot(q.point[1], q.point[2]), q.point[3], q.over_mm2, limit_K)
        end
    end
    converged = result.converged && coupled
    rim = [q for q in result.walls if rim_gas > 0 && q.law == rim_gas && read_face(q)]
    # The projected wall area may vanish on a stair face: ignore those.
    tile = rim_tile === nothing ? nothing :
        (; T_hot_max_K=maximum(q.T_K + 1e6q.heat_W / q.area_mm2 * tile_R for q in rim if q.area_mm2 > 0),
           T_back_max_K=maximum(q.T_K for q in rim), heat_W=8sum(q.heat_W for q in rim))
    # Can the exit trims sized for the 1D jacket still pass the nominal LOX flow?
    ox = lox_loop.ox
    trim_flow_ratio = if ox.p_out_Pa > p.p_c_Pa + a.dp_ox_Pa && isfinite(ox.T_out_K)
        jet = cryo_orifice_flow(:o2, cryo_props(:o2, ox.p_out_Pa, ox.T_out_K).h, ox.p_out_Pa, p.p_c_Pa + a.dp_ox_Pa)
        p.n_cowl_channels * p.Cd_trim * π * (1e-3a.r_ox_trim_mm)^2 * jet.G / a.m_dot_ox_kg_s
    else
        0.0
    end
    verbose && @printf("  LOX : %.2f MPa et %.0f K en sortie, orifices : %.0f %% du débit nominal\n",
                       1e-6ox.p_out_Pa, ox.T_out_K, 100trim_flow_ratio)
    verbose && lox_status !== :ok &&
        println("  Circuit LOX : débit nominal impossible ($lox_status), carte indicative seulement")
    (; result..., converged, parts, tile, T_max_K=T_max, over_mm2=over,
       sector_half_deg=Float64(sector_half_deg),
       read_heat_in_W=read_heat_in, read_heat_out_W=read_heat_out, read_energy_error,
       passes=converged && T_max < limit_K && trim_flow_ratio > 0.98,
       lox=(; status=lox_status, coupled=couple_lox, Q_W=Q, trim_flow_ratio, T_torus_K=T_torus, T_out_K=lox_loop.ox.T_out_K, p_out_Pa=lox_loop.ox.p_out_Pa,
            sizing_T_out_K=(smooth ? a.cooling_smooth : a.cooling).ox.T_out_K,
            sizing_p_out_Pa=(smooth ? a.cooling_smooth : a.cooling).ox.p_out_Pa))
end

"""
    export_aerospike_temperature(map, model, filename)

Write the metal temperature of an `aerospike_temperature_map` on the surface of
the central 45° read window (`|θ| ≤ 22.5°`) as VTK point data (`T_K`). Because
the solver runs on a wider sector (`±sector_half_deg`, default `±30°`), the
`±22.5°` cuts lie inside the solved metal and carry true solved temperatures
without cut artefacts (retreating by two voxels only where the solved boundary
approaches `±22.5°`, near the axis or when `sector_half_deg == 22.5`).
"""
function export_aerospike_temperature(map, model, filename::String)
    g = model.solid
    dx = voxel_size(g)
    s_read, c_read = sincosd(22.5)
    s_sol,  c_sol  = sincosd(get(map, :sector_half_deg, 22.5))
    z_cut = model.sizing.z_top_mm - 2dx
    cut = SparseGrid(g.dims, g.xs, g.ys, g.zs; bg_value=dx, block_size=g.block_size)
    B = g.block_size
    for key in keys(map.T.blocks)
        lo = key .* B
        for I in CartesianIndices(min.(g.dims .- lo, B))
            J = lo .+ Tuple(I)
            x, y, z = _voxel_point(g, J)
            wedge_read  = abs(y) * c_read - x * s_read
            wedge_solve = abs(y) * c_sol  - x * s_sol + 2dx
            wedge = max(max(wedge_read, wedge_solve), z - z_cut)
            cut[J...] = clamp(max(g[J...], Float32(wedge)), -dx, dx)
        end
    end
    verts, tris = extract_mesh(cut)
    _write_vtk(verts, tris, filename; fields=(T_K=WallTemperature(map),))
    (n_verts=length(verts), n_tris=length(tris))
end
