include("flow.jl")
using Printf

const H_FACTOR = 0.7

# Length has no influence on per-cell transport at fixed pitch and radius.
# Find the first 0.1 mm tick meeting both active length and thermal duty.
function shortest(cell, pitch, radius)
    2radius >= 2.5pitch || return nothing
    c = GaSdf._with_transport(cell, 1.0, 1.0, H_FACTOR, H_FACTOR)
    evaluate(i) = GaSdf._eval_hx_candidate(SPEC, pitch, radius, i/10, c)
    lo, hi = 0, 1000
    s = evaluate(hi)
    isnothing(s) && return nothing  # 100 mm admits the seals for all pitches 8–20
    while s.Q_W < SPEC.Q_target_W
        lo, hi = hi, 2hi
        s = evaluate(hi)
    end
    while hi - lo > 1
        mid = (hi + lo) ÷ 2
        trial = evaluate(mid)
        if isnothing(trial) || trial.Q_W < SPEC.Q_target_W
            lo = mid
        else
            hi, s = mid, trial
        end
    end
    s
end

function candidates()
    designs = CompactHXSizing[]
    for pitch in SPEC.cell_min_mm:0.25:SPEC.cell_max_mm
        cell = geometry(pitch)
        for radius in SPEC.R_min_mm:0.25:SPEC.R_max_mm
            s = shortest(cell, pitch, radius)
            isnothing(s) || push!(designs, s)
        end
    end
    sort!(designs; by=s -> s.core_vol_cm3)
end

# Replay only settled simulations. Missing points must never silently pass
# or cause us to skip a potentially smaller design.
function read_flows(path)
    flows = Dict{Tuple{Float64,Float64,Symbol},NTuple{2,Float64}}()
    open(path) do io
        readline(io) == "pitch_mm,radius_mm,side,Re,dp_cell_lbm_Pa,drift,mach,flow_error,mass_error,settled" ||
            error("unexpected flow columns")
        for line in eachline(io)
            p, r, name, re, dp, drift, mach, err, mass, ok = split(line, ',')
            pitch, radius = parse(Float64,p), parse(Float64,r)
            name in ("hot", "cold") || error("unknown circuit")
            key = (pitch, radius, Symbol(name))
            haskey(flows, key) && error("duplicate measurement for $key")
            pressure = parse(Float64,dp)
            parse(Bool,ok) && isfinite(pressure) && pressure > 0 &&
                0 <= parse(Float64,drift) < 0.05 && 0 <= parse(Float64,mach) < 0.1 &&
                abs(parse(Float64,err)) < 0.005 && abs(parse(Float64,mass)) < 1e-9 ||
                error("unsettled flow for $key")
            flows[key] = (parse(Float64,re), pressure)
        end
    end
    flows
end

function losses(s, side, flows)
    hot = side === :hot
    path = hot ? s.L_core_mm : s.L_active_mm + s.R_core_mm/2
    water = hot ? SPEC.fluid_hot : SPEC.fluid_cold
    v = hot ? s.v_hot_m_s : s.v_cold_m_s
    key = (s.L_cell_mm, s.R_core_mm, side)
    re, dp = get(flows, key) do
        error("missing simulation for $key")
    end
    re ≈ (hot ? s.Re_hot : s.Re_cold) || error("wrong Reynolds number for $key")
    core = dp * path / s.L_cell_mm
    header = 1.25 * water.ρ * v^2
    (; core, header, total=core+header)
end

function verify(s, flows)
    hot = losses(s, :hot, flows)
    hot.total > SPEC.dp_max_hot_Pa && return (; s, hot, cold=nothing, status=:hot_limit)
    cold = losses(s, :cold, flows)
    cold.total > SPEC.dp_max_cold_Pa && return (; s, hot, cold, status=:cold_limit)

    # Replace the provisional 1D core losses before building the part.
    kh = hot.core / (s.dp_hot_Pa - hot.header)
    kc = cold.core / (s.dp_cold_Pa - cold.header)
    cell = GaSdf._with_transport(geometry(s.L_cell_mm), kh, kc, H_FACTOR, H_FACTOR)
    checked = GaSdf._eval_hx_candidate(SPEC, s.L_cell_mm, s.R_core_mm, s.L_core_mm, cell)
    @assert checked.feasible && checked.dp_hot_Pa ≈ hot.total && checked.dp_cold_Pa ≈ cold.total
    for resolution in (0.6, 0.4)
        model = build_compact_hx(checked; resolution, verbose=false)
        v = verify_hx_separation(model; verbose=false)
        v.hot_connected && v.cold_connected && v.leak_free ||
            error("topology failed at $(s.core_vol_cm3) cm³, check longer lengths before continuing")
    end
    (; s=checked, hot, cold, status=:pass)
end

function search(designs, flows)
    results = NamedTuple[]
    for s in designs
        row = verify(s, flows)
        push!(results, row)
        row.status === :pass && return results
    end
    error("no feasible design")
end

# Stress the core pressure only. Keep the 1.25ρv² header allowance fixed.
function sensitivity(row; h_factor=H_FACTOR, dp_factor=1.0)
    (; s, hot, cold) = row
    cell = GaSdf._HXCell(s.porosity_fluid, s.a_surf_m2_m3, 4e3*s.porosity_fluid/s.Dh_mm)
    scale = h_factor / H_FACTOR
    U = GaSdf._hx_overall_U(SPEC, cell, s.h_hot_W_m2K * scale, s.h_cold_W_m2K * scale)
    duty = GaSdf._hx_thermal_duty(SPEC, U, s.A_heat_m2)
    dh = hot.header + dp_factor * hot.core
    dc = cold.header + dp_factor * cold.core
    pass = duty.Q_W >= SPEC.Q_target_W && dh <= SPEC.dp_max_hot_Pa && dc <= SPEC.dp_max_cold_Pa
    (; h_factor, dp_factor, duty.Q_W, dp_hot_Pa=dh, dp_cold_Pa=dc, pass)
end

function report(rows)
    println("pitch_mm,R_mm,L_mm,V_cm3,Q_W,hot_core_Pa,hot_Pa,cold_core_Pa,cold_Pa,status")
    for (; s, hot, cold, status) in rows
        @printf("%.2f,%.2f,%.1f,%.3f,%.2f,%.2f,%.2f,", s.L_cell_mm, s.R_core_mm,
                s.L_core_mm, s.core_vol_cm3, s.Q_W, hot.core, hot.total)
        if isnothing(cold)
            println(",,", status)
        else
            @printf("%.2f,%.2f,%s\n", cold.core, cold.total, status)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    flows = read_flows(isempty(ARGS) ? joinpath(@__DIR__, "flows.csv") : only(ARGS))
    designs = candidates()
    println(length(designs), " pitch/radius pairs")
    rows = search(designs, flows)
    alternatives = [verify(s, flows) for s in designs if
                    s.L_cell_mm == 8.0 && s.R_core_mm in (15.5, 16.0, 17.0)]
    report(vcat(rows, alternatives))
    best = last(rows)
    println(best.s)
    for row in [best; alternatives]
        println("R = ", row.s.R_core_mm, " mm")
        for (h, dp) in ((0.6,1.0), (0.7,1.0), (0.8,1.0), (1.0,1.0), (0.7,1.1), (0.7,1.2))
            println(sensitivity(row; h_factor=h, dp_factor=dp))
        end
    end
end
