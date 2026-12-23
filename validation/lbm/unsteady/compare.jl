include("case.jl")

function recorded_flow(side, n; path=joinpath(grid_dir(n),"$(side)_flow.jls"))
    op = operating_point(side,n)
    flow = deserialize(path)
    flow.settled || error("unsettled flow on $side at n=$n")
    @assert flow.sites == findall(op.mask)
    @assert flow.dx_m ≈ op.dx
    @assert flow.checks_per_period == round(Int, 1/(2SPEED))
    @assert flow.dt_s * op.target / (length(flow.sites)*op.dx^3/n) ≈ SPEED
    @assert length(flow.pressure_samples_Pa) == PERIODS * flow.checks_per_period
    @assert isapprox(flow.flow_m3_s, op.target; rtol=0.005)
    (; op, flow)
end

function baseline(side; path=joinpath(OUTPUT,"$(side)_flow.jls"))
    (; op, flow) = recorded_flow(side,GRID; path)
    h = steady_heat(op,flow)
    println(side," mean h=",h.h_W_m2K," drift=",flow.drift," pressure=",flow.dp_Pa)
    (; op, flow, h)
end

# Check that the samples represent the same averaging window as lbm_mean_flow.
# Repeat the steady calculation separately on each half, so a change of window
# is not mistaken for a change caused by time integration.
function half_coefficients(r)
    (; op, flow) = r
    buf = Vector{SVector{3,Float32}}(undef,length(flow.sites))
    count = PERIODS * flow.checks_per_period ÷ 2
    fields = open(joinpath(OUTPUT,"$(op.side).bin"),"r") do io
        seek(io,(1+PREHEAT*flow.checks_per_period)*sizeof(buf))
        map(1:2) do _
            u = zero(flow.velocity_m_s)
            for _ in 1:count
                read!(io,buf)
                u .+= buf
            end
            u ./ count
        end
    end
    @assert isapprox((fields[1] .+ fields[2]) ./ 2, flow.velocity_m_s; rtol=1e-7)
    map(fields) do u
        steady_heat(op,(; flow.sites, flow.dx_m, velocity_m_s=u)).h_W_m2K
    end
end

function performance(hot, cold, hh, hc)
    (; p, R, L, pitch, cell) = hot.op
    ref = GaSdf._eval_hx_candidate(p,pitch,R,L,cell)
    function friction(r, Re, v)
        f = GaSdf._hx_friction_1d(GaSdf._tpms_constants(p.tpms),Re)
        r.flow.dp_Pa / GaSdf.darcy_pressure_drop(f,pitch*1e-3,r.op.Dh,r.op.water.ρ,v)
    end
    kh = friction(hot,ref.Re_hot,ref.v_hot_m_s)
    kc = friction(cold,ref.Re_cold,ref.v_cold_m_s)
    corrected = GaSdf._with_transport(cell,kh,kc,hh/ref.h_hot_W_m2K,hc/ref.h_cold_W_m2K)
    s = GaSdf._eval_hx_candidate(p,pitch,R,L,corrected)
    @assert s.dp_hot_Pa ≈ hot.flow.dp_Pa*L/pitch + 1.25*p.fluid_hot.ρ*s.v_hot_m_s^2
    @assert s.dp_cold_Pa ≈ cold.flow.dp_Pa*(s.L_active_mm+R/2)/pitch + 1.25*p.fluid_cold.ρ*s.v_cold_m_s^2
    @assert s.Q_W ≈ p.m_dot_cold_kg_s*p.fluid_cold.cp*(s.T_cold_out_K-p.T_cold_in_K)
    @assert s.Q_W ≈ p.m_dot_hot_kg_s*p.fluid_hot.cp*(p.T_hot_in_K-s.T_hot_out_K)
    (; s.Q_W, s.U_W_m2K, s.h_hot_W_m2K, s.h_cold_W_m2K, s.dp_hot_Pa, s.dp_cold_Pa,
       s.T_hot_out_K, s.T_cold_out_K, s.feasible)
end

function compare(; mean_only=false)
    hot = baseline(:hot)
    old = joinpath(ROOT,"..","hx5kw","cold_141cm3_64_32_64","cold_flow.jls")
    cold = mean_only && GRID == 64 && isfile(old) ? baseline(:cold; path=old) : baseline(:cold)
    steady = performance(hot,cold,hot.h.h_W_m2K,cold.h.h_W_m2K)
    @show steady
    mean_only && return steady
    if GRID == 64 && isfile(old)
        previous = deserialize(old)
        @show maximum(abs,cold.flow.pressure_samples_Pa-previous.pressure_samples_Pa)
        @show maximum(abs,cold.flow.flow_samples_m3_s-previous.flow_samples_m3_s)
    end
    samples = hot.flow.checks_per_period
    @assert cold.flow.checks_per_period == samples
    no_storage = (; storage_hot=0.0, storage_cold=0.0)
    rows = NamedTuple[(; mode="steady", samples, window="full", steady..., no_storage...)]
    for (name, hh, hc) in zip(("early","late"),half_coefficients(hot),half_coefficients(cold))
        push!(rows,(; mode="steady", samples, window=name, performance(hot,cold,hh,hc)..., no_storage...))
    end
    for stride in (1,2)
        h,c = map((:hot,:cold)) do side
            r = deserialize(joinpath(OUTPUT,"$(side)_stride$(stride)_cfl0.4.jls"))
            @assert r.stride == stride && r.cfl == 0.4
            r
        end
        for window in (:full,:early,:late)
            hot_h = getproperty(h,window)
            cold_h = getproperty(c,window)
            s = performance(hot,cold,hot_h.h_W_m2K,cold_h.h_W_m2K)
            push!(rows,(; mode="transient", samples=hot.flow.checks_per_period÷stride,
                         window=string(window), s..., storage_hot=hot_h.storage,
                         storage_cold=cold_h.storage))
            @show stride window s.Q_W hot_h.storage cold_h.storage
        end
    end
    open(joinpath(OUTPUT,"comparison.csv"),"w") do io
        println(io,join(keys(first(rows)),','))
        for row in rows
            println(io,join(values(row),','))
        end
    end
    rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare(; mean_only="--mean-only" in ARGS)
end
