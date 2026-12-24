include("case.jl")
include("transport.jl")
include("mac.jl")
using LinearAlgebra
const TH = TransientHeat

function window(g, rows)
    integrals = reduce((a,b) -> a .+ b, r.integrals for r in rows)
    TH.summary(g,integrals,sum(r.duration for r in rows),sum(r.change for r in rows))
end

function frame!(io, buf, idx)
    seek(io,idx*sizeof(buf))
    read!(io,buf)
end

function initial_velocity(g, buf, io, pre)
    u = fill(zero(SVector{3,Float64}),length(g.sites))
    for idx in 1:pre
        frame!(io,buf,idx)
        u .+= buf
    end
    u ./ pre
end

# Only the steady initialization needs centred MAC velocities. During
# replay we use the staggered face samples directly, without smoothing.
function initial_velocity(g, buf::Vector{Float32}, io, pre)
    mean_frame = zeros(length(buf))
    for idx in 1:pre
        frame!(io,buf,idx)
        mean_frame .+= buf
    end
    u = zeros(3,length(g.sites))
    for axis in 1:3, k in g.spans[axis]
        e = g.faces[k]
        u[axis,e.i] += mean_frame[k]/(2pre)
        u[axis,e.j] += mean_frame[k]/(2pre)
    end
    SVector{3,Float64}.(eachcol(u))
end

project_frame(g,buf,stats) = TH.project(g,buf)
function project_frame(g,buf::Vector{Float32},stats)
    raw = @view buf[1:end-1]
    state = TH.project_faces!(g,Float64.(raw),buf[end])
    @assert sum(state.vz) ≈ Float64(buf[end])
    correction = sqrt(sum(k->abs2(state.f[k]-raw[k]),eachindex(raw))/sum(abs2∘Float64,raw))
    push!(stats,(; state.scale, correction))
    state
end

function replay(side; stride=1, cfl=0.4, mac=false, live=false, match_area=false,
                dir=mac ? joinpath(OUTPUT,"mac") : OUTPUT)
    op = operating_point(side)
    base = joinpath(dir, string(side))
    timing = deserialize(base*"_timing.jls")
    (; checks, interval_s) = timing
    stride > 0 && checks % stride == 0 || error("stride must divide checks per period")
    pre = PREHEAT*checks
    path = base*".bin"
    g = TH.geometry(op.mask,op.dx,op.water,op.wet; match_area)
    buf = if mac
        @assert timing.indices == mac_indices(g,size(op.mask))
        @assert timing.dx == op.dx && timing.wet == op.wet
        Vector{Float32}(undef,length(g.faces)+1)
    else
        Vector{SVector{3,Float32}}(undef,length(g.sites))
    end
    stats = NamedTuple[]
    rows = NamedTuple[]
    # A complete trace starts one frame before the first preheat interval.
    out = base*"_stride$(stride)_cfl$(cfl)" * (match_area ? "_area" : "")
    open(path,"r") do io
        function wait_for(idx)
            start = time()
            while filesize(path) < (idx+1)*sizeof(buf)
                live && time()-start < 900 || error("incomplete trace at frame $idx")
                sleep(2)
            end
        end
        wait_for(pre)
        u = initial_velocity(g,buf,io,pre)
        init = steady_heat(op,(; sites=g.sites,velocity_m_s=u,dx_m=op.dx))
        println("Initial steady h from preheat: ",init.h_W_m2K)
        θ = copy(init.deficit_K)
        tmp, rhs = similar(θ),similar(θ)
        frame!(io,buf,0)
        a = project_frame(g,buf,stats)
        open(out*".csv","w") do csv
            println(csv,"period,h_W_m2K,bulk_K,heat_W,storage_fraction,balance_error,steps,integrated_source,integrated_wall,integrated_weighted,change_K,duration_s")
            for period in (1-PREHEAT):PERIODS
                wait_for(pre+period*checks)
                before = sum(θ)
                totals = (0.,0.,0.)
                steps = 0
                for j in stride:stride:checks
                    frame!(io,buf,pre+(period-1)*checks+j)
                    b = project_frame(g,buf,stats)
                    advance = TH.advance!(θ,tmp,rhs,g,a,b,interval_s*stride; cfl)
                    totals = totals .+ advance.integrals
                    steps += advance.steps
                    a = b
                end
                change = sum(θ)-before
                duration = checks*interval_s
                s = TH.summary(g,totals,duration,change)
                s.h_W_m2K > 0 && s.bulk > 0 && s.balance_error < 1e-8 ||
                    error("invalid thermal balance at period $period: $s")
                println(csv,join((period,s.h_W_m2K,s.bulk,s.heat_W,s.storage,s.balance_error,
                                  steps,totals...,change,duration),','))
                flush(csv)
                period > 0 && push!(rows,(; integrals=totals,change,duration))
                if period % 4 == 0
                    println(side, " stride ",stride," period ",period," h ",s.h_W_m2K,
                            " storage ",s.storage," steps ",steps)
                    flush(stdout)
                end
            end
        end
    end
    full = window(g,rows)
    blocks = [window(g,b) for b in Iterators.partition(rows,16)]
    early = window(g,rows[1:32])
    late = window(g,rows[33:end])
    @show full early late [b.h_W_m2K for b in blocks]
    @show g.wet g.voxel_area
    if mac
        measured = last(stats,PERIODS*checks÷stride)
        @show mean(r.scale for r in measured) mean(r.correction for r in measured)
    end
    serialize(out*".jls",(; full, early, late, blocks, stride, cfl, stats, g.wet, g.voxel_area))
    full
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    cs = parse(Float64,get(ENV,"HX_CS","0.17"))
    mac = "--mac" in ARGS
    mac && cs != 0.17 && error("HX_CS only applies to LBM")
    dir = mac ? joinpath(OUTPUT,"mac") : sgs_dir(GRID,cs)
    @time replay(Symbol(ARGS[1]); stride=parse(Int,ARGS[2]),dir,live="--live" in ARGS,
                 mac,match_area="--area" in ARGS)
end
