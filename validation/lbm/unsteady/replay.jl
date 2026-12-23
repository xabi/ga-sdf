include("case.jl")
include("transport.jl")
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

function replay(side; stride=1, cfl=0.4, dir=OUTPUT, live=false)
    op = operating_point(side)
    base = joinpath(dir, string(side))
    (; checks, interval_s) = deserialize(base*"_timing.jls")
    stride > 0 && checks % stride == 0 || error("stride must divide checks per period")
    pre = PREHEAT*checks
    path = base*".bin"
    g = TH.geometry(op.mask,op.dx,op.water,op.wet)
    buf = Vector{SVector{3,Float32}}(undef,length(g.sites))
    rows = NamedTuple[]
    # A complete trace starts one frame before the first preheat interval.
    out = base*"_stride$(stride)_cfl$(cfl)"
    open(path,"r") do io
        function wait_for(idx)
            start = time()
            while filesize(path) < (idx+1)*sizeof(buf)
                live && time()-start < 900 || error("incomplete trace at frame $idx")
                sleep(2)
            end
        end
        wait_for(pre)
        u = fill(zero(SVector{3,Float64}),length(buf))
        for idx in 1:pre
            frame!(io,buf,idx)
            u .+= buf
        end
        u ./= pre
        init = steady_heat(op,(; sites=g.sites,velocity_m_s=u,dx_m=op.dx))
        println("Initial steady h from preheat: ",init.h_W_m2K)
        θ = copy(init.deficit_K)
        tmp, rhs = similar(θ),similar(θ)
        frame!(io,buf,0)
        a = TH.project(g,buf)
        open(out*".csv","w") do csv
            println(csv,"period,h_W_m2K,bulk_K,heat_W,storage_fraction,balance_error,steps,integrated_source,integrated_wall,integrated_weighted,change_K,duration_s")
            for period in (1-PREHEAT):PERIODS
                wait_for(pre+period*checks)
                before = sum(θ)
                totals = (0.,0.,0.)
                steps = 0
                for j in stride:stride:checks
                    frame!(io,buf,pre+(period-1)*checks+j)
                    b = TH.project(g,buf)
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
    serialize(out*".jls",(; full, early, late, blocks, stride, cfl))
    full
end

if abspath(PROGRAM_FILE) == @__FILE__
    BLAS.set_num_threads(1)
    @time replay(Symbol(ARGS[1]); stride=parse(Int,ARGS[2]),live="--live" in ARGS)
end
