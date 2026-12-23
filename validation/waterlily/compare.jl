include("benchmark.jl")
using Statistics

# These are plain numeric CSVs written by the two validation scripts.
function records(path)
    lines = readlines(path)
    names = split(first(lines), ',')
    [Dict(zip(names,split(line,','))) for line in lines[2:end]]
end

function compare_side(side,dir; n=48)
    op = operating_point(side,n)
    history = records(joinpath(dir,"$(side)_$(n)_$(WARMUP)_$(PERIODS).csv"))
    indices = [parse(Int,row["period"]) for row in history]
    indices == collect(1-WARMUP:PERIODS) || error("incomplete $side history")
    samples = history[WARMUP+1:end]
    dp = [parse(Float64,row["dp_cell_Pa"]) for row in samples]
    q = [parse(Float64,row["flow_m3_s"]) for row in samples]
    flow_error = mean(q)/op.target-1
    dp_cell_Pa = mean(dp)
    mid = PERIODS÷2
    drift = abs(mean(dp[1:mid])-mean(dp[mid+1:end]))/dp_cell_Pa
    dp_cell_Pa > 0 && drift < 0.05 && abs(flow_error) < 0.005 ||
        error("unsettled $side flow ($flow_error, $drift)")

    refs = records(joinpath(@__DIR__,"../lbm/unsteady/convergence.csv"))
    ref = only(filter(r->parse(Int,r["n"])==n,refs))
    dp_lbm_Pa = parse(Float64,ref["dp_$(side)_Pa"])
    (; pitches, header) = pressure_model(op)
    dp_Pa = dp_cell_Pa*pitches + header
    dp_cell_lbm_Pa = (dp_lbm_Pa-header)/pitches
    (; side, n, warmup=WARMUP, periods=PERIODS, target_m3_s=op.target,
       mean_m3_s=mean(q), flow_error, drift, dp_cell_Pa, dp_cell_lbm_Pa,
       cell_change=dp_cell_Pa/dp_cell_lbm_Pa-1, dp_Pa, dp_lbm_Pa,
       change=dp_Pa/dp_lbm_Pa-1, steps=parse(Int,last(history)["steps"]))
end

function compare(dir=OUT; n=48)
    rows = [compare_side(side,dir; n) for side in (:hot,:cold)]
    mkpath(OUT)
    filename = n == 48 ? "comparison.csv" : "comparison_$(n).csv"
    open(joinpath(OUT,filename),"w") do io
        println(io,join(keys(first(rows)),','))
        for row in rows
            println(row)
            println(io,join(values(row),','))
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    compare(isempty(ARGS) ? OUT : only(ARGS); n=parse(Int,get(ENV,"HX_GRID","48")))
end
