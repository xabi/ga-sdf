using Test, WaterLily
include("../compare.jl")
using .GyroidFlow: plates

@testset "Periodic plane Poiseuille flow" begin
    coarse, fine = plates(32), plates(64)
    @show coarse fine
    @test abs(fine.error) < abs(coarse.error)
    @test abs(fine.error) < 0.05
    for r in (coarse,fine)
        @test abs(r.flow_error) < 0.005
        @test r.drift < 0.05
    end
end

@testset "Pressure comparison and averaging window" begin
    mktempdir() do dir
        op = operating_point(:hot,48)
        path = joinpath(dir,"hot_48_32_64.csv")
        open(path,"w") do io
            println(io,"period,dp_cell_Pa,flow_m3_s,steps")
            for i in 1-WARMUP:PERIODS
                dp = i <= 0 ? 99.0 : i <= PERIODS÷2 ? 297.0 : 303.0
                println(io,join((i,dp,op.target,WARMUP+i),','))
            end
        end
        r = compare_side(:hot,dir)
        @test r.dp_cell_Pa ≈ 300
        @test r.drift ≈ 0.02
        @test r.dp_cell_lbm_Pa ≈ 303.48900402632506
        @test r.dp_Pa-r.dp_lbm_Pa ≈ (300-r.dp_cell_lbm_Pa)*op.L/op.pitch
        open(io->println(io,"65,300,0,97"),path,"a")
        @test_throws ErrorException compare_side(:hot,dir)
    end
end

@testset "Gyroid orientation and periodicity" begin
    for n in (48,80), side in (:hot,:cold)
        op = operating_point(side,n)
        body = gyroid(op)
        centers = [WaterLily.loc(0,I+oneunit(I)) for I in CartesianIndices(op.mask)]
        @test map(x->sdf(body,x) >= 0,centers) == op.mask
        x = centers[123]
        for axis in 1:3
            @test sdf(body,x) ≈ sdf(body,Base.setindex(x,x[axis]+n,axis)) atol=1e-5
        end
    end
end
