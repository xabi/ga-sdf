using Test
using GaSdf
include(joinpath(@__DIR__, "..", "validation", "lbm", "friction.jl"))

@testset "Gyroid Darcy correlation" begin
    G = GyroidFriction
    rows = G.read_samples(G.SNAPSHOT)
    train = filter(r -> (r.pitch_mm,r.wall_mm) in G.TRAIN, rows)
    test = filter(r -> (r.pitch_mm,r.wall_mm) in G.HOLDOUT, rows)
    @test length(train) == length(test) == 12
    ratios(group) = Set(r.wall_mm/r.pitch_mm for r in group)
    @test isdisjoint(ratios(train), ratios(test))
    @test isdisjoint(Set(r.Re for r in train), Set(r.Re for r in test))
    @test_throws ArgumentError G.fit(rows)
    @test_throws ArgumentError G.fit(train[2:end])
    @test_throws ArgumentError G.fit(vcat(train[2:end], train[2:2]))
    @test_throws ArgumentError G.compare(rows[1:end-1])
    comparison = G.compare(rows)
    # A change in the held-out pressure may change errors, never either fit.
    changed = [merge(r, (; dp_lbm=2r.dp_lbm, f_lbm=2r.f_lbm)) for r in test]
    other = G.compare(vcat(train, changed))
    @test comparison.coefficients ≈ other.coefficients
    @test comparison.multiplier ≈ other.multiplier
    for r in comparison.predictions
        @test gyroid_lbm_friction(r.Re, r.ratio) ≈ r.f_fit
        @test gyroid_lbm_friction(r.Re, r.ratio; model=:scaled) ≈ comparison.multiplier*r.f_1d
        @test 100*(r.dp_fit_Pa/r.dp_lbm_Pa-1) ≈ r.err_fit_pct
    end
    for n in (32,48)
        m = G.metrics(filter(r -> r.n == n && r.group == :holdout, comparison.predictions))
        @test m.count == 6
        @test m.mape_fit < m.mape_scaled < m.mape_1d
        @test m.mape_multiplier < m.mape_scaled
    end
    for (Re,ratio) in ((34,0.1), (106,0.1), (50,0.02), (50,0.16), (NaN,0.1), (50,Inf))
        @test_throws DomainError gyroid_lbm_friction(Re,ratio)
        @test_throws DomainError gyroid_lbm_friction(Re,ratio; model=:scaled)
    end
    @test_throws ArgumentError gyroid_lbm_friction(50,0.1; model=:other)
    # Regenerate a case from the SDF and compare to the archived simulation.
    r = G.simulate(G.geometry(8.0,1.2), 35, 32)
    @test r.f_lbm ≈ only(filter(p -> p.pitch_mm == 8 && p.Re == 35, train)).f_lbm rtol=1e-5
    mktempdir() do dir
        G.report(G.SNAPSHOT, dir)
        @test length(readlines(joinpath(dir, "predictions.csv"))) == 25
    end
end
