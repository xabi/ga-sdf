using Test, GaSdf

@testset "Stress-guided voxel reinforcement without external solver" begin
    g = SparseGrid((5,5,5),0:4,0:4,0:4)
    g[3,3,3] = -0.5
    initial = copy(g.blocks)
    # First-ranked zone fails after reanalysis, second succeeds.
    function zone(p,f)
        f.normal[1]==1 && return :A
        f.normal[2]==1 && return :B
        nothing
    end
    calls = Ref(0)
    function response(grid,m)
        calls[] += 1
        n = length(m.elements)
        peak = n==1 ? 10. : n==2 ? (grid[4,3,3]<0 ? 11. : 7.) : 12.
        CalculixResult(m,1.,zeros(3,length(m.nodes_mm)),zeros(6,8,n),fill(peak,8,n))
    end
    ok(g,m) = true
    args = (;zone,check_geometry=ok,max_added_mm3=1.,target_ratio=0.8)
    run_case(;kwargs...) = reinforce_calculix(g,response;args...,kwargs...)
    r = run_case()
    @test r.status == :converged && r.feasible
    @test calls[] == r.n_evaluations == 3
    @test getproperty.(r.history,:label) == ["A","B"]
    @test getproperty.(r.history,:accepted) == [false,true]
    @test r.best.metrics.peak_MPa == 7.
    @test r.best.metrics.added_mm3 == 1.
    @test r.best.candidate[4,3,3]>0 && r.best.candidate[3,4,3]<0
    @test g.blocks == initial && g[3,4,3]>0
    @test r.initial.candidate[4,3,3]>0 && r.initial.candidate[3,4,3]>0
    @test run_case(;max_evaluations=1).status == :max_evaluations
    @test run_case(;zone=(p,f)->nothing).status == :no_move
    @test run_case(;target_ratio=1.,limit_MPa=10.).n_evaluations == 1
    @test run_case(;check_geometry=(g,m)->false).status == :initial_geometry_failed
    @test run_case(;limit_MPa=6.,min_improvement_MPa=4.).status == :no_improvement
    for kw in ((;max_added_mm3=0.99),(;check_geometry=(g,m)->length(m.elements)==1))
        blocked = run_case(;kw...)
        @test !blocked.feasible && blocked.n_evaluations == 1
        @test all(h -> !h.eval.geometry_ok,blocked.history)
    end
    rejected = run_case(;confirm=true)
    @test rejected.status == :confirmation_failed
    @test !rejected.feasible && !rejected.confirmed
    @test rejected.confirmation.best.metrics.volume_mm3 == 2.
    @test rejected.confirmation.initial.metrics.volume_mm3 == 1.
    # confirm=true must not run fine 8x evaluations or overwrite status when coarse fails
    calls[] = 0
    nm = run_case(;zone=(p,f)->nothing,confirm=true)
    @test nm.status == :no_move && !nm.feasible && isnothing(nm.confirmed) && isnothing(nm.confirmation)
    @test calls[] == nm.n_evaluations == 1
    calls[] = 0
    me = run_case(;max_evaluations=1,confirm=true)
    @test me.status == :max_evaluations && !me.feasible && isnothing(me.confirmed) && isnothing(me.confirmation)
    @test calls[] == me.n_evaluations == 1
    calls[] = 0
    ni = run_case(;limit_MPa=6.,min_improvement_MPa=4.,confirm=true)
    @test ni.status == :no_improvement && !ni.feasible && isnothing(ni.confirmed) && isnothing(ni.confirmation)
    @test calls[] == ni.n_evaluations == 3
    # Coarse infeasible under an absolute limit must stay unconfirmed even if fine would pass
    calls[] = 0
    fine_would_pass(grid,m) = begin
        calls[] += 1
        n = length(m.elements)
        peak = n == 1 ? 10. : 5.
        CalculixResult(m,1.,zeros(3,length(m.nodes_mm)),zeros(6,8,n),fill(peak,8,n))
    end
    infeas_abs = reinforce_calculix(g,fine_would_pass;zone=(p,f)->nothing,check_geometry=ok,
        max_added_mm3=1.,target_ratio=1.,limit_MPa=9.,confirm=true)
    @test infeas_abs.status == :no_move && !infeas_abs.feasible
    @test isnothing(infeas_abs.confirmed) && isnothing(infeas_abs.confirmation)
    @test calls[] == 1
    for kw in ((;limit_MPa=NaN),(;max_added_mm3=-1),(;target_ratio=1.1),(;target_ratio=1.),
               (;target_ratio=0.),(;zone=(p,f) -> true))
        @test_throws ArgumentError run_case(;kw...)
    end
    @test_throws ArgumentError reinforce_calculix(g,(grid,m)->r.initial.artifact;args...)
    @test_throws ArgumentError solve_calculix_pressure(voxel_mesh(g);E_MPa=-1.,nu=.25,
        fixed=p->true,pressure_MPa=f->1.,check_loads=l->true)
end
