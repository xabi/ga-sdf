using Test, GaSdf
include("feedback.jl")
using .Reinforcement: coupon, solve, improve, intact

@testset "Reinforce a loaded coupon and check the same geometry at half pitch" begin
    g = coupon()
    r = improve(g)
    @test r.status == :converged && r.feasible && r.confirmed
    @test r.n_evaluations == 3
    @test [h.label for h in r.history if h.accepted] == ["A","A"]
    @test r.best.metrics.added_mm3 ≈ 1.25
    @test r.best.metrics.volume_mm3 == sparse_volume_mm3(g)+1.25
    @test r.initial.metrics.peak_MPa ≈ 34.64 atol=0.05
    @test r.best.metrics.peak_MPa ≈ 26.15 atol=0.05
    @test r.confirmation.best.metrics.peak_MPa < 0.8r.confirmation.initial.metrics.peak_MPa
    @test r.confirmation.best.metrics.volume_mm3 == r.best.metrics.volume_mm3
    @test r.confirmation.improved
    expected = coupon(;a=2.)
    @test GaSdf._mesh_voxels(expected) == GaSdf._mesh_voxels(r.best.candidate)
    @test GaSdf._mesh_voxels(g) == GaSdf._mesh_voxels(coupon())
    control = coupon(;b=2.75)
    @test sparse_volume_mm3(control) == r.best.metrics.volume_mm3
    other = solve(control,voxel_mesh(control))
    @test maximum(other.von_mises_MPa) > r.initial.metrics.peak_MPa*0.99
    @test_throws ArgumentError solve_calculix_pressure(voxel_mesh(g);E_MPa=1e5,nu=.25,
        fixed=p->p[3]==0,pressure_MPa=f->f.normal[3]==1 ? 10. : 0.,check_loads=l->false)
end
