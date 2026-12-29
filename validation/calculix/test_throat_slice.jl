using Test, GaSdf
include("throat_slice.jl")
using .ThroatSlice: slice_mesh, solve, points, section_forces, T0

# Same section as the engine slice, with imposed simple temperature fields.
const c = (; s=(; T_cool_K=225.0), W=1.355, r=0.65, t=1.0, H=4.5, yc=1.65, p_net_MPa=7.4)
const alloy = merge(copper_alloy(:cucrzr), (; E_MPa=T -> 1e5, alpha_mean=T -> 1.8e-5))

@testset "Throat slice: exact elastic states" begin
    mesh = slice_mesh(c)
    @test sum(mesh.volumes_mm3) ≈ 0.12 * (c.W * c.H - π * c.r^2 / 2) rtol=1e-4
    # Uniform heating: no stress when free, whatever the channel.
    T = fill(700.0, length(mesh.nodes_mm))
    r = solve(c, mesh, T, alloy; pressure=false)
    @test maximum(abs, r.free) < 0.05
    @test all(isapprox.(r.strains, 1.8e-5 * (700 - T0); rtol=1e-5))
    # A linear profile through the wall: a plane section carries no net force.
    T = [500.0 + 40 * p[2] for p in mesh.nodes_mm]
    r = solve(c, mesh, T, alloy)
    F = section_forces(r.free, r.w, c, c.p_net_MPa)
    @test maximum(abs, F) < 1e-3 * maximum(abs, r.free)
    # Independent equilibrium: any cut between channel and rib plane carries
    # the rib force, so sigma_xx averages to zero there without section_forces.
    r = solve(c, mesh, T, alloy; thermal=false)
    _, xq = points(mesh, T)
    cut = [x[1] > 0.8 for x in xq]
    mean_xx = sum((r.free[1,:,:] .* r.w)[cut]) / sum(r.w[cut])
    @test abs(mean_xx) < 0.1 * c.p_net_MPa * π * c.r^2 / 2 / (c.W * c.H)
    r = solve(c, mesh, T, alloy)
    # Halving the cells must not move the peak von Mises stress.
    peak(σ) = maximum(i -> von_mises(@view σ[:, i]), CartesianIndices(axes(σ)[2:3]))
    fine = slice_mesh(c; n=28, nr=24)
    Tf = [500.0 + 40 * p[2] for p in fine.nodes_mm]
    f = solve(c, fine, Tf, alloy)
    @test peak(f.free) ≈ peak(r.free) rtol=0.03
    @test peak(f.held) ≈ peak(r.held) rtol=0.03
end
