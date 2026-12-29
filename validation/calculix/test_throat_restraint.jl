using Test, GaSdf
include("throat_restraint.jl")
using .ThroatRestraint: block_mesh, strains, T0

# Quarter tube a < r < b with half-full blocks: exact thermoelastic answers.
const alloy = merge(copper_alloy(:cucrzr), (; E_MPa=T -> 1e5, alpha_mean=T -> 1.8e-5))
const ra, rb, H, h = 12.0, 24.0, 160.0, 2.0
function tube(T)
    n = (13, 13, Int(H / h))
    r = [hypot(i - 0.5, j - 0.5) * h for i in 1:n[1], j in 1:n[2], _ in 1:n[3]]
    (; f=[ra < x < rb ? 0.5 : 0.0 for x in r], T=T.(r), z0=0.0, h, dx=h)
end
@testset "Spike quarter: exact tube expansions" begin
    b = tube(r -> 700.0)
    mesh = block_mesh(b)
    s = strains(b, mesh, alloy)
    ε = 1.8e-5 * (700 - T0)
    p = mesh.nodes_mm
    @test maximum(i -> hypot((s.u[1:2,i] .- ε .* p[i][1:2])...), eachindex(p)) < 3e-3 * ε * rb
    # Hot skin on a cold core, free ends: the section takes the area mean.
    T(r) = r > 18 ? 700.0 : 300.0
    b = tube(T)
    s = strains(b, mesh, alloy)
    cells = b.f .> 0
    mean_ε = 1.8e-5 * (sum(b.T[cells]) / count(cells) - T0)
    lo = [i for i in eachindex(p) if abs(p[i][3] - 0.4H) < 0.1 && ra + h < hypot(p[i][1:2]...) < rb - h]
    hi = [i for i in eachindex(p) if abs(p[i][3] - 0.6H) < 0.1 && ra + h < hypot(p[i][1:2]...) < rb - h]
    uz(ids) = sum(s.u[3,i] for i in ids) / length(ids)
    @test (uz(hi) - uz(lo)) / 0.2H ≈ mean_ε rtol=0.03
end
