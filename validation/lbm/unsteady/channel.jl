if abspath(PROGRAM_FILE) == @__FILE__
    include("transport.jl")
end

module ObliqueChannel
using LinearAlgebra, Statistics
using ..TransientHeat: cut_weight

const NORMALS = ((1,0,0), (2,1,0), (3,2,0), (1,1,0), (1,1,1))
# Offset of the first fluid layer, in layer spacings. Reflection maps s to 1-s.
const PHASES = (0.05, 0.15, 0.25, 0.35, 0.45)
const MODES = (:stair, :area, :projected, :cut, :cut05, :cut10, :cut25)

# Unit width, unit mean speed, unit wall conductivity. For a variable
# diffusivity, integration by parts gives ∫uθ = ∫F²/α, with F(s)=∫₀ˢu.
function reference(profile, δ=Inf; intervals=4096)
    profile == :plug && return 12.0
    profile == :poiseuille && return 140/17
    profile == :layer && δ > 0 && iseven(intervals) && intervals > 0 ||
        throw(ArgumentError("invalid profile, layer thickness or quadrature"))
    f(s) = (s*(9-(2s)^8)/8)^2 / (1 + ((0.5-s)/δ)^3)
    h = 0.5/intervals
    integral = f(0.0)+f(0.5)+sum((isodd(i) ? 4 : 2)*f(i*h) for i in 1:intervals-1)
    1/(2h*integral/3)
end

function wall_weight(mode, a, normal, d)
    mode == :stair && return 2.0
    mode == :area && return 2norm(normal)/sum(normal)
    mode == :projected && return 2a/norm(normal)
    floor = mode == :cut ? 0.0 : mode == :cut05 ? 0.05 : mode == :cut10 ? 0.10 :
            mode == :cut25 ? 0.25 : throw(ArgumentError("unknown wall treatment"))
    cut_weight(d,d-a,floor)
end

# Quotient of a periodic (2m)³ lattice by translations parallel to the
# plates. Layer k = (p*i + q*j + r*l) mod 2m. An axial grid link changes
# k by ±p, ±q or ±r. Keep each link, including coincident neighbours.
function solve(normal, m, phase; profile=:poiseuille, mode=:stair, δ_dx=Inf)
    normal in NORMALS && m > 2maximum(normal) && 0 < phase < 1 ||
        throw(ArgumentError("invalid normal, resolution or phase"))
    dx = norm(normal)/m
    s = [(i-1+phase)/m-0.5 for i in 1:m]
    δ = profile == :layer ? δ_dx*dx : Inf
    Nu_ref = reference(profile,δ)
    u = profile == :plug ? ones(m) : profile == :poiseuille ?
        [1.5*(1-(2y)^2) for y in s] : [9/8*(1-(2y)^8) for y in s]
    u ./= mean(u)
    A = zeros(m,m)
    walls = zeros(m)
    for i in 1:m, a in normal, sign in (-1,1)
        iszero(a) && continue
        j = i + sign*a
        if 1 <= j <= m
            d = 0.5 - abs((s[i]+s[j])/2)
            α = 1 + (d/δ)^3
            A[i,i] += α
            A[i,j] -= α
        else
            distance = sign < 0 ? i-1+phase : m-i+1-phase
            walls[i] += wall_weight(mode,a,normal,distance)
        end
    end
    A[diagind(A)] .+= walls
    θ = cholesky!(Symmetric(A)) \ (dx^2 .* u)
    heat = dot(walls,θ)/(m*dx^2)
    bulk = dot(u,θ)/sum(u)
    Nu = heat/bulk
    balance = abs(heat-mean(u))
    balance < 1e-8 || error("heat imbalance: $balance")
    (; Nu, Nu_ref, error=Nu/Nu_ref-1, balance, dx, u, θ)
end

function sweep()
    rows = NamedTuple[]
    cases = [(p,n,Inf) for p in (:plug,:poiseuille) for n in (16,32)]
    append!(cases, [(:layer,20,δ) for δ in (3.0,1.5,0.8,0.4)])
    for (profile,n,δ_dx) in cases, normal in NORMALS, mode in MODES
        m = round(Int,n*norm(normal))
        results = [solve(normal,m,phase; profile,mode,δ_dx) for phase in PHASES]
        r = first(results)
        errors = [x.error for x in results]
        push!(rows,(; profile, normal=join(normal,"_"), m, H_dx=1/r.dx,
                     delta_dx=isfinite(δ_dx) ? δ_dx : "", mode, r.Nu_ref,
                     k_over_hdx=2/(r.dx*r.Nu_ref), mean_error=mean(errors),
                     max_abs_error=maximum(abs,errors), min_error=minimum(errors),
                     max_error=maximum(errors), max_balance=maximum(x.balance for x in results)))
    end
    rows
end

function report(io)
    rows = sweep()
    println(io,join(keys(first(rows)),','))
    foreach(row -> println(io,join(values(row),',')),rows)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    ObliqueChannel.BLAS.set_num_threads(1)
    ObliqueChannel.report(stdout)
end
