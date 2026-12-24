module TransientHeat

using GaSdf, LinearAlgebra, SparseArrays, Statistics

# Each open face is visited once, from i to its positive-axis neighbour j.
# left/right are the two additional upstream candidates for van Leer.
struct Face
    i::Int32
    j::Int32
    left::Int32
    right::Int32
end

# Fraction of a grid link to a Dirichlet wall. For a plane the inverse
# fraction already includes the projected area of this particular face.
function cut_weight(inside, outside, λmin)
    inside >= 0 && outside <= 0 && inside > outside && 0 <= λmin <= 1 ||
        throw(ArgumentError("invalid wall crossing or distance floor"))
    λ = max(inside/(inside-outside),λmin)
    λ > 0 || throw(ArgumentError("wall at fluid centre needs a positive distance floor"))
    inv(λ)
end

function cut_walls(sites, nbr, φ, λmin)
    conductance = zeros(length(sites))
    for (i,p) in enumerate(sites), q in 1:6
        iszero(nbr[q,i]) || continue
        axis = (q+1)÷2
        offset = isodd(q) ? 1 : -1
        j = mod1(p[axis]+offset,size(φ,axis))
        other = CartesianIndex(Base.setindex(Tuple(p),j,axis))
        conductance[i] += cut_weight(φ[p],φ[other],λmin)
    end
    conductance
end

function geometry(mask, dx, water, wet; match_area=false, levelset=nothing, λmin=0.0)
    if isnothing(levelset)
        iszero(λmin) || throw(ArgumentError("distance floor requires a level set"))
    else
        !match_area || throw(ArgumentError("cannot combine wall distance and area weighting"))
        axes(levelset) == axes(mask) || throw(DimensionMismatch())
        all(isfinite,levelset) && all(i -> mask[i] ? levelset[i] >= 0 : levelset[i] <= 0,
                                     eachindex(mask)) || throw(ArgumentError("invalid level set"))
    end
    sites = findall(mask)
    N = length(sites)
    nbr, _ = GaSdf._heat_faces(mask, sites, fill((0.,0.,0.), N))
    faces = Face[]
    spans = UnitRange{Int}[]
    for q in (1,3,5)
        first = length(faces)+1
        for i in 1:N
            j = nbr[q,i]
            j == 0 && continue
            push!(faces, Face(i,j,nbr[q+1,i],nbr[q,j]))
        end
        push!(spans, first:length(faces))
    end
    # Same graph Poisson projection as periodic_heat. Fix the constant gauge
    # and reuse a single sparse factorization over the entire velocity trace.
    I = [f.i for f in faces]
    J = [f.j for f in faces]
    A = sparse(I,J,ones(length(faces)),N,N)
    B = A + transpose(A)
    lap = spdiagm(vec(sum(B;dims=1))) - B
    lap[1,1] += 1
    factor = cholesky(Symmetric(lap))
    α = water.k / (water.ρ * water.cp)
    wall_faces = vec(sum(iszero,nbr; dims=1))
    κ = α/dx
    voxel_area = sum(wall_faces)*dx^2
    # Sensitivity only. Keep the same half-cell distance and advection stencil.
    weight = match_area ? wet/voxel_area : 1.0
    if isnothing(levelset)
        walls = (2κ*weight) .* wall_faces
        diag = κ .* (6 .+ (2weight-1).*wall_faces)
    else
        walls = κ .* cut_walls(sites,nbr,levelset,λmin)
        diag = κ .* (6 .- wall_faces) .+ walls
    end
    (; sites, faces, spans, factor, dx, κ, walls, diag, wet, voxel_area, capacity=water.ρ*water.cp)
end

function project(g, velocity)
    length(velocity) == length(g.sites) || throw(DimensionMismatch())
    f = Vector{Float64}(undef,length(g.faces))
    @inbounds for axis in 1:3, k in g.spans[axis]
        e = g.faces[k]
        f[k] = (Float64(velocity[e.i][axis])+Float64(velocity[e.j][axis]))/2
    end
    project_faces!(g,f,sum(u->Float64(u[3]), velocity))
end

function project_faces!(g, f::Vector{Float64}, sum_vz)
    length(f) == length(g.faces) || throw(DimensionMismatch())
    div = zeros(length(g.sites))
    @inbounds for k in eachindex(f)
        e = g.faces[k]
        div[e.i] += f[k]
        div[e.j] -= f[k]
    end
    φ = g.factor \ div
    @inbounds for k in eachindex(f)
        e = g.faces[k]
        f[k] -= φ[e.i]-φ[e.j]
    end
    # Restore the actual instantaneous axial flow after projection.
    scale = sum_vz/sum(view(f,g.spans[3]))
    isfinite(scale) && scale > 0 || error("invalid throughflow")
    f .*= scale
    vz = zeros(length(g.sites))
    @inbounds for k in g.spans[3]
        e = g.faces[k]
        vz[e.i] += 0.5*f[k]
        vz[e.j] += 0.5*f[k]
    end
    outgoing = copy(g.diag)
    fill!(div,0)
    @inbounds for k in eachindex(f)
        e = g.faces[k]
        outgoing[e.i] += max(f[k],0)
        outgoing[e.j] += max(-f[k],0)
        div[e.i] += f[k]
        div[e.j] -= f[k]
    end
    maximum(abs,div) < 1e-8*maximum(abs,f) || error("face flux projection failed")
    (; f, vz, rate=maximum(outgoing)/g.dx, scale)
end

# Half the limited slope. The reflected ghost has deficit -θ at a wall.
@inline slope(a,b) = ifelse(a*b > 0, (a*b)/(a+b), 0.0)

# θ = T_wall(z) - T_fluid with a prescribed 1 K/m wall gradient. The TVD
# spatial operator matches periodic_heat. Accumulate heat and bulk temperature
# using the same two Runge-Kutta stages as the finite-volume update.
function rhs!(rhs, θ, g, a, b, w)
    source = wall = weighted = 0.0
    @inbounds for i in eachindex(θ)
        vz = (1-w)*a.vz[i]+w*b.vz[i]
        loss = θ[i]*g.walls[i]
        source += vz
        weighted += vz*θ[i]
        wall += loss
        rhs[i] = vz*g.dx - loss
    end
    @inbounds for k in eachindex(g.faces)
        e = g.faces[k]
        v = (1-w)*a.f[k]+w*b.f[k]
        x, y = θ[e.i], θ[e.j]
        d = y-x
        if v >= 0
            up = e.left == 0 ? 2x : x-θ[e.left]
            face = x + slope(up,d)
        else
            up = e.right == 0 ? -2y : θ[e.right]-y
            face = y - slope(up,d)
        end
        flux = v*face - g.κ*d
        rhs[e.i] -= flux
        rhs[e.j] += flux
    end
    (source,wall,weighted)
end

function advance!(θ, tmp, rhs, g, a, b, interval; cfl=0.4)
    0 < cfl <= 0.5 && interval > 0 || throw(ArgumentError("invalid timestep"))
    # Linear interpolation bounds outgoing flux by the maximum at either end.
    steps = max(1, ceil(Int, interval * max(a.rate,b.rate)/cfl))
    dt = interval/steps
    factor = dt/g.dx
    integrals = (0.,0.,0.)
    for sub in 1:steps
        left = rhs!(rhs,θ,g,a,b,(sub-1)/steps)
        @. tmp = θ + factor*rhs
        right = rhs!(rhs,tmp,g,a,b,sub/steps)
        @. θ = 0.5*(θ + tmp + factor*rhs)
        integrals = integrals .+ (dt/2) .* (left .+ right)
    end
    (; integrals, steps)
end

function summary(g, integrals, duration, change)
    source, wall, weighted = integrals
    bulk = weighted/source
    heat_W = g.capacity*g.dx^2*wall/duration
    h_W_m2K = heat_W/(g.wet*bulk)
    storage = change / source
    balance_error = abs(1 - wall/(source*g.dx) - storage)
    (; h_W_m2K, bulk, heat_W, storage, balance_error)
end

end
