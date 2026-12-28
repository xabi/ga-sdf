# ============================================================
#  solid_conduction_3d.jl — Steady 3D conduction on real voxels
#
#  Finite volumes on the solid voxels (SDF < 0) of a SparseGrid.
#  Convective walls use the staircase faces weighted by |n·e|, so
#  the summed wall area converges to the smooth surface area.
# ============================================================

const _WALL_T_K = 100.0:50.0:2600.0

"""
    WallLaw(h, T_fluid)

Convective wall law tabulated against wall temperature (100–2600 K, 50 K
steps). `h` [W/(m²·K)] and `T_fluid` [K] are numbers or functions of the wall
temperature. Values are held constant outside the table.
"""
struct WallLaw
    h::Vector{Float64}
    T_fluid::Vector{Float64}
    function WallLaw(h::Vector{Float64}, T_fluid::Vector{Float64})
        length(h) == length(T_fluid) == length(_WALL_T_K) ||
            throw(DimensionMismatch("wall law tables must follow the wall temperature axis"))
        all(x -> isfinite(x) && x > 0, h) && all(isfinite, T_fluid) ||
            throw(ArgumentError("wall laws need h > 0 and finite temperatures"))
        new(h, T_fluid)
    end
end

_wall_table(x::Real) = fill(Float64(x), length(_WALL_T_K))
_wall_table(f) = Float64[f(T) for T in _WALL_T_K]
WallLaw(h, T_fluid) = WallLaw(_wall_table(h), _wall_table(T_fluid))

@inline function _wall_value(v, T)
    u = clamp((T - first(_WALL_T_K)) / step(_WALL_T_K) + 1, 1.0, length(v) - 1e-6)
    i = floor(Int, u)
    @inbounds v[i] + (u - i) * (v[i+1] - v[i])
end

const _FACE_STEPS = ((1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1))

@inline _voxel_point(g, I) = Vec3(g.xs[I[1]], g.ys[I[2]], g.zs[I[3]])

# Conductance-weighted 7-point operator, diagonal wall term `wall`.
function _conduction_mul!(out, v, diag, nb, K)
    Threads.@threads for n in eachindex(out)
        @inbounds begin
            s = diag[n] * v[n]
            for f in 1:6
                m = nb[f,n]
                m != 0 && (s -= K * v[m])
            end
            out[n] = s
        end
    end
    out
end

# Fixed chunks keep the reduction independent of the thread schedule.
function _chunk_dot(u, v)
    part = zeros(32)
    len = cld(length(u), 32)
    Threads.@threads for t in 1:32
        s = 0.0
        @inbounds @simd for n in ((t-1)*len+1):min(length(u), t*len)
            s += u[n] * v[n]
        end
        part[t] = s
    end
    sum(part)
end

# Label the 6-connected solid components: each one is an independent system.
function _conduction_components(nb)
    comp = zeros(Int32, size(nb, 2))
    queue = Int32[]
    count = 0
    for seed in eachindex(comp)
        comp[seed] == 0 || continue
        count += 1
        comp[seed] = count
        push!(empty!(queue), seed)
        while !isempty(queue)
            n = pop!(queue)
            for f in 1:6
                m = nb[f,n]
                m != 0 && comp[m] == 0 || continue
                comp[m] = count
                push!(queue, m)
            end
        end
    end
    comp, count
end

function _component_dot!(out, u, v, comp)
    fill!(out, 0.0)
    @inbounds for n in eachindex(comp)
        out[comp[n]] += u[n] * v[n]
    end
    out
end

# Jacobi-preconditioned CG on T. The relative residual must be met by every
# component, else a weakly cooled part hides behind a strongly heated one.
# Returns the iteration count and whether the tolerance was reached.
function _conduction_cg!(T, b, diag, nb, K, comp, n_comp; rtol, maxiter)
    q = similar(T); r = similar(T); z = similar(T)
    _conduction_mul!(q, T, diag, nb, K)
    @. r = b - q
    @. z = r / diag
    d = copy(z)
    rz = _chunk_dot(r, z)
    limit = rtol^2 .* _component_dot!(zeros(n_comp), b, b ./ diag, comp)
    total = sum(limit)
    part = zeros(n_comp)
    done() = rz <= total &&
        (_component_dot!(part, r, z, comp); all(c -> limit[c] == 0 || part[c] <= limit[c], 1:n_comp))
    it = 0
    ok = done()
    while !ok && it < maxiter
        _conduction_mul!(q, d, diag, nb, K)
        dq = _chunk_dot(d, q)
        dq > 0 || break
        α = rz / dq
        Threads.@threads for n in eachindex(T)
            @inbounds begin
                T[n] += α * d[n]
                r[n] -= α * q[n]
                z[n] = r[n] / diag[n]
            end
        end
        rz_new = _chunk_dot(r, z)
        β = rz_new / rz
        Threads.@threads for n in eachindex(d)
            @inbounds d[n] = z[n] + β * d[n]
        end
        rz = rz_new
        it += 1
        ok = done()
    end
    it, ok
end

"""
    solve_solid_conduction(g, laws, law_at; k_W_mK, region, ranges, kwargs...)

Steady heat conduction in the solid voxels of `g` (mm, cubic voxels, SDF in mm
near the walls). `law_at(p::Vec3, I)` receives an open voxel touching the solid
and returns an index into `laws::Vector{WallLaw}`, or 0 for an adiabatic wall.
`region(p)` restricts the domain; its cuts are adiabatic. `ranges` bounds the
index box that is scanned. `start` takes a previous result on the same grid and
region as initial guess.

Converged means that the linear solver met `rtol` in every connected solid
part, that no wall temperature moved by more than `T_tol_K`, and that the net
heat left in each part is worth less than `T_tol_K` on its walls.

Returns
- `T::ScalarField`: metal temperature [K] at solved voxels, `NaN` elsewhere.
  Use `WallTemperature(result)` on the surface: `sparse_sample` mixes in the `NaN`.
- `walls`: one entry per wall face `(; solid, open, law, T_K, area_mm2, heat_W)`.
- `heat_in_W`, `heat_out_W`, `energy_error`, `balance_K` (worst part),
  `converged`, `iterations`, `n_solid`.
- `n_unanchored`: solid voxels in parts without any convective wall. Their
  steady temperature is undefined and stays `NaN`.
"""
function solve_solid_conduction(g::SparseGrid, laws::Vector{WallLaw}, law_at::F;
                                k_W_mK::Real, region::R=Returns(true),
                                ranges=axes(g), T0_K::Real=400.0, start=nothing, T_tol_K::Real=0.5,
                                max_outer::Int=60, max_inner::Int=600,
                                rtol::Real=1e-6, verbose::Bool=false) where {F,R}
    k_W_mK > 0 || throw(ArgumentError("expected a positive conductivity"))
    max_outer > 0 && max_inner > 0 || throw(ArgumentError("expected positive iteration limits"))
    dx = Float64(voxel_size(g))
    for axis in (g.xs, g.ys, g.zs)
        all(i -> abs(axis[i+1] - axis[i] - dx) < 1e-2dx, 1:length(axis)-1) ||
            throw(ArgumentError("expected cubic voxels"))
    end
    id = SparseField{Int32}(g)
    voxels = NTuple{3,Int32}[]
    for k in ranges[3], j in ranges[2], i in ranges[1]
        g[i,j,k] < 0 && region(_voxel_point(g, (i,j,k))) || continue
        push!(voxels, (i,j,k))
        id[i,j,k] = length(voxels)
    end
    N = length(voxels)
    N > 0 || throw(ArgumentError("no solid voxel in the region"))

    inside(I) = all(a -> 1 <= I[a] <= g.dims[a], 1:3)
    sdf(I) = clamp(Float64(g[clamp.(I, 1, g.dims)...]), -3dx, 3dx)
    nb = zeros(Int32, 6, N)
    faces = NamedTuple{(:n,:law,:open,:d_m,:A_m2),Tuple{Int32,Int32,NTuple{3,Int32},Float64,Float64}}[]
    h_m = 1e-3dx
    for n in 1:N
        I = Int.(voxels[n])
        for (f, e) in enumerate(_FACE_STEPS)
            J = I .+ e
            inside(J) || continue
            m = id[J...]
            if m != 0
                nb[f,n] = m
                continue
            end
            pJ = _voxel_point(g, J)
            (g[J...] < 0 || !region(pJ)) && continue
            law = law_at(pJ, J)
            law == 0 && continue
            1 <= law <= length(laws) || throw(BoundsError(laws, law))
            # Across the wall, use the crossed edge itself: central differences
            # cancel in a slit or a wall one voxel wide.
            grad = ntuple(3) do a
                e[a] != 0 && return 4 * (sdf(J) - sdf(I)) * e[a]
                u = ntuple(b -> Int(a == b), 3)
                sdf(J .+ u) - sdf(J .- u) + sdf(I .+ u) - sdf(I .- u)
            end
            c = abs(sum(grad .* e)) / (hypot(grad...) + 1e-9)
            c > 0 || continue
            d = clamp(-Float64(g[I...]), 0.05dx, dx)
            push!(faces, (n=Int32(n), law=Int32(law), open=Int32.(J), d_m=1e-3d, A_m2=c*h_m^2))
        end
    end
    isempty(faces) && throw(ArgumentError("no convective wall: the steady problem is singular"))

    comp, n_comp = _conduction_components(nb)
    anchored = falses(n_comp)
    for w in faces
        anchored[comp[w.n]] = true
    end

    K = k_W_mK * h_m
    base = [K * count(!=(0), @view nb[:,n]) for n in 1:N]
    diag = similar(base); b = similar(base)
    T = fill(Float64(T0_K), N)
    Tw = fill(Float64(T0_K), length(faces))
    if start !== nothing
        start.n_solid == N && length(start.walls) == length(faces) ||
            throw(DimensionMismatch("start must come from the same grid, region and walls"))
        for n in 1:N
            v = start.T[Int.(voxels[n])...]
            isnan(v) || (T[n] = v)
        end
        Tw .= getfield.(start.walls, :T_K)
    end
    T_new = similar(Tw); heat = similar(Tw)
    net = zeros(n_comp); film = zeros(n_comp)
    balance = Inf; outer = 0; converged = false; tol = Float64(rtol)
    while outer < max_outer && !converged
        outer += 1
        copyto!(diag, base); fill!(b, 0.0)
        for (s, w) in enumerate(faces)
            law = laws[w.law]
            G = w.A_m2 / (1/_wall_value(law.h, Tw[s]) + w.d_m/k_W_mK)
            diag[w.n] += G
            b[w.n] += G * _wall_value(law.T_fluid, Tw[s])
        end
        for n in 1:N            # isolated voxel without wall: reported unanchored
            diag[n] == 0 && (diag[n] = 1.0; b[n] = T0_K)
        end
        inner, solved = _conduction_cg!(T, b, diag, nb, K, comp, n_comp; rtol=tol, maxiter=max_inner)
        fill!(net, 0.0); fill!(film, 0.0)
        for (s, w) in enumerate(faces)
            law = laws[w.law]
            G = 1 / (1/_wall_value(law.h, Tw[s]) + w.d_m/k_W_mK)
            q = (_wall_value(law.T_fluid, Tw[s]) - T[w.n]) * G
            heat[s] = q * w.A_m2
            T_new[s] = T[w.n] + q * w.d_m/k_W_mK
            net[comp[w.n]] += heat[s]
            film[comp[w.n]] += G * w.A_m2
        end
        change = maximum(s -> abs(T_new[s] - Tw[s]), eachindex(Tw))
        balance = maximum(c -> anchored[c] ? abs(net[c]) / film[c] : 0.0, 1:n_comp)
        solved && balance > T_tol_K && (tol = max(0.1tol, 1e-14))
        converged = solved && change < T_tol_K && balance < T_tol_K
        if !converged && outer < max_outer
            @. Tw += 0.7 * (T_new - Tw)
        end
        verbose && @printf("  conduction 3D %2d : %4d CG, écart paroi %.2f K, Tmax %.1f K\n",
                           outer, inner, change, maximum(T_new))
    end

    field = ScalarField(g; bg_value=NaN)
    for n in 1:N
        anchored[comp[n]] && (field[Int.(voxels[n])...] = T[n])
    end
    heat_in = sum(x -> max(x, 0.0), heat)
    heat_out = sum(x -> max(-x, 0.0), heat)
    walls = [(; solid=Int.(voxels[w.n]), open=Int.(w.open), law=Int(w.law), T_K=T_new[s],
              area_mm2=1e6w.A_m2, heat_W=heat[s]) for (s, w) in enumerate(faces)]
    (; T=field, walls, heat_in_W=heat_in, heat_out_W=heat_out,
       # A wall in equilibrium exchanges only round-off: compare with 1 tolerance.
       energy_error=abs(heat_in - heat_out) / max(heat_in, heat_out, T_tol_K * sum(film)),
       balance_K=balance, converged, iterations=outer, n_solid=N,
       n_unanchored=count(n -> !anchored[comp[n]], 1:N))
end

"""
    WallTemperature(result)

Surface temperature of a `solve_solid_conduction` result, evaluated at the
vertices of `extract_mesh` with `sparse_sample(w, p)`. A vertex lies on a grid
edge: it takes the wall temperature of the face crossed by that edge, the metal
temperature on an adiabatic wall, and the linear interpolation between two
metal voxels on a cut. `NaN` where no solved metal is adjacent.
"""
struct WallTemperature
    T::ScalarField
    faces::Dict{NTuple{2,NTuple{3,Int}},Float64}
end
WallTemperature(result::NamedTuple) =
    WallTemperature(result.T, Dict((w.solid, w.open) => w.T_K for w in result.walls))

_check_field_grid(w::WallTemperature, g::SparseGrid) = _check_field_grid(w.T, g)

function _edge_temperature(w::WallTemperature, I, J, t)
    f = w.T
    all(a -> 1 <= I[a] <= f.dims[a] && 1 <= J[a] <= f.dims[a], 1:3) || return NaN
    TI, TJ = f[I...], f[J...]
    isnan(TI) && isnan(TJ) && return NaN
    isnan(TJ) && return get(w.faces, (I, J), TI)
    isnan(TI) && return get(w.faces, (J, I), TJ)
    (1 - t) * TI + t * TJ
end

function sparse_sample(w::WallTemperature, p::Vec3)
    f = w.T
    cell = map(_field_axis, (f.xs, f.ys, f.zs), Tuple(p))
    I0 = map(first, cell); t = map(c -> c[2], cell)
    near = map((i, u) -> i + (u > 0.5), I0, t)
    a = argmax(map(u -> abs(u - round(u)), t))
    e = ntuple(b -> Int(a == b), 3)
    lo = ntuple(b -> b == a ? I0[b] : near[b], 3)
    v = _edge_temperature(w, lo, lo .+ e, t[a])
    isnan(v) || return v
    # On a grid node (Float32 rounding of the coordinates), use the metal edges ending
    # there. Anywhere else no solved metal is adjacent.
    abs(t[a] - round(t[a])) < 1e-3 || return NaN
    s = 0.0; n = 0
    for d in _FACE_STEPS
        v = _edge_temperature(w, near, near .+ d, 0.0)
        isnan(v) || (s += v; n += 1)
    end
    n == 0 ? NaN : s / n
end

"""
    conduction_hotspots(result, g; limit_K, count=5, separation_mm=10)

Hottest wall points of a `solve_solid_conduction` result, at least
`separation_mm` apart, and the wall area above `limit_K` [mm²].
Returns `(; T_max_K, over_mm2, spots)` with `spots = [(; T_K, point, law)]`.
"""
function conduction_hotspots(result, g::SparseGrid; limit_K::Real, count::Int=5,
                             separation_mm::Real=10, select=Returns(true))
    walls = filter(select, result.walls)
    isempty(walls) && throw(ArgumentError("no wall face selected"))
    sort!(walls; by=w -> -w.T_K)
    spots = NamedTuple{(:T_K,:point,:law),Tuple{Float64,Vec3,Int}}[]
    for w in walls
        length(spots) == count && break
        p = _voxel_point(g, w.open)
        all(s -> norm(s.point - p) >= separation_mm, spots) || continue
        push!(spots, (T_K=w.T_K, point=p, law=w.law))
    end
    (; T_max_K=first(walls).T_K,
       over_mm2=sum(w -> w.T_K > limit_K ? w.area_mm2 : 0.0, walls), spots)
end
