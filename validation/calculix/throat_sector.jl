include("copper_throat.jl")
include("throat_loop.jl")

# One CH4 channel and its two half ribs over the whole hot zone of the throat,
# repeated 64 times around the axis by cyclic symmetry. The wall temperature is
# computed on the same C3D10 mesh with the films of the sizing. The back of the wall
# follows the quarter spike model. No film factor, no strain carried over from
# a slice: the conduction and the load transfer to the neighbours are 3D.
module ThroatSector
using GaSdf, LinearAlgebra, Printf, StaticArrays, Statistics
import ..ThroatRestraint, ..CopperThroat, ..ThroatLoop
const T0 = ThroatRestraint.T0
const DEPTH = 4.0 # mm behind the skin. The metal is continuous there, at a rib or at a bay.

# ---------------------------------------------------------------- geometry

lerp(xs, ys, x) = GaSdf._lin(xs, ys, x)

"""Channel centreline and wall contour as functions of the arc length of the contour."""
function frame(a; z_mm=(-5.0, 15.0))
    p = a.spec
    zs = collect(range(z_mm[1] - 3, z_mm[2] + 3; step=0.02))
    # The contour is a table with straight segments: smooth it over 0.35 mm, or the wall
    # normals would jump from one segment to the next.
    v, σ = -1.4:0.02:1.4, 0.35
    kernel = exp.(-(v ./ σ) .^ 2 ./ 2) ./ sum(exp.(-(v ./ σ) .^ 2 ./ 2))
    wall = [Float64(GaSdf._aerospike_spike_r(a, z)) for z in first(zs)+first(v):0.02:last(zs)+last(v)+0.01]
    R = [dot(kernel, @view wall[i:i+length(v)-1]) for i in eachindex(zs)]
    slope = [dot(kernel, v .* @view(wall[i:i+length(v)-1])) / σ^2 for i in eachindex(zs)]
    s = [0; cumsum(hypot.(diff(R), diff(zs)))]
    t = [Float64(GaSdf._aerospike_spike_t_hot(a, p, z)) for z in zs]
    rc = [Float64(GaSdf._aerospike_spike_ch_r(a, p, z)) for z in zs]
    α = atan.(slope)
    r_axis, z_axis = R .- (t .+ rc) .* cos.(α), zs .+ (t .+ rc) .* sin.(α)
    # The builder reads the helix angle at the height of the channel, not of the skin.
    β = [Float64(GaSdf._aerospike_spike_helix_deg(a, p, z)) for z in z_axis]
    middle(q) = (q[1:end-1] .+ q[2:end]) ./ 2
    θ = [0; cumsum(tand.(middle(β)) ./ middle(r_axis) .* hypot.(diff(r_axis), diff(z_axis)))]
    # The wall normals of the 4 mm throat round meet 4 mm deep. Behind the channels, follow
    # a smoother direction so that the mesh lines do not cross.
    turn = atan.(slope)
    soft = map(s) do x
        near = searchsortedfirst(s, x - 12):20:searchsortedlast(s, x + 12)
        w = [exp(-((s[i] - x) / 4)^2 / 2) for i in near]
        dot(w, turn[near]) / sum(w)
    end
    (; a, N=p.n_channels, zs, s, R, slope, soft, θ, t, rc, β, r_axis, z_axis,
       s0=lerp(zs, s, z_mm[1]), s1=lerp(zs, s, z_mm[2]))
end

"""Section across the channel at arc length s: half pitch W, wall t, bore r."""
function section(f, s)
    z = lerp(f.s, f.zs, s)
    t, r, β, m = (lerp(f.zs, q, z) for q in (f.t, f.rc, f.β, f.slope))
    R = lerp(f.zs, f.R, z)
    k = hypot(1, m)
    W = π * (R - (t + r) / k) / f.N * cosd(β)
    (; z, t, r, β, m, R, W, k, θ=lerp(f.zs, f.θ, z), soft=lerp(f.zs, f.soft, z))
end

"""Radius and height at depth y below the skin of a section. Down to the bottom of the
channel the line is the wall normal, then it turns to the smooth direction within 0.3 mm."""
function below(c, y)
    y0, bend = c.t + 2c.r, 0.3
    α, turn = atan(c.m), c.soft - atan(c.m)
    u = min(y, y0)
    r, z = c.R - u * cos(α), c.z + u * sin(α)
    y > y0 || return r, z
    steps = 8
    dv = (y - y0) / steps
    for i in 1:steps
        a = α + turn * min(1.0, (i - 0.5) * dv / bend)
        r -= dv * cos(a); z += dv * sin(a)
    end
    r, z
end

"""Channel axis at the station s of the skin: centre, bore radius and square directions."""
function axis(f, s)
    at(s) = (z = lerp(f.s, f.zs, s); r = lerp(f.zs, f.r_axis, z); θ = lerp(f.zs, f.θ, z);
             SVector(r * cos(θ), r * sin(θ), lerp(f.zs, f.z_axis, z)))
    along = normalize(at(s + 0.05) - at(s - 0.05))
    c = section(f, s)
    n = SVector(-cos(c.θ), -sin(c.θ), c.m) / c.k
    inward = normalize(n - dot(n, along) * along)
    across = cross(along, inward)
    dot(across, SVector(-sin(c.θ), cos(c.θ), 0.0)) < 0 && (across = -across)
    (; center=at(s), r=c.r, along, inward, across)
end

"""Contour of a full pitch, corner first at the hot rib edge x = -W: hot face, right
rib plane, back, left rib plane. `u` counts cells, n per half width."""
function contour(u, n, W)
    u = mod(u, 8n)
    u <= 2n && return SVector(-W + W * u / n, 0.0)
    u <= 4n && return SVector(W, DEPTH * side((u - 2n) / 2n))
    u <= 6n && return SVector(W - W * (u - 4n) / n, DEPTH)
    SVector(-W, DEPTH * side((8n - u) / 2n))
end
side(q) = q * (0.55 + 0.45q) # finer near the hot face

"""C3D10 mesh of one pitch: polar around the bore, swept along the helix. Sections are
tilted by `m` stations across a pitch to stay square to the channel, so the two
rib planes still match node to node."""
function sector_mesh(f; n=3, nr=4, ds=0.5, m=nothing)
    L = f.s1 - f.s0
    nz = round(Int, L / ds)
    mid = section(f, lerp(f.zs, f.s, 4.5))
    m = something(m, round(Int, 2mid.W * sind(mid.β) / (L / nz)))
    nc = 8n
    # Doubled integer coordinates (i, j, k) also address the mid-edge nodes.
    function point(I)
        u, v, k = I[1] / 2, I[2] / 2, I[3] / 2
        w = (exp(0.8v / nr) - 1) / (exp(0.8) - 1)
        # Outer contour: skin, back or rib plane, tilted by the place x across the pitch.
        x, y = contour(u, n, 1.0)
        s = f.s0 + (k - m * x / 2) * L / nz
        c = section(f, s)
        r, z = below(c, y)
        θ = c.θ + x * π / f.N
        outer = SVector(r * cos(θ), r * sin(θ), z)
        # Bore: a true circle around the 3D centreline, square to it. The centreline bends
        # with a 2.3 mm radius at the throat, so a flat section would not give a round tube.
        s_axis = f.s0 + k * L / nz
        o = axis(f, s_axis)
        d = outer - o.center
        across, inward = dot(d, o.across), dot(d, o.inward)
        arc = o.center + o.r / hypot(across, inward) * (across * o.across + inward * o.inward)
        arc + w * (outer - arc), (; s=(1 - w) * s_axis + w * s, x, y)
    end
    ids = Dict{NTuple{3,Int},Int}()
    nodes, keys = SVector{3,Float64}[], NTuple{3,Int}[]
    at = @NamedTuple{s::Float64, x::Float64, y::Float64}[]
    wrap(I) = (mod(I[1], 2nc), I[2], I[3])
    function node(I)
        J = wrap(I)
        get!(ids, J) do
            q, place = point(J)
            push!(nodes, q); push!(keys, J); push!(at, place)
            length(nodes)
        end
    end
    elements = NTuple{10,Int}[]
    for k in 0:nz-1, j in 0:nr-1, i in 0:nc-1
        left = i < n || i >= 5n # mirrored diagonals: the rib planes and x = 0 conform
        for perm in ((1,2,3), (2,3,1), (3,1,2), (1,3,2), (3,2,1), (2,1,3))
            b = [0, 0, 0]
            corner() = (2(left ? i + 1 - b[1] : i + b[1]), 2(j + b[2]), 2(k + b[3]))
            c = [corner()]
            for ax in perm
                b[ax] = 1
                push!(c, corner())
            end
            GaSdf._tet_det(Tuple(first(point(wrap(q))) for q in c)) < 0 && ((c[3], c[4]) = (c[4], c[3]))
            mids = map(((p, q),) -> (c[p] .+ c[q]) .÷ 2, GaSdf._TET_EDGES)
            push!(elements, (map(node, Tuple(c))..., map(node, mids)...))
        end
    end
    seen = Dict{NTuple{3,Int},Tuple{Int,Int}}()
    for (e, el) in enumerate(elements), (side, F) in enumerate(GaSdf._TET_FACES)
        q = Tuple(sort(SVector(map(i -> el[i], F))))
        haskey(seen, q) ? delete!(seen, q) : (seen[q] = (e, side))
    end
    boundary = sort!(collect(values(seen)))
    pts(e) = map(i -> nodes[i], e)
    # Jacobian at the corners and at the points used by CalculiX, against the mean of the element.
    checks = [ThroatRestraint.ThroatSlice.GAUSS...; [ntuple(j -> i == j ? q : (1 - q) / 3, 4) for i in 1:4 for q in (1.0, 11/14, 0.5, 0.25)]]
    ratio(e) = minimum(L -> det(GaSdf._tet_gradient(pts(e), L)), checks) / 6GaSdf._tet_volume(pts(e))
    bound = minimum(ratio, elements)
    bound > 0 || error("inverted elements: ", count(e -> ratio(e) <= 0, elements), " of ", length(elements), ", worst ", bound)
    mesh = GaSdf.TetraMesh(nodes, elements, boundary, [GaSdf._tet_volume(pts(e)) for e in elements], bound, 0)
    function class(e, s)
        K = map(i -> keys[elements[e][i]], GaSdf._TET_FACES[s])
        all(q -> q[2] == 0, K) && return :bore
        all(q -> q[3] == 0, K) || all(q -> q[3] == 2nz, K) ? :end : begin
            U = map(q -> q[1], K)
            all(<=(4n), U) ? :hot : all(u -> 8n <= u <= 12n, U) ? :back : :rib
        end
    end
    faces = Dict((e, s) => class(e, s) for (e, s) in boundary)
    # Right rib plane (u, k) matches the left plane (k - m): same place, one pitch on.
    ties = Tuple{Int,Int}[]
    for (I, id) in ids
        I[2] == 2nr && 4n <= I[1] <= 8n || continue
        J = (mod(2nc - (I[1] - 4n), 2nc), I[2], I[3] - 2m)
        other = get(ids, J, 0)
        other == 0 && continue
        gap = norm(rotate(nodes[other], 2π / f.N) - nodes[id])
        gap < 1e-9 || error("rib planes do not match: $gap mm at $I")
        push!(ties, (id, other))
    end
    back = Set(id for (I, id) in ids if I[2] == 2nr && 8n <= I[1] <= 12n)
    (; mesh, faces, ties, back, keys, at, n, nr, nz, m, frame=f)
end
rotate(p, φ) = SVector(p[1] * cos(φ) - p[2] * sin(φ), p[1] * sin(φ) + p[2] * cos(φ), p[3])

# ---------------------------------------------------------------- temperature

"""Steady conduction on the mesh. Films are updated from the wall temperature of each face."""
function temperature(g, a; hot_scale=1.0, passes=12, film_at=:skin)
    p, mesh = a.spec, g.mesh
    c_star = p.p_c_Pa * a.A_throat_mm2 * 1e-6 / a.m_dot_tot_kg_s
    mach, area = GaSdf._aerospike_spike_mach(a, p), GaSdf._aerospike_subsonic_area(a, true)
    prof = a.cooling.fuel_up.profile
    order = sortperm(prof; by=s -> s.z_mm)
    zp = [prof[i].z_mm for i in order]
    along(key) = z -> lerp(zp, [Float64(getproperty(prof[i], key)) for i in order], z)
    hc0 = let q = [prof[i].h_c / prof[i].jh_factor for i in order]; z -> lerp(zp, q, z) end
    Tc, pc = along(:T_cool_K), along(:p_Pa)
    wet = [(e, s, g.faces[(e, s)]) for (e, s) in mesh.boundary if g.faces[(e, s)] in (:hot, :bore)]
    mids(e, s) = [mesh.elements[e][4+k] for (k, (i, j)) in enumerate(GaSdf._TET_EDGES)
                  if i in GaSdf._TET_FACES[s] && j in GaSdf._TET_FACES[s]]
    info = map(wet) do (e, s, kind)
        m = mids(e, s)
        q = sum(mesh.nodes_mm[m]) / 3
        z = q[3]
        kind == :hot && return (; e, s, kind, m, z, gas=GaSdf._aerospike_gas_state(a, p, mach, area, z, true), h0=0.0, T=0.0, p=0.0)
        # Sizing stations are given at the height of the skin.
        zw = film_at == :skin ? lerp(g.frame.s, g.frame.zs, mean(g.at[i].s for i in m)) : z
        (; e, s, kind, m, z, gas=nothing, h0=hc0(zw), T=Tc(zw), p=pc(zw))
    end
    T = fill(600.0, length(mesh.nodes_mm))
    change = Inf
    for pass in 1:passes
        films = map(info) do w
            Tw = mean(T[w.m])
            if w.kind == :hot
                b = GaSdf._bartz_film(p, 2a.throat_gap_mm * 1e-3, c_star, w.gas, Tw)
                (hot_scale * b[1], b[2])
            else
                (w.h0 * jackson_hall_factor(:ch4, w.p, w.T, max(Tw, w.T + 0.5)).factor, w.T)
            end
        end
        new = heat_step(g, films, info, p.λ_wall_W_mK)
        change = maximum(abs, new - T)
        T = pass == 1 ? new : 0.3T + 0.7new
        change < 0.3 && break
    end
    change < 1 || error("wall temperature did not converge: $change K")
    # Film of the skin and heat balance, for the report.
    T
end

function heat_step(g, films, info, k_W_mK)
    mesh = g.mesh
    function deck(io)
        println(io, "*HEADING\nThroat sector, steady heat, mm N K W")
        export_calculix(mesh, io)
        println(io, "*MATERIAL,NAME=CU\n*CONDUCTIVITY\n", k_W_mK * 1e-3, "\n*SOLID SECTION,ELSET=SOLID,MATERIAL=CU")
        foreach(((a, b),) -> println(io, "*EQUATION\n2\n$a, 11, 1., $b, 11, -1."), g.ties)
        println(io, "*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, 600.\n*STEP\n*HEAT TRANSFER,STEADY STATE\n1., 1.\n*FILM")
        for (w, (h, Tf)) in zip(info, films)
            @printf(io, "%d, F%d, %.10g, %.10g\n", w.e, w.s, Tf, h * 1e-6)
        end
        println(io, "*NODE PRINT,NSET=NALL,FREQUENCY=999999\nNT\n*END STEP")
        mesh
    end
    GaSdf._run_calculix(deck, (m, path) -> begin
        T = fill(NaN, length(m.nodes_mm))
        for l in eachline(path)
            q = split(l)
            length(q) == 2 && !isnothing(tryparse(Int, q[1])) && (T[parse(Int, q[1])] = GaSdf._ccx_number(q[2]))
        end
        all(isfinite, T) || error("incomplete temperatures")
        T
    end)
end

# ---------------------------------------------------------------- spike around the sector

"""Displacement of the metal behind the wall, from the quarter spike in front of a rib or
elsewhere (`window`, degrees). Returns hoop strain and axial displacement against skin height."""
function spike_motion(a; window=(26, 34), h=2.0, p_gas=2.0, zs=-8.0:0.5:18.0)
    alloy = copper_alloy(:cucrzr)
    model = build_aerospike_engine(a; resolution=0.4f0, verbose=false)
    r = ThroatRestraint.conduction(model)
    r.converged || error("conduction did not converge")
    b = ThroatRestraint.blocks(model.solid, r.T; h)
    mesh = ThroatRestraint.block_mesh(b)
    function wet(q)
        x, y, z = q.center_mm
        a.z_throat_in_mm < z < a.z_face_mm - 2 && abs(hypot(x, y) - GaSdf._aerospike_spike_r(a, z)) < 1.8h
    end
    s = ThroatRestraint.strains(b, mesh, alloy; m=1, p_gas, wet)
    f = frame(a; z_mm=(first(zs), last(zs)))
    θm = sum(window) / 2
    rows = map(zs) do z
        c = section(f, lerp(f.zs, f.s, z))
        P = SVector(below(c, DEPTH))
        # Local linear fit of the cylindrical displacement around the back of the wall.
        A, U, w = Vector{Float64}[], Vector{Float64}[], Float64[]
        for (i, q) in enumerate(mesh.nodes_mm)
            r = hypot(q[1], q[2]); θ = atand(q[2], q[1])
            window[1] - 2 <= θ <= window[2] + 2 || continue
            d2 = (r - P[1])^2 + (q[3] - P[2])^2
            d2 < (2.2h)^2 || continue
            er = SVector(cosd(θ), sind(θ)); u = @view s.u[:, i]
            φ = deg2rad(θ - θm)
            push!(A, [1, r - P[1], q[3] - P[2], φ])
            push!(U, [er[1] * u[1] + er[2] * u[2], -er[2] * u[1] + er[1] * u[2], u[3]])
            push!(w, exp(-d2 / h^2))
        end
        length(w) >= 12 || error("no block behind the wall at z = $z")
        M = reduce(hcat, A)'; D = Diagonal(sqrt.(w))
        x = (D * M) \ (D * reduce(hcat, U)')
        (; z, u_r=x[1, 1], hoop_r=x[1, 1] / P[1], hoop=(x[1, 1] + x[4, 2]) / P[1], u_z=x[1, 3])
    end
    rows
end

# ---------------------------------------------------------------- mechanics

"""Mechanical case. The back follows the radial and axial `motion` of the spike. In front of
a rib the metal also opens or closes along the hoop (`gap` = hoop strain - u_r / r, nearly
constant over the throat): the sector carries it as u_θ = gap r θ, a constant jump from
one pitch to the next, without touching u_r. The 2 MPa of the gas are ignored."""
function setup(a, motion; T_max_K=Inf, n=3, nr=4, ds=0.5, z_mm=(-5.0, 15.0), hot_scale=1.0)
    g = sector_mesh(frame(a; z_mm); n, nr, ds)
    T = temperature(g, a; hot_scale)
    peak = maximum(T)
    mesh = g.mesh
    zq = [r.z for r in motion]
    ur_r, uz = [r.hoop_r for r in motion], [r.u_z for r in motion]
    issorted(zq) && first(zq) <= 2 && last(zq) >= 8 || error("the spike motion does not cover the throat")
    gap = mean(lerp(zq, [r.hoop - r.hoop_r for r in motion], z) for z in 2:0.5:8)
    f = g.frame
    θ0 = lerp(f.zs, f.θ, 4.5)
    u_back = Dict(id => begin
        q = mesh.nodes_mm[id]
        z = lerp(f.s, f.zs, g.at[id].s)
        e = lerp(zq, ur_r, z)
        turn = gap * (lerp(f.zs, f.θ, z) + g.at[id].x * π / f.N - θ0)
        SVector(q[1] * e - q[2] * turn, q[2] * e + q[1] * turn, lerp(zq, uz, z))
    end for id in g.back)
    held = Set(mesh.nodes_mm[id] for id in g.back)
    fixed(p) = p in held ? (true, true, true) : (false, false, false)
    prescribed_mm(i, id, k) = isodd(i) ? u_back[id][k] : 0.0
    prof = a.cooling.fuel_up.profile
    order = sortperm(prof; by=s -> s.z_mm)
    p_net = z -> lerp([prof[i].z_mm for i in order], [prof[i].p_Pa * 1e-6 for i in order], z)
    station(q) = lerp(f.s, f.zs, mean(g.at[mesh.elements[q.element][k]].s for k in GaSdf._TET_FACES[q.side]))
    pressure(i, q) = isodd(i) && g.faces[(q.element, q.side)] == :bore ? p_net(station(q)) : 0.0
    (; g, mesh, gap, T=min.(T, T_max_K), T_peak=peak, fixed, prescribed_mm, pressure, w=ThroatRestraint.ThroatSlice.weights(mesh))
end

"""Cyclic symmetry: a rib plane moves like the other one, turned by one pitch, plus the hoop
jump. An extra node scales the jump: its first displacement is 1 hot and 0 cold."""
function write_ties(io, g, gap)
    c, s = cos(2π / g.frame.N), sin(2π / g.frame.N)
    jump = length(g.mesh.nodes_mm) + 1
    println(io, "*NODE,NSET=JUMP\n$jump, 0., 0., 0.")
    for (a, b) in g.ties
        a in g.back && continue
        q = g.mesh.nodes_mm[a] .* gap .* 2π ./ g.frame.N
        @printf(io, "*EQUATION\n4\n%d, 1, 1., %d, 1, %.12g, %d, 2, %.12g, %d, 1, %.12g\n", a, b, -c, b, s, jump, q[2])
        @printf(io, "*EQUATION\n4\n%d, 2, 1., %d, 1, %.12g, %d, 2, %.12g, %d, 1, %.12g\n", a, b, -s, b, -c, jump, -q[1])
        @printf(io, "*EQUATION\n2\n%d, 3, 1., %d, 3, -1.\n", a, b)
    end
    println(io, "*BOUNDARY\n$jump, 1, 3")
end

function deck_text(c, temperatures_K; substeps)
    alloy = copper_alloy(:cucrzr)
    text = sprint() do b
        GaSdf.export_calculix_cycles(c.mesh, b; alloy.E_MPa, alloy.nu, alpha_per_K=alloy.alpha_mean,
            reference_K=T0, plastic_curve=[(1e6, 0.)], material_temperatures_K=[T0; 298.:25.:898.],
            c.fixed, c.prescribed_mm, temperatures_K, pressure_MPa=c.pressure, substeps, mechanical_strain=true)
    end
    head, steps... = split(text, "*STEP")
    head = replace(head, "*INITIAL CONDITIONS" => sprint(write_ties, c.g, c.gap) * "*INITIAL CONDITIONS")
    jump = length(c.mesh.nodes_mm) + 1
    # `*END STEP` does not match: only the opening cards were split.
    foreach(enumerate(steps)) do (i, step)
        steps[i] = replace(step, "*TEMPERATURE\n" => "*BOUNDARY\n$jump, 1, 1, $(isodd(i) ? 1 : 0)\n*TEMPERATURE\n"; count=1)
    end
    join([head; steps], "*STEP")
end

"""Elastic response at the hot endpoint, from the stress-free state."""
elastic(c) = only(GaSdf._run_calculix(io -> (print(io, deck_text(c, Any[c.T]; substeps=1)); c.mesh),
    (m, p) -> GaSdf.read_calculix_cycles(m, p; n_steps=1, mechanical_strain=true)))

function history(c, phase; cycles, substeps, output_base=nothing)
    save(ext) = isnothing(output_base) ? nothing : output_base * ext
    function write_input(io)
        CopperThroat.copper_deck(io, deck_text(c, repeat(Any[c.T, T0], cycles); substeps), phase, copper_alloy(:cucrzr))
        c.mesh
    end
    GaSdf._run_calculix(write_input, (m, p) -> CopperThroat.read_states(m, p; n_steps=2cycles); save_inp=save(".inp"))
end

"""Position of every integration point in the wall: height z of the nearest skin point,
depth y below it, place x from the channel (0) to the rib planes (-1, 1)."""
function places(c)
    f = c.g.frame
    map(CartesianIndices((4, length(c.mesh.elements)))) do I
        L, el = ThroatRestraint.ThroatSlice.GAUSS[I[1]], c.mesh.elements[I[2]]
        q = GaSdf._tet_interpolate(map(i -> c.mesh.nodes_mm[i], el), L)
        r = hypot(q[1], q[2])
        d2, i = findmin(i -> (f.R[i] - r)^2 + (f.zs[i] - q[3])^2, eachindex(f.zs))
        (; z=f.zs[i], y=sqrt(d2), x=rem2pi(atan(q[2], q[1]) - f.θ[i], RoundNearest) * f.N / π)
    end
end

"""Points of the hot zone, away from the cut ends and the imposed back: the skin (first
0.3 mm), the first layer of elements around the bore, and everything down to 3 mm."""
function zones(c, at=places(c); z_mm=(0.0, 10.0))
    # Layers of the mesh against the bore: the first one is 0.1 to 0.3 mm thick.
    first_layer(I) = minimum(i -> c.g.keys[i][2], c.mesh.elements[(I - 1) ÷ 4 + 1]) == 0
    inside = [I for I in eachindex(at) if z_mm[1] < at[I].z < z_mm[2] && at[I].y < 3]
    (; all=inside, skin=filter(I -> at[I].y < 0.3, inside), bore=filter(first_layer, inside))
end

"""Largest drift and swing of cycle i among the points `keep`, in %."""
function report(c, r, i, keep, at)
    ep = r.ep
    hot, cold = 2i - 1, 2i
    before(I) = i == 1 ? zeros(6) : ep[:, I, cold-2]
    drift = [CopperThroat.equivalent(ep[:, I, cold] .- before(I)) for I in CartesianIndices(at)[keep]]
    swing = [CopperThroat.equivalent(ep[:, I, cold] .- ep[:, I, hot]) for I in CartesianIndices(at)[keep]]
    w = c.w[keep]
    j, d = argmax(swing), argmax(drift)
    (; drift=100drift[d], swing=100swing[j], vol_swing=sum(w[swing .> 1e-4]; init=0.0),
       swing_z=at[keep[j]].z, swing_y=at[keep[j]].y, swing_x=at[keep[j]].x)
end

"""Elastic mechanical strain of the hot state, equivalent (deviatoric), in %."""
function elastic_strain(r, keep)
    m = reshape(r.mechanical_strain, 6, :)
    maximum(keep) do I
        e = m[1:3, I] .- sum(m[1:3, I]) / 3
        100sqrt(2/3 * (sum(abs2, e) + 2sum(abs2, m[4:6, I])))
    end
end
end
