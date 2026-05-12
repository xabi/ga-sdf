# demo_helix.jl — Tube hélicoïdal creusé dans un cylindre
#
#   include("examples/demo_helix.jl")
#   demo_helix()

using GaSdf

function demo_helix(; resolution=0.3f0, margin=0.1f0)
    # Profil radial paramétrique
    r_base = 10f0
    r_amp  = 5f0
    h_sol  = 40f0
    # Superposition de fréquences + étranglement central
    t(z) = z / h_sol
    r_wall(z) = r_base + r_amp * (0.5f0 * sin(2f0 * Float32(π) * t(z)) +
                                   0.3f0 * sin(6f0 * Float32(π) * t(z) + 1f0) +
                                   0.2f0 * cos(10f0 * Float32(π) * t(z))) *
                         (1f0 - 0.4f0 * exp(-((t(z) - 0.5f0) / 0.15f0)^2))

    # Solide de révolution
    solid = p -> begin
        r_xy = sqrt(p[1]^2 + p[2]^2)
        z    = clamp(p[3], 0f0, h_sol)
        max(r_xy - r_wall(z), -p[3], p[3] - h_sol)
    end

    # Hélice via screw_motors : rayon = r_wall(z) - 2mm
    n_pts  = 820
    turns  = 10.0
    offset = 1.0f0
    Π_a, Π_b = pga_zaxis()
    dθ = Float32(2π * turns / n_pts)
    dz = Float32(h_sol / n_pts)
    motors = screw_motors(Vec3(r_wall(0f0) - offset, 0f0, 0f0), n_pts, Π_a, Π_b, dθ, dz,
                          k -> r_wall(k * dz) - offset)
    # 2 hélices à 180° l'une de l'autre
    all_motors = radial_motors(motors, 1, Π_a, Π_b)
    all_frames = Vector{Motor}[ms for ms in all_motors]
    prof   = profile_circle(1.5f0)   # canal r=1.5mm

    # Voxeliser le solide
    r_max = r_base + r_amp + 1f0
    bmin = Vec3(-r_max, -r_max, -1f0)
    bmax = Vec3( r_max,  r_max, h_sol + 1f0)
    solid_grid, xs, ys, zs = voxelize(solid, bmin, bmax, resolution)
    ch_grid = fill(1f0, size(solid_grid))

    # Creuser chaque hélice séparément, puis XOR (garder le solide aux intersections)
    ch1 = fill(1f0, size(solid_grid))
    ch2 = fill(1f0, size(solid_grid))
    s1  = copy(solid_grid)
    s2  = copy(solid_grid)
    carve_sdf_local!(s1, ch1, xs, ys, zs, [all_frames[1]], prof, 2f0; clip_sdf=solid)
    carve_sdf_local!(s2, ch2, xs, ys, zs, [all_frames[2]], prof, 2f0; clip_sdf=solid)

    # Grilles de proximité : profil élargi de `margin` pour détecter les zones proches
    prof_wide = profile_circle(1.5f0 + margin)
    rb_wide   = 2f0 + margin
    prox1 = fill(1f0, size(solid_grid))
    prox2 = fill(1f0, size(solid_grid))
    s_tmp = copy(solid_grid)
    carve_sdf_local!(copy(s_tmp), prox1, xs, ys, zs, [all_frames[1]], prof_wide, rb_wide)
    carve_sdf_local!(copy(s_tmp), prox2, xs, ys, zs, [all_frames[2]], prof_wide, rb_wide)

    ch_grid = fill(1f0, size(solid_grid))
    for i in eachindex(solid_grid)
        in1   = ch1[i] < 0f0     # dans le canal 1
        in2   = ch2[i] < 0f0     # dans le canal 2
        near1 = prox1[i] < 0f0   # proche du canal 1 (élargi)
        near2 = prox2[i] < 0f0   # proche du canal 2 (élargi)
        if in1 && !near2          # canal 1, loin du canal 2
            solid_grid[i] = s1[i]
            ch_grid[i]    = ch1[i]
        elseif in2 && !near1      # canal 2, loin du canal 1
            solid_grid[i] = s2[i]
            ch_grid[i]    = ch2[i]
        end
    end

    # Export
    mkpath("output")
    export_stl(solid_grid, xs, ys, zs, "output/demo_helix_solid.stl")
    export_stl(ch_grid,    xs, ys, zs, "output/demo_helix_channel.stl")
end
