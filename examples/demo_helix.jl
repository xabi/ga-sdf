# demo_helix.jl — Counter-rotating helical wall cooling on spike
#
#   include("examples/demo_helix.jl")
#   demo_helix()

using GaSdf

function demo_helix(; resolution=0.3f0, wall_mm=0.2f0,
                      t_outer=0.5f0, t_channel=1.0f0, t_mid=0.3f0, t_channel2=1.0f0,
                      t_inner=0.5f0, n_channels=2, turns=10.0, uturn_k=2.0f0)
    # Spike complet (Angelino MOC + body) — 10kN LOX/RP1
    params = GaSdf.size_aerospike(10_000.0, 5e6)
    geo    = spike_setup(params)
    z_lo   = -geo.L_spike
    z_hi   = Float32(geo.h_base)
    h_sol  = z_hi - z_lo

    # r_wall(z) via le profile_fn du spike
    r_wall(z::Float32) = Float32(geo.profile_fn(Float64(z)))

    # Enveloppe extérieure = SDF du spike complet
    solid_outer = geo.spike_sdf

    # Offsets radiaux cumulés
    d_layer1 = t_outer + t_channel
    d_mid    = d_layer1 + t_mid
    d_layer2 = d_mid + t_channel2
    d_void   = d_layer2 + t_inner

    # ── Hélices via helix_wall_motors ────────────────────────────
    offset1 = t_outer + t_channel / 2f0
    offset2 = d_mid + t_channel2 / 2f0
    all_frames  = helix_wall_motors(z_lo, z_hi, n_channels,  turns, r_wall, offset1)
    all_frames2 = helix_wall_motors(z_lo, z_hi, n_channels, -turns, r_wall, offset2)

    prof_wall  = profile_rect(t_channel,  wall_mm)
    prof_wall2 = profile_rect(t_channel2, wall_mm)

    # ── Voxeliser l'enveloppe ────────────────────────────────────
    outer_grid, xs, ys, zs = voxelize(solid_outer, geo.bbox_min, geo.bbox_max, resolution; sparse=false)
    nx, ny, nz = size(outer_grid)

    # ── Peindre les murs via paint_helix_walls! ──────────────────
    rb1 = t_channel / 2f0 + 1f0
    rb2 = t_channel2 / 2f0 + 1f0
    wall_grids  = paint_helix_walls!(xs, ys, zs, all_frames,  prof_wall,  rb1)
    wall_grids2 = paint_helix_walls!(xs, ys, zs, all_frames2, prof_wall2, rb2)

    # ── Assembler ────────────────────────────────────────────────
    solid_grid = fill(1f0, size(outer_grid))
    ch_grid    = fill(1f0, size(outer_grid))
    # U-turn height = uturn_k × gap between walls at throat
    R_throat = geo.R_throat
    gap_mm = Float32(2π * Float64(R_throat) / n_channels) - wall_mm
    z_ut = z_lo + uturn_k * gap_mm

    for k in 1:nz, j in 1:ny, i in 1:nx
        s_out = outer_grid[i,j,k]
        r_xy  = sqrt(xs[i]^2 + ys[j]^2)
        z     = clamp(zs[k], z_lo, z_hi)
        rw    = r_wall(z)
        z_cap_lo = -(zs[k] - z_lo)
        z_cap_hi = zs[k] - z_hi

        # SDF surfaces intermédiaires
        s_skin   = max(r_xy - (rw - t_outer),  z_cap_lo, z_cap_hi)
        s_layer1 = max(r_xy - (rw - d_layer1), z_cap_lo, z_cap_hi)
        s_mid_lo = max(r_xy - (rw - d_mid),    z_cap_lo, z_cap_hi)
        s_layer2 = max(r_xy - (rw - d_layer2), z_cap_lo, z_cap_hi)
        s_voi    = max(r_xy - (rw - d_void),   z_cap_lo, z_cap_hi)

        skin_outer = max(s_out, -s_skin)
        skin_inner = max(s_layer2, -s_voi)

        # Union murs par couche
        w1 = wall_grids[1][i,j,k]
        for c in 2:n_channels
            w1 = min(w1, wall_grids[c][i,j,k])
        end
        w2 = wall_grids2[1][i,j,k]
        for c in 2:n_channels
            w2 = min(w2, wall_grids2[c][i,j,k])
        end

        if z < z_ut
            # U-turn : 2 couches fusionnées + bouchon
            z_cap_pos = z_lo + 0.5f0 * (z_ut - z_lo)
            cap = max(-(zs[k] - (z_cap_pos - t_outer)), zs[k] - z_cap_pos)
            cap_clipped = max(cap, s_out, -s_voi)
            walls_clipped = max(min(w1, w2), s_out, -s_voi)
            solid_grid[i,j,k] = min(skin_outer, skin_inner, walls_clipped, cap_clipped)
            ch_grid[i,j,k]    = min(w1, w2)
        else
            skin_mid    = max(s_layer1, -s_mid_lo)
            w1_clipped  = max(w1, s_out, -s_layer1)
            w2_clipped  = max(w2, s_mid_lo, -s_layer2)
            solid_grid[i,j,k] = min(skin_outer, skin_mid, skin_inner, w1_clipped, w2_clipped)
            ch_grid[i,j,k]    = min(w1, w2)
        end
    end

    # Export
    mkpath("output")
    export_stl(solid_grid, xs, ys, zs, "output/demo_helix_solid.stl")
    export_stl(ch_grid,    xs, ys, zs, "output/demo_helix_channel.stl")
end
