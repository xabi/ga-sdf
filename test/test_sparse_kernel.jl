using Test
using LinearAlgebra
using GaSdf

@testset "SparseGrid PicoGK Kernel & Lattice" begin
    res = 0.5f0
    bmin = Vec3(-20f0, -20f0, -20f0)
    bmax = Vec3( 20f0,  20f0,  20f0)
    dom = make_grid(bmin, bmax, res)

    # 1. Exact sphere volume, bbox, sample & normal
    R = 10f0
    g_sph = voxelize_on(p -> sdf_sphere(p, R), dom)
    vol_exact = 4.0 / 3.0 * π * R^3
    vol_got   = sparse_volume_mm3(g_sph)
    @test abs(vol_got - vol_exact) / vol_exact < 0.03

    lo, hi = sparse_bbox(g_sph)
    @test all(abs.(lo .- Vec3(-R, -R, -R)) .<= res)
    @test all(abs.(hi .- Vec3( R,  R,  R)) .<= res)

    @test abs(sparse_sample(g_sph, Vec3(R, 0f0, 0f0))) < 0.25f0
    n_x = sparse_normal(g_sph, Vec3(R, 0f0, 0f0))
    @test norm(n_x - Vec3(1f0, 0f0, 0f0)) < 0.05f0

    # 2. Booleans: union, intersect, subtract (exact match vs dense + volume identities)
    g_box = voxelize_on(p -> sdf_box(p - Vec3(6.1f0, 0.1f0, 0.1f0), Vec3(5.8f0, 5.8f0, 5.8f0)), dom)

    g_union = sparse_union(g_sph, g_box)
    g_inter = sparse_intersect(g_sph, g_box)
    g_sub   = sparse_subtract(g_sph, g_box)

    a_dense = densify(g_sph); b_dense = densify(g_box)
    @test densify(g_union) == min.(a_dense, b_dense)
    @test densify(g_inter) == max.(a_dense, b_dense)
    @test densify(g_sub)   == max.(a_dense, .-b_dense)

    vol_u = sparse_volume_mm3(g_union)
    vol_i = sparse_volume_mm3(g_inter)
    vol_s = sparse_volume_mm3(g_sub)
    vol_b = sparse_volume_mm3(g_box)

    # Inclusion-exclusion identity: V(A ∪ B) = V(A) + V(B) - V(A ∩ B)
    @test abs(vol_u - (vol_got + vol_b - vol_i)) / vol_u < 0.01
    # Subtraction identity: V(A \ B) = V(A) - V(A ∩ B)
    @test abs(vol_s - (vol_got - vol_i)) / vol_got < 0.01

    # 3. Morphological Offset (+2mm dilation, -2mm erosion) on sphere
    g_dil = sparse_offset(g_sph, 2.0f0)
    vol_dil_exact = 4.0 / 3.0 * π * (R + 2f0)^3
    @test abs(sparse_volume_mm3(g_dil) - vol_dil_exact) / vol_dil_exact < 0.05

    g_ero = sparse_offset(g_sph, -2.0f0)
    vol_ero_exact = 4.0 / 3.0 * π * (R - 2f0)^3
    @test abs(sparse_volume_mm3(g_ero) - vol_ero_exact) / vol_ero_exact < 0.05

    # 4. Shell (inward 2mm wall thickness on R=10 sphere)
    g_sh = sparse_shell(g_sph, 2.0f0; mode=:inward)
    vol_sh_exact = 4.0 / 3.0 * π * (R^3 - (R - 2f0)^3)
    @test abs(sparse_volume_mm3(g_sh) - vol_sh_exact) / vol_sh_exact < 0.06
    # Center of hollow shell must be outside (void, > 0)
    @test sparse_sample(g_sh, Vec3(0f0, 0f0, 0f0)) > 0f0
    # Mid-wall at r = 9mm must be inside (< 0)
    @test sparse_sample(g_sh, Vec3(9f0, 0f0, 0f0)) < 0f0

    # 5. Fillet on L-shaped union (adds material in concave corner, preserves outer scale)
    g_a = voxelize_on(p -> sdf_box(p - Vec3(0f0, 0f0, 0f0), Vec3(8f0, 3f0, 3f0)), dom)
    g_b = voxelize_on(p -> sdf_box(p - Vec3(0f0, 5f0, 0f0), Vec3(3f0, 5f0, 3f0)), dom)
    g_L = sparse_union(g_a, g_b)
    g_L_fil = sparse_fillet(g_L, 2.0f0)
    # Fillet should strictly add material in the concave corner at (3.5, 3.5, 0)
    @test sparse_sample(g_L, Vec3(3.5f0, 3.5f0, 0f0)) > 0f0
    @test sparse_sample(g_L_fil, Vec3(3.5f0, 3.5f0, 0f0)) < 0f0
    @test sparse_volume_mm3(g_L_fil) > sparse_volume_mm3(g_L)

    # 6. First-class Lattice (spheres + tapered beams + polyline)
    lat = Lattice()
    add_sphere!(lat, Vec3(-8f0, 0f0, 0f0), 3.0f0)
    add_beam!(lat, Vec3(-8f0, 0f0, 0f0), Vec3(8f0, 0f0, 0f0), 3.0f0, 1.5f0)
    add_polyline!(lat, [Vec3(8f0, 0f0, 0f0), Vec3(8f0, 8f0, 0f0), Vec3(0f0, 8f0, 6f0)], 1.5f0, 1.0f0)
    g_lat = empty_like(dom; bg_value=5f0)
    rasterize_lattice!(g_lat, lat)

    @test sparse_sample(g_lat, Vec3(-8f0, 0f0, 0f0)) < -2.5f0
    @test sparse_sample(g_lat, Vec3(0f0, 0f0, 0f0)) < -1.5f0
    @test sparse_sample(g_lat, Vec3(8f0, 8f0, 0f0)) < -0.5f0
    @test sparse_sample(g_lat, Vec3(0f0, -10f0, 0f0)) > 2.0f0

    verts, tris = extract_mesh(g_lat)
    @test length(verts) > 500
    @test length(tris) > 500

    # 7. Surface area estimation (sparse_surface_area_mm2)
    area_sph_exact = 4.0 * π * R^2
    area_sph_got   = sparse_surface_area_mm2(g_sph)
    @test abs(area_sph_got - area_sph_exact) / area_sph_exact < 0.015

    # Exact parity with extract_mesh triangle sum
    mv, mt = extract_mesh(g_sph)
    area_mesh = sum(mt) do t
        v1 = Vec3(mv[Int(t[1])]); v2 = Vec3(mv[Int(t[2])]); v3 = Vec3(mv[Int(t[3])])
        0.5 * norm(cross(Float64.(v2 - v1), Float64.(v3 - v1)))
    end
    @test isapprox(area_sph_got, area_mesh; rtol = 1e-6)

    # Refinement convergence on sphere (0.5 mm -> 0.25 mm)
    dom_fine = make_grid(Vec3(-13f0, -13f0, -13f0), Vec3(13f0, 13f0, 13f0), 0.25f0)
    g_sph_fine = voxelize_on(p -> sdf_sphere(p, R), dom_fine)
    area_fine = sparse_surface_area_mm2(g_sph_fine)
    @test abs(area_fine - area_sph_exact) < abs(area_sph_got - area_sph_exact)
    @test abs(area_fine - area_sph_exact) / area_sph_exact < 0.005

    # Analytical box area: 10 × 12 × 14 mm -> 856 mm² (MC bevels sharp 90° edges by O(dx))
    g_rect = voxelize_on(p -> sdf_box(p, Vec3(5f0, 6f0, 7f0)), dom)
    area_rect_exact = 2.0 * (10.0 * 12.0 + 12.0 * 14.0 + 14.0 * 10.0)
    area_rect_got = sparse_surface_area_mm2(g_rect)
    @test abs(area_rect_got - area_rect_exact) / area_rect_exact < 0.06
    g_rect_fine = voxelize_on(p -> sdf_box(p, Vec3(5f0, 6f0, 7f0)), dom_fine)
    area_rect_fine = sparse_surface_area_mm2(g_rect_fine)
    @test abs(area_rect_fine - area_rect_exact) < abs(area_rect_got - area_rect_exact)
    @test abs(area_rect_fine - area_rect_exact) / area_rect_exact < 0.03

    # Hollow shell area = outer + inner sphere
    area_sh_exact = 4.0 * π * (R^2 + (R - 2f0)^2)
    @test abs(sparse_surface_area_mm2(g_sh) - area_sh_exact) / area_sh_exact < 0.025

    # Negated grid preserves iso=0 surface area; non-zero iso scales as (R - 2)²
    g_sph_neg = sparse_negate(g_sph)
    @test isapprox(sparse_surface_area_mm2(g_sph_neg), area_sph_got; rtol = 1e-6)
    @test abs(sparse_surface_area_mm2(g_sph; iso = -2f0) - 4.0 * π * 8.0^2) / (4.0 * π * 8.0^2) < 0.02

    # Empty & all-solid grids have zero surface area
    g_empty = empty_like(dom; bg_value = 5f0)
    g_solid = empty_like(dom; bg_value = -5f0)
    @test sparse_surface_area_mm2(g_empty) == 0.0
    @test sparse_surface_area_mm2(g_solid) == 0.0

    # Pure bg_blocks sign-flip interface (zero allocated blocks)
    g_bg_only = empty_like(dom; bg_value = 5f0)
    g_bg_only.bg_blocks[(2, 2, 2)] = -5f0
    @test sparse_surface_area_mm2(g_bg_only) > 0.0

    # 8. Raycasting (sparse_raycast)
    # Exterior axis-aligned ray from outside the grid AABB
    rc_x = sparse_raycast(g_sph, Vec3(-35f0, 0f0, 0f0), Vec3(2f0, 0f0, 0f0))
    @test rc_x.hit
    @test abs(rc_x.t - 25f0) < 0.05f0
    @test norm(rc_x.point - Vec3(-R, 0f0, 0f0)) < 0.05f0
    @test norm(rc_x.normal - Vec3(-1f0, 0f0, 0f0)) < 0.05f0
    @test abs(sparse_sample(g_sph, rc_x.point)) < 1f-3

    # Oblique ray along (-1, -1, -1) from (20, 20, 20)
    d_obl = normalize(Vec3(-1f0, -1f0, -1f0))
    o_obl = Vec3(20f0, 20f0, 20f0)
    rc_obl = sparse_raycast(g_sph, o_obl, d_obl)
    @test rc_obl.hit
    t_obl_exact = norm(o_obl) - R
    @test abs(rc_obl.t - t_obl_exact) < 0.1f0
    @test abs(norm(rc_obl.point) - R) < 0.1f0
    @test dot(rc_obl.normal, normalize(rc_obl.point)) > 0.99f0

    # Interior ray from sphere center hitting inner wall
    rc_in = sparse_raycast(g_sph, Vec3(0f0, 0f0, 0f0), Vec3(0f0, 1f0, 0f0))
    @test rc_in.hit
    @test abs(rc_in.t - R) < 0.05f0
    @test norm(rc_in.point - Vec3(0f0, R, 0f0)) < 0.05f0
    @test norm(rc_in.normal - Vec3(0f0, 1f0, 0f0)) < 0.05f0

    # Multi-hit wall thickness on 2 mm hollow shell
    o_sh = Vec3(-25f0, 0f0, 0f0)
    d_sh = Vec3(1f0, 0f0, 0f0)
    h1 = sparse_raycast(g_sh, o_sh, d_sh)
    h2 = sparse_raycast(g_sh, o_sh, d_sh; t_min = h1.t + 0.3f0)
    h3 = sparse_raycast(g_sh, o_sh, d_sh; t_min = h2.t + 0.3f0)
    h4 = sparse_raycast(g_sh, o_sh, d_sh; t_min = h3.t + 0.3f0)
    h5 = sparse_raycast(g_sh, o_sh, d_sh; t_min = h4.t + 0.3f0)
    @test h1.hit && h2.hit && h3.hit && h4.hit && !h5.hit
    @test abs((h2.t - h1.t) - 2.0f0) < 0.15f0
    @test abs((h3.t - h2.t) - 16.0f0) < 0.25f0
    @test abs((h4.t - h3.t) - 2.0f0) < 0.15f0

    # Miss cases (off-axis miss, pointing away, t_max cutoff, empty, all-solid)
    @test !sparse_raycast(g_sph, Vec3(-25f0, 15f0, 0f0), Vec3(1f0, 0f0, 0f0)).hit
    @test !sparse_raycast(g_sph, Vec3(25f0, 0f0, 0f0), Vec3(1f0, 0f0, 0f0)).hit
    @test !sparse_raycast(g_sph, Vec3(-25f0, 0f0, 0f0), Vec3(1f0, 0f0, 0f0); t_max = 10f0).hit
    @test !sparse_raycast(g_empty, Vec3(-25f0, 0f0, 0f0), Vec3(1f0, 0f0, 0f0)).hit
    @test !sparse_raycast(g_solid, Vec3(0f0, 0f0, 0f0), Vec3(1f0, 0f0, 0f0)).hit
    @test_throws ArgumentError sparse_raycast(g_sph, Vec3(0f0, 0f0, 0f0), Vec3(0f0, 0f0, 0f0))

    # Non-zero iso raycast (iso = -2 -> R = 8 mm)
    rc_iso = sparse_raycast(g_sph, Vec3(-25f0, 0f0, 0f0), Vec3(1f0, 0f0, 0f0); iso = -2f0)
    @test rc_iso.hit
    @test abs(rc_iso.t - 17f0) < 0.05f0

    # Pure bg_blocks boundary raycast in both +x and -x directions
    bc_x = g_bg_only.xs[2 * g_bg_only.block_size + 8]
    bc_y = g_bg_only.ys[2 * g_bg_only.block_size + 8]
    bc_z = g_bg_only.zs[2 * g_bg_only.block_size + 8]
    @test sparse_raycast(g_bg_only, Vec3(-19f0, bc_y, bc_z), Vec3(1f0, 0f0, 0f0)).hit
    @test sparse_raycast(g_bg_only, Vec3( 19f0, bc_y, bc_z), Vec3(-1f0, 0f0, 0f0)).hit
    @test sparse_raycast(g_bg_only, Vec3(bc_x, bc_y, bc_z), Vec3(1f0, 0f0, 0f0)).hit

    # 9. Closest point on surface (sparse_closest_point)
    # Exterior query in narrow band and far outside grid bounds
    for p_q in (Vec3(12f0, 0f0, 0f0), Vec3(30f0, 40f0, 0f0), Vec3(-15f0, 12f0, -9f0))
        cp = sparse_closest_point(g_sph, p_q)
        @test cp.found
        d_exact = norm(p_q) - R
        q_exact = R * normalize(p_q)
        @test abs(cp.distance - d_exact) < 0.08f0
        @test abs(cp.signed_distance - d_exact) < 0.08f0
        @test norm(cp.point - q_exact) < 0.12f0
        @test dot(cp.normal, normalize(p_q)) > 0.99f0
        @test abs(sparse_sample(g_sph, cp.point)) < 1f-3
    end

    # Deep interior point inside compacted flat bg_blocks
    g_sph_comp = copy(g_sph)
    sparse_compact!(g_sph_comp; min_abs = 2f0 * res)
    p_deep = Vec3(2.5f0, -1.5f0, 0.5f0)
    cp_deep = sparse_closest_point(g_sph_comp, p_deep)
    @test cp_deep.found
    d_deep_exact = R - norm(p_deep)
    @test abs(cp_deep.distance - d_deep_exact) < 0.08f0
    @test abs(cp_deep.signed_distance + d_deep_exact) < 0.08f0
    @test abs(norm(cp_deep.point) - R) < 0.05f0
    @test abs(sparse_sample(g_sph_comp, cp_deep.point)) < 1f-3
    # On finer grid (0.25 mm), concave-side tangential position tightens
    cp_deep_fine = sparse_closest_point(g_sph_fine, p_deep)
    @test cp_deep_fine.found
    @test norm(cp_deep_fine.point - R * normalize(p_deep)) < 0.15f0

    # Point on the surface
    cp_on = sparse_closest_point(g_sph, Vec3(0f0, R, 0f0))
    @test cp_on.found
    @test cp_on.distance < 0.05f0
    @test abs(cp_on.signed_distance) < 0.05f0

    # Hollow shell: inner wall vs outer wall selection + central cavity
    cp_sh_in  = sparse_closest_point(g_sh, Vec3(8.3f0, 0f0, 0f0))
    cp_sh_out = sparse_closest_point(g_sh, Vec3(9.7f0, 0f0, 0f0))
    cp_sh_cav = sparse_closest_point(g_sh, Vec3(3.0f0, 0f0, 0f0))
    @test cp_sh_in.found && cp_sh_out.found && cp_sh_cav.found
    @test abs(cp_sh_in.point[1] - 8.0f0) < 0.15f0 && cp_sh_in.signed_distance < 0f0
    @test dot(cp_sh_in.normal, Vec3(-1f0, 0f0, 0f0)) > 0.95f0
    @test abs(cp_sh_out.point[1] - 10.0f0) < 0.15f0 && cp_sh_out.signed_distance < 0f0
    @test dot(cp_sh_out.normal, Vec3(1f0, 0f0, 0f0)) > 0.95f0
    @test abs(cp_sh_cav.point[1] - 8.0f0) < 0.15f0 && cp_sh_cav.signed_distance > 0f0
    @test abs(cp_sh_cav.distance - 5.0f0) < 0.15f0

    # Two disconnected spheres across flat bg_blocks: global closest component wins
    g_two = voxelize_on(
        p -> min(sdf_sphere(p - Vec3(-10f0, 0f0, 0f0), 4f0),
                 sdf_sphere(p - Vec3( 10f0, 0f0, 0f0), 4f0)),
        dom,
    )
    cp_left  = sparse_closest_point(g_two, Vec3(-1f0, 0f0, 0f0))
    cp_right = sparse_closest_point(g_two, Vec3( 1f0, 0f0, 0f0))
    @test cp_left.found && cp_right.found
    @test norm(cp_left.point - Vec3(-6f0, 0f0, 0f0)) < 0.12f0
    @test norm(cp_right.point - Vec3( 6f0, 0f0, 0f0)) < 0.12f0

    # Un-redistanced boolean (sparse_subtract) + negated grid + non-zero iso
    cp_sub = sparse_closest_point(g_sub, Vec3(5f0, 0f0, 0f0))
    @test cp_sub.found
    @test abs(sparse_sample(g_sub, cp_sub.point)) < 1f-3

    cp_neg = sparse_closest_point(g_sph_neg, Vec3(14f0, 0f0, 0f0))
    @test cp_neg.found
    @test abs(cp_neg.distance - 4f0) < 0.08f0
    @test abs(cp_neg.signed_distance + 4f0) < 0.08f0
    @test norm(cp_neg.normal - Vec3(-1f0, 0f0, 0f0)) < 0.05f0

    cp_iso = sparse_closest_point(g_sph, Vec3(14f0, 0f0, 0f0); iso = -2f0)
    @test cp_iso.found
    @test abs(cp_iso.distance - 6f0) < 0.08f0
    @test norm(cp_iso.point - Vec3(8f0, 0f0, 0f0)) < 0.1f0

    # Non-Lipschitz thin-wall gyroid: raycast detects walls thicker than step, closest_point beats/matches mesh vertices
    dom_gyr = make_grid(Vec3(-6f0, -6f0, -6f0), Vec3(6f0, 6f0, 6f0), 0.3f0)
    g_gyr = voxelize_on(
        p -> max(abs(sdf_gyroid(p, 8f0)) - 0.6f0, sdf_box(p, Vec3(5f0, 5f0, 5f0))),
        dom_gyr,
    )
    mv_g, mt_g = extract_mesh(g_gyr)
    area_gyr_mesh = sum(mt_g) do t
        v1 = Vec3(mv_g[Int(t[1])]); v2 = Vec3(mv_g[Int(t[2])]); v3 = Vec3(mv_g[Int(t[3])])
        0.5 * norm(cross(Float64.(v2 - v1), Float64.(v3 - v1)))
    end
    @test isapprox(sparse_surface_area_mm2(g_gyr), area_gyr_mesh; rtol = 1e-6)
    rc_gyr = sparse_raycast(g_gyr, Vec3(-10f0, 0.5f0, -0.5f0), Vec3(1f0, 0f0, 0f0))
    @test rc_gyr.hit
    @test abs(sparse_sample(g_gyr, rc_gyr.point)) < 1f-3
    for p_g in (Vec3(0f0, 0f0, 0f0), Vec3(2.1f0, -1.7f0, 1.3f0), Vec3(-3.2f0, 2.4f0, -1.1f0))
        cp_g = sparse_closest_point(g_gyr, p_g)
        @test cp_g.found
        @test abs(sparse_sample(g_gyr, cp_g.point)) < 1f-3
        d_mesh = minimum(v -> norm(Vec3(v) - p_g), mv_g)
        @test cp_g.distance <= d_mesh + 0.05f0
    end

    # Empty & all-solid grids return found=false
    @test !sparse_closest_point(g_empty, Vec3(0f0, 0f0, 0f0)).found
    @test !sparse_closest_point(g_solid, Vec3(0f0, 0f0, 0f0)).found
end
