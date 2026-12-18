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
end
