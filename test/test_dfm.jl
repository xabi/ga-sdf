using Test
using LinearAlgebra
using GaSdf

@testset "LPBF Additive Manufacturing DFM & Overhang Analysis" begin
    # 1. Exact analytical sphere test:
    #    For a sphere of radius R (with plate_tol_mm = 0), exact overhang fraction is
    #      (1 - sin(φ_crit)) / 2:
    #        φ = 45° → 14.645%
    #        φ = 60° →  6.699%
    R = 15f0
    dom = make_grid(Vec3(-18f0, -18f0, -18f0), Vec3(18f0, 18f0, 18f0), 0.5f0)
    sph = voxelize_on(p -> norm(p) - R, dom)
    rep_sph = analyze_overhang(sph; plate_tol_mm = 0.0)
    expected_area = 4π * Float64(R)^2
    @test abs(rep_sph.total_area_mm2 - expected_area) / expected_area < 0.02
    @test abs(rep_sph.overhang_pct - 100.0 * (1 - sin(deg2rad(45.0))) / 2) < 1.0
    @test abs(rep_sph.severe_pct   - 100.0 * (1 - sin(deg2rad(60.0))) / 2) < 1.0

    # 2. Upright vertical cylinder resting on build plate → 0.0% unsupported overhang!
    cyl = voxelize_on(p -> sdf_cylinder(p, 10f0, 12f0), dom)
    rep_cyl = analyze_overhang(cyl; plate_tol_mm = 1.5, max_pct = 0.5)
    @test rep_cyl.overhang_pct < 0.1
    @test rep_cyl.severe_pct   < 0.1
    @test rep_cyl.plate_area_mm2 > 250.0   # bottom disk π*10² ≈ 314 mm² on plate
    @test rep_cyl.passes

    # 3. 35°-from-vertical upright cone (apex at +Z) vs inverted cone (-Z):
    #    - Upright (+Z): sides face UPWARD (0% overhang), flat base sits on plate → 0% overhang!
    #    - Inverted (-Z): sides face DOWNWARD at 35° < 45° from vertical → STILL self-supporting!
    #    - Flat-topped T-bridge (wide top disk over thin stem) → large severe (>60°) overhang!
    t_bridge = voxelize_on(p -> min(
        sdf_cylinder(p - Vec3(0f0, 0f0, -3.5f0), 4f0, 8.5f0),
        sdf_cylinder(p - Vec3(0f0, 0f0,  6.0f0), 12f0, 2.0f0)), dom)
    rep_up   = analyze_overhang(t_bridge; build_dir = Vec3(0f0, 0f0,  1f0), plate_tol_mm = 1.5)
    rep_down = analyze_overhang(t_bridge; build_dir = Vec3(0f0, 0f0, -1f0), plate_tol_mm = 1.5)
    @test rep_up.severe_area_mm2 > 300.0    # underside of Ø24 disk minus Ø8 stem ≈ 402 mm²!
    @test !rep_up.passes
    @test rep_down.overhang_pct < 0.5       # flipped upside-down: wide disk sits on plate!
    @test rep_down.passes

    # 4. Orientation optimizer automatically discovers that flipping T-bridge to -Z removes overhang!
    opt = find_best_build_orientation(t_bridge; plate_tol_mm = 1.5)
    @test dot(opt.best_dir, Vec3(0f0, 0f0, -1f0)) > 0.99f0
    @test opt.best_report.overhang_pct < 0.5

    # 5. Binary STL round-trip + ParaView VTU overhang heatmap export
    mktempdir() do tmp
        stl_file = joinpath(tmp, "t_bridge.stl")
        vtu_file = joinpath(tmp, "t_bridge_dfm.vtu")
        export_stl(t_bridge, stl_file)
        rep_stl = analyze_overhang(stl_file; build_dir = Vec3(0f0, 0f0, 1f0), plate_tol_mm = 1.5)
        @test abs(rep_stl.overhang_pct - rep_up.overhang_pct) < 1e-3
        @test abs(rep_stl.total_area_mm2 - rep_up.total_area_mm2) < 1e-2

        rep_vtu = export_overhang_vtk(t_bridge, vtu_file; plate_tol_mm = 1.5)
        @test isfile(vtu_file)
        @test filesize(vtu_file) > 1000
        @test abs(rep_vtu.overhang_pct - rep_up.overhang_pct) < 1e-3
    end

    # 6. Build-volume envelope checker
    chk_fit = check_build_volume((168.0, 157.0, 291.0); machine = :eos_m290)
    @test chk_fit.fits
    chk_no  = check_build_volume((328.0, 157.0, 319.0); machine = :eos_m290)
    @test !chk_no.fits
    chk_big = check_build_volume((328.0, 157.0, 319.0); machine = :eos_m400)
    @test chk_big.fits
    # XY 90° rotation fit check on SLM 500 (500×280×365)
    chk_rot = check_build_volume((260.0, 420.0, 300.0); machine = :slm_500)
    @test chk_rot.fits
end
