using Test
using GaSdf

@testset "Periodic TPMS cell measurements" begin
    # A single plane in an open box has only the cross-sectional area.
    xs = Float32[0, 1, 2]
    ys = Float32[0, 3]
    zs = Float32[0, 2, 4]
    plane = [x - 0.75f0 for x in xs, y in ys, z in zs]
    @test GaSdf._cell_area_mm2(plane, xs, ys, zs, 0f0) ≈ 12.0
    @test GaSdf._cell_area_mm2(plane, xs, ys, zs, 2f0) == 0.0

    for (tpms, porosity, mid, wetted) in ((:schwartz_d, 0.2200, 451.6, 378.9),
                                          (:gyroid,     0.3059, 386.5, 359.6))
        @testset "$tpms" begin
            spec = CompactHXSpec(; tpms, wall_t_mm=1.2)
            s = size_compact_hx(spec; verbose=false)
            m = measure_tpms_cell(s)
            @test m.porosity_hot ≈ porosity atol=0.001
            @test m.porosity_hot ≈ m.porosity_cold atol=1e-5
            @test m.porosity_total ≈ m.porosity_hot + m.porosity_cold
            @test m.porosity_total + m.solid_fraction ≈ 1.0
            @test m.a_mid_m2_m3 ≈ mid rtol=0.001
            @test m.a_hot_m2_m3 ≈ wetted rtol=0.001
            @test m.a_cold_m2_m3 ≈ m.a_hot_m2_m3 rtol=1e-5

            # Compare a non-multiple of the slab depth with the actual core
            # field in a central cell where the collector seals have no bias.
            n = 37
            wall, _ = GaSdf._make_tpms_field(s)
            axis = Float32[s.L_cell_mm * ((i + 0.5)/n - 0.5) for i in 0:n-1]
            solid = count(wall(Vec3(x,y,z)) < 0 for x in axis, y in axis, z in axis)
            small = measure_tpms_cell(s; samples_per_axis=n)
            @test small.solid_fraction ≈ solid/n^3

            # Uniform scaling preserves fractions and halves area per volume.
            big = measure_tpms_cell(tpms; L_cell_mm=2*s.L_cell_mm,
                                    wall_t_mm=2*spec.wall_t_mm, samples_per_axis=n)
            @test big.porosity_hot == small.porosity_hot
            @test 2*big.a_mid_m2_m3 ≈ small.a_mid_m2_m3
            @test 2*big.a_hot_m2_m3 ≈ small.a_hot_m2_m3
        end
    end
    @test_throws ArgumentError measure_tpms_cell(:other; L_cell_mm=8, wall_t_mm=1)
    @test_throws ArgumentError measure_tpms_cell(:gyroid; L_cell_mm=0, wall_t_mm=1)
    @test_throws ArgumentError measure_tpms_cell(:gyroid; L_cell_mm=8, wall_t_mm=-1)
    @test_throws ArgumentError measure_tpms_cell(:gyroid; L_cell_mm=8, wall_t_mm=1, samples_per_axis=0)
end
