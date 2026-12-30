@testset "Aerospike throat cooling loop" begin
    G = GaSdf
    a = size_aerospike_engine(AerospikeSpec(); verbose=false)
    p = a.spec
    @test p.spike_profile === nothing
    @test_throws ErrorException AerospikeSpec(spike_profile=(; z_mm=[1.0, 0.0], t_hot_mm=[1.0, 1.0], r_ch_mm=[0.6, 0.6], helix_deg=[70.0, 70.0]))
    @test_throws ErrorException AerospikeSpec(spike_profile=(; z_mm=[0.0, 1.0], t_hot_mm=[1.0, 1.0], r_ch_mm=[0.6, 0.6], helix_deg=[70.0, 85.0]))

    # The nominal shape written as a table gives back the nominal engine.
    z = collect(-4.0:0.25:26.0)
    q = (; z_mm=z, t_hot_mm=[G._aerospike_spike_t_hot(a, p, x) for x in z],
         r_ch_mm=[G._aerospike_spike_ch_r(a, p, x) for x in z],
         helix_deg=[G._aerospike_spike_helix_deg(a, p, x) for x in z])
    b = size_aerospike_engine(AerospikeSpec(spike_profile=q); verbose=false)
    @test b.dp_regen_Pa ≈ a.dp_regen_Pa rtol = 1e-3
    @test G._aerospike_spike_ch_r(b, b.spec, 60.0) == G._aerospike_spike_ch_r(a, p, 60.0)

    # The fast map finds the ridge of the full 3D map (831 K at 0.4 mm).
    m = throat_sector_map(a; dx_mm=0.4)
    @test m.converged
    @test m.T_max_K ≈ 831 atol = 5
    @test 3 < m.z_mm[argmax(m.T_K)] < 6

    s = solve_throat_cooling(; T_target_K=780, iterations=4, verbose=false)
    @test s.sizing.feasible
    @test s.map.T_max_K < m.T_max_K - 30
    r = s.sizing.spec.spike_profile
    @test minimum(r.t_hot_mm) >= 0.7 && minimum(r.r_ch_mm) >= 0.5 && maximum(r.helix_deg) <= 79
    @test minimum(x -> G._rib_width(s.sizing, x), r.z_mm) >= 0.79
    # Tied to the nominal shape at both ends of the window.
    @test r.t_hot_mm[1] ≈ G._aerospike_spike_t_hot(a, p, r.z_mm[1])
    @test r.helix_deg[end] ≈ G._aerospike_spike_helix_deg(a, p, r.z_mm[end]) atol = 1e-6
end
