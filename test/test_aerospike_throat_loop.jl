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

    # Continuous segment SDF + :skin film: converges downward as dx shrinks,
    # and heated area over z ∈ [-2, 11) matches the exact revolved skin within ~1%.
    m = throat_sector_map(a; dx_mm=0.4)
    @test m.converged
    @test m.T_max_K ≈ 812 atol = 5
    @test 3 < m.z_mm[argmax(m.T_K)] < 6
    m_ch = throat_sector_map(a; dx_mm=0.4, film_at=:channel)
    @test m_ch.T_max_K > m.T_max_K + 5
    m_fine = throat_sector_map(a; dx_mm=0.25)
    @test m_fine.converged && m_fine.T_max_K < m.T_max_K
    half = 5 * (2π / p.n_channels) / 2
    A_hot_p = sum(w.area_mm2 for w in m_fine.result.walls if w.law <= 300 &&
                  (q = G._voxel_point(m_fine.grid, w.solid); abs(atan(q[2], q[1])) < 0.6half && -2.0 <= q[3] < 11.0)) / 3
    @test A_hot_p ≈ 170.4 rtol = 0.015

    # Optional 1.0 mm wall shape, kept by name.
    @test_throws ErrorException AerospikeSpec(spike_profile=:unknown)
    w = size_aerospike_engine(AerospikeSpec(spike_profile=:wall_1mm); verbose=false)
    @test w.feasible
    @test minimum(w.spec.spike_profile.t_hot_mm) >= 1.0
    @test w.dp_regen_Pa ≈ 2.51e6 rtol = 0.01
    mw = throat_sector_map(w; dx_mm=0.25)
    @test mw.converged
    @test mw.T_max_K ≈ 745 atol = 3

    s = solve_throat_cooling(; T_target_K=760, iterations=4, verbose=false)
    @test s.sizing.feasible
    @test s.map.T_max_K < m.T_max_K - 30
    r = s.sizing.spec.spike_profile
    @test minimum(r.t_hot_mm) >= 0.7 && minimum(r.r_ch_mm) >= 0.5 && maximum(r.helix_deg) <= 79
    @test minimum(x -> G._rib_width(s.sizing, x), r.z_mm) >= 0.79
    # Tied to the nominal shape at both ends of the window.
    @test r.t_hot_mm[1] ≈ G._aerospike_spike_t_hot(a, p, r.z_mm[1])
    @test r.helix_deg[end] ≈ G._aerospike_spike_helix_deg(a, p, r.z_mm[end]) atol = 1e-6
end
