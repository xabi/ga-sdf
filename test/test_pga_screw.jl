using Test
using LinearAlgebra
using GaSdf

@testset "PGA Screw & Radial Copies" begin
    TOL = 1f-3
    pga_screw = GaSdf.PGA.screw_copies
    zaxis     = GaSdf.PGA.pga_zaxis
    xaxis     = GaSdf.PGA.pga_xaxis

    # 1. Axe Z, rotation pure (dz = 0)
    let R = 3f0, n = 5
        dθ  = 2π / (n + 1)
        pts = pga_screw(Vec3(R, 0f0, 0f0), n, zaxis(), dθ, 0.0)
        for k in 0:n
            θ = -k * dθ
            @test norm(pts[k+1] - Vec3(R*cos(θ), R*sin(θ), 0f0)) <= TOL
        end
    end

    # 2. Axe Z, translation pure (dθ = 0)
    let dz = 7f0, n = 3
        pts = pga_screw(Vec3(1f0, 2f0, 0f0), n, zaxis(), 0.0, dz)
        for k in 0:n
            @test norm(pts[k+1] - Vec3(1f0, 2f0, k*dz)) <= TOL
        end
    end

    # 3. Axe Z, hélice
    let R = 2f0, dz = 5f0, dθ = π/2, n = 4
        pts = pga_screw(Vec3(R, 0f0, 0f0), n, zaxis(), dθ, dz)
        for k in 0:n
            θ = -k * dθ
            @test norm(pts[k+1] - Vec3(R*cos(θ), R*sin(θ), k*dz)) <= TOL
        end
    end

    # 4. Axe X, hélice
    let R = 2f0, dz = 5f0, dθ = π/2, n = 3
        pts = pga_screw(Vec3(0f0, R, 0f0), n, xaxis(), dθ, dz)
        for k in 0:n
            θ = -k * dθ
            @test norm(pts[k+1] - Vec3(k*dz, R*cos(θ), R*sin(θ))) <= TOL
        end
    end

    # 5. Axe Z décentré (cx=1, cy=2) — rayon constant depuis le centre
    let cx = 1f0, cy = 2f0, n = 5
        p0  = Vec3(cx + 3f0, cy, 0f0)
        R   = sqrt((p0[1]-cx)^2 + (p0[2]-cy)^2)
        dθ  = 2π / (n + 1)
        pts = pga_screw(p0, n, zaxis(cx, cy), dθ, 0.0)
        for k in 0:n
            r = sqrt((pts[k+1][1]-cx)^2 + (pts[k+1][2]-cy)^2)
            @test abs(r - R) <= TOL
        end
    end

    # 6. r_fn constant = rayon de p → identique à screw_copies sans r_fn
    let R = 2f0, dz = 5f0, dθ = π/2, n = 4
        pts_fixed = pga_screw(Vec3(R, 0f0, 0f0), n, zaxis(), dθ, dz)
        pts_rfn   = pga_screw(Vec3(R, 0f0, 0f0), n, zaxis(), dθ, dz, k -> R)
        for k in 0:n
            @test norm(pts_rfn[k+1] - pts_fixed[k+1]) <= TOL
        end
    end

    # 7. Hélice conique Z : rayon croît linéairement
    let R0 = 2f0, dR = 1.5f0, dz = 5f0, dθ = π/2, n = 4
        pts = pga_screw(Vec3(R0, 0f0, 0f0), n, zaxis(), dθ, dz, k -> R0 + k*dR)
        for k in 0:n
            r_expected = R0 + k * dR
            r_got      = sqrt(pts[k+1][1]^2 + pts[k+1][2]^2)
            z_got      = pts[k+1][3]
            @test abs(r_got - r_expected) < TOL
            @test abs(z_got - k * dz) < TOL
        end
    end

    # 8. Axe décentré avec r_fn : rayon mesuré depuis le centre de l'axe
    let cx = 1f0, cy = 0f0, n = 3
        p0  = Vec3(cx + 3f0, cy, 0f0)
        pts = pga_screw(p0, n, zaxis(cx, cy), π/2, 0.0, k -> Float32(3 + k))
        for k in 0:n
            r_expected = Float32(3 + k)
            r_got      = sqrt((pts[k+1][1]-cx)^2 + (pts[k+1][2]-cy)^2)
            @test abs(r_got - r_expected) < TOL
        end
    end
end

@testset "PGA Motor SE(3) Algebra & Port Alignment" begin
    using Random
    rng = MersenneTwister(42)

    # 1. Exact 180° rotation + axial translation (previously singular!)
    R180 = make_rotor_from_axis(Vec3(0f0, 0f0, 1f0), Float32(π))
    t180 = Vec3(10f0, -20f0, 35f0)
    M180 = Motor(R180, t180)
    @test all(isfinite, (M180.s, M180.e12, M180.e13, M180.e23, M180.e01, M180.e02, M180.e03, M180.e0123))
    @test norm(motor_origin(M180) - t180) < 1f-4
    p = Vec3(3f0, 4f0, 5f0)
    @test norm(apply_motor(M180, p) - Vec3(-3f0 + 10f0, -4f0 - 20f0, 5f0 + 35f0)) < 1f-4
    @test norm(motor_to_local(M180, apply_motor(M180, p)) - p) < 1f-4

    # 2. Random SE(3) composition, inverse, exp(log(M)), and slerp_se3 endpoints
    for _ in 1:50
        ax1 = normalize(Vec3(randn(rng, Float32), randn(rng, Float32), randn(rng, Float32)))
        ax2 = normalize(Vec3(randn(rng, Float32), randn(rng, Float32), randn(rng, Float32)))
        R1  = make_rotor_from_axis(ax1, Float32(rand(rng) * 2π - π))
        R2  = make_rotor_from_axis(ax2, Float32(rand(rng) * 2π - π))
        t1  = Vec3(randn(rng, Float32)*50f0, randn(rng, Float32)*50f0, randn(rng, Float32)*50f0)
        t2  = Vec3(randn(rng, Float32)*50f0, randn(rng, Float32)*50f0, randn(rng, Float32)*50f0)
        M1  = Motor(R1, t1)
        M2  = Motor(R2, t2)
        pt  = Vec3(randn(rng, Float32)*20f0, randn(rng, Float32)*20f0, randn(rng, Float32)*20f0)

        # Composition: (M1 * M2)(pt) == M1(M2(pt))
        @test norm(apply_motor(M1 * M2, pt) - apply_motor(M1, apply_motor(M2, pt))) < 5f-4

        # Inverse: (M1 * ~M1)(pt) == pt
        @test norm(apply_motor(M1 * motor_reverse(M1), pt) - pt) < 5f-4

        # exp(log(M1)) == M1 up to sign
        M1_rec = motor_exp(motor_log(M1))
        @test norm(apply_motor(M1_rec, pt) - apply_motor(M1, pt)) < 5f-4

        # slerp_se3 endpoints & midpoint
        @test norm(apply_motor(slerp_se3(M1, M2, 0f0), pt) - apply_motor(M1, pt)) < 5f-4
        @test norm(apply_motor(slerp_se3(M1, M2, 1f0), pt) - apply_motor(M2, pt)) < 5f-4
    end

    # 3. motor_from_frame & motor_align port mating protocol
    for ez in (Vec3(1f0,0f0,0f0), Vec3(-1f0,0f0,0f0), Vec3(0f0,1f0,0f0),
               Vec3(0f0,0f0,-1f0), normalize(Vec3(1f0, 2f0, -3f0)))
        orig = Vec3(12f0, -7f0, 45f0)
        M = motor_from_frame(orig, ez)
        @test norm(motor_origin(M) - orig) < 1f-4
        @test norm(motor_zaxis(M) - normalize(ez)) < 1f-4
        @test abs(dot(motor_xaxis(M), motor_yaxis(M))) < 1f-5
        @test abs(dot(motor_xaxis(M), motor_zaxis(M))) < 1f-5
        @test norm(cross(motor_xaxis(M), motor_yaxis(M)) - motor_zaxis(M)) < 1f-5
    end

    # Align a local pump port to a world target port
    M_port_local   = motor_from_frame(Vec3(30f0, 25f0, 8f0), Vec3(0f0, 1f0, 0f0))
    M_target_world = motor_from_frame(Vec3(-95f0, 0f0, 120f0), normalize(Vec3(1f0, 0f0, 1f0)))
    M_part         = motor_align(M_port_local, M_target_world)
    M_actual       = M_part * M_port_local
    @test norm(motor_origin(M_actual) - motor_origin(M_target_world)) < 1f-3
    @test norm(motor_zaxis(M_actual)  - motor_zaxis(M_target_world))  < 1f-4
end
