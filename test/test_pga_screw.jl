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
