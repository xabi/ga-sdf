using LinearAlgebra
using StaticArrays
include(joinpath(@__DIR__, "..", "src", "pga.jl"))
using .PGA

const TOL = 1f-3
const Vec3 = SVector{3,Float32}

pass = 0
fail = 0

fmt(v::Vec3) = "($(round(v[1],digits=3)), $(round(v[2],digits=3)), $(round(v[3],digits=3)))"

function check(label, got::Vec3, expected::Vec3)
    err = norm(got .- expected)
    if err > TOL
        println("  FAIL  $label  got=$(fmt(got))  expected=$(fmt(expected))  err=$(round(err,digits=5))")
        global fail += 1
    else
        println("  ok    $label  $(fmt(got))")
        global pass += 1
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 1. Axe Z, rotation pure (dz = 0)
# ─────────────────────────────────────────────────────────────────────────────
let R = 3f0, n = 5
    dθ  = 2π / (n + 1)
    pts = screw_copies(Vec3(R, 0f0, 0f0), n, pga_zaxis(), dθ, 0.0)
    println("── 1. Z rot pure  R=$R  dθ=$(round(rad2deg(dθ),digits=1))°  dz=0")
    for k in 0:n
        θ = -k * dθ
        check("k=$k", pts[k+1], Vec3(R*cos(θ), R*sin(θ), 0f0))
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 2. Axe Z, translation pure (dθ = 0)
# ─────────────────────────────────────────────────────────────────────────────
let dz = 7f0, n = 3
    pts = screw_copies(Vec3(1f0, 2f0, 0f0), n, pga_zaxis(), 0.0, dz)
    println("── 2. Z trans pure  dθ=0  dz=$dz")
    for k in 0:n
        check("k=$k", pts[k+1], Vec3(1f0, 2f0, k*dz))
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 3. Axe Z, hélice
# ─────────────────────────────────────────────────────────────────────────────
let R = 2f0, dz = 5f0, dθ = π/2, n = 4
    pts = screw_copies(Vec3(R, 0f0, 0f0), n, pga_zaxis(), dθ, dz)
    println("── 3. Z helix  R=$R  dθ=90°  dz=$dz")
    for k in 0:n
        θ = -k * dθ
        check("k=$k", pts[k+1], Vec3(R*cos(θ), R*sin(θ), k*dz))
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 4. Axe X, hélice
# ─────────────────────────────────────────────────────────────────────────────
let R = 2f0, dz = 5f0, dθ = π/2, n = 3
    pts = screw_copies(Vec3(0f0, R, 0f0), n, pga_xaxis(), dθ, dz)
    println("── 4. X helix  R=$R  dθ=90°  dz=$dz")
    for k in 0:n
        θ = -k * dθ
        check("k=$k", pts[k+1], Vec3(k*dz, R*cos(θ), R*sin(θ)))
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 5. Axe Z décentré (cx=1, cy=2) — rayon constant depuis le centre
# ─────────────────────────────────────────────────────────────────────────────
let cx = 1f0, cy = 2f0, n = 5
    p0  = Vec3(cx + 3f0, cy, 0f0)
    R   = sqrt((p0[1]-cx)^2 + (p0[2]-cy)^2)
    dθ  = 2π / (n + 1)
    pts = screw_copies(p0, n, pga_zaxis(cx, cy), dθ, 0.0)
    println("── 5. Z off-center  cx=$cx cy=$cy  R=$R  dθ=$(round(rad2deg(dθ),digits=1))°")
    for k in 0:n
        r = sqrt((pts[k+1][1]-cx)^2 + (pts[k+1][2]-cy)^2)
        if abs(r - R) > TOL
            println("  FAIL  k=$k  $(fmt(pts[k+1]))  r=$(round(r,digits=4)) ≠ R=$(round(R,digits=4))")
            global fail += 1
        else
            println("  ok    k=$k  $(fmt(pts[k+1]))  r≈$(round(r,digits=3))")
            global pass += 1
        end
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 6. r_fn constant = rayon de p → identique à screw_copies sans r_fn
# ─────────────────────────────────────────────────────────────────────────────
let R = 2f0, dz = 5f0, dθ = π/2, n = 4
    pts_fixed = screw_copies(Vec3(R, 0f0, 0f0), n, pga_zaxis(), dθ, dz)
    pts_rfn   = screw_copies(Vec3(R, 0f0, 0f0), n, pga_zaxis(), dθ, dz, k -> R)
    println("── 6. r_fn constant = R (doit matcher sans r_fn)")
    for k in 0:n
        check("k=$k", pts_rfn[k+1], pts_fixed[k+1])
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 7. Hélice conique Z : rayon croît linéairement
# ─────────────────────────────────────────────────────────────────────────────
let R0 = 2f0, dR = 1.5f0, dz = 5f0, dθ = π/2, n = 4
    pts = screw_copies(Vec3(R0, 0f0, 0f0), n, pga_zaxis(), dθ, dz, k -> R0 + k*dR)
    println("── 7. Z conique  R0=$R0  dR=$dR  dθ=90°  dz=$dz")
    for k in 0:n
        r_expected = R0 + k * dR
        r_got      = sqrt(pts[k+1][1]^2 + pts[k+1][2]^2)
        z_got      = pts[k+1][3]
        ok_r = abs(r_got - r_expected) < TOL
        ok_z = abs(z_got - k * dz) < TOL
        if ok_r && ok_z
            println("  ok    k=$k  $(fmt(pts[k+1]))  r=$(round(r_got,digits=3))  z=$(round(z_got,digits=3))")
            global pass += 1
        else
            println("  FAIL  k=$k  $(fmt(pts[k+1]))  r=$(round(r_got,digits=4)) expected=$(round(r_expected,digits=4))  z=$(round(z_got,digits=4)) expected=$(k*dz)")
            global fail += 1
        end
    end
end

# ─────────────────────────────────────────────────────────────────────────────
# 8. Axe décentré avec r_fn : rayon mesuré depuis le centre de l'axe
# ─────────────────────────────────────────────────────────────────────────────
let cx = 1f0, cy = 0f0, n = 3
    p0 = Vec3(cx + 3f0, cy, 0f0)   # R0 = 3 depuis (cx, cy)
    pts = screw_copies(p0, n, pga_zaxis(cx, cy), π/2, 0.0, k -> Float32(3 + k))
    println("── 8. Z off-center  cx=$cx cy=$cy  r_fn=3+k")
    for k in 0:n
        r_expected = Float32(3 + k)
        r_got      = sqrt((pts[k+1][1]-cx)^2 + (pts[k+1][2]-cy)^2)
        if abs(r_got - r_expected) < TOL
            println("  ok    k=$k  $(fmt(pts[k+1]))  r_center=$(round(r_got,digits=3))")
            global pass += 1
        else
            println("  FAIL  k=$k  $(fmt(pts[k+1]))  r_center=$(round(r_got,digits=4)) ≠ $(r_expected)")
            global fail += 1
        end
    end
end

println()
println("Results : $pass passed, $fail failed")
fail == 0 || error("Test failures detected")
