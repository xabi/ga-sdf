# ============================================================
#  ga_sdf.jl — Geometric Algebra R³ + SDF primitives
# ============================================================

# ─────────────────────────────────────────────────────────────
# BASE TYPE
# ─────────────────────────────────────────────────────────────

# Float32 throughout : GPU-friendly and sufficient for mm-scale SDF.
const Vec3 = SVector{3, Float32}

# ─────────────────────────────────────────────────────────────
# GEOMETRIC ALGEBRA R³ — BIVECTORS
# ─────────────────────────────────────────────────────────────

"""
Bivector of GA R³ : grade-2 element.

  B = xy*e12 + xz*e13 + yz*e23

Represents an oriented plane (the plane of rotation), not an axis.
The classical rotation axis is its Hodge dual : axis = ★B.

  e12 → XY plane,  e13 → XZ plane,  e23 → YZ plane
"""
struct Bivec3
    xy :: Float32
    xz :: Float32
    yz :: Float32
end

Bivec3() = Bivec3(0f0, 0f0, 0f0)

LinearAlgebra.norm(B::Bivec3) = sqrt(B.xy^2 + B.xz^2 + B.yz^2)

function LinearAlgebra.normalize(B::Bivec3)
    n = norm(B)
    n < 1f-12 && error("Zero bivector : no rotation plane defined")
    Bivec3(B.xy/n, B.xz/n, B.yz/n)
end

Base.:*(B::Bivec3, s::Float32)  = Bivec3(B.xy*s, B.xz*s, B.yz*s)
Base.:*(s::Float32, B::Bivec3)  = B * s
Base.:+(B1::Bivec3, B2::Bivec3) = Bivec3(B1.xy+B2.xy, B1.xz+B2.xz, B1.yz+B2.yz)
Base.:-(B1::Bivec3, B2::Bivec3) = Bivec3(B1.xy-B2.xy, B1.xz-B2.xz, B1.yz-B2.yz)

"""
    hodge_dual(v)  →  Bivec3
    hodge_dual(B)  →  Vec3

Hodge dual in R³ :
  ★e1 = e23,  ★e2 = -e13,  ★e3 = e12
  ★e12 = e3,  ★e13 = -e2,  ★e23 = e1
"""
hodge_dual(v::Vec3)   = Bivec3(v[3], -v[2], v[1])
hodge_dual(B::Bivec3) = Vec3(B.yz, -B.xz, B.xy)

# ─────────────────────────────────────────────────────────────
# GEOMETRIC ALGEBRA R³ — ROTORS
# ─────────────────────────────────────────────────────────────

"""
Rotor GA R³ : R = s + xy*e12 + xz*e13 + yz*e23

Encodes a rotation as R = exp(-B̂ θ/2) = cos(θ/2) - sin(θ/2)*B̂.
Applied via the sandwich product : p' = R p ~R.
"""
struct Rotor
    s  :: Float32
    xy :: Float32
    xz :: Float32
    yz :: Float32
end

Rotor() = Rotor(1f0, 0f0, 0f0, 0f0)   # identity

"""
    make_rotor(B, θ)

Rotor from a bivector (rotation plane) and angle θ.

  make_rotor(Bivec3(0,0,1), π/2)   # 90° in the YZ plane
  make_rotor(Bivec3(1,0,0), π/4)   # 45° in the XY plane
"""
function make_rotor(B::Bivec3, θ::Float32)
    B̂ = normalize(B)
    c =  cos(θ / 2f0)
    s = -sin(θ / 2f0)
    Rotor(c, s*B̂.xy, s*B̂.xz, s*B̂.yz)
end

make_rotor(B::Bivec3, θ::Float64) = make_rotor(B, Float32(θ))

"""
    make_rotor_from_axis(v, θ)

Shortcut : rotor from a classical axis vector.
Prefer make_rotor(B, θ) to stay in the GA paradigm.
"""
make_rotor_from_axis(v::Vec3, θ) = make_rotor(hodge_dual(v), Float32(θ))

"""Reverse (conjugate) ~R : inverts the rotation."""
rotor_reverse(R::Rotor) = Rotor(R.s, -R.xy, -R.xz, -R.yz)

"""Rotor composition R1 * R2."""
function Base.:*(R1::Rotor, R2::Rotor)
    Rotor(
        R1.s*R2.s  - R1.xy*R2.xy - R1.xz*R2.xz - R1.yz*R2.yz,
        R1.s*R2.xy + R1.xy*R2.s  + R1.yz*R2.xz - R1.xz*R2.yz,
        R1.s*R2.xz + R1.xz*R2.s  - R1.yz*R2.xy + R1.xy*R2.yz,
        R1.s*R2.yz + R1.yz*R2.s  + R1.xz*R2.xy - R1.xy*R2.xz
    )
end

"""
    apply_rotor(R, v)

Sandwich product R v ~R. No heap allocation — GPU-safe.
"""
@inline function apply_rotor(R::Rotor, v::Vec3)
    s, b12, b13, b23 = R.s, R.xy, R.xz, R.yz
    x, y, z = v[1], v[2], v[3]
    # Correct GA R³ sandwich product R v ~R.
    # b12 = e12 coefficient → XY-plane (Z-axis rotation)
    # b13 = e13 coefficient → XZ-plane (Y-axis rotation)
    # b23 = e23 coefficient → YZ-plane (X-axis rotation)
    nx = (s^2 - b12^2 - b13^2 + b23^2)*x + 2f0*(s*b12 - b13*b23)*y   + 2f0*(s*b13 + b12*b23)*z
    ny = -2f0*(s*b12 + b13*b23)*x          + (s^2 - b12^2 + b13^2 - b23^2)*y + 2f0*(s*b23 - b12*b13)*z
    nz = 2f0*(b12*b23 - s*b13)*x           - 2f0*(s*b23 + b12*b13)*y   + (s^2 + b12^2 - b13^2 - b23^2)*z
    Vec3(nx, ny, nz)
end

# ─────────────────────────────────────────────────────────────
# GEOMETRIC ALGEBRA — MOTORS  (PGA  R(3,0,1))
#
# A motor M = (R, t) is the grade-even element of PGA that
# encodes a full rigid body transform : rotate, then translate.
#
#   forward   M(p)   = R·p + t          (used to export geometry)
#   inverse   M⁻¹(p) = ~R·(p − t)      (used in SDF evaluation)
#
# Motor composition — "M1 after M2" — follows directly from the
# geometric product in PGA's even subalgebra (dual quaternions):
#
#   (M1 * M2)(p) = M1(M2(p)) = R1·R2·p + R1(t2) + t1
#   ⟹  M1 * M2 = (R1·R2,  R1(t2) + t1)
#
# The full 8-component PGA representation (for reference) :
#   scalar  : s                              ← rotor part
#   e12/13/23: b12, b13, b23
#   e01 = −(tx/2)·s   + (ty/2)·b12 + (tz/2)·b13  ← ideal part
#   e02 = −(tx/2)·b12 − (ty/2)·s   + (tz/2)·b23
#   e03 = −(tx/2)·b13 − (ty/2)·b23 − (tz/2)·s
#   e0123= −(tx/2)·b23 + (ty/2)·b13 − (tz/2)·b12
# ─────────────────────────────────────────────────────────────

"""
Motor: rigid body transform in PGA R(3,0,1). Even-grade multivector with 8 Float32 components.

  M = s·1 + e12·e₁₂ + e13·e₁₃ + e23·e₂₃
          + e01·e₀₁ + e02·e₀₂ + e03·e₀₃ + e0123·e₀₁₂₃

For a normalised motor: s² + e12² + e13² + e23² = 1, e0123 = 0.
The ideal part (e01,e02,e03) encodes translation via the PGA product.

    apply_motor(M, p)     → R(p) + t          (forward)
    motor_to_local(M, p)  → ~R·(p − t)        (inverse, for SDF)

Construct with any of :

    Motor()                    # identity
    Motor(t::Vec3)             # pure translation
    Motor(R::Rotor)            # pure rotation
    Motor(R::Rotor, t::Vec3)   # rotate then translate
    Motor(t::Vec3, R::Rotor)   # same, different order
    Motor(origin, ez)          # local frame at origin pointing ez
    Motor(origin, ez, up)      # same with up-hint

Compose with `*` (left-to-right = outermost-first) :

    M_total = M_world * M_local   # apply M_local first, then M_world

Extract parts :

    motor_rotor(M)   → Rotor (rotation part)
    motor_origin(M)  → Vec3  (translation / frame origin)
"""
struct Motor
    s    :: Float32
    e12  :: Float32
    e13  :: Float32
    e23  :: Float32
    e01  :: Float32
    e02  :: Float32
    e03  :: Float32
    e0123:: Float32
end

Motor() = Motor(1f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0, 0f0)

Motor(R::Rotor) = Motor(R.s, R.xy, R.xz, R.yz, 0f0, 0f0, 0f0, 0f0)

function Motor(t::Vec3)
    Motor(1f0, 0f0, 0f0, 0f0, t[1]/2f0, t[2]/2f0, t[3]/2f0, 0f0)
end

"""Motor(R, t) : rotate-then-translate, encodes (R,t) as exact PGA motor T(t) * R.
Singularity-free for all rotations (including 180° where R.s == 0) and preserves e0123."""
@inline function Motor(R::Rotor, t::Vec3)
    _pga_product(Motor(t), Motor(R))
end

Motor(t::Vec3, R::Rotor) = Motor(R, t)

"""Extract the rotation part of a motor as a Rotor."""
@inline motor_rotor(M::Motor) = Rotor(M.s, M.e12, M.e13, M.e23)

"""Extract the translation (origin) of a motor via exact PGA T = M * ~R."""
@inline function motor_origin(M::Motor)
    T = _pga_product(M, Motor(M.s, -M.e12, -M.e13, -M.e23, 0f0, 0f0, 0f0, 0f0))
    Vec3(2f0 * T.e01, 2f0 * T.e02, 2f0 * T.e03)
end

"""Motor reverse ~M : exact inverse for normalised motors (no 180° singularity)."""
@inline function motor_reverse(M::Motor)
    Motor(M.s, -M.e12, -M.e13, -M.e23, -M.e01, -M.e02, -M.e03, M.e0123)
end

"""
    rotor_from_basis(ex::Vec3, ey::Vec3, ez::Vec3) → Rotor

Build a unit Rotor mapping the world axes `(e₁, e₂, e₃)` to the right-handed
orthonormal basis `(ex, ey, ez)`. Numerically stable at all angles including 180°
via Shepperd's method.
"""
function rotor_from_basis(ex::Vec3, ey::Vec3, ez::Vec3)
    m11, m21, m31 = ex[1], ex[2], ex[3]
    m12, m22, m32 = ey[1], ey[2], ey[3]
    m13, m23, m33 = ez[1], ez[2], ez[3]
    tr = m11 + m22 + m33
    if tr > 0f0
        S = 2f0 * sqrt(tr + 1f0)
        w  = 0.25f0 * S
        qx = (m32 - m23) / S
        qy = (m13 - m31) / S
        qz = (m21 - m12) / S
    elseif m11 > m22 && m11 > m33
        S = 2f0 * sqrt(max(1f0 + m11 - m22 - m33, 1f-12))
        w  = (m32 - m23) / S
        qx = 0.25f0 * S
        qy = (m12 + m21) / S
        qz = (m13 + m31) / S
    elseif m22 > m33
        S = 2f0 * sqrt(max(1f0 + m22 - m11 - m33, 1f-12))
        w  = (m13 - m31) / S
        qx = (m12 + m21) / S
        qy = 0.25f0 * S
        qz = (m23 + m32) / S
    else
        S = 2f0 * sqrt(max(1f0 + m33 - m11 - m22, 1f-12))
        w  = (m21 - m12) / S
        qx = (m13 + m31) / S
        qy = (m23 + m32) / S
        qz = 0.25f0 * S
    end
    # Map quaternion (w, qx, qy, qz) → GA Rotor (s, e12, e13, e23) = (w, -qz, qy, -qx)
    _normalize_rotor(Rotor(w, -qz, qy, -qx))
end

"""
    motor_from_frame(origin::Vec3, ez::Vec3; up::Vec3=Vec3(0f0,0f0,1f0)) → Motor

Construct a PGA `Motor` placing a local right-handed frame at `origin` with
local `+Z` aligned to `normalize(ez)` and local `+Y` projected toward `up`
(automatically picks an orthogonal fallback if `ez ∥ up`).
"""
function motor_from_frame(origin::Vec3, ez::Vec3; up::Vec3 = Vec3(0f0, 0f0, 1f0))
    ẑ = normalize(ez)
    ref = abs(dot(ẑ, normalize(up))) < 0.99f0 ? normalize(up) :
          (abs(ẑ[1]) < 0.9f0 ? Vec3(1f0, 0f0, 0f0) : Vec3(0f0, 1f0, 0f0))
    x̂ = normalize(cross(ref, ẑ))
    ŷ = cross(ẑ, x̂)
    Motor(rotor_from_basis(x̂, ŷ, ẑ), origin)
end

"""Unit world-space direction of a motor frame's local X, Y, or Z axis."""
@inline motor_xaxis(M::Motor) = apply_rotor(motor_rotor(M), Vec3(1f0, 0f0, 0f0))
@inline motor_yaxis(M::Motor) = apply_rotor(motor_rotor(M), Vec3(0f0, 1f0, 0f0))
@inline motor_zaxis(M::Motor) = apply_rotor(motor_rotor(M), Vec3(0f0, 0f0, 1f0))

"""
    motor_align(M_port_local::Motor, M_target_world::Motor) → Motor

PGA rigid-body assembly operator: returns the placement motor `M_part` such that
`M_part * M_port_local == M_target_world`.
"""
@inline motor_align(M_port_local::Motor, M_target_world::Motor) =
    M_target_world * motor_reverse(M_port_local)

"""
    PortFrame(motor::Motor, r_bore_mm::Float32, r_flange_mm::Float32, name::Symbol)

Standard PGA mechanical/fluidic interface port:
- `motor`       : rigid SE(3) frame at the flange mating face, with local `+Z`
                  pointing **outward** from the component along the bore axis.
- `r_bore_mm`   : internal fluid bore radius [mm]
- `r_flange_mm` : outer flange radius [mm]
- `name`        : symbolic port identifier (e.g. `:ox_inlet`, `:discharge`)
"""
struct PortFrame
    motor       :: Motor
    r_bore_mm   :: Float32
    r_flange_mm :: Float32
    name        :: Symbol
end

PortFrame(m::Motor, r_bore::Real, r_flange::Real, name::Symbol = :port) =
    PortFrame(m, Float32(r_bore), Float32(r_flange), name)

"""Transform a local `PortFrame` into world space via placement `Motor` `M`."""
@inline transform_port(pf::PortFrame, M::Motor) =
    PortFrame(M * pf.motor, pf.r_bore_mm, pf.r_flange_mm, pf.name)

"""Motor composition.  (M1 * M2)(p) = M1(M2(p))."""
Base.:*(M1::Motor, M2::Motor) = _pga_product(M1, M2)

"""Apply motor forward : p' = R(p) + t."""
@inline apply_motor(M::Motor, p::Vec3) =
    apply_rotor(motor_rotor(M), p) + motor_origin(M)

"""
    motor_to_local(M, p)

Map world point `p` into the motor's local frame : ~R·(p − t).
This is the inverse transform used in SDF evaluation.
"""
@inline motor_to_local(M::Motor, p::Vec3) =
    apply_rotor(rotor_reverse(motor_rotor(M)), p - motor_origin(M))

@inline _normalize_rotor(R::Rotor) = begin
    n = sqrt(R.s^2 + R.xy^2 + R.xz^2 + R.yz^2)
    Rotor(R.s/n, R.xy/n, R.xz/n, R.yz/n)
end

# ─────────────────────────────────────────────────────────────
# GEOMETRIC ALGEBRA — SLERP
#
# Spherical linear interpolation in the Rotor (spin) group.
# Follows the shortest arc in rotation space (flips R2 sign if
# the dot product is negative — equivalent to the quaternion trick).
#
# Motor SLERP combines rotor SLERP with linear translation
# interpolation, giving smooth rigid-body blending.
# ─────────────────────────────────────────────────────────────

"""
    slerp(R1, R2, t)

SLERP between unit rotors at t ∈ [0,1].
Takes the shortest arc (negates R2 when dot product < 0).
Falls back to normalised LERP when the rotors are nearly identical.

    slerp(Rotor(), make_rotor(Bivec3(1,0,0), π/2), 0.5)
"""
function slerp(R1::Rotor, R2::Rotor, t::Float32)
    d = R1.s*R2.s + R1.xy*R2.xy + R1.xz*R2.xz + R1.yz*R2.yz
    # Choose the shorter arc
    R2c = d < 0f0 ? Rotor(-R2.s, -R2.xy, -R2.xz, -R2.yz) : R2
    ca  = min(abs(d), 1f0)
    # Near-identical: normalised LERP to avoid sin(0)/0
    if ca > 1f0 - 1f-6
        return _normalize_rotor(Rotor(
            R1.s  + t*(R2c.s  - R1.s),
            R1.xy + t*(R2c.xy - R1.xy),
            R1.xz + t*(R2c.xz - R1.xz),
            R1.yz + t*(R2c.yz - R1.yz)))
    end
    Ω  = acos(ca)
    s1 = sin((1f0 - t) * Ω) / sin(Ω)
    s2 = sin(t * Ω)          / sin(Ω)
    Rotor(s1*R1.s  + s2*R2c.s,
          s1*R1.xy + s2*R2c.xy,
          s1*R1.xz + s2*R2c.xz,
          s1*R1.yz + s2*R2c.yz)
end

"""
    slerp(M1, M2, t)

Motor interpolation at t ∈ [0,1] via SE(3) geodesic (screw motion).
Delegates to `slerp_se3` — see that function for the PGA log/exp details.
This replaces the old separated rotation+translation lerp which was not
a geodesic in SE(3).

    slerp(M1, M2, 0.5)   # halfway along the screw path
"""
function slerp(M1::Motor, M2::Motor, t::Float32)
    slerp_se3(M1, M2, t)
end

slerp(R1::Rotor, R2::Rotor, t::Real) = slerp(R1, R2, Float32(t))
slerp(M1::Motor, M2::Motor, t::Real) = slerp(M1, M2, Float32(t))

# ─────────────────────────────────────────────────────────────
# PROJECTIVE GEOMETRIC ALGEBRA R(3,0,1) — MOTOR LOG/EXP
#
# Motor IS already the full 8-component PGA even-grade multivector.
# This section adds the Lie group operations:
#
#   motor_log     — log map : Motor → screw bivector
#   motor_exp     — exp map : screw bivector → Motor
#   slerp_se3     — geodesic interpolation in SE(3) via exp/log
#   screw_bivector — build a screw from axis + point + pitch
#   motor_from_screw — integrate a screw over arc length t
#   _pga_product  — full geometric product of two motors
# ─────────────────────────────────────────────────────────────

"""
    motor_log(M::Motor) → Motor

Logarithm of a unit PGA motor — returns the screw bivector B such that
exp(B) = M. The result encodes a screw axis (rotation + pitch).

For a pure rotation by angle 2θ around axis n̂ through origin:
  B = θ·(n̂·e₁₂₃ dualised) + 0·ideal
For a screw (rotation + translation along axis):
  B = θ·B_rot + d·B_ideal
"""
function motor_log(M::Motor)
    # Canonical positive scalar hemisphere for shortest-arc screw geodesic
    if M.s < 0f0
        M = Motor(-M.s, -M.e12, -M.e13, -M.e23, -M.e01, -M.e02, -M.e03, -M.e0123)
    end
    sinθ = sqrt(M.e12^2 + M.e13^2 + M.e23^2)

    if sinθ < 1f-6
        return Motor(0f0, M.e12, M.e13, M.e23, M.e01, M.e02, M.e03, 0f0)
    end

    θ      = atan(sinθ, M.s)
    inv_sc = θ / sinθ
    b12    = inv_sc * M.e12
    b13    = inv_sc * M.e13
    b23    = inv_sc * M.e23

    # Exact dual-number screw pitch coupling via e0123
    α = M.e0123 * inv_sc
    k = α * (sinθ - θ * M.s) / (θ * θ * θ)

    le01 = inv_sc * (M.e01 + k * b23)
    le02 = inv_sc * (M.e02 - k * b13)
    le03 = inv_sc * (M.e03 + k * b12)

    Motor(0f0, b12, b13, b23, le01, le02, le03, 0f0)
end

"""
    motor_exp(B::Motor) → Motor

Exponential map: given a screw bivector B, returns the unit PGA motor exp(B)
including the exact dual-number `e0123` pitch component.
"""
function motor_exp(B::Motor)
    θ² = B.e12^2 + B.e13^2 + B.e23^2
    θ  = sqrt(θ²)

    if θ < 1f-6
        return Motor(1f0, 0f0, 0f0, 0f0, B.e01, B.e02, B.e03, 0f0)
    end

    c  = cos(θ)
    s  = sin(θ)
    sc = s / θ

    # Exact dual-number pitch invariant α = B_rot ∧ B_ideal (e0123 coefficient)
    α = B.e12 * B.e03 - B.e13 * B.e02 + B.e23 * B.e01
    k = α * (s - θ * c) / (θ² * θ)

    Motor(c,
          sc * B.e12,
          sc * B.e13,
          sc * B.e23,
          sc * B.e01 - k * B.e23,
          sc * B.e02 + k * B.e13,
          sc * B.e03 - k * B.e12,
          α * sc)
end

"""
    slerp_se3(M1, M2, t)

Geodesic interpolation in SE(3) via PGA motor log/exp.
Follows the true screw geodesic between the two poses.

  slerp_se3(M1, M2, 0.5)   # halfway along the screw path
"""
function slerp_se3(M1::Motor, M2::Motor, t::Float32)
    # Relative motor: M1⁻¹ · M2  (using PGA reverse as inverse for unit motors)
    Δ   = _pga_product(motor_reverse(M1), M2)
    Δ   = Δ.s < 0f0 ? Motor(-Δ.s,-Δ.e12,-Δ.e13,-Δ.e23,
                              -Δ.e01,-Δ.e02,-Δ.e03,-Δ.e0123) : Δ
    B   = motor_log(Δ)
    Bt  = Motor(0f0, t*B.e12, t*B.e13, t*B.e23,
                t*B.e01, t*B.e02, t*B.e03, 0f0)
    _pga_product(M1, motor_exp(Bt))
end

slerp_se3(M1::Motor, M2::Motor, t::Real) = slerp_se3(M1, M2, Float32(t))

"""PGA geometric product of two motors.
Exact product table for R(3,0,1) matching `apply_rotor` (e0²=0, e1²=e2²=e3²=+1)."""
@inline function _pga_product(A::Motor, B::Motor)
    s     = A.s*B.s     - A.e12*B.e12   - A.e13*B.e13   - A.e23*B.e23
    e12   = A.s*B.e12   + A.e12*B.s     - A.e13*B.e23   + A.e23*B.e13
    e13   = A.s*B.e13   + A.e13*B.s     + A.e12*B.e23   - A.e23*B.e12
    e23   = A.s*B.e23   + A.e23*B.s     - A.e12*B.e13   + A.e13*B.e12
    e01   = A.s*B.e01   + A.e01*B.s     + A.e12*B.e02   - A.e02*B.e12   +
            A.e13*B.e03 - A.e03*B.e13   - A.e23*B.e0123 - A.e0123*B.e23
    e02   = A.s*B.e02   + A.e02*B.s     - A.e12*B.e01   + A.e01*B.e12   +
            A.e23*B.e03 - A.e03*B.e23   + A.e13*B.e0123 + A.e0123*B.e13
    e03   = A.s*B.e03   + A.e03*B.s     - A.e13*B.e01   + A.e01*B.e13   -
            A.e23*B.e02 + A.e02*B.e23   - A.e12*B.e0123 - A.e0123*B.e12
    e0123 = A.s*B.e0123 + A.e0123*B.s   + A.e12*B.e03   + A.e03*B.e12   -
            A.e13*B.e02 - A.e02*B.e13   + A.e23*B.e01   + A.e01*B.e23
    Motor(s, e12, e13, e23, e01, e02, e03, e0123)
end

"""
    screw_bivector(axis, point, pitch)

Build a PGA screw bivector (as a Motor with zero scalar) representing a helical motion:
- `axis`  : unit direction vector of the screw axis
- `point` : a point on the screw axis
- `pitch` : translation per radian of rotation (mm/rad); 0 = pure rotation

  B = screw_bivector(Vec3(0,0,1), Vec3(0,0,0), 2.0)  # Z-axis helix
"""
function screw_bivector(axis::Vec3, point::Vec3, pitch::Float32)
    n  = normalize(axis)
    b  = hodge_dual(n)
    mx = point[2]*n[3] - point[3]*n[2]
    my = point[3]*n[1] - point[1]*n[3]
    mz = point[1]*n[2] - point[2]*n[1]
    Motor(0f0, b.xy, b.xz, b.yz,
          0.5f0*(mx + pitch*n[1]),
          0.5f0*(my + pitch*n[2]),
          0.5f0*(mz + pitch*n[3]),
          0f0)
end

screw_bivector(axis::Vec3, point::Vec3, pitch::Real) =
    screw_bivector(axis, point, Float32(pitch))

"""
    motor_from_screw(axis, point, pitch, t)

Motor for a helical motion by `t` radians around `axis` through `point`
with axial advance `pitch` mm/rad.

Replaces explicit cos/sin point generation for helices:
  instead of pts[i] = Vec3(R*cos(t), R*sin(t), z(t))
  use     M = motor_from_screw(Vec3(0,0,1), Vec3(R,0,0), p, t)
          pts[i] = apply_motor(M, origin)
"""
function motor_from_screw(axis::Vec3, point::Vec3, pitch::Float32, t::Float32)
    B  = screw_bivector(axis, point, pitch)
    Bt = Motor(0f0, t*B.e12, t*B.e13, t*B.e23,
               t*B.e01, t*B.e02, t*B.e03, 0f0)
    motor_exp(Bt)
end

motor_from_screw(axis, point, pitch::Real, t::Real) =
    motor_from_screw(Vec3(axis), Vec3(point), Float32(pitch), Float32(t))

# ─────────────────────────────────────────────────────────────
# POINT SETS VIA GA SYMMETRY
# ─────────────────────────────────────────────────────────────

"""
    rotational_symmetry_centers(center, radius, n, plane)

n equally spaced points on a circle, computed via GA rotor iteration.
`plane` is a Bivec3 (rotation plane), default = XY plane (e12).
"""
function rotational_symmetry_centers(center::Vec3, radius::Float32, n::Int,
                                     plane::Bivec3=Bivec3(1f0, 0f0, 0f0))
    axis = normalize(hodge_dual(plane))
    ref  = abs(axis[1]) < 0.9f0 ? Vec3(1f0, 0f0, 0f0) : Vec3(0f0, 1f0, 0f0)
    perp = normalize(ref - (ref ⋅ axis) * axis)
    R    = make_rotor(normalize(plane), Float32(2π / n))
    pts  = Vector{Vec3}(undef, n)
    v    = radius * perp
    for k in 1:n
        pts[k] = center + v
        v = apply_rotor(R, v)
    end
    return pts
end

"""
    geodesic_centers(n)

n quasi-equidistant points on the unit sphere (golden ratio lattice).
"""
function geodesic_centers(n::Int)
    φ   = Float32((1.0 + sqrt(5.0)) / 2.0)
    pts = Vector{Vec3}(undef, n)
    for i in 1:n
        cosθ = 1f0 - 2f0*i/n
        sinθ = sqrt(max(0f0, 1f0 - cosθ^2))
        ψ    = Float32(2π * i / φ)
        pts[i] = Vec3(sinθ*cos(ψ), sinθ*sin(ψ), cosθ)
    end
    return pts
end

midpoint(A::Vec3, B::Vec3) = (A + B) / 2f0

# ─────────────────────────────────────────────────────────────
# SDF — PRIMITIVES
# ─────────────────────────────────────────────────────────────

@inline sdf_sphere(p::Vec3, r::Float32)   = norm(p) - r

@inline function sdf_box(p::Vec3, b::Vec3)
    q = abs.(p) - b
    norm(max.(q, 0f0)) + min(maximum(q), 0f0)
end

@inline function sdf_cylinder(p::Vec3, r::Float32, h::Float32)
    rxy = sqrt(p[1]^2 + p[2]^2)
    dx  = rxy - r
    dz  = abs(p[3]) - h
    min(max(dx, dz), 0f0) + sqrt(max(dx, 0f0)^2 + max(dz, 0f0)^2)
end

@inline function sdf_torus(p::Vec3, R::Float32, r::Float32)
    rxy = sqrt(p[1]^2 + p[2]^2)
    sqrt((rxy - R)^2 + p[3]^2) - r
end

@inline function sdf_capsule(p::Vec3, A::Vec3, B::Vec3, r::Float32)
    AB = B - A; AP = p - A
    t  = clamp(AP ⋅ AB / (AB ⋅ AB), 0f0, 1f0)
    norm(AP - t * AB) - r
end

@inline sdf_plane(p::Vec3, n::Vec3, d::Float32=0f0) = p ⋅ normalize(n) - d

"""
    sdf_cone_iq(p, half_angle, H) -> Float32

Signed distance to a solid cone (Inigo Quilez formula), Z-axis:
- apex at z = H, base at z = 0 (radius R = H·tan(half_angle))
- negative inside, positive outside

Adapted from IQ's sdCone (Y-axis, apex at origin).
"""
@inline function sdf_cone_iq(p::Vec3, half_angle::Float32, H::Float32)
    R   = H * tan(half_angle)
    qx  = R;  qy = -H
    wx  = sqrt(p[1]^2 + p[2]^2)
    wy  = p[3] - H
    dqq = qx^2 + qy^2
    t_a = clamp((wx * qx + wy * qy) / dqq, 0f0, 1f0)
    ax  = wx - qx * t_a;  ay = wy - qy * t_a
    t_b = clamp(wx / qx, 0f0, 1f0)
    bx  = wx - qx * t_b;  by = wy - qy
    k   = sign(qy)
    d   = min(ax^2 + ay^2, bx^2 + by^2)
    s   = max(k * (wx * qy - wy * qx), k * (wy - qy))
    sqrt(d) * sign(s)
end
sdf_cone_iq(p::Vec3, half_angle::Real, H::Real) = sdf_cone_iq(p, Float32(half_angle), Float32(H))

"""
    sdf_bicone(p, R, H) -> Float32

Signed distance to a bicone (two cones joined at their equator):
- bottom tip at z = 0, equator (radius R) at z = H, top tip at z = 2H
- negative inside, positive outside
"""
@inline function sdf_bicone(p::Vec3, R::Float32, H::Float32)
    r  = sqrt(p[1]^2 + p[2]^2)
    z  = p[3]
    L  = sqrt(R^2 + H^2)
    d_bot = (r * H - z         * R) / L
    d_top = (r * H - (2f0*H-z) * R) / L
    max(d_bot, d_top, -z, z - 2f0*H)
end
sdf_bicone(p::Vec3, R::Real, H::Real) = sdf_bicone(p, Float32(R), Float32(H))

"""
    sdf_lens(p, r, d)

Biconvex lens of half-height `d` and lens-circle radius `r`.
Constructed as the intersection of two offset spheres.
Orient with `in_frame` to point the lens axis along any direction.

  sdf_lens(p, 4f0, 1.5f0)           # wide flat lens
  sdf_lens(in_frame(p, f), 3f0, 3f0) # round lens along f.ez
"""
@inline function sdf_lens(p::Vec3, r::Float32, d::Float32)
    R = (r^2 + d^2) / (2f0*d)   # sphere radius that generates the lens
    o = R - d                    # sphere centre offset along Z
    sdf_intersect(norm(p - Vec3(0f0, 0f0,  o)) - R,
                  norm(p - Vec3(0f0, 0f0, -o)) - R)
end

"""
    sdf_pipe_segment(p, R, r, angle)

Arc of a torus — a bent pipe of tube radius `r` with centreline on a
circle of radius `R`, spanning `angle` radians in the XY plane.
Hemispherical caps are included automatically.

  sdf_pipe_segment(p, 6f0, 0.5f0, π/2)   # 90° elbow
  sdf_pipe_segment(p, 4f0, 0.4f0, 2π)    # full torus
"""
@inline function sdf_pipe_segment(p::Vec3, R::Float32, r::Float32, angle::Float32)
    θ   = atan(p[2], p[1])
    θ_c = clamp(θ, 0f0, angle)
    cx  = R * cos(θ_c)
    cy  = R * sin(θ_c)
    norm(Vec3(p[1]-cx, p[2]-cy, p[3])) - r
end

"""
    sdf_superellipsoid(p, a, b, c, e1, e2)

Superellipsoid with semi-axes `a`, `b`, `c` and roundness exponents
`e1` (north-south) and `e2` (east-west).

Notable cases :
  e1=e2=1  → octahedron (scaled)
  e1=e2=2  → ellipsoid
  e1=e2→∞  → box

Note : approximate SDF (field ÷ Lipschitz estimate), exact enough
for marching cubes at typical resolutions.

  sdf_superellipsoid(p, 5f0, 4f0, 3f0, 0.5f0, 1.0f0)  # pumpkin-like
  sdf_superellipsoid(p, 4f0, 4f0, 4f0, 2.5f0, 2.5f0)  # cube-ish
"""
@inline function sdf_superellipsoid(p::Vec3, a::Float32, b::Float32, c::Float32,
                                    e1::Float32, e2::Float32)
    f = (abs(p[1]/a)^(2f0/e2) + abs(p[2]/b)^(2f0/e2))^(e2/e1) +
        abs(p[3]/c)^(2f0/e1) - 1f0
    f * min(a, min(b, c)) * 0.4f0   # Lipschitz rescaling
end

# Float64 convenience overloads
sdf_lens(p, r::Real, d::Real)                             = sdf_lens(p, Float32(r), Float32(d))
sdf_pipe_segment(p, R::Real, r::Real, angle::Real)        = sdf_pipe_segment(p, Float32(R), Float32(r), Float32(angle))
sdf_superellipsoid(p, a::Real, b::Real, c::Real, e1::Real, e2::Real) =
    sdf_superellipsoid(p, Float32(a), Float32(b), Float32(c), Float32(e1), Float32(e2))

# ─────────────────────────────────────────────────────────────
# SDF — REVOLUTION OPERATOR
#
# Revolves a 2D profile around the Z axis.
# profile_fn(r, z) → Float32  where r = radial distance from Z.
#
# Combine with in_frame to revolve around any axis.
# ─────────────────────────────────────────────────────────────

"""
    sdf_revolve(p, profile_fn)
    sdf_revolve(p, profile_fn, f::LocalFrame)

Revolves a 2D radial profile around the Z axis (or `f.ez`).
`profile_fn(r, z)` receives the axial distance `r` and height `z`.

  # torus via revolution of a circle
  sdf_revolve(p, (r, z) -> sqrt((r - 6f0)^2 + z^2) - 1f0)

  # vase : r as a function of z
  sdf_revolve(p, (r, z) -> r - (2f0 + 1.5f0*sin(z*0.6f0)))

  # revolve around a custom axis
  sdf_revolve(p, my_profile, LocalFrame(origin, axis))
"""
@inline sdf_revolve(p::Vec3, fn) =
    fn(sqrt(p[1]^2 + p[2]^2), p[3])

# ─────────────────────────────────────────────────────────────
# LINE MODULATION
#
# A modulation is any callable  t::Float32 → Float32
# where t ∈ [0,1] is the normalised arc-length parameter.
#
# Built-in constructors :
#   mod_constant(r)           constant radius
#   mod_linear(r0, r1)        linear ramp
#   mod_smooth(r0, r1)        smoothstep ramp (C¹)
#   mod_wave(r0, amp, freq)   sinusoidal oscillation
# ─────────────────────────────────────────────────────────────

mod_constant(r::Float32)                            = (_::Float32)  -> r
mod_linear(r0::Float32, r1::Float32)                = t             -> r0 + t*(r1 - r0)
mod_smooth(r0::Float32, r1::Float32)                = t             -> r0 + (r1-r0)*(3f0*t^2 - 2f0*t^3)
mod_wave(r0::Float32, amp::Float32, freq::Float32)  = t             -> r0 + amp*sin(t*freq*Float32(2π))

# Float64 convenience overloads
mod_constant(r::Real)                     = mod_constant(Float32(r))
mod_linear(r0::Real, r1::Real)            = mod_linear(Float32(r0), Float32(r1))
mod_smooth(r0::Real, r1::Real)            = mod_smooth(Float32(r0), Float32(r1))
mod_wave(r0::Real, amp::Real, freq::Real) = mod_wave(Float32(r0), Float32(amp), Float32(freq))

"""
    sdf_capsule_mod(p, A, B, radius_fn)

Capsule with a modulated radius. `radius_fn(t)` is evaluated at the
projected position t ∈ [0,1] along the segment AB.

  sdf_capsule_mod(p, A, B, mod_linear(0.5, 1.5))   # cone-like
  sdf_capsule_mod(p, A, B, mod_wave(1.0, 0.3, 3.0)) # wavy tube
"""
@inline function sdf_capsule_mod(p::Vec3, A::Vec3, B::Vec3, radius_fn)
    AB = B - A; AP = p - A
    t  = clamp(AP ⋅ AB / (AB ⋅ AB), 0f0, 1f0)
    norm(AP - t*AB) - radius_fn(t)
end

"""
    sdf_pipe(p, pts, radius_fn; smooth_k)

Smooth pipe along a polyline `pts` with a globally-parameterised radius.
`radius_fn(t)` maps arc-length t ∈ [0,1] to a radius — use any
`mod_*` constructor or a custom lambda.

  sdf_pipe(p, waypoints, mod_linear(0.3, 1.2))
  sdf_pipe(p, waypoints, mod_wave(0.8, 0.3, 2.0); smooth_k=0.2f0)
"""
function sdf_pipe(p::Vec3, pts::Vector{Vec3}, radius_fn;
                  smooth_k::Float32=0.3f0)
    n = length(pts) - 1
    n < 1 && return 1f9

    lengths = [norm(pts[i+1] - pts[i]) for i in 1:n]
    total   = sum(lengths)
    sdfs    = Vector{Float32}(undef, n)
    t0      = 0f0
    for i in 1:n
        t1      = t0 + lengths[i] / total
        seg_mod = t_local -> radius_fn(t0 + t_local*(t1 - t0))
        sdfs[i] = sdf_capsule_mod(p, pts[i], pts[i+1], seg_mod)
        t0      = t1
    end
    sdf_smooth_union(sdfs, smooth_k)
end

# ─────────────────────────────────────────────────────────────
# SDF — TPMS (Triply Periodic Minimal Surfaces)
#
# These are approximate SDFs : the implicit field g is not
# Lipschitz-1 but works well for marching cubes at typical
# resolutions.  All return a thickened shell : |g(p)| - th.
#
# Parameters
#   s  : spatial frequency (smaller = larger cells)
#   th : half-thickness of the shell
# ─────────────────────────────────────────────────────────────

"""Gyroid : sin(x)cos(y) + sin(y)cos(z) + sin(z)cos(x) = 0"""
@inline function sdf_gyroid(p::Vec3, s::Float32=0.35f0, th::Float32=0.3f0)
    gx, gy, gz = p[1]*s, p[2]*s, p[3]*s
    abs(sin(gx)*cos(gy) + sin(gy)*cos(gz) + sin(gz)*cos(gx)) - th
end

"""Schwartz P : cos(x) + cos(y) + cos(z) = 0"""
@inline function sdf_schwartz_p(p::Vec3, s::Float32=0.35f0, th::Float32=0.3f0)
    gx, gy, gz = p[1]*s, p[2]*s, p[3]*s
    abs(cos(gx) + cos(gy) + cos(gz)) - th
end

"""Schwartz D : cos(x)cos(y)cos(z) - sin(x)sin(y)sin(z) = 0"""
@inline function sdf_schwartz_d(p::Vec3, s::Float32=0.35f0, th::Float32=0.3f0)
    gx, gy, gz = p[1]*s, p[2]*s, p[3]*s
    abs(cos(gx)*cos(gy)*cos(gz) - sin(gx)*sin(gy)*sin(gz)) - th
end

"""
Lidinoid :
  0.5(sin(2x)cos(y)sin(z) + sin(2y)cos(z)sin(x) + sin(2z)cos(x)sin(y))
- 0.5(cos(2x)cos(2y) + cos(2y)cos(2z) + cos(2z)cos(2x)) + 0.15 = 0
"""
@inline function sdf_lidinoid(p::Vec3, s::Float32=0.35f0, th::Float32=0.3f0)
    gx, gy, gz = p[1]*s, p[2]*s, p[3]*s
    g = 0.5f0*(sin(2f0*gx)*cos(gy)*sin(gz) +
               sin(2f0*gy)*cos(gz)*sin(gx) +
               sin(2f0*gz)*cos(gx)*sin(gy)) -
        0.5f0*(cos(2f0*gx)*cos(2f0*gy) +
               cos(2f0*gy)*cos(2f0*gz) +
               cos(2f0*gz)*cos(2f0*gx)) + 0.15f0
    abs(g) - th
end

"""
Radial gyroid : gyroid formula applied in cylindrical coordinates
(r, arc-length θ·r, z) — cells wrap concentrically around the Z axis.
"""
@inline function sdf_radial_gyroid(p::Vec3, s::Float32=0.35f0, th::Float32=0.3f0)
    r  = sqrt(p[1]^2 + p[2]^2)
    θ  = atan(p[2], p[1])
    gx = r   * s
    gy = θ*r * s          # arc length ≈ r·θ
    gz = p[3] * s
    abs(sin(gx)*cos(gy) + sin(gy)*cos(gz) + sin(gz)*cos(gx)) - th
end

# ─────────────────────────────────────────────────────────────
# SDF — LATTICE STRUCTURES
# ─────────────────────────────────────────────────────────────

"""
    sdf_octet_truss(p, L, t) → Float32

Octet-truss lattice (IWP triply periodic implicit, Z=12 connectivity).
`L` = unit cell size [mm], `t` ∈ [-2, 2] controls strut thickness.

  t = -1.5  → thin struts (~20% volume)
  t =  0    → medium (~50%)
  t =  1    → thick struts (~80%)

Negative inside strut material, positive in void.
"""
@inline function sdf_octet_truss(p::Vec3, L::Float32, t::Float32)
    s  = Float32(π) / L
    cx = cos(p[1] * s)
    cy = cos(p[2] * s)
    cz = cos(p[3] * s)
    -(cx*cy + cy*cz + cz*cx) - t
end

sdf_octet_truss(p::Vec3, L::Real, t::Real) = sdf_octet_truss(p, Float32(L), Float32(t))

# Integer hash → Float32 ∈ [0, 1) for Voronoi cell centers
@inline function _vhash(ix::Int32, iy::Int32, iz::Int32, seed::Int32)::Float32
    h = ix * Int32(1619) + iy * Int32(31337) + iz * Int32(6271) + seed
    h = h ⊻ (h >> Int32(13))
    h = h * Int32(1000003) + Int32(1013904223)
    h = h ⊻ (h >> Int32(15))
    (Float32(h & Int32(0x7fffffff))) / Float32(0x7fffffff)
end

"""
    sdf_voronoi(p, L, t) → Float32

Voronoi cellular foam with average cell size `L` [mm] and wall thickness `t`.

Negative inside wall material (near cell boundaries), positive inside cell voids.
Use `sdf_subtract(solid_sdf(p), sdf_voronoi(p, L, t))` to hollow a solid.

Cell centers are randomized per cubic grid cell via integer hashing — fully
deterministic, no external state.
"""
function sdf_voronoi(p::Vec3, L::Float32, t::Float32)
    inv_L = 1f0 / L
    ix0   = Int32(floor(p[1] * inv_L))
    iy0   = Int32(floor(p[2] * inv_L))
    iz0   = Int32(floor(p[3] * inv_L))

    d1 = typemax(Float32)
    d2 = typemax(Float32)

    for dz in Int32(-1):Int32(1), dy in Int32(-1):Int32(1), dx in Int32(-1):Int32(1)
        ix, iy, iz = ix0 + dx, iy0 + dy, iz0 + dz
        cx = (Float32(ix) + _vhash(ix, iy, iz, Int32(0))) * L
        cy = (Float32(iy) + _vhash(ix, iy, iz, Int32(1))) * L
        cz = (Float32(iz) + _vhash(ix, iy, iz, Int32(2))) * L
        dist = norm(p - Vec3(cx, cy, cz))
        if dist < d1
            d2 = d1; d1 = dist
        elseif dist < d2
            d2 = dist
        end
    end
    # (d2 - d1)/2 = distance to nearest Voronoi boundary
    # Negative inside wall (boundary), positive inside cell void
    (d2 - d1) * 0.5f0 - t * 0.5f0
end

sdf_voronoi(p::Vec3, L::Real, t::Real) = sdf_voronoi(p, Float32(L), Float32(t))

"""
    sdf_adaptive_lattice(p, lattice_fn, density_fn, t_min, t_max) → Float32

Modulate any lattice SDF `lattice_fn(p, t)` with a spatially varying thickness
driven by `density_fn(p) ∈ [0, 1]`.

  t(p) = t_min + density_fn(p) * (t_max - t_min)

`density_fn` can be any scalar field — SDF-based (closer to hot surface = denser),
harmonic map value, gradient magnitude, etc.

Example — denser octet truss near the outer surface of a sphere of radius R:

    density = p -> clamp(1f0 - sdf_sphere(p, R) / 5f0, 0f0, 1f0)
    sdf = p -> sdf_adaptive_lattice(p, sdf_octet_truss, density, -1.5f0, 0.5f0)
"""
@inline function sdf_adaptive_lattice(p::Vec3, lattice_fn, density_fn,
                                      t_min::Float32, t_max::Float32)
    ρ = clamp(Float32(density_fn(p)), 0f0, 1f0)
    lattice_fn(p, t_min + ρ * (t_max - t_min))
end

sdf_adaptive_lattice(p::Vec3, lf, df, t_min::Real, t_max::Real) =
    sdf_adaptive_lattice(p, lf, df, Float32(t_min), Float32(t_max))

# ─────────────────────────────────────────────────────────────
# SDF — BOOLEAN OPERATORS
# ─────────────────────────────────────────────────────────────

@inline sdf_union(a::Float32, b::Float32)     = min(a, b)
@inline sdf_intersect(a::Float32, b::Float32) = max(a, b)
@inline sdf_subtract(a::Float32, b::Float32)  = max(a, -b)

@inline function sdf_smooth_union(a::Float32, b::Float32, k::Float32)
    h = clamp(0.5f0 + 0.5f0*(b - a)/k, 0f0, 1f0)
    (1f0 - h)*b + h*a - k*h*(1f0 - h)
end

sdf_union(v::Vector{Float32})                    = reduce(sdf_union, v)
sdf_smooth_union(v::Vector{Float32}, k::Float32) = reduce((a,b) -> sdf_smooth_union(a,b,k), v)

# ─────────────────────────────────────────────────────────────
# SDF — RIGID TRANSFORMS
# ─────────────────────────────────────────────────────────────

@inline sdf_translate(p::Vec3, t::Vec3)           = p - t
@inline sdf_rotate(p::Vec3, R::Rotor)             = apply_rotor(rotor_reverse(R), p)
@inline sdf_transform(p::Vec3, t::Vec3, R::Rotor) = sdf_rotate(sdf_translate(p, t), R)

# ─────────────────────────────────────────────────────────────
# SDF — SPACE REPETITION
# ─────────────────────────────────────────────────────────────

@inline repeat_infinite(p::Vec3, s::Vec3) = mod.(p .+ s/2f0, s) .- s/2f0

@inline function repeat_finite(p::Vec3, s::Vec3, n_min::Vec3, n_max::Vec3)
    id = clamp.(round.(p ./ s), n_min, n_max)
    p - s .* id
end

# ─────────────────────────────────────────────────────────────
# PGA  R(3,0,1) — implémentation native via pga.jl
#
# Basis ordering (pga.jl, 1-indexed SVector{16,Float32}):
#   1=1    2=e0   3=e1   4=e2   5=e3
#   6=e01  7=e02  8=e03  9=e12  10=e31  11=e23
#   12=e021  13=e013  14=e032  15=e123  16=e0123
#
# Plan  ax+by+cz+d=0  → pga_plane(a,b,c,d)  [2]=d [3]=a [4]=b [5]=c
# Droite               → L = Π_a ∧ Π_b   direction (L[11], L[10], L[9]) = (e23, e31, e12)
# Point (x,y,z)        → pga_point(x,y,z)  [14]=x [13]=y [12]=z [15]=w
#
# Motor  :  pga_motor_exp((k·step/2) · L)  =  rotation d'angle k·step autour de L
# Appli  :  pga_apply(M, X) = M * X * reverse(M)   (sandwich product)
# ─────────────────────────────────────────────────────────────

"""
    pga_zaxis(cx=0, cy=0)  →  (Π_a, Π_b) pour axe Z à travers (cx, cy)
    pga_xaxis(cy=0, cz=0)  →  (Π_a, Π_b) pour axe X à travers (*, cy, cz)
    pga_yaxis(cx=0, cz=0)  →  (Π_a, Π_b) pour axe Y à travers (cx, *, cz)

Retourne un tuple de deux plans PGA grade-1 à passer à `radial_copies`, `screw_copies`, etc.
La droite de rotation est `Π_a ∧ Π_b`.

# Exemple
```julia
radial_copies(p, 6, pga_zaxis(cx, cy)...)
screw_copies(p, n, pga_zaxis()..., dθ, dz)
```
"""
pga_zaxis(cx::Real=0, cy::Real=0) =
    (PGA.pga_plane(1f0,0f0,0f0,-Float32(cx)), PGA.pga_plane(0f0,1f0,0f0,-Float32(cy)))

pga_xaxis(cy::Real=0, cz::Real=0) =
    (PGA.pga_plane(0f0,1f0,0f0,-Float32(cy)), PGA.pga_plane(0f0,0f0,1f0,-Float32(cz)))

pga_yaxis(cx::Real=0, cz::Real=0) =          # Π_b ∧ Π_a → direction +Y
    (PGA.pga_plane(0f0,0f0,1f0,-Float32(cz)), PGA.pga_plane(1f0,0f0,0f0,-Float32(cx)))

# Ideal translation bivector along axis L :
# direction (dx,dy,dz) = (L[11], L[10], L[9]) → e01=-dx, e02=-dy, e03=-dz
@inline function _axis_ideal_biv(L::PGA.PGAMultivector)
    PGA.PGAMultivector(0f0,0f0,0f0,0f0,0f0, -L[11],-L[10],-L[9], 0f0,0f0,0f0, 0f0,0f0,0f0,0f0, 0f0)
end

# Unit ideal translation bivector along a radial line L_rad
@inline function _radial_ideal_biv(L_rad::PGA.PGAMultivector, r0::Float32)
    PGA.PGAMultivector(0f0,0f0,0f0,0f0,0f0,
        -L_rad[11]/r0, -L_rad[10]/r0, -L_rad[9]/r0,
        0f0,0f0,0f0, 0f0,0f0,0f0,0f0, 0f0)
end

"""
    radial_copies(p, n, Π_a, Π_b)  →  Vector{Vec3}

Retourne le point `p` et ses `n` copies par rotation autour de l'axe `Π_a ∧ Π_b`,
soit `n+1` points au total espacés de `2π/(n+1)`.

`Π_a`, `Π_b` : plans PGA grade-1 — utiliser `pga_zaxis`, `pga_xaxis`, `pga_yaxis`.

# Exemple
```julia
paths = [radial_copies(p, 6, pga_zaxis(cx, cy)...) for p in ref_path]
```
"""
function radial_copies(p::Vec3, n::Int, Π_a::PGA.PGAMultivector, Π_b::PGA.PGAMultivector)
    L    = Π_a ∧ Π_b
    P    = PGA.pga_point(p[1], p[2], p[3])
    step = Float32(2π / (n + 1))
    Vec3[PGA.pga_xyz(PGA.pga_apply(PGA.pga_motor_exp((Float32(k) * step / 2f0) * L), P)) for k in 0:n]
end

"""
    screw_copies(p, n, Π_a, Π_b, dθ, dz)  →  Vector{Vec3}

Génère le point `p` et ses `n` copies par mouvement hélicoïdal (rotation + translation)
autour de l'axe `Π_a ∧ Π_b`, soit `n+1` points au total.

# Exemple
```julia
pts = screw_copies(Vec3(5f0,0f0,0f0), 4, pga_zaxis()..., 2π/5, 10f0)
```
"""
function screw_copies(p::Vec3, n::Int, Π_a::PGA.PGAMultivector, Π_b::PGA.PGAMultivector,
                      dθ::Real, dz::Real)
    L   = Π_a ∧ Π_b
    L_i = _axis_ideal_biv(L)
    P   = PGA.pga_point(p[1], p[2], p[3])
    hdθ = Float32(dθ) / 2f0
    hdz = Float32(dz) / 2f0
    Vec3[PGA.pga_xyz(PGA.pga_apply(PGA.pga_motor_exp(Float32(k) * (hdθ * L + hdz * L_i)), P))
         for k in 0:n]
end

"""
    screw_copies(p, n, Π_a, Π_b, dθ, dz, r_fn)  →  Vector{Vec3}

Variante avec rayon variable : chaque copie k est à distance `r_fn(k)` de l'axe.

# Exemple
```julia
pts = screw_copies(Vec3(2f0,0f0,0f0), 4, pga_zaxis()..., π/4, 5f0, k -> 2f0 + k*1.5f0)
```
"""
function screw_copies(p::Vec3, n::Int, Π_a::PGA.PGAMultivector, Π_b::PGA.PGAMultivector,
                      dθ::Real, dz::Real, r_fn)
    L    = Π_a ∧ Π_b
    P_pt = PGA.pga_point(p[1], p[2], p[3])
    L_i  = _axis_ideal_biv(L)
    # Perpendicular plane through p : normal = axis direction (L[11], L[10], L[9])
    offset  = L[11]*p[1] + L[10]*p[2] + L[9]*p[3]
    Π_perp  = PGA.pga_plane(L[11], L[10], L[9], -offset)
    foot_pt = Π_perp ∧ L                    # foot of perpendicular from p onto axis
    L_rad   = P_pt ∨ foot_pt                # radial ideal line foot → p
    r0      = sqrt(L_rad[11]^2 + L_rad[10]^2 + L_rad[9]^2)
    L_r_unit = _radial_ideal_biv(L_rad, r0)
    hdθ = Float32(dθ) / 2f0
    hdz = Float32(dz) / 2f0
    pts = Vector{Vec3}(undef, n + 1)
    for k in 0:n
        kf      = Float32(k)
        M_rot   = PGA.pga_motor_exp(kf * hdθ * L)
        L_rad_k = PGA.pga_apply(M_rot, L_r_unit)          # radial direction at step k
        foot_k  = PGA.pga_apply(PGA.pga_motor_exp(kf * (hdθ * L + hdz * L_i)), foot_pt)
        pts[k+1] = PGA.pga_xyz(PGA.pga_apply(PGA.pga_motor_exp(Float32(r_fn(k)) / 2f0 * L_rad_k), foot_k))
    end
    pts
end

"""
    screw_motors(p, n, Π_a, Π_b, dθ, dz, r_fn) → Vector{Motor}

Comme `screw_copies` avec `r_fn`, mais retourne des `Motor` encodant position *et*
orientation à chaque pas. L'orientation est dérivée du plan radial PGA `Π_k = P_k ∨ L_rad_k`.
"""
function screw_motors(p::Vec3, n::Int, Π_a::PGA.PGAMultivector, Π_b::PGA.PGAMultivector,
                      dθ::Real, dz::Real, r_fn)
    L    = Π_a ∧ Π_b
    P_pt = PGA.pga_point(p[1], p[2], p[3])
    L_i  = _axis_ideal_biv(L)
    offset  = L[11]*p[1] + L[10]*p[2] + L[9]*p[3]
    Π_perp  = PGA.pga_plane(L[11], L[10], L[9], -offset)
    foot_pt = Π_perp ∧ L
    L_rad   = P_pt ∨ foot_pt
    r0      = sqrt(L_rad[11]^2 + L_rad[10]^2 + L_rad[9]^2)
    L_r_unit = _radial_ideal_biv(L_rad, r0)
    hdθ = Float32(dθ) / 2f0
    hdz = Float32(dz) / 2f0

    pts     = Vector{Vec3}(undef, n + 1)
    radials = Vector{Vec3}(undef, n + 1)
    for k in 0:n
        kf      = Float32(k)
        M_rot   = PGA.pga_motor_exp(kf * hdθ * L)
        L_rad_k = PGA.pga_apply(M_rot, L_r_unit)
        foot_k  = PGA.pga_apply(PGA.pga_motor_exp(kf * (hdθ * L + hdz * L_i)), foot_pt)
        P_k     = PGA.pga_apply(PGA.pga_motor_exp(Float32(r_fn(k)) / 2f0 * L_rad_k), foot_k)
        Π_k     = P_k ∨ L_rad_k          # radial plane — normal gives exact radial direction
        pts[k+1]     = PGA.pga_xyz(P_k)
        radials[k+1] = normalize(Vec3(Π_k[3], Π_k[4], Π_k[5]))
    end
    pts_to_motors(pts; up=radials, fixed_up=true)
end

"""
    radial_motors(motors, n, Π_a, Π_b) → Vector{Vector{Motor}}

Tourne `motors` (un canal hélicoïdal) en `n+1` copies autour de l'axe `Π_a ∧ Π_b`.
"""
function radial_motors(motors::Vector{Motor}, n::Int, Π_a::PGA.PGAMultivector, Π_b::PGA.PGAMultivector)
    Lax  = Π_a ∧ Π_b
    ax   = normalize(Vec3(Lax[11], Lax[10], Lax[9]))  # axis direction (e23, e31, e12)
    step = Float32(2π / (n + 1))
    map(0:n) do k
        R = make_rotor(hodge_dual(ax), Float32(k) * step)
        Motor[Motor(R * motor_rotor(M), apply_rotor(R, motor_origin(M))) for M in motors]
    end
end

"""
    helix_wall_motors(z_lo, z_hi, n_channels, turns, r_fn, offset; n_pts=auto)

Generate motors for one layer of helical wall fins.

`r_fn(z::Float32)→Float32` gives the outer envelope radius at height z.
`offset` is the radial inset from the envelope to the helix centerline.
`turns > 0` = right-hand helix, `turns < 0` = left-hand (counter-rotating).

Returns `Vector{Vector{Motor}}` — one vector per channel.
"""
function helix_wall_motors(z_lo::Float32, z_hi::Float32, n_channels::Int,
                           turns::Float64, r_fn, offset::Float32;
                           n_pts::Int = max(820, round(Int, (z_hi - z_lo) / 0.05f0)),
                           direction::Int = -1)
    h = z_hi - z_lo
    Π_a, Π_b = pga_zaxis()
    dθ      = Float32(2π * turns / n_pts)
    dz_step = Float32(h / n_pts)
    sgn     = Float32(sign(direction))   # -1: inset (spike), +1: outset (chamber)
    start_r = r_fn(z_lo) + sgn * offset
    motors  = screw_motors(Vec3(start_r, 0f0, z_lo), n_pts, Π_a, Π_b, dθ, dz_step,
                           k -> r_fn(z_lo + k * dz_step) + sgn * offset)
    all = radial_motors(motors, n_channels - 1, Π_a, Π_b)
    Vector{Motor}[ms for ms in all]
end

"""
    helix_uturn_motors(z_lo, z_hi, n_channels, turns, r_fn, offset1, offset2; n_pts)

Single continuous motor chain per channel: outer layer (z_lo→z_hi, +turns at offset1)
then inner layer return (z_hi→z_lo, -turns at offset2). One wall traces both layers.

Returns `Vector{Vector{Motor}}` — one vector per channel.
"""
function helix_uturn_motors(z_lo::Float32, z_hi::Float32, n_channels::Int,
                            turns::Float64, r_fn, offset1::Float32, offset2::Float32;
                            n_pts::Int = max(820, round(Int, (z_hi - z_lo) / 0.05f0)))
    h = z_hi - z_lo
    Π_a, Π_b = pga_zaxis()
    dθ      = Float32(2π * turns / n_pts)
    dz_step = Float32(h / n_pts)

    # Layer 1: z_lo → z_hi, +turns, offset1
    start_r1 = r_fn(z_lo) - offset1
    m1 = screw_motors(Vec3(start_r1, 0f0, z_lo), n_pts, Π_a, Π_b, dθ, dz_step,
                      k -> r_fn(z_lo + k * dz_step) - offset1)

    # Layer 2: z_hi → z_lo, -turns, offset2 (reverse direction)
    start_r2 = r_fn(z_hi) - offset2
    # Start where layer 1 ended angularly: at total angle = n_pts * dθ
    # Then go backwards with -dθ and -dz_step
    last_m1 = m1[end]
    last_origin = apply_motor(last_m1, Vec3(0f0, 0f0, 0f0))
    # Restart at z_hi with offset2, same angular position
    θ_end = Float32(2π * turns)  # total angle from layer 1
    start2 = Vec3(start_r2 * cos(θ_end), start_r2 * sin(θ_end), z_hi)
    m2 = screw_motors(start2, n_pts, Π_a, Π_b, -dθ, -dz_step,
                      k -> r_fn(z_hi - k * dz_step) - offset2)

    # Concatenate: single continuous path
    combined = vcat(m1, m2)
    all = radial_motors(combined, n_channels - 1, Π_a, Π_b)
    Vector{Motor}[ms for ms in all]
end

"""
    paint_helix_walls!(grid, xs, ys, zs, all_frames, profile_fn, r_bound)

Paint wall fins onto a voxel grid using motor-local SDF evaluation.
Each motor stamps a local profile (e.g. `profile_rect`) into the grid
via `min` (union). `r_bound` is the local bounding radius for the search window.

Returns a `Vector{Array{Float32,3}}` — one grid per channel.
"""
function paint_helix_walls!(xs, ys, zs, all_frames::Vector{Vector{Motor}},
                            profile_fn, r_bound::Float32)
    nx = length(xs); ny = length(ys); nz = length(zs)
    n_channels = length(all_frames)
    grids = [fill(1f32, nx, ny, nz) for _ in 1:n_channels]
    for (wg, frames) in zip(grids, all_frames)
        for M in frames
            origin = apply_motor(M, Vec3(0f0, 0f0, 0f0))
            i0 = max(1, searchsortedfirst(xs, origin[1] - r_bound))
            i1 = min(nx, searchsortedlast(xs,  origin[1] + r_bound))
            j0 = max(1, searchsortedfirst(ys, origin[2] - r_bound))
            j1 = min(ny, searchsortedlast(ys,  origin[2] + r_bound))
            k0 = max(1, searchsortedfirst(zs, origin[3] - r_bound))
            k1 = min(nz, searchsortedlast(zs,  origin[3] + r_bound))
            for k in k0:k1, j in j0:j1, i in i0:i1
                p   = Vec3(xs[i], ys[j], zs[k])
                lp  = motor_to_local(M, p)
                val = profile_fn(lp[1], lp[2])
                @inbounds wg[i, j, k] = min(wg[i, j, k], val)
            end
        end
    end
    grids
end

"""
    paint_helix_walls_sparse(xs, ys, zs, all_frames, profile_fn, r_bound) → Vector{SparseGrid}

Sparse-storage variant of `paint_helix_walls!`. Each channel gets its own
`SparseGrid` (bg_value=1f0); only blocks intersecting a wall fin are allocated.

Block-level batching keeps inner loops on direct array indexing — no per-voxel
Dict overhead. Typical savings: 10-50× per channel grid vs dense.
"""
function paint_helix_walls_sparse(xs, ys, zs, all_frames::Vector{Vector{Motor}},
                                  profile_fn, r_bound::Float32)
    nx = length(xs); ny = length(ys); nz = length(zs)
    n_channels = length(all_frames)
    B = SPARSE_BLOCK_SIZE
    grids = [SparseGrid((nx, ny, nz), xs, ys, zs; bg_value=1f0, block_size=B)
             for _ in 1:n_channels]

    # Channels are independent (each writes to its own grid → no race).
    Threads.@threads for ch in 1:n_channels
        wg     = grids[ch]
        frames = all_frames[ch]
        for M in frames
            origin = apply_motor(M, Vec3(0f0, 0f0, 0f0))
            i0 = max(1, searchsortedfirst(xs, origin[1] - r_bound))
            i1 = min(nx, searchsortedlast(xs,  origin[1] + r_bound))
            j0 = max(1, searchsortedfirst(ys, origin[2] - r_bound))
            j1 = min(ny, searchsortedlast(ys,  origin[2] + r_bound))
            k0 = max(1, searchsortedfirst(zs, origin[3] - r_bound))
            k1 = min(nz, searchsortedlast(zs,  origin[3] + r_bound))

            bi_lo = (i0 - 1) ÷ B; bi_hi = (i1 - 1) ÷ B
            bj_lo = (j0 - 1) ÷ B; bj_hi = (j1 - 1) ÷ B
            bk_lo = (k0 - 1) ÷ B; bk_hi = (k1 - 1) ÷ B

            for bk in bk_lo:bk_hi, bj in bj_lo:bj_hi, bi in bi_lo:bi_hi
                b_i_lo = bi * B + 1; b_i_hi = min(b_i_lo + B - 1, nx)
                b_j_lo = bj * B + 1; b_j_hi = min(b_j_lo + B - 1, ny)
                b_k_lo = bk * B + 1; b_k_hi = min(b_k_lo + B - 1, nz)
                ii_lo = max(i0, b_i_lo); ii_hi = min(i1, b_i_hi)
                jj_lo = max(j0, b_j_lo); jj_hi = min(j1, b_j_hi)
                kk_lo = max(k0, b_k_lo); kk_hi = min(k1, b_k_hi)
                (ii_lo > ii_hi || jj_lo > jj_hi || kk_lo > kk_hi) && continue

                key = (bi, bj, bk)
                blk = get(wg.blocks, key, nothing)
                if blk === nothing
                    blk = fill(wg.bg_value, B, B, B)
                    wg.blocks[key] = blk
                end

                @inbounds for k in kk_lo:kk_hi, j in jj_lo:jj_hi, i in ii_lo:ii_hi
                    li = i - b_i_lo + 1
                    lj = j - b_j_lo + 1
                    lk = k - b_k_lo + 1
                    p   = Vec3(xs[i], ys[j], zs[k])
                    lp  = motor_to_local(M, p)
                    val = profile_fn(lp[1], lp[2])
                    if val < blk[li, lj, lk]
                        blk[li, lj, lk] = val
                    end
                end
            end
        end
    end
    grids
end

# ─────────────────────────────────────────────────────────────
# LOCAL FRAME
#
# A right-handed coordinate system (origin, ex, ey, ez).
# ez is the forward / main axis of the shape.
# Use in_frame(p, f) to transform a world point into local coords,
# then evaluate any SDF in that local space.
# ─────────────────────────────────────────────────────────────

struct LocalFrame
    origin :: Vec3
    ex     :: Vec3   # right
    ey     :: Vec3   # up
    ez     :: Vec3   # forward (main axis)
end

"""
    LocalFrame(origin, ez)

Build a frame from a position and a forward direction.
ex/ey are chosen automatically via Gram-Schmidt.
"""
function LocalFrame(origin::Vec3, ez::Vec3)
    ez  = normalize(ez)
    ref = abs(ez[1]) < 0.9f0 ? Vec3(1f0, 0f0, 0f0) : Vec3(0f0, 1f0, 0f0)
    ex  = normalize(ref - (ref ⋅ ez) * ez)
    ey  = ez × ex
    LocalFrame(origin, ex, ey, ez)
end

"""
    LocalFrame(origin, ez, up)

Build a frame with an explicit up-hint (used to orient ex/ey).
"""
function LocalFrame(origin::Vec3, ez::Vec3, up::Vec3)
    ez      = normalize(ez)
    up_perp = up - (up ⋅ ez) * ez
    norm(up_perp) < 1f-6 && return LocalFrame(origin, ez)
    ex = normalize(up_perp)
    ey = ez × ex
    LocalFrame(origin, ex, ey, ez)
end

"""
    in_frame(p, f)

Map world point p into the local coordinates of frame f.
Use this to evaluate any SDF in an oriented local space :

  sdf_cylinder(in_frame(p, f), r, h)   # cylinder along f.ez
  sdf_box(in_frame(p, f), half_extents)
"""
@inline function in_frame(p::Vec3, f::LocalFrame)
    d = p - f.origin
    Vec3(d ⋅ f.ex, d ⋅ f.ey, d ⋅ f.ez)
end

@inline sdf_revolve(p::Vec3, fn, f::LocalFrame) =
    sdf_revolve(in_frame(p, f), fn)

# ─────────────────────────────────────────────────────────────
# FRAMES — PARALLEL TRANSPORT ALONG A PATH
#
# Given a polyline, builds a smoothly-varying sequence of
# LocalFrames using parallel transport (GA-native: the frame-
# to-frame rotation is expressed as a rotor).
#
# No Frenet singularities at inflection points.
# ─────────────────────────────────────────────────────────────

"""
    motors_arc_length(ms::Vector{Motor}) → Float32

Total arc length of a motor chain (sum of distances between consecutive origins).
"""
function motors_arc_length(ms::Vector{Motor})
    n = length(ms)
    n < 2 && return 0f0
    sum(norm(motor_origin(ms[i+1]) - motor_origin(ms[i])) for i in 1:n-1)
end


# Internal: rotor that rotates unit vector `from` onto `to`.
function _align_rotor(from::Vec3, to::Vec3)::Rotor
    cosθ = clamp(from ⋅ to, -1f0, 1f0)
    cosθ > 1f0 - 1f-6 && return Rotor()          # already aligned
    axis = from × to
    n    = norm(axis)
    if n < 1f-6                                    # antiparallel: pick perp axis
        perp = abs(from[1]) < 0.9f0 ? Vec3(1f0, 0f0, 0f0) : Vec3(0f0, 1f0, 0f0)
        axis = normalize(from × perp)
        return make_rotor(hodge_dual(axis), Float32(π))
    end
    make_rotor(hodge_dual(axis / n), acos(cosθ))
end

# ── Motor — direction constructors ───────────────────────────
#
# These replace LocalFrame(origin, ez) with a GA-native Motor.
# _align_rotor finds the *minimal* rotation from e3 to ez —
# no Gram-Schmidt, no arbitrary ref vector.
# ─────────────────────────────────────────────────────────────

"""
    Motor(origin, ez)
    Motor(origin, ez, up)

Build a Motor representing a local frame at `origin` with forward
axis `ez`. GA-native replacement for `LocalFrame(origin, ez)`.

The orientation is found via `_align_rotor(e3, ez)` — the minimal
rotation from the world Z axis to `ez`, with no arbitrary reference.
An optional `up` hint orients the lateral axes.

    Motor(Vec3(0,0,5), Vec3(1,0,0))              # frame pointing X
    Motor(Vec3(0,0,0), Vec3(1,1,0), Vec3(0,0,1)) # with up hint
"""
function Motor(origin::Vec3, ez::Vec3)
    ez_n = normalize(ez)
    R    = _align_rotor(Vec3(0f0, 0f0, 1f0), ez_n)
    Motor(R, origin)
end

function Motor(origin::Vec3, ez::Vec3, up::Vec3)
    ez_n    = normalize(ez)
    R1      = _align_rotor(Vec3(0f0, 0f0, 1f0), ez_n)
    up_perp = up - (up ⋅ ez_n) * ez_n
    # If up is parallel to ez, fall back to the natural lateral from _align_rotor
    norm(up_perp) < 1f-6 && return Motor(R1, origin)
    up_n    = normalize(up_perp)
    curr_ex = apply_rotor(R1, Vec3(1f0, 0f0, 0f0))
    R2      = _align_rotor(curr_ex, up_n)
    Motor(R2 * R1, origin)
end

"""
    in_frame(p, M::Motor)

Map world point `p` into the Motor's local frame.
GA-native equivalent of `in_frame(p, f::LocalFrame)` :
  uses `motor_to_local` — no dot-product projections.

    sdf_cylinder(in_frame(p, M), r, h)   # cylinder along M's ez
"""
@inline in_frame(p::Vec3, M::Motor) = motor_to_local(M, p)

"""
    sdf_revolve(p, profile_fn, M::Motor)

Revolve a 2D profile around the Motor's forward axis (ez).
GA-native replacement for `sdf_revolve(p, fn, f::LocalFrame)`.
"""
@inline sdf_revolve(p::Vec3, fn, M::Motor) =
    sdf_revolve(motor_to_local(M, p), fn)

"""
    pts_to_motors(pts; up, fixed_up) → Vector{Motor}

Build a sequence of Motors along polyline `pts` via parallel transport.

- `up` : world up-hint vector
- `fixed_up=false` : parallel transport — first frame uses `up`, subsequent frames
  rotate minimally to follow the tangent.
- `fixed_up=true` : look-at at every frame — each frame is built from scratch via
  `Motor(pts[i], tangent, up)`. Use this for helical sweeps.

  ms = pts_to_motors(waypoints)
  ms = pts_to_motors(waypoints; up=Vec3(0,0,1), fixed_up=true)
"""
function pts_to_motors(pts::Vector{Vec3};
                       up::Union{Vec3,Vector{Vec3}} = Vec3(0f0, 0f0, 1f0),
                       fixed_up::Bool               = false)
    n      = length(pts)
    n < 2 && error("pts_to_motors requires at least 2 points")
    up_vec = up isa Vec3 ? fill(up, n) : up

    motors = Vector{Motor}(undef, n)

    if fixed_up
        for i in 1:(n - 1)
            ez_i      = normalize(pts[i+1] - pts[i])
            motors[i] = Motor(pts[i], ez_i, up_vec[i])
        end
        motors[n] = Motor(pts[n], normalize(pts[n] - pts[n-1]), up_vec[n])
    else
        ez0       = normalize(pts[2] - pts[1])
        motors[1] = Motor(pts[1], ez0, up)

        for i in 2:(n - 1)
            ez_next   = normalize(pts[i+1] - pts[i])
            ez_prev   = apply_rotor(motor_rotor(motors[i-1]), Vec3(0f0, 0f0, 1f0))
            R_align   = _align_rotor(ez_prev, ez_next)
            motors[i] = Motor(R_align * motor_rotor(motors[i-1]), pts[i])
        end

        motors[n] = Motor(motor_rotor(motors[n-1]), pts[n])
    end

    motors
end

# ─────────────────────────────────────────────────────────────
# 2D PROFILE CONSTRUCTORS
#
# A profile is any callable  (x::Float32, y::Float32) → Float32
# evaluated in the local XY plane of each frame.
# ─────────────────────────────────────────────────────────────

"""Circle of radius r."""
profile_circle(r::Float32) = (x::Float32, y::Float32) -> sqrt(x^2 + y^2) - r

"""Ellipse with semi-axes a (x) and b (y). Approximate SDF."""
profile_ellipse(a::Float32, b::Float32) =
    (x::Float32, y::Float32) -> sqrt((x/a)^2 + (y/b)^2) - 1f0

"""Sharp-cornered rectangle with half-extents w, h."""
function profile_rect(w::Float32, h::Float32)
    (x::Float32, y::Float32) -> begin
        qx = abs(x) - w; qy = abs(y) - h
        sqrt(max(qx, 0f0)^2 + max(qy, 0f0)^2) + min(max(qx, qy), 0f0)
    end
end

"""
    profile_rounded_rect(w, h, rc)

Rounded rectangle with half-extents `w` (x) and `h` (y), corner radius `rc`.
Exact SDF: inner box is (w-rc)×(h-rc), corners are quarter-circles of radius rc.
"""
function profile_rounded_rect(w::Float32, h::Float32, rc::Float32)
    wx = w - rc; hx = h - rc
    (x::Float32, y::Float32) -> begin
        qx = abs(x) - wx; qy = abs(y) - hx
        sqrt(max(qx, 0f0)^2 + max(qy, 0f0)^2) + min(max(qx, qy), 0f0) - rc
    end
end
profile_rounded_rect(w::Real, h::Real, rc::Real) = profile_rounded_rect(Float32(w), Float32(h), Float32(rc))

"""
    profile_polygon(n, r=1)

Regular n-gon with circumradius `r`.
Exact SDF in polar form — no approximation.

  profile_polygon(6, 1.5)   # hexagon  → bolt head cross-section
  profile_polygon(3, 1.0)   # triangle → allen key profile
  profile_polygon(4, 1.2)   # square
"""
function profile_polygon(n::Int, r::Float32=1f0)
    step = Float32(2π / n)
    (x::Float32, y::Float32) -> begin
        φ     = atan(y, x)
        φ_mod = mod(φ, step)
        r_poly = r * cos(Float32(π / n)) / cos(φ_mod - step / 2f0)
        sqrt(x^2 + y^2) - r_poly
    end
end

"""
    profile_superformula(m, n1, n2, n3, r=1)

Gielis superformula — a single 2D profile that spans stars, flowers,
gear-like shapes and polygons by varying four parameters.

  r(φ) = (|cos(m·φ/4)|^n2 + |sin(m·φ/4)|^n3) ^ (−1/n1)

Notable presets :
  m=4, n1=n2=n3=1    → square
  m=6, n1=n2=n3=1    → hexagon
  m=5, n1=2, n2=n3=7 → 5-pointed star
  m=8, n1=1, n2=n3=8 → 8-petal flower
  m=2, n1=1, n2=n3=2 → ellipse-like
"""
function profile_superformula(m::Float32, n1::Float32, n2::Float32, n3::Float32,
                               r::Float32=1f0)
    (x::Float32, y::Float32) -> begin
        φ       = atan(y, x)
        t1      = abs(cos(m * φ / 4f0))^n2
        t2      = abs(sin(m * φ / 4f0))^n3
        r_shape = r * (t1 + t2)^(-1f0 / n1)
        sqrt(x^2 + y^2) - r_shape
    end
end

# Float64 convenience overloads
profile_circle(r::Real)            = profile_circle(Float32(r))
profile_ellipse(a::Real, b::Real)  = profile_ellipse(Float32(a), Float32(b))
profile_rect(w::Real, h::Real)     = profile_rect(Float32(w), Float32(h))
profile_polygon(n::Int, r::Real)   = profile_polygon(n, Float32(r))
profile_superformula(m::Real, n1::Real, n2::Real, n3::Real, r::Real=1.0) =
    profile_superformula(Float32(m), Float32(n1), Float32(n2), Float32(n3), Float32(r))

"""
    profile_figure8(r, wall_t=0) -> (x,y) -> Float32

Figure-8 cross-section: two circles of radius `r` separated by a wall of
thickness `wall_t` along the local x-axis.

    ─────────────────────────────
       ●●      wall_t      ●●
     ●●●●●●  ──────────  ●●●●●●
    ●● cold ●│          │● hot ●●
     ●●●●●●  ──────────  ●●●●●●
       ●●                  ●●
    ─────────────────────────────
    ← lobe A (x<0) │ lobe B (x>0) →

Lobe centres at x = ±(r + wall_t/2).  Union SDF (min of the two circles).
`wall_t = 0` gives two tangent circles; `wall_t > 0` leaves a solid septum.
"""
function profile_figure8(r::Float32, wall_t::Float32=0f0)
    offset = r + wall_t / 2f0
    (x::Float32, y::Float32) -> begin
        d_A = sqrt((x + offset)^2 + y^2) - r   # lobe A  (x < 0)
        d_B = sqrt((x - offset)^2 + y^2) - r   # lobe B  (x > 0)
        min(d_A, d_B)
    end
end
profile_figure8(r::Real, wall_t::Real=0.0) = profile_figure8(Float32(r), Float32(wall_t))

# ─────────────────────────────────────────────────────────────
# SDF SWEEP
#
# Extrudes a 2D profile along a Frames path.
# Each frame contributes one slice; smooth union blends them.
#
# Works with any profile : circle, ellipse, rect, or custom.
# ─────────────────────────────────────────────────────────────

"""
    sdf_sweep(p, F, profile_fn; smooth_k)

Sweep a 2D profile along the path defined by a `Vector{Motor}`.
`profile_fn(x, y)` is the cross-section SDF in local XY.

  sdf_sweep(p, pts_to_motors(pts), profile_circle(1.0))
  sdf_sweep(p, pts_to_motors(pts), profile_ellipse(1.5, 0.7))
  sdf_sweep(p, pts_to_motors(pts), profile_rect(1.0, 0.5))
"""
function sdf_sweep(p::Vec3, motors::Vector{Motor}, profile_fn; smooth_k::Float32=0.3f0)
    sdfs = Vector{Float32}(undef, length(motors))
    for (i, M) in enumerate(motors)
        lp      = motor_to_local(M, p)
        sdfs[i] = profile_fn(lp[1], lp[2])
    end
    sdf_smooth_union(sdfs, smooth_k)
end

# ─────────────────────────────────────────────────────────────
# SPLINES — UNIFORM CUBIC B-SPLINE
#
# Generate a dense polyline from sparse control points.
# Use with Frames for smoother, less polygonal sweep paths.
# ─────────────────────────────────────────────────────────────

"""
    bspline_pts(ctrl_pts, n_samples)

Sample `n_samples` points on a uniform cubic B-spline defined by
`ctrl_pts` (at least 4 required). Uses the standard B-spline basis
(not interpolating — the curve passes near but not through interior
control points, but starts/ends exactly at the first/last point when
the endpoints are repeated).

Use directly with `pts_to_motors` for smooth sweep paths :

  ms = pts_to_motors(bspline_pts(ctrl_pts, 200))
  sdf_sweep(p, ms, profile_circle(0.8))
"""
function bspline_pts(ctrl_pts::Vector{Vec3}, n_samples::Int)
    n = length(ctrl_pts)
    n < 4 && error("bspline_pts requires at least 4 control points")
    n_segs = n - 3
    result  = Vector{Vec3}(undef, n_samples)
    for k in 1:n_samples
        u  = (k - 1) / (n_samples - 1) * n_segs
        i  = min(floor(Int, u), n_segs - 1)
        t  = Float32(u - i)
        t2 = t * t;  t3 = t2 * t
        b0 = (1f0 - t)^3 / 6f0
        b1 = (3f0*t3 - 6f0*t2 + 4f0) / 6f0
        b2 = (-3f0*t3 + 3f0*t2 + 3f0*t + 1f0) / 6f0
        b3 = t3 / 6f0
        result[k] = b0*ctrl_pts[i+1] + b1*ctrl_pts[i+2] +
                    b2*ctrl_pts[i+3] + b3*ctrl_pts[i+4]
    end
    result
end

"""
    frame_at(motors, s)

Interpolated Motor at arc-length position `s` along a `Vector{Motor}`.
Finds the two bracketing motors and SLERPs between them.

    M = frame_at(ms, motors_arc_length(ms) * 0.5)   # midpoint
    M = frame_at(ms, 0.0)                            # start
"""
function frame_at(motors::Vector{Motor}, s::Float32)
    total = motors_arc_length(motors)
    s = clamp(s, 0f0, total)
    n = length(motors)
    n == 1 && return motors[1]
    acc = 0f0
    for i in 1:(n - 1)
        seg = norm(motor_origin(motors[i+1]) - motor_origin(motors[i]))
        if acc + seg >= s - 1f-6
            t_local = seg < 1f-9 ? 0f0 : (s - acc) / seg
            return slerp_se3(motors[i], motors[i+1], clamp(t_local, 0f0, 1f0))
        end
        acc += seg
    end
    motors[n]
end

frame_at(motors::Vector{Motor}, s::Real) = frame_at(motors, Float32(s))

# ─────────────────────────────────────────────────────────────
# SDF — MECHANICAL
#
# Higher-level constructors for engineering / fabrication shapes :
#   sdf_helix        — helical tube (coil / spring)
#   sdf_thread       — threaded cylinder (approximate triangle-wave)
#   sdf_knurl        — diamond knurling via sinusoidal radial modulation
# ─────────────────────────────────────────────────────────────

"""
    sdf_helix(p, R, r_tube, pitch, n_turns; n_seg=20)

Helical tube : a circular helix of major radius `R`, tube radius
`r_tube`, axial `pitch` per turn, and `n_turns` revolutions.
Built via PGA screw motors — algebraically exact, no cos/sin.

  sdf_helix(p, 5f0, 0.4f0, 2f0, 4f0)       # 4-turn spring
"""
function sdf_helix(p::Vec3, R::Float32, r_tube::Float32,
                   pitch::Float32, n_turns::Float32;
                   n_seg::Int=20)
    n        = round(Int, n_turns * n_seg)
    H        = pitch * n_turns
    pitch_pr = pitch / Float32(2π)   # mm per radian
    origin   = Vec3(R, 0f0, -H/2f0) # start point on the helix
    pts      = Vector{Vec3}(undef, n + 1)
    for i in 0:n
        t        = Float32(2π * n_turns * i / n)
        M        = motor_from_screw(Vec3(0f0,0f0,1f0), Vec3(0f0,0f0,-H/2f0),
                                    pitch_pr, t)
        pts[i+1] = apply_motor(M, origin)
    end
    sdf_pipe(p, pts, mod_constant(r_tube); smooth_k=0.05f0)
end

# Real-valued convenience overloads
sdf_helix(p::Vec3, R::Real, r_tube::Real, pitch::Real, n_turns::Real; kw...) =
    sdf_helix(p, Float32(R), Float32(r_tube), Float32(pitch), Float32(n_turns); kw...)

"""
    sdf_thread(p, R_core, pitch, depth, height)

Approximate threaded cylinder : a triangle-wave ridge on a cylinder
of core radius `R_core`.  The thread groove has axial `pitch`, radial
`depth`, and the whole region has half-height `height/2`.

  sdf_thread(p, 3f0, 1.2f0, 0.3f0, 8f0)    # M-style external thread
"""
function sdf_thread(p::Vec3, R_core::Float32, pitch::Float32,
                    depth::Float32, height::Float32)
    r     = sqrt(p[1]^2 + p[2]^2)
    z_mod = mod(p[3] + height / 2f0, pitch) / pitch   # [0,1)
    tooth = 1f0 - 2f0 * abs(z_mod - 0.5f0)            # triangle wave [0,1]
    cyl   = r - R_core - depth * tooth
    cap   = abs(p[3]) - height / 2f0
    sdf_intersect(cyl, cap)
end

sdf_thread(p::Vec3, R_core::Real, pitch::Real, depth::Real, height::Real) =
    sdf_thread(p, Float32(R_core), Float32(pitch), Float32(depth), Float32(height))

"""
    sdf_knurl(p, R, height, amplitude, n_phi, n_z)

Diamond knurling : sinusoidal radial bumps on a cylinder.
`n_phi` bumps around the circumference, `n_z` rows along the axis.
`amplitude` controls bump height.

  sdf_knurl(p, 4f0, 6f0, 0.25f0, 24, 12)
"""
function sdf_knurl(p::Vec3, R::Float32, height::Float32,
                   amplitude::Float32, n_phi::Int, n_z::Int)
    r       = sqrt(p[1]^2 + p[2]^2)
    φ       = atan(p[2], p[1])
    pattern = sin(Float32(n_phi) * φ) * sin(Float32(n_z) * Float32(π) * p[3] / height)
    cyl     = r - R - amplitude * pattern
    cap     = abs(p[3]) - height / 2f0
    sdf_intersect(cyl, cap)
end

sdf_knurl(p::Vec3, R::Real, height::Real, amplitude::Real, n_phi::Int, n_z::Int) =
    sdf_knurl(p, Float32(R), Float32(height), Float32(amplitude), n_phi, n_z)

# ─────────────────────────────────────────────────────────────
# SCENE COMPOSITION
# ─────────────────────────────────────────────────────────────

"""
    place(scene_fn, M::Motor)
    place(scene_fn, t::Vec3, R::Rotor=Rotor())

Wrap a scene function with a rigid transform (Motor).
The world query point is mapped into the object's local frame before SDF evaluation.

    place(scene_gyroid, Motor(Vec3(20f0, 0f0, 0f0)))
    place(scene_gyroid, Motor(Vec3(0f0,0f0,0f0), make_rotor(Bivec3(0f0,0f0,1f0), π/4)))

    # Motor composition — position B relative to A :
    M_a = Motor(Vec3(10f0, 0f0, 0f0))
    M_b = Motor(Vec3( 3f0, 0f0, 0f0))
    place(scene_fn, M_a * M_b)         # B placed at x=13 in world

    # Backward-compatible Vec3/Rotor overload still works :
    place(scene_gyroid, Vec3(20f0, 0f0, 0f0))
"""
place(fn, M::Motor)                  = p -> fn(motor_to_local(M, p))
place(fn, t::Vec3, R::Rotor=Rotor()) = place(fn, Motor(t, R))

"""
    compose(scenes...; smooth=false, k=0.5f0)

Union of multiple placed scene functions.
`smooth=true` uses smooth union with blend radius k.

  compose(
      place(scene_a, Vec3(-20f0, 0f0, 0f0)),
      place(scene_b, Vec3( 20f0, 0f0, 0f0)),
  )
"""
function compose(scenes...; smooth::Bool=false, k::Float32=0.5f0)
    fns = collect(scenes)
    smooth ? (p -> sdf_smooth_union(Float32[f(p) for f in fns], k)) :
             (p -> reduce(sdf_union, Float32[f(p) for f in fns]))
end
