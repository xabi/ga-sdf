module PGA

using StaticArrays

# ─────────────────────────────────────────────────────────────────────────────
# Type unique : tout est un PGAMultivector (SVector{16, Float32})
#
# Basis (1-indexed):
#  1=1    2=e0   3=e1   4=e2   5=e3
#  6=e01  7=e02  8=e03  9=e12  10=e31  11=e23
#  12=e021  13=e013  14=e032  15=e123  16=e0123
#
# Embeddings géométriques :
#   Plan  ax+by+cz+d=0  → de0 + ae1 + be2 + ce3          → [0,d,a,b,c, 0…]
#   Droite (Plücker d,m) → mx·e01+my·e02+mz·e03+dz·e12+dy·e31+dx·e23
#                        → [0…0, mx,my,mz,dz,dy,dx, 0…]
#   Point (x,y,z,w)      → z·e021+y·e013+x·e032+w·e123   → [0…0, z,y,x,w, 0]
# ─────────────────────────────────────────────────────────────────────────────
export PGAMultivector,
       pga_multivector, pga_zero, pga_scalar, pga_pseudoscalar,
       pga_plane, pga_line, pga_point, pga_ideal_point, pga_ideal_line,
       pga_normal, pga_offset, pga_xyz, pga_homogeneous, pga_weight,
       pga_dir, pga_moment,
       pga_point_from_plane, pga_plane_from_point,
       pga_dual, ∧, ∨, pga_dot, pga_reverse, pga_project,
       pga_motor_identity, pga_motor_rotation, pga_motor_translation,
       pga_apply, pga_motor_norm, pga_motor_normalize,
       pga_motor_exp, pga_motor_log, pga_motor_pow, pga_motor_sqrt, pga_motor_slerp,
       pga_zaxis, pga_xaxis, pga_yaxis,
       screw_copies, radial_copies

const PGAMultivector = SVector{16, Float32}

# ─── Constructeurs génériques ────────────────────────────────────────────────

@inline pga_multivector(vals::Vararg{Real, 16}) =
    PGAMultivector(ntuple(i -> Float32(vals[i]), 16))

@inline function pga_multivector(v::AbstractVector{<:Real})
    length(v) == 16 || error("PGAMultivector requires 16 elements")
    PGAMultivector(ntuple(i -> Float32(v[i]), 16))
end

@inline pga_zero()         = PGAMultivector(ntuple(_ -> 0f0, 16))
@inline pga_scalar(s::Real) = PGAMultivector(Float32(s),0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0)
@inline pga_pseudoscalar() = PGAMultivector(0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,0f0,1f0)

# ─── Constructeurs géométriques ──────────────────────────────────────────────

"""
    pga_plane(a, b, c, d) → PGAMultivector

Plan ax+by+cz+d=0 encodé comme de0 + ae1 + be2 + ce3 (grade 1).
"""
@inline pga_plane(a::Real, b::Real, c::Real, d::Real) =
    PGAMultivector(0f0,Float32(d),Float32(a),Float32(b),Float32(c),
                   0f0,0f0,0f0,0f0,0f0,0f0, 0f0,0f0,0f0,0f0, 0f0)

"""
    pga_line(dx, dy, dz, mx, my, mz) → PGAMultivector

Droite en coordonnées de Plücker (grade 2).
Direction d=(dx,dy,dz) → e23,e31,e12 ; moment m=(mx,my,mz) → e01,e02,e03.
"""
@inline pga_line(dx::Real, dy::Real, dz::Real, mx::Real, my::Real, mz::Real) =
    PGAMultivector(0f0,0f0,0f0,0f0,0f0,
                   Float32(mx),Float32(my),Float32(mz),
                   Float32(dz),Float32(dy),Float32(dx),
                   0f0,0f0,0f0,0f0, 0f0)

"""
    pga_point(x, y, z, w=1) → PGAMultivector

Point homogène encodé comme z·e021 + y·e013 + x·e032 + w·e123 (grade 3).
Un point fini est w=1 ; un point idéal (direction) est w=0.
"""
@inline pga_point(x::Real, y::Real, z::Real, w::Real=1) =
    PGAMultivector(0f0,0f0,0f0,0f0,0f0, 0f0,0f0,0f0,0f0,0f0,0f0,
                   Float32(z),Float32(y),Float32(x),Float32(w), 0f0)

@inline pga_ideal_point(x::Real, y::Real, z::Real) = pga_point(x, y, z, 0)

"""
    pga_ideal_line(dx, dy, dz) → PGAMultivector

Droite à l'infini (grade 2, partie idéale seulement) — direction pure, sans moment.
"""
@inline pga_ideal_line(dx::Real, dy::Real, dz::Real) =
    PGAMultivector(0f0,0f0,0f0,0f0,0f0, 0f0,0f0,0f0,
                   Float32(dz),Float32(dy),Float32(dx),
                   0f0,0f0,0f0,0f0, 0f0)

# ─── Extracteurs ─────────────────────────────────────────────────────────────

# ─── Extracteurs ─────────────────────────────────────────────────────────────
# Pas de préfixe de type : tout est PGAMultivector, le nom du champ suffit.

"""Normale (a,b,c) d'un plan — composantes e1,e2,e3."""
@inline pga_normal(m::PGAMultivector) = SVector{3,Float32}(m[3], m[4], m[5])

"""Offset d d'un plan — composante e0."""
@inline pga_offset(m::PGAMultivector) = m[2]

"""Coordonnées euclidiennes (x,y,z) d'un point — divise par w."""
@inline pga_xyz(m::PGAMultivector) = SVector{3,Float32}(m[14], m[13], m[12]) ./ m[15]

"""Coordonnées homogènes (x,y,z,w) d'un point."""
@inline pga_homogeneous(m::PGAMultivector) = SVector{4,Float32}(m[14], m[13], m[12], m[15])

"""Poids w d'un point (0 = point idéal)."""
@inline pga_weight(m::PGAMultivector) = m[15]

"""Direction (dx,dy,dz) d'une droite — composantes e23,e31,e12."""
@inline pga_dir(m::PGAMultivector) = SVector{3,Float32}(m[11], m[10], m[9])

"""Moment (mx,my,mz) d'une droite — composantes e01,e02,e03."""
@inline pga_moment(m::PGAMultivector) = SVector{3,Float32}(m[6], m[7], m[8])

# ─── Dualité plan ↔ point ────────────────────────────────────────────────────
# dual(grade-1) = grade-3  et  dual(grade-3) = grade-1
# pga_plane(a,b,c,d) → pga_dual → pga_point(a,b,c,d)

"""Point dual d'un plan (grade 1 → grade 3)."""
@inline pga_point_from_plane(π::PGAMultivector) = pga_dual(π)

"""Plan dual d'un point (grade 3 → grade 1)."""
@inline pga_plane_from_point(p::PGAMultivector) = pga_dual(p)

# ─────────────────────────────────────────────────────────────────────────────
# Geometric product  a * b  (PGA 3D, metric e0²=0, e1²=e2²=e3²=1)
# ─────────────────────────────────────────────────────────────────────────────
@inline function Base.:*(a::PGAMultivector, b::PGAMultivector)::PGAMultivector
    PGAMultivector(
        b[1]*a[1]+b[3]*a[3]+b[4]*a[4]+b[5]*a[5]-b[9]*a[9]-b[10]*a[10]-b[11]*a[11]-b[15]*a[15],
        b[2]*a[1]+b[1]*a[2]-b[6]*a[3]-b[7]*a[4]-b[8]*a[5]+b[3]*a[6]+b[4]*a[7]+b[5]*a[8]+b[12]*a[9]+b[13]*a[10]+b[14]*a[11]+b[9]*a[12]+b[10]*a[13]+b[11]*a[14]+b[16]*a[15]-b[15]*a[16],
        b[3]*a[1]+b[1]*a[3]-b[9]*a[4]+b[10]*a[5]+b[4]*a[9]-b[5]*a[10]-b[15]*a[11]-b[11]*a[15],
        b[4]*a[1]+b[9]*a[3]+b[1]*a[4]-b[11]*a[5]-b[3]*a[9]-b[15]*a[10]+b[5]*a[11]-b[10]*a[15],
        b[5]*a[1]-b[10]*a[3]+b[11]*a[4]+b[1]*a[5]-b[15]*a[9]+b[3]*a[10]-b[4]*a[11]-b[9]*a[15],
        b[6]*a[1]+b[3]*a[2]-b[2]*a[3]-b[12]*a[4]+b[13]*a[5]+b[1]*a[6]-b[9]*a[7]+b[10]*a[8]+b[7]*a[9]-b[8]*a[10]-b[16]*a[11]-b[4]*a[12]+b[5]*a[13]+b[15]*a[14]-b[14]*a[15]-b[11]*a[16],
        b[7]*a[1]+b[4]*a[2]+b[12]*a[3]-b[2]*a[4]-b[14]*a[5]+b[9]*a[6]+b[1]*a[7]-b[11]*a[8]-b[6]*a[9]-b[16]*a[10]+b[8]*a[11]+b[3]*a[12]+b[15]*a[13]-b[5]*a[14]-b[13]*a[15]-b[10]*a[16],
        b[8]*a[1]+b[5]*a[2]-b[13]*a[3]+b[14]*a[4]-b[2]*a[5]-b[10]*a[6]+b[11]*a[7]+b[1]*a[8]-b[16]*a[9]+b[6]*a[10]-b[7]*a[11]+b[15]*a[12]-b[3]*a[13]+b[4]*a[14]-b[12]*a[15]-b[9]*a[16],
        b[9]*a[1]+b[4]*a[3]-b[3]*a[4]+b[15]*a[5]+b[1]*a[9]+b[11]*a[10]-b[10]*a[11]+b[5]*a[15],
        b[10]*a[1]-b[5]*a[3]+b[15]*a[4]+b[3]*a[5]-b[11]*a[9]+b[1]*a[10]+b[9]*a[11]+b[4]*a[15],
        b[11]*a[1]+b[15]*a[3]+b[5]*a[4]-b[4]*a[5]+b[10]*a[9]-b[9]*a[10]+b[1]*a[11]+b[3]*a[15],
        b[12]*a[1]-b[9]*a[2]+b[7]*a[3]-b[6]*a[4]+b[16]*a[5]-b[4]*a[6]+b[3]*a[7]-b[15]*a[8]-b[2]*a[9]+b[14]*a[10]-b[13]*a[11]+b[1]*a[12]+b[11]*a[13]-b[10]*a[14]+b[8]*a[15]-b[5]*a[16],
        b[13]*a[1]-b[10]*a[2]-b[8]*a[3]+b[16]*a[4]+b[6]*a[5]+b[5]*a[6]-b[15]*a[7]-b[3]*a[8]-b[14]*a[9]-b[2]*a[10]+b[12]*a[11]-b[11]*a[12]+b[1]*a[13]+b[9]*a[14]+b[7]*a[15]-b[4]*a[16],
        b[14]*a[1]-b[11]*a[2]+b[16]*a[3]+b[8]*a[4]-b[7]*a[5]-b[15]*a[6]-b[5]*a[7]+b[4]*a[8]+b[13]*a[9]-b[12]*a[10]-b[2]*a[11]+b[10]*a[12]-b[9]*a[13]+b[1]*a[14]+b[6]*a[15]-b[3]*a[16],
        b[15]*a[1]+b[11]*a[3]+b[10]*a[4]+b[9]*a[5]+b[5]*a[9]+b[4]*a[10]+b[3]*a[11]+b[1]*a[15],
        b[16]*a[1]+b[15]*a[2]+b[14]*a[3]+b[13]*a[4]+b[12]*a[5]+b[11]*a[6]+b[10]*a[7]+b[9]*a[8]+b[8]*a[9]+b[7]*a[10]+b[6]*a[11]-b[5]*a[12]-b[4]*a[13]-b[3]*a[14]-b[2]*a[15]+b[1]*a[16]
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Dual (Hodge complement)
#
# Convention : dual(eI) ∧ eI = e0123  (complément gauche, tous signes = +1)
# Implémentation : simple renversement des 16 composantes.
# dual ∘ dual = identité.
#
# 1 ↔ e0123    e0..e3 ↔ e123..e021    e01..e23 ↔ e23..e01
# ─────────────────────────────────────────────────────────────────────────────
@inline pga_dual(a::PGAMultivector) =
    PGAMultivector(a[16],a[15],a[14],a[13],a[12],a[11],a[10],a[9],
                   a[8], a[7], a[6], a[5], a[4], a[3], a[2], a[1])

# ─────────────────────────────────────────────────────────────────────────────
# Outer product (wedge ∧)
#
# Dérivé du GP : on garde b[j]*a[i] ssi grade(a_i) + grade(b_j) = grade(res_k).
# grades: 1=0  2..5=1  6..11=2  12..15=3  16=4
#
# Opérations géométriques :
#   plan  ∧ plan  → droite (intersection)
#   plan  ∧ plan  ∧ plan → point (intersection)
#   point ∧ point → (via dual, utiliser ∨ pour le join)
# ─────────────────────────────────────────────────────────────────────────────
@inline function ∧(a::PGAMultivector, b::PGAMultivector)::PGAMultivector
    PGAMultivector(
        b[1]*a[1],
        b[2]*a[1] + b[1]*a[2],
        b[3]*a[1] + b[1]*a[3],
        b[4]*a[1] + b[1]*a[4],
        b[5]*a[1] + b[1]*a[5],
        b[6]*a[1]  + b[3]*a[2] - b[2]*a[3]  + b[1]*a[6],
        b[7]*a[1]  + b[4]*a[2] - b[2]*a[4]  + b[1]*a[7],
        b[8]*a[1]  + b[5]*a[2] - b[2]*a[5]  + b[1]*a[8],
        b[9]*a[1]  + b[4]*a[3] - b[3]*a[4]  + b[1]*a[9],
        b[10]*a[1] - b[5]*a[3] + b[3]*a[5]  + b[1]*a[10],
        b[11]*a[1] + b[5]*a[4] - b[4]*a[5]  + b[1]*a[11],
        b[12]*a[1] - b[9]*a[2]  + b[7]*a[3] - b[6]*a[4]
                   - b[4]*a[6]  + b[3]*a[7] - b[2]*a[9]  + b[1]*a[12],
        b[13]*a[1] - b[10]*a[2] - b[8]*a[3] + b[6]*a[5]
                   + b[5]*a[6]  - b[3]*a[8] - b[2]*a[10] + b[1]*a[13],
        b[14]*a[1] - b[11]*a[2] + b[8]*a[4] - b[7]*a[5]
                   - b[5]*a[7]  + b[4]*a[8] - b[2]*a[11] + b[1]*a[14],
        b[15]*a[1] + b[11]*a[3] + b[10]*a[4] + b[9]*a[5]
                   + b[5]*a[9]  + b[4]*a[10] + b[3]*a[11] + b[1]*a[15],
        b[16]*a[1] + b[15]*a[2] + b[14]*a[3] + b[13]*a[4] + b[12]*a[5]
                   + b[11]*a[6] + b[10]*a[7] + b[9]*a[8]
                   + b[8]*a[9]  + b[7]*a[10] + b[6]*a[11]
                   - b[5]*a[12] - b[4]*a[13] - b[3]*a[14] - b[2]*a[15] + b[1]*a[16]
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Regressive product (vee ∨)  —  join, opération duale du meet
#
# a ∨ b = dual(dual(a) ∧ dual(b))
#
# Exemples géométriques :
#   point ∨ point → droite passant par les deux points
#   point ∨ droite → plan contenant le point et la droite
# ─────────────────────────────────────────────────────────────────────────────
@inline ∨(a::PGAMultivector, b::PGAMultivector)::PGAMultivector =
    pga_dual(pga_dual(a) ∧ pga_dual(b))

# ─────────────────────────────────────────────────────────────────────────────
# Produit intérieur (Hestenes dot, symétrique)
#
# Dérivé du GP : on garde b[j]*a[i] ssi |grade(j) - grade(i)| = grade(résultat_k).
# grades 0 et 1 : identique au GP. grades 2,3,4 : filtrés.
# ─────────────────────────────────────────────────────────────────────────────
@inline function pga_dot(a::PGAMultivector, b::PGAMultivector)::PGAMultivector
    PGAMultivector(
        b[1]*a[1]+b[3]*a[3]+b[4]*a[4]+b[5]*a[5]-b[9]*a[9]-b[10]*a[10]-b[11]*a[11]-b[15]*a[15],
        b[2]*a[1]+b[1]*a[2]-b[6]*a[3]-b[7]*a[4]-b[8]*a[5]+b[3]*a[6]+b[4]*a[7]+b[5]*a[8]+b[12]*a[9]+b[13]*a[10]+b[14]*a[11]+b[9]*a[12]+b[10]*a[13]+b[11]*a[14]+b[16]*a[15]-b[15]*a[16],
        b[3]*a[1]+b[1]*a[3]-b[9]*a[4]+b[10]*a[5]+b[4]*a[9]-b[5]*a[10]-b[15]*a[11]-b[11]*a[15],
        b[4]*a[1]+b[9]*a[3]+b[1]*a[4]-b[11]*a[5]-b[3]*a[9]-b[15]*a[10]+b[5]*a[11]-b[10]*a[15],
        b[5]*a[1]-b[10]*a[3]+b[11]*a[4]+b[1]*a[5]-b[15]*a[9]+b[3]*a[10]-b[4]*a[11]-b[9]*a[15],
        b[6]*a[1]-b[12]*a[4]+b[13]*a[5]+b[1]*a[6]-b[16]*a[11]-b[4]*a[12]+b[5]*a[13]-b[11]*a[16],
        b[7]*a[1]+b[12]*a[3]-b[14]*a[5]+b[1]*a[7]-b[16]*a[10]+b[3]*a[12]-b[5]*a[14]-b[10]*a[16],
        b[8]*a[1]-b[13]*a[3]+b[14]*a[4]+b[1]*a[8]-b[16]*a[9]-b[3]*a[13]+b[4]*a[14]-b[9]*a[16],
        b[9]*a[1]+b[15]*a[5]+b[1]*a[9]+b[5]*a[15],
        b[10]*a[1]+b[15]*a[4]+b[1]*a[10]+b[4]*a[15],
        b[11]*a[1]+b[15]*a[3]+b[1]*a[11]+b[3]*a[15],
        b[12]*a[1]+b[16]*a[5]+b[1]*a[12]-b[5]*a[16],
        b[13]*a[1]+b[16]*a[4]+b[1]*a[13]-b[4]*a[16],
        b[14]*a[1]+b[16]*a[3]+b[1]*a[14]-b[3]*a[16],
        b[15]*a[1]+b[1]*a[15],
        b[16]*a[1]+b[1]*a[16]
    )
end

# ─────────────────────────────────────────────────────────────────────────────
# Reverse (~A)
#
# Signe : (−1)^(k*(k−1)/2) pour grade k.
#   grade 0,1 (+1)  grade 2,3 (−1)  grade 4 (+1)
# ─────────────────────────────────────────────────────────────────────────────
@inline pga_reverse(a::PGAMultivector) = PGAMultivector(
     a[1],
     a[2],  a[3],  a[4],  a[5],
    -a[6], -a[7], -a[8], -a[9], -a[10], -a[11],
    -a[12],-a[13],-a[14],-a[15],
     a[16]
)

# ─────────────────────────────────────────────────────────────────────────────
# Projection de A sur B : proj_B(A) = (A · B) * B̃
#
# B doit être normalisé (B * B̃ = ±1 scalaire).
#
# Exemples :
#   pga_project(point, plan)   → point projeté orthogonalement sur le plan
#   pga_project(point, droite) → pied de perpendiculaire sur la droite
#   pga_project(droite, plan)  → droite dans le plan
# ─────────────────────────────────────────────────────────────────────────────
@inline pga_project(a::PGAMultivector, b::PGAMultivector)::PGAMultivector =
    pga_dot(a, b) * pga_reverse(b)

# ─────────────────────────────────────────────────────────────────────────────
# Motors  (sous-algèbre paire : grades 0, 2, 4)
#
# Un motor représente une transformation rigide (vissage = rotation + translation).
# Application à tout objet géométrique X : M * X * ~M
#
# Composition : M1 puis M2  →  M2 * M1  (ordre géométrique inversé)
# Norme       : sqrt(m[1]² + m[9]² + m[10]² + m[11]²) — doit être 1
# ─────────────────────────────────────────────────────────────────────────────

"""Motor identité."""
@inline pga_motor_identity() = pga_scalar(1f0)

"""
    pga_motor_rotation(line, θ) → PGAMultivector

Motor de rotation d'angle θ (radians) autour d'une droite normalisée.
M = cos(θ/2) + sin(θ/2) · line
"""
@inline function pga_motor_rotation(line::PGAMultivector, θ::Real)
    s, c = sincos(Float32(θ) / 2f0)
    PGAMultivector(c, 0f0, 0f0, 0f0, 0f0,
                   s*line[6],  s*line[7],  s*line[8],
                   s*line[9],  s*line[10], s*line[11],
                   0f0, 0f0, 0f0, 0f0, 0f0)
end

"""
    pga_motor_translation(tx, ty, tz) → PGAMultivector

Motor de translation par vecteur (tx, ty, tz).
T = 1 + ½(tx·e01 + ty·e02 + tz·e03)
"""
@inline pga_motor_translation(tx::Real, ty::Real, tz::Real) =
    PGAMultivector(1f0, 0f0, 0f0, 0f0, 0f0,
                   -Float32(tx)/2f0, -Float32(ty)/2f0, -Float32(tz)/2f0,
                   0f0, 0f0, 0f0,
                   0f0, 0f0, 0f0, 0f0, 0f0)

@inline pga_motor_translation(t::SVector{3}) =
    pga_motor_translation(t[1], t[2], t[3])

"""
    pga_apply(M, X) → PGAMultivector

Applique le motor M à l'objet géométrique X : M * X * ~M.
Préserve le grade de X (plan→plan, droite→droite, point→point).
"""
@inline pga_apply(M::PGAMultivector, X::PGAMultivector) = M * X * pga_reverse(M)

"""
    pga_motor_norm(M) → Float32

Norme d'un motor : sqrt(m[1]² + m[9]² + m[10]² + m[11]²).
Vaut 1 pour un motor unitaire.
"""
@inline pga_motor_norm(M::PGAMultivector) =
    sqrt(M[1]*M[1] + M[9]*M[9] + M[10]*M[10] + M[11]*M[11])

"""
    pga_motor_normalize(M) → PGAMultivector

Normalise un motor pour corriger la dérive numérique.
"""
@inline pga_motor_normalize(M::PGAMultivector) = M / pga_motor_norm(M)

# ─────────────────────────────────────────────────────────────────────────────
# Exponentielle et logarithme du motor  (algèbre de Lie ↔ groupe de Lie)
#
# Un bivecteur B = Br + Bd (réel e12/e31/e23 + dual e01/e02/e03) est l'élément
# de l'algèbre de Lie. exp(B) donne le motor correspondant.
#
# Dérivation via la série de Taylor de exp(B) en utilisant B² = -‖Br‖² + 2(Br·Bd)e0123 :
#
#   exp(B)[scalaire]  = cos(‖Br‖)
#   exp(B)[Br-part]   = sin(‖Br‖)/‖Br‖ · Br
#   exp(B)[Bd-part]   = sin(‖Br‖)/‖Br‖ · Bd  −  (Br·Bd)/‖Br‖² · (sin/‖Br‖−cos) · Br*
#   exp(B)[e0123]     = (Br·Bd) · sin(‖Br‖)/‖Br‖
#
# où Br* = e0123·Br = −B[11]·e01 − B[10]·e02 − B[9]·e03  (dual de la partie réelle)
#
# Cas dégénéré ‖Br‖ = 0 : translation pure, exp(B) = 1 + Bd  (exact car Bd² = 0).
# ─────────────────────────────────────────────────────────────────────────────

"""
    pga_motor_exp(B) → PGAMultivector

Exponentielle d'un bivecteur B (élément de l'algèbre de Lie) → motor.
Pour une rotation pure : B = (θ/2)·L̂  →  cos(θ/2) + sin(θ/2)·L̂.
Pour une translation   : B = (t/2)·e0i →  1 + (t/2)·e0i  (exact).
"""
function pga_motor_exp(B::PGAMultivector)::PGAMultivector
    nr  = sqrt(B[9]*B[9] + B[10]*B[10] + B[11]*B[11])

    if nr < 1f-7  # translation pure : Bd² = 0 donc exp(Bd) = 1 + Bd
        return PGAMultivector(1f0,0f0,0f0,0f0,0f0,
                              B[6], B[7], B[8],
                              0f0, 0f0, 0f0,
                              0f0,0f0,0f0,0f0, 0f0)
    end

    s, c  = sincos(nr)
    s_nr  = s / nr                          # sin(nr)/nr
    # Br·Bd : pairing e12↔e03, e31↔e02, e23↔e01  (derive from B² = -‖Br‖² + 2(Br·Bd)e0123)
    d_dot = B[9]*B[8] + B[10]*B[7] + B[11]*B[6]
    corr  = d_dot / (nr*nr) * (s_nr - c)   # coefficient pour Br*

    # Br* = e0123·Br = −B[11]·e01 − B[10]·e02 − B[9]·e03
    PGAMultivector(c, 0f0,0f0,0f0,0f0,
                   s_nr*B[6] - corr*B[11],
                   s_nr*B[7] - corr*B[10],
                   s_nr*B[8] - corr*B[9],
                   s_nr*B[9], s_nr*B[10], s_nr*B[11],
                   0f0,0f0,0f0,0f0, d_dot*s_nr)
end

"""
    pga_motor_log(M) → PGAMultivector

Logarithme d'un motor M → bivecteur B tel que exp(B) = M.
Inverse exact de pga_motor_exp. Résultat : grades 2 uniquement.
"""
function pga_motor_log(M::PGAMultivector)::PGAMultivector
    sin_nr = sqrt(M[9]*M[9] + M[10]*M[10] + M[11]*M[11])

    if sin_nr < 1f-7  # translation pure (ou identité)
        return PGAMultivector(0f0,0f0,0f0,0f0,0f0,
                              M[6], M[7], M[8],
                              0f0, 0f0, 0f0,
                              0f0,0f0,0f0,0f0, 0f0)
    end

    cos_nr  = M[1]
    nr      = atan(sin_nr, cos_nr)
    scale_r = nr / sin_nr                                  # 1/sinc(nr)
    # f = (sin(nr) - nr·cos(nr)) / (nr·sin²(nr))
    f       = (sin_nr - nr * cos_nr) / (nr * sin_nr * sin_nr)

    # Bd_log = scale_r·Bd_M − M[16]·f·Br*_M
    # Br*_M = −M[11]·e01 − M[10]·e02 − M[9]·e03  (dual de la partie réelle de M)
    PGAMultivector(0f0, 0f0,0f0,0f0,0f0,
                   scale_r*M[6] - M[16]*f*M[11],
                   scale_r*M[7] - M[16]*f*M[10],
                   scale_r*M[8] - M[16]*f*M[9],
                   scale_r*M[9], scale_r*M[10], scale_r*M[11],
                   0f0,0f0,0f0,0f0, 0f0)
end

"""
    pga_motor_pow(M, t) → PGAMultivector

Motor élevé à la puissance t : M^t = exp(t · log(M)).
t=0.5 → racine carrée, t=-1 → inverse, t∈[0,1] → interpolation.
"""
@inline pga_motor_pow(M::PGAMultivector, t::Real) =
    pga_motor_exp(Float32(t) * pga_motor_log(M))

"""
    pga_motor_sqrt(M) → PGAMultivector

Racine carrée d'un motor : motor qui appliqué deux fois donne M.
"""
@inline pga_motor_sqrt(M::PGAMultivector) = pga_motor_pow(M, 0.5f0)

"""
    pga_motor_slerp(M1, M2, t) → PGAMultivector

Interpolation géodésique entre deux motors (t=0 → M1, t=1 → M2).
"""
@inline pga_motor_slerp(M1::PGAMultivector, M2::PGAMultivector, t::Real) =
    M1 * pga_motor_pow(pga_reverse(M1) * M2, t)

# ─────────────────────────────────────────────────────────────────────────────
# Axes standards (droites PGA normalisées)
#
# Convention Plücker : direction d=(dx,dy,dz), moment m = p₀ × d
# pour un point p₀ sur l'axe.
# ─────────────────────────────────────────────────────────────────────────────

"""Z axis through (cx, cy, 0) — direction (0,0,1), moment=(cy,−cx,0)."""
@inline pga_zaxis(cx::Real=0, cy::Real=0) =
    pga_line(0, 0, 1, Float32(cy), Float32(-cx), 0)

"""X axis through (0, cy, cz) — direction (1,0,0), moment=(0,cz,−cy)."""
@inline pga_xaxis(cy::Real=0, cz::Real=0) =
    pga_line(1, 0, 0, 0, Float32(cz), Float32(-cy))

"""Y axis through (cx, 0, cz) — direction (0,1,0), moment=(−cz,0,cx)."""
@inline pga_yaxis(cx::Real=0, cz::Real=0) =
    pga_line(0, 1, 0, Float32(-cz), 0, Float32(cx))

# ─────────────────────────────────────────────────────────────────────────────
# Copies par vissage (screw) et rotation radiale
#
# Bivecteur de vissage : B = (dθ/2)·L + (dz/2)·L_ideal
# où L est la droite d'axe et L_ideal = dx·e01 + dy·e02 + dz·e03 encode
# la translation le long de la direction de L.
#
# M_k = exp(k·B)  →  rotation de k·dθ + translation de k·dz le long de l'axe.
# ─────────────────────────────────────────────────────────────────────────────

# Bivecteur idéal de translation dans la direction de la droite L.
# Direction (dx,dy,dz) : e23=L[11], e31=L[10], e12=L[9]
# → idéal : dx·e01 + dy·e02 + dz·e03  (composantes 6,7,8)
@inline function _axis_ideal(L::PGAMultivector)
    # Translation in direction (dx,dy,dz) needs −dx·e01 − dy·e02 − dz·e03 (dual PGA convention)
    # dx=L[11] (e23), dy=L[10] (e31), dz=L[9] (e12)
    PGAMultivector(0f0,0f0,0f0,0f0,0f0,
                   -L[11], -L[10], -L[9],
                   0f0,0f0,0f0, 0f0,0f0,0f0,0f0, 0f0)
end

"""
    screw_copies(p, n, L, dθ, dz) → Vector{SVector{3,Float32}}

n+1 copies du point p sous le vissage de droite L, pas angulaire dθ, pas axial dz.
Le k-ième point (k=0..n) est M^k·p où M = exp((dθ/2)·L + (dz/2)·L_ideal).
"""
function screw_copies(p::SVector{3,Float32}, n::Int, L::PGAMultivector,
                      dθ::Real, dz::Real)
    L_ideal = _axis_ideal(L)
    P = pga_point(p[1], p[2], p[3])
    B = (Float32(dθ) / 2f0) * L + (Float32(dz) / 2f0) * L_ideal
    [pga_xyz(pga_apply(pga_motor_exp(Float32(k) * B), P)) for k in 0:n]
end

"""
    screw_copies(p, n, L, dθ, dz, r_fn) → Vector{SVector{3,Float32}}

Variante à rayon variable : après chaque vissage, la distance radiale depuis l'axe
est remplacée par r_fn(k). Permet les hélices coniques et spirales.
"""
function screw_copies(p::SVector{3,Float32}, n::Int, L::PGAMultivector,
                      dθ::Real, dz::Real, r_fn::Function)
    L_ideal = _axis_ideal(L)
    P = pga_point(p[1], p[2], p[3])
    B = (Float32(dθ) / 2f0) * L + (Float32(dz) / 2f0) * L_ideal

    # Normalise L pour la projection (foot of perpendicular)
    d_sq = L[9]*L[9] + L[10]*L[10] + L[11]*L[11]
    L_n  = d_sq > 1f-14 ? L / sqrt(d_sq) : L

    result = Vector{SVector{3,Float32}}(undef, n+1)
    for k in 0:n
        M_k      = pga_motor_exp(Float32(k) * B)
        P_k      = pga_apply(M_k, P)
        foot     = pga_project(P_k, L_n)
        foot_xyz = pga_xyz(foot)
        P_k_xyz  = pga_xyz(P_k)
        radial   = P_k_xyz - foot_xyz
        r_cur    = sqrt(radial[1]^2 + radial[2]^2 + radial[3]^2)
        r_new    = Float32(r_fn(k))
        result[k+1] = r_cur > 1f-7 ? foot_xyz + (r_new / r_cur) * radial : foot_xyz
    end
    result
end

"""
    radial_copies(p, n, L) → Vector{SVector{3,Float32}}

n+1 copies de p réparties uniformément autour de l'axe L (rotation pure, pas=2π/(n+1)).
"""
@inline radial_copies(p::SVector{3,Float32}, n::Int, L::PGAMultivector) =
    screw_copies(p, n, L, 2f0 * Float32(π) / (n + 1), 0f0)

end # module PGA
