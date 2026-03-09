# ============================================================
#  SDF + Geometric Algebra R³ → Voxels → STL
#  Pipeline complet pour impression 3D
# ============================================================
#
#  Dépendances :
#    pkg> add LinearAlgebra StaticArrays Meshing GeometryBasics FileIO MeshIO
#
# ============================================================

using LinearAlgebra
using StaticArrays
using Meshing
using GeometryBasics
using FileIO
using MeshIO

# ─────────────────────────────────────────────────────────────
# TYPES DE BASE
# ─────────────────────────────────────────────────────────────

const Vec3 = SVector{3, Float64}

# Bivecteur GA R³ : plan de rotation (composantes e12, e13, e23)
struct Bivector
    xy :: Float64
    xz :: Float64
    yz :: Float64
end

Base.show(io::IO, B::Bivector) =
    print(io, "Bivector(xy=$(B.xy), xz=$(B.xz), yz=$(B.yz))")

# Rotor GA R³ : encode une rotation
# R = cos(θ/2) + sin(θ/2) * Bxy*e12 + Bxz*e13 + Byz*e23
struct Rotor
    s  :: Float64   # partie scalaire  cos(θ/2)
    xy :: Float64   # bivecteur e12
    xz :: Float64   # bivecteur e13
    yz :: Float64   # bivecteur e23
end

# Rotor identité (aucune rotation)
Rotor() = Rotor(1.0, 0.0, 0.0, 0.0)

# ─────────────────────────────────────────────────────────────
# ALGÈBRE GÉOMÉTRIQUE R³ — ROTORS
# ─────────────────────────────────────────────────────────────

"""
    rotor(B, θ)

Crée un rotor représentant une rotation d'angle θ dans le plan `B`.
`B` est un bivecteur unitaire.
"""
function rotor(B::Bivector, θ::Float64)
    nrm = sqrt(B.xy^2 + B.xz^2 + B.yz^2)
    Bn = nrm == 0.0 ? Bivector(0.0, 0.0, 0.0) : Bivector(B.xy / nrm, B.xz / nrm, B.yz / nrm)
    s  = cos(θ / 2)
    b  = sin(θ / 2)
    Rotor(s, b * Bn.xy, b * Bn.xz, b * Bn.yz)
end

"""
    bivector_from_plane(u, v)

Construit le bivecteur du plan engendré par `u` et `v` (produit extérieur u ∧ v).
"""
function bivector_from_plane(u::Vec3, v::Vec3)
    Bivector(
        u[1]*v[2] - u[2]*v[1],
        u[1]*v[3] - u[3]*v[1],
        u[2]*v[3] - u[3]*v[2]
    )
end


"""
    reverse(R)

Inverse (reverse) d'un rotor : ~R
"""
Base.reverse(R::Rotor) = Rotor(R.s, -R.xy, -R.xz, -R.yz)

"""
    compose(R1, R2)

Compose deux rotors : R2 appliqué après R1.
"""
function compose(R1::Rotor, R2::Rotor)
    Rotor(
        R1.s*R2.s  - R1.xy*R2.xy - R1.xz*R2.xz - R1.yz*R2.yz,
        R1.s*R2.xy + R1.xy*R2.s  + R1.yz*R2.xz - R1.xz*R2.yz,
        R1.s*R2.xz + R1.xz*R2.s  - R1.yz*R2.xy + R1.xy*R2.yz,
        R1.s*R2.yz + R1.yz*R2.s  + R1.xz*R2.xy - R1.xy*R2.xz
    )
end

"""
    apply(R, v)

Applique un rotor à un vecteur : R v ~R (produit sandwich GA)
"""
function apply(R::Rotor, v::Vec3)
    # Produit R * v (vecteur traité comme multivecteur de grade 1)
    # puis * ~R — résultat projeté sur grade 1
    x, y, z = v
    s, xy, xz, yz = R.s, R.xy, R.xz, R.yz

    Vec3(
        (s^2 + xz^2 - xy^2 - yz^2)*x + 2*(xz*yz - s*xy)*y  + 2*(s*xz  + xy*yz)*z,   # non, recalcul propre ci-dessous
        0.0, 0.0
    )
    # Version matricielle équivalente, plus lisible :
    m11 = s^2  + xz^2 - xy^2 - yz^2
    m12 = 2*(xz*yz - s*xy)
    m13 = 2*(s*xz  + xy*yz)   # signe à vérifier selon convention

    m21 = 2*(xz*yz + s*xy)
    m22 = s^2 - xz^2 + xy^2 - yz^2   # Hmm, recalculons proprement
    m23 = 2*(xy*xz - s*yz)

    m31 = 2*(xy*yz - s*xz)
    m32 = 2*(s*yz  + xy*xz)
    m33 = s^2 - xy^2 - xz^2 + yz^2

    Vec3(
        m11*x + m12*y + m13*z,
        m21*x + m22*y + m23*z,
        m31*x + m32*y + m33*z
    )
end

# Raccourcis
(R::Rotor)(v::Vec3) = apply(R, v)
Base.:*(R1::Rotor, R2::Rotor) = compose(R1, R2)

# ─────────────────────────────────────────────────────────────
# CALCUL DE CENTRES VIA GA R³
# ─────────────────────────────────────────────────────────────

"""
    centres_symetrie_rot(centre, rayon, n, B)

Calcule n points équidistants sur un cercle de rayon `rayon`
centré en `centre` et dans le plan `B`.
Utilise les rotors GA pour la symétrie rotationnelle.
"""
function centres_symetrie_rot(centre::Vec3, rayon::Float64, n::Int, B::Bivector=Bivector(1.0, 0.0, 0.0))
    Bn = B
    nrm = sqrt(B.xy^2 + B.xz^2 + B.yz^2)
    if nrm != 0.0
        Bn = Bivector(B.xy / nrm, B.xz / nrm, B.yz / nrm)
    end

    # Normale duale au plan B (sert à construire un vecteur perpendiculaire)
    nvec = Vec3(-Bn.yz, Bn.xz, -Bn.xy)
    perp = abs(nvec[1]) < 0.9 ? Vec3(1,0,0) : Vec3(0,1,0)
    perp = normalize(perp - (perp ⋅ nvec) * nvec)  # Gram-Schmidt

    p0 = centre + rayon * perp
    R  = rotor(Bn, 2π / n)

    centres = Vector{Vec3}(undef, n)
    p = p0
    for k in 1:n
        centres[k] = p
        p = centre + R(p - centre)
    end
    return centres
end

"""
    centres_geodesique(n)

Approximation de n points équidistants sur la sphère unité
via subdivision icosaédrique simplifiée.
"""
function centres_geodesique(n::Int)
    # Golden ratio lattice sur sphère (approximation uniforme)
    φ = (1 + sqrt(5)) / 2
    centres = Vector{Vec3}(undef, n)
    for i in 1:n
        θ = acos(1 - 2*i / n)
        ψ = 2π * i / φ
        centres[i] = Vec3(sin(θ)*cos(ψ), sin(θ)*sin(ψ), cos(θ))
    end
    return centres
end

"""
    milieu(A, B)

Point milieu entre A et B — produit GA simplifié.
"""
milieu(A::Vec3, B::Vec3) = (A + B) / 2

"""
    point_sur_plan(n, d)

Point le plus proche de l'origine sur le plan n⃗·x = d
(projection via produit intérieur GA).
"""
point_sur_plan(n::Vec3, d::Float64) = d * normalize(n)

# ─────────────────────────────────────────────────────────────
# SDF — PRIMITIVES DE BASE
# ─────────────────────────────────────────────────────────────

"""Distance signée : sphère centrée à l'origine."""
sdf_sphere(p::Vec3, r::Float64) = norm(p) - r

"""Distance signée : boîte alignée axes, demi-dimensions b."""
function sdf_box(p::Vec3, b::Vec3)
    q = abs.(p) - b
    norm(max.(q, 0.0)) + min(maximum(q), 0.0)
end

"""Distance signée : cylindre vertical, rayon r, demi-hauteur h."""
function sdf_cylinder(p::Vec3, r::Float64, h::Float64)
    d = abs(Vec3(norm(p[SVector{2,Int}(1,2)]), 0.0, p[3])) - Vec3(r, 0.0, h)
    min(maximum(d), 0.0) + norm(max.(d, 0.0))
end

"""Distance signée : tore dans le plan XY, rayon majeur R, mineur r."""
function sdf_torus(p::Vec3, R::Float64, r::Float64)
    q = Vec3(norm(p[SVector{2,Int}(1,2)]) - R, 0.0, p[3])
    norm(Vec3(q[1], 0.0, q[3])) - r
end

"""Distance signée : capsule entre A et B, rayon r."""
function sdf_capsule(p::Vec3, A::Vec3, B::Vec3, r::Float64)
    AB = B - A
    AP = p - A
    t  = clamp(AP ⋅ AB / (AB ⋅ AB), 0.0, 1.0)
    norm(AP - t * AB) - r
end

"""Distance signée : plan défini par normale n (unitaire) et offset d."""
sdf_plane(p::Vec3, n::Vec3, d::Float64=0.0) = p ⋅ normalize(n) - d

# ─────────────────────────────────────────────────────────────
# SDF — OPÉRATEURS DE COMBINAISON
# ─────────────────────────────────────────────────────────────

sdf_union(a, b)        = min(a, b)
sdf_intersect(a, b)    = max(a, b)
sdf_subtract(a, b)     = max(a, -b)

"""Smooth union (blend organique) avec facteur k."""
function sdf_smooth_union(a::Float64, b::Float64, k::Float64)
    h = clamp(0.5 + 0.5*(b-a)/k, 0.0, 1.0)
    (1-h)*b + h*a - k*h*(1-h)
end

"""Union d'une liste de SDF."""
sdf_union(sdfs::Vector{Float64}) = reduce(sdf_union, sdfs)

"""Smooth union d'une liste."""
sdf_smooth_union(sdfs::Vector{Float64}, k::Float64) =
    reduce((a,b) -> sdf_smooth_union(a, b, k), sdfs)

# ─────────────────────────────────────────────────────────────
# SDF — TRANSFORMATIONS
# ─────────────────────────────────────────────────────────────

"""Translate : ramène p dans le repère local."""
translate(p::Vec3, t::Vec3) = p - t

"""Rotation : applique le rotor inverse au point."""
rotate(p::Vec3, R::Rotor) = reverse(R)(p)

"""Translate + rotate combinés."""
function transform(p::Vec3, t::Vec3, R::Rotor)
    rotate(translate(p, t), R)
end

# ─────────────────────────────────────────────────────────────
# SDF — RÉPÉTITION DANS L'ESPACE
# ─────────────────────────────────────────────────────────────

"""Répétition infinie avec espacement s sur chaque axe."""
function repeat_infinite(p::Vec3, s::Vec3)
    mod.(p .+ s/2, s) .- s/2
end

"""Répétition finie : n_min et n_max sont des Vec3 d'indices."""
function repeat_finite(p::Vec3, s::Vec3, n_min::Vec3, n_max::Vec3)
    id = round.(p ./ s)
    id = clamp.(id, n_min, n_max)
    p - s .* id
end

"""Répétition radiale : ramène p dans le secteur [0, 2π/n]."""
function repeat_radial(p::Vec3, n::Int)
    θ = atan(p[2], p[1])
    θ_rep = mod(θ, 2π/n)
    r = norm(p[SVector{2,Int}(1,2)])
    Vec3(r*cos(θ_rep), r*sin(θ_rep), p[3])
end

# ─────────────────────────────────────────────────────────────
# EXEMPLES DE SCÈNES
# ─────────────────────────────────────────────────────────────

"""
Scène 1 : coque sphérique avec trous radiaux.
"""
function scene_coque_trouee(p::Vec3)
    r_ext, r_int = 10.0, 8.0
    r_trou = 1.5
    n_trous = 8

    # Coque = sphère ext - sphère int
    coque = sdf_subtract(sdf_sphere(p, r_ext), sdf_sphere(p, r_int))

    # Centres des trous calculés via GA (symétrie rotationnelle)
    B = bivector_from_plane(Vec3(1.0, 0.0, 1.0), Vec3(0.0, 1.0, 0.0))
    centres = centres_symetrie_rot(Vec3(0,0,0), 9.0, n_trous, B)

    # Trous = union de sphères aux centres calculés
    trous = sdf_union([sdf_sphere(p - c, r_trou) for c in centres])

    return sdf_subtract(coque, trous)
end

"""
Scène 2 : lattice de capsules sur sphère (structure légère).
"""
function scene_lattice_sphere(p::Vec3)
    n_pts  = 20
    rayon  = 8.0
    r_bras = 0.4

    pts = rayon .* centres_geodesique(n_pts)

    # Connecter chaque point à ses voisins proches
    sdfs = Float64[]
    for i in 1:n_pts, j in (i+1):n_pts
        if norm(pts[i] - pts[j]) < rayon * 0.9
            push!(sdfs, sdf_capsule(p, pts[i], pts[j], r_bras))
        end
    end

    isempty(sdfs) ? Inf : sdf_smooth_union(sdfs, 0.3)
end

"""
Scène 3 : réseau de sphères répétées avec variation.
"""
function scene_reseau(p::Vec3)
    s = Vec3(4.0, 4.0, 4.0)
    id = floor.(p ./ s)
    p_rep = repeat_finite(p, s, Vec3(-3,-3,-1), Vec3(3,3,1))

    # Rayon varie selon la cellule
    r = 1.0 + 0.5 * sin(id[1]*1.7 + id[2]*2.3)
    sdf_sphere(p_rep, r)
end

# ─────────────────────────────────────────────────────────────
# VOXÉLISATION
# ─────────────────────────────────────────────────────────────

"""
    voxelize(scene_fn, bbox_min, bbox_max, resolution)

Évalue la SDF sur une grille régulière.
- scene_fn : fonction Vec3 → Float64
- bbox_min, bbox_max : coins du volume (en mm)
- resolution : taille d'un voxel (en mm)

Retourne (grid, xs, ys, zs)
"""
function voxelize(scene_fn, bbox_min::Vec3, bbox_max::Vec3, resolution::Float64)
    xs = bbox_min[1]:resolution:bbox_max[1]
    ys = bbox_min[2]:resolution:bbox_max[2]
    zs = bbox_min[3]:resolution:bbox_max[3]

    nx, ny, nz = length(xs), length(ys), length(zs)
    grid = Array{Float32}(undef, nx, ny, nz)

    println("Voxélisation : $(nx)×$(ny)×$(nz) = $(nx*ny*nz) points")

    Threads.@threads for k in 1:nz
        for j in 1:ny, i in 1:nx
            p = Vec3(xs[i], ys[j], zs[k])
            grid[i,j,k] = Float32(scene_fn(p))
        end
    end

    return grid, collect(xs), collect(ys), collect(zs)
end

# ─────────────────────────────────────────────────────────────
# EXPORT STL (ASCII, sans dépendance externe)
# ─────────────────────────────────────────────────────────────

"""
    export_stl_ascii(vertices, faces, filename)

Export STL ASCII minimal.
vertices : Vector de Vec3
faces    : Vector de tuples (i, j, k) d'indices 1-based
"""
function export_stl_ascii(vertices::Vector{Vec3}, faces::Vector{NTuple{3,Int}}, filename::String)
    # Filtrer les vertices dupliqués
    unique_vertices = Vec3[]
    index_map = Dict{Vec3, Int}()
    for (idx, v) in enumerate(vertices)
        if !haskey(index_map, v)
            push!(unique_vertices, v)
            index_map[v] = length(unique_vertices)
        end
    end
    
    open(filename, "w") do f
        println(f, "solid sdf_ga_model")
        count = 0
        for (i, j, k) in faces
            # Vérification des indices
            if i < 1 || j < 1 || k < 1 || i > length(vertices) || j > length(vertices) || k > length(vertices)
                continue
            end
            v1, v2, v3 = vertices[i], vertices[j], vertices[k]
            # Utiliser les indices des vertices uniques
            i_unique = index_map[v1]
            j_unique = index_map[v2]
            k_unique = index_map[v3]
            
            nraw = (v2 - v1) × (v3 - v1)
            nlen = norm(nraw)
            if nlen == 0.0
                continue
            end
            n = nraw / nlen
            println(f, "  facet normal $(n[1]) $(n[2]) $(n[3])")
            println(f, "    outer loop")
            println(f, "      vertex $(v1[1]) $(v1[2]) $(v1[3])")
            println(f, "      vertex $(v2[1]) $(v2[2]) $(v2[3])")
            println(f, "      vertex $(v3[1]) $(v3[2]) $(v3[3])")
            println(f, "    endloop")
            println(f, "  endfacet")
            count += 1
        end
        println(f, "endsolid sdf_ga_model")
        println("STL exporté : $filename ($count faces valides)")
    end
end

# ─────────────────────────────────────────────────────────────
# MARCHING CUBES (implémentation minimale)
# ─────────────────────────────────────────────────────────────

# Table des 15 cas de base (index binaire des 8 coins → triangles)
# Version simplifiée : on utilise le package Meshing.jl si disponible,
# sinon on exporte juste la grille binaire en voxels OBJ.

"""
    to_stl_via_meshing(grid, xs, ys, zs, filename)

Utilise Meshing.jl pour Marching Cubes → STL.
Lance `] add Meshing GeometryBasics FileIO MeshIO` si absent.
"""
function to_stl_via_meshing(grid, xs, ys, zs, filename::String)
    try
        algo   = MarchingCubes(iso=0.0f0)
        origin = Point3f(xs[1], ys[1], zs[1])
        widths = Vec3f(xs[2]-xs[1], ys[2]-ys[1], zs[2]-zs[1])
        mesh = isosurface(grid, algo, origin, widths)
        println("Mesh type: ", typeof(mesh))
        if mesh isa Tuple && length(mesh) == 2
            verts, faces = mesh
            println("Vertices: ", length(verts), " Faces: ", length(faces))
            if isempty(faces)
                println("Aucune face générée — surface non détectée")
                return
            end
            # Les indices sont déjà 1-based, pas besoin dajustement
            f = [(Int(t[1]), Int(t[2]), Int(t[3])) for t in faces]
            pts = [Point3f(v...) for v in verts]
            mesh_gb = GeometryBasics.Mesh(pts, GeometryBasics.TriangleFace.(f))
            # Utiliser GeometryBasics pour exporter le maillage
            try
                save(filename, mesh_gb)
                println("STL exporté via GeometryBasics : $(filename)")
            catch e
                println("Erreur avec GeometryBasics: $e")
                v = [Vec3(p[1], p[2], p[3]) for p in pts]
                export_stl_ascii(v, f, filename)
            end
        else
            save(filename, mesh)
            println("STL exporté via Meshing.jl : $(filename)")
        end
    catch e
        println("Meshing.jl non disponible ou API incompatible")
        println("Erreur: $e")
        println("Installe avec : ] add Meshing GeometryBasics FileIO MeshIO")
    end
end

# ─────────────────────────────────────────────────────────────
# PIPELINE PRINCIPAL
# ─────────────────────────────────────────────────────────────

"""
    run_pipeline(scene_fn, output_file; bbox, resolution)

Lance le pipeline complet : SDF → voxels → STL.
"""
function run_pipeline(
    scene_fn,
    output_file::String = "output.stl";
    bbox_min::Vec3 = Vec3(-15, -15, -15),
    bbox_max::Vec3 = Vec3( 15,  15,  15),
    resolution::Float64 = 0.5
)
    println("\n=== Pipeline SDF + GA → STL ===")
    println("Scène     : $output_file")
    println("Volume    : $(bbox_min) → $(bbox_max) mm")
    println("Résolution: $(resolution) mm")
    println("Threads   : $(Threads.nthreads())")

    t0 = time()
    grid, xs, ys, zs = voxelize(scene_fn, bbox_min, bbox_max, resolution)
    println("Voxélisation : $(round(time()-t0, digits=2))s")

    to_stl_via_meshing(grid, xs, ys, zs, output_file)
    println("Total : $(round(time()-t0, digits=2))s")
end

# ─────────────────────────────────────────────────────────────
# POINT D'ENTRÉE — modifie scene_fn et les paramètres ici
# ─────────────────────────────────────────────────────────────

# Choix de la scène :
scene_fn = scene_coque_trouee   # ← change ici
# scene_fn = scene_lattice_sphere
# scene_fn = scene_reseau

run_pipeline(
    scene_fn,
    "output.stl";
    bbox_min   = Vec3(-15, -15, -15),
    bbox_max   = Vec3( 15,  15,  15),
    resolution = 0.1    # en mm — résolution très fine
)
