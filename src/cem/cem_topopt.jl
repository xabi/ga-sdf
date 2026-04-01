# ============================================================
#  cem/cem_topopt.jl — TopOptProblem / TopOptSolution
#
#  Maillon CEM qui optimise la distribution de matière
#  à l'intérieur du domaine d'une solution amont.
#
#  Chaîne typique :
#    SpikeProblem → SpikeSolution
#      → CoolingProblem → CoolingSolution
#        → TopOptProblem → TopOptSolution   ← ce fichier
#          → InfillProblem → render
# ============================================================

import Ferrite: ConstraintHandler

# ─────────────────────────────────────────────────────────────
# UTILITAIRE : domaine rectangulaire minimal
# ─────────────────────────────────────────────────────────────

"""
    RectDomain(bbox_min, bbox_max)

`CEMSolution` minimal représentant un solide rectangulaire plein.
Utilisé comme upstream pour `TopOptProblem` quand il n'y a pas de
solution CEM amont (test, prototypage).

```julia
domain = RectDomain(Vec3(0,0,0), Vec3(120,40,8))
prob   = TopOptProblem(domain, params, setup_fn)
```
"""
struct RectDomain <: CEMSolution
    _bbox_min :: Vec3
    _bbox_max :: Vec3
end

function geometry_sdf(d::RectDomain)
    c = (d._bbox_min .+ d._bbox_max) ./ 2f0
    h = (d._bbox_max .- d._bbox_min) ./ 2f0
    p -> sdf_box(p .- c, h)
end

bbox(d::RectDomain)            = (d._bbox_min, d._bbox_max)
remaining_solid(d::RectDomain) = geometry_sdf(d)
base_solid(d::RectDomain)      = geometry_sdf(d)
physics(d::RectDomain)         = (;)

# ─────────────────────────────────────────────────────────────
# PROBLEM
# ─────────────────────────────────────────────────────────────

"""
    TopOptProblem(upstream, params, setup_fn; kwargs...)

Topologie optimale de la distribution de matière dans le domaine
de la solution amont `upstream`.

Le bbox, les contraintes passives (vide hors du solide restant),
et les coordonnées du maillage sont tous déduits automatiquement
de `upstream`.  L'utilisateur ne fournit que les CL et les charges.

# Arguments
- `upstream`  : `CEMSolution` amont (donne `bbox` et `remaining_solid`)
- `params`    : `SIMPParams` — physique, volfrac, rmin, continuation…
- `setup_fn`  : `(m::TopOptMesh, grid, dh) → (ch::ConstraintHandler, f::Vector{Float64})`
                définit les conditions aux limites de Dirichlet et le vecteur charge.

# Arguments optionnels
- `resolution_mm`    : taille d'élément [mm] (défaut 1.0)
- `passive_void_sdf` : zones supplémentaires forcées vides (SDF en coords monde), ou `nothing`
- `passive_solid_sdf`: zones forcées solides (SDF en coords monde), ou `nothing`
- `threshold`        : seuil de densité pour l'extraction SDF (défaut 0.5)

# Exemple
```julia
cooling_sol = solve(CoolingProblem(...))

topopt_pr = TopOptProblem(cooling_sol,
    SIMPParams(volfrac=0.4, rmin=2.0),
    (m, grid, dh) -> begin
        ch = ConstraintHandler(dh)
        add!(ch, Dirichlet(:u, getfacetset(grid, "left"), (x,t)->zeros(3)))
        close!(ch); update!(ch, 0.0)
        f = zeros(ndofs(dh))
        f[3*node_id(m, m.nx, m.ny÷2, m.nz÷2) - 1] = -1.0
        ch, f
    end;
    resolution_mm = 2.0)

topopt_sol = solve(topopt_pr)
sdf_fn = geometry_sdf(topopt_sol)   # Vec3 → Float32, coords monde
```
"""
struct TopOptProblem <: CEMProblem
    upstream         :: CEMSolution
    params           :: SIMPParams
    setup_fn         :: Any      # (m, grid, dh) -> (ch, f)
    resolution_mm    :: Float32
    passive_void_sdf :: Any      # Vec3→Float32 en coords monde, ou nothing
    passive_solid_sdf:: Any      # Vec3→Float32 en coords monde, ou nothing
    threshold        :: Float32
end

function TopOptProblem(upstream::CEMSolution,
                       params::SIMPParams,
                       setup_fn;
                       resolution_mm     = 1.0,
                       passive_void_sdf  = nothing,
                       passive_solid_sdf = nothing,
                       threshold         = 0.5)
    TopOptProblem(upstream, params, setup_fn,
                  Float32(resolution_mm),
                  passive_void_sdf, passive_solid_sdf,
                  Float32(threshold))
end

# ─────────────────────────────────────────────────────────────
# SOLUTION
# ─────────────────────────────────────────────────────────────

struct TopOptSolution <: CEMSolution
    problem   :: TopOptProblem
    result    :: TopOptResult   # résultat simp_solve complet
    _sdf_fn   :: Function       # Vec3 → Float32, coords monde, convention ga-sdf
    _bbox_min :: Vec3
    _bbox_max :: Vec3
end

# Protocole CEM ───────────────────────────────────────────────

geometry_sdf(s::TopOptSolution)    = s._sdf_fn
bbox(s::TopOptSolution)            = (s._bbox_min, s._bbox_max)
remaining_solid(s::TopOptSolution) = s._sdf_fn
base_solid(s::TopOptSolution)      = base_solid(s.problem.upstream)

# Déléguer le protocole fluide à l'amont (ports, canaux inchangés)
entry_sdf(s::TopOptSolution)       = entry_sdf(s.problem.upstream)
exit_sdf(s::TopOptSolution)        = exit_sdf(s.problem.upstream)
port_positions(s::TopOptSolution)  = port_positions(s.problem.upstream)
port_exits(s::TopOptSolution)      = port_exits(s.problem.upstream)
channel_radius(s::TopOptSolution)  = channel_radius(s.problem.upstream)

physics(s::TopOptSolution) = (
    compliance = s.result.compliance[end],
    converged  = s.result.converged,
    iter       = s.result.iter,
    volfrac    = s.problem.params.volfrac,
    upstream   = physics(s.problem.upstream),
)

# ─────────────────────────────────────────────────────────────
# SOLVER
# ─────────────────────────────────────────────────────────────

"""
    solve(::TopOptProblem; verbose=true) → TopOptSolution
"""
function solve(prob::TopOptProblem; verbose=true)
    bmin, bmax = bbox(prob.upstream)
    lx = Float64(bmax[1] - bmin[1])
    ly = Float64(bmax[2] - bmin[2])
    lz = Float64(bmax[3] - bmin[3])
    r  = Float64(prob.resolution_mm)

    nx = max(2, round(Int, lx / r))
    ny = max(2, round(Int, ly / r))
    nz = max(2, round(Int, lz / r))

    verbose && @printf(
        "TopOptProblem : domaine %.1f×%.1f×%.1f mm → %d×%d×%d éléments (%d total)\n",
        lx, ly, lz, nx, ny, nz, nx*ny*nz)

    m    = TopOptMesh(nx, ny, nz; lx=lx, ly=ly, lz=lz)
    grid = ferrite_grid(m)
    dh   = setup_dofhandler(prob.params, grid)
    ch, f = prob.setup_fn(m, grid, dh)

    # ── Contraintes passives ────────────────────────────────
    # Les centres d'éléments sont en coords locales [0,lx]×[0,ly]×[0,lz].
    # Les SDF amont sont en coords monde → on ajoute bmin pour convertir.
    ox = Float32(bmin[1]); oy = Float32(bmin[2]); oz = Float32(bmin[3])
    offset = Vec3(ox, oy, oz)

    rs = remaining_solid(prob.upstream)

    # Vide imposé : hors du remaining_solid amont
    # rs(p_monde) > 0 → hors matière → forcer vide
    # passive_from_sdf : sdf_void(p_local) < 0 → forcer vide
    # → sdf_void(p_local) = -rs(p_local + offset)
    void_sdf = p -> -rs(p + offset)

    # Combiner avec le passive_void_sdf utilisateur (si fourni)
    if prob.passive_void_sdf !== nothing
        uv = prob.passive_void_sdf
        void_sdf = let v0=void_sdf, uv=uv, off=offset
            p -> min(v0(p), uv(p + off))
        end
    end

    # Solide imposé utilisateur (si fourni)
    solid_sdf = prob.passive_solid_sdf === nothing ? nothing :
        let ss=prob.passive_solid_sdf, off=offset
            p -> ss(p + off)
        end

    passive_solid, passive_void = passive_from_sdf(m, solid_sdf, void_sdf)

    verbose && @printf(
        "  passive : %d solide  %d vide  (%d libres)\n",
        length(passive_solid), length(passive_void),
        nelems(m) - length(passive_solid) - length(passive_void))

    # ── Optimisation ────────────────────────────────────────
    result = simp_solve(prob.params, m, ch, f;
                        passive_solid = passive_solid,
                        passive_void  = passive_void)

    # ── SDF en coords monde ─────────────────────────────────
    # topopt_to_sdf_fn opère en coords locales → wrapper coords monde
    sdf_local = topopt_to_sdf_fn(result; threshold=Float64(prob.threshold))
    sdf_world = let s=sdf_local, off=offset
        p -> s(p - off)
    end

    TopOptSolution(prob, result, sdf_world, bmin, bmax)
end
