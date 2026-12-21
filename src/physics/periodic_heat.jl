# Conservative finite-volume transport driven by a periodic LBM velocity field.
# Six face velocities are outward from each voxel. Remove the divergence due
# to interpolation from cell centres by a periodic graph Poisson projection.
function _heat_faces(mask, sites, velocity)
    ids = zeros(Int, size(mask))
    ids[sites] .= eachindex(sites)
    nbr = zeros(Int,6,length(sites))
    flux = zeros(6,length(sites))
    for (i,p) in enumerate(sites), q in 1:6
        axis = (q+1)÷2
        sign = isodd(q) ? 1 : -1
        other = Base.setindex(Tuple(p),mod1(p[axis]+sign,size(mask,axis)),axis)
        j = ids[other...]
        nbr[q,i] = j
        j == 0 && continue
        flux[q,i] = sign*(velocity[i][axis]+velocity[j][axis])/2
    end
    rhs = vec(sum(flux; dims=1))
    rhs .-= mean(rhs)
    potential = zeros(length(rhs))
    direction = copy(rhs)
    product = similar(rhs)
    rr = dot(rhs,rhs)
    tol = sum(abs2,flux)*1e-22
    for _ in 1:1000
        rr <= tol && break
        @inbounds for i in eachindex(rhs)
            a = 0.0
            for q in 1:6
                j = nbr[q,i]
                j == 0 || (a += direction[i]-direction[j])
            end
            product[i] = a
        end
        step = rr/dot(direction,product)
        potential .+= step .* direction
        rhs .-= step .* product
        next = dot(rhs,rhs)
        direction .= rhs .+ (next/rr) .* direction
        rr = next
    end
    rr <= tol || error("face flux projection did not converge")
    for i in eachindex(sites), q in 1:6
        j = nbr[q,i]
        j == 0 || (flux[q,i] -= potential[i]-potential[j])
    end
    nbr, flux
end

# Conservative 2nd-order van Leer TVD deferred-correction source (exact telescopic sum = 0).
# For every interior face with outflow flux[q,i] > 0 from i → j, computes
#   δ = 0.5 * flux[q,i] * ψ(r) * (θ[j] - θ[i])
# where r = (θ[i] - θ_upwind) / (θ[j] - θ[i]); at a halfway Dirichlet wall (θ_wall = 0),
# the ghost temperature is -θ[i] so Δ_up = 2θ[i].
function _tvd_correction!(corr, θ, nbr_raw, flux)
    fill!(corr, 0.0)
    @inbounds for i in eachindex(θ), q in 1:6
        f = flux[q, i]
        f > 0.0 || continue
        j = nbr_raw[q, i]
        (j == 0 || j == i) && continue
        dn = θ[j] - θ[i]
        abs(dn) > 1e-30 || continue
        opp = isodd(q) ? q + 1 : q - 1
        u = nbr_raw[opp, i]
        up = u == 0 ? 2.0 * θ[i] : (θ[i] - θ[u])
        r = up / dn
        r > 0.0 || continue
        ψ = (2.0 * r) / (1.0 + r)   # van Leer TVD limiter: 2nd-order on smooth profiles, bounded [0, 2]
        δ = 0.5 * f * ψ * dn
        corr[i] -= δ
        corr[j] += δ
    end
    corr
end

# Solve Spalding's smooth law of the wall for y⁺ given Re_y = u_t * y / ν:
#   y⁺(u⁺) = u⁺ + exp(-κB) * (exp(κu⁺) - 1 - κu⁺ - (κu⁺)²/2 - (κu⁺)³/6)
#   u⁺ * y⁺(u⁺) = Re_y
# Reduces smoothly to y⁺ = √Re_y in the viscous sublayer and log-law for y⁺ ≫ 10.
function _spalding_yplus(Re_y::Float64)
    Re_y <= 1e-12 && return 0.0
    Re_y < 1.0 && return sqrt(Re_y)
    κ = 0.41
    E_inv = exp(-κ * 5.2)
    # Initial guess: harmonic blend of viscous (√Re_y) and log-law estimates
    u_visc = sqrt(Re_y)
    u_log  = max(log(max(Re_y, 10.0)) / κ + 3.0, 1.0)
    u = min(u_visc, u_log)
    for _ in 1:12
        ku = κ * u
        ek = exp(min(ku, 40.0))
        poly = ek - 1.0 - ku - 0.5 * ku^2 - (ku^3) / 6.0
        dpoly = κ * (ek - 1.0 - ku - 0.5 * ku^2)
        yp = u + E_inv * poly
        dyp = 1.0 + E_inv * dpoly
        f  = u * yp - Re_y
        df = yp + u * dyp
        du = f / df
        u = max(u - du, 1e-6)
        abs(du) <= 1e-10 * u && break
    end
    Re_y / u
end

# Kader (1981) thermal wall function enhancement factor E = (Pr · y⁺) / T⁺(y⁺, Pr) ≥ 1.
# Returns 1.0 identically in the conductive sublayer (y⁺ → 0) so laminar flows are unchanged.
@inline function _kader_wall_factor(yplus::Float64, Pr::Float64)
    yplus <= 1e-4 && return 1.0
    py = Pr * yplus
    Γ = (0.01 * py^4) / (1.0 + 5.0 * Pr^3 * yplus)
    β = (3.85 * cbrt(Pr) - 1.3)^2 + 2.12 * log(Pr)
    # Guard exp(-1/Γ) against underflow/zero-division
    term_log = Γ > 1e-3 ? (2.12 * log1p(yplus) + β) * exp(-1.0 / Γ) : 0.0
    Tplus = py * exp(-Γ) + term_log
    max(py / Tplus, 1.0)
end

"""
    periodic_heat(mask, flow; water, wet_area_m2, Dh_m,
                  scheme=:tvd, Pr_t=nothing, wall_model=:molecular,
                  tolerance=1e-6, max_iters=20000)

Solve steady advection and diffusion on the mean LBM field. The wall temperature
rises by 1 K per metre in z; its difference from the fluid temperature is periodic.
Returns a bulk heat transfer coefficient `h_W_m2K` and `Nu`.

- `scheme=:tvd` (default) uses a conservative 2nd-order **van Leer TVD** scheme
  via deferred correction to eliminate 1st-order upwind numerical diffusion;
  `scheme=:upwind` selects the 1st-order upwind baseline.
- `Pr_t` (e.g. `0.85`): when set and `flow` provides `nu_sgs_m2_s`, adds subgrid
  turbulent thermal diffusivity `α_t = nu_sgs / Pr_t` across interior fluid faces
  (harmonic mean). Leave `Pr_t=nothing` (default) for molecular diffusivity only.
- `wall_model=:molecular` (default) uses halfway molecular conduction `2κ_mol`;
  `wall_model=:kader` applies the **Kader (1981)** thermal wall function (with
  Spalding `u_τ` from tangential velocity at `y = dx/2`), smoothly reducing to
  molecular conduction in laminar sublayers (`y⁺ → 0`) while modeling unresolved
  turbulent thermal boundary layers (`δ_T < dx/2`) on coarse grids.
"""
function periodic_heat(mask::AbstractArray{Bool,3}, flow; water::FluidProps,
                       wet_area_m2, Dh_m, scheme::Symbol=:tvd,
                       Pr_t::Union{Real,Nothing}=nothing,
                       wall_model::Symbol=:molecular,
                       tolerance=1e-6, max_iters::Int=20000)
    (; sites, velocity_m_s, dx_m) = flow
    sites == findall(mask) && length(sites) == length(velocity_m_s) ||
        throw(ArgumentError("flow and fluid mask must match"))
    all(x -> isfinite(x) && x>0, (wet_area_m2,Dh_m,dx_m,water.k,water.cp,water.ρ)) &&
        0 < tolerance < 1 && max_iters > 0 || throw(ArgumentError("invalid thermal inputs"))
    scheme in (:tvd, :upwind) ||
        throw(ArgumentError("scheme must be :tvd or :upwind (got :$scheme)"))
    wall_model in (:molecular, :kader) ||
        throw(ArgumentError("wall_model must be :molecular or :kader (got :$wall_model)"))
    use_turb = !isnothing(Pr_t)
    if use_turb
        isfinite(Pr_t) && Pr_t > 0 || throw(ArgumentError("Pr_t must be positive finite"))
        hasproperty(flow, :nu_sgs_m2_s) && length(flow.nu_sgs_m2_s) == length(sites) ||
            throw(ArgumentError("Pr_t requires flow.nu_sgs_m2_s matching sites"))
    end
    nbr_raw, flux = _heat_faces(mask,sites,velocity_m_s)
    vz = (flux[5,:] .- flux[6,:]) ./ 2
    sum(vz) > 0 || throw(ArgumentError("expected positive axial flow"))
    # Projection at staircased walls can change the net discharge. Restore
    # the LBM volume flux without changing the zero-divergence constraint.
    correction = sum(v -> v[3],velocity_m_s)/sum(vz)
    correction > 0 || throw(ArgumentError("expected positive mean flow"))
    flux .*= correction
    vz .*= correction
    α_mol = water.k / (water.ρ * water.cp)
    κ_mol = α_mol / dx_m
    ν_mol = water.μ / water.ρ
    Pr_mol = water.Pr
    use_kader = wall_model === :kader
    α_eff = use_turb ? [α_mol + max(Float64(ν), 0.0) / Float64(Pr_t) for ν in flow.nu_sgs_m2_s] :
                       Float64[]
    src = vz .* dx_m
    nbr = copy(nbr_raw)
    diag = zeros(length(sites))
    walls = zeros(length(sites))
    weight = similar(flux)
    max_pe = 0.0
    max_yplus = 0.0
    for i in eachindex(sites), q in 1:6
        j = nbr[q,i]
        if j == 0
            if use_kader
                # Tangential speed parallel to wall face q at halfway distance y = dx/2
                axis = (q + 1) ÷ 2
                vi = velocity_m_s[i]
                ut = axis == 1 ? hypot(vi[2], vi[3]) :
                     axis == 2 ? hypot(vi[1], vi[3]) :
                                 hypot(vi[1], vi[2])
                yp = _spalding_yplus(ut * (0.5 * dx_m) / ν_mol)
                max_yplus = max(max_yplus, yp)
                walls[i] += 2κ_mol * _kader_wall_factor(yp, Pr_mol)
            else
                walls[i] += 2κ_mol
            end
            weight[q,i] = 0
            nbr[q,i] = i
        elseif j == i
            weight[q,i] = 0 # one periodic layer
        else
            κ_face = use_turb ? (2.0 * α_eff[i] * α_eff[j] / (α_eff[i] + α_eff[j])) / dx_m : κ_mol
            max_pe = max(max_pe, abs(flux[q,i]) / κ_face)
            weight[q,i] = κ_face + max(-flux[q,i],0)
            diag[i] += κ_face + max(flux[q,i],0)
        end
    end
    sum(walls) > 0 || throw(ArgumentError("expected a solid wall"))
    diag .+= walls
    source = sum(src)
    θ = fill(source/sum(walls),length(sites))
    corr = zeros(length(sites))
    corr_new = zeros(length(sites))
    src_eff = copy(src)
    src_norm = norm(src)
    residual = energy_error = Inf
    iterations = 0
    is_tvd = scheme === :tvd
    for it in 1:max_iters
        if is_tvd && (it == 1 || (it - 1) % 5 == 0)
            _tvd_correction!(corr_new, θ, nbr_raw, flux)
            if it == 1
                copyto!(corr, corr_new)
            else
                @. corr = 0.5 * corr_new + 0.5 * corr
            end
            @. src_eff = src + corr
        end
        @inbounds for i in eachindex(θ)
            value = src_eff[i]
            for q in 1:6
                value += weight[q,i]*θ[nbr[q,i]]
            end
            θ[i] = value / diag[i]
        end
        (it % 10 == 0 || it == max_iters) || continue
        iterations = it
        if is_tvd
            _tvd_correction!(corr_new, θ, nbr_raw, flux)
            @. src_eff = src + corr_new
        end
        wall_flux = dot(θ,walls)
        energy_error = abs(wall_flux/source - 1)
        err = 0.0
        @inbounds for i in eachindex(θ)
            local_balance = src_eff[i]-diag[i]*θ[i]
            for q in 1:6
                local_balance += weight[q,i]*θ[nbr[q,i]]
            end
            err += local_balance^2
        end
        residual = sqrt(err)/src_norm
        max(residual,energy_error) < tolerance && break
        # Accelerate the slowly decaying uniform mode. Both residuals above
        # are checked after free sweeps, before applying this correction.
        it < max_iters && wall_flux > 0 && (θ .*= source/wall_flux)
    end
    bulk = dot(θ,vz)/sum(vz)
    heat_W = water.ρ*water.cp*dx_m^2*dot(θ,walls)
    converged = max(residual,energy_error) < tolerance && bulk > 0 && heat_W > 0
    h = converged ? heat_W/(wet_area_m2*bulk) : missing
    (; converged, iterations, residual, energy_error, h_W_m2K=h, Nu=h*Dh_m/water.k,
       heat_W, bulk_deficit_K=bulk, deficit_K=θ, flow_m3_s=mean(vz)*length(sites)*dx_m^2/size(mask,3),
       flux_correction=correction, max_cell_Pe=max_pe, max_yplus, scheme, Pr_t, wall_model)
end
