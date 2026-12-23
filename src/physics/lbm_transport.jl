# Unsteady periodic D3Q19 flow with a local sub-grid relaxation time and
# centred Guo body force: u = (j + F/2)/ρ, post-collision momentum j + F.
# Default collision (`:trt`) keeps unprojected populations and exact magic
# parameter Λ = (τ₊ - 1/2)(τ₋ - 1/2) = 3/16 for viscosity-independent halfway
# bounce-back; `:regularized` projects non-equilibrium onto 2nd-order Hermite
# moments (Latt & Chopard) for diagnostic comparison.
#
# Sub-grid models (lattice units, Δ = Δt = 1, S = -3Π_neq/(2ρτ_eff), |S| = √(2 S:S)):
# - `:smagorinsky`    ν_t = Cs² |S|. Active in any shear, laminar flows included.
# - `:shear_improved` ν_t = Cs² max(|S| - |⟨S⟩|, 0) (Lévêque, Toschi, Shao & Bertoglio,
#   J. Fluid Mech. 570, 2007). ⟨S⟩ is a per-site exponential running mean of the strain,
#   so the eddy viscosity vanishes in a steady laminar flow and only acts on fluctuations.

struct _SGSState
    kind::Symbol
    cs2::Float64
    α::Float64                 # running-mean weight per time step
    Sbar::Matrix{Float64}      # 6 × N mean strain (xx, yy, zz, xy, xz, yz)
    tau::Vector{Float64}       # last effective relaxation time per site
end

# Deviatoric non-equilibrium second moment with the Guo half-force correction.
@inline function _neq_deviator(f, i, ρ, x, y, z, force)
    @inbounds begin
        xy = -ρ*x*y
        xz = -ρ*x*z + x*force/2
        yz = -ρ*y*z + y*force/2
        xx = -ρ*(1/3 + x*x)
        yy = -ρ*(1/3 + y*y)
        zz = -ρ*(1/3 + z*z) + z*force
        for q in 2:2:18
            a, b, c = _LBM_C[q]
            s = f[q,i] + f[q+1,i]
            xx += a*a*s; yy += b*b*s; zz += c*c*s
            xy += a*b*s; xz += a*c*s; yz += b*c*s
        end
    end
    trace = (xx + yy + zz) / 3
    xx - trace, yy - trace, zz - trace, xy, xz, yz
end

@inline _frob(xx, yy, zz, xy, xz, yz) = sqrt(xx^2 + yy^2 + zz^2 + 2*(xy^2 + xz^2 + yz^2))

# Effective relaxation time τ + 3ν_t, solved implicitly in τ_eff because Π_neq ∝ τ_eff S.
@inline function _sgs_tau!(sgs::_SGSState, i, ρ, τ, Π)
    sgs.kind === :none && return τ
    a = 1.5*sqrt(2.0)*_frob(Π...)/ρ          # √2|Π|·3/(2ρ) = τ_eff |S|
    @inbounds if sgs.kind === :smagorinsky
        τeff = 0.5*(τ + sqrt(τ^2 + 12*sgs.cs2*a))
    else
        S = sgs.Sbar
        m = sqrt(2.0)*_frob(S[1,i], S[2,i], S[3,i], S[4,i], S[5,i], S[6,i])
        b = τ - 3*sgs.cs2*m
        τeff = max(τ, 0.5*(b + sqrt(b^2 + 12*sgs.cs2*a)))
        k, α = -1.5/(ρ*τeff), sgs.α
        for c in 1:6
            S[c,i] += α*(k*Π[c] - S[c,i])
        end
    end
    @inbounds sgs.tau[i] = τeff
    τeff
end

function _transport_collide_trt!(out, f, links, force, τ, sgs, indices)
    @inbounds for i in indices
        ρ, x, y, z = _lbm_moments(f, i, force)
        τeff = sgs.kind === :none ? τ :
               _sgs_tau!(sgs, i, ρ, τ, _neq_deviator(f, i, ρ, x, y, z, force))
        even = 1.0 / τeff
        odd  = 1.0 / (0.5 + (3/16) / (τeff - 0.5))
        base = 1.0 - 1.5 * (x*x + y*y + z*z)
        out[1,i] = (1 - even)*f[1,i] + _LBM_W[1]*(even*ρ*base - (1 - even/2)*3force*z)
        for q in 2:2:18
            cx, cy, cz = _LBM_C[q]
            cu = cx*x + cy*y + cz*z
            a, b = f[q,i], f[q+1,i]
            s = (1 - even)*(a + b)/2 + _LBM_W[q]*(even*ρ*(base + 4.5*cu*cu) +
                                                  (1 - even/2)*3force*(3cu*cz - z))
            d = (1 - odd)*(a - b)/2 + _LBM_W[q]*(odd*ρ*3cu + (1 - odd/2)*3force*cz)
            out[links[q,i]]   = s + d
            out[links[q+1,i]] = s - d
        end
    end
end

function _transport_collide_reg!(out, f, links, force, τ, sgs, indices)
    @inbounds for i in indices
        ρ,x,y,z = _lbm_moments(f,i,force)
        # Relax the trace at rate one. Only the deviator sets shear viscosity.
        Π = _neq_deviator(f, i, ρ, x, y, z, force)
        xx, yy, zz, xy, xz, yz = Π
        τeff = _sgs_tau!(sgs, i, ρ, τ, Π)
        relax = 1 - 1/τeff
        # Post-collision second moment relative to the isotropic part.
        xx = ρ*x*x + relax*xx
        yy = ρ*y*y + relax*yy
        zz = ρ*z*z + relax*zz + z*force
        xy = ρ*x*y + relax*xy
        xz = ρ*x*z + relax*xz + x*force/2
        yz = ρ*y*z + relax*yz + y*force/2
        base = ρ - 1.5*(xx+yy+zz)
        out[1,i] = base/3
        for q in 2:2:18
            a,b,c = _LBM_C[q]
            second = a*a*xx+b*b*yy+c*c*zz+2*(a*b*xy+a*c*xz+b*c*yz)
            even = _LBM_W[q]*(base+4.5second)
            odd = 3*_LBM_W[q]*(ρ*(a*x+b*y+c*z)+c*force/2)
            out[links[q,i]] = even+odd
            out[links[q+1,i]] = even-odd
        end
    end
end

"""
    lbm_mean_flow(mask; dx_m, target_flow_m3_s, water=fluid(:water_20C),
                  lattice_speed=0.009, smagorinsky=0.17, sgs=:shear_improved,
                  sgs_window=1.0, collision=:trt, warmup=12, periods=16, on_sample=nothing)

Periodic D3Q19 flow at prescribed mean volume flow with a local sub-grid model of
coefficient `Cs = smagorinsky` (`smagorinsky=0` disables it):
- `sgs=:shear_improved` (default): shear-improved Smagorinsky (Lévêque et al. 2007),
  `ν_t = (Cs Δ)² max(|S| − |⟨S⟩|, 0)`, with `⟨S⟩` a per-site running mean over
  `sgs_window` axial crossing times. It vanishes in steady laminar flow.
- `sgs=:smagorinsky`: classic `ν_t = (Cs Δ)² |S|`, which also acts on laminar shear
  (≈ +17 % pressure drop on an 8 mm gyroid at Re 105). Kept for comparison.
- `sgs=:none`: no eddy viscosity.

Uses TRT (`collision=:trt`, default) preserving exact magic parameter `Λ = 3/16`
for timestep-invariant bounce-back walls, or `:regularized` (Latt & Chopard 2nd-order
Hermite projection). Averages over an even number of axial crossing times after
discarding the startup. Passing these checks does not demonstrate spatial convergence.

An optional `on_sample` callback receives a named tuple at each flow check.
`index` counts checks from the end of warmup (zero is the last warmup check).
The borrowed `velocity_lattice` array is in `findall(mask)` order. Do not mutate
or retain it. Multiply by `velocity_scale` for m/s. `interval_s` is the elapsed
time between checks.
"""
function lbm_mean_flow(mask::AbstractArray{Bool,3}; dx_m::Real, target_flow_m3_s::Real,
                       water::FluidProps=fluid(:water_20C), lattice_speed=0.009,
                       smagorinsky=0.17, sgs::Symbol=:shear_improved, sgs_window=1.0,
                       collision::Symbol=:trt, warmup::Int=12, periods::Int=16, on_sample=nothing)
    Base.require_one_based_indexing(mask)
    all(x -> isfinite(x) && x > 0, (dx_m,target_flow_m3_s,water.μ,water.ρ)) ||
        throw(ArgumentError("positive finite flow, spacing and properties required"))
    0 < lattice_speed < 0.1/sqrt(3) && 0 <= smagorinsky <= 1 ||
        throw(ArgumentError("invalid lattice speed or Smagorinsky coefficient"))
    sgs in (:shear_improved, :smagorinsky, :none) ||
        throw(ArgumentError("sgs must be :shear_improved, :smagorinsky or :none (got :$sgs)"))
    isfinite(sgs_window) && sgs_window > 0 || throw(ArgumentError("sgs_window must be positive"))
    smagorinsky == 0 && (sgs = :none)
    collision in (:trt, :regularized) ||
        throw(ArgumentError("collision must be :trt or :regularized (got :$collision)"))
    warmup >= 1 && periods >= 2 && iseven(periods) ||
        throw(ArgumentError("need warmup and two equal sampling windows"))
    collide! = collision === :trt ? _transport_collide_trt! : _transport_collide_reg!
    sites = findall(mask)
    0 < length(sites) < length(mask) || throw(ArgumentError("need fluid and walls"))
    links = _lbm_links(mask, sites)
    _lbm_check_path(links)
    dx = Float64(dx_m)
    area = length(sites)*dx^2/size(mask,3)
    velocity = target_flow_m3_s/area
    dt = lattice_speed*dx/velocity
    τ = 0.5 + 3*water.μ*dt/(water.ρ*dx^2)
    interval = 2*size(mask,3)
    checks = round(Int, size(mask,3)/(interval*lattice_speed))
    scale = water.ρ*dx^2*size(mask,3)/dt^2
    force = 0.12*lattice_speed/interval
    previous = mach = mass_error = density_error = 0.0
    f = repeat(collect(_LBM_W), 1, length(sites))
    other = similar(f)
    velocity_mean = fill(zero(SVector{3,Float64}), length(sites))
    nu_sgs_mean = zeros(Float64, length(sites))
    model = _SGSState(sgs, Float64(smagorinsky)^2, lattice_speed/(sgs_window*size(mask,3)),
                      zeros(Float64, sgs === :shear_improved ? 6 : 0, length(sites)),
                      fill(τ, length(sites)))
    u = copy(velocity_mean)
    dp = Float64[]
    rates = Float64[]
    chunks = collect(Iterators.partition(eachindex(sites),
                      max(1024,cld(length(sites),Threads.nthreads()))))
    for check in 1:(warmup+periods)*checks
        for step in 1:interval
            if length(chunks) == 1
                collide!(other,f,links,force,τ,model,first(chunks))
            else
                Threads.@threads for j in eachindex(chunks)
                    collide!(other,f,links,force,τ,model,chunks[j])
                end
            end
            f, other = other, f
        end
        c = _lbm_check!(u,f,force)
        mach = max(mach,c.mach)
        mass_error = max(mass_error,c.mass_error)
        density_error = max(density_error,c.density_error)
        speed = mean(v -> v[3],u)
        if on_sample !== nothing
            on_sample((; index=check-warmup*checks, checks_per_period=checks,
                        velocity_lattice=u, velocity_scale=dx/dt, interval_s=interval*dt))
        end
        if check > warmup*checks
            velocity_mean .+= u
            sgs === :none || (nu_sgs_mean .+= (model.tau .- τ) ./ 3.0)
            push!(dp, force*scale)
            push!(rates, speed*dx/dt*area)
        end
        force += (0.12*(lattice_speed-speed)-0.7*(speed-previous))/interval
        previous = speed
    end
    velocity_mean .*= dx/(dt*length(dp))
    nu_sgs_mean .*= dx^2/(dt*length(dp))
    mid = length(dp) ÷ 2
    dp_Pa = mean(dp)
    drift = abs(mean(view(dp,1:mid))-mean(view(dp,mid+1:length(dp))))/abs(dp_Pa)
    flow_error = mean(rates)/target_flow_m3_s-1
    settled = dp_Pa > 0 && drift < 0.05 && abs(flow_error) < 0.005 && mass_error < 1e-9
    (; sites, velocity_m_s=velocity_mean, nu_sgs_m2_s=nu_sgs_mean, dx_m=dx, dt_s=dt,
       flow_m3_s=mean(rates), dp_Pa, flow_error, drift, settled, mach, mass_error,
       density_error, tau=τ, collision, sgs, pressure_samples_Pa=dp, flow_samples_m3_s=rates,
       checks_per_period=checks)
end
