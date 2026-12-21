# Unsteady periodic D3Q19 flow with local Smagorinsky relaxation time and
# centred Guo body force: u = (j + F/2)/ρ, post-collision momentum j + F.
# Default collision (`:trt`) keeps unprojected populations and exact magic
# parameter Λ = (τ₊ - 1/2)(τ₋ - 1/2) = 3/16 for viscosity-independent halfway
# bounce-back; `:regularized` projects non-equilibrium onto 2nd-order Hermite
# moments (Latt & Chopard) for diagnostic comparison.

@inline function _smagorinsky_tau(f, i, ρ, x, y, z, force, τ, cs2_fac)
    cs2_fac == 0.0 && return τ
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
    xx -= trace; yy -= trace; zz -= trace
    normΠ = sqrt(xx^2 + yy^2 + zz^2 + 2*(xy^2 + xz^2 + yz^2))
    0.5 * (τ + sqrt(τ^2 + cs2_fac * normΠ / ρ))
end

function _transport_collide_trt!(out, f, links, force, τ, cs, indices)
    cs2_fac = 18.0 * sqrt(2.0) * cs * cs
    @inbounds for i in indices
        ρ, x, y, z = _lbm_moments(f, i, force)
        τeff = _smagorinsky_tau(f, i, ρ, x, y, z, force, τ, cs2_fac)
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

function _transport_collide_reg!(out, f, links, force, τ, cs, indices)
    @inbounds for i in indices
        ρ,x,y,z = _lbm_moments(f,i,force)
        xy = -ρ*x*y
        xz = -ρ*x*z + x*force/2
        yz = -ρ*y*z + y*force/2
        xx = -ρ*(1/3 + x*x)
        yy = -ρ*(1/3 + y*y)
        zz = -ρ*(1/3 + z*z) + z*force
        for q in 2:2:18
            a,b,c = _LBM_C[q]
            s = f[q,i]+f[q+1,i]
            xx += a*a*s
            yy += b*b*s
            zz += c*c*s
            xy += a*b*s
            xz += a*c*s
            yz += b*c*s
        end
        # Relax the trace at rate one. Only the deviator sets shear viscosity.
        trace = (xx+yy+zz)/3
        xx -= trace
        yy -= trace
        zz -= trace
        normΠ = sqrt(xx^2 + yy^2 + zz^2 + 2*(xy^2+xz^2+yz^2))
        τeff = (τ + sqrt(τ^2 + 18sqrt(2.0)*cs^2*normΠ/ρ))/2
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
                  lattice_speed=0.009, smagorinsky=0.17, collision=:trt,
                  warmup=12, periods=16)

Periodic D3Q19 flow at prescribed mean volume flow with local Smagorinsky LES.
Uses TRT (`collision=:trt`, default) preserving exact magic parameter `Λ = 3/16`
for timestep-invariant bounce-back walls, or `:regularized` (Latt & Chopard 2nd-order
Hermite projection). Averages over an even number of axial crossing times after
discarding the startup. Passing these checks does not demonstrate spatial convergence.
"""
function lbm_mean_flow(mask::AbstractArray{Bool,3}; dx_m::Real, target_flow_m3_s::Real,
                       water::FluidProps=fluid(:water_20C), lattice_speed=0.009,
                       smagorinsky=0.17, collision::Symbol=:trt,
                       warmup::Int=12, periods::Int=16)
    Base.require_one_based_indexing(mask)
    all(x -> isfinite(x) && x > 0, (dx_m,target_flow_m3_s,water.μ,water.ρ)) ||
        throw(ArgumentError("positive finite flow, spacing and properties required"))
    0 < lattice_speed < 0.1/sqrt(3) && 0 <= smagorinsky <= 1 ||
        throw(ArgumentError("invalid lattice speed or Smagorinsky coefficient"))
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
    cs2_fac = 18.0 * sqrt(2.0) * smagorinsky * smagorinsky
    u = copy(velocity_mean)
    dp = Float64[]
    rates = Float64[]
    chunks = collect(Iterators.partition(eachindex(sites),
                      max(1024,cld(length(sites),Threads.nthreads()))))
    for check in 1:(warmup+periods)*checks
        for step in 1:interval
            if length(chunks) == 1
                collide!(other,f,links,force,τ,smagorinsky,first(chunks))
            else
                Threads.@threads for j in eachindex(chunks)
                    collide!(other,f,links,force,τ,smagorinsky,chunks[j])
                end
            end
            f, other = other, f
        end
        c = _lbm_check!(u,f,force)
        mach = max(mach,c.mach)
        mass_error = max(mass_error,c.mass_error)
        density_error = max(density_error,c.density_error)
        speed = mean(v -> v[3],u)
        if check > warmup*checks
            velocity_mean .+= u
            if cs2_fac > 0.0
                @inbounds for i in eachindex(sites)
                    ρ, x, y, z = _lbm_moments(f, i, force)
                    τeff = _smagorinsky_tau(f, i, ρ, x, y, z, force, τ, cs2_fac)
                    nu_sgs_mean[i] += (τeff - τ) / 3.0
                end
            end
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
       density_error, tau=τ, collision, pressure_samples_Pa=dp, flow_samples_m3_s=rates,
       checks_per_period=checks)
end
