# D3Q19, BGK (τ = 1) or two relaxation times, Guo forcing along +z.
# Each moving direction is followed by its opposite. Only fluid sites carry
# distributions. All external faces are periodic, including transverse faces.
const _LBM_C = ((0,0,0),
    (1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1),
    (1,1,0), (-1,-1,0), (1,-1,0), (-1,1,0),
    (1,0,1), (-1,0,-1), (1,0,-1), (-1,0,1),
    (0,1,1), (0,-1,-1), (0,1,-1), (0,-1,1))
const _LBM_W = ntuple(q -> q == 1 ? 1/3 : q <= 7 ? 1/18 : 1/36, 19)

function _lbm_links(mask, sites)
    nx, ny, nz = size(mask)
    length(sites) <= typemax(Int32) ÷ 19 || throw(ArgumentError("too many fluid sites"))
    id = zeros(Int32, size(mask))
    for (i, p) in enumerate(sites)
        id[p] = i
    end
    # Streaming is a permutation of all (direction, site) pairs. At a wall
    # the outgoing population returns to this site, halfway bounce-back.
    links = Matrix{Int32}(undef, 19, length(sites))
    for (i, p) in enumerate(sites), q in 1:19
        x, y, z = _LBM_C[q]
        j = id[mod1(p[1]+x, nx), mod1(p[2]+y, ny), mod1(p[3]+z, nz)]
        opposite = q == 1 ? 1 : xor(q, 1)
        links[q,i] = j == 0 ? 19*(i-1) + opposite : 19*(j-1) + q
    end
    links
end

# Check that the selected fluid is connected and winds around the z period.
# A pocket spanning the seam alone can touch both faces without carrying flow.
function _lbm_check_path(links)
    height = fill(typemin(Int), size(links, 2))
    height[1] = 0
    queue = [1]
    winds = false
    for i in queue, q in 2:19
        dest = links[q,i]
        mod1(dest, 19) == q || continue  # reflected link
        j = cld(dest, 19)
        z = height[i] + _LBM_C[q][3]
        if height[j] == typemin(Int)
            height[j] = z
            push!(queue, j)
        elseif height[j] != z
            winds = true
        end
    end
    length(queue) == length(height) || throw(ArgumentError("select one connected fluid region"))
    winds || throw(ArgumentError("fluid has no periodic flow path along z"))
end

@inline function _lbm_moments(f, i, force)
    # Sum opposite pairs before forming the momentum, especially at low Mach.
    @inbounds begin
        ρ = f[1,i]
        x = y = 0.0
        z = force / 2
        for q in 2:2:18
            ρ += f[q,i] + f[q+1,i]
            d = f[q,i] - f[q+1,i]
            cx, cy, cz = _LBM_C[q]
            x += d*cx
            y += d*cy
            z += d*cz
        end
    end
    ρ, x/ρ, y/ρ, z/ρ
end

function _lbm_step!(out, f, links, force, indices, rates)
    even, odd = rates
    @inbounds for i in indices
        ρ, x, y, z = _lbm_moments(f, i, force)
        base = 1 - 1.5 * (x*x + y*y + z*z)
        # Relax the symmetric and antisymmetric parts of each opposite
        # pair, including the corresponding (1 - ω/2) Guo source.
        out[1,i] = (1-even)*f[1,i] + _LBM_W[1]*(even*ρ*base - (1-even/2)*3force*z)
        for q in 2:2:18
            cx, cy, cz = _LBM_C[q]
            cu = cx*x + cy*y + cz*z
            a, b = f[q,i], f[q+1,i]
            s = (1-even)*(a+b)/2 + _LBM_W[q] * (even*ρ*(base + 4.5cu*cu) +
                                                (1-even/2)*3force*(3cu*cz-z))
            d = (1-odd)*(a-b)/2 + _LBM_W[q] * (odd*ρ*3cu + (1-odd/2)*3force*cz)
            out[links[q,i]] = s + d
            out[links[q+1,i]] = s - d
        end
    end
end

function _lbm_check!(u, f, force)
    diff2 = norm2 = mass = peak2 = density_error = 0.0
    for i in eachindex(u)
        ρ, x, y, z = _lbm_moments(f, i, force)
        v = SVector(x, y, z)
        diff2 += sum(abs2, v - u[i])
        speed2 = sum(abs2, v)
        norm2 += speed2
        peak2 = max(peak2, speed2)
        density_error = max(density_error, abs(ρ - 1))
        mass += ρ
        u[i] = v
    end
    mach = sqrt(3peak2)
    mach < 0.1 && density_error < 0.05 ||
        error("LBM outside low-Mach regime. Reduce gradient or refine grid (Ma=$mach, Δρ=$density_error)")
    (; residual=norm2 > 0 ? sqrt(diff2/norm2) : Inf,
       mach, mass_error=abs(mass/length(u) - 1), density_error)
end

"""
    lbm_flow(mask; dx_m, gradient_Pa_m=nothing, target_flow_m3_s=nothing,
             trt_tau=nothing, water=fluid(:water_20C),
             max_steps=20000, tolerance=1e-6, check_every=50)

Drive a single fluid along +z. Specify either a positive pressure gradient
magnitude or a target volumetric flow. In the latter case a feedback loop
adjusts the uniform force until the measured flow reaches the target.
The Bool mask has periodic faces in all three directions. True sites are
one connected fluid winding along z, false sites are stationary solid. Use a
solid rim for an isolated tube.
The grid is cubic and all physical inputs are in SI. Flow rate is the mean
of the axial volume fluxes. The default BGK solver has τ=1. Setting
`trt_tau > 0.5` selects TRT with Λ=3/16 and changes the physical time step.

Check `converged` before using results. The relative L² change of the complete
velocity field must stay below tolerance over two consecutive check intervals.
`velocity_m_s[i]` corresponds to `sites[i]` in the input mask. `mach` and
`density_error` are maxima sampled at the checks, in lattice units.
"""
function lbm_flow(mask::AbstractArray{Bool,3}; dx_m::Real, gradient_Pa_m=nothing,
                  target_flow_m3_s=nothing, trt_tau=nothing,
                  water::FluidProps=fluid(:water_20C), max_steps::Int=20000,
                  tolerance::Real=1e-6, check_every::Int=50)
    Base.require_one_based_indexing(mask)
    controlled = !isnothing(target_flow_m3_s)
    controlled == isnothing(gradient_Pa_m) ||
        throw(ArgumentError("specify exactly one of gradient_Pa_m and target_flow_m3_s"))
    drive = controlled ? target_flow_m3_s : gradient_Pa_m
    all(x -> isfinite(x) && x > 0, (dx_m, drive, water.μ, water.ρ)) ||
        throw(ArgumentError("expected finite positive spacing, drive, density and viscosity"))
    τ = isnothing(trt_tau) ? 1.0 : Float64(trt_tau)
    isfinite(τ) && τ > 0.5 || throw(ArgumentError("expected finite trt_tau > 0.5"))
    rates = (1/τ, isnothing(trt_tau) ? 1.0 : 1/(0.5 + (3/16)/(τ-0.5)))
    0 < tolerance < 1 && max_steps > 0 && check_every > 0 ||
        throw(ArgumentError("invalid LBM stopping criteria"))
    sites = findall(mask)
    0 < length(sites) < length(mask) || throw(ArgumentError("need both fluid and walls"))
    links = _lbm_links(mask, sites)
    _lbm_check_path(links)
    # ν_lattice = (τ - 1/2)/3. Reference lattice density is one.
    dx = Float64(dx_m)
    dt = (τ-0.5)*dx^2 / (3 * water.μ / water.ρ)
    porosity = length(sites) / length(mask)
    area = porosity * size(mask,1) * size(mask,2) * dx^2
    target = controlled ? Float64(drive) / area * dt/dx : 0.0
    target < 0.1/sqrt(3) || throw(ArgumentError("target exceeds lattice Mach limit"))
    scale = dt^2 / (water.ρ * dx)
    force = controlled ? 0.12target/check_every : Float64(drive)*scale
    0 < force < 0.1 || throw(ArgumentError("invalid lattice force, check units and grid spacing"))
    f = repeat(collect(_LBM_W), 1, length(sites))
    other = similar(f)
    u = fill(zero(SVector{3,Float64}), length(sites))
    chunk_size = max(2048, cld(length(sites), Threads.nthreads()))
    chunks = collect(Iterators.partition(eachindex(sites), chunk_size))
    mach = density_error = mass_error = 0.0
    residual = Inf
    previous = 0.0
    steady = steps = 0
    for step in 1:max_steps
        if length(chunks) == 1
            _lbm_step!(other, f, links, force, eachindex(sites), rates)
        else
            Threads.@threads for j in eachindex(chunks)
                _lbm_step!(other, f, links, force, chunks[j], rates)
            end
        end
        f, other = other, f
        if step % check_every == 0 || step == max_steps
            c = _lbm_check!(u, f, force)
            residual = c.residual
            mach = max(mach, c.mach)
            density_error = max(density_error, c.density_error)
            mass_error = max(mass_error, c.mass_error)
            steps = step
            if controlled
                speed = mean(v -> v[3], u)
                # Incremental PI control in lattice units. Dampen changes
                # in mean velocity and integrate the remaining flow error.
                delta = (0.12*(target-speed) - 0.7*(speed-previous))/check_every
                previous = speed
                residual = max(residual, abs(speed/target-1), abs(delta/force))
                if step < max_steps && residual >= tolerance
                    force += delta
                end
            end
            # A shortened last interval cannot certify convergence.
            steady = step % check_every == 0 && residual < tolerance ? steady + 1 : 0
            steady == 2 && break
        end
    end
    u .*= dx / dt
    mean_z = mean(v -> v[3], u)
    superficial = mean_z * porosity
    flow = mean_z * area
    dp = (controlled ? force/scale : gradient_Pa_m) * size(mask,3) * dx
    converged = steady == 2 && flow > 0 && dp > 0
    (; converged, steps, residual, mach, density_error, mass_error,
       sites, velocity_m_s=u, porosity, mean_z_m_s=mean_z, superficial_m_s=superficial,
       flow_m3_s=flow, dp_Pa=dp, resistance_Pa_s_m3=converged ? dp / flow : missing,
       dx_m=dx, dt_s=dt)
end
