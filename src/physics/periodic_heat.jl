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

"""
    periodic_heat(mask, flow; water, wet_area_m2, Dh_m, tolerance=1e-6, max_iters=20000)

Solve steady advection and molecular diffusion on the mean LBM field. The
wall temperature rises by 1 K per metre in z. Its difference from the fluid
temperature is periodic. Returns a bulk heat transfer coefficient and Nu.
Uses first-order upwind fluxes and halfway Dirichlet walls. No turbulent
scalar flux or solid conduction is modelled. Check mesh sensitivity.
"""
function periodic_heat(mask::AbstractArray{Bool,3}, flow; water::FluidProps,
                       wet_area_m2, Dh_m, tolerance=1e-6, max_iters::Int=20000)
    (; sites, velocity_m_s, dx_m) = flow
    sites == findall(mask) && length(sites) == length(velocity_m_s) ||
        throw(ArgumentError("flow and fluid mask must match"))
    all(x -> isfinite(x) && x>0, (wet_area_m2,Dh_m,dx_m,water.k,water.cp,water.ρ)) &&
        0 < tolerance < 1 && max_iters > 0 || throw(ArgumentError("invalid thermal inputs"))
    nbr, flux = _heat_faces(mask,sites,velocity_m_s)
    vz = (flux[5,:] .- flux[6,:]) ./ 2
    sum(vz) > 0 || throw(ArgumentError("expected positive axial flow"))
    # Projection at staircased walls can change the net discharge. Restore
    # the LBM volume flux without changing the zero-divergence constraint.
    correction = sum(v -> v[3],velocity_m_s)/sum(vz)
    correction > 0 || throw(ArgumentError("expected positive mean flow"))
    flux .*= correction
    vz .*= correction
    κ = water.k/(water.ρ*water.cp*dx_m)
    src = vz .* dx_m
    diag = zeros(length(sites))
    walls = zeros(length(sites))
    weight = similar(flux)
    for i in eachindex(sites), q in 1:6
        j = nbr[q,i]
        if j == 0
            walls[i] += 2κ
            weight[q,i] = 0
            nbr[q,i] = i
        elseif j == i
            weight[q,i] = 0 # one periodic layer
        else
            weight[q,i] = κ + max(-flux[q,i],0)
            diag[i] += κ + max(flux[q,i],0)
        end
    end
    sum(walls) > 0 || throw(ArgumentError("expected a solid wall"))
    diag .+= walls
    source = sum(src)
    θ = fill(source/sum(walls),length(sites))
    src_norm = norm(src)
    residual = energy_error = Inf
    iterations = 0
    for it in 1:max_iters
        @inbounds for i in eachindex(θ)
            value = src[i]
            for q in 1:6
                value += weight[q,i]*θ[nbr[q,i]]
            end
            θ[i] = value/diag[i]
        end
        (it % 10 == 0 || it == max_iters) || continue
        iterations = it
        wall_flux = dot(θ,walls)
        energy_error = abs(wall_flux/source - 1)
        err = 0.0
        @inbounds for i in eachindex(θ)
            local_balance = src[i]-diag[i]*θ[i]
            for q in 1:6
                local_balance += weight[q,i]*θ[nbr[q,i]]
            end
            err += local_balance^2
        end
        residual = sqrt(err)/src_norm
        max(residual,energy_error) < tolerance && break
        # Accelerate the slowly decaying uniform mode. Both residuals above
        # are checked after free sweeps, before applying this correction.
        it < max_iters && (θ .*= source/wall_flux)
    end
    bulk = dot(θ,vz)/sum(vz)
    heat_W = water.ρ*water.cp*dx_m^2*dot(θ,walls)
    converged = max(residual,energy_error) < tolerance && bulk > 0 && heat_W > 0
    h = converged ? heat_W/(wet_area_m2*bulk) : missing
    (; converged, iterations, residual, energy_error, h_W_m2K=h, Nu=h*Dh_m/water.k,
       heat_W, bulk_deficit_K=bulk, deficit_K=θ, flow_m3_s=mean(vz)*length(sites)*dx_m^2/size(mask,3),
       flux_correction=correction, max_cell_Pe=maximum(abs,flux)/κ)
end
