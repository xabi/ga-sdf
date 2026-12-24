# The MAC component at j is the left face of j, i.e. the positive face
# of its periodic neighbour i. WaterLily adds one ghost cell on each side.
function mac_indices(g, dims)
    indices = LinearIndices(((dims .+ 2)..., 3))
    [indices[g.sites[g.faces[k].j]+CartesianIndex(1,1,1),axis]
     for axis in 1:3 for k in g.spans[axis]]
end

# Last value = sum of all axial faces including the BDIM band. Preserve
# this instantaneous throughput when projecting onto the open-face graph.
function mac_frame!(buf, indices, u0, u, w, U)
    length(buf) == length(indices)+1 || throw(DimensionMismatch())
    0 <= w <= 1 || throw(ArgumentError("sample outside step"))
    a,b = (1-w)*U, w*U
    @inbounds for k in eachindex(indices)
        i = indices[k]
        buf[k] = a*u0[i] + b*u[i]
    end
    total(v) = sum(Float64, @view v[2:end-1,2:end-1,2:end-1,3])
    buf[end] = a*total(u0) + b*total(u)
    buf
end
