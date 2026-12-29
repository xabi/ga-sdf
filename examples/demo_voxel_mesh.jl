module TubeMesh
using GaSdf

# Annulus centred on Z, radii 2 and 4 mm, height 2 mm. Place voxel
# centres half a cell away from the nominal end planes.
function tube_grid(n=4; layers=n, quarter=false)
    n > 0 && 1 <= layers <= n || throw(ArgumentError("invalid tube resolution or layer count"))
    dx = 2.0/n
    first_index = quarter ? 0 : -2n-1
    xy = dx .* (first_index+0.5:1:2n+0.5)
    z = dx .* (-0.5:1:layers+0.5)
    g = SparseGrid((length(xy),length(xy),length(z)), xy, xy, z)
    for I in CartesianIndices(axes(g))
        r = hypot(g.xs[I[1]], g.ys[I[2]])
        g[Tuple(I)...] = max(abs(r-3)-1, -g.zs[I[3]], g.zs[I[3]]-layers*dx)
    end
    g
end

tube(args...; kwargs...) = voxel_mesh(tube_grid(args...; kwargs...))

if abspath(PROGRAM_FILE) == @__FILE__
    mesh = tube()
    out = joinpath("output", "calculix", "tube")
    export_calculix(mesh, out*".inp")
    export_vtk(mesh, out*".vtu")
    println(length(mesh.nodes_mm), " nodes, ", length(mesh.elements), " bricks, ",
            length(mesh.elements)*mesh.spacing_mm^3, " mm³")
end
end
