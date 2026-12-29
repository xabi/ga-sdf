include("slab.jl")
include(joinpath(@__DIR__, "..", "..", "examples", "demo_voxel_mesh.jl"))

module LameTube
using GaSdf, Printf
using ..TubeMesh
using ..CalculixSlab: E, NU, run_ccx

const A = 2.0  # bore radius, mm
const B = 4.0  # outside radius, mm
const P = 6.0  # internal pressure, MPa

# Plane strain, no external pressure.
function exact(r)
    c = P*A^2/(B^2-A^2)
    (; ur=(1+NU)*c/E * ((1-2NU)*r + B^2/r),
       radial=c*(1-B^2/r^2), hoop=c*(1+B^2/r^2), axial=2NU*c)
end

# The bore is open at the ends. A radial cutoff between the two walls
# identifies its lateral facets, without loading either end plane.
bore(f) = f.normal[3] == 0 && hypot(f.center_mm[1], f.center_mm[2]) < (A+B)/2 &&
          f.center_mm[1]*f.normal[1] + f.center_mm[2]*f.normal[2] < 0

write_mesh(io, mesh::VoxelMesh) = export_calculix(mesh, io)
write_pressure(io, mesh::VoxelMesh) = export_calculix_pressure(mesh, io, f -> bore(f) ? P : 0.0)

function write_deck(io, mesh)
    println(io, "*HEADING\nThick cylinder, plane strain, mm N MPa")
    write_mesh(io, mesh)
    println(io, "*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU")
    println(io, "*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST\n*STEP\n*STATIC\n*BOUNDARY")
    println(io, "NALL, 3, 3")
    for (id,(x,y,_)) in enumerate(mesh.nodes_mm)
        x == 0 && println(io, id, ", 1, 1")
        y == 0 && println(io, id, ", 2, 2")
    end
    loads = write_pressure(io, mesh)
    export_calculix_output(io)
    println(io, "*END STEP")
    loads
end

function sample_center(mesh::VoxelMesh, e, u)
    ids = mesh.elements[e]
    x,y,_ = mesh.nodes_mm[ids[1]] .+ mesh.spacing_mm/2
    ux,uy = ntuple(j -> sum(i -> u[j,i], ids)/8, 2)
    (; x,y,ux,uy, volume=mesh.spacing_mm^3)
end

# Volume-weighted relative L2 over element centres. Average the Gauss
# stresses before rotating into the local cylindrical frame.
function compare(result)
    (; mesh, u, s) = result
    err = zeros(4)
    ref = zeros(4)
    peak = -Inf
    inner_err = inner_ref = 0.0
    for e in eachindex(mesh.elements)
        (; x,y,ux,uy,volume) = sample_center(mesh, e, u)
        r = hypot(x,y)
        c, d = x/r, y/r
        xx, yy, zz, xy = ntuple(i -> sum(@view s[i,:,e])/size(s,2), 4)
        radial = c^2*xx + d^2*yy + 2c*d*xy
        hoop = d^2*xx + c^2*yy - 2c*d*xy
        target = exact(r)
        if r < 2.5
            peak = max(peak, hoop)
            inner_err += volume*(hoop-target.hoop)^2
            inner_ref += volume*target.hoop^2
            continue
        end
        r <= 3.5 || continue
        ur = c*ux+d*uy
        for (i,v) in enumerate((ur, radial, hoop, zz))
            err[i] += volume*(v-target[i])^2
            ref[i] += volume*target[i]^2
        end
    end
    all(>(0), ref) && inner_ref > 0 || error("empty sampling region")
    ur, radial, hoop, axial = sqrt.(err ./ ref)
    (; ur, radial, hoop, axial, peak, inner=sqrt(inner_err/inner_ref))
end

function check(n)
    # A single layer is sufficient because all axial motion is constrained
    # and both the geometry and the pressure are invariant along z.
    mesh = TubeMesh.tube(n; layers=1)
    result = run_ccx() do io
        loads = write_deck(io, mesh)
        all(iszero, loads.force_N) || error("unbalanced pressure")
        loads.area_mm2 ≈ 8A*mesh.spacing_mm || error("incomplete bore")
        mesh
    end
    r = compare(result)
    @printf("dx %.5f mm, %5d bricks, L2 [%%] ur %.3f radial %.3f hoop %.3f axial %.3f, inner hoop %.3f, inner peak %.3f MPa\n",
            mesh.spacing_mm, length(mesh.elements), 100r.ur, 100r.radial, 100r.hoop, 100r.axial, 100r.inner, r.peak)
    flush(stdout)
    r
end

if abspath(PROGRAM_FILE) == @__FILE__
    mkpath("output/calculix")
    open("output/calculix/lame.inp", "w") do io
        write_deck(io, TubeMesh.tube(32; layers=1))
    end
    foreach(check, (4,8,16,32))
end
end
