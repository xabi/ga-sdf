module CalculixSlab

using GaSdf, Printf

# Synthetic material. Lengths in mm, pressure and Young's modulus in MPa.
const E = 100_000.0
const NU = 0.25
const ALPHA = 1e-5
const TREF = 300.0
const H = 4.0
const WIDTH = 2.0
const FILM = 50_000.0  # W/(m² K)
const K = 100.0        # W/(m K)

function slab_mesh(n::Int)
    n >= 2 && iseven(n) || throw(ArgumentError("need a positive even layer count"))
    dx = H / n
    m = round(Int, WIDTH / dx)
    (; n, m, dx)
end

# Two open planes at the ends. Lateral grid cuts are adiabatic.
function slab_grid(n)
    (; m, dx) = slab_mesh(n)
    xy = dx .* (0.5:1:m-0.5)
    z = dx .* (-0.5:1:n+0.5)
    g = SparseGrid((m,m,n+2), xy, xy, z)
    for I in CartesianIndices(axes(g))
        h = g.zs[I[3]]
        g[Tuple(I)...] = max(-h, h-H)
    end
    g
end

function temperatures(n, hot_K)
    g = slab_grid(n)
    r = solve_solid_conduction(g, [WallLaw(FILM, TREF), WallLaw(FILM, hot_K)],
                               (p, I) -> p[3] < 0 ? 1 : 2;
                               k_W_mK=K, rtol=1e-11, T_tol_K=1e-7)
    mesh = voxel_mesh(g)
    (; mesh, T=nodal_temperatures(mesh,g,r))
end

# One fully integrated C3D8 per solid voxel. Rollers on both x/y sides
# impose zero lateral strain. The lower plane prevents axial translation.
function write_deck(io, mesh, T, pressure_MPa)
    dx = mesh.spacing_mm
    m = round(Int, WIDTH/dx)
    isfinite(pressure_MPa) && pressure_MPa >= 0 || throw(ArgumentError("invalid pressure"))
    println(io, "*HEADING\nGaSdf slab, mm N MPa K")
    export_calculix(mesh, io)
    println(io, "*MATERIAL,NAME=TEST\n*ELASTIC\n$E, $NU\n*EXPANSION,ZERO=$TREF\n$ALPHA")
    println(io, "*SOLID SECTION,ELSET=SOLID,MATERIAL=TEST")
    println(io, "*INITIAL CONDITIONS,TYPE=TEMPERATURE\nNALL, $TREF\n*BOUNDARY")
    for (id, p) in enumerate(mesh.nodes_mm)
        i,j,k = round.(Int, p ./ dx)
        i in (0,m) && println(io, id, ", 1, 1")
        j in (0,m) && println(io, id, ", 2, 2")
        k == 0 && println(io, id, ", 3, 3")
    end
    println(io, "*STEP\n*STATIC")
    export_calculix_temperature(mesh,io,T)
    if pressure_MPa > 0
        export_calculix_pressure(mesh, io, f -> f.normal[3] == 1 ? pressure_MPa : 0)
    end
    export_calculix_output(io)
    println(io, "*END STEP")
    mesh
end

# The analytical Gmsh comparison also uses C3D4 with one integration point.
function read_dat(path, mesh; nip=8)
    open(io -> GaSdf._read_ccx_fields(io,length(mesh.nodes_mm),length(mesh.elements),nip),path)
end

function run_ccx(write_input; kwargs...)
    mechanics = GaSdf._run_calculix(write_input,read_calculix;kwargs...)
    (; mesh=mechanics.mesh, u=mechanics.displacement_mm, s=mechanics.stress_MPa, mechanics)
end

function solve(n, hot_K, pressure_MPa; kwargs...)
    (; mesh, T) = temperatures(n, hot_K)
    result = run_ccx(io -> write_deck(io, mesh, T, pressure_MPa); kwargs...)
    (; T, result...)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    using GaSdf
    dir = joinpath("output","calculix","thermal")
    mkpath(dir)
    case = CalculixSlab.solve(8,460.,6.;save_dat=joinpath(dir,"slab.dat"))
    open(io -> CalculixSlab.write_deck(io,case.mesh,case.T,6.),joinpath(dir,"slab.inp"),"w")
    export_vtk(case.mechanics,joinpath(dir,"slab.vtu");temperature_K=case.T)
    fields = calculix_fields(CalculixSlab.slab_grid(8),case.mechanics)
    println((; fields.n_mapped,fields.n_unmapped,peak_MPa=maximum(case.mechanics.von_mises_MPa)))
end
