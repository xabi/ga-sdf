using Test, GaSdf, LinearAlgebra

@testset "CalculiX frequency steps without external solver" begin
    g = SparseGrid((2,2,2),0:1,0:1,0:1)
    g[1,1,1] = -1
    mesh = voxel_mesh(g)
    mat = (; E_MPa=100_000., nu=0.25, density_kg_m3=7800.)
    clamp_base = p -> p[3]<0
    io = IOBuffer()
    written = export_calculix_modal(mesh,io;mat...,fixed=clamp_base,n_modes=2)
    @test written.free_dofs == 12
    deck = String(take!(io))
    @test occursin("*DENSITY\n7.8e-09\n",deck)
    @test occursin("*FREQUENCY\n2\n*NODE PRINT,NSET=NALL\nU\n",deck)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=clamp_base,n_modes=0)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=clamp_base,n_modes=12)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=clamp_base,nu=0.5)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=clamp_base,density_kg_m3=-1.)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=clamp_base,E_MPa=NaN)
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=p -> (false,false,true))
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=p -> (true,true))
    @test_throws ArgumentError export_calculix_modal(mesh,io;mat...,fixed=p -> true)
    split_grid = copy(g)
    split_grid[2,2,2] = -1
    @test_throws ArgumentError export_calculix_modal(voxel_mesh(split_grid),io;mat...,fixed=clamp_base)
    @test position(io)==0

    # Synthetic spectrum with a repeated eigenvalue. The mode number,
    # not the printed time, identifies the displacement section.
    spectrum = """
        S T E P   1
        E I G E N V A L U E   O U T P U T
        MODE NO    EIGENVALUE    FREQUENCY
        REAL PART   IMAGINARY PART
        (RAD/TIME)  (CYCLES/TIME   (RAD/TIME)
        1  100  10  1.59154943  0
        2  100  10  1.59154943  0
        P A R T I C I P A T I O N   F A C T O R S
        E F F E C T I V E   M O D A L   M A S S
        MODE NO.  X-COMPONENT  Y-COMPONENT  Z-COMPONENT  X-ROTATION  Y-ROTATION  Z-ROTATION
        1  3D-6  0  0  0  0  0
        2  0  4D-6  0  0  0  0
        TOTAL   3D-6  4D-6  0  0  0  0
        """
    function block(i)
        rows = [string(j," ",j <= 4 ? "0 0 0" : i==1 ? "3 4 0" : "0 -8 0") for j in 8:-1:1]
        "E I G E N V A L U E   N U M B E R   $i\n displacements (vx,vy,vz) for set NALL and time 1.0E+00\n"*join(rows,"\n")*"\n"
    end
    data = spectrum * block(1) * block(2)
    read_modes(s) = read_calculix_modes(mesh,IOBuffer(s);n_modes=2)
    r = read_modes(data)
    @test r.frequencies_Hz == [1.59154943,1.59154943]
    @test size(r.shapes) == (3,8,2)
    @test r.shapes[:,5,1] ≈ [0.6,0.8,0]
    @test r.shapes[:,8,2] == [0,-1,0]
    @test r.effective_mass_kg ≈ [0.003 0; 0 0.004; 0 0]
    f = calculix_fields(g,r;mode=1)
    @test f.shape[1,1,1] ≈ [0.3,0.4,0.]
    @test (f.n_mapped,f.n_unmapped) == (1,0)
    @test all(isnan,f.shape[2,1,1])
    @test_throws BoundsError calculix_fields(g,r;mode=3)
    @test_throws ErrorException read_calculix_modes(mesh,IOBuffer(data);n_modes=1)
    for bad in (spectrum*block(1), spectrum*block(2)*block(1), data*block(2),
                replace(data,"  100  10"=>"  -100  10"),replace(data,"1.59154943"=>"10"),
                replace(data,"1.59154943  0"=>"1.59154943  1"),
                replace(data,"3D-6"=>"-3D-6"),replace(data,"NALL"=>"OTHER"),
                replace(data,"8 3 4 0"=>"7 3 4 0"),replace(data,"8 3 4 0"=>""),
                replace(data,"0 -8 0"=>"0 0 0"),replace(data,"0 -8 0"=>"0 NaN 0"))
        @test_throws ErrorException read_modes(bad)
    end
    mktempdir() do dir
        dat = joinpath(dir,"bar.dat")
        write(dat,data)
        @test read_calculix_modes(mesh,dat).shapes == r.shapes
        path = joinpath(dir,"bar.vtu")
        export_vtk(r,path)
        header = first(split(read(path,String),"<AppendedData";limit=2))
        @test occursin("Name=\"mode_2\" NumberOfComponents=\"3\"",header)
        @test occursin("Name=\"frequency_Hz\" NumberOfComponents=\"1\" NumberOfTuples=\"2\"",header)
        @test occursin("Name=\"effective_mass_kg\" NumberOfComponents=\"3\" NumberOfTuples=\"2\"",header)
    end
end
