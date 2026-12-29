using Test, GaSdf

@testset "Plastic load history without external solver" begin
    g = SparseGrid((2,2,2),0:1,0:1,0:1)
    g[1,1,1] = -1
    mesh = voxel_mesh(g)
    args = (; E_MPa=1e5, nu=0.25, alpha_per_K=1e-5, reference_K=300.,
             plastic_curve=[(100.,0.),(200.,0.01)],fixed=p -> p[3]<0,
             temperatures_K=[fill(450.,8),300.])
    io = IOBuffer()
    pressure(i,f) = i==1 && f.normal[3]==1 ? 10. : 0.
    written = export_calculix_cycles(mesh,io;args...,pressure_MPa=pressure)
    @test written.n_steps == 2
    @test getproperty.(written.loads,:n_faces) == [1,0]
    @test written.loads[1].area_mm2 ≈ 1
    @test written.loads[1].force_N ≈ [0,0,-10]
    @test iszero(written.loads[2].force_N)
    deck = String(take!(io))
    @test occursin("*PLASTIC,HARDENING=ISOTROPIC\n100, 0\n200, 0.01",deck)
    @test count("*STEP,",deck)==2
    @test count("S,PEEQ",deck)==2
    @test occursin("*DLOAD\n1, P2, 10\n",deck)
    @test occursin("*DLOAD\n1, P2, 0\n",deck)
    @test occursin("*TEMPERATURE\nNALL, 300\n",deck)
    @test isnothing(export_calculix_cycles(mesh,IOBuffer();args...).loads)
    # A selector that never matches must not silently drop the pressure,
    # and an error in a late step must not leave a truncated deck.
    for kw in ((;pressure_MPa=(i,f) -> 0.),(;temperatures_K=[300.,NaN]),
               (;pressure_MPa=(i,f) -> i==2 ? -1. : 10.))
        clean = IOBuffer()
        @test_throws ArgumentError export_calculix_cycles(mesh,clean;args...,kw...)
        @test position(clean) == 0
    end
    for curve in ([],[(1.,0.1)],[(0.,0.)],[(Inf,0.)],[(10.,0.),(5.,1.)],
                  [(5.,0.),(10.,0.)],[(5.,0.),(10.,NaN)])
        @test_throws ArgumentError export_calculix_cycles(mesh,io;args...,plastic_curve=curve)
    end
    for kw in ((;temperatures_K=[]),(;temperatures_K=[NaN]),(;temperatures_K=fill(300.,8,2)),
               (;nu=0.5),(;alpha_per_K=Inf),
               (;reference_K=-1.),(;substeps=0),(;fixed=p -> false),(;fixed=p -> true),
               (;pressure_MPa=(i,f) -> -1.))
        @test_throws ArgumentError export_calculix_cycles(mesh,io;args...,kw...)
    end
    @test_throws DimensionMismatch export_calculix_cycles(mesh,io;args...,temperatures_K=[[300.]])
    function block(step,peeq)
        buf = IOBuffer()
        println(buf," S T E P   $step\n INCREMENT   10")
        println(buf," displacements (vx,vy,vz) for set NALL and time $(step).0D+00")
        for i in 1:8
            println(buf,"$i 0 0 0")
        end
        println(buf," stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set SOLID and time $step")
        for i in 1:8
            println(buf,"1 $i -100 0 0 0 0 0")
        end
        println(buf," equivalent plastic strain (elem, integ.pnt.,pe)for set SOLID and time $step")
        for i in 8:-1:1
            println(buf,"1 $i $peeq")
        end
        String(take!(buf))
    end
    a,b = block(1,0.001),block(2,0.002)
    history = read_calculix_cycles(mesh,IOBuffer(a*b);n_steps=2)
    @test length(history) == 2
    @test history[2].mechanics.time == 2
    @test history[2].mechanics.mesh === mesh
    @test all(==(100),history[1].mechanics.von_mises_MPa)
    @test all(==(0.001),history[1].peeq)
    @test all(==(0.002),history[2].peeq)
    @test calculix_fields(g,last(history)).peeq_max[1,1,1] ≈ 0.002
    mktempdir() do dir
        path = joinpath(dir,"end.vtu")
        export_vtk(last(history),path;temperature_K=fill(300.,8))
        header = first(split(read(path,String),"<AppendedData";limit=2))
        @test all(s -> occursin(s,header),("PEEQ_max","U_mm","von_mises_max_MPa","T_K"))
    end
    @test_logs (:warn,r"exceeds the last hardening point") GaSdf._warn_plastic_range(history,[(100.,0.),(110.,0.0015)])
    @test_logs GaSdf._warn_plastic_range(history,[(100.,0.),(200.,0.01)])
    @test_logs GaSdf._warn_plastic_range(history,[(100.,0.)])
    @test_throws ErrorException read_calculix(mesh,IOBuffer(a))
    @test_throws ArgumentError read_calculix_cycles(mesh,IOBuffer(a);n_steps=0)
    for bad in (a,a*a,b*a,a*b*b,a*block(2,-1.),a*block(2,NaN),a*block(2,0.0009),
                a*replace(b,"1 1 0.002"=>""),a*replace(b,"1 1 0.002"=>"1 2 0.002"),
                a*replace(b,"1 1 0.002"=>"2 1 0.002"),a*replace(b,"time 2"=>"time 3"),
                a*replace(b,"2.0D+00"=>"2.1D+00"),a*replace(b,"INCREMENT   10"=>""),
                a*replace(b,"plastic strain"=>"strain"))
        @test_throws ErrorException read_calculix_cycles(mesh,IOBuffer(bad);n_steps=2)
    end
end

@testset "Tabulated cycle material and multipoint constraints" begin
    g = SparseGrid((2,2,2),0:1,0:1,0:1)
    g[1,1,1] = -1
    m = voxel_mesh(g)
    args = (; E_MPa=t -> 130000-100t, nu=0.25,reference_K=300.,
        alpha_per_K=t -> 1e-5+(t-300)*2.5e-8,plastic_curve=t -> [(350-0.5t,0.)],
        material_temperatures_K=(300.,500.),temperatures_K=[fill(500.,8),300.],
        fixed=p -> p[3]<0)
    io = IOBuffer()
    export_calculix_cycles(m,io;args...,mechanical_strain=true,equal_displacements=[(3,[5,6,7,8])])
    deck = String(take!(io))
    @test occursin("*ELASTIC\n100000, 0.25, 300\n80000, 0.25, 500",deck)
    @test occursin("*EXPANSION,ZERO=300\n1e-05, 300\n1.5e-05, 500",deck)
    @test occursin("*PLASTIC,HARDENING=ISOTROPIC\n200, 0, 300\n100, 0, 500",deck)
    @test count("*EQUATION",deck)==3
    @test count("S,PEEQ,ME",deck)==2
    @test_throws ErrorException read_calculix_cycles(m,IOBuffer("");n_steps=1,mechanical_strain=true)
    for kw in ((;material_temperatures_K=nothing),(;material_temperatures_K=[300.]),
               (;material_temperatures_K=[300.,300.,500.]),(;material_temperatures_K=[500.,300.]),
               (;material_temperatures_K=[300.,NaN]),(;material_temperatures_K=[300.,499.]),
               (;reference_K=290.),(;temperatures_K=[300.,501.]),(;alpha_per_K=t->Inf),
               (;E_MPa=t->500-t),(;plastic_curve=t->[(NaN,0.)]),
               (;plastic_curve=t->[(100.,0.),(200.,t/10000)]),
               (;equal_displacements=[(1,[1,5])]),(;equal_displacements=[(3,[5,5])]),
               (;equal_displacements=[(3,[6,9])]),(;prescribed_mm=(i,id,k)->NaN))
        @test_throws ArgumentError export_calculix_cycles(m,io;args...,kw...)
        @test position(io)==0
    end
end
