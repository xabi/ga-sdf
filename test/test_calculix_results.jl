using Test, GaSdf, LinearAlgebra, StaticArrays

@testset "CalculiX mechanical results" begin
    function records(m,nip)
        io = IOBuffer()
        println(io," S T E P   1\n INCREMENT   1\n")
        println(io," displacements (vx,vy,vz) for set NALL and time  1.0D+00")
        for i in reverse(eachindex(m.nodes_mm))
            x,y,z = m.nodes_mm[i]
            println(io,"$i  $(x^2+y+3z)  $x  $z")
        end
        println(io," stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set SOLID and time 1.0E+00")
        for e in reverse(eachindex(m.elements)), i in nip:-1:1
            println(io,"$e $i $(e*i*(-1)^i) 0 0 0 0 0")
        end
        String(take!(io))
    end

    @testset "Stress invariants and complete .dat records" begin
        @test von_mises((1,1,1,0,0,0)) == 0
        @test von_mises([-22,0,0,0,0,0]) == 22
        @test von_mises((0,0,0,1,2,3)) ≈ sqrt(42)
        @test von_mises((5,5,0,5,0,0)) ≈ 10
        @test_throws DimensionMismatch von_mises((1,2,3))
        g = SparseGrid((2,2,2),0:1,0:1,0:1)
        g[1,1,1] = -1
        m = voxel_mesh(g)
        data = records(m,8)
        r = read_calculix(m,IOBuffer(data))
        @test r.time == 1
        @test r.displacement_mm[:,1] == [-1.75,-0.5,-0.5]
        @test r.stress_MPa[1,:,1] == [-1,2,-3,4,-5,6,-7,8]
        @test r.von_mises_MPa[:,1] == 1:8
        @test size(r.stress_MPa) == (6,8,1)
        record = "1 8 8 0 0 0 0 0"
        for bad in (data*data, data*record, replace(data,record=>""),
                    replace(data,record=>"1 9 1 0 0 0 0 0"),
                    replace(data,record=>"2 8 1 0 0 0 0 0"),
                    replace(data,record=>"1 8 NaN 0 0 0 0 0"),
                    replace(data,record=>"1 8 5 0 0 0 0"),
                    replace(data,"1.0E+00"=>"2."), replace(data,"NALL"=>"OTHER"),
                    replace(data,"sxx,syy"=>"syy,sxx"), replace(data," 0.5  0.5"=>" Inf  0.5"))
            @test bad != data
            @test_throws ErrorException read_calculix(m,IOBuffer(bad))
        end
        f = calculix_fields(g,r)
        @test (f.n_mapped,f.n_unmapped) == (1,0)
        @test f.von_mises_max_MPa[1,1,1] == 8
        @test f.displacement_mm[1,1,1] == [0.25,0,0]
        @test isnan(f.von_mises_max_MPa[2,1,1])
        @test all(isnan,f.displacement_mm[2,1,1])
        @test f.element[2,1,1] == 0
        wrong = SparseGrid((2,2,2),1:2,0:1,0:1;bg_value=-1)
        @test_throws ArgumentError calculix_fields(wrong,r)
        mktempdir() do dir
            save = joinpath(dir,"brick.dat")
            write(save,data)
            from_disk = read_calculix(m,save)
            @test from_disk.stress_MPa == r.stress_MPa
            path = joinpath(dir,"brick.vtu")
            @test export_vtk(r,path) == (n_nodes=8,n_elements=1)
            header = first(split(read(path,String),"<AppendedData";limit=2))
            @test occursin(r"<PointData>.*Name=\"U_mm\".*</PointData>"s,header)
            @test occursin(r"<CellData>.*Name=\"von_mises_mean_MPa\".*</CellData>"s,header)
            @test occursin("Name=\"component\"",header)
        end
    end

    @testset "Fortran exponents and files kept after a failure" begin
        @test GaSdf._ccx_number("1.234567-100") == 1.234567e-100
        @test GaSdf._ccx_number("-1.234567+100") == -1.234567e100
        @test GaSdf._ccx_number("-1.5D-02") == -0.015
        @test GaSdf._ccx_number("1.234567E-100") == 1.234567e-100
        @test_throws ErrorException GaSdf._ccx_number("1.2-3-100")
        @test GaSdf._ccx_warnings("a\n *WARNING x\n   more\n\n STEP 1\n") == "*WARNING x\n   more"
        if Sys.isunix()
            mktempdir() do dir
                fake = joinpath(dir,"ccx")
                inp,dat = joinpath(dir,"kept.inp"),joinpath(dir,"kept.dat")
                write_input(io) = (write(io,"deck"); nothing)
                run_fake(body,reader) = begin
                    write(fake,"#!/bin/sh\n"*body)
                    chmod(fake,0o755)
                    GaSdf._run_calculix(write_input,reader;ccx=fake,save_inp=inp,save_dat=dat)
                end
                @test_throws ErrorException run_fake("echo '*ERROR in solver'\n",(m,p) -> nothing)
                @test read(inp,String) == "deck" && !isfile(dat)
                rm(inp)
                body = "echo partial > case.dat\necho 'Job finished'\n"
                @test_throws ErrorException run_fake(body,(m,p) -> error("unreadable"))
                @test read(inp,String) == "deck" && read(dat,String) == "partial\n"
                @test run_fake(body,(m,p) -> read(p,String)) == "partial\n"
                warned = body*"echo '*WARNING in gen3delem'\necho '         node 3'\n"
                @test_logs (:warn,"CCX warnings") run_fake(warned,(m,p) -> nothing)
            end
        end
    end

    @testset "Quadratic inverse map, outside centres and shared faces" begin
        p = [SVector(0.,0.,0.),SVector(1.,0.,0.),SVector(0.,1.,0.),SVector(0.,0.,1.)]
        m = GaSdf._quadratic_mesh(copy(p),[(1,2,3,4)])
        target = copy(m.nodes_mm)
        target[5] = SVector(0.5,0.,-0.125)
        curved = GaSdf._guard_projection(m,target)
        r = read_calculix(curved,IOBuffer(records(curved,4)))
        axis = -0.125:1/32:1
        g = SparseGrid((37,37,37),axis,axis,axis;block_size=4)
        g[13,13,12] = g[21,5,1] = g[37,37,37] = -1
        f = calculix_fields(g,r)
        @test (f.n_mapped,f.n_unmapped) == (2,1)
        @test f.displacement_mm[13,13,12] ≈ [0.25^2+0.25+3*0.21875,0.25,0.21875]
        @test f.displacement_mm[21,5,1] ≈ [-0.125,0.5,-0.125]
        @test f.von_mises_max_MPa[21,5,1] == 4
        @test isnan(f.von_mises_max_MPa[37,37,37])
        @test f.element[37,37,37] == 0
        @test f.element[5,5,5] == 0 # void even though geometrically inside
        pair = GaSdf._quadratic_mesh([p; [SVector(0.,0.,-1.)]],[(1,2,3,4),(1,3,2,5)])
        g[13,13,5] = -1
        both = calculix_fields(g,read_calculix(pair,IOBuffer(records(pair,4))))
        @test both.element[13,13,5] == 2
        @test both.von_mises_max_MPa[13,13,5] == 8
        @test (both.n_mapped,both.n_unmapped) == (3,1)
    end
end
