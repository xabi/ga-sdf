include("hot_cycles.jl")

module RestrainedCycles
using GaSdf
using ..HotCycles: PlaneStrains, throat, history, metrics
using ..ThroatSlice: T0, GAUSS, section_forces

# The quarter model exports total normal strains and a separate, isotropic
# free dilation measured on fine metal voxels. Subtract it exactly once.
const COLUMNS = ("zone","theta_min_deg","theta_max_deg","hoop_total","meridian_total",
                 "free_fine","T_mean_K","bloc_mm","exposant_raideur","p_gaz_MPa","bride")

function samples(io::IO; block=nothing, power=nothing, pressure=nothing, bride=nothing)
    header = Tuple(strip.(split(readline(io),',')))
    has_bride = header == COLUMNS
    (has_bride || header == COLUMNS[1:10]) || error("unexpected restraint CSV columns")
    rows = NamedTuple[]
    for line in eachline(io)
        isempty(strip(line)) && continue
        fields = strip.(split(line,','))
        length(fields)==length(header) || error("incomplete restraint CSV row")
        name = String(fields[1])
        occursin(r"^[A-Za-z0-9_-]+$",name) || error("invalid zone $name")
        values = parse.(Float64,fields[2:10])
        all(isfinite,values) || error("nonfinite data in $name")
        lo,hi,h,m,free,Tmean,blk,pwr,prs = values
        0<=lo<hi<=90 && Tmean>0 && blk>0 && pwr>0 && prs>=0 ||
            error("invalid geometry or conditions in $name")
        flange = has_bride ? String(fields[11]) : "free"
        flange in ("free","fixed") || error("invalid bride $flange in $name")
        isnothing(block) || blk == block || continue
        isnothing(power) || pwr == power || continue
        isnothing(pressure) || prs == pressure || continue
        isnothing(bride) || flange == bride || continue
        push!(rows,(;name,lo,hi,hoop_total=h,meridian_total=m,free_fine=free,
                      hoop=h-free,meridian=m-free,Tmean,block=blk,power=pwr,pressure=prs,bride=flange))
    end
    isempty(rows) && error("empty restraint CSV")
    rows
end
samples(path::AbstractString; block=nothing, power=nothing, pressure=nothing, bride=nothing) =
    open(io -> samples(io; block, power, pressure, bride), path)
samples(; block=2.0, power=1.0, pressure=2.0, bride="free") =
    samples(joinpath(@__DIR__,"throat_restraint.csv"); block, power, pressure, bride)

# Channels are inclined from the meridian, not from the hoop.
function project_strains(hoop,meridian,beta_deg)
    all(isfinite,(hoop,meridian,beta_deg)) || throw(ArgumentError("nonfinite restraint"))
    s,c = sind(beta_deg),cosd(beta_deg)
    across = hoop*c^2 + meridian*s^2
    along = hoop*s^2 + meridian*c^2
    # In-plane engineering shear omitted by the two symmetry planes.
    shear = 2*(hoop-meridian)*s*c
    (;across,along,shear)
end

# Recover the two unknown displacements of the tied planes. A prescribed
# copy of the elastic solution must recover these same displacements.
function plane_strains(c,state)
    m = c.mesh
    r = state.mechanics
    r.mesh === m || throw(ArgumentError("solution from a different mesh"))
    function strain(k,L)
        ids = findall(p -> p[k]==L,m.nodes_mm)
        length(ids)>1 || error("missing plane on axis $k")
        u = @view r.displacement_mm[k,ids]
        maximum(u)-minimum(u) <= 1e-8 || error("plane $k is not tied")
        sum(u)/(L*length(ids))
    end
    PlaneStrains(strain(1,c.c.W),strain(3,maximum(p -> p[3],m.nodes_mm)))
end

function reference(c;material=:cucrzr)
    # The global elasticity calculation did not include plastic relaxation.
    # Use the local elastic solution (same heat and pressure as the cycles)
    # to account for the difference between global and local temperatures.
    free = only(history(c,material;elastic=true,substeps=1))
    all(iszero,free.peeq) || error("elastic reference yielded")
    (;free,base=plane_strains(c,free))
end

function loading(c,base,sample)
    p = project_strains(sample.hoop,sample.meridian,c.beta_deg)
    hot = PlaneStrains(base.x+p.across,base.z+p.along)
    (;hot,p...)
end

function check_planes(c,states,hot)
    for (i,s) in enumerate(states)
        got = plane_strains(c,s)
        target = isodd(i) ? hot : PlaneStrains(0.,0.)
        max(abs(got.x-target.x),abs(got.z-target.z)) < 1e-8 ||
            error("imposed x,z displacements not recovered at step $i")
    end
end

function run_case(c,ref,sample;material=:cucrzr,cycles=3,substeps=10,lower=false,output_base=nothing)
    load = loading(c,ref.base,sample)
    states = history(c,material;mode=load.hot,cycles,substeps,lower,output_base)
    check_planes(c,states,load.hot)
    (;load,states)
end

function _gauss_location(c,gp,el)
    ids = c.mesh.elements[el]
    L = GAUSS[gp]
    pos = GaSdf._tet_interpolate(map(i -> c.mesh.nodes_mm[i],ids),L)
    T = GaSdf._tet_interpolate(map(i -> c.T[i],ids),L)
    (;inc_x_mm=pos[1],inc_y_mm=pos[2],inc_z_mm=pos[3],inc_T_K=T)
end

function report(c,states,i)
    cold = states[2i]
    hot = states[2i-1]
    delta = i==1 ? cold.peeq : cold.peeq .- states[2i-2].peeq
    idx = argmax(delta)
    loc = _gauss_location(c,idx[1],idx[2])
    vol_tot = sum(c.w)
    vol_over_001_mm3 = sum(c.w[k] for k in eachindex(delta) if delta[k] > 1e-4; init=0.0)
    vol_over_001_frac = vol_over_001_mm3 / vol_tot
    # Nonzero net section forces are expected with prescribed displacements.
    # Report both to expose changes in load transfer between hot and cold.
    fx_hot,fz_hot = section_forces(hot.mechanics.stress_MPa,c.w,c.c,c.c.p_net_MPa)
    fx_cold,fz_cold = section_forces(cold.mechanics.stress_MPa,c.w,c.c,0.)
    (;metrics(c,states,i)...,loc...,vol_over_001_mm3,vol_over_001_frac,fx_hot,fz_hot,fx_cold,fz_cold)
end

function benchmark(out,samples;cycles=3,n=8,nr=7,hot_scale=1.0,
                   cases=((:cucrzr,false,5),(:cucrzr,false,10)))
    cycles>=1 && !isempty(samples) && !isempty(cases) || throw(ArgumentError("empty study"))
    allunique(s.name for s in samples) || throw(ArgumentError("select a single run per zone"))
    mkpath(out)
    engine = redirect_stdout(() -> size_aerospike_engine(AerospikeSpec()),devnull)
    c = throat(engine;n,nr,hot_scale)
    refs = Dict(m => reference(c;material=m) for m in unique(first.(cases)))
    println((;n,nr,elements=length(c.mesh.elements),hot_scale,c.beta_deg,z_mm=c.c.s.z_mm,Tmax=maximum(c.T)))
    flush(stdout)
    max_steps_nom = maximum((s for (m,lo,s) in cases if m==:cucrzr && !lo); init=0)
    open(joinpath(out,"restrained_cycles.csv"),"w") do io
        header = true
        for sample in samples
            elastics = Dict{Symbol,Float64}()
            for (material,lower,substeps) in cases
                ref = refs[material]
                load = loading(c,ref.base,sample)
                if !haskey(elastics,material)
                    elastic = history(c,material;mode=load.hot,elastic=true,substeps=1)
                    check_planes(c,elastic,load.hot)
                    elastics[material] = maximum(only(elastic).mechanics.von_mises_MPa)
                end
                peak_elastic_MPa = elastics[material]
                key = string(sample.name,"_",material,lower ? "_low_" : "_",substeps)
                (;states) = run_case(c,ref,sample;material,cycles,substeps,lower)
                for i in 1:cycles
                    row = (;sample.name,material,substeps,lower,n,nr,elements=length(c.mesh.elements),
                        hot_scale,Tmax_K=maximum(c.T),
                        sample.block,sample.power,sample.pressure,
                        sample.hoop_total,sample.meridian_total,sample.free_fine,
                        z_mm=c.c.s.z_mm,c.beta_deg,hoop=sample.hoop,meridian=sample.meridian,
                        shear_omitted=load.shear,free_x=ref.base.x,free_z=ref.base.z,
                        hot_x=load.hot.x,hot_z=load.hot.z,peak_elastic_MPa,report(c,states,i)...)
                    header && println(io,join(keys(row),","))
                    header = false
                    println(io,join(values(row),","))
                end
                flush(io)
                println(key," ",report(c,states,cycles))
                flush(stdout)
                if material==:cucrzr && !lower && substeps==max_steps_nom
                    export_vtk(states[end-1],joinpath(out,key*"_hot.vtu");temperature_K=c.T)
                    export_vtk(last(states),joinpath(out,key*"_cold.vtu");temperature_K=fill(T0,length(c.T)))
                end
            end
        end
    end
end

function study(out="output/calculix/restrained_cycles")
    data = samples()
    # Main study (n=8, nr=7, 724 K): CuCrZr mean (5 & 10), CuCrZr lower (5), GRCop-42 (5)
    benchmark(out,data;cases=((:cucrzr,false,5),(:cucrzr,false,10),(:cucrzr,true,5),(:grcop42,false,5)))
    # Finer mesh check matching ThroatSlice (n=16, nr=14, 5376 C3D10) on baie0 & ribs
    fine_zones = filter(s -> s.name in ("baie0","nervure30","nervure90"),data)
    benchmark(joinpath(out,"fine"),fine_zones;n=16,nr=14,cases=((:cucrzr,false,5),))
    # Hotter 786 K ridge check (hot_scale = 1.15) on nervure30
    rib30 = filter(s -> s.name == "nervure30",data)
    benchmark(joinpath(out,"hot786"),rib30;hot_scale=1.15,cases=((:cucrzr,false,5),))
    # Keep the fine thermal correction fixed. Perturb only the meridional
    # component of the displacement gradient, in strain units.
    sens = [merge(s,(;name=string(s.name,delta<0 ? "_minus" : "_plus"),
                     meridian_total=s.meridian_total+delta,meridian=s.meridian+delta))
            for s in data for delta in (-0.0005,0.0005)]
    benchmark(joinpath(out,"sensitivity"),sens;cases=((:cucrzr,false,5),))
end

if abspath(PROGRAM_FILE)==@__FILE__
    study()
end
end
