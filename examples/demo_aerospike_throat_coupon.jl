# ============================================================
#  Print coupon of the aerospike throat: current engine and :wall_1mm option
#
#      julia -t auto --project=. examples/demo_aerospike_throat_coupon.jl [dx_mm]
#
#  Files for the printer go to output/throat_coupon/. The dimensions to compare with the
#  sawn pieces go to validation/throat_coupon/section.csv (see the README there).
# ============================================================
using GaSdf, Printf
using LinearAlgebra: cross

function main(dx_mm)
    pieces = Pair{String,Any}[]
    csv = joinpath(@__DIR__, "..", "validation", "throat_coupon", "section.csv")
    open(csv, "w") do io
        println(io, "piece,height_mm,wall_mm,bore_mm,rib_mm,helix_deg")
        for (name, profile, marks) in (("A_current", nothing, 1), ("B_wall_1mm", :wall_1mm, 2))
            a = size_aerospike_engine(AerospikeSpec(spike_profile=profile); verbose=false)
            c = throat_coupon(a; dx_mm, marks)
            v = verify_throat_coupon(c)
            v.ok || error("coupon $name fails its checks: $(Base.structdiff(v, NamedTuple{(:stations, :section)}))")
            verts, tris = extract_mesh(c.grid)
            mm3 = sum(t -> Float64(verts[t[1]]' * cross(verts[t[2]], verts[t[3]])) / 6, tris)
            @printf("%-11s %d channels, %d through the whole throat | min wall %.2f, bore %.2f, rib %.2f mm | %.1f cm3\n",
                    name, v.n_channels, v.passes, v.wall_min_mm, v.bore_min_mm, v.rib_min_mm, abs(mm3) / 1000)
            println(analyze_overhang(c.grid; build_dir=Vec3(0f0, 0f0, -1f0)))
            for s in v.section
                @printf(io, "%s,%.2f,%.2f,%.2f,%.2f,%.1f\n", name, s.height_mm, s.wall_mm, s.bore_mm, s.rib_mm, s.helix_deg)
            end
            push!(pieces, name => c)
        end
    end
    foreach(println, export_throat_coupon(pieces, joinpath(@__DIR__, "..", "output", "throat_coupon")))
    println(csv)
end

abspath(PROGRAM_FILE) == @__FILE__() && main(isempty(ARGS) ? 0.15 : parse(Float64, ARGS[1]))
