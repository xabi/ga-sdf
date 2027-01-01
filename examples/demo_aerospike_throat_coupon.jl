# ============================================================
#  Print coupon of the aerospike throat: current engine and :wall_1mm option
#
#      julia -t auto --project=. examples/demo_aerospike_throat_coupon.jl [dx_mm]
#
#  Files for the printer go to output/throat_coupon/. What the sawn pieces should show goes to
#  validation/throat_coupon/section.csv, the channels to probe to channels.csv (README there).
# ============================================================
using GaSdf, Printf
using LinearAlgebra: cross

function main(dx_mm)
    pieces = Pair{String,Any}[]
    out = joinpath(@__DIR__, "..", "validation", "throat_coupon")
    io, ic = open(joinpath(out, "section.csv"), "w"), open(joinpath(out, "channels.csv"), "w")
    println(io, "piece,hole,depth_mm,wall_mm,hole_min_mm,hole_max_mm,gap_mm,next_hole")
    println(ic, "piece,channel,kind,mouth_1,at_1_mm,mouth_2,at_2_mm,length_mm,plate_min_deg,full_throat")
    for (name, profile, marks) in (("A_current", nothing, 1), ("B_wall_1mm", :wall_1mm, 2))
        a = size_aerospike_engine(AerospikeSpec(spike_profile=profile); verbose=false)
        c = throat_coupon(a; dx_mm, marks)
        v = verify_throat_coupon(c)
        v.ok || error("coupon $name fails its checks: $(Base.structdiff(v, NamedTuple{(:stations, :channels)}))")
        verts, tris = extract_mesh(c.grid)
        mm3 = sum(t -> Float64(verts[t[1]]' * cross(verts[t[2]], verts[t[3]])) / 6, tris)
        @printf("%-11s %d channels, %d through the whole throat | min wall %.2f, bore %.2f, rib %.2f mm, slope %.1f deg | %.1f cm3\n",
                name, v.n_channels, v.passes, v.wall_min_mm, v.bore_min_mm, v.rib_min_mm, v.plate_min_deg, abs(mm3) / 1000)
        println(analyze_overhang(c.grid; build_dir=Vec3(0f0, 0f0, -1f0)))
        for s in throat_coupon_section(c)
            @printf(io, "%s,%d,%.2f,%.2f,%.2f,%.2f,%.2f,%d\n", name, s.hole, s.depth_mm, s.wall_mm,
                    s.hole_min_mm, s.hole_max_mm, s.gap_mm, s.next)
        end
        for s in v.channels
            ends = [@sprintf("%s%s,%.1f", m.face, m.edge ? " (edge)" : "", m.at_mm) for m in s.mouths]
            println(ic, join((name, s.number, s.kind, ends[1], length(ends) == 2 ? ends[2] : ",",
                              @sprintf("%.1f,%.1f", s.length_mm, s.plate_min_deg), s.throat ? "yes" : "no"), ","))
        end
        push!(pieces, name => c)
    end
    close(io)
    close(ic)
    foreach(println, export_throat_coupon(pieces, joinpath(@__DIR__, "..", "output", "throat_coupon")))
    println(out)
end

abspath(PROGRAM_FILE) == @__FILE__() && main(isempty(ARGS) ? 0.15 : parse(Float64, ARGS[1]))
