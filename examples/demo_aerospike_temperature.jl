# Carte 3D des températures du métal de l'aérospike (secteur de 45°).
# Usage : julia -t auto --project=. examples/demo_aerospike_temperature.jl [résolution_mm] [smooth]
using GaSdf

resolution = isempty(ARGS) ? 0.5f0 : parse(Float32, ARGS[1])
smooth = "smooth" in ARGS
sizing = size_aerospike_engine(AerospikeSpec(); verbose=false)
model = build_aerospike_engine(sizing; resolution, verbose=false)
map = aerospike_temperature_map(model; smooth)
map.converged || error("calcul non convergé : aucune conclusion sur la limite")
println("Tmax ", round(Int, map.T_max_K), " K, limite 900 K ", map.over_mm2 == 0 ? "respectée" : "dépassée",
        " (hypothèses : films 1D, canaux ", smooth ? "lisses" : "rugueux", ", panache 25 %)")
map.lox.trim_flow_ratio < 0.98 &&
    println("Circuit LOX insuffisant : les orifices passent ", round(Int, 100map.lox.trim_flow_ratio), " % du débit")
export_aerospike_temperature(map, model, joinpath("output", "aerospike_temperature.vtu"))
