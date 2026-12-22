# ============================================================
#  fluid_properties.jl — Thermophysical fluid property library
#
#  Usage:
#    f = FLUIDS[:water_60C]
#    Re = f.ρ * v * D / f.μ
#    h  = dittus_boelter(Re, f.Pr, f.k, D)
# ============================================================

"""
    FluidProps

Thermophysical properties of a fluid at a given temperature.

Fields (all SI):
- `ρ`    : density [kg/m³]
- `μ`    : dynamic viscosity [Pa·s]
- `k`    : thermal conductivity [W/(m·K)]
- `Pr`   : Prandtl number [-]
- `cp`   : specific heat capacity [J/(kg·K)]
- `name` : human-readable label
"""
struct FluidProps
    ρ    :: Float64   # kg/m³
    μ    :: Float64   # Pa·s
    k    :: Float64   # W/(m·K)
    Pr   :: Float64   # —
    cp   :: Float64   # J/(kg·K)
    name :: String
end

"""
    FLUIDS

Dictionary of common fluids at working temperatures.

Keys: `:water_20C`, `:water_60C`, `:water_80C`,
      `:air_20C`, `:air_100C`,
      `:ethylene_glycol_50_20C`, `:ethylene_glycol_50_60C`

    f = FLUIDS[:water_60C]
    println(f.name, "  ρ=", f.ρ, " kg/m³")
"""
const FLUIDS = Dict{Symbol, FluidProps}(
    # ── Water ──────────────────────────────────────────────────
    # Source: engineeringtoolbox.com (saturation, 1 atm)
    :water_20C => FluidProps(998.2,  1.002e-3, 0.598,  7.01, 4182.0, "Water @ 20°C"),
    :water_40C => FluidProps(992.2,  6.53e-4,  0.631,  4.31, 4179.0, "Water @ 40°C"),
    :water_60C => FluidProps(983.2,  4.67e-4,  0.654,  2.98, 4185.0, "Water @ 60°C"),
    :water_80C => FluidProps(971.8,  3.54e-4,  0.670,  2.21, 4197.0, "Water @ 80°C"),
    :water_90C => FluidProps(965.3,  3.15e-4,  0.675,  1.96, 4205.0, "Water @ 90°C"),
    # ── Dry air ─────────────────────────────────────────────────
    # Source: NIST WebBook (1 atm)
    :air_20C   => FluidProps(1.204,  1.82e-5,  0.0257, 0.713, 1005.0, "Air @ 20°C"),
    :air_100C  => FluidProps(0.946,  2.18e-5,  0.0314, 0.700, 1011.0, "Air @ 100°C"),
    :air_200C  => FluidProps(0.746,  2.57e-5,  0.0385, 0.680, 1025.0, "Air @ 200°C"),
    # ── Ethylene glycol/water 50/50 by volume ───────────────────
    :eg50_20C  => FluidProps(1063.0, 6.50e-3,  0.405,  40.5, 3650.0, "EG 50% @ 20°C"),
    :eg50_60C  => FluidProps(1044.0, 1.75e-3,  0.430,  14.9, 3700.0, "EG 50% @ 60°C"),
    # ── Thermal oil (silicone) ───────────────────────────────────
    :oil_40C   => FluidProps(873.0,  2.01e-2,  0.131, 300.0, 1970.0, "Silicone oil @ 40°C"),
    :oil_100C  => FluidProps(840.0,  3.50e-3,  0.128,  50.0, 2050.0, "Silicone oil @ 100°C"),
    # ── Rocket propellants (cryogenic / ambient) ────────────────
    # LOX @ 90 K, 1 atm — Source: NIST, Incropera
    :lox       => FluidProps(1141.0, 1.95e-4,  0.152,  2.30, 1700.0, "LOX @ 90 K"),
    # RP-1 (kerosene) @ 293 K — Source: NASA RP-1267
    :rp1       => FluidProps( 810.0, 1.60e-3,  0.130, 25.0,  2000.0, "RP-1 @ 293 K"),
    # LH2 @ 20 K, 1 atm — Source: NIST
    :lh2       => FluidProps(  70.8, 1.30e-5,  0.099,  1.25, 9668.0, "LH2 @ 20 K"),
    # LN2 @ 77 K (kept as the CH₄ proxy of regen_nozzle / rocket_engine); real CH₄: :lch4
    :ln2       => FluidProps( 808.0, 1.62e-4,  0.152,  2.13, 2090.0, "LN2 @ 77 K"),
    :lch4      => FluidProps( 422.6, 1.163e-4, 0.1849, 2.17, 3453.0, "LCH4 @ 114 K, 4 MPa (CoolProp)"),
)

"""
    fluid(key::Symbol) → FluidProps

Retrieve a fluid from the library. Throws a descriptive error if unknown.

    f = fluid(:water_60C)
    f = fluid(:air_20C)
"""
function fluid(key::Symbol)
    haskey(FLUIDS, key) && return FLUIDS[key]
    error("Unknown fluid :$key. Available: $(join(keys(FLUIDS), ", "))")
end
