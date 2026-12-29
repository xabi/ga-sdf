# ============================================================
#  Hot properties of the two candidate chamber copper alloys.
#  Sources, digitisation errors and limits: docs/materials_hot_copper.md
#  Temperatures in K, moduli and stresses in MPa, expansion in 1/K.
# ============================================================

_table(Ts, vs) = T -> _lin(Ts, vs, clamp(Float64(T), first(Ts), last(Ts)))

# Mean expansion from 293.15 K given the quadratic strain A T² + B T.
_mean_expansion(A, B) = T -> A * (Float64(T) + 293.15) + B

# Resonance (dynamic) modulus of CuCrZr-IG, mean of two runs read on a graph.
const _E_CUCRZR = _table([298.0, 373.0, 473.0, 573.0, 673.0, 773.0, 873.0],
                         1e3 .* [101.8, 100.0, 96.7, 92.4, 87.9, 83.1, 78.3])

# EUROfusion handbook fit, 20–700 °C, °C inside. SD = 24.663 MPa.
_ys_cucrzr(T) = (t = clamp(Float64(T) - 273.15, 20.0, 700.0);
                 -2.2847e-4 * t^2 - 0.13931 * t + 292.19)

"""
    copper_alloy(name) -> NamedTuple

Temperature-dependent properties of `:cucrzr` (solution annealed and aged,
wrought) or `:grcop42` (L-PBF and HIP). Functions of T in K: `E_MPa`, mean
expansion `alpha_mean` from 293.15 K, mean and lower `yield_MPa` and
`yield_min_MPa`. `nu` is constant. See docs/materials_hot_copper.md: neither
set qualifies a printed part.
"""
function copper_alloy(name::Symbol)
    if name === :cucrzr
        (; name, nu = 0.28, E_MPa = _E_CUCRZR,
           alpha_mean = _mean_expansion(4.947e-9, 1.289e-5),
           yield_MPa = _ys_cucrzr,
           yield_min_MPa = T -> _ys_cucrzr(T) - 1.96 * 24.663)
    elseif name === :grcop42
        # No open E(T) found: CuCrZr modulus used.
        # Yield read on a graph (±7 MPa). No scatter published, so no minimum.
        ys = _table([293.0, 500.0, 700.0, 800.0, 900.0, 1000.0, 1073.0],
                    [178.0, 163.0, 137.0, 118.0, 97.0, 70.0, 50.0])
        (; name, nu = 0.28, E_MPa = _E_CUCRZR,
           alpha_mean = _mean_expansion(4.718e-9, 1.268e-5),
           yield_MPa = ys, yield_min_MPa = T -> NaN)
    else
        throw(ArgumentError("unknown alloy $name, expected :cucrzr or :grcop42"))
    end
end
