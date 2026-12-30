# Structures (exponents and shape parameters) of published empirical equations, for the fit of a
# fluid that has no equation yet: only the coefficients are estimated.

const HELMHOLTZ_STRUCTURES =
    (:propane_lemmon2009, :span_wagner_nonpolar, :span_wagner_polar)

"""
    HelmholtzTerms(structure::Symbol)

The terms of a published structure, with zero coefficients, as the start of a fit of a fluid without
an equation of its own ([`fit_helmholtz`](@ref), [`helmholtz_template`](@ref)):

  - `:propane_lemmon2009`: 5 polynomial, 6 exponential and 7 Gaussian terms, the structure of the
    reference equation of propane (Lemmon, McLinden and Wagner, J. Chem. Eng. Data 54, 3141, 2009).
    Its exponents were optimized for propane; it needs data over the whole fluid region.
  - `:span_wagner_nonpolar` and `:span_wagner_polar`: 12 polynomial and exponential terms, optimized
    for groups of nonpolar and of polar fluids at once (Span and Wagner, Int. J. Thermophys. 24, 1,
    2003). Fewer coefficients, for fluids with few data; less accurate near the critical point.
"""
function HelmholtzTerms(structure::Symbol)
    if structure === :propane_lemmon2009
        return HelmholtzTerms(;
            n = zeros(18),
            t = [
                1,
                0.33,
                0.8,
                0.43,
                0.9,
                2.46,
                2.09,
                0.88,
                1.09,
                3.25,
                4.62,
                0.76,
                2.5,
                2.75,
                3.05,
                2.55,
                8.4,
                6.75,
            ],
            d = [4, 1, 1, 2, 2, 1, 3, 6, 6, 2, 3, 1, 1, 1, 2, 2, 4, 1],
            l = [1, 1, 1, 1, 2, 2],
            eta = [0.963, 1.977, 1.917, 2.307, 2.546, 3.28, 14.6],
            beta = [2.33, 3.47, 3.15, 3.19, 0.92, 18.8, 547.8],
            gamma = [0.684, 0.829, 1.419, 0.817, 1.5, 1.426, 1.093],
            epsilon = [1.283, 0.6936, 0.788, 0.473, 0.8577, 0.271, 0.948],
        )
    elseif structure === :span_wagner_nonpolar
        return HelmholtzTerms(;
            n = zeros(12),
            t = [0.25, 1.125, 1.5, 1.375, 0.25, 0.875, 0.625, 1.75, 3.625, 3.625, 14.5, 12],
            d = [1, 1, 1, 2, 3, 7, 2, 5, 1, 4, 3, 4],
            l = [1, 1, 2, 2, 3, 3],
        )
    elseif structure === :span_wagner_polar
        return HelmholtzTerms(;
            n = zeros(12),
            t = [0.25, 1.25, 1.5, 0.25, 0.875, 2.375, 2, 2.125, 3.5, 6.5, 4.75, 12.5],
            d = [1, 1, 1, 3, 7, 1, 2, 5, 1, 1, 4, 2],
            l = [1, 1, 1, 2, 2, 2, 3],
        )
    end
    throw(
        ArgumentError(
            "the structure of an equation is one of $(HELMHOLTZ_STRUCTURES), got $(repr(structure))",
        ),
    )
end

"""
    helmholtz_template(name; critical, molar_mass, acentric, ideal = nothing,
                       structure = :propane_lemmon2009, triple_temperature = nothing,
                       gas_constant = 8.31446261815324) -> SingleFluid

The start of [`fit_helmholtz`](@ref) for a fluid that has no equation of state in Clapeyron: a
`SingleFluid` with the critical point `critical = (T = K, p = Pa, rho = mol/m³)` (or `rho_mass` in
kg/m³, or a [`CriticalConstants`](@ref)), the `molar_mass` in g/mol, the `acentric` factor, the ideal
gas and the terms of `structure` (a name of [`HelmholtzTerms`](@ref) or the terms) with the
coefficients to be fitted.

`ideal` is an ideal-gas model of Clapeyron with parameters for the fluid (`ReidIdeal(["propane"])`,
`AlyLeeIdeal`, `JobackIdeal`, ...). Without it the heat capacity of the ideal gas is the constant
`4 R`, a start for a fit with `ideal = :fit` and `ideal_exponents` (negative numbers, `-theta / Tc`). The first ancillary equations
(saturation pressure and densities, which start the solvers) come from the corresponding states of
the critical point and the acentric factor; `fit_helmholtz` replaces them by those of the equation
that it fits.

```julia
using Clapeyron
critical = (T = 369.89, p = 4.2512e6, rho = 5000.0)
template = helmholtz_template(
    "propane"; critical, molar_mass = 44.0956, acentric = 0.1521, ideal = ReidIdeal(["propane"]),
)
result = fit_helmholtz(db, template; critical, balance = :auto, filters = (; component = "propane", pure = true, property))
propane = MultifluidPure("propane", result.fit)      # a component of a multifluid model
```
"""
function helmholtz_template(args...; kwargs...)
    throw(
        ArgumentError(
            "`helmholtz_template` is in the Clapeyron extension: load it with `using Clapeyron` and pass the name of the fluid",
        ),
    )
end
