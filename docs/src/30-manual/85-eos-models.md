```@meta
CurrentModule = ThermophysicalDB
```

# [Equations of state as models](@id eos_models)

A fit or a figure takes a model, an [`AbstractModel`](@ref), that calculates the property of every point at its conditions. [`ClapeyronModel`](@ref) puts the equations of state of [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) in that role: PC-SAFT, SAFT-VR Mie, the cubic equations, GERG-2008 and the Helmholtz equations that Clapeyron reads from CoolProp. It is added when Clapeyron is loaded, so the package does not depend on it.

!!! note "The cells are shown, not run"
    Compiling Clapeyron takes longer than the rest of the documentation, so the blocks of this page are not executed. They run in a session where `using Clapeyron` was done.

## Making a model

The model is a recipe: the type of the equation, the names of the components and whatever the constructor of Clapeyron takes (`userlocations`, `idealmodel`, `alpha`, ...). A model that was already built can be wrapped too.

```julia
using ThermophysicalDB, Clapeyron

m = ClapeyronModel(PCSAFT, ["toluene"])
m = ClapeyronModel(SRK, ["toluene"]; alpha = TwuAlpha)      # options go to the constructor
m = ClapeyronModel(PCSAFT(["toluene"]))                      # a model that is already built
```

One component for now: the mixtures arrive with the composition of the points.

## The properties

The model works in SI: it takes the pressure in pascal and the temperature in kelvin and gives the value in the coherent SI unit of the property, so a point in `g/cm3` or `MPa` is converted by the package. [`registered_properties`](@ref)`(:clapeyron)` lists them, and the table has the names of the archive.

| property | conditions | SI unit |
| --- | --- | --- |
| Molar volume, Mass density, Amount density, Specific volume | p, T | m³/mol, kg/m³, mol/m³, m³/kg |
| Compressibility factor | p, T | 1 |
| Isothermal compressibility, Adiabatic compressibility | p, T | 1/Pa |
| Isobaric coefficient of expansion | p, T | 1/K |
| Thermal pressure coefficient | p, T | Pa/K |
| Speed of sound | p, T | m/s |
| Molar heat capacity at constant pressure, at constant volume | p, T | J/(mol K) |
| Specific heat capacity at constant pressure, at constant volume | p, T | J/(kg K) |
| Heat capacity at constant pressure (volume) per volume | p, T | J/(m³ K) |
| Heat capacity ratio cp/cv | p, T | 1 |
| Joule-Thomson coefficient | p, T | K/Pa |
| Molar enthalpy, Gibbs energy, Helmholtz energy, internal energy | p, T | J/mol |
| Molar entropy | p, T | J/(mol K) |
| Vapor or sublimation pressure | T | Pa |
| Molar enthalpy (entropy) of vaporization or sublimation | T | J/mol (J/(mol K)) |
| Boiling temperature at pressure P | p | K |
| Normal boiling temperature, Critical temperature, pressure, molar volume, specific volume, density, compressibility factor | none | K, Pa, m³/mol, m³/kg, kg/m³, 1 |

The absolute enthalpy, entropy and energies of an equation of state depend on the reference of its ideal-gas part, so they are compared with data only when the data have the same reference.

### Primitives and composed properties

Every property is either a primitive of the equation (a function of Clapeyron: `volume`, `isobaric_heat_capacity`, `saturation_pressure`, ...) or composed once from primitives: the volumetric heat capacity, the quantity of a calorimeter of a drilling fluid, is the molar heat capacity times the amount density, and the specific one is the molar one over the molar mass. [`register_derived!`](@ref) writes such a composition for any family of models, and [`register_property!`](@ref) adds a primitive:

```julia
register_derived!(
    :clapeyron, "Heat capacity at constant pressure per volume",
    ("Molar heat capacity at constant pressure", "Amount density"), *;
    unit = "J/(m3 K)",
)
```

## Phases

An equation of state has up to three volumes at one temperature and pressure, and the phase of the point chooses one. The phase comes from the file: `Liquid` (also saturated, `Liquid mixture n`, `Solution`) takes the root of the liquid, `Gas` and `Vapor` the one of the vapour, and `Fluid (supercritical or subcritical phases)`, `Liquid + Vapor` or no phase at all take the stable one, the root of the smallest Gibbs energy. Crystals, glass and liquid crystals are not states of these equations: the value is `NaN`, and the fits treat `NaN` as a penalty. The properties of the saturation line (`Vapor or sublimation pressure`, enthalpy of vaporization) have no phase.

## In a figure or a fit

```julia
d = plotdata(db; component = "toluene", exact = true, pure = true,
             property = "Mass density", phase = "Liquid")
plot_comparison(d; model = m)

data = fit_data(points(db; component = "toluene", pure = true, exact = true), m;
                property = ["Mass density", "Speed of sound"])
fit_residuals(data, m)       # percent deviation of each point
```
