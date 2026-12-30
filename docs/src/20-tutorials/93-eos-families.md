```@meta
CurrentModule = ThermophysicalDB
```

# [Comparing families of equations of state](@id tutorial_eos_families)

An equation of state (EoS) is a model, and the parameters of a model can only say so much: a cubic equation with three numbers cannot describe the liquid as well as a SAFT equation with five, and nothing but the data tells how much better it is. This page fits **PC-SAFT, SAFT-VR Mie, CPA and two cubic equations (PR and SRK with a Peneloux volume translation)** to the same points of an associating substance, with the same split, the same weights and the same loss, and puts the results side by side with [`fit_families`](@ref): the number of parameters, the error of each subset and of each property, the information criteria and the time. The models then go to [`plot_comparison`](@ref).

```@setup families
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics
```

!!! note "The fits are shown, not run"
    Like the other pages of the equations of state, the cell that fits is a plain code block, and its results come from a cache that is refreshed when the page, the points or the versions of Clapeyron and of the solvers change. Fitting five families takes minutes.

## The substance: an associating fluid, not water

Association (hydrogen bonding) is what separates the families the most. In an alcohol the molecules form chains and rings through the OH group, which raises the boiling temperature, makes the liquid denser and stiffer than a non-polar molecule of the same size, and gives the vapour a part of dimers. A model without association has to hide this in its size and energy parameters, and it pays in the other properties.

Water is the hardest case (cooperative hydrogen bonds, a density maximum), so this page uses an alcohol. The choice is a variable: change `substance` and the page is the same. The cell counts the points of the properties that the fit uses for some candidates, to choose one with many points:

```@example families
db = database(progress = false)
properties = ["Mass density", "Speed of sound", "Vapor or sublimation pressure"]
# a name such as "methanol" also matches the compounds that contain it (benzodioxane-methanol), so
# the compounds are selected by their InChIKey
inchikeys = Dict(
    "methanol" => "OKKJLVBELUTLKV-UHFFFAOYSA-N",
    "ethanol" => "LFQSCWFLJHTTHZ-UHFFFAOYSA-N",
    "1-propanol" => "BDERNNFJNOPAEC-UHFFFAOYSA-N",
)
[
    (;
        substance = c,
        (Symbol(p) => length(table(points(db; component = inchikeys[c], pure = true, property = p, (p == "Vapor or sublimation pressure" ? (;) : (; phase = "Liquid"))...)).value) for p in properties)...,
        critical = length(table(points(db; component = inchikeys[c], pure = true, property = "Critical temperature")).value),
    )
    for c in ["methanol", "ethanol", "1-propanol"]
]
```

```@example families
substance = "methanol"       # the name that Clapeyron knows
selector = inchikeys[substance]
```

## The critical point from the literature

The critical point is a measured property, and many articles measured it, with different uncertainties. [`critical_constants`](@ref) takes the mean of its points weighted by ``1/u^2`` (the standard uncertainty), and widens the uncertainty by the Birge ratio ``\sqrt{\chi^2/(n-1)}`` when the articles disagree by more than they say. One article with a small uncertainty dominates, as it should; a point without uncertainty takes the median relative one of the others.

```@example families
critical = critical_constants(points(db; component = selector, pure = true))
```

What a family does with it differs, and this is the thermodynamic reason to treat the families differently:

- A **cubic** equation is *built* on the critical point: ``a = 0.457\,R^2T_c^2/p_c`` and ``b = 0.0778\,RT_c/p_c`` for PR come from the conditions ``(\partial p/\partial V)_T = (\partial^2 p/\partial V^2)_T = 0`` at ``T_c, p_c``. The literature value is the best information that the equation can have, so `Tc` and `Pc` are *fixed* at the weighted mean, and the fit has only the alpha function (the acentric factor ``\omega``) and the volume translation to adjust. The equation then reproduces the critical point by construction, and its price is the critical compressibility factor ``Z_c`` fixed by the form of the equation (0.307 for PR, 0.333 for SRK, against about 0.22 for methanol), which makes the saturated liquid too light unless the volume is translated.
- **CPA** is SRK plus the association term of Wertheim's theory, so its `Tc` is the reference of the alpha function and is fixed in the same way; `a`, `b`, `c1` and the association parameters are fitted.
- **SAFT** equations have no critical constant among their parameters: the critical point *comes out* of the segment number, the diameter and the energy. It can be a property to fit (add `"Critical temperature"` and `"Critical pressure"` to the properties of [`fit_data`](@ref): they are groups without conditions, one value for each article), or a check afterwards; this page uses it as a check. SAFT-type equations are classical (mean-field) and overestimate the critical temperature, so a fit that includes the critical point pays with the liquid; the usual choice is to fit the liquid and the vapour pressure and compare the critical point afterwards.

## The data

The liquid, up to a reduced temperature of about 0.9 (the classical equations err near the critical point, where the density fluctuations are long-ranged), and up to 60 MPa:

```@example families
Tc = critical.temperature.value
window = (temperature = (250u"K", 0.9 * Tc * u"K"), pressure = (0.0001u"MPa", 60u"MPa"))
liquid = points(
    db;
    component = selector,
    pure = true,
    property = ["Mass density", "Speed of sound"],
    phase = "Liquid",
    window...,
)
# the vapour pressure is a point of the saturation line, whose phase the articles label in several
# ways, so it is selected without a phase and joined to the liquid with `∪`
saturation = points(
    db;
    component = selector,
    pure = true,
    property = "Vapor or sublimation pressure",
    temperature = window.temperature,
)
v = liquid ∪ saturation
stub = FunctionModel(
    "Mass density" => ((P, T) -> 0.0),
    "Speed of sound" => ((P, T) -> 0.0),
    "Vapor or sublimation pressure" => (T -> 0.0, (:temperature,)),
)
data = fit_data(
    v,
    stub;
    property = properties,
    split = (0.6, 0.2, 0.2),
    split_by = :stratified,
    seed = 1,
    outliers = true,
    weights = :uncertainty,
    group_weights = Dict("Speed of sound" => 0.3),
)
rho_input = ustrip.(u"kg/m^3", table(points(v; property = "Mass density"); quantities = Unitful).value)
data
```

The same `data` goes to every family: the points of each subset, the uncertainty weights and the weights of the groups are the same, so a difference in the table is a difference of the equations. [`fit_families`](@ref) refuses problems with different data for this reason.

## The parameters of each family

[`default_parameters`](@ref) gives the parameters to fit, with bounds around the literature values (from a quarter of them to four times; the diameter, whose cube is a volume, from 0.63 to 1.6 times), and says which ones stay fixed:

```julia
using Clapeyron, Optimization, OptimizationOptimJL, OptimizationNLopt, ForwardDiff

component = [substance]
models = [
    "PC-SAFT" => ClapeyronModel(PCSAFT, component; molar_mass = :clapeyron),
    "SAFT-VR Mie" => ClapeyronModel(SAFTVRMie, component; molar_mass = :clapeyron),
    "CPA" => ClapeyronModel(CPA, component; molar_mass = :clapeyron),
    "PR + Peneloux" => ClapeyronModel(PR, component; translation = PenelouxTranslation, molar_mass = :clapeyron),
    "SRK + Peneloux" => ClapeyronModel(SRK, component; translation = PenelouxTranslation, molar_mass = :clapeyron),
]
chosen = [name => default_parameters(m; critical) for (name, m) in models]
parameter_names = [name => (; free = Tuple(k for k in keys(c.parameters) if !(k in c.fixed)), fixed = c.fixed) for (name, c) in chosen]
```

For an associating molecule, the SAFT equations and CPA include `epsilon_assoc` (the association energy, in kelvin, which is about 2900 K for methanol: the strength of the hydrogen bond over ``k_B``) and `bondvol` (the dimensionless volume of the bonding site, the entropic cost of aligning the two molecules).

## What can and cannot be differentiated

The `:optimization` backend takes the gradient of the loss through the whole equation with dual numbers (ForwardDiff). Clapeyron keeps the parameters of the cubic equations, of their alpha functions and translations and of the **CPA** in `Float64` fields, where a dual number does not fit. For a fit, the extension swaps those parts for twins: the same equations of Clapeyron with fields of any number type. So the five families of this page have derivatives, also in the **acentric factor** of the alpha function and in the **critical volume** of the translation, which live in submodels of the equation.

`differentiation_hint(problem.build)` says which kind a model is: `:forward` for these five, and `:finite` for a model with a part that has no twin. The package computes no finite differences: a model without derivatives goes to a **derivative-free** solver, Powell's BOBYQA (`NLopt.LN_BOBYQA()` of `OptimizationNLopt`), which builds a quadratic model of the loss from about ``2n+1`` evaluations and respects the bounds.

The acentric factor and the critical volume stay free in the fit, even though fitting them is not the usual practice (``\omega`` is a property of the molecule and the volume translation is normally set from the density at a reference temperature): they are the knobs that make the cubic equations competitive for the liquid, and the comparison shows what they buy.

## Fitting and comparing

```julia
comparison = fit_families(
    data,
    models;
    critical,
    loss = HuberLoss(1.0),
    optimizer = OptimizationOptimJL.LBFGS(),   # the equations that carry dual numbers
    derivative_free = NLopt.LN_BOBYQA(),       # the ones that do not
    maxiters = 150,
    history = :basic,
    balance = :none,                           # the same weights for every equation
)

# a model whose fit failed has no result: its message is in `errors`
all(isempty, comparison.errors) || error("a fit failed: ", join(filter(!isempty, comparison.errors), " | "))

# what the page needs: numbers (the models are rebuilt from the parameters)
summary = (
    nparams = [s.nparams for s in comparison.summary],
    rms_train = [s.rms_train for s in comparison.summary],
    rms_validation = [s.rms_validation for s in comparison.summary],
    rms_test = [s.rms_test for s in comparison.summary],
    aic = [s.aic for s in comparison.summary],
    bic = [s.bic for s in comparison.summary],
    seconds = [s.seconds for s in comparison.summary],
    converged = [s.retcode === :Success ? 1.0 : 0.0 for s in comparison.summary],
    at_bound = [s.at_bound for s in comparison.summary],
)
by_property = Tuple(
    (; mean_abs = [r.mean_abs for r in comparison.properties if r.name == name],
       bias = [r.bias for r in comparison.properties if r.name == name])
    for (name, _) in models
)
fitted = Tuple(r.θ for r in comparison.results)
fitted_parameters = Tuple(r.parameters for r in comparison.results)

d_rho = plotdata(v; property = "Mass density", pressure = (0.05u"MPa", 0.15u"MPa"), pressure_unit = "MPa")
d_w = plotdata(v; property = "Speed of sound", pressure = (0.05u"MPa", 0.15u"MPa"), pressure_unit = "MPa")
fitted_models_list = fitted_models(comparison)
calc = (
    density = map(m -> ThermophysicalDB.model_values(d_rho, m), fitted_models_list),
    sound = map(m -> ThermophysicalDB.model_values(d_w, m), fitted_models_list),
)
```

```@setup families
family_names = ["PC-SAFT", "SAFT-VR Mie", "CPA", "PR + Peneloux", "SRK + Peneloux"]
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/93-eos-families.md";
    key = "families-" * substance, block = 2, needle = "comparison = fit_families(",
    packages = (Main.DocsEosCache.FIT_PACKAGES..., "Clapeyron", "OptimizationNLopt"),
    inputs = (:rho_input,),
    results = (summary = 1, by_property = 1, fitted_parameters = 1, calc = 1),
)
```

## Reading the table

The root mean square deviation (in percent) of the pooled points of each subset, the information criteria of the training points, and the time:

```@example families
[
    (;
        model = family_names[i],
        parameters = summary.nparams[i],
        rms_train = round(summary.rms_train[i]; sigdigits = 3),
        rms_validation = round(summary.rms_validation[i]; sigdigits = 3),
        rms_test = round(summary.rms_test[i]; sigdigits = 3),
        AIC = round(summary.aic[i]; digits = 1),
        BIC = round(summary.bic[i]; digits = 1),
        at_bound = summary.at_bound[i],
        seconds = round(summary.seconds[i]; digits = 1),
    )
    for i in eachindex(family_names)
]
```

Three things to read, in this order:

1. **Train against validation and test.** A model whose training error is much smaller than its test error spent its parameters on the noise of the points it saw. The test column is what the model does for points it never saw.
2. **AIC and BIC** are ``n\ln(\mathrm{SSE}/n) + 2k`` and ``n\ln(\mathrm{SSE}/n) + k\ln n``: the lowest value explains the points best for the parameters spent. BIC penalizes parameters more than AIC from eight points on. They are a guide, not a test, because the points of one article are not independent.
3. **The error of each property.** A total can hide that a model is good in the density and bad in the vapour pressure:

```@example families
properties_of_fit = [string(g.property) for g in data.groups]
[
    (; model = family_names[i], property = properties_of_fit[j], mean_abs = round(by_property[i].mean_abs[j]; digits = 2), bias = round(by_property[i].bias[j]; digits = 2))
    for i in eachindex(family_names) for j in eachindex(properties_of_fit)
]
```

The expectation from the thermodynamics is an order: the SAFT equations describe the liquid and its compressibility best because the segment and the association energy have a physical meaning for the chain; **CPA** improves on PC-SAFT where the association is strong (the volume of a SRK form and an association term fitted to the same data), but its cubic repulsion limits the speed of sound; the cubic equations with fixed critical point have two parameters and a rigid ``Z_c``, and the translation moves the whole liquid line without changing the slope of the density with temperature, so they are the worst in the speed of sound and in the vapour pressure far from the normal boiling point. The numbers above are the check of that expectation for *this* substance and *these* points, which is the point of the page.

## Against the experimental data

[`fitted_models`](@ref) gives the fitted models in the order of the table, and the figure of the package puts all of them with the points and the deviations. The density at 0.1 MPa:

```@example families
rho = plotdata(v; property = "Mass density", pressure = (0.05u"MPa", 0.15u"MPa"), pressure_unit = "MPa", calc = NamedTuple{Tuple(Symbol.(family_names))}(calc.density))
plot_comparison(rho; marker_by = :year_group)
```

The speed of sound, which measures the stiffness of the liquid, ``w^2 = (c_p/c_v)(\partial p/\partial\rho)_T``, and is the most demanding test of the repulsion and of the association:

```@example families
w = plotdata(v; property = "Speed of sound", pressure = (0.05u"MPa", 0.15u"MPa"), pressure_unit = "MPa", calc = NamedTuple{Tuple(Symbol.(family_names))}(calc.sound))
plot_comparison(w; marker_by = :year_group)
```

## Where the fitted parameters ended

The parameters of the SAFT equations have a physical size, so they can be compared with the literature values: a fit that moves the segment number or the diameter much from them is trading physics for the curve. With the critical point fixed in the cubic equations and CPA, they have fewer degrees of freedom to wander:

```@example families
[(; model = family_names[i], parameters = fitted_parameters[i]) for i in eachindex(family_names)]
```

## In your own code

```julia
comparison = fit_families(data, models; critical, derivative_free = NLopt.LN_BOBYQA(), optimizer = OptimizationOptimJL.LBFGS())
comparison.summary                  # one NamedTuple for each model
comparison.properties               # one for each model and property
fitted_models(comparison)           # the models, for plot_comparison, plot_parity, fit_residuals...
```

`parameters = Dict("CPA" => (; parameters = (...), fixed = (:Tc,)))` replaces the default parameters of one model, and `options = Dict("CPA" => (; maxiters = 400))` gives it its own keywords of [`fit_parameters`](@ref). To free the critical constants of the cubic equations, `default_parameters(model; critical, free_critical = true)`; to fit the acentric factor with `Tc` and `Pc` free too is possible, but the three are strongly correlated (they are linked by the form of the equation), which the bounds and the validation error then show. For mixtures, the same comparison applies once the binary parameters are in the parameters of each family.
