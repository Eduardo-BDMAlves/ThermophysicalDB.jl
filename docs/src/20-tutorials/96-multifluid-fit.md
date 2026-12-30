```@meta
CurrentModule = ThermophysicalDB
```

# [Adding a fluid to a multifluid model: propane in EOS-CG-2021](@id tutorial_multifluid_fit)

**Goal**: EOS-CG-2021 [Neumann2023](@cite) is a multifluid model of the mixtures of carbon capture and storage: an empirical Helmholtz equation for each of its pure fluids and, for each pair, a reducing function of temperature and density (and, for some pairs, a departure function). Propane is not one of its fluids. This page adds it, with its reference equation [Lemmon2009](@cite), and fits the reducing functions of its pairs with carbon dioxide, methane, hydrogen sulfide and oxygen to the phase equilibria and densities of the archive. The result is a model of five fluids, kept as a description that says where every number comes from, and compared with GERG-2008 [Kunz2012](@cite), which has all four pairs.

The page goes through the whole interface: [`MultifluidPure`](@ref) and [`MultifluidSpec`](@ref) describe the model, [`ClapeyronModel`](@ref) builds it with [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) [Walker2022](@cite), [`multifluid_pairs`](@ref) lists its pairs, [`fit_pairs`](@ref) fits a pair and [`with_fitted_pairs`](@ref) writes the fit into the description. The fit of a binary with a cubic or a SAFT equation is in [Fitting the interaction parameter of a binary mixture](@ref tutorial_mixture_fit); this page uses the same data and the same problem.

```@setup multifluid
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Statistics, Clapeyron
```

!!! note "The fit is shown, not run"
    The cell that fits (the plain code block) is not executed when the documentation is built: its results, the fitted parameters of each pair, are kept in a cache file and refreshed when the code of the page, the experimental points or the version of Clapeyron, Optimization or OptimizationNLopt change. The rest of the page runs on every build: the models are built again from the cached parameters, and every deviation and table below is computed from them.

## What is fitted

A multifluid model writes the reduced residual Helmholtz energy of a mixture as that of its pure fluids, each at the reduced state of the mixture, plus a departure term:

```math
\alpha^r(\delta, \tau, \bm{x}) = \sum_i x_i\,\alpha^r_{0i}(\delta, \tau) + \sum_{i<j} x_i x_j F_{ij}\,\alpha^r_{ij}(\delta, \tau),
\qquad \delta = \frac{\rho}{\rho_r(\bm{x})}, \quad \tau = \frac{T_r(\bm{x})}{T}.
```

The reducing temperature and density of the mixture come from those of the pure fluids (their critical points) and from four parameters of each pair:

```math
T_r(\bm{x}) = \sum_i x_i^2 T_{c,i} + \sum_{i<j} 2 x_i x_j\,\beta_{T,ij}\gamma_{T,ij}\,\frac{x_i + x_j}{\beta_{T,ij}^2 x_i + x_j}\,\sqrt{T_{c,i} T_{c,j}},
```

and the same for ``1/\rho_r`` with ``\beta_{v,ij}``, ``\gamma_{v,ij}`` and the combination ``\frac{1}{8}\left(\rho_{c,i}^{-1/3} + \rho_{c,j}^{-1/3}\right)^3`` of the critical volumes. With ``\beta = \gamma = 1`` the rule is a plain combination of the critical points; ``\gamma`` scales the cross term and ``\beta`` makes it asymmetric in the composition. The temperature parameters move the phase equilibrium most, and the density parameters the volume of the mixture.

A new pair has no departure function, and this page fits only ``\beta_T, \gamma_T, \beta_v, \gamma_v`` ([`fit_departure`](@ref) and [`fit_multifluid`](@ref) fit one, see the last sections). This is the first level of the development of a multifluid model: the departure functions of EOS-CG-2021 and GERG-2008 were fitted, after the reducing functions, for the pairs with the most and the best data.

## The new fluid

The equation of a pure fluid is given in the JSON format of CoolProp [Bell2014](@cite), the format of the pure fluids of Clapeyron. The one of propane is in the assets of this documentation: the file of CoolProp, without the parts that Clapeyron does not read (the superancillary functions of the saturation curve and the transport properties). With CoolProp.jl loaded, `Clapeyron.coolprop_json_string("propane")` gives the same equation.

```@example multifluid
file = joinpath(pkgdir(ThermophysicalDB), "docs", "src", "assets", "propane-lemmon2009.json")
propane = MultifluidPure("propane", file; source = "Lemmon et al. (2009), from CoolProp")
```

[`MultifluidSpec`](@ref) describes a model: the components, the published model it starts from (`base`), the pure fluids that it adds or replaces and the pairs that it sets. Nothing is fitted yet, so the pairs of propane have no values:

```@example multifluid
others = ["carbon dioxide", "methane", "hydrogen sulfide", "oxygen"]
spec = MultifluidSpec(["propane", others...]; base = :EOS_CG, pures = [propane])
```

[`multifluid_pairs`](@ref) lists every pair of the model, with its values and where they come from. The six pairs of the fluids of EOS-CG-2021 are `:published`; the four of propane are `:default`, with ``\beta = \gamma = 1``:

```@example multifluid
pairs_table(spec) = [
    (; pair = "$(p.a) + $(p.b)",
       beta_T = round(p.beta_T; digits = 4), gamma_T = round(p.gamma_T; digits = 4),
       beta_v = round(p.beta_v; digits = 4), gamma_v = round(p.gamma_v; digits = 4),
       p.departure, p.origin, p.note)
    for p in multifluid_pairs(spec)
]
pairs_table(spec)
```

`ClapeyronModel(spec)` builds the model with the public constructor of Clapeyron, `MultiFluid`, from the files of EOS-CG-2021 and from files that it writes from the description. The fluids and pairs of the base are untouched: a mixture of carbon dioxide and methane has the same volume in the new model as in EOS-CG-2021.

```@example multifluid
m = ClapeyronModel(spec)
cg = EOS_CG(["carbon dioxide", "methane"])
z5 = [0.0, 0.7, 0.3, 0.0, 0.0]   # the order of the model: propane, CO2, methane, H2S, O2
(new_model = Clapeyron.volume(m.model, 5e6, 280.0, z5), eos_cg = Clapeyron.volume(cg, 5e6, 280.0, z5[2:3]))
```

## The data of the pairs

Each pair is fitted alone, as a model of two fluids. The phase equilibria of the archive are vapour pressures of the mixture; [`fit_data`](@ref) turns each into a bubble or a dew pressure by the phase of its composition, as in [the binary fit](@ref tutorial_mixture_fit). The densities are the mass densities of the mixture at a temperature, a pressure and a composition.

```@example multifluid
db = database(progress = false)
vle = "Vapor or sublimation pressure"
selection(other, property) =
    points(db; component = ["propane", other], exact = true, match = :all, property)
[
    (; pair = "propane + $other",
       phase_equilibria = length(selection(other, vle)),
       densities = length(selection(other, "Mass density")),
       references = length(unique(table(selection(other, [vle, "Mass density"])).doi)))
    for other in others
]
```

```@setup multifluid
# the experimental points that the fit reads, for the fingerprint of the cache
fingerprint_points = [v for o in others for v in table(selection(o, [vle, "Mass density"])).value]
```

Carbon dioxide, methane and hydrogen sulfide have phase equilibria and densities; oxygen has a few dozen bubble points and no density, so only its temperature parameters are fitted.

## Fitting

Each pair is fitted in two stages, from ``\beta = \gamma = 1``:

1. ``\beta_T`` and ``\gamma_T`` to the phase equilibria, which they set.
2. The four parameters to the phase equilibria and the densities together, from the result of the first stage (when the pair has densities). The phase equilibria keep the temperature parameters where they were, and the densities set the density parameters.

The densities are solved, like the bubble and dew points, from the measured value of each point ([`evaluate_near!`](@ref)): without a phase, the volume solver of Clapeyron looks for the liquid and the vapour roots and keeps the stable one, and at a few states (a gas of propane and carbon dioxide at 0.6 MPa and 360 K) one of the two searches fails or not depending on the parameters. That point would gain and lose its value as ``\gamma_v`` changes, which puts steps in the loss and stops the search where it starts; started from the measured density, the solver finds the root of the measured phase at every value of the parameters.

The data of each stage are split into training, validation and test points, as in the binary fit, with the Huber loss (``\delta = 1\,\%``) and a penalty of 10 % for a point without a value. [`fit_pairs`](@ref) runs the search: it first looks for the minimum with the bubble and dew points evaluated at the measured state ([`with_vle`](@ref)), a few hundred times faster than solving them, from the best point of a grid over the bounds; it then polishes the result with the points solved, in a box of ± 2 % around it. When the measured state is a poor stand-in for the solved points (dew points close to the critical point of the mixture), the polish starts from the start of the stage if that is better, so the second stage never ends worse than the first. A pair takes from a few seconds to under a minute.

[`with_fitted_pairs`](@ref) writes each fit into the description: the fitted model of two fluids is a part of the model of five, and its pair is now `:fitted`, with a note on the data it was fitted to.

```julia
using Optimization, OptimizationNLopt

settings = (; split = (0.5, 0.25, 0.25), split_by = :stratified, seed = 1)
problem_settings = (; loss = HuberLoss(1.0), penalty = 10.0)
function fit_pair(other)
    pair = MultifluidSpec(["propane", other]; base = :EOS_CG, pures = [propane])

    # 1. beta_T and gamma_T, to the phase equilibria
    model = ClapeyronModel(pair)
    data = fit_data(selection(other, vle), model; settings...)
    space = default_parameters(model; pairs = (:beta_T, :gamma_T)).parameters
    first_stage = fit_pairs(FitProblem(data, model, space; problem_settings...); optimizer = NLopt.LN_BOBYQA(), balance = :none)
    pair = with_fitted_pairs(pair, first_stage)

    # 2. the four parameters, to the phase equilibria and the densities
    length(selection(other, "Mass density")) == 0 && return (; vle = first_stage.θ, all = Float64[])
    model = ClapeyronModel(pair)   # starts where the first stage ended
    data = fit_data(selection(other, [vle, "Mass density"]), model; settings...)
    space = default_parameters(model).parameters
    second_stage = fit_pairs(FitProblem(data, model, space; problem_settings...); optimizer = NLopt.LN_BOBYQA(), grid = 4, balance = :none)
    return (; vle = first_stage.θ, all = second_stage.θ)
end
fits = (; (Symbol(replace(other, " " => "_")) => fit_pair(other) for other in others)...)
```

```@setup multifluid
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/96-multifluid-fit.md";
    key = "multifluid-propane-eos-cg", block = 1, needle = "fit_pairs(",
    packages = ("Optimization", "OptimizationNLopt", "Clapeyron"),
    inputs = (:fingerprint_points,),
    results = (fits = 1,),
)
```

The cell keeps the fitted parameters of each stage (`fits`). The description of the fitted model is made from them as the cell would make it, with [`with_fitted_pairs`](@ref) after each stage:

```@setup multifluid
# The same steps as the cell that fits, from the cached parameters: the problems are built again and
# a `FitResult` at the cached parameters stands for each fit.
settings = (; split = (0.5, 0.25, 0.25), split_by = :stratified, seed = 1)
problem_settings = (; loss = HuberLoss(1.0), penalty = 10.0)
fitted = spec
for other in others
    f = getfield(fits, Symbol(replace(other, " " => "_")))
    pair = MultifluidSpec(["propane", other]; base = :EOS_CG, pures = [propane])
    model = ClapeyronModel(pair)
    data = fit_data(selection(other, vle), model; settings...)
    problem = FitProblem(data, model, default_parameters(model; pairs = (:beta_T, :gamma_T)).parameters; problem_settings...)
    result = FitResult(problem, f.vle, :Success, nothing)
    pair = with_fitted_pairs(pair, result)
    if isempty(f.all)
        global fitted = with_fitted_pairs(fitted, result)
        continue
    end
    model = ClapeyronModel(pair)
    data = fit_data(selection(other, [vle, "Mass density"]), model; settings...)
    problem = FitProblem(data, model, default_parameters(model).parameters; problem_settings...)
    global fitted = with_fitted_pairs(fitted, FitResult(problem, f.all, :Success, nothing))
end
```

```@example multifluid
pairs_table(fitted)
```

The six pairs of EOS-CG-2021 are as they were. The four of propane are fitted, each with the data it was fitted to.

## The fitted pairs and GERG-2008

GERG-2008 has the four pairs, fitted to the data of its time with the same reducing functions (and a departure function for propane with carbon dioxide and with methane). Its parameters and ours:

```@example multifluid
gerg_pair(other) = GERG2008(["propane", other]).mixing.params
[
    (; pair = "propane + $other", parameter = name,
       fitted = round(getfield(row, name); digits = 3),
       gerg_2008 = round(getfield(gerg_pair(other), name).values[1, 2]; digits = 3))
    for other in others
    for row in (only(r for r in multifluid_pairs(fitted) if r.a == "propane" && r.b == other),)
    for name in (:beta_T, :gamma_T, :beta_v, :gamma_v)
]
```

The four parameters of carbon dioxide agree with GERG-2008 to better than one per cent, and so does ``\gamma_T`` of hydrogen sulfide. For methane, whose pair in GERG-2008 has a departure function, the reducing functions alone take other values to describe the same data. GERG-2008 has no fitted pair for propane and oxygen (``\beta = \gamma = 1``); the bubble points of the archive give ``\gamma_T = 1.16``.

The deviations on all the points of each pair (training, validation and test), in percent: the mean of their absolute values, and the number of points without a value. The models are the pair at ``\beta = \gamma = 1``, the fitted pair, and GERG-2008:

```@example multifluid
function deviations(model, other)
    data = fit_data(selection(other, [vle, "Mass density"]), model; settings...)
    map(zip(data.groups, fit_residuals(data, model))) do (group, r)
        (; group.property, points = length(r),
           mean_abs = round(mean(abs, filter(isfinite, r)); digits = 2),
           no_value = count(!isfinite, r))
    end
end
pair_spec(s, other) = MultifluidSpec(
    ["propane", other]; base = :EOS_CG, pures = [propane],
    pairs = [MultifluidPair(r.a, r.b; r.beta_T, r.gamma_T, r.beta_v, r.gamma_v, origin = r.origin, note = r.note)
             for r in multifluid_pairs(s) if r.a == "propane" && r.b == other && r.origin === :fitted],
)
comparison = [
    (; pair = "propane + $other", d.property, d.points,
       start = d.mean_abs, start_no_value = d.no_value,
       fitted = f.mean_abs, fitted_no_value = f.no_value,
       gerg_2008 = g.mean_abs, gerg_no_value = g.no_value)
    for other in others
    for (d, f, g) in zip(
        deviations(ClapeyronModel(pair_spec(spec, other)), other),
        deviations(ClapeyronModel(pair_spec(fitted, other)), other),
        deviations(ClapeyronModel(GERG2008(["propane", other])), other),
    )
]
```

At ``\beta = \gamma = 1`` the bubble pressures are off by 20 % (carbon dioxide, hydrogen sulfide) to 50 % (methane), the densities by 1 % to 4 % (25 % for one source of hydrogen sulfide), and some points have no phase equilibrium at all. Fitted:

- **Carbon dioxide**: at the level of GERG-2008 for every group, with the same parameters.
- **Methane**: the bubble points and the densities of the larger source are closer than with GERG-2008; the dew points, close to the critical point of the mixture, are at 4.5 %, where GERG-2008 is at 4.2 % but has no dew point at 4 of the 23. The archive has 10 more dew points of this system, which are left out: Kandil et al. published them in two articles, and [`points`](@ref) keeps the earlier one (see [Repeated points](@ref repeated_points)). One source of densities stays at 0.4 % (0.1 % with GERG-2008): the reducing functions alone do not describe every set of data, which is what a departure function is fitted for.
- **Hydrogen sulfide**: the bubble points at 1.5 % (1.05 % with GERG-2008), two sources of densities at the level of GERG-2008 and the third at 2.4 % (6.9 % with GERG-2008).
- **Oxygen**: the bubble points of both sources at 0.4 % and 1.5 %. With ``\beta = \gamma = 1``, GERG-2008 and the new model have no bubble point at most points of the second source (GERG-2008 finds one at a single point, far from the measurement).

The deviation of each phase equilibrium point against the temperature, at the start and fitted:

```@example multifluid
fig = Figure(size = (760, 640))
for (row, other) in enumerate(others)
    for (column, (label, s)) in enumerate((("beta = gamma = 1", spec), ("fitted", fitted)))
        model = ClapeyronModel(pair_spec(s, other))
        data = fit_data(selection(other, vle), model; settings...)
        ax = Axis(fig[row, column];
                  title = row == 1 ? label : "",
                  ylabel = column == 1 ? "propane +\n$other (%)" : "",
                  xlabel = row == length(others) ? "temperature (K)" : "")
        for (group, r) in zip(data.groups, fit_residuals(data, model))
            scatter!(ax, group.conditions[1], r; markersize = 5, label = group.property)
        end
        row == 1 && column == 2 && axislegend(ax; position = :rt, labelsize = 10)
    end
end
fig
```

## The model of five fluids

`ClapeyronModel(fitted)` is the model of the five fluids, with the fitted pairs of propane and the published pairs of EOS-CG-2021. It is evaluated like any model of a mixture, with one mole fraction per component after the conditions of the property:

```@example multifluid
m = ClapeyronModel(fitted)
model_args(m, "Mass density")
```

```@example multifluid
z = (0.05, 0.90, 0.03, 0.01, 0.01)   # propane, CO2, methane, H2S, O2
evaluate(m, "Mass density", 10e6, 300.0, z...)   # Pa, K: kg/m³
```

The description is the state of the model. It holds the equation of propane, the base, and the values and origin of each pair; it builds the same model each time, and it does not depend on the files of Clapeyron beyond those of the base. Fitting another pair, or the same pair to more data, is one more `with_fitted_pairs`.

## Saving the model

[`save_multifluid`](@ref) writes the description to a JSON file and [`load_multifluid`](@ref) reads it back: the base, the equations of the pure fluids that it adds and every pair with its values, departure function, origin and note. The model built from the file is the same:

```@example multifluid
path = save_multifluid(joinpath(mktempdir(), "eos-cg-propane.json"), fitted)
same = ClapeyronModel(load_multifluid(path))
evaluate(same, "Mass density", 10e6, 300.0, z...) == evaluate(m, "Mass density", 10e6, 300.0, z...)
```

## A fluid without an equation

Propane has a reference equation. A fluid that has none is fitted first, with [`fit_helmholtz`](@ref). [`helmholtz_template`](@ref) makes the start of that fit from the critical point, the molar mass, the acentric factor, an ideal gas and the terms of a published structure, all of whose coefficients are fitted. Here it is propane again, as if it had no equation, so that the result can be compared with the reference:

```julia
critical = (T = 369.89, p = 4.2512e6, rho = 5000.0)      # K, Pa, mol/m³
template = helmholtz_template(
    "propane"; critical, molar_mass = 44.0956, acentric = 0.1521,
    ideal = ReidIdeal(["propane"]), structure = :propane_lemmon2009,
)
property = [
    "Mass density", "Speed of sound", "Molar heat capacity at constant pressure",
    "Molar heat capacity at constant volume", "Vapor or sublimation pressure",
]
pure = fit_helmholtz(
    db, template;
    critical, balance = :auto, data = DataOptions(seed = 1),
    filters = (; component = "propane", pure = true, property),
)
pure.fit.groups                                           # the deviation of each property

spec = MultifluidSpec(
    ["propane", "carbon dioxide"]; base = :EOS_CG, pures = [MultifluidPure("propane", pure.fit)],
)
mixture = fit_multifluid(db, spec; pairs = [("propane", "carbon dioxide")], fit_options = (; balance = :auto))
save_multifluid("eos-cg-new-propane.json", mixture)
```

For the pair, `fit_multifluid` fits the reducing functions, since the base has none, and then a departure function: the bubble pressures of the training points deviate by 1.1 % on average, the densities of the liquid by 0.17 % and those of the fluid by 0.03 %. The fit of the pure fluid takes under a minute, that of the pair two to three, and the equation of the pure fluid gives the vapor pressure of the reference equation within 0.06 % from 200 K to the critical point, the liquid density within 0.04 % and the speed of sound within 0.03 % at the three states compared. The structure is the one that was optimized for propane, so this is the favourable case. With the same structure, for two fluids that it was not made for and that Clapeyron does not have:

| fluid | vapor pressure, above ``0.75\,T_c`` | vapor pressure at ``0.55\,T_c`` | pairs with data |
|:--|--:|--:|:--|
| dimethyl ether | 0.4 % | 2.6 to 3.6 % | carbon dioxide, nitrogen |
| 2,3,3,3-tetrafluoroprop-1-ene | 0.03 % | 2.6 % | nitrogen, argon (about 20 points each) |

(largest difference from the published equation of each fluid). What to look at in a new fluid:

- `fit.groups` has the deviation of each property in standard uncertainties. A property with a deviation much larger than the others is one that the equation does not follow; another structure (`:span_wagner_nonpolar`, `:span_wagner_polar`), `balance = :none` or another split are the first things to try.
- Without an ideal gas in Clapeyron, `ideal = :fit` with `ideal_exponents = [-1.0, -2.5, -5.0]` fits its heat capacity to the heat capacities and speeds of sound of the data.
- `pairs` of [`fit_multifluid`](@ref) says which pairs are fitted. Without it every pair with data is, those that the base model already has included.

## What is not done yet

- [`fit_multifluid`](@ref) uses the bubble and dew pressures and the densities. The composition of the other phase and the dew points of the retrograde region are not used.
- A pair keeps one departure function, of power terms: the exponential and Gaussian terms of the departure functions of some pairs of the base models are kept when they come from the base, and not fitted.
- Writing the model as a ThermoML equation.
