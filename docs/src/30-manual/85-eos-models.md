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

A list of several components is a model of their mixture, see [Mixtures](#mixtures).

### The molar mass

The molar quantities of an equation of state become mass densities, specific volumes and specific heat capacities with the molar mass of the component, and the parameter files of an equation carry one that may differ from the substance of your data (a rounded atomic mass, another isomer, a mixture of isomers under one name). By default the model takes it from the compound database of the package, which comes from PubChem ([`component_molar_mass`](@ref)); `molar_mass` chooses another source.

```julia
m = ClapeyronModel(PCSAFT, ["toluene"])                          # PubChem: 0.09213842 kg/mol
m = ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = :clapeyron) # the one of the parameter files
m = ClapeyronModel(PCSAFT, ["toluene"]; molar_mass = 0.0921)     # a number, in kg/mol
m = ClapeyronModel(PCSAFT, ["108-88-3"]; molar_mass = component_molar_mass("108-88-3"))
component_molar_mass("toluene")                                   # 0.09213842 (kg/mol)
```

The first lookup of a session reads the compound database (the lists are downloaded once, about 45 MB; a compound that is not in them is asked of PubChem and kept). The value is written in the parameters of the equation, so the mass density, the specific heat capacities, the fits and the backend of Clapeyron all use the same number, and a name that PubChem gives to compounds of different molar masses is an error that asks for a CAS number or an InChIKey. The molar properties (molar volume, molar heat capacities) do not depend on it.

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
| Sublimation pressure, Sublimation temperature (a `CompositeModel` with a solid) | T, p | Pa, K |
| Molar enthalpy (entropy) of vaporization or sublimation | T | J/mol (J/(mol K)) |
| Molar heat capacity at saturation pressure (of the liquid) | T | J/(mol K) |
| Boiling temperature at pressure P | p | K |
| 2nd virial coefficient | T | m³/mol |
| Normal boiling temperature, Critical temperature, pressure, molar volume, specific volume, density, compressibility factor | none | K, Pa, m³/mol, m³/kg, kg/m³, 1 |

The absolute enthalpy, entropy and energies of an equation of state depend on the reference of its ideal-gas part, so they are compared with data only when the data have the same reference.

### Primitives and composed properties

Every property is either a primitive of the equation (a function of Clapeyron: `volume`, `isobaric_heat_capacity`, `saturation_pressure`, ...) or composed once from primitives: the volumetric heat capacity is the molar heat capacity times the amount density, and the specific one is the molar one over the molar mass. [`register_derived!`](@ref) writes such a composition for any family of models, and [`register_property!`](@ref) adds a primitive:

```julia
register_derived!(
    :clapeyron, "Heat capacity at constant pressure per volume",
    ("Molar heat capacity at constant pressure", "Amount density"), *;
    unit = "J/(m3 K)",
)
```

## Phases

An equation of state has up to three volumes at one temperature and pressure, and the phase of the point chooses one. The phase comes from the file: `Liquid` (also saturated, `Liquid mixture n`, `Solution`) takes the root of the liquid, `Gas` and `Vapor` the one of the vapour, and `Fluid (supercritical or subcritical phases)`, `Liquid + Vapor` or no phase at all take the stable one, the root of the smallest Gibbs energy. Crystals, glass and liquid crystals are not states of these equations: the value is `NaN`. A fit leaves the points in these phases out, and the plan and the log say how many they are (`left out: 156 points of Molar heat capacity at constant pressure, Crystal`). The properties of the saturation line (`Vapor or sublimation pressure`, enthalpy of vaporization) have no phase.

The archive has the pressures of vaporization and of sublimation under one name, and the phase of the point (`Crystal`) tells them apart. A fit leaves the points of sublimation out, and says how many they are, unless the model has a solid with an equation of its own, which Clapeyron puts in equilibrium with the vapor:

```julia
ice = CompositeModel("water"; solid = IAPWS06(), fluid = IAPWS95())
data = fit_data(points(db; component = "water", pure = true, exact = true), ClapeyronModel(ice))
```

The sublimation pressures are then a group of their own, `Sublimation pressure`. Clapeyron has no enthalpy of sublimation, so its points always stay out.

## In a figure or a fit

```julia
d = plotdata(db; component = "toluene", exact = true, pure = true,
             property = "Mass density", phase = "Liquid")
plot_comparison(d; model = m)

data = fit_data(points(db; component = "toluene", pure = true, exact = true), m;
                property = ["Mass density", "Speed of sound"])
fit_residuals(data, m)       # percent deviation of each point
```

### Points given at a density instead of a pressure

A heat capacity measured along an isochore states its density, not its pressure (see [`StateTable`](@ref)). An equation of state gives the pressure explicitly at `(ρ, T)`, so such points are not left out: [`fit_data`](@ref) reads the density they state (amount or mass density, molar or specific volume; a mass basis needs a pure fluid) into the `density` of the group, and the model is evaluated at its own pressure there, [`state_pressure`](@ref), which is the same state on the root of the phase of the point. In a fit of the parameters that pressure follows them at every step, and in [`fit_helmholtz`](@ref) the row is written at the stated density directly, so an isochoric heat capacity is an exact linear row. A model without [`takes_states`](@ref) (a [`FunctionModel`](@ref)) still leaves those points out and counts them in `skipped`.

## The automatic fit

[`fit_model`](@ref) fits an equation from its constructor, the names of the components and the submodels, with everything else chosen by the package: the points of exactly those components, every property that the model can calculate (in the units of the package, in groups by property and phase, split into training, validation and test points), the default parameters with their bounds (the own parameters of a pure substance, the pairs of a mixture) and the default solver.

```julia
using ThermophysicalDB, Clapeyron
db = database()
result = fit_model(db, PR, ["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL,
                   temperature = (280.0, 420.0))
group_report(result.mixture)
```

A mixture is fitted in stages: each pure fluid first, alone and with its own points, and then the pairs of the mixture with those fits (`result.pures` and `result.mixture`). `stages` changes this: `:recombine` ends with a fit of all those parameters together (`result.joint`), `:pairs` fits only the pairs, and `:joint` fits everything at once, which is not recommended because many parameters far from their values make up for one another.

A selection of your own goes in the place of the database, with the points that you chose and no others:

```julia
chosen = points(db; component = "propane", temperature = (200.0, 400.0), property = ["Mass density", "Speed of sound"])
chosen = setdiff(chosen, points(chosen; pressure = (50_000, Inf)))      # without the points above 50 MPa
plan = fit_plan(chosen, PCSAFT, ["propane"])
```

A fit of a pure substance leaves out the points of other compounds that the selection has, and says how many they are.

The keywords of [`points`](@ref) and [`fit_data`](@ref) filter the points (`temperature`, `property`, `outliers`, ...). Before it fits anything, [`fit_plan`](@ref) shows what would be fitted: the groups of points with their training, validation and test counts, the parameters with their start and bounds, and the solver. [`edit_plan`](@ref) changes the plan (it can drop a property, fix a parameter or set its bounds), and `fit_model(plan)` runs it:

```julia
plan = fit_plan(db, PR, ["ethanol", "water"]; mixing = MHV1Rule, activity = NRTL)
plan = edit_plan(plan; drop = "Bubble pressure" => "Gas", fix = :b21)
result = fit_model(plan)
```

The plan weights the properties, so that a call needs no weights: the variables that bound the vapor-liquid equilibrium count the most.

| property | weight |
| --- | --- |
| bubble and dew pressure | 100 |
| bubble and dew temperature | 30 |
| mass density, molar heat capacity at constant pressure and at saturation pressure | 10 |
| vapor pressure of a pure fluid | 5 |
| compositions and all the others | 1 |
| speed of sound | 0.3 |
| isobaric coefficient of expansion | 0.1 |

These weights are a choice of the package. `group_weights = Dict("Speed of sound" => 1.0)` changes the property that it names and leaves the others, `group_weights = :mean` gives 1 to all, and the balance of the groups multiplies the weights. [`fit_data`](@ref) alone has no weights, and [`fit_helmholtz`](@ref) has its own.

An equation without an `idealmodel` of yours takes `ReidIdeal` when the data have heat capacities or speeds of sound: the default of Clapeyron, `BasicIdeal`, has the heat capacity of a monatomic gas. Its coefficients are fitted to the heat capacities of the ideal gas alone when the data have them, and with the equation otherwise. `idealmodel = BasicIdeal` keeps the default of Clapeyron.

Some equations stop the fit before it starts, with a message that says why: those of group contributions (`HeterogcPCPSAFT`, `SAFTgammaMie`) and `SPUNG`, which are predictive, and those that the installed version of Clapeyron cannot calculate for the components (`YFR` for mixtures, `TVTPR` and `pharmaPCSAFT` in 0.6.32).

The submodels are those of Clapeyron, by the keywords of its constructors (`alpha`, `translation`, `mixing`, `activity`, `idealmodel`, `cubicmodel`, ...); a model that Clapeyron does not have is written for Clapeyron first. Every parameter of the equation and of its submodels can be fitted. `free` says which ones the fit changes, with a start or `(initial, lower, upper)` when wanted, and `fixed` gives values to others:

```julia
plan = fit_plan(db, CPA, ["ethanol"]; translation = ConstantTranslation, idealmodel = ReidIdeal,
                free = (:c1, :epsilon_assoc, :bondvol, :translation_v_shift),
                fixed = (a = 0.85, b = 4.9e-5))
```

The plan lists every parameter with its value and where it comes from: the user, the files of Clapeyron or a default of the package (the shift of `ConstantTranslation`, which Clapeyron has no values for, starts at zero). The parameters in `fixed` are equality constraints of the fit, and so are the `conditions` on what the whole equation calculates, such as its critical point (in the CPA, with the association):

```julia
fit_plan(db, CPA, ["ethanol"]; idealmodel = ReidIdeal,
         conditions = ("Critical temperature" => 514.8, "Critical pressure" => 6.149e6))
```

The solvers minimize the augmented Lagrangian ([`AugmentedLagrangian`](@ref)): the loss of the points plus a term for each constraint, in rounds that update the multipliers until every constraint is met within a relative ``10^{-6}``. [`constraint_report`](@ref) has the value that each one reached and its multiplier, which says how much the loss would change with the target.

[`parameter_catalogue`](@ref) has the names: a prefix for the submodels (`alpha_M`, `translation_v_shift`, `ideal_a`), and in a mixture the position of the component (`segment_1`, `epsilon_assoc_2`) or of the pair (`k12`, `epsilon_assoc12`).

### The free parameters of a mixture

Without `free` or `pairs`, the plan of a mixture frees the parameters of the pairs that the data determine: `k`, `l`, the energy and the volume of the cross association, and those of the activity model with its non-randomness. It measures how much each one changes a sample of the training points (300, of every group) at the start of the fit, by the derivatives of the model. When a parameter changes nothing there, it measures again a little off the start: the non-randomness of the NRTL has no effect while its `a` and `b` are zero, and it has one as soon as they are not. The default ones (`k`, or the parameters of the activity model) come first, and only one that changes nothing stays out. The others enter one by one, the largest effect first, on three conditions:

- **It has an effect.** Over the whole range of the parameter the points change by 1 % at least, as a mean with the weights of the fit.
- **It is told from the others.** At least a tenth of its effect is not a combination of those of the parameters already free. Otherwise the fit has many equal solutions along a valley.
- **There are points for it.** The training data have 5 points for each free parameter.

The plan shows the reason next to each parameter that stays fixed. The choice follows the estimability analysis of [Yao et al. (2003)](https://doi.org/10.1081/PRE-120024426) and the two measures of [Brun et al. (2001)](https://doi.org/10.1029/2000WR900350). It holds at the start of the fit, so the end measures again, and a free parameter that the data do not determine there is *poorly determined* in the problems of the fit.

What the user sets is worth more: `free` names the parameters of the fit, `pairs` their kinds, and with either nothing is measured. `fixed` keeps one out of the choice, and `edit_plan` changes the plan. A multifluid model, and one without derivatives in its parameters, keep the default ones.

### [The association between two components](@id cross_association)

In a mixture of two components that associate with themselves, such as water and ethanol, the molecules also bond with each other. Clapeyron has no volume of association for many of these pairs, and by default it combines nothing (`combining = :nocombining`): the two components do not bond, and the `k` of the pair has to make up for it. With the published parameters of the PCP-SAFT, half water and half ethanol at 330 K have a bubble pressure of 65.8 kPa without these bonds and of 35.2 kPa with them.

So the plan of a SAFT equation or of the CPA starts such a pair from the **CR-1 rule**: the mean of the two energies and the geometric mean of the two volumes,

```math
\varepsilon_{12} = \frac{\varepsilon_{11} + \varepsilon_{22}}{2}, \qquad \kappa_{12} = \sqrt{\kappa_{11}\,\kappa_{22}} .
```

The plan marks the volume with *CR-1 rule*, and frees `epsilon_assoc12` and `bondvol12` when the data determine them. An energy or a volume that the files give for the pair stays as it is.

**To choose another rule**, give the `assoc_options` of Clapeyron. The plan then takes them as they are and combines nothing by itself:

```julia
# the rule of Elliott, Suresh and Donohue, with the sizes of the segments
fit_plan(db, PCPSAFT, ["water", "ethanol"]; assoc_options = AssocOptions(combining = :elliott))

# no association between the two components, the default of Clapeyron
fit_plan(db, PCPSAFT, ["water", "ethanol"]; assoc_options = AssocOptions(combining = :nocombining))
```

| `combining` | energy of the pair | volume of the pair |
|---|---|---|
| `:cr1` (default of the plan) | mean | geometric mean |
| `:elliott` or `:esd` | mean | geometric mean, times ``(\sqrt{\sigma_1 \sigma_2} / \sigma_{12})^3`` |
| `:dufal` or `:mie15` | mean | cube of the mean of the cube roots |
| `:elliott_runtime` or `:esd_runtime` | not a parameter | the strength of the bond is the geometric mean of the two strengths |
| `:nocombining` (default of Clapeyron) | none | none |

**To give the values of the pair**, use `free` with a start, or `fixed`. They need a rule that makes the pair, such as the default one:

```julia
fit_plan(db, PCPSAFT, ["water", "ethanol"]; free = (epsilon_assoc12 = (2300.0, 1500.0, 3500.0), bondvol12 = (0.1, 0.01, 0.5), k12 = (0.0, -0.3, 0.3)))
fit_plan(db, PCPSAFT, ["water", "ethanol"]; fixed = (bondvol12 = 0.12,))
```

Two cases are not changed. A component that does not associate with itself, such as carbon dioxide in the CPA, needs a site first: `sites` adds it. A model that you build yourself, `fit_plan(db, ClapeyronModel(...))`, keeps the rule that you built it with.

The critical temperature, pressure and density are not data of the default fit of a SAFT equation or of the CPA: these equations cannot meet the critical point and the liquid at once, and a few critical points would count as much as thousands of densities. The plan says what it left out; `critical_point = true` keeps them:

```julia
fit_model(db, PCSAFT, ["ethanol"]; critical_point = true)
```

While it runs, the fit writes its own log ([`FitLog`](@ref)), apart from the log of the database (`audit.log`): a line for each step before the fit (the points, the data, the parameters and the first calculation of the model, which a new session compiles), a summary of what the fit uses, one line when each stage of the solver starts and another when it ends (its loss before and after, its iterations, its time and the points without a value), one for each round of the balance and one at the end. An empty line separates the sections. In a terminal a line at the bottom moves while the fit works: what it does now, the time since it began, the iterations and the best loss. Another thread draws it, so the time also moves during a long calculation (with `julia -t 1,0`, a single thread, it moves only between the iterations). `log = :verbose` adds a line every few iterations, `log = :quiet` silences it, and `FitLog(; file = "fit.log")` also writes the lines to a file, with the time of day.

The summary comes before the solver, so that you see what a fit uses without a plan of your own:

- the submodels, the free parameters with their start and bounds, and the fixed ones, with the origin of each value;
- for each group (property and phase) of the data, the points of the three subsets, the number of articles, the ranges of the conditions and of the values, the median uncertainty and the weight;
- the loss, the deviation and the rounds of the balance;
- the deviations of the initial model from the training points of each group, and how many points it gives no value for.

The last part calculates the model once at every training point, which takes a while for a mixture with a flash; `log = :quiet` leaves the summary out.

While the solver runs, the log keeps what each part of the fit did:

- after each stage of the solver that changes the parameters, their values before and after it, and the deviations of each group of data;
- at each round of the balance, the uncertainty and the deviation that the weight of each group comes from, and then the parameters before and after the round. The loss of a round has the weights of that round, so it does not compare with the loss of the round before;
- in a fit in stages, a title for each fit (`=== fit 1 of 3: ethanol ===`);
- at the end, the parameters and the deviations before and after the whole fit, with the mean deviation of the validation and the test points.

`log = FitLog(; file = "fit.log")` keeps all of this in a file, with the time of each line, and adds what the screen does not have: every iteration of every solver, with its loss, the parameters and the loss of each group. There you see, for example, a solver that lowers the loss of one property at the cost of another. The messages of the package (`@info` and `@warn`) go to the file as well.

## Fitting the parameters of the equation

The model is also a recipe for a fit: `FitProblem(data, model, parameters)` takes the [`ClapeyronModel`](@ref), the data of [`fit_data`](@ref) and the parameters to fit, and the equation is rebuilt with the parameters of every step of the search. The parameters of the equation are named as Clapeyron names them (`segment`, `sigma`, `epsilon`, `epsilon_assoc`, `bondvol` for PC-SAFT; `lambda_a`, `lambda_r` for SAFT-VR Mie; `c1` and `a`, `b` for CPA; `Tc`, `Pc` for the cubic equations, whose `a` and `b` are recomputed; and, set by this package because Clapeyron's estimation cannot reach a submodel, `acentricfactor` (alpha function) and `Vc` (the critical volume of a Peneloux translation), see [`default_parameters`](@ref)).

```julia
data = fit_data(selection, m; property = ["Mass density", "Speed of sound"])

problem = FitProblem(
    data, m,
    (segment = (2.8, 1.0, 5.0), sigma = (3.7, 2.0, 5.0), epsilon = (285.0, 100.0, 500.0));
    fixed = (),                  # the names that the fit does not change
    loss = HuberLoss(1.0),
)
```

Each parameter is a tuple `(initial, lower, upper)` (a number alone has no bounds). `sigma` is given in angstrom, because Clapeyron stores it in metre: the factor `1e-10` is the default for `sigma`, and `factors = (name = 1e-3,)` gives another one to any parameter. The same parameters can be given as the dictionaries of the estimation of Clapeyron, a vector of `Dict(:param => :segment, :guess => 2.8, :lower => 1.0, :upper => 5.0)` (`:factor` is the scale); the problem is the same, and the package does not duplicate what a user of Clapeyron already has. A parameter of a pair of components belongs to the mixtures, see [Mixtures](#mixtures).

The problem is run by [`fit_parameters`](@ref). Without a solver it runs the default one, a chain of solvers that starts again, changes the solver and searches the whole box by itself when a solver fails, gets stuck or leaves points without a value, and returns the best parameters that it saw (see the section "The default solver" of [`fit_parameters`](@ref); `result.solution` says what each stage did):

```julia
result = fit_parameters(problem)
```

A solver of your choice, or the estimation of Clapeyron, runs alone, with the same problem, bounds, split of the data and result:

```julia
using OptimizationOptimJL
result = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS())        # automatic differentiation

using Optim
solver(f, x0, lower, upper) = Optim.minimizer(Optim.optimize(f, lower, upper, x0, Optim.Fminbox(Optim.LBFGS())))
result = fit_parameters(problem; backend = :clapeyron, solver)                  # the estimation of Clapeyron

fitted = build_model(result)     # a ClapeyronModel with the fitted parameters
result.parameters                # a NamedTuple of the parameters, ready to be saved
```

| | `backend = :optimization` | `backend = :clapeyron` |
| --- | --- | --- |
| minimizer | any solver of Optimization.jl | a function of yours `(f, x0, lower, upper) -> parameters` |
| derivatives | automatic (forward mode through the equation) or none | none: the solver decides (finite differences, a derivative-free method) |
| needs | Optimization.jl and a solver package | only Clapeyron.jl and the solver that you call |
| loss | that of the problem | that of the problem, evaluated by `EstimationData` and `EstimationProblem` of Clapeyron |

The two minimize the same function (a test compares them), so a different result is a difference of the search, not of the objective. [Fitting an equation of state to measurements](@ref tutorial_pcsaft_fit) fits PC-SAFT to the density and the speed of sound of a liquid with both, and compares them with the data in [`plot_comparison`](@ref).

### Reading a fit and making it robust

A fit minimizes one number, and the number hides how the error is shared. A fit of the density and the speed of sound can lower the total and leave the density worse than the literature parameters did, because the parameters of an equation of state tuned to the saturation line (vapour pressure and saturated-liquid density) predict the speed of sound, which depends on the compressibility ``(\partial p/\partial \rho)_T`` of the liquid, with a few percent of deviation, and moving the compressibility moves the density along the isobar as well. Look at the result before trusting it:

```julia
group_report(problem, free_initial(problem.space))   # the literature parameters: where the fit started
group_report(result)                                  # where it ended
bound_report(result)                                  # which parameters are at a bound
```

[`group_report`](@ref) gives, for each property and phase, the number of points, the loss, the signed mean deviation (`bias`), the mean and the largest absolute deviation and the points without a value; `subset = :validation` or `:test` judges the parameters on the points that the fit did not use. [`bound_report`](@ref) says which parameters ended within `1e-3` of the width of their bounds from one of them, and [`fit_parameters`](@ref) warns when it happens: the data ask for more than the bounds allow, or the model is being forced to a compromise that a single parameter cannot give. Widen the bound to see which.

The result in the REPL and the end of the log finish with the *problems of the fit*, a table with one problem in each row: the points without a value of the model and their conditions, the parameters at a bound, the parameters of the pairs of a mixture that the data do not determine, the solvers that failed and a search that ended too early. A fit without problems has no such table. The loss alone judges a result, so a fit takes parameters that lose a few points when the whole loss is lower. A lost point counts by an estimate from the measured state or by the `penalty`; its deviation is not in the table. These points show where the equation has no solution, or where the solver of Clapeyron does not find it, often next to the critical point of a mixture. When they matter, try another start (`initial`), other bounds, another solver or a larger weight of the property.

These keywords of [`fit_data`](@ref) steer the compromise, all of them acting on the loss and not on the search, so they work with both backends:

| keyword | what it does | when |
| --- | --- | --- |
| `outliers = true` (or a `NamedTuple` of the keywords of [`find_outliers`](@ref)) | leaves out the points that the outlier detection marks, before the groups are made; `data.screening` keeps the results and `disputed = :drop` also leaves out the points that only one analysis questions | a wrong unit, a typing error, a sample that was not the compound |
| `weights = :uncertainty` | each point counts as ``1/u^2`` (relative uncertainty at ``k = 2``), limited to a factor `weight_ratio = 100` around the median one and to `uncertainty_floor = 1e-4`; `missing_uncertainty = :median` (default), `:drop` or a number says what a point without uncertainty gets | the articles differ a lot in how well they measured |
| `group_weights = Dict("Speed of sound" => 0.3)` | multiplies the loss of that property | a property that the equation reproduces badly and that should not decide the parameters |
| `critical_region = CriticalRegion(radius = 0.05, weight = 0.2)` | multiplies the loss of the points near the critical point, which are a group of their own: those at a distance of at most `radius` of it in reduced temperature and pressure. The other points stay in the group of their property and phase. `weight = Dict("Mass density" => 0.5)` is for one property. [`fit_plan`](@ref) says how many points are in it and what they count, and [`edit_plan`](@ref) changes it before the fit | the equation cannot follow the critical region, and its large deviations should not decide the parameters |

```julia
data = fit_data(
    selection, m;
    property = ["Mass density", "Speed of sound"],
    outliers = true,
    weights = :uncertainty,
    group_weights = Dict("Speed of sound" => 0.3),
)
```

The weights of the points are normalized to a mean of one in each group, so they say which points count more and do not change the scale of the loss of the group. A Huber loss ([`HuberLoss`](@ref)) already makes a large deviation count linearly and not quadratically, but a single wrong point at 30 % still pulls with the force of five points at 1 % with the default band of 5 %, which is what the outlier detection is for.

### Balancing the properties automatically

The multipliers of `group_weights` are a decision of yours. The balance, `balance = :auto`, is the default of a fit and adds a second layer that the data decide, by reweighting the groups (a property in a phase) between rounds of the fit:

```julia
result = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS())
balance_report(result)          # the weight and the two parts of the scale of each group, round by round
group_report(result)            # the final `weight` of each group in the first columns
```

The idea is the one of a fit with uncertainties: a group that is measured with a small uncertainty and that the model reproduces well says more about the parameters than one that is noisy or that the model cannot reach. The scale of a group is ``\sigma^2 = u^2 + s^2``, and its weight ``1/\sigma^2`` (over the geometric mean of the groups):

- ``u`` is the **standard uncertainty of the measurements**: the median relative uncertainty of the group over ``k = 2``. It is relative, so the 3 % of a heat capacity and the 0.05 % of a density are on the same footing, whatever the unit and the order of magnitude of the property.
- ``s`` is **how far the model is from the data**: ``1.4826`` times the median of ``|\ln(\text{calculated}/\text{measured})|``. The median does not care about a few outliers, the logarithm treats ``+20\%`` and ``-20\%`` alike, and the absolute value (not the spread around the median) keeps an offset of the model, which is what a model that is wrong in a property looks like. A group with fewer than 10 points has no ``s`` (a handful of numbers does not estimate it) and is weighted by its measurement uncertainty alone.
- A group with fewer than 10 points counts at most as the mean group, times its share of 10 points (0.4 for 4 points). It has no ``s``, so its weight would otherwise be too large, and a handful of points would lead the fit.
- The groups that you weight with `group_weights` stay on top: the balance multiplies your weight, it does not replace it.

`balance = :none` fits once, with the same weight for every group. A fit with the balance runs four times (the first fit and three rounds), so it takes longer; a fit of one group has nothing to balance and runs once.

The risk of this kind of weighting is a feedback: a property that the model fits well gets more weight and is fitted better still, and a bad first guess could make a group look good or bad for no reason. Four safeguards are built in, and each one is a keyword:

| safeguard | what it does | keyword |
| --- | --- | --- |
| warm start | round 0 is the fit without the balance; the scales are estimated at parameters that are already reasonable | `balance_rounds = 3` rounds after it |
| damping | the new weight is mixed with the old one in the logarithm, so that a group does not jump from 1 to its target in one round | `balance_damping = 0.5` (`1` takes the target whole) |
| a cap on the ratio | the weights of two groups are at most `balance_ratio` apart | `:auto` is ``10^4``; `10` allows the best group to count at most ten times the worst |
| a floor on the scale | ``\sigma`` is never below 0.01 % | fixed |

The balance has a cost: it is the properties that the model fits best that dominate, and a property that the model describes badly counts less, which can hide a deficiency of the model that the plain sum would show. Compare `group_report` with and without it, and look at `balance_report`: a group whose weight falls at every round is one that the model cannot describe.

The rounds are the same code for every fit of the package: the balance is also the default of [`fit_model`](@ref), [`fit_pairs`](@ref), [`fit_departure`](@ref) and every stage of [`fit_multifluid`](@ref) (`fit_options`). [`fit_helmholtz`](@ref) takes it with `balance = :auto` and has `:none` by default. `fit_helmholtz` divides each row by the uncertainty ``u`` of its point from the start, so its balance adds only the part of the model: the weight of a property is ``u^2/(u^2+s^2)``, which is 1 where the equation is within the uncertainty of the data (see [`BalanceOptions`](@ref)).

### Following a fit: the history, the scale of the parameters and the search

The `:optimization` backend records what the solver does at each iteration, in `result.history` (a [`FitHistory`](@ref)), and [`plot_history`](@ref) draws it:

```julia
result = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), balance = :auto)
plot_history(result)
```

The figure has the loss of the training points (and of the validation points, when there are), the norm of the gradient, the step of the line search, the loss of each group, the parameters as a fraction of their final value and the weights of the groups in each round. How to read it:

| what you see | what it means | what to do |
| --- | --- | --- |
| loss flat, gradient going to zero | a converged minimum | nothing |
| loss flat, gradient **not** going to zero, step shrinking | the search is stuck (a curved valley, a quasi-Newton memory gone bad) | `stagnation`, `restarts`, `fallback` |
| validation loss rising while the training loss falls | overfitting | `keep_best = :validation`, `patience` |
| a parameter that keeps moving while the loss is flat | the data do not determine it | fix it, or give it bounds |
| the loss of one group rising while the total falls | the fit trades one property for another | `group_report`, `group_weights`, `balance = :auto` |

Three things act on the search itself, and they are keywords of the `:optimization` backend:

- `scale = :auto` (default) searches in ``\theta/s`` with ``s`` the size of each initial value. An equation of state has parameters of very different sizes (a segment number of 2, a dispersion energy of 250 K, a bond volume of ``10^{-2}``), and a quasi-Newton solver takes steps that are sensible for the large ones and ruinous for the small ones when they are not scaled. The same minimum is reached in the original parameters; the history shows the gradient of the scaled ones. For an empirical equation with tens or hundreds of coefficients the scale matters even more.
- `keep_best = :validation` returns the iterate with the smallest validation loss, and `patience = 50` stops the search after that many iterations without a new best one: the early stopping of machine learning, for a model with many parameters that can learn the noise of the training points. They need validation points (`fit_data(...; split = (0.7, 0.3, 0.0))`).
- `stagnation = (window = 25, tolerance = 1e-9)` finds a search that stopped progressing without declaring convergence: the loss fell by less than `tolerance` (relative) in the last `window` iterations. The search then **restarts** from where it is (`restarts = 2` times), which erases the memory of the steps that `LBFGS` keeps (the approximation of the inverse Hessian that a curved valley spoils), and then **changes solver** (`fallback = OptimizationOptimJL.NelderMead()`, with `bounds = false`) when the restarts do not help. This is a small polyalgorithm; the restarts and the change are marked in the figure.

```julia
result = fit_parameters(
    problem;
    optimizer = OptimizationOptimJL.LBFGS(),
    balance = :auto,
    keep_best = :validation,
    stagnation = (window = 25, tolerance = 1e-9),
    restarts = 2,
)
```

`keep_best`, `patience`, `stagnation` and `restarts` mean the same in every fit: they are the rules of the backend `:least_squares` (the departure functions, where `stagnation` is watched by default), and of [`fit_helmholtz`](@ref) (in [`SelectionOptions`](@ref)).

### Comparing families of equations

[`fit_families`](@ref) fits several equations to the *same* [`fit_data`](@ref) (the same split, weights and loss) and returns a [`FitComparison`](@ref): a table by model (parameters, root mean square deviation of the training, validation and test points, AIC and BIC, time, retcode) and by property, and the fitted models for [`plot_comparison`](@ref) (`fitted_models`). [`default_parameters`](@ref) gives the parameters of each family, and [`critical_constants`](@ref) the critical point of the substance from the literature, weighted by the uncertainties, which fixes `Tc` and `Pc` of the cubic equations and of CPA.

Clapeyron keeps the parameters of the cubics, of CPA and of their submodels (`acentricfactor`, `Vc`) in fixed `Float64` fields; the extension has twins of those models, with the same equations and parametric fields, so they carry the dual numbers of the automatic differentiation and `differentiation_hint` says `:forward`. A model with a part that has no twin says `:finite`, and `fit_families(...; derivative_free = NLopt.LN_BOBYQA())` (`using OptimizationNLopt`) fits it without derivatives. The `:clapeyron` backend cannot set `acentricfactor` and `Vc` (upstream limitation) and says so. See the [tutorial](@ref tutorial_eos_families).

## Mixtures

A `ClapeyronModel` of several components is a model of their mixture, and the composition of
each point is one of its conditions: `:z1, :z2, ...`, the mole fractions of the components in
the order of the model ([`model_args`](@ref) gives `(:pressure, :temperature, :z1, :z2)` for the
density of a binary). The model gives the homogeneous properties of the mixture (density, molar
volume, heat capacities, speed of sound, ...), the excess enthalpy, volume and heat capacity (the
mixture minus its pure components at the same pressure, temperature and phase), and the bubble
and dew points (`"Bubble pressure"`, `"Dew pressure"`, `"Bubble temperature"`,
`"Dew temperature"`).

```julia
using ThermophysicalDB, Clapeyron
m = ClapeyronModel(PR, ["carbon dioxide", "methane"])
evaluate(m, "Mass density", 5e6, 240.0, 0.4, 0.6; phase = "Liquid")
evaluate(m, "Bubble pressure", 230.0, 0.9, 0.1)
```

[`fit_data`](@ref) places each point in the model: the components of its system are found by
their InChIKey ([`component_inchikey`](@ref), or `component_keys` of `fit_data` when a name of
the model is not one the compound database knows), and its amounts are converted to mole
fractions and put in the order of the model; the points of the pure substances are in it too,
at a mole fraction of one. A point of a system with another compound is left out. ThermoML
writes a bubble or a dew point as a vapor pressure or a boiling temperature of the mixture,
with the phase in which the source gives the composition: the liquid makes it a bubble point
and the vapor a dew point ([`mixture_property`](@ref)), and the groups of the data are named
after the property of the model.

### [Tie lines of ternaries](@id tie_lines_fit)

ThermoML stores every mole fraction as a point of its own, so one measurement of two phases of a
ternary is usually three points, none of which has the whole composition of a phase.
[`tie_lines`](@ref) puts them together: one row for each measurement, with the temperature, the
pressure and the complete composition of the two phases (liquid + gas or liquid + liquid). The rows
are what the articles report, and nothing is interpolated between them. They can be filtered and
exported as a table, and `points` gives the points of the rows that are left:

```julia
names = ["water", "ethanol", "ethyl acetate"]
lines = tie_lines(db; component = names, exact = true, match = :all)
some = filter(row -> row.x1 < 0.1, lines)         # any condition on the columns
plan = fit_plan(points(some), PCSAFT, names)      # or `fit_plan(db, PCSAFT, names)` for all of them
```

A model of three or more components compares its own tie line with the measured one. At a given temperature
and pressure a ternary has many tie lines, so the one to compare is that of the flash of a feed
between the two measured phases (their equimolar mixture), which `MichelsenTPFlash` of Clapeyron solves from the
measured compositions. Each point keeps its own deviation, in the property
`"Tie line mole fraction"`; the points of one measurement share its weight and are in the same subset.

Where the model has no two phases, the fit uses an estimate, as it does for the bubble points: the
composition that would have the fugacities of the other measured phase. It is the measured one when the model
has that equilibrium. [`group_report`](@ref) counts these points in `estimated`.

[`plot_ternary`](@ref) compares the measured tie lines with the whole diagram of the models, before or
after a fit: the boundaries of the regions of two phases, some tie lines and the regions of three phases, in a
panel for each temperature and pressure. The diagram is that of `phase_diagram` of Clapeyron:

```julia
start = ClapeyronModel(PCSAFT, names)
plot_ternary(lines; model = ["start" => start, "fit" => fit.model], at = [298.15, 313.15])
```

Four things to know:

- The deviation of a fit is relative by default, so a mole fraction of 0.001 counts as much as one of 0.9, and
  the trace components can dominate the loss. In a fit of tie lines alone, `deviation = DeviationSpec(:absolute)`
  compares the mole fractions themselves. [Sorensen1979](@cite) is about the correlation of liquid-liquid
  equilibria.
- A mole fraction that the experiment fixed, and the one that is missing to 1, are not points of the archive and
  have no deviation of their own.
- A model of activity coefficients alone (`NRTL`, `UNIQUAC`) has no gas: it uses the tie lines of two liquids.
- A measurement of three phases has one row for each pair of them, the sides of its triangle in the diagram. A fit
  compares each fraction once: those of two liquids with each other, and those of the gas with the first liquid.
- Measurements without two complete phases or with repeated values are left out, and `tie_lines` shows how many. A fit also leaves out those without a reported temperature or pressure.

### [Activity coefficients](@id activity_fit)

A fit of a mixture takes the activity coefficients and the activities of its components, relative to the pure
liquid at the same temperature and pressure. A value relative to infinite dilution is left out, and a point without a
pressure takes 101.325 kPa, because the activity of a liquid hardly changes with it.

Most of the activity coefficients of the archive are at infinite dilution, so they are a property of their own,
`"Activity coefficient at infinite dilution"`, with a weight of its own:

```julia
plan = fit_plan(db, NRTL, ["ethanol", "ethylbenzene"]; puremodel = PR,
    group_weights = Dict("Activity coefficient at infinite dilution" => 0.5))
```

They also start the fit. Two coefficients at infinite dilution, one for each component, determine the two parameters of
a pair at one temperature [SchreiberEckert1971](@cite), so a pair without published parameters starts from the values
that agree best with the measured ones. The plan shows them as "measured infinite dilution". Only the training points
are used, and a published parameter or one given by the user stays as the start.

### [Two liquids, crystals and constants of Henry](@id condensed_fit)

Four more kinds of points of the archive enter a fit of a mixture:

| Property of the archive | What the model calculates |
| --- | --- |
| Liquid-liquid equilibrium temperature | the temperature at which a liquid of this composition begins to separate (`LLE_temperature` of Clapeyron) |
| Solid-liquid equilibrium temperature | the temperature at which the first crystal forms in this liquid (`sle_solubility_T` of Clapeyron) |
| Amount of a solute in a liquid with its crystal (mole fraction, mass fraction, molality, mass ratio of solute to solvent) | the solubility of the crystal at this temperature, as a mole fraction (`sle_solubility` of Clapeyron) |
| Henry's Law constant (three scales) | the fugacity of the solute at infinite dilution in the saturated solvent |

**Two liquids.** The solver of Clapeyron starts from the two liquids that its flash finds near the measured temperature. A model of activity coefficients alone gives the composition of two liquids at a temperature, and not the temperature. Its points are turned around: the measured temperature is a condition, and the value is the mole fraction of the scarcer component (the property `"Liquid mole fraction at the liquid-liquid equilibrium"`), for two components only. Near a consolute point the composition changes much faster than the temperature, so those points weigh more there. A model whose parameters give one liquid at every temperature near the measured one has no value, and the point counts as the `penalty`.

A pair without published parameters starts from the equal activities of the two liquids measured at one temperature ("measured two liquids" in the plan), as in the correlations of [Sorensen1979](@cite). Published parameters are often from vapor-liquid data. Where they leave more of the measured points without two liquids than the new start, the plan replaces them. `free` sets another one.

**Crystals.** They need a solid in the model. `solid = SolidHfus`, with the enthalpies of fusion and the melting temperatures of Clapeyron or those of `solid_userlocations`, is a submodel of the plan like any other:

```julia
plan = fit_plan(db, NRTL, ["water", "ibuprofen"]; puremodel = PR, solid = SolidHfus)
result = fit_model(plan)
CompositeModel(result.model)       # the fitted fluid and the solid, for the functions of Clapeyron
```

`ClapeyronModel(CompositeModel(names; fluid = PCSAFT, solid = SolidHfus))` is the same for a model that already exists. The fit changes the fluid and never the solid. Without a solid these points stay out, and so do the crystals of a compound of the components (a hydrate or a cocrystal) in every case. The numbers of the crystals of the archive (`Crystal 1`, `Crystal 2`) are not compared with the solid of the model.

A solvent whose crystal never forms does not need a solid. When Clapeyron has none for a component, the plan says so and goes on with the others.

**Solubilities.** They are one property, `"Solubility of a crystal (mole fraction)"`, whatever the scale of the source. The component of the measured amount is the solute, and the model gives its mole fraction in the liquid saturated with its crystal at the temperature and the pressure of the point (101.325 kPa when the source gives none). The composition of a solvent of two components comes from the source, and `table(...; mixture = true)` shows it in `solvent1..3` and `solvent_kind`. A point stays out when that composition is not known or is a volume fraction or a concentration, which need densities. The other scales of the solute (molar and mass concentrations) stay out for the same reason.

```julia
fit_model(db, NRTL, ["ethanol", "hexane", "benzoic acid"];
    puremodel = BasicIdeal, solid = SolidHfus, property = ["Mole fraction"])
```

Solubilities in a mixed solvent say little about the pair of the two solvents. Add data of that pair, or fix its parameters, when a parameter ends at a bound. The model has no solubility above the melting temperature of its solid, and such a point counts as the `penalty`.

**Constants of Henry.** ``H_x = \lim_{x \to 0} f / x = \varphi^\infty p``, with the coefficient of fugacity of the solute at infinite dilution in the liquid solvent at its saturation pressure ``p``. The other scales are ``H_x M`` (molality) and ``H_x V`` (concentration), with the molar mass and the molar volume of the solvent. They need an equation of state. The solvent of a ternary has to have its composition in mole fractions.

### [Critical points, partial pressures and mass fractions](@id other_points_fit)

These points of the archive also enter a fit, with nothing to choose:

- **Critical temperature and pressure of a mixture**, by its composition (`crit_mix` of Clapeyron, with the conditions of [HeidemannKhalil1980](@cite)). They follow the rule of the critical point of a pure fluid: a SAFT equation or the CPA leaves them out, unless `critical_point = true` or `property` names them.
- **Partial pressure** of a component over a liquid: its mole fraction in the vapor of the bubble point times the pressure.
- **Compositions in mass fractions.** They become mole fractions when the whole composition of the phase is known, since one mass fraction of a ternary is not enough. The molar masses are those of the compound database, or of the model. `tie_lines` puts these measurements together too.
- **Heat capacity at saturation pressure** of a pure liquid, along its saturation line: ``C_\sigma = C_p - T (\partial V / \partial T)_p \, \mathrm{d}p/\mathrm{d}T`` [RowlinsonSwinton1982](@cite). The crystals and the mixtures stay out.
- **Binodal curves of three components.** Their source gives the liquid that begins to separate and not the second one, so they are not tie lines. The model gives the mole fraction of the measured component on its own binodal, with the other two in the ratio of the point, as when one component is added to a mixture of the other two until it becomes cloudy. The property is `"Binodal mole fraction"`, the second liquid comes from the flash of Clapeyron, and a point without a pressure takes 101.325 kPa. A model without two liquids near the point has no value, and the point counts as the `penalty`. Where the measured component is scarce, the curve can run almost parallel to the direction of the comparison, and a small error of the model gives a large relative deviation: give the group a lower weight, or leave those points out of the view. The solutions of an [`ElectrolyteModel`](@ref) do not have them.
- **Two liquids and a vapor of a binary.** Three phases of two components have one degree of freedom, so the temperature alone gives the pressure and the three compositions, and the pressure gives the temperature. The properties are `"Three-phase pressure"`, `"Three-phase temperature"` and `"Three-phase mole fraction at temperature"` (or `at pressure`), from `VLLE_pressure` and `VLLE_temperature` of Clapeyron. A liquid is compared with the closer one of the model, because their numbers in the archive have no order. A model of activity coefficients with a gas takes the bubble point of its two liquids, and only at a given temperature.
- **Differences to the pure solvent**, of the density and the speed of sound, and **apparent molar heat capacities** ``C_\phi`` and **volumes** ``V_\phi``. The fit compares the solution: ``\rho = \Delta\rho + \rho_1``, ``C_p = x_2 C_\phi + (1 - x_2) C_{p,1}`` and ``v = x_2 V_\phi + (1 - x_2) v_1``. The value of the solvent (1) is that of the model at the start of the fit, so an error of the equation for the pure solvent does not count, and it does not change with the parameters. The solutes are the components whose amount the source gives. A difference to another reference, such as the pure components in the same proportion, stays out with a message.

A fit does not need every kind of data. It uses those that the source has: a vapor alone, a liquid alone or one property.

### [Virial equations](@id virial_fit)

A virial equation describes a gas of low or moderate density and has no liquid. Clapeyron has three:

```julia
fit_model(db, TsonopoulosVirial, ["propane"])                 # or `AbbottVirial`
fit_model(db, EoSVirial2, ["propane"]; model = PCSAFT)        # the virial coefficient of another equation
fit_model(db, EoSVirial2, ["carbon dioxide", "nitrogen"]; model = PR)
```

`TsonopoulosVirial` [Tsonopoulos1974](@cite) and `AbbottVirial` have a second virial coefficient of their own, from the critical constants and the acentric factor, which are the parameters of the fit. `EoSVirial2` fits the parameters of the other equation, and the pairs of a mixture.

The data are the measured second virial coefficients (`"2nd virial coefficient"`, which the other equations of state also take) and the properties of the gas. The liquids stay out, and so do the points above half of the critical pressure, where the series cut at its second coefficient is no longer a good description. For a point that the source calls a fluid, and not a gas, the limit is also an estimate of the dew pressure. The fit says how many points stay out, and a range in `pressure = (lowest, highest)` replaces this limit, which is a choice of the package.

### [Correlations of a pure fluid](@id correlation_fit)

The correlations of Clapeyron are models of a fit like the equations of state. Each one gives one kind of property:

| Correlation | Data | Fitted by default |
| --- | --- | --- |
| `AntoineEqSat` | vapor pressures, boiling temperatures | `A`, `B`, `C` |
| `DIPPR101Sat` | the same | `A`, `B`, `C`, `D` (`E` stays) |
| `LeeKeslerSat` | the same | `acentricfactor` |
| `RackettLiquid`, `YamadaGunnLiquid` | densities and volumes of the liquid | `Zc` |
| `COSTALD` | the same | `Vc`, `acentricfactor` |
| `DIPPR105Liquid` | the same | `A`, `B`, `D` (`C`, the critical temperature, stays) |
| `SolidHfus` | normal melting temperatures, enthalpies of fusion | `Tm`, `Hfus` |

```julia
antoine = fit_model(db, AntoineEqSat, ["toluene"])
whole = fit_model(db, CompositeModel, ["toluene"]; saturation = DIPPR101Sat, liquid = RackettLiquid)
saturation_pressure(whole.model.model, 350.0)      # the `CompositeModel`, for the functions of Clapeyron
```

A `CompositeModel` is fitted in one call. Its parameters carry the name of their part (`saturation_A`, `liquid_Zc`, `solid_Tm`), no equation joins the parts, and its gas is `BasicIdeal` unless `gas` gives another.

- The coefficients start at those of Clapeyron. For a substance without coefficients there, `AntoineEqSat`, `DIPPR101Sat`, `DIPPR105Liquid` and `SolidHfus` start from the data ("linear regression of the data" in the plan). The critical constants still have to be known.
- Clapeyron gives no value outside the range of temperature of an Antoine or DIPPR 101 equation. After a fit, that range is the one of the data.
- The volumes do not depend on the pressure, so points above 1 MPa stay out, with a message that counts them. `pressure = (0, Inf)` keeps them, and any other range is respected.
- Points at the critical temperature or above it stay out, and so do the enthalpies of a transition between two crystals.

The solid of one component goes into a mixture, for its solubilities (see [Two liquids, crystals and constants of Henry](@ref condensed_fit)):

```julia
solid = fit_model(db, SolidHfus, ["benzoic acid"]).model.model
fit_model(db, NRTL, ["water", "benzoic acid"]; puremodel = BasicIdeal, solid)
```

### [Electrolyte solutions](@id electrolyte_fit)

The components of an [`ElectrolyteModel`](@ref) are the solvents and the salts, as in the data, and the equation of Clapeyron has the ions:

```julia
fit_model(db, ePCSAFT, ["water", "sodium chloride"])
fit_model(db, ePCSAFT, ["water"], ["sodium", "potassium", "chloride"])      # every salt of those ions with data
```

Besides the densities, the activity and osmotic coefficients and the vapor pressures, a fit uses:

- **Heat capacities and speeds of sound.** The ideal gas term is `ReidIdeal`, with the coefficients of Clapeyron for the solvents. An ion has the heat capacity of an atom (5R/2) or of a rigid molecule (4R). `idealmodel` or `ideal_userlocations` gives another term. The parameters of the ions change these properties little: the deviation is mostly that of the equation for the pure solvent.
- **Vapor pressures of several solvents.** Clapeyron solves the bubble point with the ions in the liquid only. The pair of two solvents (`k_water_ethanol`) is in the catalogue and stays at its value, unless `free` or `edit_plan` frees it.
- **Boiling temperatures, and the composition of the vapor over two solvents.** A solution of a salt in two solvents often has pairs of an ion and a solvent without published values, which start at zero. The equation may then have no bubble point for some measurements, and they count as the `penalty`. Free the pairs of the second solvent: `free = (:k_water_methanol, :k_methanol_sodium, :k_methanol_chloride)`.
- **Solubilities of the salts**, with `solid = SolidKs`:

```julia
fit_model(db, ePCSAFT, ["water", "potassium chloride"]; solid = SolidKs)
```

The crystal of a salt has two parameters, `Gform_potassium_chloride` and `Hform_potassium_chloride`: its Gibbs energy and its enthalpy against the ions at infinite dilution in water, at 298.15 K. Clapeyron has them for sodium chloride and calcium carbonate. For the other salts they start from the measured solubilities, and they are fitted together with the pairs of the ions.

- `solid_userlocations = (; Gform, Hform, Tref)` gives the values, one for each salt.
- `hydrates = ("calcium chloride" => 6,)` is for a salt that crystallizes with water. The data do not always say which crystal was in equilibrium, and one salt can have several in different ranges of temperature: `temperature = (lowest, highest)` keeps the range of one of them.
- The archive can have a source of another regime. For sodium chloride, the sources up to 373 K agree within about 1 %, and one gives solubilities thirty times lower near 580 K. `temperature = (270, 380)` keeps the first ones.
- `CompositeModel(result.model)` is the fitted equation with its crystals, for `sle_solubility` and the other functions of Clapeyron.
- **Two salts in water** are compared by the condition of equilibrium itself, with the property `"Saturation ratio of a crystal"`: ``S = (\mathrm{IAP}/K_s)^{1/\nu}``, where IAP is the product of the activities of the ions of the crystal (and of the water of a hydrate) at the measured composition, ``K_s`` its solubility product and ``\nu`` the number of its ions. A saturated solution has ``S = 1``, whatever the number of salts, so this is the measured value of every point, and the root keeps the deviation in the scale of a mean activity. The crystal is the one that the source states, which may not be that of the salt whose amount was measured (`crystals` in `table(...; mixture = true)`). A point stays out when its crystal is a compound of several components or is not known, or when an amount is a concentration, which needs the density.
- The temperatures at which a solution starts to freeze stay out.

### [A deviation for each property](@id property_deviations)

Two choices say what a fit minimizes: the `deviation` is how the difference between a measured and a calculated value is
taken, and the `loss` how much it counts ([`HuberLoss`](@ref) or [`SquaredLoss`](@ref)). Any loss goes with any
deviation. The default is `HuberLoss(5.0)` with the logarithm `ln(exp / calc)`, in percent. The logarithm weighs half and twice the
value alike and is the same as the relative deviation when both are small, and above 5 %, the uncertainty that many apparatus can have, the loss grows linearly, so a few points
that the model cannot reach do not take over the fit. For data of reference a smaller one keeps the outliers further away: `loss = HuberLoss(1.0)`. A dictionary changes the deviation of the
properties that it names, and a [`DeviationSpec`](@ref) alone is that of all of them:

```julia
fit_model(db, NRTL, names; puremodel = PR,
    deviation = Dict("Bubble pressure" => :relative, "Excess molar heat capacity" => :absolute),
    loss = HuberLoss(0.5))
```

`loss = SquaredLoss(), deviation = DeviationSpec(:relative), balance = :none` is plain least squares of the relative deviations.

A property that can change sign, such as an excess enthalpy or a virial coefficient, crosses zero, where the relative
deviation has no bound and the logarithm does not exist. It takes `:asinh` instead:

```math
\delta = \operatorname{asinh}\frac{y}{2s} - \operatorname{asinh}\frac{\hat y}{2s}
```

where ``y`` is the measured value, ``\hat y`` the calculated one and ``s`` a scale. It is the logarithm for values much larger than ``s`` and the difference over
``2s`` for much smaller ones, so a point next to zero no longer decides the fit, and a model with the wrong sign has a
finite deviation. The scale is 10 % of the median of the absolute values of each group. Another one, in the SI unit of
the property, is `deviation = Dict("Excess molar enthalpy (molar enthalpy of mixing)" => DeviationSpec(:asinh; scale = 20.0))`. The transformation comes from [Burbidge, Magee and Robb (1988)](https://doi.org/10.1080/01621459.1988.10478575).

- `:absolute` is in the SI unit of the property and not in percent, so give the group a weight in `group_weights`.
- With a deviation that is not `:absolute`, the `delta` of `HuberLoss` is in percent for every property.
- [`fit_report`](@ref) names the deviation of each property. A group with an `:absolute` deviation next to others in percent
  stays out of the pooled RMS, AIC and BIC.

A fit of a mixture changes the parameters of the pairs of components, named after their
positions in the model: `k12` is the `k` of the first and the second component, `l12` its `l`,
and [`pair_parameter`](@ref) gives the name from the names of the components.
[`default_parameters`](@ref) gives the `k` of every pair (`pairs = (:k, :l)` adds `l`), starting
at the value that the parameters of the model imply (those of the database of Clapeyron). [`fit_plan`](@ref)
also frees the others that the data determine (see [The free parameters of a mixture](@ref)).

```julia
data = fit_data(points(db; component = ["carbon dioxide", "methane"], match = :all), m)
defaults = default_parameters(m)          # (parameters = (k12 = (0.0, -0.9, 0.9),), fixed = ())
problem = FitProblem(data, m, defaults.parameters)
using OptimizationNLopt
result = fit_parameters(problem; optimizer = NLopt.LN_BOBYQA())
```

How a parameter enters the equation depends on the family:

| equation | `k` | `l` |
| :-- | :-- | :-- |
| cubic with the van der Waals one-fluid rule (PR, SRK, ...) | `set_k!` of Clapeyron: a_ij = (1 - k) sqrt(a_i a_j) | `set_l!`: b_ij = (1 - l) (b_i + b_j) / 2 |
| PC-SAFT and its variants | `set_k!`: epsilon_ij = (1 - k) sqrt(epsilon_i epsilon_j) | `set_l!`: sigma_ij = (1 - l) (sigma_i + sigma_j) / 2 |
| SAFT-VR Mie, CPA and others without `set_k!` | (1 - k) times the cross energy (`epsilon`, or `a`) of the combining rule of the equation | (1 - l) times the cross size (`sigma`, or `b`) |

A multifluid model (`GERG2008`, `EOS_CG`, `EOS_LNG` of Clapeyron) has no `k`: its mixture is
the reducing functions of the temperature and the density, each with a `beta` and a `gamma` per
pair, and a departure function for some pairs, weighted by `F`:

```math
T_r(x) = \sum_i \sum_j x_i x_j \, \beta_{T,ij} \gamma_{T,ij} \frac{x_i + x_j}{\beta_{T,ij}^2 x_i + x_j} \sqrt{T_{c,i} T_{c,j}}, \qquad
\alpha^r = \sum_i x_i \alpha^r_{0i}(\delta, \tau) + \sum_i \sum_{j > i} x_i x_j F_{ij} \alpha^r_{ij}(\delta, \tau),
```

and ``v_r`` the same with ``\beta_v``, ``\gamma_v`` and ``(v_{c,i}^{1/3} + v_{c,j}^{1/3})^3/8``.
The names are `beta_T12`, `gamma_T12`, `beta_v12`, `gamma_v12` and `F12`, and
[`default_parameters`](@ref) gives the first four at the published values. `beta` is not
symmetric (``\beta_{ji} = 1/\beta_{ij}``): Clapeyron keeps both entries and its reducing
functions read only one of them, so the fit writes both. `F12` is the factor inside the
departure function of the pair, and only a pair that has one can fit it. What the data can tell
sets how many to fit: bubble and dew points alone determine `beta_T` and `gamma_T` (for propane +
carbon dioxide of GERG-2008, a fit of the two from one to the 171 bubble points of the archive
gives 0.973 and 0.918, against the published 0.967 and 0.909), while `beta_v` and `gamma_v` need
densities.

### A new fluid in a multifluid model

A [`MultifluidSpec`](@ref) describes a multifluid model as this package keeps it: a published
model (`base = :EOS_CG`, `:GERG2008`, `:EOS_LNG` or `:none`), the equations of the pure fluids that
it adds or replaces ([`MultifluidPure`](@ref), in the JSON format of CoolProp) and the reducing
functions of the pairs that it sets ([`MultifluidPair`](@ref)), each with its origin. A pair that
neither the base nor the description has gets ``\beta = \gamma = 1`` (origin `:default`), written
explicitly: the `estimate_mixing = :lb` of Clapeyron 0.6.29 sets ``\gamma_T`` where ``\gamma_v``
is missing and leaves ``\gamma_v`` without a value. The description is the state of the model:
`ClapeyronModel(spec)` writes the files that Clapeyron reads from it each time, so a model that is
fitted, saved and rebuilt does not depend on the format of those files, and
[`multifluid_pairs`](@ref) lists every pair with its values and where they come from.

```julia
using Clapeyron, CoolProp    # CoolProp gives the reference equation of propane
json = Clapeyron.coolprop_json_string("propane")[2]
propane = MultifluidPure("propane", json; source = "Lemmon et al. (2009), from CoolProp")
spec = MultifluidSpec(["propane", "carbon dioxide"]; base = :EOS_CG, pures = [propane])
m = ClapeyronModel(spec)            # propane + carbon dioxide at beta = gamma = 1
problem = FitProblem(fit_data(v, m), m, default_parameters(m; pairs = (:beta_T, :gamma_T)).parameters;
                     loss = HuberLoss(1.0), penalty = 10.0)
result = fit_pairs(problem; optimizer = NLopt.LN_BOBYQA())
spec = with_fitted_pairs(spec, result)   # the pair is now :fitted, with a note on its data
```

A pair given in the description replaces the one of the base. Clapeyron fills the other order of
an asymmetric parameter only when it is missing, and its reducing functions read the entry below
the diagonal, so the pair is written in both orders (``\beta`` and ``1/\beta``).

A fluid that has no equation gets one from the data: [`helmholtz_template`](@ref) (its critical point,
molar mass, acentric factor, ideal gas and the terms of a published structure) is the start of
[`fit_helmholtz`](@ref), and `MultifluidPure(name, result.fit)` the component. The ancillary equations
of the saturation line are those of the fitted equation. [`save_multifluid`](@ref) and
[`load_multifluid`](@ref) keep a description in a JSON file. The end of the tutorial [Adding a fluid
to a multifluid model](@ref tutorial_multifluid_fit) goes through it.

### Departure functions and a model fitted from the data

A pair can also have a departure function ([`MultifluidDeparture`](@ref)), the part of the residual
Helmholtz energy that the reducing functions do not give: ``x_i x_j F \sum_k n_k \delta^{d_k} \tau^{t_k}``.
A departure function given in the description replaces the one of the base model. The one with the
exponents of the generalized departure function of GERG-2008 (`:gerg2008_generalized`, ten terms)
is fitted to the data by [`fit_departure`](@ref), after the reducing functions. The energy is linear
in the coefficients, so the fit is a Levenberg-Marquardt search with the exact Jacobian: the
derivative of each property at the solved state, by the implicit function theorem (the volume at the
measured pressure, and the bubble and dew points, the compositions of two phases, the tie lines and the
states of three phases from the equal chemical potentials and pressures of the phases), with no finite differences and no new solve for each coefficient. It is the backend
`:least_squares` of [`fit_parameters`](@ref) on the problem of [`departure_problem`](@ref), so it takes the
options of the other fits (`balance = :auto`, `keep_best`, `patience`, `stagnation`, `restarts`), and
`group_report`, `balance_report` and `plot_history` take its result. For propane +
methane of EOS-CG-2021 with propane added (the pair of the tutorial, after its reducing functions
are fitted), the fit of the ten coefficients to 351 training points takes 20 s and lowers the loss
from 3.44 to 0.156; the mean deviation of the dew points goes from 4.5 % to 0.28 %.

The compositions of the phases enter when the data have them. [`fit_multifluid`](@ref) takes the vapor pressures and
the densities by default, and `properties = ["Vapor or sublimation pressure", "Mass density", "Mole fraction"]` adds
the compositions.

[`fit_multifluid`](@ref) builds a whole model from the data of a database: each pair with enough
points is fitted alone (its reducing functions if the base model has none for it, or with
`reducing = optimizer`, then its departure function), the pairs without data get an estimate from their pure fluids
([`with_estimated_pairs`](@ref): the reducing temperature and volume linear in the composition), and
the departure functions are fitted again together to the data of the binaries and of the mixtures
of three or more of the components.

```julia
spec = MultifluidSpec(["methane", "carbon dioxide", "nitrogen"]; base = :GERG2008)
fit = fit_multifluid(
    db, spec;
    split = (0.5, 0.25, 0.25),
    data_options = (; weights = :uncertainty),                  # of fit_data
    fit_options = (; balance = :auto, keep_best = :validation), # of every stage of the fit
)
fit.pairs, fit.joint.losses     # the stages of each pair, and the joint fit
m = ClapeyronModel(fit.spec)
```

For methane, carbon dioxide and nitrogen (952 training points in the joint fit, all of the three
binaries), the departure functions fitted this way replace those of GERG-2008 and take the loss of
the test points from 10.2 to 9.1 (Huber loss, ``\delta = 1\,\%``), in 7 minutes: GERG-2008 already
describes these mixtures well, and the gain is in the densities of the liquid and of the fluid, not
in the dew points. The ternary points of the archive for this system are equilibria with solid
carbon dioxide, which the fit leaves out. For methane, ethane and propane, with 436 points of the
ternary, the loss of the test points goes from 6.6 to 2.5. There methane + ethane has only bubble
points, so its fit alone misses the densities of the ternary near the critical point by 5 to 7 %:
a departure function is an extrapolation where its data does not reach, and the validation loss
(20.1, against 10.2 of GERG-2008, with one bubble point of 2 kPa at 93 K) has to be looked at too.

!!! note "Frost points"
    The archive gives the pressure at which a gas mixture is in equilibrium with a solid (the frost
    point of carbon dioxide) as a vapor pressure, like a dew point. `fit_data` leaves out of the
    bubble and dew points every system with a solid phase; the phases that coexist in the system of
    each point are in the column `phases` of `table(...; mixture = true)`.

### Fitting the pairs of a new fluid

The tutorial [Adding a fluid to a multifluid model](@ref tutorial_multifluid_fit) goes through the
whole path with propane in EOS-CG-2021: four pairs fitted to the phase equilibria and densities of
the archive, and compared with GERG-2008.

A fit of the pairs of a new component (propane added to EOS-CG-2021, a pair without published
parameters) has no good start, and from a poor one it is slow and can end in a wrong minimum: at
parameters far from the right ones most bubble points of the data have no solution, each solved
point that fails runs every method before giving up (seconds per evaluation of the loss), and a
loss where a failed point costs `penalty` can prefer losing the points to fitting them (for propane and
carbon dioxide from β = γ = 1, 157 of 171 points without a bubble point and a loss lower than
at the published values). [`fit_pairs`](@ref) fits in two stages: a search in which the bubble and
dew points come from the fugacities at the measured state ([`with_vle`](@ref) `:measured`, a few
milliseconds for all the points, where a point without a value is a phase that does not exist and
counts as at least 100 %), started from the best of a grid of the bounds, and a short polish with
the points solved.

```julia
using OptimizationNLopt
problem = FitProblem(data, m, default_parameters(m; pairs = (:beta_T, :gamma_T)).parameters;
                     loss = HuberLoss(1.0), penalty = 10.0)
result = fit_pairs(problem; optimizer = NLopt.LN_BOBYQA())
```

For propane + carbon dioxide (GERG-2008 with its four parameters set to one, and EOS-CG-2021 with
the reference equation of propane), `fit_pairs` gives β_T = 0.973 and γ_T = 0.918 in 2 s to 3 s,
where `fit_parameters` from the same start took 15 minutes for 60 evaluations and ended at
γ_T = 0.548. With the estimates of the points outside the phase envelope (below), the same
`fit_parameters` now ends at the minimum of `fit_pairs` too, in about 3 minutes.

Another name is a pair parameter of the equation or of one of its submodels, set to its value:
`lambda_r12` for SAFT-VR Mie, or the parameters of the activity model of a mixing rule of the
excess Gibbs energy; `a12` and `a21` are then two parameters, one for each order, of an
asymmetric parameter. The `l` is set before the `k`, since the combining rule of the energy of
SAFT-VR Mie uses the cross size. Clapeyron 0.6.29 does not read a `k` for SAFT-VR Mie, so its
`k` here is the usual (1 - k) factor of that rule.

The parameters of the pure components are those of the model: fit each pure substance first.
A fit of pairs of a model that carries dual numbers (PC-SAFT, SAFT-VR Mie, the cubics and their
activity models, CPA, the reducing functions and the departure factors of a multifluid model) has
derivatives: the bubble and dew points of Clapeyron give them by the implicit function theorem,
and the default chain uses Gauss-Newton by automatic differentiation, whose steps follow the curvature of
the residuals ([`LevenbergMarquardtStage`](@ref)), and a tensor method, whose steps of higher order come
from the Jacobians of the last iterations ([`TensorGaussNewtonStage`](@ref)), when a solver without derivatives does not
confirm its result.
Clapeyron 0.6.31 fixes the parameters of the cubics, of the activity models and of CPA to
`Float64`; the extension swaps those parts, in a model of dual numbers, for twins with the same
equations and parametric fields (and the mixing rule and departure of a multifluid model for
generic types), a bridge until Clapeyron has parametric types for them. A model with a part that
has neither (`differentiation_hint` is `:finite`) has no derivatives: the package computes no
finite differences, and the default chain goes without derivatives (a Gauss-Newton on
interpolated residuals, BOBYQA of NLopt, then NOMAD and CMA-ES as fallbacks). A solver that asks
for a gradient throws an `ArgumentError` for it. In a fit the
solver of a bubble or a dew point starts from the measured value of the point
([`evaluate_near!`](@ref)), which finds points that the initial guess of Clapeyron misses; the
value is still the root of the model. Then the default method of Clapeyron from its own start is
tried, and its fugacity method.

The densities of a mixture start from the measured value too, so a point keeps the root of the measured
phase. For a pure fluid this is done where the source gives the phase as `Fluid` and the temperature is
below the critical one: next to the vapor pressure the stable root jumps from the liquid to the gas when the parameters
change a little, which is a step in the loss that a solver with derivatives cannot cross. The critical
temperature is the measured one, in the points or in the database, or else the one that the model has as a
parameter. When neither is known, every density starts from its measured value.

A point that none of them finds is, almost always, a point outside the phase envelope of the model
at those parameters: no start finds a root that does not exist, and a continuation from a solved
neighbour of the same series loses the branch at its first step (propane + oxygen at
β = γ = 1, where whole isotherms of bubble points have no solution). The loss of a fit then takes
the estimate of the measured state, the pressure (or temperature) that the fugacities of the
measured phase give ([`with_vle`](@ref) `:measured`, keeping its last finite step when the next one
finds no root of the other phase). The estimate is finite, and it moves toward the measurement as
the parameters bring the envelope to the point, so the loss changes smoothly where a constant
penalty would have steps. [`group_report`](@ref) counts those points in `estimated` and leaves them
out of its statistics, and [`fit_residuals`](@ref) gives `NaN` for them: the deviations that are
reported are always those of solved points. A point without an estimate either (the two phases of
the measured state with the same volume) counts as the `penalty` of the [`FitProblem`](@ref): lower
it (`penalty = 10.0`) so that such points do not decide the fit.
The `:clapeyron` backend does not fit pairs. The tutorial
[Fitting the interaction parameter of a binary mixture](@ref tutorial_mixture_fit) fits the `k12`
of methane + ethane.

## A fit as a ThermoML equation

A source may give, besides its points, the equation it fitted to them (ThermoML `Equation`); [`equations`](@ref) reads those of a selection, with their parameters, constants, the properties and variables they take and the covariance of the parameters. A fit of your own is kept the same way: [`equation_spec`](@ref) turns a [`FitResult`](@ref) or a [`HelmholtzFit`](@ref) into an [`EquationSpec`](@ref) (the coefficients of a Helmholtz equation are its parameters, with their covariance, and the exponents of each term its constants), and [`add_equation!`](@ref) adds it to an experiment of a dataset of your own, so that the ThermoML export writes it after the points.

```julia
spec = equation_spec(fit; constants = [(; symbol = "Tc", value = 304.1282)])
add_equation!(ds, experiment, spec)
```
