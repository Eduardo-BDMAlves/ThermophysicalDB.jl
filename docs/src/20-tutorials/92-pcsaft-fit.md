```@meta
CurrentModule = ThermophysicalDB
```

# [Fitting an equation of state to measurements](@id tutorial_pcsaft_fit)

The parameters of an equation of state (EoS) come from fits to a few properties of a few articles, and nothing guarantees that they are the best ones for the property, the temperature range and the articles that matter to *your* application. This page re-fits the three parameters of PC-SAFT [Gross2001](@cite) of liquid toluene to the density together with the speed of sound of the archive, and compares the result with the literature parameters that [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) [Walker2022](@cite) ships. The same steps are what a fit in your own code does: the equation is a [`ClapeyronModel`](@ref), the parameters are declared once, and the data come from a selection of the archive.

```@setup pcsaft
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics
```

!!! note "The fits are shown, not run"
    Compiling Clapeyron, the solvers and the differentiation takes longer than everything else on this page. The cell that fits (the plain code block) is not executed when the documentation is built: its results (the parameters, the losses and the values of each model at the points of the figures) are kept in a cache file and refreshed when the code of the page, the experimental points or the version of Clapeyron, Optimization, OptimizationOptimJL or ForwardDiff change. Everything else runs on every build. To run the fit yourself, copy the cell into a session where those packages are loaded.

## Why two properties

The density of a liquid is almost insensitive to some combinations of the parameters of an EoS: different ``(m, \sigma, \varepsilon)`` give the same density along an isobar, and the fit then lands where the optimizer happened to stop. The speed of sound ``w^2 = (\partial p/\partial \rho)_s`` depends on the derivative of the pressure with respect to the density, which is a different combination of the same parameters, so a fit to both properties determines them. The loss of a [`FitProblem`](@ref) with several properties is the sum of the loss of each (the mean of each one by default, so that the property with more points does not drown the other).

## The data

The selection is the liquid of pure toluene between 283 K and 373 K up to 60 MPa, with the two properties. `fit_data` takes the conditions of the points from the model; a model that only says which properties it gives (and takes nothing from the equation) is enough to build the data, and the equation of state enters in the next section.

```@example pcsaft
db = database(progress = false)

v = points(
    db;
    component = "toluene",
    exact = true,
    pure = true,
    property = ["Mass density", "Speed of sound"],
    phase = "Liquid",
    temperature = (283u"K", 373u"K"),
    pressure = (0.05u"MPa", 60u"MPa"),
)

# the experimental points as plain numbers: they fingerprint the cache of the fit below
t_rho = table(points(v; property = "Mass density"); quantities = Unitful)
t_w = table(points(v; property = "Speed of sound"); quantities = Unitful)
T_rho = ustrip.(u"K", t_rho.temperature)
p_rho = ustrip.(u"MPa", t_rho.pressure)
rho_data = ustrip.(u"kg/m^3", t_rho.value)
T_w = ustrip.(u"K", t_w.temperature)
p_w = ustrip.(u"MPa", t_w.pressure)
w_data = ustrip.(u"m/s", t_w.value)
(density = length(rho_data), speed_of_sound = length(w_data), references = length(unique([t_rho.doi; t_w.doi])))
```

The points are split at random into training, validation and test inside each article (`split_by = :stratified`). The cost of a fit is proportional to the number of training points, because every one of them is an evaluation of the EoS (and of its derivatives, when the solver asks for them); here the training takes 20 %, and the other 80 % is left to judge the fit with points that it has not seen.

```@example pcsaft
stub = FunctionModel(
    "Mass density" => ((P, T) -> 0.0),
    "Speed of sound" => ((P, T) -> 0.0),
)
data = fit_data(
    v,
    stub;
    property = ["Mass density", "Speed of sound"],
    split = (0.2, 0.4, 0.4),
    split_by = :stratified,
    seed = 1,
)
data
```

## The data of the figures

A comparison figure draws the values of one property at some conditions and, below, the deviation of the model. The model values are calculated by the cell of the next section, because they need Clapeyron, and handed to the figure as `calc`. The data of the figures are made first, so that the cell can use them: the isobar of 0.1 MPa, where most of the measurements are.

```@example pcsaft
atmospheric = (0.05u"MPa", 0.15u"MPa")
d_rho = plotdata(v; property = "Mass density", pressure = atmospheric, pressure_unit = "MPa")
d_w = plotdata(v; property = "Speed of sound", pressure = atmospheric, pressure_unit = "MPa")
(density = length(d_rho), speed_of_sound = length(d_w))
```

## Declaring the parameters and fitting

The three parameters of PC-SAFT for a molecule without association are the number of segments ``m`` (`segment`), the diameter of a segment ``\sigma`` (`sigma`, in angstrom: the package converts it to the metre that Clapeyron stores) and the depth of the potential ``\varepsilon/k_B`` (`epsilon`, in kelvin). Each one is a tuple `(initial, lower, upper)`; the literature value is the natural starting point, with bounds of 30 % (10 % for the diameter, which a fit moves little).

The problem is the same for both backends of [`fit_parameters`](@ref), and so is its result:

- `backend = :optimization` (default) runs a solver of Optimization.jl with automatic differentiation through Clapeyron: the gradient of the loss with respect to the three parameters is exact and costs a few evaluations.
- `backend = :clapeyron` runs the estimation of Clapeyron (`EstimationData`, `EstimationProblem`) with a solver that you give as a function `(f, x0, lower, upper) -> parameters`, with no Optimization.jl in the session. It minimizes the very same loss, so the two results are comparable; the solver here is the box-constrained L-BFGS of Optim with its default finite differences.

```julia
using Clapeyron, Optimization, OptimizationOptimJL, ForwardDiff
const Optim = OptimizationOptimJL.Optim

literature = ClapeyronModel(PCSAFT, ["toluene"])
pc = literature.model.params
m0, sigma0, eps0 = pc.segment[1], pc.sigma[1] / 1.0e-10, pc.epsilon[1]

problem = FitProblem(
    data,
    literature,
    (
        segment = (m0, 0.7 * m0, 1.3 * m0),
        sigma = (sigma0, 0.9 * sigma0, 1.1 * sigma0),
        epsilon = (eps0, 0.7 * eps0, 1.3 * eps0),
    );
    loss = HuberLoss(1.0),
)

# 1. Optimization.jl: L-BFGS, with the derivatives of the loss by forward-mode differentiation
by_ad = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 100)

# 2. the estimation of Clapeyron, with a solver of your own
solver(f, x0, lower, upper) = Optim.minimizer(
    Optim.optimize(f, lower, upper, x0, Optim.Fminbox(Optim.LBFGS()), Optim.Options(iterations = 100)),
)
by_estimation = fit_parameters(problem; backend = :clapeyron, solver)

# what the page needs from the fits: the parameters, the losses and the models at the figures
fits = (ad = by_ad.θ, estimation = by_estimation.θ)
literature_parameters = [m0, sigma0, eps0]
losses = (
    literature = subset_losses(problem, free_initial(problem.space)),
    ad = by_ad.losses,
    estimation = by_estimation.losses,
)
fitted = build_model(by_ad)
values_of(d, model) = ThermophysicalDB.model_values(d, model)
calc = (
    density = (literature = values_of(d_rho, literature), fitted = values_of(d_rho, fitted)),
    sound = (literature = values_of(d_w, literature), fitted = values_of(d_w, fitted)),
)
```

```@setup pcsaft
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/92-pcsaft-fit.md";
    key = "pcsaft-toluene", block = 1, needle = "by_estimation = fit_parameters",
    packages = (Main.DocsEosCache.FIT_PACKAGES..., "Clapeyron"),
    inputs = (:T_rho, :p_rho, :rho_data, :T_w, :p_w, :w_data),
    results = (fits = 1, literature_parameters = 1, losses = 1, calc = 1),
)
```

The two backends are two ways of minimizing the same function, so they should end at the same parameters; a difference is a flat valley of the loss (see the identifiability below), not a bug of either:

```@example pcsaft
[
    (; parameter, literature = literature_parameters[i], optimization = fits.ad[i], estimation = fits.estimation[i])
    for (i, parameter) in enumerate((:segment, :sigma, :epsilon))
]
```

The mean loss of each subset (Huber, in percent of deviation), for the literature parameters and for the two fits. The training loss of a fit can only go down; the validation and the test say whether the new parameters hold for points that the fit did not see.

```@example pcsaft
[
    (; subset, literature = losses.literature[subset], optimization = losses.ad[subset], estimation = losses.estimation[subset])
    for subset in (:train, :validation, :test)
]
```

## Against the experimental data

The figure of the package that puts the values and the deviations together is [`plot_comparison`](@ref): the points with the model and, below, the deviation of the model from each point (relative by default). First the density at 0.1 MPa with the literature parameters, then with the fitted ones; the deviation panels have the same scale, so the change is read at a glance.

```@example pcsaft
rho_literature = plotdata(v; property = "Mass density", pressure = atmospheric, pressure_unit = "MPa", calc = calc.density.literature)
plot_comparison(rho_literature; marker_by = :year_group)
```

```@example pcsaft
rho_fitted = plotdata(v; property = "Mass density", pressure = atmospheric, pressure_unit = "MPa", calc = calc.density.fitted)
plot_comparison(rho_fitted; marker_by = :year_group)
```

The speed of sound, the property that the literature parameters were not fitted to:

```@example pcsaft
w_literature = plotdata(v; property = "Speed of sound", pressure = atmospheric, pressure_unit = "MPa", calc = calc.sound.literature)
plot_comparison(w_literature; marker_by = :year_group)
```

```@example pcsaft
w_fitted = plotdata(v; property = "Speed of sound", pressure = atmospheric, pressure_unit = "MPa", calc = calc.sound.fitted)
plot_comparison(w_fitted; marker_by = :year_group)
```

A PC-SAFT with three parameters cannot reproduce both properties at all conditions: the fit finds the compromise that the loss defines, and what it gives to the speed of sound it takes from the density. Weights per property (`group_weights = Dict("Speed of sound" => 2.0)` in [`fit_data`](@ref)), another loss, fixing a parameter or a larger model (association, more parameters) move the compromise, and the figures above show what each choice costs.

## What the parameters say

The deviations of several articles that are all on one side are a systematic error of those articles (calibration, temperature scale, purity of the sample), not a lack of parameters; no parameter of an EoS removes an offset of one article. That is why the split is by article in [`fit_data`](@ref) (`split_by = :reference` leaves whole articles out for the validation, which is the honest test of a new set of parameters) and why the figures colour the points by group of years.

The parameters of an EoS are also correlated: a larger diameter with a smaller depth of the potential can give almost the same liquid. A fit that moves one parameter a lot and the loss very little is on such a valley. Fix the parameters that the data cannot determine (`fixed = :sigma` in [`FitProblem`](@ref)), or add a property that separates them, as the speed of sound does here.

## In your own code

The steps above are a function of a component, a selection and a loss. This one returns the fitted model and the numbers that you may want to save; it works for any pure component and any equation of Clapeyron whose parameters you name (`SAFTVRMie`: `segment`, `sigma`, `epsilon`, `lambda_a`, `lambda_r`; `PR`, `SRK`: the critical constants and the acentric factor).

```julia
function refit_eos(db, component, constructor, parameters; properties, window, backend = :optimization, kwargs...)
    model = ClapeyronModel(constructor, [component])
    selection = points(db; component, exact = true, pure = true, property = properties, window...)
    data = fit_data(selection, model; property = properties)
    problem = FitProblem(data, model, parameters; loss = HuberLoss(1.0))
    result = fit_parameters(problem; backend, kwargs...)
    return build_model(result), result
end

model, result = refit_eos(
    db, "toluene", PCSAFT,
    (segment = (m0, 1.0, 5.0), sigma = (sigma0, 2.0, 5.0), epsilon = (eps0, 100.0, 500.0));
    properties = ["Mass density", "Speed of sound"],
    window = (phase = "Liquid", temperature = (283u"K", 373u"K")),
    optimizer = OptimizationOptimJL.LBFGS(),
)
result.parameters       # a NamedTuple: save it, and the fit is reproduced by FitProblem(...; initial)
```

The model that comes back is a [`ClapeyronModel`](@ref), the same type that predicts: it goes to `plot_comparison`, `plot_parity`, `fit_residuals` or to the next fit, for a property that the fit did not use (a heat capacity, say), as a check that the parameters hold beyond the properties that determined them. [`registered_properties`](@ref)`(:clapeyron)` lists what it gives.

The parameters can also be declared with the dictionaries of Clapeyron (`Dict(:param => :segment, :guess => 2.8, :lower => 1.0, :upper => 5.0)`, with `:factor` for the unit), which is what you already have if your fit comes from Clapeyron's own estimation.
