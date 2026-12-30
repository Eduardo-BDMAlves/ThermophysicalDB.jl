```@meta
CurrentModule = ThermophysicalDB
```

# [Fitting an equation of state to measurements](@id tutorial_pcsaft_fit)

The parameters of an equation of state (EoS) come from fits to a few properties of a few articles, and nothing guarantees that they are the best ones for the property, the temperature range and the articles that matter to *your* application. This page re-fits the three parameters of PC-SAFT [Gross2001](@cite) of liquid toluene to the density together with the speed of sound of the archive, and compares the result with the literature parameters that [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) [Walker2022](@cite) ships.
The same steps are what a fit in your own code does: the equation is a [`ClapeyronModel`](@ref), the parameters are declared once, and the data come from a selection of the archive.
A fit that only minimizes a number can end somewhere that looks worse than where it started, so the page also shows how to *look* at a fit (the deviations of each property, the parameters at a bound) and four ways to make it more robust: leaving the outliers out, weighting the points by their uncertainty, weighting the properties and letting the fit balance the properties by itself (`balance = :auto`). A section on [how the fit works](#how-the-fit-works) follows the data, with the flowchart of what happens at each step of the search, and another on [the automatic balance](#balancing-the-properties-automatically) with the flowchart of the whole procedure and the history of a fit.

```@setup pcsaft
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics
```

!!! note "The fits are shown, not run"
    Compiling Clapeyron, the solvers and the differentiation takes longer than everything else on this page. The cell that fits (the plain code block) is not executed when the documentation is built: its results (the parameters, the losses and the values of each model at the points of the figures) are kept in a cache file and refreshed when the code of the page, the experimental points or the version of Clapeyron, Optimization, OptimizationOptimJL or ForwardDiff change. Everything else runs on every build. To run the fit yourself, copy the cell into a session where those packages are loaded. The first [`ClapeyronModel`](@ref) of a session reads the molar mass of the component from the compound database of the package (which comes from PubChem; the lists are downloaded once, about 45 MB), so that the mass densities have the molar mass of the substance and not the one in the parameter files of the equation.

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

Two sets of data are made from the same selection. `data_plain` takes the points as they are, every one counting the same. `data` is the robust version, with the three keywords that act on the points and the properties:

- `outliers = true` leaves out, before the groups are made, the points that [`find_outliers`](@ref) marks (a wrong unit, a typing error, a sample that was not the compound); what was left out is in `data.screening`. A single point at 30 % deviation counts thirty times a point at 1 % even with a Huber loss, which only stops it from counting *quadratically*.
- `weights = :uncertainty` makes each point count as ``1/u^2``, with ``u`` its relative uncertainty (the expanded one of the article): a density measured to 0.01 % says more about the parameters than one measured to 1 %. The weights are limited to a factor 100 around the median one, and a point that has no uncertainty gets the median weight (`missing_uncertainty = :median`; `:drop` leaves it out, a number such as `0.01` assumes it).
- `group_weights = Dict("Speed of sound" => 0.3)` multiplies the loss of that property. The speed of sound of a liquid is predicted by PC-SAFT with deviations of several percent, an order of magnitude more than the density, so with equal weights it dominates the sum and the fit gives up density to improve it; a weight below one says that density is the property that matters more here.

```@example pcsaft
stub = FunctionModel(
    "Mass density" => ((P, T) -> 0.0),
    "Speed of sound" => ((P, T) -> 0.0),
)
selection = (
    property = ["Mass density", "Speed of sound"],
    split = (0.2, 0.4, 0.4),
    split_by = :stratified,
    seed = 1,
)
data_plain = fit_data(v, stub; selection...)
data = fit_data(
    v,
    stub;
    selection...,
    outliers = true,
    weights = :uncertainty,
    group_weights = Dict("Speed of sound" => 0.3),
)
(plain = data_plain, robust = data)
```

## The data of the figures

A comparison figure draws the values of one property at some conditions and, below, the deviation of the model. The model values are calculated by the cell of the next section, because they need Clapeyron, and handed to the figure as `calc`. The data of the figures are made first, so that the cell can use them: the isobar of 0.1 MPa, where most of the measurements are.

```@example pcsaft
atmospheric = (0.05u"MPa", 0.15u"MPa")
d_rho = plotdata(v; property = "Mass density", pressure = atmospheric, pressure_unit = "MPa")
d_w = plotdata(v; property = "Speed of sound", pressure = atmospheric, pressure_unit = "MPa")
(density = length(d_rho), speed_of_sound = length(d_w))
```

## How the fit works

A fit is a search in the space of the parameters ``\theta = (m, \sigma, \varepsilon/k_B)`` for the point where one number, the *objective*, is smallest. Everything else is the definition of that number and the way the search walks. This section follows one evaluation of the objective, and the next ones follow the search and the balance of the properties.

### What the equation of state calculates

PC-SAFT writes the residual Helmholtz energy of the fluid, ``a^{\mathrm{res}}(T, \rho; m, \sigma, \varepsilon/k_B)``, as the energy of a chain of ``m`` spherical segments of diameter ``\sigma``: a hard-sphere repulsion, the bonds of the chain and a dispersion attraction of depth ``\varepsilon/k_B``. The three parameters play different roles. ``m`` and ``\sigma`` set the volume that the molecules occupy (the density of the liquid is mostly their product ``m\sigma^3``), and ``\varepsilon/k_B`` sets the cohesion that holds the liquid together (the energy scale, and with it the vapour pressure). Every property is a derivative of ``a^{\mathrm{res}}``:

- the pressure is ``p = \rho k_B T\,[1 + \rho\,(\partial a^{\mathrm{res}}/\partial\rho)_T]``. At a given ``(p, T)`` this equation of ``\rho`` has up to three roots; the *phase* of the point chooses the one (the largest density for a liquid, the smallest for a vapour), which is why [`fit_data`](@ref) keeps the phase of each measurement and the model evaluates it in that phase. A point where no root of that phase exists gives `NaN`;
- the mass density is that root times the molar mass (from PubChem, see [`ClapeyronModel`](@ref));
- the speed of sound is ``w^2 = (\partial p/\partial \rho)_s = (c_p/c_v)\,(\partial p/\partial \rho)_T``. The slope ``(\partial p/\partial \rho)_T`` is the stiffness of the liquid, and the heat capacities need the second derivatives of ``a^{\mathrm{res}}`` with respect to temperature, so the speed of sound is a more demanding (and more informative) property than the density.

### One evaluation of the objective

Each time the solver asks for the loss at some parameters, this is what runs:

```@example pcsaft
Main.FlowDiagrams.objective_evaluation() # hide
```

The deviation of a point is ``r_i = 100\,\ln(y_i/\hat y_i)``, in percent, with ``y_i`` the measured value and ``\hat y_i`` the calculated one: the same as a relative deviation when it is small, so that a density in kg/m³ and a speed of sound in m/s weigh in the same unit. The loss of the point is the Huber loss ``\rho_\delta(r)``, which is ``r^2/2`` for ``|r| \le \delta`` and grows linearly after that (here ``\delta = 1\,\%``). The loss of a group ``g`` (a property in a phase, with ``n_g`` training points) and the objective are

```math
L_g(\theta) = m_g\, b_g\, \frac{1}{n_g}\sum_{i \in g} w_i\,\rho_\delta\bigl(r_i(\theta)\bigr),
\qquad
F(\theta) = \sum_g L_g(\theta).
```

Three kinds of weight multiply the loss, and each is decided somewhere else: ``w_i`` is the weight of a point (`weights = :uncertainty` gives ``1/u_i^2``, normalized to a mean of 1 in the group), ``m_g`` is the multiplier of the property that you give (`group_weights`) and ``b_g`` is the balance of the groups (1 unless `balance = :auto`, see below). The mean over the group (the ``1/n_g``) makes every group count the same whatever its number of points, so that the 300 densities do not drown the 30 speeds of sound.

Only the *training* points enter ``F``. The validation points are evaluated in the same way and never enter the search: they say whether the parameters generalize (and, with `keep_best = :validation`, which iterate to return); the test points are for the last judgement.

### How the search walks

The solver is a quasi-Newton method, L-BFGS. At each iteration it needs the objective and its gradient ``\nabla F``, and it moves along a direction ``d = -H\,\nabla F``, where ``H`` is an approximation of the inverse of the Hessian built from the last few steps (that is its *memory*). The gradient is exact and cheap: ForwardDiff carries a dual number through every step of the figure above, the construction of the model, the roots of the volume and the derivatives of the Helmholtz energy, so the three partial derivatives cost a few evaluations of the objective and carry no truncation error, unlike finite differences. A line search then chooses the step ``\alpha`` along ``d`` that lowers the loss enough, and the solver keeps the parameters inside the bounds of the [`ParameterSpace`](@ref).

The parameters differ in size by two orders of magnitude (``m \approx 2.8``, ``\sigma \approx 3.7\,\text{Å}``, ``\varepsilon/k_B \approx 285\,\text{K}``) and a quasi-Newton method takes steps that are right for the large ones and ruinous for the small ones when they are not scaled. That is why the search is made in ``z = \theta/s``, with ``s`` the size of each initial value (`scale = :auto`): in ``z`` every parameter is of order one, the memory ``H`` is meaningful, and the same minimum is reached with fewer iterations. The numbers that you read in `result.parameters` are always in the original units.

## Declaring the parameters and fitting

The three parameters of PC-SAFT for a molecule without association are the number of segments ``m`` (`segment`), the diameter of a segment ``\sigma`` (`sigma`, in angstrom: the package converts it to the metre that Clapeyron stores) and the depth of the potential ``\varepsilon/k_B`` (`epsilon`, in kelvin). Each one is a tuple `(initial, lower, upper)`; the literature value is the natural starting point, with bounds of 30 % (10 % for the diameter, which a fit moves little).

The problem is the same for both backends of [`fit_parameters`](@ref), and so is its result:

- `backend = :optimization` (default) runs a solver of Optimization.jl with automatic differentiation through Clapeyron: the gradient of the loss with respect to the three parameters is exact and costs a few evaluations.
- `backend = :clapeyron` runs the estimation of Clapeyron (`EstimationData`, `EstimationProblem`) with a solver that you give as a function `(f, x0, lower, upper) -> parameters`, with no Optimization.jl in the session. It minimizes the very same loss (with the same weights of the points), so the two results are comparable; the solver here is the box-constrained L-BFGS of Optim with its default finite differences.

The cell fits four times: the plain data, the robust data with the automatic differentiation, the robust data with the estimation of Clapeyron, and the robust data with the automatic balance of the properties (`balance = :auto`, explained below). Afterwards [`group_report`](@ref) says how each result shares the error among the properties, and [`bound_report`](@ref) where each parameter ended in its bounds.

```julia
using Clapeyron, Optimization, OptimizationOptimJL, ForwardDiff
const Optim = OptimizationOptimJL.Optim

literature = ClapeyronModel(PCSAFT, ["toluene"])
pc = literature.model.params
m0, sigma0, eps0 = pc.segment[1], pc.sigma[1] / 1.0e-10, pc.epsilon[1]
parameters = (
    segment = (m0, 0.7 * m0, 1.3 * m0),
    sigma = (sigma0, 0.9 * sigma0, 1.1 * sigma0),
    epsilon = (eps0, 0.7 * eps0, 1.3 * eps0),
)

plain_problem = FitProblem(data_plain, literature, parameters; loss = HuberLoss(1.0))
problem = FitProblem(data, literature, parameters; loss = HuberLoss(1.0))

# 1. the points as they are, equal weights: Optimization.jl, L-BFGS, derivatives by forward-mode differentiation
plain = fit_parameters(plain_problem; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 100, balance = :none)

# 2. the robust data, the same solver
by_ad = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 100, balance = :none)

# 3. the robust data, the estimation of Clapeyron with a solver of your own
solver(f, x0, lower, upper) = Optim.minimizer(
    Optim.optimize(f, lower, upper, x0, Optim.Fminbox(Optim.LBFGS()), Optim.Options(iterations = 100)),
)
by_estimation = fit_parameters(problem; backend = :clapeyron, solver, balance = :none)

# 4. the robust data again, and now the balance of the properties made by the fit itself: round 0 is
#    the fit of number 2, and three more rounds reweight the groups from how well each is described
balanced = fit_parameters(
    problem;
    optimizer = OptimizationOptimJL.LBFGS(),
    maxiters = 100,
    balance = :auto,
)

# what the page needs from the fits: the parameters, the reports and the models at the figures
fits = (plain = plain.θ, ad = by_ad.θ, estimation = by_estimation.θ, balanced = balanced.θ)
literature_parameters = [m0, sigma0, eps0]
losses = (
    literature = subset_losses(problem, free_initial(problem.space)),
    ad = by_ad.losses,
    estimation = by_estimation.losses,
    balanced = balanced.losses,
)

# every set of parameters on the validation points of the plain data, outliers included
summarize(report) = (
    loss = [g.loss for g in report],
    bias = [g.bias for g in report],
    mean_abs = [g.mean_abs for g in report],
    max_abs = [g.max_abs for g in report],
)
validation(θ) = summarize(group_report(plain_problem, θ; subset = :validation))
report = (
    literature = validation(free_initial(plain_problem.space)),
    plain = validation(plain.θ),
    robust = validation(by_ad.θ),
    balanced = validation(balanced.θ),
)
bound_flag(result) = [r.status === :lower ? -1.0 : r.status === :upper ? 1.0 : 0.0 for r in bound_report(result)]
at_bound = (plain = bound_flag(plain), robust = bound_flag(by_ad), balanced = bound_flag(balanced))

values_of(d, model) = ThermophysicalDB.model_values(d, model)
models = (
    literature = literature,
    plain = build_model(plain),
    robust = build_model(by_ad),
    balanced = build_model(balanced),
)
calc = (
    density = map(model -> values_of(d_rho, model), models),
    sound = map(model -> values_of(d_w, model), models),
)

# the history of the balanced fit as plain numbers (vectors, and tuples of vectors for the lists)
h = balanced.history
history = (
    iteration = Float64.(h.iteration),
    round = Float64.(h.round),
    loss = h.loss,
    validation = h.validation,
    gradient_norm = h.gradient_norm,
    step = h.step,
    parameters = Tuple(h.parameters),
    group_losses = Tuple(h.group_losses),
    weights = Tuple(h.weights),
    sigma_measurement = Tuple(h.sigma_measurement),
    sigma_model = Tuple(h.sigma_model),
    event_iteration = Float64[e.iteration for e in h.events],
    event_kind = Float64[e.kind === :restart ? 1 : e.kind === :switch ? 2 : 3 for e in h.events],
)
```

```@setup pcsaft
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/92-pcsaft-fit.md";
    key = "pcsaft-toluene", block = 1, needle = "by_estimation = fit_parameters",
    packages = (Main.DocsEosCache.FIT_PACKAGES..., "Clapeyron"),
    inputs = (:T_rho, :p_rho, :rho_data, :T_w, :p_w, :w_data),
    results = (fits = 1, literature_parameters = 1, losses = 1, report = 1, at_bound = 1, calc = 1, history = 1),
)

# the history comes back from the cache as numbers: put it in a `FitHistory` again
trace = FitHistory(
    (:segment, :sigma, :epsilon),
    [(g.property, g.phase, g.region) for g in data.groups],
    Int.(history.iteration),
    Int.(history.round),
    history.loss,
    history.validation,
    history.gradient_norm,
    history.step,
    collect(history.parameters),
    collect(history.group_losses),
    NamedTuple{(:iteration, :kind),Tuple{Int,Symbol}}[
        (; iteration = Int(i), kind = (:restart, :switch, :stop)[Int(k)]) for
        (i, k) in zip(history.event_iteration, history.event_kind)
    ],
    collect(history.weights),
    collect(history.sigma_measurement),
    collect(history.sigma_model),
)
```

The two backends are two ways of minimizing the same function, so they should end at the same parameters; a difference is a flat valley of the loss (see the identifiability below), not a bug of either:

```@example pcsaft
[
    (; parameter, literature = literature_parameters[i], optimization = fits.ad[i], estimation = fits.estimation[i], balanced = fits.balanced[i])
    for (i, parameter) in enumerate((:segment, :sigma, :epsilon))
]
```

## Reading a fit: the error of each property

The total loss hides how a fit shares the error. [`group_report`](@ref) gives, for each property, the signed mean deviation (`bias`: an offset of the model), the mean and the largest absolute deviation, in percent, here on the validation points of the plain data, outliers included, so that the four sets of parameters are judged on the same points. A fit that lowers the total and makes one property worse shows up here.

```@example pcsaft
properties = [string(g.property) for g in data_plain.groups]
[
    (;
        model,
        property = properties[i],
        bias = round(report[model].bias[i]; digits = 2),
        mean_abs = round(report[model].mean_abs[i]; digits = 2),
        max_abs = round(report[model].max_abs[i]; digits = 2),
    )
    for model in (:literature, :plain, :robust, :balanced) for i in eachindex(properties)
]
```

The reason a fit can leave a property worse than the literature parameters is thermodynamic. The literature parameters of PC-SAFT were fitted to the vapour pressure and the saturated-liquid density, not to the compressibility of the liquid. The speed of sound is ``w^2 = (c_p/c_v)\,(\partial p/\partial \rho)_T``: it measures how stiff the liquid is, and a three-parameter equation tuned to the saturation line overpredicts it. Lowering the stiffness to fit ``w`` moves the density along the isobar, because the same three parameters set both: the speed of sound is paid for with density unless the weights say which of the two matters.

The parameters that ended at a bound are the other thing to look at (`-1` is the lower bound, `+1` the upper, `0` inside). A parameter on its bound means that the data ask for more than the bounds allow; [`fit_parameters`](@ref) also warns when it happens. Widen the bound to see whether the fit moves on or whether it was the compromise between properties that pushed it there.

```@example pcsaft
(parameters = (:segment, :sigma, :epsilon), plain = at_bound.plain, robust = at_bound.robust, balanced = at_bound.balanced)
```

The mean loss of each subset of the robust data (Huber, in percent of deviation), for the literature parameters, the two backends and the balanced fit. The balanced one minimizes a different sum (its groups are weighted by the balance), so its training loss is not comparable with the others; judge it on the validation and the test. The training loss of a fit can only go down; the validation and the test say whether the new parameters hold for points that the fit did not see.

```@example pcsaft
[
    (; subset, literature = losses.literature[subset], optimization = losses.ad[subset], estimation = losses.estimation[subset], balanced = losses.balanced[subset])
    for subset in (:train, :validation, :test)
]
```

## Balancing the properties automatically

The robust fit already uses the knowledge that you have: the speed of sound counts 0.3 because you know that PC-SAFT describes it worse. `balance = :auto` is the version that the data decide. The idea is the one of a fit with uncertainties: a property that is measured with a small uncertainty and that the model reproduces well says more about the parameters than one that is noisy, or one that the model cannot reach. The fit estimates how well each group is described *while it fits*, and reweights the groups with it. The whole procedure, including what the search does when it stalls, is:

```@example pcsaft
Main.FlowDiagrams.fit_algorithm() # hide
```

**Round 0 is the plain fit.** The balance is estimated at parameters that are already reasonable, so that a bad initial guess cannot make one group look good or bad for no reason and take the fit: the *warm start* is the main safeguard against the feedback that this kind of weighting has (a property that is fitted well gets more weight and is then fitted better still).

**The scale of a group** is ``\sigma_g^2 = u_g^2 + s_g^2``, the sum of two sources of disagreement between the model and a measurement:

- ``u_g`` is the *standard uncertainty of the measurements*: the median relative uncertainty of the group over ``k = 2``. It is relative, so the 3 % of a heat capacity and the 0.05 % of a density are on the same footing, whatever the unit and the order of magnitude of the property.
- ``s_g`` is the *model error*: ``1.4826`` times the median of ``|\ln(\hat y_i / y_i)|``. The median is robust (a few outliers do not move it), the logarithm treats ``+20\,\%`` and ``-20\,\%`` alike, and the absolute value keeps the offset of the model, which is what a model that is wrong in a property looks like. A group with fewer than 10 points has no ``s_g`` (a handful of numbers does not estimate it) and is weighted by its measurement uncertainty alone.

**The weight** of the group is ``b_g \propto 1/\sigma_g^2``, divided by the geometric mean of all the groups (so that the balance does not change the scale of the loss) and kept at most `balance_ratio` apart between any two groups (`:auto` is ``10^4``, a safety limit that rarely acts; `balance_ratio = 10` allows the best group to count ten times the worst). The new weight is mixed with the old one in the logarithm (`balance_damping = 0.5`), so that a group does not jump to its target in one round, and the solver runs again from the last parameters. There are `balance_rounds = 3` rounds. Your `group_weights` stay on top: the balance multiplies your ``m_g``, it does not replace it.

The cost of the method is worth knowing: it is the properties that the model fits best that dominate, and a property that the model describes badly counts less, which can hide a deficiency of the model that the plain sum would show. Compare the report of the balanced fit with the others above, and look at what the balance did:

```@example pcsaft
[
    (;
        property = string(g.property, isempty(g.phase) ? "" : string(" (", g.phase, ")")),
        round = r,
        weight = round(trace.weights[r+1][i]; sigdigits = 3),
        sigma_measurement = round(trace.sigma_measurement[r+1][i]; sigdigits = 3),
        sigma_model = round(trace.sigma_model[r+1][i]; sigdigits = 3),
    )
    for r in 0:(length(trace.weights)-1) for (i, g) in enumerate(data.groups)
]
```

The weights of round 0 are 1; the scales are filled from round 1 on, at the parameters of the round before. A group whose weight falls at every round is one that the model cannot describe; for a liquid that is usually the speed of sound, the property that three parameters tuned to the saturation line cannot reach.

### Following the fit

The fit records what the solver does at every iteration (`result.history`, a [`FitHistory`](@ref)), and [`plot_history`](@ref) draws it: the loss of the training points and of the validation points, the norm of the gradient (in the scaled parameters), the step of the line search, the loss of each group, the parameters as a fraction of their final value, and the weights of the groups in each round. The dotted vertical lines are the start of each round of the balance; the dashed ones would be the restarts, the change of solver or the early stop.

```@example pcsaft
plot_history(trace)
```

How to read it:

- **Loss flat, gradient going to zero**: a converged minimum. After a round of the balance the loss jumps (the sum changed, because the weights did) and falls again.
- **Loss flat, gradient not going to zero, step shrinking**: the search is stuck, typically in a curved valley where the memory of L-BFGS has gone bad. `stagnation = (window = 25, tolerance = 1e-9)` detects it, `restarts = 2` starts again from the same point with the memory erased, and `fallback = OptimizationOptimJL.NelderMead()` (with `bounds = false`) takes over when the restarts do not help: the small *polyalgorithm* of the flowchart.
- **Validation loss rising while the training loss falls**: overfitting. With three parameters it is unlikely, but with an empirical equation of tens of coefficients it is the rule: `keep_best = :validation` returns the iterate with the smallest validation loss and `patience = 50` stops the search after that many iterations without a new one.
- **A parameter that keeps moving while the loss is flat**: the data do not determine it; fix it or give it bounds.

## Against the experimental data

The figure of the package that puts the values and the deviations together is [`plot_comparison`](@ref): the points with the model and, below, the deviation of the model from each point (relative by default). It takes several models at once: here the calculated values of the four sets of parameters (a `NamedTuple`, whose names are the labels of the legend) are handed to [`plotdata`](@ref) as `calc`, and each model has its own line above and its own colour of deviations below, with the same scale for all. The models are not evaluated in the page, because that needs Clapeyron; when you have them in your session pass them directly, `plot_comparison(d; model = [literature, fitted], labels = ["literature", "fitted"])`, and the names come from `labels`, from the keys of a `NamedTuple` or `label => model` pairs, or from [`model_label`](@ref) (the name of the equation).

The density at 0.1 MPa:

```@example pcsaft
rho = plotdata(v; property = "Mass density", pressure = atmospheric, pressure_unit = "MPa", calc = calc.density)
plot_comparison(rho; marker_by = :year_group)
```

The speed of sound, the property that the literature parameters were not fitted to, and that the robust fit weighs less:

```@example pcsaft
w = plotdata(v; property = "Speed of sound", pressure = atmospheric, pressure_unit = "MPa", calc = calc.sound)
plot_comparison(w; marker_by = :year_group)
```

The distribution of the deviations of the density of each group of years, one violin per model (the deviations of the outliers are still there: they are in the data of the figure, not in the fit):

```@example pcsaft
plot_residuals(rho; by = :year_group)
```

A PC-SAFT with three parameters cannot reproduce both properties at all conditions: the fit finds the compromise that the loss defines. The knobs that move it are the ones above (the weight of each property, the weights by uncertainty, the outliers), the loss (`HuberLoss` with a smaller `δ`, or `SquaredLoss`), fixing a parameter, or a larger model (association, more parameters), and the figures show what each choice costs.

## What the parameters say

The deviations of several articles that are all on one side are a systematic error of those articles (calibration, temperature scale, purity of the sample), not a lack of parameters; no parameter of an EoS removes an offset of one article. That is why the split is by article in [`fit_data`](@ref) (`split_by = :reference` leaves whole articles out for the validation, which is the honest test of a new set of parameters) and why the figures colour the points by group of years.

The parameters of an EoS are also correlated: a larger diameter with a smaller depth of the potential can give almost the same liquid. A fit that moves one parameter a lot and the loss very little is on such a valley. Fix the parameters that the data cannot determine (`fixed = :sigma` in [`FitProblem`](@ref)), or add a property that separates them, as the speed of sound does here.

## In your own code

The steps above are a function of a component, a selection and a loss. This one returns the fitted model and the numbers that you may want to save; it works for any pure component and any equation of Clapeyron whose parameters you name (`SAFTVRMie`: `segment`, `sigma`, `epsilon`, `lambda_a`, `lambda_r`; `PR`, `SRK`: the critical constants and the acentric factor).

```julia
function refit_eos(db, component, constructor, parameters; properties, window, data_options = (;), backend = :optimization, kwargs...)
    model = ClapeyronModel(constructor, [component])
    selection = points(db; component, exact = true, pure = true, property = properties, window...)
    data = fit_data(selection, model; property = properties, data_options...)
    problem = FitProblem(data, model, parameters; loss = HuberLoss(1.0))
    result = fit_parameters(problem; backend, kwargs...)
    return build_model(result), result
end

model, result = refit_eos(
    db, "toluene", PCSAFT,
    (segment = (m0, 1.0, 5.0), sigma = (sigma0, 2.0, 5.0), epsilon = (eps0, 100.0, 500.0));
    properties = ["Mass density", "Speed of sound"],
    window = (phase = "Liquid", temperature = (283u"K", 373u"K")),
    data_options = (outliers = true, weights = :uncertainty, group_weights = Dict("Speed of sound" => 0.3)),
    optimizer = OptimizationOptimJL.LBFGS(),
    balance = :auto,         # and `plot_history(result)` to see how it went
)
result.parameters       # a NamedTuple: save it, and the fit is reproduced by FitProblem(...; initial)
```

The model that comes back is a [`ClapeyronModel`](@ref), the same type that predicts: it goes to `plot_comparison` (alone or in a vector with the literature model), `plot_parity`, `fit_residuals`, [`group_report`](@ref) or to the next fit, for a property that the fit did not use (a heat capacity, say), as a check that the parameters hold beyond the properties that determined them. [`registered_properties`](@ref)`(:clapeyron)` lists what it gives.

The parameters can also be declared with the dictionaries of Clapeyron (`Dict(:param => :segment, :guess => 2.8, :lower => 1.0, :upper => 5.0)`, with `:factor` for the unit), which is what you already have if your fit comes from Clapeyron's own estimation.
