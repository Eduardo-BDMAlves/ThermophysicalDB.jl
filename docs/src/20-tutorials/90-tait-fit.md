```@meta
CurrentModule = ThermophysicalDB
```

# [Fitting a Tammann–Tait equation](@id tutorial_tait_fit)

The Tammann–Tait equation describes the density of a liquid under pressure,

```math
\rho(T, p) = \frac{\rho_0(T)}{1 - C \ln\dfrac{B(T) + p}{B(T) + p_0}} ,
```

where ``\rho_0(T)`` is the density along the reference isobar ``p_0 = 0.1`` MPa and ``B(T)`` has the dimension of a pressure. Both are polynomials in ``T - T_\mathrm{ref}``, and how many terms each polynomial deserves is a choice of the modeller: too few leave a systematic error, too many fit the noise of the articles. This page fits the equation to the density of liquid toluene with several pairs of degrees and compares them with the experimental data, with the tools of the package ([`fit_data`](@ref), [`ParameterSpace`](@ref), [`FitProblem`](@ref), [`fit_parameters`](@ref)).

```@setup tait
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics
```

!!! note "The fits are shown, not run"
    The solvers are optional packages (Optimization.jl, OptimizationOptimJL and ForwardDiff.jl), and compiling them takes longer than everything else on this page. The cells that call them (the plain code blocks) are not executed when the documentation is built: their parameters are kept in a cache file that is refreshed when the code of the page, the experimental points or the version of the solver packages change. Everything else (the selection, the model, the losses and the figures) runs on every build. To run a fit yourself, copy the cell into a session where those packages are loaded.

## The data

The selection is the liquid density of pure toluene between 283 K and 413 K up to 100 MPa. Each reference is one article.

```@example tait
db = database(progress = false)

v = points(
    db;
    component = "toluene",
    exact = true,
    pure = true,
    property = "Mass density",
    phase = "Liquid",
    temperature = (283u"K", 413u"K"),
    pressure = (0.05u"MPa", 100u"MPa"),
)
t = table(v; quantities = Unitful)

# the experimental points as plain numbers: they fingerprint the cache of the fits below
T_data = ustrip.(u"K", t.temperature)
p_data = ustrip.(u"MPa", t.pressure)
rho_data = ustrip.(u"kg/m^3", t.value)
year_data = Float64.(t.year)
(points = length(rho_data), references = length(unique(t.doi)))
```

```@example tait
d = plotdata(
    db;
    component = "toluene",
    exact = true,
    pure = true,
    property = "Mass density",
    phase = "Liquid",
    temperature = (283u"K", 413u"K"),
    pressure = (0.05u"MPa", 100u"MPa"),
    pressure_unit = "MPa",
)
plot_xpt(d; style = :default, marker_by = nothing)
```

## The equation with the degrees of your choice

The coefficients of ``\rho_0`` are `a0, a1, …` and those of ``B`` are `b0, b1, …`, in this order, followed by `c`. The degrees are type parameters (`Val`), so the polynomials have a known size at compile time and the evaluation does not allocate; `evalpoly` evaluates them by Horner's rule, and the automatic differentiation passes through it. A model works in SI: the pressure arrives in pascal and the temperature in kelvin, and the density leaves in kg/m³ (the package converts it to the unit of the data).

```@example tait
const T_REF = 300.0    # K
const P_REF = 0.1      # MPa, the reference pressure p0

function tait_density(P, T, p, ::Val{NA}, ::Val{NB}) where {NA,NB}
    t = T - T_REF
    rho0 = evalpoly(t, ntuple(i -> p[i], Val(NA + 1)))
    B = evalpoly(t, ntuple(i -> p[NA + 1 + i], Val(NB + 1)))     # MPa
    c = p[NA + NB + 3]
    return rho0 / (1 - c * log((B + P / 1.0e6) / (B + P_REF)))
end

# the function that a FitProblem takes: parameters (a NamedTuple) -> model
function tait_builder(na::Integer, nb::Integer)
    va, vb = Val(na), Val(nb)
    return p -> FunctionModel("Mass density" => ((P, T) -> tait_density(P, T, values(p), va, vb)))
end

# names, initial values and bounds follow from the degrees
function tait_space(na::Integer, nb::Integer, rho_ref, b_ref)
    entries = Pair{Symbol,Any}[]
    for i = 0:na
        init = i == 0 ? rho_ref : 0.0
        scale = i == 0 ? 0.3 * rho_ref : 10.0 * 10.0^(-i)
        push!(entries, Symbol(:a, i) => (init, init - scale, init + scale))
    end
    for i = 0:nb
        init = i == 0 ? b_ref : 0.0
        scale = i == 0 ? 0.9 * b_ref : 10.0 * 10.0^(-i)
        push!(entries, Symbol(:b, i) => (init, i == 0 ? 1.0 : init - scale, init + scale))
    end
    push!(entries, :c => (0.09, 0.01, 0.3))
    return ParameterSpace(entries...)
end
nothing # hide
```

``\rho_0`` starts at the median of the densities of the lowest pressures and ``B`` at 100 MPa, which is the order of magnitude of ``B`` for organic liquids. The bounds are wide; the fit is the one that decides.

## The problems

A degree pair is a problem. `fit_data` splits the points at random into training, validation and test (70/15/15) within each article (`split_by = :stratified`, the default), so that an article with an offset against the others does not fake a deviation of the validation. The loss is the Huber loss of the relative deviation, ``100(\rho_\mathrm{exp} - \rho_\mathrm{calc})/\rho_\mathrm{exp}``, in percent.

```@example tait
orders = ((1, 1), (2, 1), (2, 2), (3, 2))
rho_ref = median(rho_data[p_data .<= 0.2])

# a model that only says which conditions the points need (pressure and temperature)
stub = FunctionModel("Mass density" => ((P, T) -> 0.0))
data = fit_data(v, stub; split = (0.7, 0.15, 0.15), split_by = :stratified, seed = 1)

problems = map(orders) do (na, nb)
    FitProblem(data, tait_builder(na, nb), tait_space(na, nb, rho_ref, 100.0); loss = HuberLoss(1.0))
end
data
```

## The fits

Each problem is fitted with L-BFGS, a quasi-Newton method that needs the gradient. `fit_parameters` chooses the automatic differentiation from what the solver requires: forward-mode differentiation through the whole model (ForwardDiff.jl) for a gradient method, and a second-order type for a method that needs the Hessian (see below). `bounds = true` (default) keeps each parameter inside the limits of its `ParameterSpace`.

```julia
using Optimization, OptimizationOptimJL, ForwardDiff

thetas = map(problems) do problem
    result = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 5000)
    result.θ
end
```

```@setup tait
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/90-tait-fit.md";
    key = "tait-orders", block = 1, needle = "thetas = map",
    inputs = (:T_data, :p_data, :rho_data, :year_data), results = (thetas = 1,),
)
```

The cell returns the parameters; the model, the losses and the figures are rebuilt here from them, with no solver in the session.

```@example tait
fits = map((problem, θ) -> FitResult(problem, θ, :cached, nothing), problems, thetas)

rows = map(orders, fits) do (na, nb), f
    (; na, nb, parameters = length(f.θ), train = f.losses.train, validation = f.losses.validation, test = f.losses.test)
end
rows
```

The losses are the mean Huber loss of each subset. The loss of the training points can only go down as the degrees go up; what matters is the validation and the test. A pair of degrees whose validation loss stops improving (or gets worse) has more parameters than the data support.

## Against the experimental data

The deviation of each model at every point, against the temperature, with a thin line for each pair of degrees:

```@example tait
g = data.groups[1]
T_all = g.conditions[2]
fig = Figure(size = (900, 420))
ax = Axis(fig[1, 1]; xlabel = "T [K]", ylabel = "100 (ρexp − ρcalc) / ρexp [%]")
for ((na, nb), f) in zip(orders, fits)
    dev = fit_residuals(data, build_model(f))[1]
    scatter!(ax, T_all, dev; markersize = 4, label = "ρ₀ degree $na, B degree $nb")
end
axislegend(ax; position = :rt)
fig
```

The same, drawn with the figures of the package for one pair of degrees (the model goes in as it is):

```@example tait
plot_parity(d; model = build_model(fits[3]), bands = [0.05, 0.1, 0.5])
```

```@example tait
plot_residuals(d; model = build_model(fits[3]), by = :year_group)
```

An offset of a whole article (a clear sign in the plot above, a violin or box that does not straddle zero) is not a fault of the degrees: it is a systematic error of that article, such as calibration or sample purity. The mean deviation of each article makes it a number:

```@example tait
function by_reference(data, model)
    dev = fit_residuals(data, model)[1]
    refs = data.groups[1].reference
    out = [(; reference = data.references[r], n = count(==(r), refs), mean_deviation = mean(dev[refs .== r])) for r in unique(refs)]
    sort!(out; by = x -> -abs(x.mean_deviation))
end
first(by_reference(data, build_model(fits[3])), 8)
```

The isotherms of the model, over the points:

```@example tait
isotherms = plotdata(
    db;
    component = "toluene",
    exact = true,
    pure = true,
    property = "Mass density",
    phase = "Liquid",
    temperature = (283u"K", 413u"K"),
    pressure = (0.05u"MPa", 100u"MPa"),
    pressure_unit = "MPa",
)
plot_isotherms(isotherms; model = build_model(fits[3]), marker_by = nothing, style = :default)
```

## Other solvers

`optimizer` is any solver of Optimization.jl. The automatic differentiation follows from what the solver needs:

| solver | needs | `ad` that `fit_parameters` uses |
| --- | --- | --- |
| `NelderMead()`, `ParticleSwarm()`, heuristic solvers | no derivative | none (pass `bounds = false` to `NelderMead()`) |
| `LBFGS()`, `BFGS()` | gradient | `AutoForwardDiff()` |
| `Newton()`, `NewtonTrustRegion()`, `IPNewton()` | gradient and Hessian | `SecondOrder(AutoForwardDiff(), AutoForwardDiff())` |

A second-order method gets a second-order type by itself, so the Hessian is calculated by differentiating twice through the model instead of by finite differences; a model with many parameters can pass its own type, for example forward over reverse, as `ad = DifferentiationInterface.SecondOrder(AutoForwardDiff(), AutoZygote())` (the packages of the types are loaded by you). The interior-point `IPNewton()` takes the bounds of the space:

```julia
newton = fit_parameters(problems[3]; optimizer = OptimizationOptimJL.IPNewton(), maxiters = 500)
theta_newton = newton.θ
```

```@setup tait
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/90-tait-fit.md";
    key = "tait-ipnewton", block = 2, needle = "theta_newton = newton.θ",
    inputs = (:T_data, :p_data, :rho_data, :year_data), results = (theta_newton = 1,),
)
```

```@example tait
f_newton = FitResult(problems[3], theta_newton, :cached, nothing)
(; lbfgs = fits[3].losses, ipnewton = f_newton.losses)
```

Both converge to the same minimum when the problem is well posed. A difference is a warning: the objective has a flat valley (``B`` and ``C`` are correlated, which is the usual case), and then fixing ``C`` (`fixed = (:c,)` in the `ParameterSpace`) or lowering the degree of ``B`` is better than trusting either result.

## With your own selection

Change the `points` call of the first cell (another fluid, a window of temperature and pressure, a list of references), the pairs of `orders` or the form of `tait_density` (for example ``B(T) = b_0 \exp(-b_1 t)``). The cache refreshes by itself when any of them changes. A standalone version without the documentation, with invented data and the degrees as constants, is in `dev/examples/tammann_tait.jl`.
