```@meta
CurrentModule = ThermophysicalDB
```

# [A density correlation for compressed liquid water](@id tutorial_tait_fit)

**Goal**: We want a simple and accurate model of the density of *compressed liquid water*, ``\rho(T, p)``, over the whole range of the archive, from the atmosphere up to the highest pressures, that we can write in a few lines and use anywhere, without an equation of state and without a solver at run time. This page builds it from the experimental points of the database and then checks it against the IAPWS-95 reference formulation [Wagner2002](@cite).

**Why this model?** The Tammann–Tait equation describes how a liquid compresses from a reference isobar ``p_0``,

```math
\rho(T, p) = \frac{\rho_0(T)}{1 - C \ln\dfrac{B(T) + p}{B(T) + p_0}} ,
```

with only liquid data: it needs no vapour, no saturation line and no critical point, which is why it is the simplest choice for this goal, it also accounts for empirical observations of the compressed liquid compressibility [Dymond1988](@cite). Two pieces of the equation have a physical meaning. ``\rho_0(T)`` is the density along the isobar ``p_0``, for this case ``p_0 = P_{atm}``, and it is adopted the equation by Kell [Kell1975](@cite) for this term, to reduce the amount of required parameters for the fitting. Differentiating the equation at ``p_0`` gives the isothermal compressibility, ``\kappa_T = C/(B(T) + p_0)``, where ``B(T)`` is the stiffness of the liquid, it is typically a polynomial with respect to ``T`` with few terms. ``C`` is a simple constant related to the substance.

From that, this is the modelling question of this page: *how many terms does ``B(T)`` require to accurately represent the density of liquid water? And how to fit the equation to the data?*

**Plan.**

1. From the entire db, filter only water points in the liquid phase and separate the points near the atmospheric condition.
2. Write the equation of Kell [Kell1975](@cite) and prepare it to be used in the fitting procedure inside the Tammann-Tait equation.
3. Write the model as a Julia function and provide it to the fitting procedure.
4. Fit multiple polynomials with varying degrees of ``B(T)`` and choose one with the validation points and the information criteria.
5. Compare the result with the experimental data and with IAPWS-95, curve against curve and point against point.
6. Use the fitted function in your research.

```@setup tait
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics, DataFrames
```

!!! note "The fits are shown, not run"
    The solvers are optional packages (Optimization.jl, OptimizationOptimJL and ForwardDiff.jl), and compiling them takes longer than everything else on this page. The cell that calls them (the plain code block) is not executed when the documentation is built: its parameters are kept in a cache file that is refreshed when the code of the page, the experimental points or the version of the solver packages change. Everything else runs on every build. To run the fit yourself, copy the cell into a session where those packages are loaded.

## 1. The data: search by phase, then split by pressure

The archive records the phase of each measurement, so, as the objective it to fit a density model only to the liquid phase, one can just filter all points to look for those of the water `component` and of the liquid `phase`. This also catches the cases that a window would cut, such as water below 0 °C at high pressure or above 150 °C.

The liquid points at pressures below 1 MPa (including the atmosphere) are the large majority, but they say almost nothing about compression: at ``p_0`` the equation returns ``\rho_0(T)`` whatever ``B`` and ``C`` are. So we search them separately and take them out of the fit with `setdiff`, which leaves the compressed points, and keep the low-pressure ones to test ``\rho_0(T)``.

```@example tait
db = database(progress = false)

liquid = points(
    db;
    component = "water",
    pure = true,
    exact = true,
    property = "Mass density",
    phase = "Liquid",
)

low_pressure = points(
    db;
    component = "water",
    pure = true,
    exact = true,
    property = "Mass density",
    phase = "Liquid",
    pressure = (0u"MPa", 1u"MPa"),
)

compressed = setdiff(liquid, low_pressure)

t = table(compressed; quantities = Unitful)

# the points as plain numbers: they fingerprint the cache of the fit below
T_data = ustrip.(u"K", t.temperature)
p_data = ustrip.(u"MPa", t.pressure)
rho_data = ustrip.(u"kg/m^3", t.value)
year_data = Float64.(t.year)

(
    liquid = length(liquid),
    below_1_MPa = length(low_pressure),
    compressed = length(rho_data),
    articles = length(unique(t.doi)),
    temperature_K = extrema(T_data),
    pressure_MPa = extrema(filter(isfinite, p_data)),
)
```

If the temperature range leaves 0 to 150 °C (273.15 to 423.15 K) the points outside it are calculated with ``\rho_0(T)`` extrapolated, and the deviations there say more about Kell's polynomial than about ``B(T)``; limit the search with `temperature = (...)` in that case.

The compressed points over the temperature and the pressure:

```@example tait
d = plotdata(compressed; property = "Mass density", pressure_unit = "MPa")
plot_xpt(d; style = :default, marker_by = nothing)
```

## 2. The density at 1 atm: an independent equation

To fit only ``C`` and ``B(T)`` we need ``\rho_0(T)`` from somewhere else. For water there is a classical equation of Kell [Kell1975](@cite) for the density of air-free water at 1 atm (``p_0 = 101325`` Pa), with ``t`` in °C:

```@example tait
function kell(T)    # K -> kg/m3
    t = T - 273.15
    num = evalpoly(t, (999.83952, 16.945176, -7.9870401e-3, -46.170461e-6, 105.56302e-9, -280.54253e-12))
    return num / (1 + 16.879850e-3 * t)
end

kell.([273.15, 277.15, 298.15, 373.0])
```

`evalpoly` evaluates a polynomial by Horner's rule; the coefficients go in as a tuple, from the constant term up. Above 100 °C water does not exist as a liquid at 1 atm, so there the equation is the extrapolated (superheated) isobar, which is all the Tait equation needs as a reference.

Before relying on it we check it against the reference formulation at 1 atm, on the low-pressure liquid points that we kept aside. Clapeyron.jl has IAPWS-95 (`IAPWS95()`); `ClapeyronModel` wraps it as a model of the package, with the molar mass that Clapeyron already has:

```@example tait
using Clapeyron

iapws = ClapeyronModel(IAPWS95(); molar_mass = :clapeyron)
iapws_density = property_function(iapws, "Mass density"; phase = "Liquid", unit = "kg/m3")
iapws_density(101325.0, 300.0)
```

`property_function` turns a model into a function `f(p, T)` in SI (pascal, kelvin). The same call works for the fitted model at the end of the page, which is what lets us compare the two without writing the evaluation twice.

The experiments repeat the same temperatures many times, so IAPWS-95 is evaluated once for each distinct temperature at 1 atm:

```@example tait
atm = points(
    db;
    component = "water",
    pure = true,
    exact = true,
    property = "Mass density",
    phase = "Liquid",
    pressure = (0.98u"atm", 1.02u"atm"),
)
t_atm = table(atm; quantities = Unitful)
T_atm = ustrip.(u"K", t_atm.temperature)
rho_atm = ustrip.(u"kg/m^3", t_atm.value)

# the liquid root of IAPWS-95 at 1 atm exists up to the limit of the superheated liquid; a
# temperature where it does not is left out (NaN) instead of stopping the page
reference_density(T) = try iapws_density(101325.0, T) catch; NaN end
by_temperature = Dict(T => reference_density(T) for T in unique(T_atm))
dev_kell = 1.0e6 .* (rho_atm .- kell.(T_atm)) ./ rho_atm
dev_iapws = 1.0e6 .* (rho_atm .- [by_temperature[T] for T in T_atm]) ./ rho_atm

fig = Figure(size = (900, 380))
ax = Axis(fig[1, 1]; xlabel = "T [K]", ylabel = "(ρexp − ρcalc) / ρexp  [ppm]", title = "Points near 1 atm")
scatter!(ax, T_atm, dev_kell; markersize = 5, label = "Kell")
scatter!(ax, T_atm, dev_iapws; markersize = 5, label = "IAPWS-95")
axislegend(ax; position = :rt)
fig
```

Kell and IAPWS-95 are indistinguishable at the scale of the scatter of the articles, so Kell is a sound ``\rho_0(T)``: whatever error the Tait model shows later does not come from it.

## 3. The model, and what the fit expects of the user

The model is a plain Julia function of pressure (pascal), temperature (kelvin) and the coefficients. ``B(T)`` is a polynomial in ``\tau = (T - 300\,\mathrm{K})/100\,\mathrm{K}``; scaling the temperature keeps the coefficients of the same order and the fit well conditioned.

```@example tait
const P0 = 101325.0         # Pa, the isobar of kell
const T_REF = 300.0         # K
const T_SCALE = 100.0       # K

# `b`: the coefficients of B(T) in MPa, from the constant term up; `c`: the constant of the equation
function tait_density(P, T, b, c)
    tau = (T - T_REF) / T_SCALE
    B = evalpoly(tau, b) * 1.0e6                  # Pa
    return kell(T) / (1 - c * log((B + P) / (B + P0)))
end

tait_density(50.0e6, 300.0, (284.0, 70.0, -170.0, 50.0), 0.13)
```

Fitting needs two more things, and these are what the interface asks of the user because only the user knows them:

- **A function that builds the model from the parameters.** `fit_parameters` calls it at every step of the optimizer with a `NamedTuple` of the parameters (here `b0, b1, …, c`) and expects a model back. We return a `FunctionModel`: a function of `(P, T)` for the property `"Mass density"`, in SI. The package converts the points to SI and back, so the model never sees the units of the archive.
- **A `ParameterSpace`**: the name of each parameter, its initial value and its bounds. The bounds keep the search where the equation is defined (``B > 0``); the data decide the value inside them.

```@example tait
# the coefficients are the parameters before the last one; `Base.front` drops `c`
tait_builder(p) = FunctionModel("Mass density" => ((P, T) -> tait_density(P, T, Base.front(values(p)), p.c)))

function tait_space(degree)
    entries = Pair{Symbol,Any}[
        Symbol(:b, i) => (i == 0 ? (290.0, 100.0, 600.0) : (0.0, -600.0, 600.0)) for i = 0:degree
    ]
    push!(entries, :c => (0.13, 0.05, 0.3))
    return ParameterSpace(entries...)
end
tait_space(3)
```

`fit_data` pairs the points with a model that says only which conditions the property needs (pressure and temperature), and splits them at random into training, validation and test (70/15/15) *inside each article* (`split_by = :stratified`, the default). That way an article with a systematic offset against the others cannot fake a good validation. The loss is the Huber loss of the relative deviation, ``100(\rho_\mathrm{exp} - \rho_\mathrm{calc})/\rho_\mathrm{exp}`` in percent: it is the squared deviation for small errors and grows only linearly for the large ones, so one doubtful article pulls the fit less than it would in least squares.

```@example tait
stub = FunctionModel("Mass density" => ((P, T) -> 0.0))
data = fit_data(compressed, stub; split = (0.7, 0.15, 0.15), split_by = :stratified, seed = 1)

degrees = 2:4
problems = map(degrees) do degree
    FitProblem(data, tait_builder, tait_space(degree); loss = HuberLoss(0.05))
end
data
```

## 4. How many terms for ``B(T)``?

Each degree is a problem. They are fitted with L-BFGS, a quasi-Newton method that needs the gradient; `fit_parameters` gets it by automatic differentiation (ForwardDiff.jl) through the whole model, `kell` and `evalpoly` included, and `bounds = true` (the default) keeps each parameter inside its limits.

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
    key = "tait-water", block = 1, needle = "thetas = map",
    inputs = (:T_data, :p_data, :rho_data, :year_data), results = (thetas = 1,),
)
```

The cell returns the parameters; the results are rebuilt here from them, with no solver in the session.

```@example tait
fits = map((problem, θ) -> FitResult(problem, θ, :cached, nothing), problems, thetas)
```

To choose a degree we compare three kinds of numbers. All the deviations are ``100(\rho_\mathrm{exp} - \rho_\mathrm{calc})/\rho_\mathrm{exp}``, in percent.

- **RMS** (root mean square) of the training, validation and test points. A degree that lowers the training RMS but not the validation one is learning the noise of the points it saw (overfitting).
- **AIC** and **BIC**. More parameters always lower the training error, so the error alone cannot say how many are worth having. Both add a price for each parameter: AIC = ``n\ln(\mathrm{SSE}/n) + 2k`` and BIC = ``n\ln(\mathrm{SSE}/n) + k\ln n``, with ``n`` points, ``k`` parameters and ``\mathrm{SSE}`` the sum of the squared deviations of the training points. The lower value is the better trade, and only the difference between models fitted to the same points means something (a difference below 2 is a tie). The points of one article are not independent, so they are a guide and not a test: we look at them together with the validation.

```@example tait
rows = [merge((; degree_B = degree), fit_report(f).summary[1]) for (degree, f) in zip(degrees, fits)]
DataFrame(rows)
```

```@example tait
best = fits[argmin([r.bic for r in rows])]
best.parameters
```

We keep the degree with the lowest BIC, and the validation RMS of the table is the check that it has not overfitted.

## 5. Against the data and against IAPWS-95

Is the fit worth it? The report puts the chosen model next to two references on the *test* points, which no fit has seen: the starting point of the fit (what the model gives before fitting) and IAPWS-95. For each property it shows the mean absolute deviation (AAD), the bias (the mean signed deviation: an offset of the model, not scatter) and the largest deviation; the second table has the RMS, AIC and BIC.

```@example tait
start = build_model(best.problem, free_initial(best.problem.space))
report = fit_report(best; baseline = ["start" => start, "IAPWS-95" => iapws])
```

IAPWS-95 is not a competitor on the same footing: it has many more parameters, it was fitted to a much larger body of data and it needs an equation of state. The comparison says how much of that is needed for the goal of the page.

**Curve against curve.** The fitted function and the reference along three isobars. `property_function` gives both the same interface, so the lines are the same call:

```@example tait
f = property_function(best)

Ts = collect(range(273.15, 423.15; length = 151))
isobars = (5.0e6, 50.0e6, 100.0e6)

fig = Figure(size = (950, 420))
ax1 = Axis(fig[1, 1]; xlabel = "T [K]", ylabel = "ρ [kg/m³]")
ax2 = Axis(fig[1, 2]; xlabel = "T [K]", ylabel = "(ρ_Tait − ρ_IAPWS) / ρ_IAPWS  [ppm]")
for P in isobars
    rho_f = f.(P, Ts)
    rho_ref = iapws_density.(P, Ts)
    lines!(ax1, Ts, rho_ref; linewidth = 3, label = "IAPWS-95, $(round(Int, P / 1.0e6)) MPa")
    lines!(ax1, Ts, rho_f; linestyle = :dash, color = :black)
    lines!(ax2, Ts, 1.0e6 .* (rho_f .- rho_ref) ./ rho_ref; label = "$(round(Int, P / 1.0e6)) MPa")
end
axislegend(ax1; position = :rt)
axislegend(ax2; position = :rb)
fig
```

The dashed lines are the fitted equation. Where the right panel leaves zero the equation, and not the data, is limiting.

**Points against both.** The deviation of every compressed point from the fit and from IAPWS-95, against the temperature:

```@example tait
# a point without a pressure in the archive cannot be calculated, and is left out of the plots
ok = isfinite.(p_data) .& isfinite.(T_data)
P_si, T_ok, rho_ok, p_ok = 1.0e6 .* p_data[ok], T_data[ok], rho_data[ok], p_data[ok]
dev_fit = 100 .* (rho_ok .- f.(P_si, T_ok)) ./ rho_ok
dev_ref = 100 .* (rho_ok .- iapws_density.(P_si, T_ok)) ./ rho_ok

fig = Figure(size = (950, 420))
for (i, (name, dev)) in enumerate((("fitted Tait", dev_fit), ("IAPWS-95", dev_ref)))
    ax = Axis(fig[1, i]; xlabel = "T [K]", ylabel = "100 (ρexp − ρcalc) / ρexp [%]", title = name)
    sc = scatter!(ax, T_ok, dev; markersize = 4, color = p_ok, colormap = :viridis)
    i == 2 && Colorbar(fig[1, 3], sc; label = "p [MPa]")
end
fig
```

A group of points that sits away from zero in *both* panels is a systematic error of an article (calibration, purity), not of the model. The mean deviation of each article makes it a number:

```@example tait
function by_reference(data, model)
    dev = fit_residuals(data, model)[1]
    refs = data.groups[1].reference
    out = [(; reference = data.references[r], n = count(==(r), refs), mean_deviation = mean(dev[refs .== r])) for r in unique(refs)]
    sort!(out; by = x -> -abs(x.mean_deviation))
end
first(by_reference(data, build_model(best)), 8)
```

## 6. Using the result

The fit gives the coefficients and a function. The coefficients are all that is needed to use the equation anywhere (a spreadsheet, another language):

```@example tait
b_fit = Base.front(values(best.parameters))
c_fit = best.parameters.c
(b = b_fit, c = c_fit)
```

and `tait_density(P, T, b_fit, c_fit)` is the equation of the page, with `kell` for ``\rho_0``. The function `f` that we made with `property_function(best)` is the same equation with the interface of the package: plain numbers in SI, many points with a broadcast, and quantities with units (the result comes back in the unit of the data):

```@example tait
f(10.0e6, 300.0), f.([10.0e6, 50.0e6], 300.0), f(10u"MPa", 30u"°C"), best(10.0e6, 300.0)
```

`best(p, T)` is the same function: a `FitResult` can be called, like the solution of a differential equation that interpolates.

## With your own selection

Change the `points` calls (another fluid, a window of temperature and pressure, a list of references), the degrees or the equation itself (``B(T) = b_0 \exp(-b_1 \tau)`` is a one-line change of `tait_density`, and then of `tait_space`). The cache refreshes by itself when any of them changes. To use another solver, pass any optimizer of Optimization.jl as `optimizer`; `fit_parameters` chooses the automatic differentiation from what the solver needs (see its documentation). A standalone version without the documentation is in `dev/examples/tammann_tait.jl`.
