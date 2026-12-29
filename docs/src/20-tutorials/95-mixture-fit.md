```@meta
CurrentModule = ThermophysicalDB
```

# [Fitting the interaction parameter of a binary mixture](@id tutorial_mixture_fit)

**Goal**: an equation of state of a mixture needs, besides the parameters of each pure substance, a parameter for each pair of substances: the binary interaction parameter ``k_{12}``. This page fits it for methane + ethane, with the Peng-Robinson equation [Peng1976](@cite) and with PC-SAFT [Gross2001](@cite) of [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) [Walker2022](@cite), to the bubble points of the archive, and compares the result with the value that the parameter files of Clapeyron give. A last section shows, with carbon dioxide + methane, two things in the data of a mixture that stop a fit before it starts.

The steps are the ones of a fit of a pure substance (see [Fitting an equation of state to measurements](@ref tutorial_pcsaft_fit)): the data come from a selection of the archive, the model is a [`ClapeyronModel`](@ref), [`default_parameters`](@ref) declares what is fitted and [`fit_parameters`](@ref) runs the search. What changes is how a point of a mixture is placed in the model, which property of the model it is, and how the search is made.

```@setup mixture
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, Statistics
```

!!! note "The fit is shown, not run"
    The cell that fits (the plain code block) is not executed when the documentation is built: its results are kept in a cache file and refreshed when the code of the page, the experimental points or the version of Clapeyron, Optimization, OptimizationOptimJL or ForwardDiff change (see the note of [Fitting an equation of state to measurements](@ref tutorial_pcsaft_fit)). Everything else runs on every build. To run the fit yourself, copy the cell into a session where those packages are loaded.

## What the interaction parameter does

A cubic equation such as Peng-Robinson has, for each pure substance, an energy parameter ``a_i`` and a size parameter ``b_i``. The van der Waals one-fluid mixing rule makes one fluid of the mixture with

```math
a = \sum_i \sum_j x_i x_j a_{ij}, \qquad a_{ij} = (1 - k_{ij})\sqrt{a_i a_j}, \qquad b = \sum_i x_i b_i .
```

The geometric mean ``\sqrt{a_i a_j}`` is the London estimate of the attraction between two unlike molecules, and ``k_{ij}`` corrects it: a positive ``k_{ij}`` makes the unlike pairs attract less than the estimate, which raises the bubble pressure. PC-SAFT has the same correction on its dispersion energy, ``\varepsilon_{ij} = (1 - k_{ij})\sqrt{\varepsilon_i \varepsilon_j}``. The table of how ``k`` and ``l`` enter each family is in [Mixtures](@ref "Mixtures") of the manual.

The pure parameters are not fitted here: they come from the parameter files of Clapeyron, fitted by their authors to the vapour pressure and the liquid density of each substance. A mixture fit changes only what the pure substances cannot tell, the interaction between them.

## The data

ThermoML stores a bubble point of a mixture as the vapour pressure of the mixture, with the phase in which the source gives the composition (the liquid, for a bubble point). The selection is every such point of methane + ethane:

```@example mixture
db = database(progress = false)

v = points(
    db;
    component = ["methane", "ethane"],
    exact = true,
    match = :all,
    property = "Vapor or sublimation pressure",
)
t = table(v; mixture = true, composition = :mole_fraction)

# the mole fraction of methane, wherever methane sits in the system of each source
methane = component_inchikey("methane")
x_methane = [c == methane ? x1 : x2 for (c, x1, x2) in zip(t.compound1, t.x1, t.x2)]
T_data = t.temperature
p_data = t.value ./ 1000   # the archive gives the vapour pressure in kPa
[
    (; doi, points = count(==(doi), t.doi),
       temperature = extrema(T_data[t.doi .== doi]),
       x_methane = round.(extrema(x_methane[t.doi .== doi]); digits = 3),
       phase_of_composition = join(unique(t.xphase1[t.doi .== doi]), ", "))
    for doi in unique(t.doi)
]
```

Four articles, about two hundred bubble points from 93 K to 283 K, over the whole range of composition. `table(...; mixture = true)` adds the columns of a mixture: the InChIKey of each component (`compound1`, `compound2`) and the phase of its amount (`xphase1`, `xphase2`); `composition = :mole_fraction` converts every amount to mole fractions and completes the one that a binary source leaves implicit.

```@example mixture
fig = Figure(size = (720, 420))
ax = Axis(fig[1, 1]; xlabel = "mole fraction of methane in the liquid", ylabel = "bubble pressure (MPa)", yscale = log10)
sc = scatter!(ax, x_methane, p_data; color = T_data, colormap = :viridis, markersize = 7)
Colorbar(fig[1, 2], sc; label = "temperature (K)")
fig
```

## Placing the points in the model

A [`ClapeyronModel`](@ref) of two components is a model of their mixture, and the composition is one of its conditions: the bubble pressure is a function of the temperature and of the mole fractions ``z_1, z_2`` in the order of the model.

```julia
using Clapeyron
m = ClapeyronModel(PR, ["methane", "ethane"])
model_args(m, "Bubble pressure")   # (:temperature, :z1, :z2)
```

[`fit_data`](@ref) does the rest. It finds the components of each point by their InChIKey ([`component_inchikey`](@ref)), puts its mole fractions in the order of the model (methane first here, whatever the order of the source), and turns the vapour pressure into the property of the model that it is: a *bubble* pressure when the composition is the one of the liquid, a *dew* pressure when it is the one of the vapour ([`mixture_property`](@ref)). The groups of the data are named after those properties, so a selection with both kinds of points gives two groups, each with its own loss.

## Fitting

[`default_parameters`](@ref) of a mixture gives one parameter per pair, `k12`, starting at the value that the parameter files imply and bounded to ``[-0.9, 0.9]``. For methane + ethane the files of Clapeyron have no entry for the pair in either equation, so the cross terms come from the combining rule and the start is ``k_{12} = 0``.

The bubble pressure is solved at every point, by an iteration that matches the chemical potentials of the liquid and of the vapour. Two things follow from that.

- **The solver starts from the measured pressure.** From its own initial guess the solver of Clapeyron misses ordinary points (for methane + ethane, about one point in ten, between 3 MPa and 4 MPa at 230 K to 280 K), and a point without a value is lost to the fit. A fit has the measurement of each point, and the bubble pressure of a model that describes the point is close to it, so the solver starts there ([`evaluate_near!`](@ref)). The value is still the root of the model; only the start of the search changes. Without a measurement (an [`evaluate`](@ref) of the model) the default start is used, and the fugacity method of Clapeyron is tried when it fails.
- **The search goes without derivatives.** Carrying dual numbers through the solver costs about a thousand times more than a value (`differentiation_hint` is `:finite`), and its tolerance leaves a noise of about ``10^{-9}`` of the loss, which finite differences turn into noise of the gradient. BOBYQA [Powell2009](@cite), of NLopt, builds a quadratic model of the loss from its values alone, inside a trust region within the bounds, and is the solver recommended for the parameters of the pairs.

Two settings of the problem matter for a mixture. A point where the solver still finds no bubble point (close to the critical point of the mixture, or at a ``k_{12}`` far from the right one) gives `NaN`, which the loss counts as a deviation of `penalty` percent; the default, 1000 %, makes a single such point outweigh all the others and the loss jump each time a point gains or loses its solution, so the penalty is lowered to 10 %. And the Huber loss (``\delta = 1\,\%``) stops the points that are far off from counting quadratically.

The cell scans the loss over ``k_{12}``, fits with each equation and keeps the numbers that the page shows:

```julia
using Clapeyron, Optimization, OptimizationNLopt

k_scan = collect(-0.04:0.005:0.06)
equations = (PR = PR, PCSAFT = PCSAFT)
fits = map(equations) do equation
    model = ClapeyronModel(equation, ["methane", "ethane"])
    data = fit_data(v, model; split = (0.5, 0.25, 0.25), split_by = :stratified, seed = 1)
    defaults = default_parameters(model)
    problem = FitProblem(data, model, defaults.parameters; loss = HuberLoss(1.0), penalty = 10.0)

    profile = [objective(problem, [k]) for k in k_scan]
    result = fit_parameters(
        problem;
        optimizer = NLopt.LN_BOBYQA(),
        maxiters = 200,
    )

    # the deviations of every point, at the start and at the fitted k12
    group = only(data.groups)
    start = [first(defaults.parameters.k12)]
    deviations(θ) = only(fit_residuals(data, build_model(problem, θ)))
    validation(θ) = only(group_report(problem, θ; subset = :validation))
    (
        k_start = start[1],
        k_fit = result.θ[1],
        iterations = length(result.history),
        profile = profile,
        temperature = group.conditions[1],
        x_methane = group.conditions[2],
        reference = Float64.(group.reference),
        deviation_start = deviations(start),
        deviation_fit = deviations(result.θ),
        validation_start = [validation(start).mean_abs, validation(start).bias, validation(start).max_abs],
        validation_fit = [validation(result.θ).mean_abs, validation(result.θ).bias, validation(result.θ).max_abs],
    )
end
```

```@setup mixture
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/95-mixture-fit.md";
    key = "mixture-methane-ethane", block = 2, needle = "fit_parameters(",
    packages = (Main.DocsEosCache.FIT_PACKAGES..., "OptimizationNLopt", "Clapeyron"),
    inputs = (:T_data, :x_methane, :p_data),
    results = (k_scan = 1, fits = 1),
)
```

The fitted parameter of each equation, the evaluations of the loss that BOBYQA made and the deviations on the validation points (mean of the absolute values, mean with the sign, and the largest, all in percent):

```@example mixture
[
    (;
        equation,
        k12_start = fits[equation].k_start,
        k12_fit = round(fits[equation].k_fit; digits = 4),
        iterations = Int(fits[equation].iterations),
        mean_abs_start = round(fits[equation].validation_start[1]; digits = 2),
        mean_abs_fit = round(fits[equation].validation_fit[1]; digits = 2),
        bias_start = round(fits[equation].validation_start[2]; digits = 2),
        bias_fit = round(fits[equation].validation_fit[2]; digits = 2),
        max_abs_fit = round(fits[equation].validation_fit[3]; digits = 1),
        no_bubble_point = count(isnan, fits[equation].deviation_fit),
    )
    for equation in (:PR, :PCSAFT)
]
```

Methane and ethane are two alkanes of similar size, the London estimate of their attraction is almost right, and the fitted ``k_{12}`` is close to zero for both equations: what the fit removes is mostly the bias, the offset of the whole set of points. The last column counts the points (of all the subsets) without a bubble point at the fitted ``k_{12}``: started from the measured pressure, the solver finds every one.

## The loss as a function of the parameter

With one parameter, the loss can be drawn. The scan of the cell shows a single valley for each equation, with the minimum where the fit ended:

```@example mixture
fig = Figure(size = (720, 400))
ax = Axis(fig[1, 1]; xlabel = L"k_{12}", ylabel = "training loss")
for (equation, color) in ((:PR, :steelblue), (:PCSAFT, :darkorange))
    f = fits[equation]
    lines!(ax, k_scan, f.profile; color, label = string(equation))
    vlines!(ax, [f.k_fit]; color, linestyle = :dash)
end
axislegend(ax; position = :ct)
fig
```

Every point has its bubble point over the whole scan, and the valley is smooth. A loss where points gain or lose their bubble point has steps instead, by more than the whole loss of the other points with the default penalty of 1000 %, and a search can stop on one; a scan like this one, which costs one evaluation of the loss per value, is the cheap way to see where the minimum is (and whether the loss has steps) before fitting more than one parameter.

## Where the deviations are

The deviation of each point, before and after the fit, against the composition. The points of one article share a marker:

```@example mixture
fig = Figure(size = (760, 560))
markers = (:circle, :rect, :utriangle, :diamond)
for (row, equation) in enumerate((:PR, :PCSAFT))
    f = fits[equation]
    for (column, (label, d)) in enumerate((("k12 = 0", f.deviation_start), ("fitted k12", f.deviation_fit)))
        ax = Axis(
            fig[row, column];
            title = "$(equation), $(label)",
            xlabel = row == 2 ? "mole fraction of methane" : "",
            ylabel = column == 1 ? "deviation (%)" : "",
        )
        hlines!(ax, [0.0]; color = :gray)
        for r in unique(f.reference)
            s = f.reference .== r
            scatter!(ax, f.x_methane[s], d[s]; marker = markers[Int(r)], color = f.temperature[s],
                colorrange = extrema(f.temperature), colormap = :viridis, markersize = 6)
        end
        ylims!(ax, -30, 30)
    end
end
fig
```

Most points are within a few percent (the axis is cut at ±30 %), and the large deviations are of two kinds:

- at 93 K, the lowest temperature of the archive, close to the triple point of ethane, the bubble pressures are a few kPa and both equations give pressures well above them (PC-SAFT up to twice the measured value);
- two points of pure ethane, at 133 K and 173 K, deviate by 17 % to 54 % by the same amount with both equations and with any ``k_{12}`` (which does not act on a pure substance): the point, not the equation, is the suspect, and [`find_outliers`](@ref) is the tool to check;

A single ``k_{12}`` cannot fix any of them: it moves the whole surface of the bubble pressure. A ``k_{12}(T)`` or a selection that leaves out the lowest temperatures are the next steps when those points matter.

## When the data stop the fit: carbon dioxide + methane

Before a fit, look at the points of each source. The archive has two articles with the vapour pressures of carbon dioxide + methane between 230 K and 300 K:

```@example mixture
w = points(
    db;
    component = ["carbon dioxide", "methane"],
    exact = true,
    match = :all,
    property = "Vapor or sublimation pressure",
    temperature = (220, 305),
)
u = table(w; mixture = true, composition = :mole_fraction)
co2 = component_inchikey("carbon dioxide")
x_co2 = [c == co2 ? x1 : x2 for (c, x1, x2) in zip(u.compound1, u.x1, u.x2)]
[
    (; doi, phase_of_composition = xphase, points = count(s),
       temperature = extrema(u.temperature[s]),
       x_co2 = round.(extrema(x_co2[s]); digits = 3),
       pressure_MPa = round.(extrema(u.value[s]) ./ 1000; digits = 2))
    for doi in unique(u.doi) for xphase in unique(u.xphase1[u.doi .== doi])
    for s in [(u.doi .== doi) .& (u.xphase1 .== xphase)]
]
```

Two things stand out.

**An amount on the wrong component.** In one of the articles the mixture holds 2.5 % or 5.3 % of carbon dioxide, and the rest methane, at 278 K to 299 K. Methane is supercritical above 190.6 K: a liquid of 95 % methane cannot exist at those temperatures, and no equation finds a bubble point there. The pressures (5 MPa to 7 MPa) are the ones of a liquid rich in *carbon dioxide*: the amounts of the two components are swapped, in the source or in its transcription to ThermoML. Every point of that article gives `NaN`, and with the default penalty they would decide the fit alone. Such a source is left out of the selection (`points(...; doi = ...)` keeps the others), and [`find_outliers`](@ref) or a look at the table finds it.

**Two dew pressures at one temperature.** The other article measures two isopleths (40 % and 60 % of carbon dioxide) up to their critical points, with bubble and dew points. Near the critical point of a mixture the dew curve of one composition folds back: in the retrograde region one temperature has *two* dew pressures, and the article gives both. Clapeyron's dew-point solver returns the lower one by itself. A fit knows the measured pressure, and with it the side of the dew curve: raising the pressure makes a vapor less stable at the lower dew pressure and more stable at the upper one. A point of the upper side is solved again from its measured state, a dew temperature as well as a dew pressure. When the model has no upper root there, the point takes the estimate of that state, and is counted as estimated.

The fit itself runs as above; these are properties of the data, and the first look at a new mixture is the table of its sources, not the fit.

## What is next

The interaction parameters of an equation with a mixing rule are what this page fits. The empirical multiparameter equations of mixtures, GERG-2008 and EOS-CG, use a different scheme: reducing functions with four parameters per pair (``\beta_T, \gamma_T, \beta_v, \gamma_v``) and, for some pairs, a departure function. Fitting those, and adding a new fluid to such an equation, is not yet in the package.
