# The fit of the departure functions of the pairs of a multifluid model (the extension of Clapeyron
# does it): the result, and the documentation of the function.

"""
    DepartureFit

The result of [`fit_departure`](@ref):

- `spec`: the [`MultifluidSpec`](@ref) with the fitted departure functions in its pairs (origin
  `:fitted`); `model`, the [`ClapeyronModel`](@ref) with them.
- `pairs`: the fitted pairs, as the names of their components; `names`, the name of each
  coefficient (`:n3_12` is the third coefficient of the pair of the components 1 and 2).
- `θ`: the fitted coefficients, `start` those the fit started from, and `stderror` their standard
  errors (from the Jacobian at the end, with the variance of the residuals; `NaN` when the
  coefficients are not determined by the data).
- `losses`, `history` and `retcode`: those of the [`FitResult`](@ref): the loss of the training,
  validation and test points (`nothing` for a subset without points), the [`FitHistory`](@ref), and
  `:Success`, `:MaxIters`, `:Stalled` (no step lowers the loss), `:Stagnated` or `:EarlyStopped`.
- `points`: the number of fitted points; `unsolved`, how many of them the fitted model gives no
  value at (a bubble point that the solver does not find, which counts with its estimate or the
  penalty, as in [`fit_loss`](@ref)).
- `result`: the whole [`FitResult`](@ref). [`group_report`](@ref), [`balance_report`](@ref) and
  [`plot_history`](@ref) take the `DepartureFit` itself.
"""
struct DepartureFit{M,L<:NamedTuple,R<:FitResult}
    spec::MultifluidSpec
    model::M
    pairs::Vector{Tuple{String,String}}
    names::Vector{Symbol}
    θ::Vector{Float64}
    start::Vector{Float64}
    stderror::Vector{Float64}
    losses::L
    history::Union{Nothing,FitHistory}
    retcode::Symbol
    points::Int
    unsolved::Int
    result::R
end

build_model(f::DepartureFit) = f.model
group_report(f::DepartureFit; subset::Symbol = :train) = group_report(f.result; subset)
balance_report(f::DepartureFit) = balance_report(f.result)

function Base.show(io::IO, f::DepartureFit)
    pairs = join(("$a + $b" for (a, b) in f.pairs), ", ")
    print(
        io,
        "DepartureFit(",
        pairs,
        "; ",
        length(f.θ),
        " coefficients, ",
        f.points,
        " points, loss ",
        f.losses.train === nothing ? "-" : round(f.losses.train; sigdigits = 4),
        ", ",
        f.retcode,
        ")",
    )
end

"""
    departure_problem(data::FitData, spec::MultifluidSpec; pairs = all,
                      structure = :gerg2008_generalized, start = :auto, loss = HuberLoss(),
                      deviation = PropertyDeviations(), penalty = 10) -> FitProblem

The [`FitProblem`](@ref) of the coefficients of the departure functions of `pairs` of the multifluid
model of `spec` (with Clapeyron loaded): what [`fit_departure`](@ref) fits, with the same keywords. Its
parameters are the coefficients (`n1_12`, `n2_12`, ...), so every function of a fit takes it;
`fit_parameters(problem; backend = :least_squares)` fits them with their exact derivatives, and
[`with_fitted_pairs`](@ref) writes the result into a description.
"""
function departure_problem end

"""
    fit_departure(data::FitData, spec::MultifluidSpec; pairs = all, structure = :gerg2008_generalized,
                  start = :auto, loss = HuberLoss(), deviation = PropertyDeviations(), penalty = 10,
                  kwargs...) -> DepartureFit

Fit the coefficients of the departure functions of `pairs` of the multifluid model of `spec` (with
Clapeyron loaded) to `data`, made by [`fit_data`](@ref) for `ClapeyronModel(spec)`. The reducing
functions of the pairs (`beta` and `gamma`, see [`fit_pairs`](@ref)) and the pure fluids stay as
they are: fit those first. `pairs` are the pairs to fit, as the names of their two components (all
the pairs of the model by default); each gets a departure function of `structure` (see
[`MultifluidDeparture`](@ref)), which replaces the one of the base model, if it has one.

It is [`fit_parameters`](@ref) with the backend `:least_squares` on the problem of
[`departure_problem`](@ref), and the other keywords are those of that function: `balance`
(`:auto` by default, with `balance_ratio`, `balance_rounds`, `balance_damping`), `keep_best`, `patience`, `stagnation`,
`restarts`, `history`, `maxiters`, `tolerance`, `ridge`, `subset`, `callback` and `verbose`.

The residual Helmholtz energy is linear in the coefficients, so the fit is a Levenberg-Marquardt
(Gauss-Newton) least-squares search with the exact Jacobian: the derivative of each property in the
coefficients at the solved state, by the implicit function theorem (the volume at the measured
pressure, and the bubble and dew points from the equal chemical potentials and pressures of the two
phases), with no finite differences and no new solve for each coefficient. The loss is the one of
[`fit_loss`](@ref) with the same `loss` (`SquaredLoss` or `HuberLoss`), `deviation` and `penalty`,
plus `ridge / 2` times the squared distance of the coefficients from `start`, which keeps
coefficients that the data do not determine where they started.

`start` is `:auto` (the departure function that the description gives for the pair, if it has the
same exponents, and zero otherwise), `:zero`, `:generalized` (the coefficients of GERG-2008, as for
a pair of alkanes with `F = 1`) or a vector of all the coefficients, pair after pair.

The supported properties are the homogeneous ones of a mixture (densities, compressibility factor,
speed of sound, heat capacities, enthalpy, entropy, expansivity, compressibilities, Joule-Thomson
coefficient, excess enthalpy and volume, and those derived from them), the bubble and dew
pressures and temperatures with the composition of the other phase, the compositions of two phases of a
binary at a temperature and a pressure, the pressure, temperature and compositions of two liquids and a
vapor of a binary, and the tie lines of three components or more ([`tie_lines`](@ref)). The phases come
from the flash and the solvers of Clapeyron.

```julia
using Clapeyron
spec = MultifluidSpec(["methane", "propane"]; base = :GERG2008)
data = fit_data(points, ClapeyronModel(spec); split = (0.6, 0.2, 0.2))
fit = fit_departure(data, spec; ridge = 1e-3, keep_best = :validation)
fit.losses, fit.spec        # the fitted description: ClapeyronModel(fit.spec)
balance_report(fit)         # the weight of each property in each round
```
"""
function fit_departure end

"""
    MultifluidFit

The result of [`fit_multifluid`](@ref):

- `spec`: the fitted [`MultifluidSpec`](@ref) (`ClapeyronModel(fit.spec)` is the model).
- `pairs`: one entry for each pair of the model, `(; a, b, points, status, reducing, departure)`:
  the number of points of the binary, `status` (`:fitted`; `:few_points`, fewer than `min_points`,
  with the values that the description had; `:estimated`, the same for a pair that had none, see
  [`with_estimated_pairs`](@ref); `:kept`, a pair that was not asked for),
  and the results of the stages of the pair: the fits of its reducing functions (a vector of
  `FitResult`, empty when they are not fitted) and the [`DepartureFit`](@ref) of its departure
  function (`nothing` when it is not fitted).
- `joint`: the [`DepartureFit`](@ref) of all the fitted departure functions together, to the data of
  the binaries and of the mixtures of more components, or `nothing` (no such mixtures, or
  `joint = false`).
- `losses`: the loss of each pair `(before, after)` its fit, in the order of `pairs` (`NaN` for the
  pairs that were not fitted): that of the validation points, or of the training points when the
  split has none. The joint fit comes after them.
"""
struct MultifluidFit
    spec::MultifluidSpec
    pairs::Vector{
        NamedTuple{
            (:a, :b, :points, :status, :reducing, :departure),
            Tuple{String,String,Int,Symbol,Vector{Any},Any},
        },
    }
    joint::Any
    losses::Vector{Tuple{Float64,Float64}}
end

function Base.show(io::IO, f::MultifluidFit)
    fitted = count(p -> p.status === :fitted, f.pairs)
    print(
        io,
        "MultifluidFit(",
        length(f.spec.components),
        " components, ",
        fitted,
        " of ",
        length(f.pairs),
        " pairs fitted",
        f.joint === nothing ? "" : ", joint fit",
        ")",
    )
end

function Base.show(io::IO, ::MIME"text/plain", f::MultifluidFit)
    print(io, f)
    for (p, (before, after)) in zip(f.pairs, f.losses)
        print(io, "\n  ", rpad(p.a * " + " * p.b, 36), lpad(p.points, 6), " points, ")
        print(io, p.status)
        isnan(before) || print(io, ": loss ", short(before), " -> ", short(after))
    end
    return nothing
end

"""
    fit_multifluid(source, spec::MultifluidSpec; properties = ["Vapor or sublimation pressure",
                   "Mass density"], pairs = all, reducing = :auto, departure = true,
                   joint = true, estimate = :linear, min_points = 20, split = (0.5, 0.25, 0.25),
                   split_by = :stratified, seed = 1, loss = HuberLoss(1.0), penalty = 10.0,
                   ridge = 1e-3, structure = :gerg2008_generalized, maxiters = nothing,
                   data_options = (;), fit_options = (;), reducing_options = (;),
                   component_keys = nothing, log = nothing,
                   verbose = false) -> MultifluidFit

Fit the pairs of the multifluid model of `spec` (with Clapeyron loaded) to the data of `source` (a
database or a selection of it) of `properties`, pair by pair and then together:

1. For each pair whose binary has at least `min_points` points: its reducing functions,
   in two stages as in [the tutorial](@ref tutorial_multifluid_fit) (``\\beta_T`` and
   ``\\gamma_T`` to the phase equilibria, then the four parameters to all the data) by
   [`fit_pairs`](@ref); then, with `departure = true`, its departure function by
   [`fit_departure`](@ref) (`structure`, `ridge`). `reducing = :auto` fits the
   reducing functions of the pairs that have none (the pairs of a fluid that is new to the base
   model) and keeps those of the others; an optimizer of [`fit_parameters`](@ref) (`:robust`,
   `NLopt.LN_BOBYQA()`) fits them in every pair, and `nothing` in none.
2. The pairs without data get an estimate from their pure fluids (`estimate = :linear`, see
   [`with_estimated_pairs`](@ref); `nothing` leaves them at ``\\beta = \\gamma = 1``).
3. With `joint = true` and data of mixtures of three or more of the components, every fitted
   departure function again, together, to the data of the binaries and of those mixtures,
   starting from the fits of the pairs.

`pairs` limits the fit to some pairs (as the names of their components). The data of each stage
are made by [`fit_data`](@ref) with `split`, `split_by`, `seed` and the keywords of `data_options`
(`(; weights = :uncertainty, outliers = true)`); `loss` and `penalty` are those of every stage.
`fit_options` are keywords of [`fit_parameters`](@ref) for every stage, so that the balance of the
properties and the stopping rules are the same in all of them (`(; balance_rounds = 2, keep_best =
:validation, patience = 20)`), and `reducing_options` those of [`fit_pairs`](@ref) alone (`grid`,
`polish`, `maxiters`, the options of the solver), which win over `fit_options`. `maxiters` limits the
iterations of every stage; without it each one has its own limit (30 for a departure function, that
of [`fit_parameters`](@ref) for the reducing functions).

The result is always that of the fit, also when its loss is higher than that of the start: the `losses`
of the [`MultifluidFit`](@ref) have both, and `spec` is still the model before the fit. [`fit_model`](@ref)
has `reducing = :robust` by default. `component_keys` are the names or keys of the components in the source, when they are
not those of the model, and `log` is that of [`fit_parameters`](@ref).
"""
function fit_multifluid end
