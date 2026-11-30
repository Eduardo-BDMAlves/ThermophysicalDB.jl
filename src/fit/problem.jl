# The parameters of a fit and the problem that puts the data, the model and the parameters
# together. The optimizers (an extension) only see a plain vector of the free parameters, its
# bounds and the function `objective`.

"""
    ParameterSpace(; name = initial, name = (initial, lower, upper), ...)

The parameters of a model for a fit, in the order given: the initial value of each one, and its
bounds. A number is a parameter without bounds; a tuple `(initial, lower, upper)` has them
(`lower < upper`, and the initial value inside). `fixed` names the parameters that the fit does
not change (they stay at the initial value, and the optimizers do not see them), which is the
way to fit only some of them: fitting all the parameters of an equation of state to the density
of one liquid does not determine them (see the identifiability in the statistics of the fit).

    space = ParameterSpace(
        segment = (2.0, 1.0, 5.0),
        sigma = (3.5, 2.5, 4.5),
        epsilon = (180.0, 100.0, 400.0),
        epsilon_assoc = (2500.0, 1000.0, 4000.0);
        fixed = (:epsilon_assoc,),
    )

The names can also be made by a program, as a vector of pairs (the coefficients of a polynomial
whose degree the user chooses, say):
`ParameterSpace([Symbol("a", i) => (0.0, -1.0, 1.0) for i in 0:2]; fixed = ())`.

[`free_initial`](@ref), [`free_lower`](@ref) and [`free_upper`](@ref) give the vectors of the free
parameters, and [`parameter_values`](@ref) turns such a vector into a `NamedTuple` of all the
parameters, which is what the function that builds the model of a [`FitProblem`](@ref) receives.
"""
struct ParameterSpace{N,names}
    initial::NTuple{N,Float64}
    lower::NTuple{N,Float64}
    upper::NTuple{N,Float64}
    fixed::NTuple{N,Bool}
    # The position of each parameter among the free ones; 0 for a fixed one.
    free_index::NTuple{N,Int}
end

ParameterSpace(first::Pair, rest::Pair...; fixed = ()) =
    ParameterSpace([first, rest...]; fixed)

function ParameterSpace(pairs::AbstractVector{<:Pair}; fixed = ())
    names = Tuple(Symbol(first(p)) for p in pairs)
    allunique(names) ||
        throw(ArgumentError("the names of the parameters must be different"))
    return ParameterSpace(; fixed, NamedTuple{names}(Tuple(last(p) for p in pairs))...)
end

function ParameterSpace(; fixed = (), kwargs...)
    names = keys(kwargs)
    isempty(names) && throw(ArgumentError("a parameter space needs at least one parameter"))
    fixed_names = fixed isa Symbol ? (fixed,) : Tuple(Symbol.(fixed))
    for f in fixed_names
        f in names || throw(
            ArgumentError(
                "the fixed parameter $(repr(f)) is not one of $(join(repr.(names), ", "))",
            ),
        )
    end
    initial = Float64[]
    lower = Float64[]
    upper = Float64[]
    for (name, spec) in pairs(kwargs)
        x0, lo, hi = if spec isa Real
            Float64(spec), -Inf, Inf
        elseif spec isa Tuple && length(spec) == 3 && all(x -> x isa Real, spec)
            Float64.(spec)
        else
            throw(
                ArgumentError(
                    "the parameter $(repr(name)) is a number or a tuple (initial, lower, upper), got $(repr(spec))",
                ),
            )
        end
        isfinite(x0) ||
            throw(ArgumentError("the initial value of $(repr(name)) must be finite"))
        lo < hi || throw(
            ArgumentError("the bounds of $(repr(name)) need lower < upper, got ($lo, $hi)"),
        )
        lo <= x0 <= hi || throw(
            ArgumentError(
                "the initial value of $(repr(name)) is $x0, outside its bounds ($lo, $hi)",
            ),
        )
        push!(initial, x0)
        push!(lower, lo)
        push!(upper, hi)
    end
    is_fixed = Tuple(n in fixed_names for n in names)
    all(is_fixed) &&
        throw(ArgumentError("all the parameters are fixed: there is nothing to fit"))
    position = 0
    free_index = Tuple(is_fixed[i] ? 0 : (position += 1) for i in eachindex(names))
    N = length(names)
    return ParameterSpace{N,names}(
        Tuple(initial),
        Tuple(lower),
        Tuple(upper),
        is_fixed,
        free_index,
    )
end

parameter_names(::ParameterSpace{N,names}) where {N,names} = names

"""
    free_names(space) -> Tuple{Vararg{Symbol}}

The names of the parameters that the fit changes, in the order of the vector of
[`free_initial`](@ref).
"""
free_names(s::ParameterSpace) =
    Tuple(n for (n, f) in zip(parameter_names(s), s.fixed) if !f)

nfree(s::ParameterSpace) = count(!, s.fixed)

_free(values::NTuple, s::ParameterSpace) =
    collect(v for (v, f) in zip(values, s.fixed) if !f)

"""
    free_initial(space) -> Vector{Float64}

The initial values of the free parameters, as the vector that an optimizer starts from (the
order is that of [`free_names`](@ref)).
"""
free_initial(s::ParameterSpace) = _free(s.initial, s)

"""
    free_lower(space) -> Vector{Float64}

The lower bounds of the free parameters (`-Inf` for a parameter without a lower bound), in the
order of [`free_names`](@ref).
"""
free_lower(s::ParameterSpace) = _free(s.lower, s)

"""
    free_upper(space) -> Vector{Float64}

The upper bounds of the free parameters (`Inf` for a parameter without an upper bound), in the
order of [`free_names`](@ref).
"""
free_upper(s::ParameterSpace) = _free(s.upper, s)

"""
    parameter_values(space, θ) -> NamedTuple

All the parameters as a `NamedTuple`: the values of the vector `θ` of the free parameters, and
the initial value for the fixed ones. The element type of the result is the one of `θ` (a dual
number when the loss is differentiated).
"""
function parameter_values(
    s::ParameterSpace{N,names},
    θ::AbstractVector{T},
) where {N,names,T<:Real}
    length(θ) == nfree(s) || throw(
        DimensionMismatch(
            "the vector has $(length(θ)) values and there are $(nfree(s)) free parameters",
        ),
    )
    values =
        ntuple(i -> s.free_index[i] == 0 ? T(s.initial[i]) : θ[s.free_index[i]], Val(N))
    return NamedTuple{names}(values)
end

function Base.show(io::IO, s::ParameterSpace)
    print(io, "ParameterSpace(")
    for (i, n) in enumerate(parameter_names(s))
        i > 1 && print(io, ", ")
        print(io, n, " = ", s.initial[i])
        isfinite(s.lower[i]) || isfinite(s.upper[i]) ?
        print(io, " in [", s.lower[i], ", ", s.upper[i], "]") : nothing
        s.fixed[i] && print(io, " (fixed)")
    end
    print(io, ")")
end

"""
    FitProblem(data, build, space; loss = SquaredLoss(), deviation = DeviationSpec(),
               penalty = 1e3)

A fit: the points ([`fit_data`](@ref)), the function `build` that makes a model from the
parameters, and the parameters ([`ParameterSpace`](@ref)). `build(p)` receives a `NamedTuple` with
every parameter (see [`parameter_values`](@ref)) and returns an [`AbstractModel`](@ref); it must
accept numbers of any element type, because the optimizers differentiate through it with dual
numbers. For a model that keeps its parameters in arrays, build the arrays with the element type
of the parameters (`[p.segment]`, not `Float64[...]`).

[`objective`](@ref) is the loss that an optimizer minimizes, on the training points by default.
"""
struct FitProblem{B,L<:AbstractLoss,S<:ParameterSpace}
    data::FitData
    build::B
    space::S
    loss::L
    deviation::DeviationSpec
    penalty::Float64
end

FitProblem(
    data::FitData,
    build,
    space::ParameterSpace;
    loss::AbstractLoss = SquaredLoss(),
    deviation::DeviationSpec = DeviationSpec(),
    penalty::Real = 1.0e3,
) = FitProblem(data, build, space, loss, deviation, Float64(penalty))

function Base.show(io::IO, p::FitProblem)
    print(io, "FitProblem(", p.data, "; ", p.space, ")")
end

"""
    build_model(problem, θ) -> AbstractModel

The model that `problem` builds for the free parameters `θ`.
"""
function build_model(p::FitProblem, θ::AbstractVector{<:Real})
    m = p.build(parameter_values(p.space, θ))
    m isa AbstractModel || throw(
        ArgumentError(
            "the function that builds the model returned a $(typeof(m)), not an AbstractModel",
        ),
    )
    return m
end

"""
    objective(problem, θ; subset = :train) -> Real

The loss of the model of the free parameters `θ` on the points of `subset` (see
[`fit_loss`](@ref)); the element type of the result is the one of `θ`. This is the function that
the optimizers minimize; the validation and the test are evaluated with `subset = :validation`
and `:test`.
"""
function objective(
    p::FitProblem,
    θ::AbstractVector{T};
    subset::Symbol = :train,
) where {T<:Real}
    return fit_loss(
        p.data,
        build_model(p, θ);
        loss = p.loss,
        subset,
        deviation = p.deviation,
        penalty = p.penalty,
        T,
    )
end

"""
    subset_losses(problem, θ) -> NamedTuple

The loss of the parameters `θ` in the training, validation and test points, `(; train,
validation, test)`; `nothing` for a subset without points.
"""
function subset_losses(p::FitProblem, θ::AbstractVector{<:Real})
    value(s) = npoints(p.data, s) == 0 ? nothing : objective(p, θ; subset = s)
    return (; train = value(:train), validation = value(:validation), test = value(:test))
end

# ----------------------------------------------------------------------------------
# The result of a fit and the function that runs it (the optimizers are in an extension)
# ----------------------------------------------------------------------------------

"""
    FitResult

What [`fit_parameters`](@ref) returns: the `problem`, the vector `θ` of the free parameters, the
`parameters` as a `NamedTuple` (the fixed ones included), the `losses` of the training,
validation and test points (`nothing` for a subset without points), the `retcode` of the
optimizer (a `Symbol`, `:Success` when it converged) and the `solution` that the optimizer
returned. [`build_model`](@ref) of the problem and `θ` gives the fitted model.
"""
struct FitResult{P<:FitProblem,N<:NamedTuple,L<:NamedTuple}
    problem::P
    θ::Vector{Float64}
    parameters::N
    losses::L
    retcode::Symbol
    solution::Any
end

function FitResult(problem::FitProblem, θ::AbstractVector, retcode::Symbol, solution)
    θ = Vector{Float64}(θ)
    return FitResult(
        problem,
        θ,
        parameter_values(problem.space, θ),
        subset_losses(problem, θ),
        retcode,
        solution,
    )
end

"""
    build_model(result) -> AbstractModel

The fitted model of a [`FitResult`](@ref).
"""
build_model(r::FitResult) = build_model(r.problem, r.θ)

function Base.show(io::IO, ::MIME"text/plain", r::FitResult)
    println(io, "FitResult (", r.retcode, ")")
    for (name, value) in pairs(r.parameters)
        println(io, "  ", rpad(name, 14), " = ", value)
    end
    print(io, "  loss: ")
    print(io, join(("$k = $(v)" for (k, v) in pairs(r.losses) if v !== nothing), ", "))
end

Base.show(io::IO, r::FitResult) =
    print(io, "FitResult(", r.retcode, ", ", r.parameters, ")")

"""
    point_loss(problem) -> Function

The loss of one point as a function `(calculated, measured) -> loss` of the values in SI: the
deviation of [`FitProblem`](@ref)`.deviation`, the loss of the problem, and the `penalty` for a
value that the model does not give (`NaN`). It is what [`objective`](@ref) adds up point by
point, in the form that the estimation of other packages (the `EstimationData` of Clapeyron)
takes, so that a backend that is not ours minimizes the same function.
"""
function point_loss(p::FitProblem)
    spec, loss, penalty = p.deviation, p.loss, p.penalty
    factor = unit_factor(spec)
    return function (calculated, measured)
        r =
            factor *
            deviation_value(spec.kind, measured, calculated, spec.alpha, spec.epsilon)
        spec.absolute_value && (r = abs(r))
        return loss_value(loss, isnan(r) ? penalty : r)
    end
end

"""
    fit_parameters(problem; backend = :optimization, kwargs...) -> FitResult

Fit the free parameters of `problem` ([`FitProblem`](@ref)) by minimizing [`objective`](@ref).
`backend` chooses who runs the minimization; the problem, the parameters, the bounds, the split
of the data and the [`FitResult`](@ref) are the same for all of them, and the other keywords
are those of the backend:

  - `:optimization` (default): a solver of [Optimization.jl](https://docs.sciml.ai/Optimization/stable/)
    with automatic differentiation through the whole model; loaded with `using Optimization`.
    Keywords: `optimizer`, `ad`, `subset`, `bounds`, `initial`, `maxiters` and the ones of
    `Optimization.solve`.
  - `:clapeyron`: the estimation of Clapeyron.jl (`EstimationData`, `EstimationProblem`) for a
    problem of a [`ClapeyronModel`](@ref), with a solver of your choice and no Optimization.jl;
    loaded with `using Clapeyron`. Keywords: `solver`, `subset`, `bounds`, `initial`.

# The `:optimization` backend

`optimizer` is a solver of Optimization.jl (`using OptimizationOptimJL` for `LBFGS()`, `BFGS()`,
`IPNewton()`, `Newton()`, `NelderMead()`, ...; `OptimizationBBO` and `OptimizationMetaheuristics`
for the heuristic ones).

`ad` is the automatic differentiation through the whole model. With `ad = :auto` (default) it
follows from what the solver requires: none for a derivative-free solver, `AutoForwardDiff()`
(needs `using ForwardDiff`) for a solver of gradient, and for a solver that needs the Hessian
(`Newton()`, `NewtonTrustRegion()`, `IPNewton()`) a second-order type, forward over forward
(`DifferentiationInterface.SecondOrder(AutoForwardDiff(), AutoForwardDiff())`). A first-order type
given as `ad` is wrapped the same way when the solver needs the Hessian; a second-order type
(for example forward over reverse, for many parameters) is used as it is; `ad = nothing` uses
no differentiation. `bounds = false` leaves the bounds of the [`ParameterSpace`](@ref) out,
which the derivative-free `NelderMead()` and the plain `Newton()` need. `initial` replaces the
initial values of the free parameters; other keywords go to `Optimization.solve`.

# The `:clapeyron` backend

`solver(f, x0, lower, upper)` is a function of yours that minimizes `f` (a function of the vector
of the free parameters that returns a number) from `x0` inside the bounds, and returns the vector
of the parameters that it found; with any package that you like:

    solver = (f, x0, lower, upper) -> Optim.minimizer(Optim.optimize(f, lower, upper, x0, Optim.Fminbox(Optim.NelderMead())))

The loss is the one of the problem, so the result is comparable with the one of the other
backend; this one has no automatic differentiation (the loss goes through Clapeyron in
`Float64`).
"""
function fit_parameters(problem::FitProblem; backend::Symbol = :optimization, kwargs...)
    return fit_backend(Val(backend), problem; kwargs...)
end

"""
    fit_backend(Val(name), problem; kwargs...) -> FitResult

The method that a backend of [`fit_parameters`](@ref) adds for its `name` (a package extension).
"""
function fit_backend(::Val{B}, ::FitProblem; kwargs...) where {B}
    hint = if B === :optimization
        " (load it with `using Optimization`, and a solver package such as `using OptimizationOptimJL`)"
    elseif B === :clapeyron
        " (load it with `using Clapeyron`)"
    else
        ""
    end
    throw(
        ArgumentError(
            "the backend $(repr(B)) of the fit is not available$hint; the backends are :optimization and :clapeyron",
        ),
    )
end
