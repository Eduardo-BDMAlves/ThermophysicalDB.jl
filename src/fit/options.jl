# Options of the fits: one struct per kind of fit, with the options of that kind only.
#
# A fit has many choices (the solver, the loss, the constraints, the report...). Instead of a long list of
# keywords on every function, each kind of fit has an immutable struct of options with typed fields and
# defaults, checked once when it is made. The functions keep their keywords: they build the struct from
# them, so that `fit_helmholtz(...; ridge = 1e-9)` and `fit_helmholtz(...; options = opts)` are the same.
#
# Every options struct is an `AbstractFitOptions`, which gives it `update_options` (a copy with changes), `to_dict`,
# `from_dict`, `write_options` and `read_options` (TOML, standard library) and a readable `show`. The
# options of a result are kept in it, so a fit can be repeated or audited from them.

"""
    AbstractFitOptions

Supertype of the option structs of the fits ([`HelmholtzOptions`](@ref), [`ParametersOptions`](@ref),
[`DataOptions`](@ref), [`ReportOptions`](@ref) and the groups inside them). All are made with keywords,
`HelmholtzOptions(ridge = 1e-9)`, changed with [`update_options`](@ref) and saved with [`write_options`](@ref).
"""
abstract type AbstractFitOptions end

# ---- checks of the values --------------------------------------------------------------------------

function check_choice(options::Symbol, name::Symbol, value, choices)
    value in choices || throw(
        ArgumentError(
            "`$name` of $options is $(join(repr.(choices), ", ", " or ")), got $(repr(value))",
        ),
    )
    return value
end

function check_positive(options::Symbol, name::Symbol, value; strict::Bool = true)
    ok = strict ? value > 0 : value >= 0
    ok || throw(
        ArgumentError(
            "`$name` of $options must be $(strict ? "positive" : "not negative"), got $value",
        ),
    )
    return value
end

Base.:(==)(a::T, b::T) where {T<:AbstractFitOptions} =
    all(getfield(a, n) == getfield(b, n) for n in fieldnames(T))
Base.hash(a::T, h::UInt) where {T<:AbstractFitOptions} =
    hash(T, foldl((h, n) -> hash(getfield(a, n), h), fieldnames(T); init = h))

# ---- update, dictionaries and TOML -----------------------------------------------------------------

"""
    update_options(options; changes...) -> options

A copy of `options` with the fields in `changes` replaced (the struct is immutable). An option that the
struct does not have is an error that lists the ones it has. Nested options can be given as a struct or
changed through their own `update_options`:

```julia
opts = HelmholtzOptions()
opts = update_options(opts; solver = update_options(opts.solver; ridge = 1e-9))
```
"""
function update_options(o::T; changes...) where {T<:AbstractFitOptions}
    names = fieldnames(T)
    bad = [k for k in keys(changes) if !(k in names)]
    isempty(bad) || throw(
        ArgumentError(
            "`$(nameof(T))` has no option $(join(repr.(bad), ", ")); its options are $(join(names, ", "))",
        ),
    )
    return T(; (n => getfield(o, n) for n in names)..., changes...)
end

"""
    to_dict(options) -> Dict{String,Any}

The options as a dictionary of what TOML holds (numbers, text, booleans, lists and tables): nested options
become tables, symbols become text and an option that is `nothing` is left out. A value that TOML cannot
hold (a function, an optimizer) is an error: those belong to the call, not to the options.
"""
function to_dict(o::T) where {T<:AbstractFitOptions}
    d = Dict{String,Any}()
    for n in fieldnames(T)
        v = getfield(o, n)
        v === nothing && continue
        d[String(n)] = option_value(T, n, v)
    end
    return d
end

option_value(T, n, v::AbstractFitOptions) = to_dict(v)
option_value(T, n, v::Symbol) = String(v)
option_value(T, n, v::Union{Bool,Integer,AbstractFloat,AbstractString}) = v
option_value(T, n, v::Tuple) = Any[option_value(T, n, x) for x in v]
option_value(T, n, v::AbstractVector) = Any[option_value(T, n, x) for x in v]
function option_value(T, n, v::NamedTuple)
    return Dict{String,Any}(String(k) => option_value(T, n, x) for (k, x) in pairs(v))
end
function option_value(T, n, v)
    throw(
        ArgumentError(
            "the option `$n` of $(nameof(T)) holds a $(typeof(v)), which cannot be saved; " *
            "pass it to the function instead of the options",
        ),
    )
end

"""
    from_dict(T, dict) -> T

The options of type `T` from a dictionary like the one of [`to_dict`](@ref) (what `TOML.parsefile` gives).
Options that are not in `dict` keep their default.
"""
function from_dict(::Type{T}, d::AbstractDict) where {T<:AbstractFitOptions}
    names, types = fieldnames(T), fieldtypes(T)
    changes = Pair{Symbol,Any}[]
    for (k, v) in d
        s = Symbol(k)
        i = findfirst(==(s), names)
        i === nothing && throw(
            ArgumentError(
                "`$(nameof(T))` has no option $(repr(k)); its options are $(join(names, ", "))",
            ),
        )
        push!(changes, s => option_from(types[i], v))
    end
    return T(; changes...)
end

option_from(::Type{T}, v::AbstractDict) where {T<:AbstractFitOptions} = from_dict(T, v)
option_from(::Type{Symbol}, v) = Symbol(v)
option_from(::Type{Bool}, v) = Bool(v)
option_from(::Type{<:Integer}, v) = Int(v)
option_from(::Type{<:AbstractFloat}, v) = Float64(v)
option_from(::Type{<:Tuple}, v) = Tuple(v)
option_from(::Type{<:NamedTuple}, v::AbstractDict) = NamedTuple(
    Symbol(k) => (x isa AbstractDict ? option_from(NamedTuple, x) : x) for (k, x) in v
)
option_from(::Type{Vector{T}}, v) where {T} = T[option_from(T, x) for x in v]
option_from(::Type{Any}, v::AbstractDict) = option_from(NamedTuple, v)
option_from(::Type{Any}, v) = v
option_from(T::Type, v) = T isa Union ? option_from_union(T, v) : convert(T, v)
function option_from_union(U::Union, v)
    members = filter(!=(Nothing), Base.uniontypes(U))
    # a text is a Symbol where the union has one; a number a number
    if v isa AbstractString && Symbol in members
        return Symbol(v)
    end
    for M in members
        M === Symbol && continue
        try
            return option_from(M, v)
        catch
        end
    end
    throw(ArgumentError("cannot read $(repr(v)) as $U"))
end

"""
    write_options(path, options)

Save the options in a TOML file; [`read_options`](@ref) reads them back. The file is what a paper or an
audit needs to repeat the fit.
"""
function write_options(path::AbstractString, o::AbstractFitOptions)
    open(path, "w") do io
        TOML.print(io, to_dict(o))
    end
    return path
end

"""
    read_options(T, path) -> T

Read the options of type `T` from a TOML file that [`write_options`](@ref) wrote
(`read_options(HelmholtzOptions, "fit.toml")`).
"""
read_options(::Type{T}, path::AbstractString) where {T<:AbstractFitOptions} =
    from_dict(T, TOML.parsefile(path))

function Base.show(io::IO, ::MIME"text/plain", o::T) where {T<:AbstractFitOptions}
    print(io, nameof(T), ":")
    for n in fieldnames(T)
        v = getfield(o, n)
        if v isa AbstractFitOptions
            print(io, "\n  ", n, ": ")
            lines = split(sprint(show, MIME("text/plain"), v), '\n')
            print(io, lines[1])
            for l in lines[2:end]
                print(io, "\n  ", l)
            end
        else
            print(io, "\n  ", n, " = ", repr(v))
        end
    end
end

Base.show(io::IO, o::T) where {T<:AbstractFitOptions} = print(
    io,
    nameof(T),
    "(",
    join((string(n, " = ", repr(getfield(o, n))) for n in fieldnames(T)), ", "),
    ")",
)

# ---- data -------------------------------------------------------------------------------------------

"""
    DataOptions(; split, split_by, seed, shuffle, group_weights, disputed, weights, missing_uncertainty,
                  uncertainty_floor, weight_ratio)

The options of [`fit_data`](@ref) that are not the source, the model or the property: how the points are
split into training, validation and test (`split = (0.7, 0.15, 0.15)`, by `:stratified` or by `:reference`,
with `seed`), how they are weighted and what to do with the ones without uncertainty. The names and meaning
are those of `fit_data`; `fit_data(source, model, options; ...)` takes the struct.

The three subsets have roles: the **training** points are fitted, the **validation** points guide the fit
(early stopping, restarts, the choice of the structure) and the **test** points are only used in the final
report, so that the number there is not tuned by the fit.
"""
Base.@kwdef struct DataOptions <: AbstractFitOptions
    split::NTuple{3,Float64} = (0.7, 0.15, 0.15)
    split_by::Symbol = :stratified
    seed::Int = 1
    shuffle::Bool = true
    group_weights::Symbol = :mean
    disputed::Symbol = :keep
    weights::Symbol = :equal
    missing_uncertainty::Union{Symbol,Float64} = :median
    uncertainty_floor::Float64 = 1.0e-4
    weight_ratio::Float64 = 100.0
    function DataOptions(
        split,
        split_by,
        seed,
        shuffle,
        group_weights,
        disputed,
        weights,
        missing_uncertainty,
        uncertainty_floor,
        weight_ratio,
    )
        all(>=(0), split) && sum(split) > 0 || throw(
            ArgumentError(
                "`split` of DataOptions is three shares that are not negative and not all zero, got $split",
            ),
        )
        check_choice(:DataOptions, :split_by, split_by, (:stratified, :reference))
        check_choice(:DataOptions, :disputed, disputed, (:keep, :drop))
        check_choice(:DataOptions, :weights, weights, (:equal, :uncertainty))
        check_choice(:DataOptions, :group_weights, group_weights, (:mean, :sum))
        missing_uncertainty isa Symbol && check_choice(
            :DataOptions,
            :missing_uncertainty,
            missing_uncertainty,
            (:median, :drop),
        )
        check_positive(:DataOptions, :uncertainty_floor, uncertainty_floor)
        weight_ratio >= 1 || throw(
            ArgumentError(
                "`weight_ratio` of DataOptions must be at least 1, got $weight_ratio",
            ),
        )
        return new(
            split,
            split_by,
            seed,
            shuffle,
            group_weights,
            disputed,
            weights,
            missing_uncertainty,
            uncertainty_floor,
            weight_ratio,
        )
    end
end

"""
    fit_data(source, model, options::DataOptions; property, outliers, kwargs...)

[`fit_data`](@ref) with the options in a [`DataOptions`](@ref); the keywords that are not options (the
property, the outlier screening, the filters of the source) go as in the other method.
"""
function fit_data(source, model::AbstractModel, o::DataOptions; kwargs...)
    return fit_data(
        source,
        model;
        split = o.split,
        split_by = o.split_by,
        seed = o.seed,
        shuffle = o.shuffle,
        group_weights = o.group_weights,
        disputed = o.disputed,
        weights = o.weights,
        missing_uncertainty = o.missing_uncertainty,
        uncertainty_floor = o.uncertainty_floor,
        weight_ratio = o.weight_ratio,
        kwargs...,
    )
end

# ---- fit of parameters -------------------------------------------------------------------------------

"""
    ParametersOptions(; backend, balance, balance_ratio, balance_rounds, balance_damping, warn_bounds,
                        subset, bounds, maxiters, history, keep_best, patience, stagnation, restarts,
                        backend_options)

The options of [`fit_parameters`](@ref). `keep_best = :validation` and `patience` use the validation points
to stop early; `stagnation` and `restarts` restart a search that is stuck. What a backend takes that has no
field here (the `optimizer`, `ad`, `fallback`, `callback`, `initial`) goes in `backend_options`, a
`NamedTuple`, which is not saved to a file (an optimizer is code, not a setting).
"""
Base.@kwdef struct ParametersOptions <: AbstractFitOptions
    backend::Symbol = :optimization
    balance::Symbol = :auto
    balance_ratio::Union{Symbol,Float64} = :auto
    balance_rounds::Int = 3
    balance_damping::Float64 = 0.5
    warn_bounds::Bool = true
    subset::Symbol = :train
    bounds::Bool = true
    maxiters::Int = 1000
    history::Symbol = :auto
    keep_best::Symbol = :final
    patience::Union{Nothing,Int} = nothing
    stagnation::Union{Nothing,NamedTuple} = nothing
    restarts::Int = 0
    backend_options::NamedTuple = NamedTuple()
    function ParametersOptions(
        backend,
        balance,
        balance_ratio,
        balance_rounds,
        balance_damping,
        warn_bounds,
        subset,
        bounds,
        maxiters,
        history,
        keep_best,
        patience,
        stagnation,
        restarts,
        backend_options,
    )
        check_choice(:ParametersOptions, :balance, balance, (:none, :auto))
        check_choice(
            :ParametersOptions,
            :subset,
            subset,
            (:train, :validation, :test, :all),
        )
        check_choice(:ParametersOptions, :keep_best, keep_best, (:final, :validation))
        balance_rounds >= 1 ||
            throw(ArgumentError("`balance_rounds` of ParametersOptions must be at least 1"))
        0 < balance_damping <= 1 ||
            throw(ArgumentError("`balance_damping` of ParametersOptions is in (0, 1]"))
        check_positive(:ParametersOptions, :maxiters, maxiters)
        check_positive(:ParametersOptions, :restarts, restarts; strict = false)
        patience === nothing || check_positive(:ParametersOptions, :patience, patience)
        stagnation === nothing || check_stagnation(stagnation)
        return new(
            backend,
            balance,
            balance_ratio,
            balance_rounds,
            balance_damping,
            warn_bounds,
            subset,
            bounds,
            maxiters,
            history,
            keep_best,
            patience,
            stagnation,
            restarts,
            backend_options,
        )
    end
end

# The keywords that a backend takes: the ones of this package all of them, the others the common ones.
function backend_keywords(o::ParametersOptions)
    common = (; subset = o.subset, bounds = o.bounds)
    if o.backend in (:optimization, :least_squares)
        return merge(
            common,
            (;
                maxiters = o.maxiters,
                history = o.history,
                keep_best = o.keep_best,
                patience = o.patience,
                stagnation = o.stagnation,
                restarts = o.restarts,
            ),
            o.backend_options,
        )
    end
    return merge(common, o.backend_options)
end

"""
    fit_parameters(problem, options::ParametersOptions; kwargs...)

[`fit_parameters`](@ref) with the options in a [`ParametersOptions`](@ref); `kwargs` add to or replace
the ones that the struct gives (the same keywords as the other method).
"""
function fit_parameters(problem::FitProblem, o::ParametersOptions; kwargs...)
    return fit_parameters(
        problem;
        backend = o.backend,
        balance = o.balance,
        balance_ratio = o.balance_ratio,
        balance_rounds = o.balance_rounds,
        balance_damping = o.balance_damping,
        warn_bounds = o.warn_bounds,
        backend_keywords(o)...,
        kwargs...,
    )
end

# ---- empirical Helmholtz equations ---------------------------------------------------------------------

"""
    SolverOptions(; subset, ridge, iterations, tolerance, default_uncertainty, ridge_to)

The numerical options of [`fit_helmholtz`](@ref): the `subset` of the data that is fitted, the relative
`ridge` of the least-squares step, the iteration budget and the relative `tolerance` of the sum of squares,
and the relative uncertainty assumed for the points that have none. The ridge draws the coefficients that the
data do not determine to zero (`ridge_to = :zero`) or to those of the start (`:start`, for a start that is a
published equation, with a `ridge` near `1e-4`).
"""
Base.@kwdef struct SolverOptions <: AbstractFitOptions
    subset::Symbol = :train
    ridge::Float64 = 1.0e-10
    iterations::Int = 30
    tolerance::Float64 = 1.0e-8
    default_uncertainty::Float64 = 1.0e-3
    ridge_to::Symbol = :zero
    function SolverOptions(
        subset,
        ridge,
        iterations,
        tolerance,
        default_uncertainty,
        ridge_to,
    )
        check_choice(:SolverOptions, :subset, subset, (:train, :validation, :test, :all))
        check_positive(:SolverOptions, :ridge, ridge; strict = false)
        check_positive(:SolverOptions, :iterations, iterations)
        check_positive(:SolverOptions, :tolerance, tolerance)
        check_positive(:SolverOptions, :default_uncertainty, default_uncertainty)
        check_choice(:SolverOptions, :ridge_to, ridge_to, (:zero, :start))
        return new(subset, ridge, iterations, tolerance, default_uncertainty, ridge_to)
    end
end

"""
    RobustOptions(; loss, threshold, warmup, trim)

How [`fit_helmholtz`](@ref) weighs the rows against gross errors: the `loss` (`:tukey`, `:cauchy`, `:huber`
or `:none`), its `threshold` (`nothing` takes the usual constant of the loss: 4.685, 2.385, 1.345), the
`warmup` trimmed updates of the redescending losses and the fraction `trim` they keep.
"""
Base.@kwdef struct RobustOptions <: AbstractFitOptions
    loss::Symbol = :tukey
    threshold::Union{Nothing,Float64} = nothing
    warmup::Int = 4
    trim::Float64 = 0.8
    function RobustOptions(loss, threshold, warmup, trim)
        check_choice(:RobustOptions, :loss, loss, (:none, :huber, :cauchy, :tukey))
        threshold === nothing || check_positive(:RobustOptions, :threshold, threshold)
        check_positive(:RobustOptions, :warmup, warmup; strict = false)
        0 < trim <= 1 ||
            throw(ArgumentError("`trim` of RobustOptions is in (0, 1], got $trim"))
        return new(loss, threshold, warmup, trim)
    end
end

robust_threshold(o::RobustOptions) =
    o.threshold !== nothing ? o.threshold :
    o.loss === :cauchy ? 2.385 : o.loss === :tukey ? 4.685 : 1.345

"""
    SaturationOptions(; enabled, initial_weight, weight_ratio, extra_iterations, retry, retry_threshold, from_start)

Vapor pressures and saturated densities in [`fit_helmholtz`](@ref): `enabled = false` leaves those rows
out. They come in after the other rows have converged, with a weight that starts at `initial_weight` and is
multiplied by `weight_ratio` each iteration up to 1 (a continuation, because the rows are strongly nonlinear
in the coefficients), and the budget grows by `extra_iterations`.

The continuation can still end on a poor solution: the saturation line of the equation jumps between
solutions for small changes of the coefficients, and a change of rounding (another processor, another BLAS
kernel) is enough to land on one where the rest of the data is far worse. With `retry = true`, the
reduced chi-square of the rows that are not saturation rows is compared before the saturation rows come in
and at the end; when it grew by more than `retry_threshold` times (against at least 1, the uncertainty of the
data), the fit is made again with a gentler continuation (`initial_weight / 10`, `sqrt(weight_ratio)`, twice
the `extra_iterations`), the one of lower training cost is kept and a warning says so.

`from_start = true` has them in the fit from the first iteration, with their whole weight. It is for a start that
already describes the saturation line (a published equation): without those rows, the first iterations could
lose that line. [`fit_model`](@ref) sets it for a fluid that has an equation.
"""
Base.@kwdef struct SaturationOptions <: AbstractFitOptions
    enabled::Bool = true
    initial_weight::Float64 = 1.0e-3
    weight_ratio::Float64 = 3.0
    extra_iterations::Int = 30
    retry::Bool = true
    retry_threshold::Float64 = 10.0
    from_start::Bool = false
    function SaturationOptions(
        enabled,
        initial_weight,
        weight_ratio,
        extra_iterations,
        retry,
        retry_threshold,
        from_start,
    )
        0 < initial_weight <= 1 ||
            throw(ArgumentError("`initial_weight` of SaturationOptions is in (0, 1]"))
        weight_ratio > 1 ||
            throw(ArgumentError("`weight_ratio` of SaturationOptions must exceed 1"))
        check_positive(
            :SaturationOptions,
            :extra_iterations,
            extra_iterations;
            strict = false,
        )
        retry_threshold > 1 ||
            throw(ArgumentError("`retry_threshold` of SaturationOptions must exceed 1"))
        return new(
            enabled,
            initial_weight,
            weight_ratio,
            extra_iterations,
            retry,
            retry_threshold,
            from_start,
        )
    end
end

"""
    IdealOptions(; mode, exponents)

The ideal part of [`fit_helmholtz`](@ref): `mode = :fixed` keeps the template's, `:fit` fits `c0` and the
amplitudes of the Planck-Einstein terms at the `exponents` (`nothing`: those of the template).
"""
Base.@kwdef struct IdealOptions <: AbstractFitOptions
    mode::Symbol = :fixed
    exponents::Union{Nothing,Vector{Float64}} = nothing
    function IdealOptions(mode, exponents)
        check_choice(:IdealOptions, :mode, mode, (:fixed, :fit))
        return new(mode, exponents)
    end
end

# The fields of a NamedTuple in alphabetical order: a TOML table has none, and the code reads them by name.
sorted_fields(nt::NamedTuple) =
    (ks = Tuple(sort!(collect(keys(nt)))); NamedTuple{ks}(map(k -> nt[k], ks)))
sorted_fields(x) = x

normalize_fixed(::Nothing) = nothing
normalize_fixed(f::Union{Symbol,Integer}) = Union{Int,Symbol}[f]
normalize_fixed(f::Union{AbstractVector,Tuple}) =
    Union{Int,Symbol}[x isa AbstractString ? Symbol(x) : x for x in f]

"""
    ConstraintOptions(; critical, properties, critical_point, fixed, stability, heat_capacity, margin, grid,
                        extrapolate, equality_method)

What [`fit_helmholtz`](@ref) is told about the fluid and how the equation must behave: the `critical`
point (`(T =, p =, rho =)` or a `CriticalConstants`; not saved to a file when it is the latter) and the
`properties` adopted as given (`Mw`, `Rgas`, ...), `critical_point` (`nothing`: imposed when `critical` is
given), the `fixed` coefficients (indices or families), the inequalities `stability` and `heat_capacity` on a
`grid` of states up to `extrapolate` times the data, their `margin`, and the `equality_method`
(`:nullspace` or `:penalty`).
"""
Base.@kwdef struct ConstraintOptions <: AbstractFitOptions
    critical::Any = nothing
    properties::NamedTuple = NamedTuple()
    critical_point::Union{Nothing,Bool} = nothing
    fixed::Union{Nothing,Vector{Union{Int,Symbol}}} = nothing   # a symbol, an index or a list of them
    stability::Bool = false
    heat_capacity::Bool = false
    margin::Float64 = 0.0
    grid::Int = 12
    extrapolate::Float64 = 1.5
    equality_method::Symbol = :nullspace
    function ConstraintOptions(
        critical,
        properties,
        critical_point,
        fixed,
        stability,
        heat_capacity,
        margin,
        grid,
        extrapolate,
        equality_method,
    )
        fixed = normalize_fixed(fixed)
        critical = sorted_fields(critical)
        properties = sorted_fields(properties)
        check_choice(
            :ConstraintOptions,
            :equality_method,
            equality_method,
            (:nullspace, :penalty),
        )
        check_positive(:ConstraintOptions, :grid, grid)
        extrapolate >= 1 ||
            throw(ArgumentError("`extrapolate` of ConstraintOptions must be at least 1"))
        return new(
            critical,
            properties,
            critical_point,
            fixed,
            stability,
            heat_capacity,
            margin,
            grid,
            extrapolate,
            equality_method,
        )
    end
end

"""
    SelectionOptions(; monitor, keep_best, patience, stagnation, restarts, restart_ridge, structure,
                       min_terms, drop_fraction, structure_tolerance)

How [`fit_helmholtz`](@ref) uses the **validation** points (the test points are never used by a fit: they are for
the final report):

  - `monitor` evaluates the validation points at each iteration (the reduced chi-square, in units of their
    uncertainty), kept in `fit.validation`.
  - `keep_best = :validation` returns the iterate with the lowest validation cost instead of the last one;
    `patience` stops the iterations after that many without a new best (early stopping).
  - `stagnation = (window = 25, tolerance = 1e-9)` finds a fit that is stuck, as in [`fit_parameters`](@ref): its
    lowest cost has fallen by less than `tolerance` (relative) in the last `window` iterations (`nothing`: not
    watched). The fit then goes on with the saturation rows if they have not come in, is restarted, or ends.
  - `restarts` is the number of times a stalled fit (no step lowers the cost, or a stagnation) is restarted from where it is with
    the `ridge` multiplied by `restart_ridge`, which erases the memory of a bad direction.
  - `structure = :backward` selects the terms: the fit is repeated while the `drop_fraction` of the terms that
    matter least (`|n_k|` times the norm of its weighted column) is removed, until `min_terms` remain or the
    validation cost has risen above the best by more than `structure_tolerance` (relative) twice; the smallest
    equation within that tolerance of the best is returned, and `fit.selection` has the path.
"""
Base.@kwdef struct SelectionOptions <: AbstractFitOptions
    monitor::Bool = true
    keep_best::Symbol = :final
    patience::Union{Nothing,Int} = nothing
    stagnation::Union{Nothing,NamedTuple} = nothing
    restarts::Int = 0
    restart_ridge::Float64 = 10.0
    structure::Symbol = :none
    min_terms::Int = 8
    drop_fraction::Float64 = 0.1
    structure_tolerance::Float64 = 0.02
    function SelectionOptions(
        monitor,
        keep_best,
        patience,
        stagnation,
        restarts,
        restart_ridge,
        structure,
        min_terms,
        drop_fraction,
        structure_tolerance,
    )
        check_choice(:SelectionOptions, :keep_best, keep_best, (:final, :validation))
        check_choice(:SelectionOptions, :structure, structure, (:none, :backward))
        patience === nothing || check_positive(:SelectionOptions, :patience, patience)
        stagnation === nothing || check_stagnation(stagnation)
        check_positive(:SelectionOptions, :restarts, restarts; strict = false)
        restart_ridge > 1 ||
            throw(ArgumentError("`restart_ridge` of SelectionOptions must exceed 1"))
        check_positive(:SelectionOptions, :min_terms, min_terms)
        0 < drop_fraction < 1 ||
            throw(ArgumentError("`drop_fraction` of SelectionOptions is in (0, 1)"))
        check_positive(
            :SelectionOptions,
            :structure_tolerance,
            structure_tolerance;
            strict = false,
        )
        # to keep the best or to stop early the validation points have to be watched
        monitor ||
            (keep_best === :validation || patience !== nothing || structure !== :none) &&
            throw(
                ArgumentError(
                    "`keep_best = :validation`, `patience` and `structure` need `monitor = true`",
                ),
            )
        return new(
            monitor,
            keep_best,
            patience,
            stagnation,
            restarts,
            restart_ridge,
            structure,
            min_terms,
            drop_fraction,
            structure_tolerance,
        )
    end
end

"""
    BalanceOptions(; balance, balance_ratio, balance_rounds, balance_damping)

The balance of the properties in [`fit_helmholtz`](@ref) (`:none` by default), with the names and the rounds
of [`fit_parameters`](@ref): `balance = :auto` fits, weighs each property (and phase) by how well the equation
describes it, and fits again from there. A row is already divided by the uncertainty `u` of its point, so the
balance adds only the part of the model: the weight of a group is `u² / (u² + s²)`, with `s` the robust
deviation of the equation from the group, which turns `1 / u²` into the `1 / (u² + s²)` of the other fits. It is
1 for a group that the equation describes within its uncertainty and never less than `1 / balance_ratio`
(`:auto` is the limit of `fit_parameters`). The selection of the structure, the refinement and the
perturbations run in the last round only. [`balance_report`](@ref) lists the rounds.
"""
Base.@kwdef struct BalanceOptions <: AbstractFitOptions
    balance::Symbol = :none
    balance_ratio::Union{Symbol,Float64} = :auto
    balance_rounds::Int = 3
    balance_damping::Float64 = 0.5
    function BalanceOptions(balance, balance_ratio, balance_rounds, balance_damping)
        check_choice(:BalanceOptions, :balance, balance, (:none, :auto))
        balance_ratio_of(balance_ratio)
        check_positive(:BalanceOptions, :balance_rounds, balance_rounds)
        0 < balance_damping <= 1 ||
            throw(ArgumentError("`balance_damping` of BalanceOptions is in (0, 1]"))
        return new(balance, balance_ratio, balance_rounds, balance_damping)
    end
end

"""
    GlobalizationOptions(; step_tolerance, line_search, adaptive_ridge, ridge_up, ridge_down, ridge_max,
                           max_rejections, studentize, freeze_after, perturbations, perturbation_scale,
                           perturbation_seed)

What keeps the iterations of [`fit_helmholtz`](@ref) stable, at some cost in time:

  - `step_tolerance`: the fit stops when the predicted change of the weighted residual, relative to the residual
    (`norm(W J dn) / norm(W r)`), falls below it with a full step; the sum of squares can hide small steps along
    the directions that the data hardly see.
  - `line_search`: `:none`, `:first` (halve the step until the true cost falls) or `:best` (try the whole
    sequence of steps `1, 1/2, ... 1/256` and take the one of lowest cost, which is safer where the cost is
    not smooth, as with the saturation line, and several times slower; the default is `:first`).
  - `adaptive_ridge`: a Levenberg-Marquardt rule: when no step lowers the cost the ridge is multiplied by
    `ridge_up` (at most up to `ridge_max`, in at most `max_rejections` rejected steps) and returns by `ridge_down`
    after an accepted one.
  - `studentize`: the standardized deviations of the robust weights are divided by `sqrt(1 - h)`, with `h` the
    leverage of the row, so that a point that the equation follows because it is isolated (near the critical
    point, say) is not taken for a good one, nor a good one in a dense region for an outlier.
  - `freeze_after`: the robust weights are frozen after that many consecutive stable updates, and the
    coefficients are refined with them (the weights and the equation stop chasing each other); `0` never freezes.
  - `perturbations`: after the fit, that many more are made from the coefficients perturbed by the relative
    amount `perturbation_scale` (seeded by `perturbation_seed`); the equation of lowest validation cost
    (training cost without validation points) is returned. It multiplies the time of the fit.
"""
Base.@kwdef struct GlobalizationOptions <: AbstractFitOptions
    step_tolerance::Float64 = 1.0e-8
    line_search::Symbol = :first
    adaptive_ridge::Bool = true
    ridge_up::Float64 = 10.0
    ridge_down::Float64 = 0.3
    ridge_max::Float64 = 1.0e-2
    max_rejections::Int = 20
    studentize::Bool = true
    freeze_after::Int = 3
    perturbations::Int = 0
    perturbation_scale::Float64 = 1.0e-2
    perturbation_seed::Int = 1
    function GlobalizationOptions(
        step_tolerance,
        line_search,
        adaptive_ridge,
        ridge_up,
        ridge_down,
        ridge_max,
        max_rejections,
        studentize,
        freeze_after,
        perturbations,
        perturbation_scale,
        perturbation_seed,
    )
        check_positive(
            :GlobalizationOptions,
            :step_tolerance,
            step_tolerance;
            strict = false,
        )
        check_choice(
            :GlobalizationOptions,
            :line_search,
            line_search,
            (:none, :first, :best),
        )
        ridge_up > 1 ||
            throw(ArgumentError("`ridge_up` of GlobalizationOptions must exceed 1"))
        0 < ridge_down < 1 ||
            throw(ArgumentError("`ridge_down` of GlobalizationOptions is in (0, 1)"))
        check_positive(:GlobalizationOptions, :ridge_max, ridge_max)
        check_positive(
            :GlobalizationOptions,
            :max_rejections,
            max_rejections;
            strict = false,
        )
        check_positive(:GlobalizationOptions, :freeze_after, freeze_after; strict = false)
        check_positive(:GlobalizationOptions, :perturbations, perturbations; strict = false)
        check_positive(:GlobalizationOptions, :perturbation_scale, perturbation_scale)
        return new(
            step_tolerance,
            line_search,
            adaptive_ridge,
            ridge_up,
            ridge_down,
            ridge_max,
            max_rejections,
            studentize,
            freeze_after,
            perturbations,
            perturbation_scale,
            perturbation_seed,
        )
    end
end

"""
    RefinementOptions(; bank, polish, sweeps, candidates, screening_iterations, improvement, seed, poly_t, poly_d,
                        exp_t, exp_d, exp_l, polish_parameters, polish_iterations, polish_step, polish_tolerance)

Refinement of the nonlinear parameters (exponents and shape parameters) of the terms of [`fit_helmholtz`](@ref),
which the linear fit does not estimate. It needs validation points: a candidate is kept only if the validation cost
falls.

  - `bank = true` searches a **bank of terms**: for each term, from the least important one, the exponents are replaced
    by candidates of the bank (the `candidates` of them: the neighbours of the current values in the bank plus a random
    sample), the coefficients are refitted quickly (`screening_iterations` iterations, no saturation rows and no
    robust weights) and the best candidate is kept if it lowers the validation cost by the relative `improvement`;
    `sweeps` passes at most. The bank follows the usual practice for these equations: exponents of `tau` in
    multiples of `1/8` (or `1/4`) and integer exponents of `delta` and of the exponential factor:
    `poly_t`, `poly_d` (polynomial terms), `exp_t`, `exp_d`, `exp_l` (exponential terms). The defaults are a
    starting point to adjust to the fluid, not values taken from a particular equation.
  - `polish = true` then adjusts the continuous parameters (`polish_parameters`: `:gaussian` for `eta`, `beta`, `gamma`, `epsilon`
    of the Gaussian terms, `:t` for the exponents of `tau`, or `:both`) with a derivative-free
    **compass (pattern) search**: each parameter is moved by `polish_step` (relative) up and down, an improvement is
    kept, and the steps are halved when none helps, up to `polish_iterations` rounds or a relative step below
    `polish_tolerance`. The coefficients are refitted at each trial (separable problem: only the nonlinear parameters
    are searched).

At the end the equation is refitted with the full options, and the refined one is returned only if its validation
cost is not worse than the one before.
"""
Base.@kwdef struct RefinementOptions <: AbstractFitOptions
    bank::Bool = false
    polish::Bool = false
    sweeps::Int = 1
    candidates::Int = 40
    screening_iterations::Int = 4
    improvement::Float64 = 1.0e-3
    seed::Int = 1
    poly_t::Vector{Float64} = collect(0.0:0.125:2.0)
    poly_d::Vector{Float64} = collect(1.0:7.0)
    exp_t::Vector{Float64} = collect(0.0:0.25:8.0)
    exp_d::Vector{Float64} = collect(1.0:10.0)
    exp_l::Vector{Float64} = collect(1.0:6.0)
    polish_parameters::Symbol = :both
    polish_iterations::Int = 40
    polish_step::Float64 = 0.05
    polish_tolerance::Float64 = 1.0e-3
    function RefinementOptions(
        bank,
        polish,
        sweeps,
        candidates,
        screening_iterations,
        improvement,
        seed,
        poly_t,
        poly_d,
        exp_t,
        exp_d,
        exp_l,
        polish_parameters,
        polish_iterations,
        polish_step,
        polish_tolerance,
    )
        check_positive(:RefinementOptions, :sweeps, sweeps)
        check_positive(:RefinementOptions, :candidates, candidates)
        check_positive(:RefinementOptions, :screening_iterations, screening_iterations)
        check_positive(:RefinementOptions, :improvement, improvement; strict = false)
        for (name, bank_values) in (
            (:poly_t, poly_t),
            (:poly_d, poly_d),
            (:exp_t, exp_t),
            (:exp_d, exp_d),
            (:exp_l, exp_l),
        )
            isempty(bank_values) &&
                throw(ArgumentError("`$name` of RefinementOptions is empty"))
            all(isfinite, bank_values) ||
                throw(ArgumentError("`$name` of RefinementOptions must be finite"))
        end
        check_choice(
            :RefinementOptions,
            :polish_parameters,
            polish_parameters,
            (:gaussian, :t, :both),
        )
        check_positive(:RefinementOptions, :polish_iterations, polish_iterations)
        check_positive(:RefinementOptions, :polish_step, polish_step)
        check_positive(:RefinementOptions, :polish_tolerance, polish_tolerance)
        return new(
            bank,
            polish,
            sweeps,
            candidates,
            screening_iterations,
            improvement,
            seed,
            sort(unique(poly_t)),
            sort(unique(poly_d)),
            sort(unique(exp_t)),
            sort(unique(exp_d)),
            sort(unique(exp_l)),
            polish_parameters,
            polish_iterations,
            polish_step,
            polish_tolerance,
        )
    end
end

"""
    HelmholtzOptions(; solver, robust, saturation, ideal, constraints, selection, balance, globalization, refinement)

All the options of [`fit_helmholtz`](@ref), in groups: [`SolverOptions`](@ref), [`RobustOptions`](@ref),
[`SaturationOptions`](@ref), [`IdealOptions`](@ref), [`ConstraintOptions`](@ref), [`SelectionOptions`](@ref), [`BalanceOptions`](@ref), [`GlobalizationOptions`](@ref) and [`RefinementOptions`](@ref). The function also takes
every option as a flat keyword (`ridge = 1e-9`, `robust = :cauchy`, `stability = true`), which goes to its
group; `fit_helmholtz(...; options = opts, ridge = 1e-9)` is `opts` with that change.

```julia
opts = HelmholtzOptions(robust = RobustOptions(loss = :cauchy), constraints = ConstraintOptions(stability = true))
write_options("water.toml", opts)
fit = fit_helmholtz(data, terms, template; options = opts)
```
"""
Base.@kwdef struct HelmholtzOptions <: AbstractFitOptions
    solver::SolverOptions = SolverOptions()
    robust::RobustOptions = RobustOptions()
    saturation::SaturationOptions = SaturationOptions()
    ideal::IdealOptions = IdealOptions()
    constraints::ConstraintOptions = ConstraintOptions()
    selection::SelectionOptions = SelectionOptions()
    balance::BalanceOptions = BalanceOptions()
    globalization::GlobalizationOptions = GlobalizationOptions()
    refinement::RefinementOptions = RefinementOptions()
end

# The flat names of every group of `HelmholtzOptions`, and the names that the old keywords had for a field
# (`robust` is the loss of the group `robust`, ...).
const HELMHOLTZ_FLAT = (
    solver = (:subset, :ridge, :ridge_to, :iterations, :tolerance, :default_uncertainty),
    robust = (:robust_threshold, :robust_warmup, :robust_trim),
    saturation = (),
    ideal = (:ideal_exponents,),
    constraints = (
        :critical,
        :properties,
        :critical_point,
        :fixed,
        :stability,
        :heat_capacity,
        :margin,
        :grid,
        :extrapolate,
        :equality_method,
    ),
    selection = (
        :monitor,
        :keep_best,
        :patience,
        :stagnation,
        :restarts,
        :restart_ridge,
        :structure,
        :min_terms,
        :drop_fraction,
        :structure_tolerance,
    ),
    balance = (:balance_ratio, :balance_rounds, :balance_damping),
    globalization = (
        :step_tolerance,
        :line_search,
        :adaptive_ridge,
        :ridge_up,
        :ridge_down,
        :ridge_max,
        :max_rejections,
        :studentize,
        :freeze_after,
        :perturbations,
        :perturbation_scale,
        :perturbation_seed,
    ),
    refinement = (
        :bank,
        :polish,
        :sweeps,
        :candidates,
        :screening_iterations,
        :improvement,
        :seed,
        :poly_t,
        :poly_d,
        :exp_t,
        :exp_d,
        :exp_l,
        :polish_parameters,
        :polish_iterations,
        :polish_step,
        :polish_tolerance,
    ),
)

# A flat name to the field of its group.
const HELMHOLTZ_RENAMED = (
    robust_threshold = (:robust, :threshold),
    robust_warmup = (:robust, :warmup),
    robust_trim = (:robust, :trim),
    ideal_exponents = (:ideal, :exponents),
)

"""
    update_options(options::HelmholtzOptions; changes...)

Besides the groups (`solver = ...`), the changes can be flat: `ridge`, `iterations`, `robust` (a symbol for
the loss or a `RobustOptions`), `robust_threshold`, `saturation` (a `Bool` or a `SaturationOptions`),
`ideal` (`:fixed`, `:fit` or an `IdealOptions`), `ideal_exponents`, `stability`, `critical`...
"""
function update_options(o::HelmholtzOptions; changes...)
    groups = Dict{Symbol,Any}(
        :solver => o.solver,
        :robust => o.robust,
        :saturation => o.saturation,
        :ideal => o.ideal,
        :constraints => o.constraints,
        :selection => o.selection,
        :balance => o.balance,
        :globalization => o.globalization,
        :refinement => o.refinement,
    )
    flat = Dict{Symbol,Dict{Symbol,Any}}(g => Dict{Symbol,Any}() for g in keys(groups))
    valid = Set{Symbol}(keys(groups))
    for names in values(HELMHOLTZ_FLAT)
        for n in names
            push!(valid, n)
        end
    end
    bad = [k for k in keys(changes) if !(k in valid)]
    isempty(bad) || throw(
        ArgumentError(
            "`HelmholtzOptions` has no option $(join(repr.(bad), ", ")); its options are " *
            join(sort!(collect(valid)), ", "),
        ),
    )
    for (k, v) in pairs(changes)
        if k === :robust && v isa Symbol
            groups[:robust] = update_options(groups[:robust]; loss = v)
        elseif k === :robust && v isa Bool
            groups[:robust] = update_options(groups[:robust]; loss = v ? :tukey : :none)
        elseif k === :balance && v isa Symbol
            groups[:balance] = update_options(groups[:balance]; balance = v)
        elseif k === :saturation && v isa Bool
            groups[:saturation] = update_options(groups[:saturation]; enabled = v)
        elseif k === :ideal && v isa Symbol
            groups[:ideal] = update_options(groups[:ideal]; mode = v)
        elseif k in keys(groups)
            groups[k] = v
        else
            g, field =
                haskey(HELMHOLTZ_RENAMED, k) ? HELMHOLTZ_RENAMED[k] :
                (first(g for (g, names) in pairs(HELMHOLTZ_FLAT) if k in names), k)
            flat[g][field] = v
        end
    end
    for (g, d) in flat
        isempty(d) || (groups[g] = update_options(groups[g]; (f => v for (f, v) in d)...))
    end
    return HelmholtzOptions(;
        (
            g => groups[g] for g in (
                :solver,
                :robust,
                :saturation,
                :ideal,
                :constraints,
                :selection,
                :balance,
                :globalization,
                :refinement,
            )
        )...,
    )
end
