# The data of a fit: the points of a selection put in groups that a model can evaluate at once,
# each group of one property and one phase, with the points of each subset (training,
# validation, test) next to each other. The subsets are made by reference: the points of one
# article are never in two subsets, so that the validation is not done with points that the
# fit has already seen through another property of the same article.

const FIT_SUBSETS = (:train, :validation, :test)

"""
    FitGroup

The points of one property in one phase: `conditions` has one vector for each argument of
`args` (pressure in pascal, temperature in kelvin, compositions as in the table), `y` the measured
values in SI (`unit` is the unit of the data and `to_si` the factor from it to SI: a model works
in SI) and `reference` the number of the reference of each point
(an index of `FitData.references`). The points are sorted by subset, and `ranges` holds the
positions of the training, validation and test points. `scale` multiplies the loss of the group.
"""
struct FitGroup{N}
    property::String
    phase::String
    unit::String
    to_si::Float64
    args::NTuple{N,Symbol}
    conditions::NTuple{N,Vector{Float64}}
    y::Vector{Float64}
    reference::Vector{Int32}
    ranges::NTuple{3,UnitRange{Int}}
    scale::Float64
end

Base.length(g::FitGroup) = length(g.y)

function subset_range(g::FitGroup, subset::Symbol)
    subset === :all && return 1:length(g.y)
    i = findfirst(==(subset), FIT_SUBSETS)
    i === nothing && throw(
        ArgumentError(
            "a subset is :all, :train, :validation or :test, got $(repr(subset))",
        ),
    )
    return g.ranges[i]
end

"""
    FitData

The groups ([`FitGroup`](@ref)) of the points of a fit, from [`fit_data`](@ref). A fit with
several properties (density together with volumetric heat capacity) is a `FitData` with several
groups. `references` names the reference of each point (`source|doi|year`); with
`split_by = :reference`, `reference_subset` is the subset (1 training, 2 validation, 3 test) of each
reference, and empty otherwise. With
`mean = true` the loss of a group is the mean over its points, so that every group counts the same
whatever its number of points; with `false` it is the sum, and every point counts the same.
`skipped` is the number of points left out because the value or a condition is missing.
"""
struct FitData
    groups::Vector{FitGroup}
    references::Vector{String}
    reference_subset::Vector{UInt8}
    split_by::Symbol
    mean::Bool
    skipped::Int
end

Base.length(d::FitData) = sum(length, d.groups; init = 0)

"""
    npoints(data::FitData, subset = :all) -> Int

The number of points of `data` in `subset` (`:all`, `:train`, `:validation` or `:test`).
"""
npoints(d::FitData, subset::Symbol = :all) =
    sum(g -> length(subset_range(g, subset)), d.groups; init = 0)

function Base.show(io::IO, d::FitData)
    print(
        io,
        "FitData(",
        length(d.groups),
        length(d.groups) == 1 ? " group, " : " groups, ",
        length(d),
        " points: ",
        npoints(d, :train),
        " training, ",
        npoints(d, :validation),
        " validation, ",
        npoints(d, :test),
        " test; ",
        length(d.references),
        " references)",
    )
end

# The order of the references is the order of a hash of the seed and the reference, so that a
# split is the same in every session and every version of Julia.
function reference_order(keys_::Vector{String}, seed::Integer)
    digest(k) = reinterpret(UInt64, SHA.sha1(string(seed, '|', k))[1:8])[1]
    return sortperm(map(digest, keys_))
end

"""
    split_by_reference(sizes, keys, fractions, seed = 1) -> Vector{UInt8}

The subset (1, 2 or 3) of each reference, for references with `sizes` points and names `keys`.
The references are taken from the largest (equal ones in an order that depends on `seed`), each
to the subset that is the most behind its share of `fractions` (training, validation, test, in
any scale) of the points, so that the shares of points are the closest that whole references
allow. With few references the shares can be far from the asked ones: three references cannot be
split 70/15/15.
"""
function split_by_reference(
    sizes::AbstractVector{<:Integer},
    keys_::Vector{String},
    fractions,
    seed::Integer = 1,
)
    length(sizes) == length(keys_) ||
        throw(DimensionMismatch("sizes and keys must have the same length"))
    f = Float64.(collect(fractions))
    (length(f) == 3 && all(>=(0), f) && sum(f) > 0) || throw(
        ArgumentError(
            "split is three shares (training, validation, test) that are not negative and not all zero, got $(repr(fractions))",
        ),
    )
    f ./= sum(f)
    total = sum(sizes)
    base = reference_order(keys_, seed)
    order = base[sortperm(-collect(sizes)[base]; alg = Base.Sort.MergeSort)]
    taken = zeros(3)
    out = Vector{UInt8}(undef, length(sizes))
    for i in order
        k = argmax(f .* total .- taken)
        out[i] = UInt8(k)
        taken[k] += sizes[i]
    end
    return out
end

# SplitMix64: a small generator with the same sequence in every version of Julia (the standard
# library of random numbers is not a dependency, and a split must not change with the version).
mutable struct SplitMix64
    state::UInt64
end

function next!(g::SplitMix64)
    g.state += 0x9e3779b97f4a7c15
    z = g.state
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

# A generator for the points of one group, from the seed and the name of the group.
function group_generator(seed::Integer, property::AbstractString, phase::AbstractString)
    bytes = SHA.sha1(string(seed, "|shuffle|", property, '|', phase))
    return SplitMix64(reinterpret(UInt64, bytes[1:8])[1])
end

# Fisher-Yates: every order of `v` is equally likely.
function shuffle_range!(v::AbstractVector, g::SplitMix64)
    for i = length(v):-1:2
        j = Int(next!(g) % UInt64(i)) + 1
        v[i], v[j] = v[j], v[i]
    end
    return v
end

# The subset (1, 2 or 3) of each of `n` points, in a random order, with the shares of `fractions`:
# the number of points of the training and of the validation is the rounded share, and the test
# has the rest, so that a group of few points still has a training set.
function subsets_of_points(n::Int, fractions::NTuple{3,Float64}, g::SplitMix64)
    out = Vector{UInt8}(undef, n)
    n_train = clamp(round(Int, fractions[1] * n), n > 0 && fractions[1] > 0 ? 1 : 0, n)
    n_validation = clamp(round(Int, fractions[2] * n), 0, n - n_train)
    for i = 1:n
        out[i] = i <= n_train ? 0x01 : i <= n_train + n_validation ? 0x02 : 0x03
    end
    return shuffle_range!(out, g)
end

"""
    fit_data(source, model; property = nothing, split = (0.7, 0.15, 0.15), split_by = :stratified,
             seed = 1, shuffle = true, group_weights = :mean, kwargs...) -> FitData

The points of `source` (a selection, a table, or what [`plotdata`](@ref) takes, with its
`kwargs` such as `unit`) in groups for fitting `model`: one group for each property and phase.
`property` is a name or a list of names (the default is every property of the data); the
conditions that `model` takes for each one (see [`model_args`](@ref)) are read from the points,
in kelvin and pascal. Points without a value or a condition are left out and counted in
`skipped`.

`split` gives the shares of the training, validation and test points; `split = nothing` puts
everything in training. `split_by` says how the points are chosen, in each group of a property
and phase:

| `split_by` | the points of each subset are |
| :-- | :-- |
| `:stratified` (default) | chosen at random inside each reference, so that every article has points in every subset |
| `:point` | chosen at random in the whole group, without looking at the references |
| `:reference` | whole references (see [`split_by_reference`](@ref)): the validation then measures how far a new article is, including its systematic offset |

The two first measure interpolation: the measurements of one article share their systematic
errors (calibration, temperature scale, purity of the sample), so a validation point has
neighbours of its own article in the training, and the validation loss is optimistic; the mean
deviation of each article, from [`fit_residuals`](@ref), shows its offsets. With `shuffle = true`
(the default) the order of the points inside each subset of each group is random, the same for a
`seed`: the points of a selection come sorted by article and temperature, and an optimizer that
takes the points in batches, or a heuristic that samples them, would otherwise see them in that
order; `shuffle = false` keeps the order of the selection. `group_weights` is
`:mean` (the loss of each group is its mean over the points, so that a property with many points
does not drown one with few), `:sum` (every point counts the same) or a dictionary of property
names and multipliers of the group (the mean, times that number; 1 for those that are not in it).
"""
function fit_data(
    source,
    model::AbstractModel;
    property = nothing,
    split = (0.7, 0.15, 0.15),
    split_by::Symbol = :stratified,
    seed::Integer = 1,
    shuffle::Bool = true,
    group_weights = :mean,
    kwargs...,
)
    d = plotdata(source; kwargs...)
    names = if property === nothing
        known = filter(n -> supports_property(model, n), properties(d))
        isempty(known) && throw(
            ArgumentError(
                "the model gives none of the properties of the data: $(join(repr.(properties(d)), ", "))",
            ),
        )
        known
    else
        property isa AbstractString ? [String(property)] : collect(String, property)
    end
    mean, multipliers = if group_weights isa AbstractDict
        true, Dict{String,Float64}(String(k) => Float64(v) for (k, v) in group_weights)
    elseif group_weights in (:mean, :sum)
        group_weights === :mean, Dict{String,Float64}()
    else
        throw(
            ArgumentError(
                "group_weights is :mean, :sum or a dictionary of properties, got $(repr(group_weights))",
            ),
        )
    end
    property_column = column(d, :property)
    phase_column = column(d, :phase)
    value_column = column(d, :value)
    unit_column = column(d, :unit)
    # The reference of every row, by a number.
    source_column, doi_column, year_column =
        column(d, :source), column(d, :doi), column(d, :year)
    reference_keys = String[]
    reference_number = Dict{String,Int32}()
    reference_of = Vector{Int32}(undef, length(d))
    for i in eachindex(reference_of)
        key = string(source_column[i], '|', doi_column[i], '|', year_column[i])
        reference_of[i] = get!(reference_number, key) do
            push!(reference_keys, key)
            Int32(length(reference_keys))
        end
    end
    conditions = Dict{Symbol,Vector{Float64}}()
    condition(name) = get!(() -> conditions_si(d, name), conditions, name)
    entries = Tuple{String,String,Tuple{Vararg{Symbol}},Vector{Int}}[]
    skipped = 0
    for name in names
        args = model_args(model, name)
        columns = map(condition, args)
        in_property = findall(==(name), property_column)
        isempty(in_property) && throw(
            ArgumentError(
                "the data have no points of $(repr(name)); they have $(join(repr.(properties(d)), ", "))",
            ),
        )
        usable = filter(
            i -> isfinite(value_column[i]) && all(c -> isfinite(c[i]), columns),
            in_property,
        )
        skipped += length(in_property) - length(usable)
        for phase in unique(phase_column[usable])
            rows = filter(i -> phase_column[i] == phase, usable)
            units = unique(unit_column[rows])
            length(units) == 1 || throw(
                ArgumentError(
                    "the values of $(repr(name)) have several units ($(join(units, ", "))); give `unit = ...` to convert them",
                ),
            )
            push!(entries, (name, phase, args, rows))
        end
    end
    isempty(entries) && throw(ArgumentError("there are no points to fit"))
    shares = if split === nothing
        (1.0, 0.0, 0.0)
    else
        f = Float64.(collect(split))
        (length(f) == 3 && all(>=(0), f) && sum(f) > 0) || throw(
            ArgumentError(
                "split is three shares (training, validation, test) that are not negative and not all zero, got $(repr(split))",
            ),
        )
        Tuple(f ./ sum(f))
    end
    split_by in (:stratified, :point, :reference) || throw(
        ArgumentError(
            "split_by is :stratified, :point or :reference, got $(repr(split_by))",
        ),
    )
    subset_of = UInt8[]
    if split_by === :reference && split !== nothing
        sizes = zeros(Int, length(reference_keys))
        for (_, _, _, rows) in entries, i in rows
            sizes[reference_of[i]] += 1
        end
        subset_of = split_by_reference(sizes, reference_keys, shares, seed)
    end
    groups = FitGroup[]
    for (name, phase, args, rows) in entries
        subsets = if split === nothing
            fill(0x01, length(rows))
        elseif split_by === :reference
            [subset_of[reference_of[i]] for i in rows]
        else
            generator = group_generator(seed, string("split|", name), phase)
            if split_by === :point
                subsets_of_points(length(rows), shares, generator)
            else
                # Inside each reference, so that every article has points in every subset.
                out = Vector{UInt8}(undef, length(rows))
                for k in unique(reference_of[rows])
                    position = findall(i -> reference_of[i] == k, rows)
                    out[position] =
                        subsets_of_points(length(position), shares, generator)
                end
                out
            end
        end
        order = sortperm(subsets; alg = Base.Sort.MergeSort)
        rows = rows[order]
        counts = [count(==(UInt8(k)), subsets) for k = 1:3]
        stops = cumsum(counts)
        ranges = (1:stops[1], (stops[1]+1):stops[2], (stops[2]+1):stops[3])
        if shuffle
            generator = group_generator(seed, name, phase)
            for range in ranges
                shuffle_range!(view(rows, range), generator)
            end
        end
        to_si = unit_si_factor(unit_column[rows[1]])
        push!(
            groups,
            FitGroup(
                name,
                phase,
                unit_column[rows[1]],
                to_si,
                args,
                map(a -> condition(a)[rows], args),
                value_column[rows] .* to_si,
                reference_of[rows],
                ranges,
                get(multipliers, name, 1.0),
            ),
        )
    end
    return FitData(groups, reference_keys, subset_of, split_by, mean, skipped)
end

# ----------------------------------------------------------------------------------
# Losses
# ----------------------------------------------------------------------------------

"""
    AbstractLoss

How a deviation counts in a fit: [`SquaredLoss`](@ref) or [`HuberLoss`](@ref). A new loss defines
`ThermophysicalDB.loss_value(loss, r)`, the loss of one deviation `r` (in the unit of the
deviation, see [`DeviationSpec`](@ref)).
"""
abstract type AbstractLoss end

"""
    SquaredLoss()

The loss `r^2 / 2` of a deviation `r`: least squares, the maximum likelihood when the errors
are Gaussian and the same for every point. The default.
"""
struct SquaredLoss <: AbstractLoss end

"""
    HuberLoss(delta = 1.0)

The loss that is `r^2 / 2` for `abs(r) <= delta` and grows linearly after that, so that a point
that is far from the others (a measurement that is a literature outlier, or a point that the
model cannot reach) pulls the fit less than in least squares. `delta` is in the unit of the
deviation (percent by default).
"""
struct HuberLoss <: AbstractLoss
    delta::Float64
    function HuberLoss(delta::Real = 1.0)
        delta > 0 || throw(ArgumentError("delta must be positive, got $delta"))
        return new(Float64(delta))
    end
end

@inline loss_value(::SquaredLoss, r) = r * r / 2
@inline function loss_value(l::HuberLoss, r)
    a = abs(r)
    return a <= l.delta ? r * r / 2 : l.delta * (a - l.delta / 2)
end

# ----------------------------------------------------------------------------------
# Evaluation, residuals and the loss
# ----------------------------------------------------------------------------------

# The values of the model at the points of `range` of the group, in the element type `T`.
function group_calculated(g::FitGroup, model, range::UnitRange{Int}, ::Type{T}) where {T}
    calc = Vector{T}(undef, length(range))
    evaluate!(
        calc,
        model,
        g.property,
        map(c -> view(c, range), g.conditions);
        phase = g.phase,
    )
    return calc
end

"""
    fit_residuals(data, model; subset = :all, deviation = DeviationSpec()) -> Vector{Vector{Float64}}

The deviation of the values of `model` from the measured ones for each group of `data` (the
order of `data.groups`), in the points of `subset`. `NaN` where the model gives no value.
"""
function fit_residuals(
    data::FitData,
    model::AbstractModel;
    subset::Symbol = :all,
    deviation::DeviationSpec = DeviationSpec(),
)
    return map(data.groups) do g
        range = subset_range(g, subset)
        calc = group_calculated(g, model, range, Float64)
        deviation!(Vector{Float64}(undef, length(range)), view(g.y, range), calc, deviation)
    end
end

function group_loss(
    g::FitGroup,
    model,
    loss::AbstractLoss,
    range::UnitRange{Int},
    spec::DeviationSpec,
    penalty::Real,
    mean::Bool,
    ::Type{T},
) where {T}
    n = length(range)
    n == 0 && return zero(T)
    calc = group_calculated(g, model, range, T)
    factor = unit_factor(spec)
    kind, alpha, epsilon = spec.kind, spec.alpha, spec.epsilon
    total = zero(T)
    @inbounds for i = 1:n
        r = factor * deviation_value(kind, g.y[range[i]], calc[i], alpha, epsilon)
        spec.absolute_value && (r = abs(r))
        total += loss_value(loss, isnan(r) ? T(penalty) : r)
    end
    return g.scale * (mean ? total / n : total)
end

"""
    fit_loss(data, model; loss = SquaredLoss(), subset = :train, deviation = DeviationSpec(),
             penalty = 1e3, T = Float64) -> T

The loss of `model` on the points of `subset` of `data`: the sum over the groups of the loss of
each group (its mean or its sum, see [`fit_data`](@ref)) times its multiplier. A point where the
model gives no value (a `NaN`) counts as a deviation of `penalty`, so that a search is pushed
away from the parameters where the model is not defined, instead of stopping at a `NaN`. `T` is the
element type of the values of the model: give the one of the parameters (a dual number) to
differentiate the loss.
"""
function fit_loss(
    data::FitData,
    model::AbstractModel;
    loss::AbstractLoss = SquaredLoss(),
    subset::Symbol = :train,
    deviation::DeviationSpec = DeviationSpec(),
    penalty::Real = 1.0e3,
    T::Type = Float64,
)
    npoints(data, subset) > 0 || throw(
        ArgumentError("there are no points in the subset $(repr(subset)) of the data"),
    )
    total = zero(T)
    for g in data.groups
        total += group_loss(
            g,
            model,
            loss,
            subset_range(g, subset),
            deviation,
            penalty,
            data.mean,
            T,
        )
    end
    return total
end
