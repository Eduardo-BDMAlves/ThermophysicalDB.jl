# The data of a fit: the points of a selection put in groups that a model can evaluate at once,
# each group of one property and one phase (and, near the critical point, of that region), with the points of each subset (training,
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
`weights` multiplies the loss of each point (their mean in the group is 1: they say which point
counts more, and the loss of the group stays on the same scale); it is empty when every point
counts the same, see `weights` in [`fit_data`](@ref). `uncertainty` is the expanded relative
uncertainty (`k = 2`, as a fraction of the value) of each point, `NaN` where the data give none; the
automatic balance of the groups reads it (see `balance` in [`fit_parameters`](@ref)).
`density` is the amount density (mol/m3) of the points that state their density in place of the
pressure (an isochore, see [`StateTable`](@ref)), whose pressure is then `NaN`, and `NaN` for the
others; it is empty when no point of the group does (see [`state_pressure`](@ref)).
`region` is `:near_critical` for the points near the critical point, which are a group of their own
(see [`CriticalRegion`](@ref)), and `:all` for the others.
`critical_temperature` is the critical temperature (K) of a pure fluid, measured or a parameter of the model,
and `NaN` when neither is known and for a mixture. It says which densities start from the measured value
(see [`start_values`](@ref)).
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
    weights::Vector{Float64}
    uncertainty::Vector{Float64}
    density::Vector{Float64}
    region::Symbol
    critical_temperature::Float64
end

# A group without the weights of the points (every point counts the same) and, then, without
# their uncertainties.
FitGroup(property, phase, unit, to_si, args, conditions, y, reference, ranges, scale) =
    FitGroup(
        property,
        phase,
        unit,
        to_si,
        args,
        conditions,
        y,
        reference,
        ranges,
        scale,
        Float64[],
        Float64[],
    )

FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
) = FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
    Float64[],
)

# A group whose points all have their pressure.
FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
    uncertainty,
) = FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
    uncertainty,
    Float64[],
)

# A group that is not of a region.
FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
    uncertainty,
    density,
) = FitGroup(
    property,
    phase,
    unit,
    to_si,
    args,
    conditions,
    y,
    reference,
    ranges,
    scale,
    weights,
    uncertainty,
    density,
    :all,
    NaN,
)

Base.length(g::FitGroup) = length(g.y)

"The phase of a group for the tables and the figures, with its region when it has one."
phase_label(phase::AbstractString, region::Symbol) =
    region === :all ? String(phase) :
    string(phase, isempty(phase) ? "" : ", ", replace(string(region), '_' => ' '))
phase_label(g::FitGroup) = phase_label(g.phase, g.region)

"Whether some point of `g` in `range` states its density in place of the pressure."
has_states(g::FitGroup, range) =
    !isempty(g.density) && any(i -> isfinite(g.density[i]), range)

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
`skipped` is the number of points left out because the value or a condition is missing, and
`screening` holds the [`OutlierResult`](@ref) of the outliers that `fit_data(...; outliers = ...)` left
out (empty without it): `reasons(data.screening[1])` says why each point was excluded. `group_weights`
are the multipliers of the properties, and `critical_region` is the [`CriticalRegion`](@ref) with its
critical point (`nothing` when the points near it are not apart).
"""
struct FitData
    groups::Vector{FitGroup}
    references::Vector{String}
    reference_subset::Vector{UInt8}
    split_by::Symbol
    mean::Bool
    skipped::Int
    screening::Vector{OutlierResult}
    group_weights::Dict{String,Float64}
    critical_region::Union{Nothing,CriticalRegion}
    # the points in a phase that the model does not have, one text for each property and phase
    left_out::Vector{String}
end

# Data without a screening of outliers or a region near the critical point.
FitData(
    groups,
    references,
    reference_subset,
    split_by,
    mean,
    skipped,
    screening = OutlierResult[],
) = FitData(
    groups,
    references,
    reference_subset,
    split_by,
    mean,
    skipped,
    screening,
    Dict{String,Float64}(),
    nothing,
    String[],
)

# A copy with some fields changed.
with_fields(x::T; changes...) where {T<:Union{FitGroup,FitData}} =
    Base.typename(T).wrapper((get(changes, n, getfield(x, n)) for n in fieldnames(T))...)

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
        " references",
        isempty(d.screening) ? "" : string("; ", outliers_removed(d), " outliers left out"),
        ")",
    )
end

"The number of points that the screening left out as outliers."
outliers_removed(d::FitData) = sum(r -> length(r.outliers.rows), d.screening; init = 0)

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
             seed = 1, shuffle = true, group_weights = :mean,
             critical_region = CriticalRegion(), kwargs...) -> FitData

The points of `source` (a selection, a table, or what [`plotdata`](@ref) takes, with its
`kwargs` such as `unit`) in groups for fitting `model`: one group for each property and phase.
`property` is a name or a list of names (the default is every property of the data); the
conditions that `model` takes for each one (see [`model_args`](@ref)) are read from the points,
in kelvin and pascal. Points without a value or a condition are left out and counted in
`skipped`. A model of `(p, T)` that [`takes_states`](@ref) (an equation of state) also takes the
points that state a density, a molar or a specific volume in place of the pressure (see
[`StateTable`](@ref)): their density goes in the `density` of the group, in mol/m3 (a mass basis
through [`state_molar_mass`](@ref)), and the model is evaluated at its own pressure at that state,
[`state_pressure`](@ref).

A selection of a database is fitted with the points it has: those that were kept with
`points(db; duplicate = true)` are kept here too. `duplicate` (`false`, `true` or a
[`DuplicateRules`](@ref), as in [`points`](@ref)) looks for the repeated points again; with a whole
`Database` as `source` its default is `false`.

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

# The region near the critical point

An equation of state is often far from the data near the critical point, where a small error of the
temperature or of the pressure is a large one of the density. For a model of a pure fluid that has a
critical point, the points of each property and phase that are near it are a group of their own
(`region = :near_critical`), with their row in [`group_report`](@ref) and in the other reports.
`critical_region` ([`CriticalRegion`](@ref)) says how near, and what they count:

```julia
fit_data(db, model; component = "propane",
    critical_region = CriticalRegion(radius = 0.05, weight = Dict("Mass density" => 0.5)))
```

Every other point stays in the group of its property and phase, and `critical_region = nothing` leaves
all of them there. The region counts by its share of the training points of the property times its weight,
$CRITICAL_REGION_WEIGHT by default: with a weight of 1 the loss of the training points is the same as without the
separation (the automatic balance of the groups, `balance = :auto`, does weigh the region on its own).
[`fit_plan`](@ref) says how many points are in the region and what they count, and [`edit_plan`](@ref)
changes it. With `group_weights = :sum`, where every point counts the same, the default is `nothing`. A
property whose training points are all on one side stays in one group.

# Mixtures

A model of a mixture (one with [`model_components`](@ref), such as a [`ClapeyronModel`](@ref) of
several components) takes the points of its systems and of their subsystems: for a model of
carbon dioxide and methane, the points of the binary and of each pure substance. The amounts of
each point are converted to mole fractions (mass fractions need the molar masses, see
[`convert_composition`](@ref)) and put in the order of the model, as the conditions `:z1, :z2,
...`; a point of a system with another compound, or without its amounts, is left out. The
components of the model are found in the data by their InChIKey ([`component_inchikey`](@ref));
`component_keys` gives them (InChIKeys or names, in the order of the model) when a name of the
model is not one that the compound database knows.

A vapor pressure or a boiling temperature of a mixture is a bubble point when the source gives
the composition of the liquid and a dew point when it gives that of the vapor (the phase of the
composition, or of the point when the source does not say): the groups are those of the model,
named after its properties (`"Bubble pressure"`, `"Dew pressure"`, ...; see
[`mixture_property`](@ref)), and `group_weights` takes those names.

An activity coefficient or an activity is of one component, relative to its pure liquid; those relative to
infinite dilution are left out. The coefficients of a component at infinite dilution (a mole fraction of zero)
are a property of their own, `"Activity coefficient at infinite dilution"`, with its group, its weight in
`group_weights` and its statistics: they are most of the activity coefficients of the archive, and would
outweigh those at finite concentration in one group. A molality is converted with the molar masses of the
compound database, and a point without a pressure takes 101.325 kPa.

The mole fractions of two phases of a ternary are the points of a tie line: they are put together as
[`tie_lines`](@ref) does, and a model of three or more components calculates each one with a flash
between the two measured phases ([`tie_line_property`](@ref)).

# Outliers and weights of the points

A fit takes the points as they are, and a measurement that is far from all the others (a wrong
unit, a typing error, a sample that was not the compound) pulls it: a deviation of 30 % pulls five
times as hard as one of 1 % with the default [`HuberLoss`](@ref), and thirty times with least squares. Two keywords act on the points:

  - `outliers = nothing` (default: every point is used). With `outliers = true`, or a `NamedTuple`
    of the keywords of [`find_outliers`](@ref) (`outliers = (known_limits = Dict("Mass density" =>
    (0, 2500)),)`), the outliers of the selection are left out before the groups are made, and
    the results are kept in `data.screening` (see [`reasons`](@ref)). `disputed = :keep` (default)
    keeps the points that only one analysis questions, `:drop` leaves them out too. The
    selection must be one of the package (a database, a `points` result), not a table.
  - `weights = :equal` (default) makes every point count the same. `weights = :uncertainty`
    makes a point count as `1 / u^2`, with `u` the relative uncertainty of the point at `k = 2`
    (`unc_k2 / |value|`): the loss of each point is multiplied by its weight, which is divided by
    the mean of the group, so that the loss of a group stays on the same scale and only says which
    points count more. A relative uncertainty below `uncertainty_floor` (default `1e-4`) counts as
    `uncertainty_floor`, and the weights stay within a factor `weight_ratio` (default `100`) of
    the median one, so that a single point with a very small uncertainty does not become the
    fit. [`fit_helmholtz`](@ref) divides every row by its uncertainty by itself and does not use
    these weights. `missing_uncertainty` says what to do with a point that has no uncertainty:
    `:median` (default) gives it the median weight of its group, `:drop` leaves it out, and a
    number is the relative uncertainty to assume (`0.01` is 1 %).
  - Only measured values enter a fit: `method_kind = :experimental` (default; a kind or a list of
    the kinds of [`points`](@ref), or `nothing` for every kind) leaves out the values of a
    critical evaluation or of a prediction, and a value given only as a limit is always left out.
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
    critical_region = group_weights === :sum ? nothing : CriticalRegion(),
    outliers = nothing,
    disputed::Symbol = :keep,
    weights = :equal,
    missing_uncertainty = :median,
    uncertainty_floor::Real = 1.0e-4,
    weight_ratio::Real = 100.0,
    method_kind = :experimental,
    component_keys = nothing,
    duplicate = nothing,
    kwargs...,
)
    disputed in (:keep, :drop) ||
        throw(ArgumentError("disputed is :keep or :drop, got $(repr(disputed))"))
    weights in (:equal, :uncertainty) ||
        throw(ArgumentError("weights is :equal or :uncertainty, got $(repr(weights))"))
    (missing_uncertainty in (:median, :drop) || missing_uncertainty isa Real) || throw(
        ArgumentError(
            "missing_uncertainty is :median, :drop or a relative uncertainty, got $(repr(missing_uncertainty))",
        ),
    )
    uncertainty_floor > 0 || throw(ArgumentError("uncertainty_floor must be positive"))
    weight_ratio >= 1 || throw(ArgumentError("weight_ratio must be at least 1"))
    screening = OutlierResult[]
    source = experimental_values(source, method_kind, duplicate)
    # The repeated points are decided now: the other filters must not look for them again.
    selects = source isa DatabaseView && any(k -> !(k in PLOTDATA_KEYS), keys(kwargs))
    filters = selects ? (; kwargs..., duplicate = true) : values(kwargs)
    states = takes_states(model) ? collect(FIT_STATE_COLUMNS) : false
    components = model_components(model)
    mixture = components !== nothing && length(components) > 1
    table_options =
        mixture ?
        (; mixture = true, composition = :mole_fraction, composition_options(model)...) :
        needs_phases(model) ? (; mixture = true) : (;)
    d = if outliers === nothing
        plotdata(source; filters..., states, state_units = nothing, table_options)
    else
        selection, screening = screen_outliers(source, outliers, disputed; filters...)
        plotdata(
            selection;
            states,
            table_options,
            (k => v for (k, v) in pairs(filters) if k in PLOTDATA_KEYS)...,
        )
    end
    mixture && check_mixture_columns(d)
    # The mole fractions of the components of a model of a mixture, in its order, and the
    # property of the model that each point measures (see `mixture_property`).
    keys_ =
        !mixture ? String[] :
        component_keys === nothing ? component_keys_of(model) :
        model_compound_keys(components::Vector{String}, component_keys)
    amounts, fitted, component_column, ties = if mixture
        described_amounts!(
            solution_amounts!(
                mixture_amounts(d, keys_),
                d,
                keys_,
                () -> known_masses(model, keys_, source),
            ),
            model,
        ),
        mixture_properties(d, model, keys_, haskey(filters, :pressure)),
        property_components(d, keys_),
        fitted_tie_lines(d, model, keys_, () -> known_masses(model, keys_, source))
    else
        nothing, pure_targets(model, d, haskey(filters, :pressure)), nothing, nothing
    end
    density_column =
        states === false ? nothing : state_density(d, Float64(state_molar_mass(model)))
    weighted = weights === :uncertainty
    names = if property === nothing
        isempty(properties(d)) && throw(
            ArgumentError(
                "there are no points to fit: the selection is empty with these filters",
            ),
        )
        known = filter(properties(d)) do n
            supports_property(model, n) || mixture && supports_relative(model, n)
        end
        isempty(known) && throw(
            ArgumentError(
                "the model gives none of the properties of the data: $(join(repr.(properties(d)), ", "))",
            ),
        )
        known
    else
        property isa AbstractString ? [String(property)] : collect(String, property)
    end
    critical_region isa Union{Nothing,CriticalRegion} || throw(
        ArgumentError(
            "critical_region is a CriticalRegion or nothing, got $(repr(critical_region))",
        ),
    )
    mean, multipliers = group_multipliers(group_weights)
    property_column = column(d, :property)
    phase_column = column(d, :phase)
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
    mixture && place_activities!(fitted, amounts, component_column, d, model, keys_, source)
    mixture && place_tie_lines!(fitted, conditions, d, model, amounts, ties)
    mixture && place_henry!(fitted, amounts, component_column, d, keys_)
    values_ = (column(d, :value), column(d, :unit), column(d, :unc_k2))
    if mixture
        values_ = place_liquids!(fitted, component_column, conditions, d, amounts, values_)
        masses = () -> known_masses(model, keys_, source)
        values_ = place_mass_fractions!(fitted, component_column, d, ties, masses, values_)
        values_ = place_saturations!(
            fitted,
            amounts,
            component_column,
            d,
            model,
            keys_,
            masses,
            values_,
        )
        values_ = place_solubilities!(
            fitted,
            amounts,
            component_column,
            d,
            keys_,
            masses,
            values_,
        )
        values_ = place_binodals!(
            fitted,
            amounts,
            conditions,
            d,
            model,
            keys_,
            ties,
            masses,
            values_,
        )
        values_ = place_relative!(fitted, amounts, d, model, keys_, values_)
    end
    value_column, unit_column, uncertainty_column = values_
    condition(name) = get!(conditions, name) do
        mixture && name === :component && return component_column
        amounts !== nothing && is_composition_arg(name) ?
        composition_column(amounts, name) : conditions_si(d, name)
    end
    # the conditions as the model takes them for each property (`adapt_condition`)
    adapted = Dict{Tuple{String,Symbol},Vector{Float64}}()
    target_condition(target, a) = get!(adapted, (target, a)) do
        adapt_condition(model, target, a, condition(a), () -> condition(:temperature))
    end
    entries = Tuple{String,String,Tuple{Vararg{Symbol}},Vector{Int}}[]
    skipped = 0
    left_out = String[]
    needs_uncertainty = weighted && missing_uncertainty === :drop
    for name in names
        in_property = findall(==(name), property_column)
        isempty(in_property) && throw(
            ArgumentError(
                "the data have no points of $(repr(name)); they have $(join(repr.(properties(d)), ", "))",
            ),
        )
        # A model of a mixture can see several properties in one of the data (the bubble and
        # the dew pressure in a vapor pressure); a point that it cannot place is left out.
        targets = fitted !== nothing ? unique(fitted[in_property]) : [String(name)]
        for target in targets
            in_target =
                fitted !== nothing ? filter(i -> fitted[i] == target, in_property) :
                in_property
            if isempty(target)
                skipped += length(in_target)
                continue
            end
            args = model_args(model, target)
            columns = map(a -> target_condition(target, a), args)
            ip = density_column === nothing ? nothing : findfirst(==(:pressure), args)
            # a point without its pressure counts when it states its density instead
            conditions_known(i) =
                ip === nothing ? all(c -> isfinite(c[i]), columns) :
                all(j -> j == ip || isfinite(columns[j][i]), eachindex(columns)) &&
                (isfinite(columns[ip][i]) || isfinite(density_column[i]))
            usable = filter(
                i ->
                    isfinite(value_column[i]) &&
                    conditions_known(i) &&
                    (!needs_uncertainty || positive_finite(uncertainty_column[i])),
                in_target,
            )
            skipped += length(in_target) - length(usable)
            for phase in unique(phase_column[usable])
                rows = filter(i -> phase_column[i] == phase, usable)
                if !calculates_in_phase(model, target, phase)
                    skipped += length(rows)
                    push!(
                        left_out,
                        "$(length(rows)) points of $target, $phase (the model does not have this phase)",
                    )
                    continue
                end
                units = unique(unit_column[rows])
                length(units) == 1 || throw(
                    ArgumentError(
                        "the values of $(repr(name)) have several units ($(join(units, ", "))); give `unit = ...` to convert them",
                    ),
                )
                push!(entries, (target, phase, args, rows))
            end
        end
    end
    isempty(entries) && throw(
        ArgumentError(
            "there are no points to fit" *
            (isempty(left_out) ? "" : "; left out: " * join(left_out, ", ")),
        ),
    )
    join_entries!(entries, SOLUBILITY)
    join_entries!(entries, SATURATION)
    # the mole and the mass fractions of one property of the model are one group
    if mixture && MASS_FRACTION in names
        of_mass = unique(fitted[findall(==(MASS_FRACTION), property_column)])
        foreach(name -> join_entries!(entries, name), of_mass)
    end
    # and so are the values of a solution and those relative to its solvent
    if mixture && any(is_relative, names)
        foreach(name -> join_entries!(entries, name), values(RELATIVE_PROPERTIES))
    end
    # the groups whose values come from the states that other groups solve go after them
    sort!(entries; by = e -> group_rank(model, e[1]), alg = Base.Sort.MergeSort)
    link =
        mixture ? link_tie_lines!(equilibrium_links(d, entries, reference_of), ties) :
        nothing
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
    all_subsets = map(entries) do (name, phase, args, rows)
        if split === nothing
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
    end
    # the values of one experiment are in the same subset: the one of its first group
    link === nothing || split === nothing || same_subsets!(all_subsets, entries, link)
    substance = something(component_keys, components, Some(nothing))
    region, saturation =
        located_region(critical_region, model, critical_lookup(d, source, substance))
    Tc =
        !mixture && any(e -> is_density(e[1]), entries) ?
        known_critical_temperature(d, source, substance, model) : NaN
    groups = FitGroup[]
    for (e, (name, phase, args, rows)) in enumerate(entries)
        subsets = all_subsets[e]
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
        point_weights = if weighted
            uncertainty_weights(
                uncertainty_column[rows],
                value_column[rows],
                missing_uncertainty,
                Float64(uncertainty_floor),
                Float64(weight_ratio),
            )
        else
            Float64[]
        end
        link === nothing || (point_weights = shared_weights(point_weights, rows, link))
        whole = FitGroup(
            name,
            phase,
            unit_column[rows[1]],
            to_si,
            args,
            map(a -> target_condition(name, a)[rows], args),
            value_column[rows] .* to_si,
            reference_of[rows],
            ranges,
            get(multipliers, name, 1.0),
            point_weights,
            relative_uncertainty(uncertainty_column[rows], value_column[rows]),
            group_density(density_column, rows, args, condition),
            :all,
            Tc,
        )
        append!(groups, region_groups(whole, model, region, saturation, mean))
    end
    return FitData(
        groups,
        reference_keys,
        subset_of,
        split_by,
        mean,
        skipped,
        screening,
        multipliers,
        region,
        left_out,
    )
end

# ---- the region near the critical point -----------------------------------------------------

# What `group_weights` says: whether the loss of a group is its mean, and the multipliers.
function group_multipliers(group_weights)
    group_weights === :mean && return true, Dict{String,Float64}()
    group_weights === :sum && return false, Dict{String,Float64}()
    group_weights isa AbstractDict || throw(
        ArgumentError(
            "group_weights is :mean, :sum or a dictionary of properties, got $(repr(group_weights))",
        ),
    )
    all(k -> k isa AbstractString, keys(group_weights)) || throw(
        ArgumentError(
            "the keys of `group_weights` are names of properties; the weight of the points near the critical point is that of `critical_region = CriticalRegion(weight = ...)`",
        ),
    )
    return true, Dict{String,Float64}(String(k) => Float64(v) for (k, v) in group_weights)
end

# The region with its critical point (that of the user, or `measured()`, or that of the model) and the
# saturation pressure of the model; `nothing` when the points near the critical point are not apart.
function located_region(region, model, measured)
    none = (nothing, T -> NaN)
    region === nothing && return none
    components = model_components(model)
    components !== nothing && length(components) > 1 && return none
    context = region_context(model)
    point = region.point
    if point === nothing
        context === nothing && return none
        point = something(measured(), (; T = context.Tc, p = context.pc))
    end
    saturation = context === nothing ? (T -> NaN) : context.saturation
    return CriticalRegion(; region.radius, region.weight, point), saturation
end

# A function that gives the critical point measured in the points of `d` or, when the filters of the
# user left it out, in the database of `source` for the compound in `names`.
critical_lookup(d, source, names) =
    () -> something(
        critical_pair(critical_constants(d, :median)),
        database_critical_point(source, names),
        Some(nothing),
    )

database_critical_point(source, names) = critical_pair(database_constants(source, names))

# The critical constants measured for the compound in `names` in the database of `source`, or `nothing`.
database_constants(source, names) = nothing
database_constants(::Union{Database,DatabaseView}, ::Nothing) = nothing
function database_constants(source::Union{Database,DatabaseView}, names)
    db = source isa Database ? source : source.database
    try
        found = points(db; component = names, exact = true, match = :all)
        return critical_constants(experimental_values(found, :experimental, nothing))
    catch err
        # a compound or a property that the database does not have
        err isa ArgumentError || rethrow()
        return nothing
    end
end

# The critical temperature of a pure fluid: the measured one, in the points of `d` or in the database of `source`,
# or else the one that is a parameter of the model; `NaN` when neither is known.
function known_critical_temperature(d, source, names, model)
    measured(c) = c === nothing || c.temperature === nothing ? NaN : c.temperature.value
    for T in (
        () -> measured(critical_constants(d, :median)),
        () -> measured(database_constants(source, names)),
        () -> model_critical_temperature(model),
    )
        value = Float64(T())
        isfinite(value) && return value
    end
    return NaN
end

# The data with other weights of the properties or another region near the critical point, as `fit_data`
# would have made it. A region without its point takes that of the data.
function with_weights(data::FitData, model, group_weights, critical_region)
    mean, multipliers =
        group_weights === nothing ? (data.mean, data.group_weights) :
        group_multipliers(group_weights)
    known = data.critical_region === nothing ? nothing : data.critical_region.point
    region, saturation = located_region(critical_region, model, () -> known)
    whole, _ = joined_regions(data)
    groups = FitGroup[]
    for g in whole.groups
        scaled = with_fields(g; scale = get(multipliers, g.property, 1.0))
        append!(groups, region_groups(scaled, model, region, saturation, mean))
    end
    return with_fields(
        data;
        groups,
        mean,
        group_weights = multipliers,
        critical_region = region,
    )
end

# Tells the user what the region near the critical point is, how many points it has and their weight.
function notify_region(data::FitData)
    near = [g for g in data.groups if g.region === :near_critical]
    isempty(near) && return nothing
    n = sum(length, near)
    rows = map(near) do g
        weight = short(region_weight(data.critical_region, g.property))
        "\n  $(g.property), $(g.phase): $(length(g)) points, weight $weight"
    end
    @info "$n of the $(length(data)) points are near the critical point, $(data.critical_region)$(join(rows))\nTo change it before the fit: `plan = edit_plan(plan; critical_region = CriticalRegion(radius = 0.05, weight = 1.0))`"
    return nothing
end

# The points of a property and phase as one group, or as two when some are near the critical point.
# With a weight of 1 for the region, the share of the training points in the scale keeps the loss of the
# two together that of the one.
function region_groups(g::FitGroup, model, region, saturation, mean::Bool)
    it = findfirst(==(:temperature), g.args)
    (region === nothing || it === nothing) && return (g,)
    # (a virial coefficient depends on the temperature alone and has nothing special at the critical point)
    occursin("virial coefficient", g.property) && return (g,)
    ip = findfirst(==(:pressure), g.args)
    near = map(eachindex(g.y)) do i
        T = g.conditions[it][i]
        p = ip === nothing ? NaN : g.conditions[ip][i]
        # the pressure of a point that states its density is only needed near the critical temperature
        if !isfinite(p) &&
           !isempty(g.density) &&
           isfinite(g.density[i]) &&
           near_critical_temperature(region, T)
            p = Float64(state_pressure(model, g.density[i], T, ()))
            isfinite(p) || return false
        end
        near_critical(region, T, p, saturation)
    end
    weight = region_weight(region, g.property)
    all(near) && return (with_fields(g; region = :near_critical, scale = g.scale * weight),)
    train = g.ranges[1]
    inside = count(view(near, train))
    (inside == 0 || inside == length(train)) && return (g,)
    share = mean ? inside / length(train) : 1.0
    rest = mean ? 1 - share : 1.0
    return (
        group_part(g, .!near, g.scale * rest, :all),
        group_part(g, near, g.scale * share * weight, :near_critical),
    )
end

# The points of `g` where `keep` is true, in the same order.
function group_part(g::FitGroup, keep, scale::Real, region::Symbol)
    idx = findall(keep)
    part(v) = isempty(v) ? v : v[idx]
    stops = cumsum([count(view(keep, r)) for r in g.ranges])
    return with_fields(
        g;
        conditions = map(part, g.conditions),
        y = g.y[idx],
        reference = g.reference[idx],
        ranges = (1:stops[1], (stops[1]+1):stops[2], (stops[2]+1):stops[3]),
        scale = Float64(scale),
        weights = part(g.weights),
        uncertainty = part(g.uncertainty),
        density = part(g.density),
        region,
    )
end

# The data with the points near the critical point back in the group of their property and phase, and
# which points of each group they are.
function joined_regions(data::FitData)
    joined, near = FitGroup[], Vector{Bool}[]
    for g in data.groups
        mark = fill(g.region === :near_critical, length(g))
        # only a group near the critical point goes back: others with the same name are apart on purpose
        k =
            g.region === :all ? nothing :
            findfirst(
                o -> o.property == g.property && o.phase == g.phase && o.args == g.args,
                joined,
            )
        if k === nothing
            push!(joined, with_fields(g; region = :all))
            push!(near, mark)
        else
            near[k] = joined_columns(joined[k], g, near[k], mark)
            joined[k] = join_groups(joined[k], g)
        end
    end
    return with_fields(data; groups = joined), near
end

# A column of the points of two groups, sorted by subset.
joined_columns(a::FitGroup, b::FitGroup, va, vb) =
    reduce(vcat, ([va[a.ranges[k]]; vb[b.ranges[k]]] for k = 1:3))

function join_groups(a::FitGroup, b::FitGroup)
    # the columns that are empty stand for the same value at every point
    full(v, g, x) = isempty(v) ? fill(x, length(g)) : v
    both(va, vb) = joined_columns(a, b, va, vb)
    optional(name, x) =
        isempty(getfield(a, name)) && isempty(getfield(b, name)) ? Float64[] :
        both(full(getfield(a, name), a, x), full(getfield(b, name), b, x))
    stops = cumsum([length(a.ranges[k]) + length(b.ranges[k]) for k = 1:3])
    return with_fields(
        a;
        conditions = map(both, a.conditions, b.conditions),
        y = both(a.y, b.y),
        reference = both(a.reference, b.reference),
        ranges = (1:stops[1], (stops[1]+1):stops[2], (stops[2]+1):stops[3]),
        weights = optional(:weights, 1.0),
        uncertainty = optional(:uncertainty, NaN),
        density = optional(:density, NaN),
    )
end

positive_finite(x) = isfinite(x) && x > 0

# The subset of each value of an experiment of several values is the one of its value in the first
# group (in the order of `entries`).
function same_subsets!(all_subsets, entries, link)
    chosen = Dict{Int32,UInt8}()
    for (e, (_, _, _, rows)) in enumerate(entries)
        subsets = all_subsets[e]
        for (k, i) in enumerate(rows)
            l = link[i]
            l == 0 && continue
            subsets[k] = get!(chosen, l, subsets[k])
        end
    end
    return all_subsets
end

# The weights of the points of a group (empty when they count the same) when the values of one
# experiment share its weight: each of the `m` values of an experiment counts `1/m`.
function shared_weights(weights, rows, link)
    any(i -> link[i] != 0, rows) || return weights
    counts = Dict{Int32,Int}()
    for l in link
        l == 0 || (counts[l] = get(counts, l, 0) + 1)
    end
    out = isempty(weights) ? ones(length(rows)) : copy(weights)
    for (k, i) in enumerate(rows)
        l = link[i]
        l == 0 || (out[k] /= counts[l])
    end
    return out
end

# ---- mixtures ----------------------------------------------------------------------------

# A table made by `fit_data` for a mixture has the compounds of each point; one given as a table
# of points has to be made with `table(...; mixture = true, composition = :mole_fraction)`.
function check_mixture_columns(d::PlotData)
    names = keys(parent(d.table))
    all(in(names), (:compound1, :xphase1)) || throw(
        ArgumentError(
            "a model of a mixture needs the compounds of each point: give a selection " *
            "(`points(...)`), or a table made with `table(...; mixture = true, " *
            "composition = :mole_fraction)`",
        ),
    )
    return nothing
end

const INCHIKEY_PATTERN = r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$"

"""
    component_inchikey(name; database = nothing, online = true) -> String

The InChIKey of the compound `name` (a name, a CAS number, an InChIKey, ... as
[`lookup_compounds`](@ref) takes it), from the compound database of the package
([`compound_database`](@ref)), and from PubChem with `online = true` when the database does not
have it. [`fit_data`](@ref) uses it to find the components of a model of a mixture in the
systems of the data. A text that is already an InChIKey is returned as it is. Of several compounds with
that name, it is the one that has it as its main name or, if none does, as its IUPAC name.
"""
function component_inchikey(
    name::AbstractString;
    database::Union{Nothing,CompoundDB} = nothing,
    online::Bool = true,
)
    occursin(INCHIKEY_PATTERN, name) && return String(name)
    db = database === nothing ? compound_database() : database
    found = lookup_compounds(db, name; online, choose = :all)
    exact = findall(k -> k ∉ (:contains, :similar), found.match)
    keys_ = values_by_main_name(db, found, exact, name) do rows
        unique(filter(!isempty, found.inchikey[rows]))
    end
    isempty(keys_) && throw(
        ArgumentError(
            "no compound with an InChIKey is called $(repr(name)) in the compound database" *
            (online ? " or in PubChem" : "") *
            "; give the InChIKeys of the components to `fit_data` (`component_keys = [...]`)",
        ),
    )
    length(keys_) == 1 || throw(
        ArgumentError(
            "$(repr(name)) is more than one compound ($(join(keys_, ", "))); give the InChIKeys " *
            "of the components to `fit_data` (`component_keys = [...]`)",
        ),
    )
    return keys_[1]
end

# The different values that `values_of(rows)` gives for the records `rows` of `found`, all with the name `name`. When they
# are several, it is the one of the records with `name` as their main name, or else as their IUPAC name, if those have
# only one: PubChem lists "methanol" among the names of 1,4-benzodioxane-2-methanol too.
function values_by_main_name(
    values_of::F,
    db::CompoundDB,
    found,
    rows,
    name::AbstractString,
) where {F}
    values_ = values_of(rows)
    length(values_) > 1 || return values_
    wanted = normalize_name(name)
    for main in (i -> found.name[i], i -> db.iupac[found.id[i]])
        same = values_of(filter(i -> normalize_name(main(i)) == wanted, rows))
        length(same) == 1 && return same
    end
    return values_
end

# The identities of the components of a model, as `table(...; mixture = true)` writes them.
function model_compound_keys(components::AbstractVector{<:AbstractString}, given)
    length(given) == length(components) || throw(
        DimensionMismatch(
            "component_keys has $(length(given)) entries and the model $(length(components)) components",
        ),
    )
    return [component_inchikey(String(c)) for c in given]
end

# The mole fraction of each component of the model at each point, one column per component:
# the amounts of the system put in the order of the model, `0` for a component that the system
# does not have and `1` for the one of a pure substance. `NaN` in every column for a point
# whose system has a compound that the model does not have, or an amount that is not known.
function mixture_amounts(d::PlotData, keys_::AbstractVector{<:AbstractString})
    t = parent(d.table)
    n = length(column(d, :property))
    position = Dict{String,Int}(k => i for (i, k) in enumerate(keys_))
    out = [zeros(n) for _ in keys_]
    compound = (t.compound1, t.compound2, t.compound3)
    amount = (t.x1, t.x2, t.x3)
    @inbounds for i = 1:n
        nc = count(c -> !isempty(c[i]), compound)
        ok = nc > 0
        for j = 1:nc
            k = get(position, compound[j][i], 0)
            x = nc == 1 ? 1.0 : amount[j][i]
            if k == 0 || !isfinite(x)
                ok = false
                break
            end
            out[k][i] = x
        end
        if !ok
            for c in out
                c[i] = NaN
            end
        end
    end
    return out
end

# The amounts without those of the points that the model does not describe (`takes_composition`).
function described_amounts!(amounts, model)
    for i in eachindex(first(amounts))
        x = [c[i] for c in amounts]
        all(isfinite, x) && !takes_composition(model, x) || continue
        foreach(c -> c[i] = NaN, amounts)
    end
    return amounts
end

# The component of the model that the property of each point refers to (the mole fraction of a
# component in a phase), as its position in the model; `NaN` for a property of the whole system.
function property_components(d::PlotData, keys_::AbstractVector{<:AbstractString})
    t = parent(d.table)
    :property_compound in keys(t) || return fill(NaN, length(column(d, :property)))
    position = Dict{String,Int}(k => i for (i, k) in enumerate(keys_))
    return [Float64(get(position, c, 0)) for c in t.property_compound]
end

# The experiment of each point of a bubble or a dew point or of a flash, as a number: the values
# that one experiment measured together (the temperature of a bubble point and the composition of
# its vapor) have the same reference, the same conditions and the same composition, and in the
# archive each is a point of its own. `0` for a point that no other point of `entries` shares.
function equilibrium_links(d::PlotData, entries, reference_of)
    t = parent(d.table)
    T, p = column(d, :temperature), column(d, :pressure)
    x = (t.x1, t.x2, t.x3)
    key(i) = (reference_of[i], T[i], p[i], x[1][i], x[2][i], x[3][i])
    owners = Dict{Tuple{Int32,Float64,Float64,Float64,Float64,Float64},Vector{Int}}()
    for (e, (target, _, _, rows)) in enumerate(entries)
        is_fluid_saturation(target) || continue
        for i in rows
            push!(get!(owners, key(i), Int[]), e)
        end
    end
    link = zeros(Int32, length(T))
    number = Dict{Tuple{Int32,Float64,Float64,Float64,Float64,Float64},Int32}()
    for (target, _, _, rows) in entries
        is_fluid_saturation(target) || continue
        for i in rows
            k = key(i)
            length(unique(owners[k])) > 1 || continue
            link[i] = get!(number, k, Int32(length(number) + 1))
        end
    end
    return link
end

# The column of the condition `:zk` of a mixture.
function composition_column(amounts, name::Symbol)
    s = String(name)
    s[1] == 'z' || throw(
        ArgumentError(
            "a model of a mixture takes the composition as :z1, :z2, ... (mole fractions in its order), got $(repr(name))",
        ),
    )
    k = parse(Int, SubString(s, 2))
    1 <= k <= length(amounts) || throw(
        ArgumentError("the model has $(length(amounts)) components, not a component $k"),
    )
    return amounts[k]
end

# A solid phase of the closed list of ThermoML (or a phase that a user calls solid): a crystal, a
# metastable crystal or a glass, not a liquid crystal.
is_solid_phase(phase::AbstractString) =
    startswith(phase, "Crystal") ||
    phase == "Metastable crystal" ||
    phase == "Glass" ||
    startswith(lowercase(phase), "solid")

has_solid_phase(phases::AbstractString) =
    any(p -> is_solid_phase(strip(p)), eachsplit(phases, ';'))

# The properties of the saturation line that the archive has for a liquid and for a solid alike.
const SOLID_OR_LIQUID = (
    "Vapor or sublimation pressure",
    "Boiling temperature at pressure P",
    "Molar enthalpy of vaporization or sublimation",
    "Molar entropy of vaporization or sublimation",
)

# The property of the model that each point of a pure fluid measures, when some of them are of
# sublimation (`sublimation_property`); `nothing` when every point measures the property of its name.
function sublimation_targets(d::PlotData, model)
    property, phase = column(d, :property), column(d, :phase)
    solid = findall(
        i -> property[i] in SOLID_OR_LIQUID && is_solid_phase(phase[i]),
        eachindex(property),
    )
    isempty(solid) && return nothing
    targets = String.(property)
    for i in solid
        targets[i] = sublimation_property(model, property[i])
    end
    out = count(i -> isempty(targets[i]), solid)
    out == 0 ||
        @info "$out points of sublimation stay out of the fit: the model has no solid whose equilibrium with the vapor it calculates"
    return targets
end

# The property of a model of a pure fluid that each point measures, `""` for a point that it does not describe and
# `nothing` when each one measures the property of its name; `all_pressures` when the user chose the pressures.
pure_targets(model, d, all_pressures::Bool) =
    described_targets(sublimation_targets(d, model), model, d, all_pressures)

# The targets without the points that the model does not describe.
function described_targets(targets, model, d::PlotData, all_pressures::Bool)
    described = described_points(model, d, nothing, all_pressures)
    all(described) && return targets
    out = targets === nothing ? String.(column(d, :property)) : targets
    out[.!described] .= ""
    return out
end

# Which points have a phase and a pressure that the model describes, with a notice of the others. `keys_` are the
# compounds of a mixture (`nothing` for a pure fluid).
function described_points(model, d::PlotData, keys_, all_pressures::Bool)
    phase, pressure = column(d, :phase), conditions_si(d, :pressure)
    memo = Dict{String,Bool}()
    phases = [get!(() -> describes_phase(model, p), memo, p) for p in phase]
    n = count(!, phases)
    n == 0 ||
        @info "$n points stay out of the fit: the model does not describe their phase ($(join(sort!(unique(phase[.!phases])), ", ")))"
    limit = all_pressures ? nothing : pressure_limit(model)
    limit === nothing && return phases
    amounts = keys_ === nothing ? Vector{Float64}[] : mixture_amounts(d, keys_)
    # (a pressure that the data do not state is not above any)
    temperature = conditions_si(d, :temperature)
    pressures = map(eachindex(phase)) do i
        !(pressure[i] > limit(phase[i], temperature[i], map(a -> a[i], amounts)))
    end
    n = count(phases .& .!pressures)
    n == 0 ||
        @info "$n points stay out of the fit: their pressure is above the range of the model; `pressure = (lowest, highest)` in kPa takes the points that you choose"
    return phases .& pressures
end

# Whether a model of a pure fluid needs the phases that coexist in each point (`phases` of the table).
needs_phases(model) = false

# A bubble or a dew point, or the phases of a flash: an equilibrium of a liquid and a vapor only.
is_fluid_saturation(property::AbstractString) =
    startswith(property, "Bubble ") ||
    startswith(property, "Dew ") ||
    startswith(property, "Equilibrium ") ||
    startswith(property, "Three-phase ")

# The property of the model that each point measures (`""` when it cannot place the point): the
# phase of the composition is the one of the first component whose phase the source gives, and
# the phase of the point otherwise. A point whose system has a solid phase (the frost point of
# carbon dioxide in a gas, which the archive gives as a vapor pressure of the mixture) is not a
# bubble or a dew point, and is left out.
function mixture_properties(
    d::PlotData,
    model,
    keys_ = component_keys_of(model),
    all_pressures::Bool = false,
)
    t = parent(d.table)
    property, phase = column(d, :property), column(d, :phase)
    temperature, pressure = column(d, :temperature), column(d, :pressure)
    xphase = (t.xphase1, t.xphase2, t.xphase3)
    system_phases = :phases in keys(t) ? t.phases : nothing
    memo = Dict{Tuple{String,String,String,Bool,Bool},String}()
    solubilities = supports_property(model, SOLUBILITY)
    described = described_points(model, d, keys_, all_pressures)
    # (the mass fractions of a binary are its mole fractions once they are converted)
    measured(i) =
        property[i] == MASS_FRACTION && isempty(t.compound3[i]) ? MOLE_FRACTION :
        get(RELATIVE_PROPERTIES, property[i], property[i])
    return map(eachindex(property)) do i
        described[i] || return ""
        if system_phases !== nothing &&
           isempty(t.compound3[i]) &&
           has_three_fluids(system_phases[i])
            known = isfinite(temperature[i]), isfinite(pressure[i])
            three = three_phase_property(model, measured(i), known...)
            three === nothing || return three
        end
        j = findfirst(c -> !isempty(c[i]), xphase)
        where_ = j === nothing ? phase[i] : xphase[j][i]
        known_T, known_p = isfinite(temperature[i]), isfinite(pressure[i])
        target = get!(memo, (measured(i), where_, phase[i], known_T, known_p)) do
            something(
                mixture_property(model, measured(i), where_, phase[i], known_T, known_p),
                "",
            )
        end
        solid = system_phases !== nothing && has_solid_phase(system_phases[i])
        solid &&
            solubilities &&
            is_solubility(property[i], phase[i], system_phases[i]) &&
            takes_solubility(model, phase[i]) &&
            return SOLUBILITY
        target == SOLID_LIQUID_TEMPERATURE &&
            system_phases !== nothing &&
            is_compound_crystal(system_phases[i]) &&
            return ""
        return solid && is_fluid_saturation(target) ? "" : target
    end
end

"""
    three_phase_property(model, property, has_temperature, has_pressure) -> Union{Nothing,String}

The property of `model` that a point of a binary with two liquids and a vapor in equilibrium measures, when the source
gives its temperature or its pressure; `nothing`, the default, when the model does not calculate it.
"""
three_phase_property(model, property, has_temperature::Bool, has_pressure::Bool) = nothing

# Two liquids and a gas, and no other phase.
function has_three_fluids(phases::AbstractString)
    names = strip.(split(phases, ';'))
    return length(names) == 3 &&
           count(is_gas_phase, names) == 1 &&
           count(startswith("Liquid"), names) == 2
end

# The keywords of `plotdata` itself (the others select the points).
# The state columns from which `fit_data` reads the density of a point without its pressure.
const FIT_STATE_COLUMNS = (:amount_density, :molar_volume, :mass_density, :specific_volume)

# The amount density (mol/m3) that each point of `d` states, from the first of its state columns
# (in SI) that it fills; `M` (kg/mol) converts a mass basis, `NaN` where it cannot.
function state_density(d::PlotData, M::Float64)
    t = parent(d.table)
    out = fill(NaN, length(column(d, :property)))
    names = keys(t)
    for (name, f) in (
        :amount_density => identity,
        :molar_volume => inv,
        :mass_density => (x -> x / M),
        :specific_volume => (x -> 1 / (x * M)),
    )
        name in names || continue
        c = t[name]
        @inbounds for i in eachindex(out)
            if !isfinite(out[i]) && isfinite(c[i])
                ρ = f(c[i])
                (isfinite(ρ) && ρ > 0) && (out[i] = ρ)
            end
        end
    end
    return out
end

# The densities of the points `rows` of a group: `NaN` where a point has its pressure, and empty
# when every point has it.
function group_density(density_column, rows, args, condition)
    density_column === nothing && return Float64[]
    ip = findfirst(==(:pressure), args)
    ip === nothing && return Float64[]
    p = condition(:pressure)
    any(i -> !isfinite(p[i]) && isfinite(density_column[i]), rows) || return Float64[]
    return [isfinite(p[i]) ? NaN : density_column[i] for i in rows]
end

const PLOTDATA_KEYS = (:unit, :temperature_unit, :pressure_unit, :sortby, :this_work)

# The selection without the outliers: the points of `source` that `kwargs` select, screened with
# `find_outliers`. A database has one part for each dataset, and each part is screened by itself.
function screen_outliers(source, options, disputed::Symbol; kwargs...)
    opts = if options === true
        (;)
    elseif options isa NamedTuple
        options
    elseif options isa AbstractDict
        NamedTuple(Symbol(k) => v for (k, v) in options)
    else
        throw(
            ArgumentError(
                "outliers is `true` or the keywords of `find_outliers` as a NamedTuple, got $(repr(options))",
            ),
        )
    end
    source isa Union{PlotData,PointTable} && throw(
        ArgumentError(
            "the outliers are found in a selection of the database (`points(...)`), not in a table of points",
        ),
    )
    selectors = (k => v for (k, v) in kwargs if !(k in PLOTDATA_KEYS))
    selection = if source isa Dataset
        DataView(source)
    elseif isempty(selectors)
        source
    else
        points(source; selectors...)
    end
    results = OutlierResult[]
    keep(result) = begin
        push!(results, result)
        mask =
            disputed === :keep ? result.category .!= OUTLIER : result.category .== KEPT
        DataView(result.input.dataset, result.input.rows[mask])
    end
    screened = if selection isa DataView
        keep(find_outliers(selection; opts...))
    elseif selection isa DatabaseView
        parts = [keep(find_outliers(part; opts...)) for part in selection.parts]
        DatabaseView(selection.database, selection.index, parts, selection.repeats)
    else
        throw(
            ArgumentError(
                "the outliers are found in a selection of the package, got a $(typeof(selection))",
            ),
        )
    end
    return screened, results
end

# The relative uncertainty of each point (the expanded one of the table over the value), `NaN`
# where the table gives none.
relative_uncertainty(unc::AbstractVector{Float64}, value::AbstractVector{Float64}) = [
    positive_finite(unc[i]) && value[i] != 0 ? unc[i] / abs(value[i]) : NaN for
    i in eachindex(unc)
]

# The weight of each point, `1 / u^2` with `u` its relative uncertainty (at least `floor`):
# the points without an uncertainty take the median weight (`:median`) or the weight of the
# relative uncertainty `missing_uncertainty`; the weights stay within a factor `ratio` of the median
# and their mean is 1.
function uncertainty_weights(
    unc::AbstractVector{Float64},
    value::AbstractVector{Float64},
    missing_uncertainty,
    floor::Float64,
    ratio::Float64,
)
    n = length(unc)
    relative = relative_uncertainty(unc, value)
    known = filter(isfinite, relative)
    isempty(known) && missing_uncertainty isa Symbol && return ones(n)
    w = [isfinite(u) ? 1 / max(u, floor)^2 : NaN for u in relative]
    middle = isempty(known) ? NaN : median!(filter(isfinite, w))
    fill_in = if missing_uncertainty isa Real
        1 / max(Float64(missing_uncertainty), floor)^2
    else
        middle
    end
    for i = 1:n
        isfinite(w[i]) || (w[i] = fill_in)
    end
    centre = median!(copy(w))
    clamp!(w, centre / ratio, centre * ratio)
    return w ./ (sum(w) / n)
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
are Gaussian and the same for every point.
"""
struct SquaredLoss <: AbstractLoss end

"""
    HuberLoss(delta = 5.0)

The loss that is `r^2 / 2` for `abs(r) <= delta` and grows linearly after that, so that a point
that is far from the others (a measurement that is a literature outlier, or a point that the
model cannot reach) pulls the fit less than in least squares. `delta` is in the unit of the
deviation (percent by default). The default of a fit: 5 % is within the uncertainty that many apparatus
have, so a deviation up to it is expected and counts as in least squares. Give a smaller one for data of
reference (`HuberLoss(1.0)`).
"""
struct HuberLoss <: AbstractLoss
    delta::Float64
    function HuberLoss(delta::Real = 5.0)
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
function group_calculated(
    g::FitGroup,
    model,
    range::UnitRange{Int},
    ::Type{T};
    estimated::Union{Nothing,AbstractVector{Bool}} = nothing,
) where {T}
    calc = Vector{T}(undef, length(range))
    conds =
        has_states(g, range) ? model_conditions(g, model, range) :
        map(c -> view(c, range), g.conditions)
    # the measured values start the solvers of the model (a bubble point from the measured pressure).
    # The compiler does not see the model from here: it would otherwise compile a whole fit at once, with every solver of
    # the equation in each kind of dual number, which took more than 20 minutes for a mixture. `calc` has its type anyway.
    invokelatest(
        evaluate_near!,
        calc,
        model,
        g.property,
        conds,
        start_values(g, range);
        phase = g.phase,
        estimated,
    )
    return calc
end

# The densities of a fluid, which have one value for each root of an equation of state.
const DENSITIES = ("Mass density", "Amount density", "Molar volume")
is_density(property::AbstractString) = property in DENSITIES

# Whether the critical temperature decides which points of a property and phase start from the measured value.
starts_by_temperature(property, phase) = startswith(phase, "Fluid") && is_density(property)

"""
    start_values(g::FitGroup, range) -> AbstractVector

The measured values from which a model starts its search at the points `range` of `g` (the `guess` of
[`evaluate_near!`](@ref)), `NaN` where it starts from its own estimate.

The source calls a pure fluid `Fluid` when it does not say whether it is the liquid or the gas. Below the
critical temperature an equation can have both roots at the pressure and temperature of such a point. The stable
one changes with the parameters next to the vapor pressure: the density jumps from the liquid to the gas, the loss
has a step, and a solver with derivatives stops before it. The root next to the measured density is the
one of the measured phase, and it moves smoothly. The density of a pure fluid starts from
the measured value in the points of `Fluid` below the critical temperature, or in every point when no critical
temperature is known. The points of a mixture always start from the measured value.
"""
function start_values(g::FitGroup, range::UnitRange{Int})
    y = view(g.y, range)
    Tc = g.critical_temperature
    it = findfirst(==(:temperature), g.args)
    is_density(g.property) || return y
    (isfinite(Tc) && it !== nothing) || return y
    starts_by_temperature(g.property, g.phase) || return fill(NaN, length(range))
    T = view(g.conditions[it], range)
    return [T[i] < Tc ? y[i] : NaN for i in eachindex(y, T)]
end

"""
    model_conditions(g::FitGroup, model, range) -> Tuple

The conditions of the points `range` of `g`, with the pressure of a point that states its density
(see [`FitGroup`](@ref)) taken from [`state_pressure`](@ref) of `model`, so that a model of
`(p, T)` evaluates it at that state. The pressure column has the element type of that pressure (a
dual number while the parameters are differentiated).
"""
function model_conditions(g::FitGroup, model, range::UnitRange{Int})
    ip = findfirst(==(:pressure), g.args)
    it = findfirst(==(:temperature), g.args)
    conds = map(c -> view(c, range), g.conditions)
    (ip === nothing || it === nothing || !has_states(g, range)) && return conds
    xs = Tuple(j for (j, a) in enumerate(g.args) if is_composition_arg(a))
    composition(i) = map(j -> g.conditions[j][i], xs)
    pressure(i) =
        isfinite(g.density[i]) ?
        state_pressure(model, g.density[i], g.conditions[it][i], composition(i)) :
        g.conditions[ip][i]
    p0 = [pressure(i) for i in range]
    p = convert(Vector{mapreduce(typeof, promote_type, p0)}, p0)
    return ntuple(j -> j == ip ? p : conds[j], length(conds))
end

"""
    fit_residuals(data, model; subset = :all, deviation = PropertyDeviations()) -> Vector{Vector{Float64}}

The deviation of the values of `model` from the measured ones for each group of `data` (the
order of `data.groups`), in the points of `subset`. `NaN` where the model gives no value.
"""
function fit_residuals(
    data::FitData,
    model::AbstractModel;
    subset::Symbol = :all,
    deviation = PropertyDeviations(),
)
    deviations = property_deviations(deviation)
    return map(data.groups) do g
        range = subset_range(g, subset)
        calc = group_calculated(g, model, range, Float64)
        spec = deviation_of(deviations, g)
        deviation!(Vector{Float64}(undef, length(range)), view(g.y, range), calc, spec)
    end
end

# The deviation of a group, with the scale of its measured values (of all its points, so that it is the same in every subset).
deviation_of(d, g::FitGroup) = with_scale(deviation_of(d, g.property), g.y)

function group_loss(
    g::FitGroup,
    model,
    loss::AbstractLoss,
    range::UnitRange{Int},
    spec::DeviationSpec,
    penalty::Real,
    mean::Bool,
    ::Type{T},
    balance::Real = 1.0,
) where {T}
    n = length(range)
    n == 0 && return zero(T)
    # a point without a value of the model gets its estimate, where the model has one (see
    # `evaluate_near!`), and the `penalty` otherwise
    calc = group_calculated(g, model, range, T; estimated = Vector{Bool}(undef, n))
    factor = unit_factor(spec)
    total = zero(T)
    w = g.weights
    weighted = !isempty(w)
    @inbounds for i = 1:n
        r = factor * deviation_value(spec, g.y[range[i]], calc[i])
        spec.absolute_value && (r = abs(r))
        term = loss_value(loss, isnan(r) ? T(penalty) : r)
        total += weighted ? w[range[i]] * term : term
    end
    return balance * g.scale * (mean ? total / n : total)
end

"""
    fit_loss(data, model; loss = HuberLoss(), subset = :train, deviation = PropertyDeviations(),
             penalty = 1e3, T = Float64) -> T

The loss of `model` on the points of `subset` of `data`: the sum over the groups of the loss of
each group (its mean or its sum, see [`fit_data`](@ref)) times its multiplier (and, when `balance`
has one number for each group, times that: the automatic balance of [`fit_parameters`](@ref)). A point where the
model gives no value (a `NaN`) counts as a deviation of `penalty`, so that a search is pushed
away from the parameters where the model is not defined, instead of stopping at a `NaN`. `deviation` is
one [`DeviationSpec`](@ref) or that of each property ([`PropertyDeviations`](@ref)). `T` is the
element type of the values of the model: give the one of the parameters (a dual number) to
differentiate the loss.
"""
function fit_loss(
    data::FitData,
    model::AbstractModel;
    loss::AbstractLoss = HuberLoss(),
    subset::Symbol = :train,
    deviation = PropertyDeviations(),
    penalty::Real = 1.0e3,
    T::Type = Float64,
    balance::AbstractVector{<:Real} = Float64[],
)
    npoints(data, subset) > 0 || throw(
        ArgumentError("there are no points in the subset $(repr(subset)) of the data"),
    )
    deviations = property_deviations(deviation)
    total = zero(T)
    for (i, g) in enumerate(data.groups)
        total += group_loss(
            g,
            model,
            loss,
            subset_range(g, subset),
            deviation_of(deviations, g),
            penalty,
            data.mean,
            T,
            isempty(balance) ? 1.0 : balance[i],
        )
    end
    return total
end

"""
    plotdata(data::FitData; property = nothing, subset = :all, database = nothing,
             pressure_unit = "kPa") -> PlotData

The points of a fit as data of a figure, with the properties as the fit reads them: the vapour
pressure of a mixture is a `"Bubble pressure"` or a `"Dew pressure"`, the mole fraction of a phase
a `"Bubble vapor mole fraction at temperature"`, and so on, which a model of a mixture can
calculate. So every figure that compares a model with the data ([`plot_residuals`](@ref),
[`plot_parity`](@ref), [`plot_deviation_map`](@ref), [`plot_comparison`](@ref)) shows the
deviations that the fit sees, for any model:

```julia
d = fit_data(selection, model)
plot_residuals(plotdata(d; property = "Bubble pressure", database = db);
               model = ["start" => start, "fitted" => result.model],
               args = (:pressure, :temperature, :x1, :x2))
```

`property` keeps the groups of one property (a model is evaluated for one property at a time;
`unique(g.property for g in d.groups)` lists them), `subset` the points of `:train`, `:validation`, `:test` or
`:all` (the column `subset` says which one each point is in, for [`plot_subset_scores`](@ref)). The values are in the unit of the data, the temperature in kelvin and the pressure in
`pressure_unit`. `args` of a model are those of the fit (`(:pressure, :temperature, :x1, :x2)`
for a binary mixture). `database` (the database or a view of it) gives the authors of the
references, for the legend; without it the references are named by their DOI.
"""
function plotdata(
    data::FitData;
    property = nothing,
    subset::Symbol = :all,
    database = nothing,
    pressure_unit::AbstractString = "kPa",
    calc = nothing,
)
    groups = [g for g in data.groups if property === nothing || g.property == property]
    isempty(groups) && throw(
        ArgumentError(
            "the data of the fit have no group of $(repr(property)); they have $(join(unique(g.property for g in data.groups), ", "))",
        ),
    )
    to_pa = PRESSURE_TO_PASCAL[pressure_unit]
    n = sum(g -> length(subset_range(g, subset)), groups)
    source, doi = Vector{String}(undef, n), Vector{String}(undef, n)
    year = Vector{Int16}(undef, n)
    prop, phase, unit = (Vector{String}(undef, n) for _ = 1:3)
    temperature, pressure, value = (fill(NaN, n) for _ = 1:3)
    xs = ntuple(_ -> fill(NaN, n), 3)
    # the other conditions of the models (the composition in the order of a model, `:z1`, ...)
    others = Dict{Symbol,Vector{Float64}}(
        a => fill(NaN, n) for g in groups for
        a in g.args if !(a in (:temperature, :pressure, :x1, :x2, :x3))
    )
    subsets = Vector{String}(undef, n)
    k = 0
    for g in groups, i in subset_range(g, subset)
        k += 1
        subsets[k] = string(FIT_SUBSETS[findfirst(r -> i in r, g.ranges)])
        parts = split(data.references[g.reference[i]], '|')
        source[k] = parts[1]
        doi[k] = length(parts) > 1 ? parts[2] : ""
        year[k] = length(parts) > 2 ? something(tryparse(Int16, parts[3]), Int16(0)) : 0
        prop[k], phase[k], unit[k] = g.property, g.phase, g.unit
        value[k] = g.y[i] / g.to_si
        for (a, c) in zip(g.args, g.conditions)
            if a === :temperature
                temperature[k] = c[i]
            elseif a === :pressure
                pressure[k] = c[i] / to_pa
            elseif a in (:x1, :x2, :x3)
                xs[parse(Int, string(a)[2])][k] = c[i]
            else
                others[a][k] = c[i]
            end
        end
    end
    columns = (;
        source,
        doi,
        year,
        components = fill("", n),
        xkind = fill("Mole fraction", n),
        property = prop,
        method = fill("", n),
        phase,
        temperature,
        pressure,
        x1 = xs[1],
        x2 = xs[2],
        x3 = xs[3],
        value,
        unit,
        unc_k2 = fill(NaN, n),
        subset = subsets,
    )
    names = sort!(collect(keys(others)))
    columns = merge(columns, NamedTuple{Tuple(names)}(Tuple(others[a] for a in names)))
    refs = Dict{RefKey,RefInfo}()
    if database !== nothing
        for d in unique(doi)
            isempty(d) && continue
            view = points(database; doi = d)
            for part in (view isa DatabaseView ? view.parts : (view,))
                reference_infos(part, refs)
            end
        end
    end
    return PlotData(PointTable(columns, "K", pressure_unit), calc, refs)
end

"""
    ModelComparison(data::FitData; model, labels = nothing, subset = :all, database = nothing)

The comparison of models on the points of a fit, each property with the conditions that the fit
gives to the model (the composition in its order, the temperature of a bubble point, ...): the
same as `ModelComparison(plotdata(data; subset, database); model, labels, args)` with the `args`
of each group of the fit.
"""
function ModelComparison(
    data::FitData;
    model,
    labels = nothing,
    subset::Symbol = :all,
    database = nothing,
)
    args = Dict{Any,Any}(g.property => g.args for g in data.groups)
    return ModelComparison(plotdata(data; subset, database); model, labels, args)
end
