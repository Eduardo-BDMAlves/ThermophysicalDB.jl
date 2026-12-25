# Statistics of the deviation of a fitted model from the data: by subset (training, validation, test), by
# property and phase, and by region of the state (compressed liquid, vapor, gas, near the critical point).
#
# The same function serves every kind of fit: it needs a model that [`evaluate!`] can evaluate at the points of
# the groups of a `FitData`, and, for the regions, a `region_context` (the critical point and the saturation
# pressure of the model), which a package extension supplies for the equations of Clapeyron.

# ---- the deviation that fits a property ---------------------------------------------------------------

# Names (lower case, parts) of the properties that are positive by nature: a relative deviation of those is
# bounded below by -100 % and above by +infinity, so a model that is half of the data and one that is twice
# do not weigh the same; the log of the ratio does.
const POSITIVE_PROPERTIES = (
    "density",
    "heat capacity",
    "speed of sound",
    "compressibility",
    "vapor or sublimation pressure",
    "viscosity",
    "thermal conductivity",
    "surface tension",
    "volume",
    "boiling",
    "melting",
)

"""
    positive_property(name) -> Bool

Whether the property named `name` (a ThermoML name) is positive by nature (a density, a heat capacity, the speed
of sound, a compressibility, a vapor pressure, a viscosity...). Properties that change sign or have a reference
(a virial coefficient, an enthalpy, a Joule-Thomson coefficient) are not.
"""
positive_property(name::AbstractString) =
    any(p -> occursin(p, lowercase(name)), POSITIVE_PROPERTIES)

"""
    auto_deviation(property; unit = :percent) -> DeviationSpec

The deviation that reads best for `property`: `:log` (`ln(exp / calc)`) for a positive property, which treats
a model that is half of the data and one that is twice alike, and `:absolute` (in the unit of the property)
for the others, where a relative error is not defined near zero.
"""
auto_deviation(property::AbstractString; unit::Symbol = :percent) =
    positive_property(property) ? DeviationSpec(:log; unit) : DeviationSpec(:absolute)

# ---- regions of the state -------------------------------------------------------------------------------

"""
    RegionOptions(; critical_below, critical_above, rule)

The regions of the state of the statistics of a fit, from the reduced temperature `Tr = T / Tc` and pressure
`pr = p / pc` and the saturation pressure of the model:

| region | rule |
|:---|:---|
| `:near_critical` | `Tr` and `pr` both at least `1 - critical_below`, and at least one of them at most `1 + critical_above` |
| `:compressed_liquid` | `Tr < 1` and `p` above the saturation pressure |
| `:vapor` | `Tr < 1` and `p` at or below the saturation pressure |
| `:gas` | `Tr >= 1` and not near the critical point |
| `:saturation` | points with no pressure (vapor pressures, saturated densities) below `Tc` |

The first rule that holds counts. The defaults are `critical_below = 0.05` and `critical_above = 0.10`: the
supercritical region only a little above `Tc` or `pc`, extended slightly below them. With `rule = :both`, which
[`fit_data`](@ref) uses for its group near the critical point, `Tr` and `pr` are both at most `1 + critical_above`:
the dense fluid far above `pc` and the gas far above `Tc` are out. The default, `:either`, is the rule of the table.
"""
Base.@kwdef struct RegionOptions <: AbstractFitOptions
    critical_below::Float64 = 0.05
    critical_above::Float64 = 0.10
    rule::Symbol = :either
    function RegionOptions(critical_below, critical_above, rule = :either)
        0 <= critical_below < 1 || throw(
            ArgumentError(
                "`critical_below` of RegionOptions is in [0, 1), got $critical_below",
            ),
        )
        check_positive(:RegionOptions, :critical_above, critical_above; strict = false)
        check_choice(:RegionOptions, :rule, rule, (:either, :both))
        return new(critical_below, critical_above, rule)
    end
end

"The regions that [`RegionOptions`](@ref) knows, in the order of the tables."
const REGIONS = (:compressed_liquid, :vapor, :near_critical, :gas, :saturation)

"""
    region_context(model) -> Union{Nothing,NamedTuple}

What the regions need of a model: `(; Tc, pc, saturation)`, the critical temperature and pressure and a function
`saturation(T)` that gives its saturation pressure (`NaN` where it has none). `nothing`, the default, means that
the model cannot say, and the statistics have the region `:all` only. The extension of Clapeyron has it for its
equations.
"""
region_context(model) = nothing

# Whether a temperature can be that of a state near the critical point.
function near_critical_temperature(o::RegionOptions, T::Real, ctx)
    Tr = T / ctx.Tc
    return Tr >= 1 - o.critical_below && (o.rule === :either || Tr <= 1 + o.critical_above)
end

# Whether the state is near the critical point; `p` is `NaN` for a saturation point, which has the
# saturation pressure of the model.
function near_critical(o::RegionOptions, T::Real, p::Real, ctx)
    near_critical_temperature(o, T, ctx) || return false
    Tr = T / ctx.Tc
    lo, hi = 1 - o.critical_below, 1 + o.critical_above
    isfinite(p) || return Tr < 1 && ctx.saturation(T) / ctx.pc >= lo
    pr = p / ctx.pc
    return pr >= lo && (o.rule === :both ? pr <= hi : (Tr <= hi || pr <= hi))
end

"""
    classify_region(options, T, p, context; phase = "") -> Symbol

The region of the state `(T, p)` ([`RegionOptions`](@ref)); `p` is `NaN` for a saturation point. `phase` (the
phase of the data) decides when the model has no saturation pressure at `T`.
"""
function classify_region(
    o::RegionOptions,
    T::Real,
    p::Real,
    ctx;
    phase::AbstractString = "",
)
    Tr = T / ctx.Tc
    isfinite(Tr) || return :unclassified
    isfinite(p) || Tr < 1 || return :unclassified
    near_critical(o, T, p, ctx) && return :near_critical
    isfinite(p) || return :saturation
    Tr >= 1 && return :gas
    ps = ctx.saturation(T)
    isfinite(ps) && return p > ps ? :compressed_liquid : :vapor
    return occursin("liquid", lowercase(phase)) ? :compressed_liquid : :vapor
end

# ---- options of the report -----------------------------------------------------------------------------------

"""
    ReportOptions(; subsets, deviation, deviation_unit, regions, by_region, min_points, quantile)

What the statistics of a fit show. `subsets` are the subsets of the data (the validation points guide a fit
and the test points are only for this report, so that its number is not tuned). `deviation = :auto` takes the
log of the ratio for positive properties and the absolute difference for the others ([`auto_deviation`](@ref));
any kind of [`DeviationSpec`](@ref) (`:relative`, `:log`, `:smape`, `:absolute`...) forces one for all, in
`deviation_unit`. `regions` ([`RegionOptions`](@ref)) and `by_region = false` turn the regions off.
`min_points` marks the cells with fewer points as unreliable and `quantile` is the level of the tail (`0.95`)
that is reported as `tail_abs`. `uncertainty = false` leaves out the uncertainty of the properties from the
covariance of the coefficients (with the coverage factor `coverage`, 2 by default) that the report of a Helmholtz
equation gives.
"""
Base.@kwdef struct ReportOptions <: AbstractFitOptions
    subsets::Vector{Symbol} = [:train, :validation, :test]
    deviation::Symbol = :auto
    deviation_unit::Symbol = :percent
    regions::RegionOptions = RegionOptions()
    by_region::Bool = true
    min_points::Int = 20
    quantile::Float64 = 0.95
    uncertainty::Bool = true
    coverage::Float64 = 2.0
    function ReportOptions(
        subsets,
        deviation,
        deviation_unit,
        regions,
        by_region,
        min_points,
        quantile,
        uncertainty,
        coverage,
    )
        isempty(subsets) &&
            throw(ArgumentError("`subsets` of ReportOptions cannot be empty"))
        for s in subsets
            check_choice(:ReportOptions, :subsets, s, FIT_SUBSETS)
        end
        deviation === :auto ||
            deviation in DEVIATION_KINDS ||
            throw(
                ArgumentError(
                    "`deviation` of ReportOptions is :auto or one of $(DEVIATION_KINDS), got $(repr(deviation))",
                ),
            )
        check_positive(:ReportOptions, :min_points, min_points; strict = false)
        0 < quantile < 1 ||
            throw(ArgumentError("`quantile` of ReportOptions is in (0, 1), got $quantile"))
        coverage > 0 || throw(
            ArgumentError("`coverage` of ReportOptions must be positive, got $coverage"),
        )
        return new(
            collect(Symbol, subsets),
            deviation,
            deviation_unit,
            regions,
            by_region,
            min_points,
            quantile,
            uncertainty,
            coverage,
        )
    end
end

deviation_spec(o::ReportOptions, property::AbstractString) =
    o.deviation === :auto ? auto_deviation(property; unit = o.deviation_unit) :
    DeviationSpec(o.deviation; unit = o.deviation_unit)

# ---- the statistics ---------------------------------------------------------------------------------------------

"""
    FitStatistics

What [`fit_statistics`](@ref) returns: one row for each subset, property (and phase) and region, with the
group of the data (`group`, its index in `data.groups`), the number of points `n`, those without a value from the model (`missing`) and the statistics of the deviation:
`bias` (signed mean), `mean_abs` (AAD), `rms`, `median_abs`, `tail_abs` (the `quantile` of the absolute
deviation) and `max_abs`, in the `unit` of the `deviation` of the row. `few` is `true` where there are fewer
points than `min_points`: the statistics of the cell are then only a hint. It follows the interface of
Tables.jl (`DataFrame(stats)`), and `table_string` gives it as text, Markdown, HTML or LaTeX.

The deviation of the rows is chosen by property ([`auto_deviation`](@ref)), so the numbers of different
properties are not on the same scale: compare the same property between subsets and regions.
"""
struct FitStatistics
    rows::Vector{NamedTuple}
    options::ReportOptions
    title::String
end

Tables.istable(::Type{FitStatistics}) = true
Tables.rowaccess(::Type{FitStatistics}) = true
Tables.rows(s::FitStatistics) = s.rows
Tables.schema(s::FitStatistics) = Tables.schema(s.rows)

Base.length(s::FitStatistics) = length(s.rows)
Base.getindex(s::FitStatistics, i) = s.rows[i]
Base.iterate(s::FitStatistics, args...) = iterate(s.rows, args...)

# The `q` quantile of a sorted vector (linear interpolation).
function sorted_quantile(v::AbstractVector{<:Real}, q::Real)
    n = length(v)
    n == 0 && return NaN
    n == 1 && return Float64(v[1])
    h = 1 + (n - 1) * q
    lo = floor(Int, h)
    hi = min(lo + 1, n)
    return Float64(v[lo] + (h - lo) * (v[hi] - v[lo]))
end

# The statistics of the finite deviations in `dev`.
function deviation_stats(dev::AbstractVector{<:Real}, q::Real)
    finite = filter(isfinite, dev)
    k = length(finite)
    k == 0 && return (;
        bias = NaN,
        mean_abs = NaN,
        rms = NaN,
        median_abs = NaN,
        tail_abs = NaN,
        max_abs = NaN,
    )
    absolute = sort!(abs.(finite))
    return (;
        bias = sum(finite) / k,
        mean_abs = sum(absolute) / k,
        rms = sqrt(sum(abs2, finite) / k),
        median_abs = sorted_quantile(absolute, 0.5),
        tail_abs = sorted_quantile(absolute, q),
        max_abs = absolute[end],
    )
end

# The conditions of a group at `range`, with the pressure of a point that states its density taken from the
# model at that state (`state_pressure`), and that of a point that has none (a saturated density) from the
# saturation pressure of the model.
function statistics_conditions(g::FitGroup, range::UnitRange{Int}, ctx, model = nothing)
    ip = findfirst(==(:pressure), g.args)
    it = findfirst(==(:temperature), g.args)
    conds = if model !== nothing && has_states(g, range)
        map(c -> collect(Float64, c), model_conditions(g, model, range))
    else
        map(c -> collect(Float64, view(c, range)), g.conditions)
    end
    if ip !== nothing && ctx !== nothing && it !== nothing
        for j in eachindex(conds[ip])
            isfinite(conds[ip][j]) || (conds[ip][j] = ctx.saturation(conds[it][j]))
        end
    end
    return conds
end

# The pressure that places each point of `range` in a region: the measured one, `NaN` for a point on the
# saturation line, and the pressure of the model for a point that states its density.
function region_pressure(g::FitGroup, conds, ip, range::UnitRange{Int})
    ip === nothing && return fill(NaN, length(range))
    has_states(g, range) || return view(g.conditions[ip], range)
    return [
        isfinite(g.density[i]) ? conds[ip][j] : g.conditions[ip][i] for
        (j, i) in enumerate(range)
    ]
end

"""
    fit_statistics(data, model; options = ReportOptions(), context = region_context(model)) -> FitStatistics

The statistics of the deviation of `model` from the points of `data`, by subset, property (and phase) and region
([`ReportOptions`](@ref)). A cell is also given for all the points of the property (`region = :all`). Points
without a pressure (vapor pressures, saturated densities) are evaluated at the saturation pressure of the model,
and those that state their density in place of the pressure at the pressure of the model at that state.
"""
function fit_statistics(
    data::FitData,
    model::AbstractModel;
    options::ReportOptions = ReportOptions(),
    context = region_context(model),
    title::AbstractString = "",
)
    rows = NamedTuple[]
    # the regions of the statistics are made below, from all the points of a property
    data = join_regions(data)
    use_regions = options.by_region && context !== nothing
    for subset in options.subsets, (ig, g) in enumerate(data.groups)
        range = subset_range(g, subset)
        isempty(range) && continue
        spec = deviation_spec(options, g.property)
        conds = statistics_conditions(g, range, context, model)
        calc = Vector{Float64}(undef, length(range))
        evaluate!(calc, model, g.property, Tuple(conds); phase = g.phase)
        dev =
            deviation!(Vector{Float64}(undef, length(range)), view(g.y, range), calc, spec)
        formula, unit = deviation_text(spec)
        base = (;
            subset,
            group = ig,
            property = g.property,
            phase = g.phase,
            deviation = spec.kind,
            unit,
        )
        push!(
            rows,
            merge(
                base,
                (;
                    region = :all,
                    n = length(range),
                    missing = count(!isfinite, dev),
                    few = length(range) < options.min_points,
                ),
                deviation_stats(dev, options.quantile),
            ),
        )
        use_regions || continue
        ip = findfirst(==(:pressure), g.args)
        it = findfirst(==(:temperature), g.args)
        it === nothing && continue
        original_p = region_pressure(g, conds, ip, range)
        regions = [
            classify_region(
                options.regions,
                conds[it][j],
                original_p[j],
                context;
                phase = g.phase,
            ) for j in eachindex(range)
        ]
        for region in unique(regions)
            idx = findall(==(region), regions)
            push!(
                rows,
                merge(
                    base,
                    (;
                        region,
                        n = length(idx),
                        missing = count(!isfinite, view(dev, idx)),
                        few = length(idx) < options.min_points,
                    ),
                    deviation_stats(view(dev, idx), options.quantile),
                ),
            )
        end
    end
    return FitStatistics(rows, options, String(title))
end

# ---- printing --------------------------------------------------------------------------------------------------------

const STATISTICS_LABELS =
    ["property", "phase", "region", "n", "AAD", "bias", "RMS", "median", "tail", "max"]

function statistics_matrix(rows)
    matrix = Matrix{String}(undef, length(rows), length(STATISTICS_LABELS))
    for (i, r) in enumerate(rows)
        matrix[i, 1] = r.property
        matrix[i, 2] = r.phase
        matrix[i, 3] = String(r.region) * (r.few ? " *" : "")
        matrix[i, 4] = fmt_count(r.n)
        matrix[i, 5] = fmt_number(r.mean_abs)
        matrix[i, 6] = fmt_number(r.bias)
        matrix[i, 7] = fmt_number(r.rms)
        matrix[i, 8] = fmt_number(r.median_abs)
        matrix[i, 9] = fmt_number(r.tail_abs)
        matrix[i, 10] = fmt_number(r.max_abs)
    end
    return matrix
end

"""
    table_string(stats::FitStatistics; backend = :text, subset = nothing)

The tables of the statistics, one for each subset (or only `subset`), as text, `:markdown`, `:html` or `:latex`.
A `*` marks a region with fewer than `min_points` points.
"""
function table_string(s::FitStatistics; backend::Symbol = :text, subset = nothing)
    io = IOBuffer()
    first_table = true
    for sub in s.options.subsets
        subset !== nothing && sub !== subset && continue
        rows = filter(r -> r.subset === sub, s.rows)
        isempty(rows) && continue
        first_table || println(io)
        first_table = false
        title = string(
            isempty(s.title) ? "" : s.title * ", ",
            "subset: ",
            sub,
            " (deviation: ",
            unit_summary(rows),
            ")",
        )
        print_table(
            io,
            statistics_matrix(rows),
            STATISTICS_LABELS;
            title,
            backend,
            left = 3,
        )
    end
    return String(take!(io))
end

# "log in % for the positive properties, absolute in the unit of the property for the others"
function unit_summary(rows)
    kinds = unique((r.deviation, r.unit) for r in rows)
    return join(("$(k) in $(u)" for (k, u) in kinds), "; ")
end

function Base.show(io::IO, ::MIME"text/plain", s::FitStatistics)
    print(io, table_string(s))
    any(r -> r.few, s.rows) &&
        print(io, "\n* fewer than ", s.options.min_points, " points: only a hint")
    return nothing
end

Base.show(io::IO, s::FitStatistics) = print(io, "FitStatistics(", length(s.rows), " rows)")
