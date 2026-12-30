# The quality of several models side by side: the values of each model at every point, computed
# once (`ModelComparison`), the scores of groups of points (`model_scores`), and the figures that
# sum them up. Every figure takes the deviations of `DeviationSpec`, so a score is the mean of
# the relative deviation, of the logarithmic one, of SMAPE, ... and not one fixed AARD.

"""
    ModelComparison(data; model, labels = nothing, args = (:pressure, :temperature), filters...)

The values of several models at the points of `data`, computed once and kept: each property
of the data is evaluated apart (a model gives one property at a time), and every figure of the
quality of the models ([`plot_scorecard`](@ref), [`plot_deviation_cdf`](@ref),
[`plot_deviation_trend`](@ref), [`plot_reference_scores`](@ref), [`plot_subset_scores`](@ref))
and [`model_scores`](@ref) read them without running a model again. `data` is a selection, a
[`PlotData`](@ref) (for one from a fit, [`plotdata`](@ref) of a `FitData`) or a
[`PointTable`](@ref); `model` and `labels` are as in [`plot_comparison`](@ref).

`args` are the conditions that a model takes, as in [`plot_comparison`](@ref): one tuple for every
property, a `Dict` from the name of a property to its tuple (with `:default` for the others) or
a function of the name of the property:

```julia
c = ModelComparison(plotdata(fit_data(selection, fitted); database = db);
                    model = ["start" => start, "fitted" => fitted],
                    args = (:pressure, :temperature, :x1, :x2))
plot_scorecard(c; deviation = :log, statistic = :median)
plot_residuals(c["Bubble pressure"])     # the figures of one property take its part
```

`c[property]` is the [`PlotData`](@ref) of one property with the values of the models, which
every figure of a comparison ([`plot_residuals`](@ref), [`plot_parity`](@ref),
[`plot_deviation_map`](@ref), ...) takes in place of `model`.
"""
struct ModelComparison
    data::PlotData
    labels::Vector{String}
end

function ModelComparison(
    data;
    model,
    labels = nothing,
    args = (:pressure, :temperature),
    filters...,
)
    d = prepare_data(data, NamedTuple(); filters...)
    entries = model_entries(model, labels)
    props = column(d, :property)
    calc = [fill(NaN, length(d)) for _ in entries]
    for name in unique(props)
        mask = props .== name
        rows = findall(mask)
        part = subset_data(d, mask)
        a = property_args(args, name)
        for (k, (_, m)) in enumerate(entries)
            calc[k][rows] .= model_values(part, m; args = a)
        end
    end
    names = [l for (l, _) in entries]
    return ModelComparison(
        PlotData(d.table, [l => v for (l, v) in zip(names, calc)], d.refs),
        names,
    )
end

# The conditions that a model takes for one property.
property_args(a::Tuple, ::AbstractString) = a
property_args(a::Function, name::AbstractString) = a(name)
function property_args(a::AbstractDict, name::AbstractString)
    haskey(a, name) && return a[name]
    haskey(a, :default) && return a[:default]
    return (:pressure, :temperature)
end

Base.length(c::ModelComparison) = length(c.data)

function Base.getindex(c::ModelComparison, property::AbstractString)
    mask = column(c.data, :property) .== property
    any(mask) || throw(
        ArgumentError(
            "the comparison has no point of $(repr(property)); it has $(join(properties(c.data), ", "))",
        ),
    )
    return subset_data(c.data, mask)
end

function Base.show(io::IO, c::ModelComparison)
    print(
        io,
        "ModelComparison(",
        length(c),
        " points, ",
        length(properties(c.data)),
        " properties; ",
        join(c.labels, ", "),
        ")",
    )
end

# The comparison of a figure: the one given, or one made from the data and the models.
comparison_of(c::ModelComparison; kwargs...) =
    isempty(kwargs) ? c :
    throw(
        ArgumentError(
            "a ModelComparison already has its models and its points; give $(keys(kwargs)) to `ModelComparison`",
        ),
    )
comparison_of(data; model, labels = nothing, args = (:pressure, :temperature), filters...) =
    ModelComparison(data; model, labels, args, filters...)

# The deviations of every model at every point.
function comparison_deviations(c::ModelComparison, spec::DeviationSpec)
    ys = Float64.(column(c.data, :value))
    if spec.kind === :absolute
        allequal(column(c.data, :unit)) || throw(
            ArgumentError(
                "the absolute deviation adds values of different units; choose a dimensionless `deviation` (:relative, :log, ...) or one property",
            ),
        )
    end
    return [
        deviation!(Vector{Float64}(undef, length(ys)), ys, calc, spec) for
        calc in c.data.calc
    ]
end

# ----------------------------------------------------------------------------------
# Scores of groups of points
# ----------------------------------------------------------------------------------

const SCORE_STATISTICS = (:mean, :bias, :median, :rms, :max, :p95)

const STATISTIC_TEXT = (
    mean = raw"\mathrm{mean}",
    bias = raw"\mathrm{bias}",
    median = raw"\mathrm{median}",
    rms = raw"\mathrm{RMS}",
    max = raw"\mathrm{max}",
    p95 = raw"P_{95}",
)

# One number for the finite deviations of a group: every statistic but `:bias` (the mean with
# its sign) is of their absolute values.
function score_of(dev::AbstractVector{Float64}, rows, statistic::Symbol)
    v = Float64[dev[i] for i in rows if isfinite(dev[i])]
    isempty(v) && return NaN
    statistic === :bias && return sum(v) / length(v)
    statistic === :rms && return sqrt(sum(abs2, v) / length(v))
    v .= abs.(v)
    statistic === :mean && return sum(v) / length(v)
    statistic === :max && return maximum(v)
    sort!(v)
    statistic === :median && return sorted_quantile(v, 0.5)
    return sorted_quantile(v, 0.95)
end

function check_statistic(statistic::Symbol)
    statistic in SCORE_STATISTICS || throw(
        ArgumentError(
            "statistic must be one of $(SCORE_STATISTICS), got $(repr(statistic))",
        ),
    )
    return statistic
end

# The groups of the points: `(label, rows)` by property, by subset of a fit (`:train`,
# `:validation`, `:test`) or by any grouping of the markers (`:reference`, `:method`, ...).
function score_groups(d::PlotData, by::Symbol; label_style = :default)
    if by === :property
        # a property measured in several phases (the mole fraction of the liquid and of the gas)
        # is one group for each phase, as in a fit
        props, phases = column(d, :property), column(d, :phase)
        keys_ = unique(zip(props, phases))
        several = Set(p for p in unique(props) if count(k -> k[1] == p, keys_) > 1)
        return [
            (
                p in several ? string(p, " (", lowercase(ph), ")") : p,
                findall(i -> props[i] == p && phases[i] == ph, eachindex(props)),
            ) for (p, ph) in keys_
        ]
    elseif by === :subset
        :subset in keys(parent(d.table)) || throw(
            ArgumentError(
                "the points have no subset: the data of a fit (`plotdata(fit_data(...))`) have them",
            ),
        )
        subsets = column(d, :subset)
        return [
            (s, findall(==(s), subsets)) for
            s in ("train", "validation", "test") if s in subsets
        ]
    end
    groups = point_groups(d, by; maxgroups = typemax(Int), label_style)
    return [(g.label, g.rows) for g in groups]
end

"""
    model_scores(comparison; by = :property, statistic = :mean, deviation = :relative,
                 deviation_unit = :percent, absolute_value = false, alpha = 0.01,
                 epsilon = 1e-4) -> NamedTuple

The score of each model in each group of points, as a table (a `NamedTuple` of the columns
`model`, `group`, `score` and `points`). `comparison` is a [`ModelComparison`](@ref) (or data
with `model = ...`, as for it). `by` is `:property` (one group for each property and phase, as in
a fit, the phase named when a property has several), `:subset` (the training, validation and
test points of a fit), or what the markers tell apart (`:reference`, `:method`, `:phase`,
`:year_group`). The deviation is any of [`DeviationSpec`](@ref); `statistic` is `:mean`,
`:median`, `:rms`, `:max` or `:p95` of its absolute value, or `:bias`, the mean with its sign.
With the relative deviation in percent, `statistic = :mean` is the AARD.
"""
function model_scores(
    data;
    by::Symbol = :property,
    statistic::Symbol = :mean,
    deviation = nothing,
    deviation_unit = nothing,
    absolute_value::Bool = false,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    label_style = :default,
    kwargs...,
)
    c = comparison_of(data; kwargs...)
    check_statistic(statistic)
    spec = deviation_spec_of(deviation, deviation_unit, absolute_value; alpha, epsilon)
    devs = comparison_deviations(c, spec)
    groups = score_groups(c.data, by; label_style)
    model, group, score, points = String[], String[], Float64[], Int[]
    for (label, rows) in groups, (k, name) in enumerate(c.labels)
        push!(model, name)
        push!(group, label)
        push!(score, score_of(devs[k], rows, statistic))
        push!(points, count(i -> isfinite(devs[k][i]), rows))
    end
    return (; model, group, score, points)
end

# The label of a score: the statistic of the deviation, in its unit.
function score_label(spec::DeviationSpec, statistic::Symbol, unit::AbstractString; format)
    sym = deviation_symbol(spec, "")
    inner = statistic in (:bias, :rms) ? sym : string(raw"\left|", sym, raw"\right|")
    text = string(STATISTIC_TEXT[statistic], raw"\left(", inner, raw"\right)")
    spec.kind === :absolute && return axis_label(text, unit; format)
    return join_label(text, DEVIATION_UNITS[spec.unit][2], format)
end

# The unit of the absolute deviation of a comparison, "" for the others.
comparison_unit(c::ModelComparison) =
    isempty(column(c.data, :unit)) ? "" : first(column(c.data, :unit))

# A number for the cell of a score card.
function score_text(v::Real)
    isfinite(v) || return "–"
    a = abs(v)
    a >= 100 && return string(round(Int, v))
    a >= 10 && return string(round(v; digits = 1))
    a >= 0.01 && return string(round(v; digits = 2))
    return string(round(v; sigdigits = 2))
end

# ----------------------------------------------------------------------------------
# The figures
# ----------------------------------------------------------------------------------

"""
    figure_scorecard(data; by = :property, statistic = :mean, ...) -> FigureSpec

The score of each model (columns) in each group of points (rows), each cell coloured by its
score and with the number written in it. See [`plot_scorecard`](@ref).
"""
function figure_scorecard(
    data;
    by::Symbol = :property,
    statistic::Symbol = :mean,
    deviation = nothing,
    deviation_unit = nothing,
    absolute_value::Bool = false,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    limit = nothing,
    kwargs...,
)
    opts, rest = split_options(kwargs)
    o = resolve_options(; opts...)
    c = comparison_of(data; rest...)
    t = model_scores(
        c;
        by,
        statistic,
        deviation,
        deviation_unit,
        absolute_value,
        alpha,
        epsilon,
        label_style = o.label_style,
    )
    spec = deviation_spec_of(deviation, deviation_unit, absolute_value; alpha, epsilon)
    models = c.labels
    groups = unique(t.group)
    nm, ng = length(models), length(groups)
    z = fill(NaN, nm, ng)
    column_of = Dict(name => k for (k, name) in enumerate(models))
    # the first group is the top row
    row_of = Dict(name => ng + 1 - k for (k, name) in enumerate(groups))
    for i in eachindex(t.score)
        z[column_of[t.model[i]], row_of[t.group[i]]] = t.score[i]
    end
    finite = filter(isfinite, z)
    signed = statistic === :bias
    hi = limit === nothing ? (isempty(finite) ? 1.0 : maximum(abs, finite)) : Float64(limit)
    hi > 0 || (hi = 1.0)
    range = signed ? (-hi, hi) : (0.0, hi)
    colormap = signed ? o.style.diverging : o.style.colormap
    layers = Layer[Layer(;
        kind = :heatmap,
        x = collect(0.5:1.0:(nm+0.5)),
        y = collect(0.5:1.0:(ng+0.5)),
        z,
    )]
    xs = Float64[i for i = 1:nm for _ = 1:ng]
    ys = Float64[j for _ = 1:nm for j = 1:ng]
    texts = String[score_text(z[i, j]) for i = 1:nm for j = 1:ng]
    # the values of the cells, from which a backend takes a colour that reads over each of them
    cells = Float64[z[i, j] for i = 1:nm for j = 1:ng]
    push!(layers, Layer(; kind = :text, x = xs, y = ys, text = texts, color = cells))
    label = score_label(spec, statistic, comparison_unit(c); format = o.format)
    panel = PanelSpec(;
        layers,
        xticks = (Float64.(1:nm), models),
        yticks = (Float64.(1:ng), reverse(groups)),
        legend = false,
        colormap,
        colorrange = range,
        colorbar = ColorbarSpec(label, colormap, range),
        limits = (0.5, nm + 0.5, 0.5, ng + 0.5),
    )
    return FigureSpec(;
        panels = [panel],
        style = o.style,
        size = (max(420, 110 * nm + 360), max(320, 44 * ng + 160)),
    )
end

"""
    figure_deviation_cdf(data; by = :property, ...) -> FigureSpec

The share of the points of each model whose absolute deviation is at most each value. See
[`plot_deviation_cdf`](@ref).
"""
function figure_deviation_cdf(
    data;
    by = :property,
    deviation = nothing,
    deviation_unit = nothing,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    marks = [1, 5, 10],
    xscale::Symbol = :log10,
    kwargs...,
)
    opts, rest = split_options(kwargs)
    o = resolve_options(; opts...)
    c = comparison_of(data; rest...)
    spec = deviation_spec_of(deviation, deviation_unit, true; alpha, epsilon)
    devs = comparison_deviations(c, spec)
    groups =
        by === nothing ? [("", collect(1:length(c)))] :
        score_groups(c.data, by; label_style = o.label_style)
    n = length(c.labels)
    panels = PanelSpec[]
    for (g, (glabel, rows)) in enumerate(groups)
        layers = Layer[]
        lowest = Inf
        for (k, name) in enumerate(c.labels)
            v = sort!(Float64[devs[k][i] for i in rows if isfinite(devs[k][i])])
            isempty(v) && continue
            xscale === :log10 && filter!(>(0), v)
            isempty(v) && continue
            lowest = min(lowest, v[1])
            share = collect(1:length(v)) ./ length(v)
            push!(
                layers,
                Layer(;
                    kind = :lines,
                    x = v,
                    y = share,
                    color = model_color(o.style, k, n),
                    label = g == 1 ? name : "",
                    width = 2.0,
                ),
            )
        end
        for m in marks
            push!(
                layers,
                Layer(;
                    kind = :vline,
                    x = [Float64(m)],
                    color = o.style.foreground,
                    linestyle = :dash,
                    width = 1.0,
                    alpha = 0.5,
                ),
            )
        end
        push!(
            panels,
            PanelSpec(;
                layers,
                xlabel = deviation_label(spec, "", comparison_unit(c); format = o.format),
                ylabel = roman_text("share of the points"),
                title = glabel,
                tag = length(groups) > 1 ? string('(', Char('a' + (g - 1) % 26), ')') : "",
                xscale,
                legend = g == 1,
                colormap = o.style.colormap,
                limits = (NaN, NaN, 0.0, 1.0),
            ),
        )
    end
    nrows, ncols = grid_shape(length(panels))
    return FigureSpec(;
        panels,
        nrows,
        ncols,
        style = o.style,
        size = (460 * ncols + 160, 360 * nrows),
    )
end

"""
    figure_deviation_trend(data; x = :temperature, ...) -> FigureSpec

The deviation of each model against a condition, one panel for each property. See
[`plot_deviation_trend`](@ref).
"""
function figure_deviation_trend(
    data;
    x::Symbol = :temperature,
    deviation = nothing,
    deviation_unit = nothing,
    absolute_value::Bool = false,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    xscale::Symbol = :linear,
    kwargs...,
)
    opts, rest = split_options(kwargs)
    o = resolve_options(; opts...)
    c = comparison_of(data; rest...)
    spec = deviation_spec_of(deviation, deviation_unit, absolute_value; alpha, epsilon)
    groups = score_groups(c.data, :property)
    n = length(c.labels)
    xvalues = Float64.(column(c.data, x))
    panels = PanelSpec[]
    allys = Float64.(column(c.data, :value))
    calculated = something(c.data.calc)
    for (g, (title, rows)) in enumerate(groups)
        property = column(c.data, :property)[rows[1]]
        ys = allys[rows]
        unit = column(c.data, :unit)[rows[1]]
        layers = Layer[Layer(;
            kind = :hline,
            y = [0.0],
            color = o.style.foreground,
            linestyle = :dash,
            width = 1.0,
        )]
        for (k, name) in enumerate(c.labels)
            dev = deviation!(
                Vector{Float64}(undef, length(rows)),
                ys,
                calculated[k][rows],
                spec,
            )
            push!(
                layers,
                Layer(;
                    kind = :scatter,
                    x = xvalues[rows],
                    y = dev,
                    color = model_color(o.style, k, n),
                    label = g == 1 ? name : "",
                    size = max(o.style.markersize - 2, 3.0),
                    alpha = 0.7,
                ),
            )
        end
        push!(
            panels,
            PanelSpec(;
                layers,
                xlabel = variable_label(c.data, x; format = o.format),
                ylabel = deviation_label(
                    spec,
                    symbol_of(property),
                    unit;
                    format = o.format,
                ),
                title,
                tag = length(groups) > 1 ? string('(', Char('a' + (g - 1) % 26), ')') : "",
                xscale,
                legend = g == 1,
                colormap = o.style.colormap,
            ),
        )
    end
    nrows, ncols = grid_shape(length(panels))
    return FigureSpec(;
        panels,
        nrows,
        ncols,
        style = o.style,
        size = (460 * ncols + 160, 340 * nrows),
    )
end

"""
    figure_group_scores(data; by = :reference, statistic = :mean, ...) -> FigureSpec

The score of each model in each group of points, as bars side by side. See
[`plot_reference_scores`](@ref) and [`plot_subset_scores`](@ref).
"""
function figure_group_scores(
    data;
    by::Symbol = :reference,
    statistic::Symbol = :mean,
    deviation = nothing,
    deviation_unit = nothing,
    absolute_value::Bool = false,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    yscale::Symbol = :linear,
    kwargs...,
)
    opts, rest = split_options(kwargs)
    o = resolve_options(; opts...)
    c = comparison_of(data; rest...)
    t = model_scores(
        c;
        by,
        statistic,
        deviation,
        deviation_unit,
        absolute_value,
        alpha,
        epsilon,
        label_style = o.label_style,
    )
    spec = deviation_spec_of(deviation, deviation_unit, absolute_value; alpha, epsilon)
    groups = unique(t.group)
    n = length(c.labels)
    slot = 0.8 / n
    layers = Layer[]
    statistic === :bias && push!(
        layers,
        Layer(; kind = :hline, y = [0.0], color = o.style.foreground, width = 1.0),
    )
    for (k, name) in enumerate(c.labels)
        color = model_color(o.style, k, n)
        for (j, gname) in enumerate(groups)
            i = findfirst(
                r -> t.model[r] == name && t.group[r] == gname,
                eachindex(t.model),
            )
            v = t.score[i]
            isfinite(v) || continue
            center = j + (k - (n + 1) / 2) * slot
            base = yscale === :log10 ? max(v / 1.0e3, eps()) : 0.0
            push!(
                layers,
                Layer(;
                    kind = :polygon,
                    x = [
                        center - slot / 2,
                        center + slot / 2,
                        center + slot / 2,
                        center - slot / 2,
                    ],
                    y = [base, base, v, v],
                    color,
                    alpha = 0.6,
                    width = 1.0,
                ),
            )
        end
        push!(
            layers,
            Layer(;
                kind = :scatter,
                x = [NaN],
                y = [NaN],
                color,
                marker = :rect,
                label = name,
                size = o.style.markersize,
            ),
        )
    end
    panel = PanelSpec(;
        layers,
        ylabel = score_label(spec, statistic, comparison_unit(c); format = o.format),
        xticks = (Float64.(1:length(groups)), groups),
        yscale,
        legend = n > 1,
        colormap = o.style.colormap,
    )
    return FigureSpec(;
        panels = [panel],
        style = o.style,
        size = (max(480, 70 * length(groups) * max(1, n ÷ 2) + 200), 460),
    )
end

# The rows and the columns of a grid of `n` panels.
function grid_shape(n::Integer)
    n <= 3 && return 1, n
    ncols = n <= 4 ? 2 : 3
    return cld(n, ncols), ncols
end

# ----------------------------------------------------------------------------------
# The functions of the figures
# ----------------------------------------------------------------------------------

const QUALITY_COMMON = """
`data` is a [`ModelComparison`](@ref), or data with `model`, `labels` and `args` as for it (the
models then run for this figure only). The deviation is any of [`DeviationSpec`](@ref):
`deviation` (`:relative`, `:log`, `:asinh`, `:smape`, `:smae`, `:srl`, `:absolute`), `deviation_unit`,
`absolute_value`, `alpha` and `epsilon`. `style`, `colormap`, `unitformat`, `label_style`, `size`,
`backend` and `spec` are those of every figure (see [`plot_comparison`](@ref)).
"""

const STATISTIC_HELP = """
`statistic` is what sums up the deviations of a group: `:mean` (with the relative deviation in
percent, the AARD), `:median`, `:rms`, `:max` or `:p95` (the 95th percentile) of their absolute
value, or `:bias`, their mean with the sign.
"""

"""
    plot_scorecard(data; by = :property, statistic = :mean, limit = nothing, ...)

A score card of the models: one column for each model and one row for each group of points
(`by = :property`, `:subset`, `:reference`, `:method`, `:phase`, `:year_group`), each cell
coloured by the score of the model in the group and with the number written in it. The
colours go from zero to the largest score (`limit` sets it), and from `-limit` to `limit` in the
diverging colour map for `:bias`.

$STATISTIC_HELP
$QUALITY_COMMON
"""
plot_scorecard(data; kwargs...) = draw(figure_scorecard, data; kwargs...)

"""
    plot_deviation_cdf(data; by = :property, marks = [1, 5, 10], xscale = :log10, ...)

The share of the points whose absolute deviation is at most each value, one line for each model:
the higher and the more to the left a line, the better the model, and where the lines meet the
share of `1` the largest deviation of each one shows. `marks` are vertical lines at deviations to
read (1, 5 and 10 % by default), `by` draws one panel for each group of points (`:property`, the
default, `:subset`, `:reference`, ...; `nothing` puts all the points in one).

$QUALITY_COMMON
"""
plot_deviation_cdf(data; kwargs...) = draw(figure_deviation_cdf, data; kwargs...)

"""
    plot_deviation_trend(data; x = :temperature, xscale = :linear, ...)

The deviation of each model against a condition of the points (`x = :temperature`, `:pressure`,
`:x1`, ...), one panel for each property: it shows where a model drifts, such as a deviation that
grows with the temperature.

$QUALITY_COMMON
"""
plot_deviation_trend(data; kwargs...) = draw(figure_deviation_trend, data; kwargs...)

"""
    plot_reference_scores(data; statistic = :mean, yscale = :linear, ...)

The score of each model on the points of each reference, as bars side by side: a reference where
every model is far off has an offset of its own, which is not a fault of the models.

$STATISTIC_HELP
$QUALITY_COMMON
"""
plot_reference_scores(data; kwargs...) =
    draw(figure_group_scores, data; by = :reference, kwargs...)

"""
    plot_subset_scores(data; statistic = :mean, yscale = :linear, ...)

The score of each model on the training, validation and test points of a fit, as bars side by
side: a model much better on the training points than on the others is overfitted. The data are
those of a fit, [`plotdata`](@ref) of a `FitData`, which say the subset of each point.

$STATISTIC_HELP
$QUALITY_COMMON
"""
plot_subset_scores(data; kwargs...) =
    draw(figure_group_scores, data; by = :subset, kwargs...)
