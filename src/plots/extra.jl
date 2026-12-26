# The second cycle of figures: the deviation in the plane of two conditions, the excess
# properties against the composition, the ternary diagram and the points of each year. All are
# made of the layers of the first cycle (and `:text`), so both backends draw them.

# ----------------------------------------------------------------------------------
# Deviation in the plane of the conditions
# ----------------------------------------------------------------------------------

function figure_deviation_map(
    data;
    model = nothing,
    args::Tuple = (:pressure, :temperature),
    x::Symbol = :temperature,
    y::Symbol = :pressure,
    xunit = nothing,
    yunit = nothing,
    deviation = nothing,
    deviation_unit = nothing,
    absolute_value::Bool = false,
    alpha::Real = 0.01,
    epsilon::Real = 1.0e-4,
    limit::Union{Nothing,Real} = nothing,
    kind::Symbol = :points,
    bandwidth::Union{Nothing,Real} = nothing,
    grid::Integer = 80,
    levels::Integer = 12,
    xscale::Symbol = :linear,
    yscale::Symbol = :linear,
    kwargs...,
)
    kind in (:points, :contour) ||
        throw(ArgumentError("kind must be :points or :contour, got $(repr(kind))"))
    opts, filters = split_options(kwargs)
    d = prepare_data(data, unit_keywords(x => xunit, y => yunit); filters...)
    o = resolve_options(; opts...)
    property = only_property(d)
    spec = deviation_spec_of(deviation, deviation_unit, absolute_value; alpha, epsilon)
    xs = variable_values(d, x)
    ys = variable_values(d, y)
    values = Float64.(column(d, :value))
    calc = calculated(d, model, args)
    dev = deviation!(Vector{Float64}(undef, length(d)), values, calc, spec)
    finite = [v for v in dev if isfinite(v)]
    isempty(finite) && throw(ArgumentError("the deviation has no finite values"))
    # The map is centred on zero unless the deviation is an absolute value.
    top = limit === nothing ? maximum(abs, finite) : Float64(limit)
    top = top > 0 ? top : 1.0
    range = absolute_value ? (0.0, top) : (-top, top)
    colormap = absolute_value ? o.style.colormap : o.style.diverging
    groups = point_groups(d, o.marker_by; label_style = o.label_style)
    layers = group_layers(o.style, groups, xs, ys; color = dev)
    if kind === :contour
        cx, cy, z = smoothed_deviation(xs, ys, dev, xscale, yscale, bandwidth, grid)
        # the points stay over the surface, so that a point far from its neighbours still shows
        pushfirst!(
            layers,
            Layer(;
                kind = :contour,
                x = cx,
                y = cy,
                z,
                levels = collect(Base.range(range[1], range[2]; length = levels + 1)),
            ),
        )
    end
    label = deviation_label(
        spec,
        symbol_of(property),
        value_unit(d, property);
        format = o.format,
    )
    panel = PanelSpec(;
        layers,
        xlabel = variable_label(d, x; format = o.format),
        ylabel = variable_label(d, y; format = o.format),
        colorbar = ColorbarSpec(label, colormap, range),
        colormap,
        colorrange = range,
        xscale,
        yscale,
    )
    return FigureSpec(; panels = [panel], style = o.style, size = (680, 480))
end

# The deviation of scattered points as a smooth surface on a grid of `grid` by `grid` cells: the
# mean of the deviations weighted by a Gaussian kernel of the distance (Nadaraya-Watson), in
# coordinates scaled to [0, 1] (the logarithm on an axis with `:log10` scale). `bandwidth` is the
# width of the kernel in those coordinates; by default the rule of Scott, `n^(-1/6)` times the
# mean standard deviation of the points, within [0.02, 0.25]. A cell farther than two widths from
# every point has no value (`NaN`): the surface does not reach where there are no data.
function smoothed_deviation(xs, ys, dev, xscale, yscale, bandwidth, grid::Integer)
    grid >= 2 || throw(ArgumentError("grid must be at least 2, got $grid"))
    tx(v) = xscale === :log10 ? log10(v) : v
    ty(v) = yscale === :log10 ? log10(v) : v
    keep = [
        i for i in eachindex(dev) if isfinite(dev[i]) &&
            isfinite(xs[i]) &&
            isfinite(ys[i]) &&
            (xscale !== :log10 || xs[i] > 0) &&
            (yscale !== :log10 || ys[i] > 0)
    ]
    isempty(keep) && throw(ArgumentError("no point has a deviation and both conditions"))
    px, py, pv = tx.(xs[keep]), ty.(ys[keep]), dev[keep]
    (xlo, xhi), (ylo, yhi) = extrema(px), extrema(py)
    sx, sy = max(xhi - xlo, eps()), max(yhi - ylo, eps())
    u, w = (px .- xlo) ./ sx, (py .- ylo) ./ sy
    n = length(pv)
    h = if bandwidth === nothing
        spread(v) = sqrt(sum(abs2, v .- sum(v) / n) / max(n - 1, 1))
        clamp((spread(u) + spread(w)) / 2 * n^(-1 / 6), 0.02, 0.25)
    else
        bandwidth > 0 || throw(ArgumentError("bandwidth must be positive, got $bandwidth"))
        Float64(bandwidth)
    end
    gu = collect(range(0.0, 1.0; length = grid))
    z = fill(NaN, grid, grid)
    inv2h2 = 1 / (2h^2)
    reach2 = (2h)^2
    @inbounds for j = 1:grid, i = 1:grid
        num = den = 0.0
        near = false
        for k = 1:n
            r2 = (gu[i] - u[k])^2 + (gu[j] - w[k])^2
            near |= r2 <= reach2
            wk = exp(-r2 * inv2h2)
            num += wk * pv[k]
            den += wk
        end
        near && den > 0 && (z[i, j] = num / den)
    end
    back(v, lo, s, scale) = scale === :log10 ? 10.0^(lo + v * s) : lo + v * s
    return [back(v, xlo, sx, xscale) for v in gu], [back(v, ylo, sy, yscale) for v in gu], z
end

# ----------------------------------------------------------------------------------
# Excess properties against the composition
# ----------------------------------------------------------------------------------

# One panel for each property against the composition of one component of the mixture. The
# articles list the components in their own order, so the fraction is the one of `fraction_of`
# (the first component of the most frequent system by default), taken from `x1`, `x2` or `x3`
# according to where each system has it; only the points whose composition is of the kind `xkind`
# (a mole fraction by default; `nothing` keeps all) are drawn.
function figure_excess(
    data;
    fraction_of::Union{Nothing,AbstractString} = nothing,
    xkind::Union{Nothing,AbstractString} = "Mole fraction",
    color::Union{Nothing,Symbol} = nothing,
    cunit = nothing,
    ncols::Union{Nothing,Integer} = nothing,
    maxpanels::Integer = 12,
    panel_labels = :auto,
    kwargs...,
)
    opts, filters = split_options(kwargs)
    d = prepare_data(data, unit_keywords(color => cunit); filters...)
    if xkind !== nothing
        kinds = column(d, :xkind)
        keep = [String(k) == xkind for k in kinds]
        any(keep) || throw(
            ArgumentError(
                "no point has its composition as $(repr(xkind)); the kinds of the data are $(join(unique(String.(kinds)), "; ")) (`xkind = nothing` draws all)",
            ),
        )
        d = all(keep) ? d : subset_data(d, keep)
    end
    names = String.(column(d, :components))
    component = if fraction_of === nothing
        counts = Dict{String,Int}()
        for n in names
            counts[n] = get(counts, n, 0) + 1
        end
        first(split(first(sort!(collect(counts); by = last, rev = true))[1], '+'))
    else
        fraction_of
    end
    component = String(strip(component))
    function fraction(piece::PlotData)
        comps = String.(column(piece, :components))
        out = fill(NaN, length(piece))
        absent = fill(NaN, length(piece))
        columns = map((:x1, :x2, :x3)) do name
            hasproperty(parent(piece.table), name) ? column(piece, name) : absent
        end
        for i in eachindex(out)
            parts = String.(strip.(split(comps[i], '+')))
            k = findfirst(==(component), parts)
            k === nothing || (out[i] = columns[k][i])
        end
        return out
    end
    x = ComputedVariable(string("x_{", roman_text(component), "}"), fraction)
    return figure_facets(d; x, color, ncols, maxpanels, panel_labels, opts...)
end

# ----------------------------------------------------------------------------------
# Ternary diagram
# ----------------------------------------------------------------------------------

const SQRT3_2 = sqrt(3) / 2

# The point of the triangle with the vertices (0, 0), (1, 0) and (1/2, sqrt(3)/2) for the
# fractions `a`, `b`, `c` of the three components (the vertex of the first component is the
# lower left one, the second the lower right and the third the top).
ternary_xy(b::Real, c::Real) = (b + c / 2, c * SQRT3_2)

# The system that most of the points have.
function most_frequent(names)
    counts = Dict{String,Int}()
    for n in names
        counts[String(n)] = get(counts, String(n), 0) + 1
    end
    return first(sort!(collect(counts); by = last, rev = true))[1]
end

# How the panel of a triangle is, with room at the sides for the names of the lower corners.
function triangle_panel(parts::Vector{String})
    side = triangle_side(parts)
    return (;
        aspect_equal = true,
        frame = false,
        limits = (-side, 1 + side, -0.12, SQRT3_2 + 0.12),
    )
end

# Half of the width of a name, about, in units of the side of the triangle.
name_half_width(name::AbstractString) = 0.014 * length(name)
# The room at each side: a very long name goes toward the middle instead of making the triangle small.
triangle_side(parts) = clamp(0.03 + maximum(name_half_width, parts[1:2]), 0.12, 0.25)

# The triangle: the lines of constant fraction, the border, the numbers along the edges and the names.
function triangle_layers(parts::Vector{String}, grid::Integer, o)
    fg = o.style.foreground
    side = triangle_side(parts)
    layers = Layer[]
    n = max(Int(grid), 1)
    for k = 1:(n-1)
        t = k / n
        # Lines of constant fraction of each component.
        for (p, q) in (
            (ternary_xy(1 - t, 0.0), ternary_xy(0.0, 1 - t)),
            (ternary_xy(t, 0.0), ternary_xy(t, 1 - t)),
            (ternary_xy(0.0, t), ternary_xy(1 - t, t)),
        )
            push!(
                layers,
                Layer(;
                    kind = :lines,
                    x = [p[1], q[1]],
                    y = [p[2], q[2]],
                    color = fg,
                    alpha = 0.18,
                    width = 0.8,
                ),
            )
        end
    end
    push!(
        layers,
        Layer(;
            kind = :lines,
            x = [0.0, 1.0, 0.5, 0.0],
            y = [0.0, 0.0, SQRT3_2, 0.0],
            color = fg,
            width = 1.2,
        ),
    )
    # The ticks along the edges: the fraction of the second component on the bottom edge, of the
    # third on the right edge and of the first on the left edge.
    tx = Float64[]
    ty = Float64[]
    tt = String[]
    for k = 1:(n-1)
        t = k / n
        label = string(round(t; digits = 2))
        p = ternary_xy(t, 0.0)
        push!(tx, p[1])
        push!(ty, p[2] - 0.04)
        push!(tt, label)
        p = ternary_xy(1 - t, t)
        push!(tx, p[1] + 0.045)
        push!(ty, p[2] + 0.02)
        push!(tt, label)
        p = ternary_xy(0.0, 1 - t)
        push!(tx, p[1] - 0.045)
        push!(ty, p[2] + 0.02)
        push!(tt, label)
    end
    push!(layers, Layer(; kind = :text, x = tx, y = ty, text = tt, alpha = 0.7))
    push!(
        layers,
        Layer(;
            kind = :text,
            x = [
                max(-0.02, name_half_width(parts[1]) - side),
                min(1.02, 1 + side - name_half_width(parts[2])),
                0.5,
            ],
            y = [-0.07, -0.07, SQRT3_2 + 0.06],
            text = parts,
            size = o.style.fontsize,
        ),
    )
    return layers
end

function figure_ternary(data; model = nothing, kwargs...)
    data isa TieLines && return figure_ternary_phases(data; model, kwargs...)
    model === nothing && return figure_ternary_points(data; kwargs...)
    data isa Union{PlotData,PointTable} && throw(
        ArgumentError(
            "a `model` is compared with tie lines: give the selection of the database, or `tie_lines(selection)`",
        ),
    )
    figure, filters = split_ternary_keywords(kwargs)
    return figure_ternary_phases(tie_lines(data; filters...); model, figure...)
end

# The keywords of the figure of the tie lines and the ones that filter the selection.
const TERNARY_KEYS = (
    :labels,
    :at,
    :tol,
    :ptol,
    :tie_lines,
    :components,
    :grid,
    :maxpanels,
    :ncols,
    :panel_labels,
    OPTION_KEYS...,
)
function split_ternary_keywords(kwargs)
    mine(pair) = first(pair) in TERNARY_KEYS
    return (; filter(mine, collect(pairs(kwargs)))...),
    (; filter(!mine, collect(pairs(kwargs)))...)
end

function figure_ternary_points(
    data;
    color::Symbol = :value,
    components::Union{Nothing,AbstractString} = nothing,
    grid::Integer = 5,
    cunit = nothing,
    kwargs...,
)
    opts, filters = split_options(kwargs)
    d = prepare_data(data, unit_keywords(color => cunit); filters...)
    o = resolve_options(; opts...)
    names = column(d, :components)
    isempty(names) && throw(ArgumentError("there are no points"))
    system = components === nothing ? most_frequent(names) : String(components)
    rows = findall(==(system), [String(n) for n in names])
    isempty(rows) && throw(ArgumentError("no point has the components $(repr(system))"))
    parts = String.(strip.(split(system, '+')))
    length(parts) == 3 || throw(
        ArgumentError(
            "a ternary diagram needs a system of 3 components; $(repr(system)) has $(length(parts)). Select one with `component = [...], exact = true`",
        ),
    )
    sub = length(rows) == length(d) ? d : subset_data(d, rows_mask(rows, length(d)))
    x1 = Float64.(column(sub, :x1))
    x2 = Float64.(column(sub, :x2))
    x3 = Float64.(column(sub, :x3))
    # The third fraction that the data do not give is what is left.
    for i in eachindex(x3)
        isfinite(x3[i]) || (x3[i] = 1 - x1[i] - x2[i])
    end
    keep =
        findall(i -> isfinite(x1[i]) && isfinite(x2[i]) && isfinite(x3[i]), eachindex(x1))
    isempty(keep) && throw(ArgumentError("the points have no compositions"))
    xy = [ternary_xy(x2[i], x3[i]) for i in keep]
    xs = first.(xy)
    ys = last.(xy)

    layers = triangle_layers(parts, grid, o)

    cs = variable_values(sub, color)[keep]
    finite = [v for v in cs if isfinite(v)]
    isempty(finite) &&
        throw(ArgumentError("the variable $(repr(color)) has no finite values"))
    limits = extrema(finite)
    limits = limits[1] == limits[2] ? (limits[1] - 1, limits[2] + 1) : limits
    keep_data =
        length(keep) == length(sub) ? sub : subset_data(sub, rows_mask(keep, length(sub)))
    groups = point_groups(keep_data, o.marker_by; label_style = o.label_style)
    append!(layers, group_layers(o.style, groups, xs, ys; color = cs))
    panel = PanelSpec(;
        layers,
        colorbar = ColorbarSpec(
            variable_label(sub, color; format = o.format),
            o.style.colormap,
            Float64.(limits),
        ),
        colormap = o.style.colormap,
        colorrange = Float64.(limits),
        triangle_panel(parts)...,
    )
    return FigureSpec(; panels = [panel], style = o.style, size = (640, 560))
end

# ----------------------------------------------------------------------------------
# Points of each year
# ----------------------------------------------------------------------------------

# The outline of the bars of a histogram of unit width centred on each year.
function bars_outline(years::Vector{Float64}, counts::Vector{Float64})
    x = Float64[years[1]-0.4]
    y = Float64[0.0]
    for (t, c) in zip(years, counts)
        append!(x, (t - 0.4, t + 0.4))
        append!(y, (c, c))
    end
    push!(x, years[end] + 0.4)
    push!(y, 0.0)
    return x, y
end

function figure_years(data; cumulative::Bool = true, panel_labels = :auto, kwargs...)
    opts, filters = split_options(kwargs)
    d = prepare_data(data, NamedTuple(); filters...)
    o = resolve_options(; opts...)
    year = column(d, :year)
    known = sort!(Float64[y for y in year if y > 0])
    isempty(known) && throw(ArgumentError("the points have no year"))
    years = collect(minimum(known):maximum(known))
    counts = zeros(length(years))
    for y in known
        counts[Int(y-years[1])+1] += 1
    end
    bx, by = bars_outline(years, counts)
    panels = [
        PanelSpec(;
            layers = [
                Layer(;
                    kind = :polygon,
                    x = bx,
                    y = by,
                    color = o.style.palette[1],
                    alpha = 0.6,
                    width = 1.0,
                ),
            ],
            xlabel = variable_label(d, :year; format = o.format),
            ylabel = roman_text("points"),
            legend = false,
            colormap = o.style.colormap,
        ),
    ]
    if cumulative
        push!(
            panels,
            PanelSpec(;
                layers = [
                    Layer(;
                        kind = :lines,
                        x = years,
                        y = cumsum(counts),
                        color = o.style.palette[min(2, end)],
                        width = 2.0,
                    ),
                ],
                xlabel = variable_label(d, :year; format = o.format),
                ylabel = roman_text("cumulative points"),
                legend = false,
                colormap = o.style.colormap,
            ),
        )
    end
    tags = panel_tags(length(panels), panel_labels, length(panels) > 1)
    panels = [with_tag(p, tags[i]) for (i, p) in enumerate(panels)]
    return FigureSpec(;
        panels,
        nrows = 1,
        ncols = length(panels),
        style = o.style,
        size = (length(panels) == 1 ? 600 : 1000, 420),
    )
end
