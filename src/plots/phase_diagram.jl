# The ternary diagram of the phases: the measured tie lines of a system of three components at a
# temperature and a pressure, with the boundaries of the regions of two and three phases of the models.

"""
    ternary_phases(model, T, p, compounds; gas = true) -> Vector

The regions of more than one phase of a mixture of three components at the temperature `T` (K) and
the pressure `p` (Pa), as [`plot_ternary`](@ref) draws them: a list of phases in equilibrium, each
one a `(; compositions, states)` with the mole fractions of every phase (in the order of
`compounds`, the InChIKeys of the components) and what each phase is (`:liquid` or `:vapour`). Two phases are
a tie line, three are the corners of a region of three phases. Without `gas` only liquids are looked for.

A [`ClapeyronModel`](@ref) takes them from the `phase_diagram` of Clapeyron. Any other model is
called as `model(T, p)` and returns the list, where each item may be only the compositions of the phases.
"""
ternary_phases(model, T, p, compounds; gas::Bool = true) =
    [phases_of(item) for item in model(T, p)]

phases_of(item::NamedTuple) = item
phases_of(item) = (; compositions = item, states = fill(:liquid, length(item)))

# ---- from tie lines to curves -----------------------------------------------------------------

const TrianglePoint = NTuple{2,Float64}

# A tie line of a model in the coordinates of the triangle.
struct DrawnTieLine
    a::TrianglePoint
    b::TrianglePoint
    states::NTuple{2,Symbol}
end

Base.reverse(l::DrawnTieLine) = DrawnTieLine(l.b, l.a, reverse(l.states))

# two neighbouring tie lines have their ends closer than this
const TIE_LINE_GAP = 0.08
# a tie line shorter than this at the end of a region is next to its critical point
const CRITICAL_TIE_LINE = 0.15
# how far from the corners of a region of three phases the ends of a tie line on its side may be
const CORNER_MARGIN = 0.02
# the fraction of the component that a tie line on an edge of the triangle does not have, less than one
# division of the lattice of Clapeyron (1/128)
const EDGE_MARGIN = 0.005

point_distance(p::TrianglePoint, q::TrianglePoint) = hypot(p[1] - q[1], p[2] - q[2])

# The distance between two tie lines, the second one as it is.
function tie_line_distance(l::DrawnTieLine, m::DrawnTieLine)
    l.states == m.states || return Inf
    return max(point_distance(l.a, m.a), point_distance(l.b, m.b))
end

# `m` turned so that its ends are next to those of `l`.
function turned_as(l::DrawnTieLine, m::DrawnTieLine)
    r = reverse(m)
    return tie_line_distance(l, r) < tie_line_distance(l, m) ? r : m
end

"""
    order_tie_lines(lines) -> Vector{Vector{DrawnTieLine}}

The tie lines of a model, which come in no order, as one ordered vector for each region of two phases.
The tie lines of a region do not cross, so they follow each other from one end of the region to the
other: the walk goes from each one to the nearest that is left, and it starts at an end, which is
the tie line farthest from any other of the region.
"""
function order_tie_lines(lines::Vector{DrawnTieLine})
    left = copy(lines)
    regions = Vector{DrawnTieLine}[]
    while !isempty(left)
        region = walk!([popfirst!(left)], left; branches = true)
        start = argmax(l -> tie_line_distance(region[1], turned_as(region[1], l)), region)
        rest = filter(l -> l !== start, region)
        ordered = walk!([start], rest)
        push!(regions, ordered)
        # those that the ordered walk cannot reach, if any, are a region of their own
        append!(left, rest)
    end
    return regions
end

# Take from `left` the nearest tie line to the last of `region` while there is one that is close. With `branches`
# it also goes on from the other tie lines of `region`, which finds the whole region but in no order.
function walk!(
    region::Vector{DrawnTieLine},
    left::Vector{DrawnTieLine};
    branches::Bool = false,
)
    back = length(region)
    while !isempty(left) && back > 0
        from = region[back]
        k = argmin(i -> tie_line_distance(from, turned_as(from, left[i])), eachindex(left))
        next = turned_as(from, left[k])
        if tie_line_distance(from, next) <= TIE_LINE_GAP
            push!(region, next)
            deleteat!(left, k)
            back = length(region)
        elseif branches
            back -= 1
        else
            break
        end
    end
    return region
end

# Whether the region ends at the tie line `l` in a critical point, where the two phases become one: `l`
# is short, and it is neither on an edge of the triangle (the gap of a binary) nor on a side of a region of
# three phases.
function ends_critical(l::DrawnTieLine, corners::AbstractVector)
    point_distance(l.a, l.b) <= CRITICAL_TIE_LINE || return false
    on_edge = any(zip(triangle_fractions(l.a), triangle_fractions(l.b))) do (u, v)
        max(u, v) <= EDGE_MARGIN
    end
    on_edge && return false
    near(p, corner) = any(q -> point_distance(p, q) <= CORNER_MARGIN, corner)
    return !any(corner -> near(l.a, corner) && near(l.b, corner), corners)
end

# The fractions of the three components at a point of the triangle.
function triangle_fractions(p::TrianglePoint)
    c = p[2] / SQRT3_2
    b = p[1] - c / 2
    return (1 - b - c, b, c)
end

# The boundary of a region of two phases as lines to draw: one for each phase, joined into one where
# the region ends in a critical point.
function region_boundary(region::Vector{DrawnTieLine}, corners)
    a, b = [l.a for l in region], [l.b for l in region]
    at_start = ends_critical(first(region), corners)
    at_end = length(region) > 1 && ends_critical(last(region), corners)
    at_start && at_end && return [vcat(a, reverse(b), a[1:1])]
    at_end && return [vcat(a, reverse(b))]
    at_start && return [vcat(reverse(a), b)]
    return [a, b]
end

# What the figure draws of a model: the boundaries, a few tie lines and the regions of three phases.
function ternary_model_layers(phases, tie_lines::Integer; color, label, linestyle)
    corner(x) = ternary_xy(Float64(x[2]), Float64(x[3]))
    lines = [
        DrawnTieLine(corner.(e.compositions)..., Tuple(e.states)) for
        e in phases if length(e.compositions) == 2
    ]
    triangles = [corner.(e.compositions) for e in phases if length(e.compositions) == 3]
    line(points; kwargs...) = Layer(;
        kind = :lines,
        x = first.(points),
        y = last.(points),
        color,
        linestyle,
        kwargs...,
    )
    layers = Layer[]
    for t in triangles
        push!(
            layers,
            Layer(;
                kind = :polygon,
                x = first.(t),
                y = last.(t),
                color,
                alpha = 0.15,
                width = 1.2,
            ),
        )
    end
    regions = order_tie_lines(lines)
    total = length(lines)
    for region in regions
        # the tie lines are shared between the regions by their size, at least one for each
        n = tie_lines == 0 ? 0 : max(1, round(Int, tie_lines * length(region) / total))
        n = min(n, length(region))
        for k = 1:n
            l = region[clamp(round(Int, (k - 0.5) / n * length(region) + 0.5), 1, end)]
            push!(layers, line([l.a, l.b]; alpha = 0.45, width = 0.8))
        end
    end
    named = false
    for region in regions, boundary in region_boundary(region, triangles)
        push!(layers, line(boundary; width = 2.0, label = named ? "" : label))
        named = true
    end
    # the model of the legend, also when it only has a region of three phases or none
    named || push!(layers, line([(NaN, NaN)]; width = 2.0, label))
    return layers
end

# ---- the figure ----------------------------------------------------------------------------

# The pressure of the diagram of tie lines whose source gives none (kPa): two liquids hardly change with it.
const ATMOSPHERIC_KPA = 101.325

# The groups of sorted values that are within `tol` of the middle of their group. Unlike
# `cluster_values`, a series of close values (the boiling temperatures of an isobar) is several groups.
function groups_within(values::AbstractVector{Float64}, tol::Real)
    groups = Vector{Int}[]
    start = NaN
    for i in sortperm(values)
        if isempty(groups) || values[i] - start > 2 * tol
            push!(groups, Int[])
            start = values[i]
        end
        push!(groups[end], i)
    end
    return groups
end

# The rows of each panel: the tie lines at one temperature (one of `at`, or those of the data) and one pressure.
function ternary_sections(T, p, at, tol, ptol)
    sections = Vector{Int}[]
    by_temperature =
        at === nothing ? groups_within(T, tol) :
        [findall(t -> abs(t - wanted) <= tol, T) for wanted in at]
    for rows in by_temperature
        for group in groups_within(log.(p[rows]), ptol)
            push!(sections, rows[group])
        end
    end
    return sections
end

"""
    figure_ternary_phases(lines::TieLines; model, at, tol, ptol, ...) -> FigureSpec

The measured tie lines of a system of three components, a panel for each temperature and pressure, with
the diagram of each model. See [`plot_ternary`](@ref).
"""
function figure_ternary_phases(
    lines;
    model = nothing,
    labels = nothing,
    at = nothing,
    tol::Real = 0.5,
    ptol::Real = 0.01,
    tie_lines::Integer = 8,
    components::Union{Nothing,AbstractString} = nothing,
    grid::Integer = 5,
    maxpanels::Integer = 6,
    ncols::Union{Nothing,Integer} = nothing,
    panel_labels = :auto,
    kwargs...,
)
    tie_lines >= 0 ||
        throw(ArgumentError("`tie_lines` is the number of tie lines of a model"))
    opts, rest = split_options(kwargs)
    isempty(rest) || throw(
        ArgumentError(
            "the figure of the tie lines has no keyword $(join(repr.(keys(rest)), ", "))",
        ),
    )
    o = resolve_options(; opts...)
    lines = lines[findall(!isempty, lines.compound3)]
    isempty(lines) &&
        throw(ArgumentError("the selection has no tie lines of three components"))
    system = components === nothing ? most_frequent(lines.components) : String(components)
    lines = lines[findall(==(system), lines.components)]
    isempty(lines) && throw(ArgumentError("no tie line has the components $(repr(system))"))
    parts = String.(strip.(split(system, '+')))
    compounds = [lines.compound1[1], lines.compound2[1], lines.compound3[1]]
    T = lines.temperature
    p = [isfinite(v) ? v : ATMOSPHERIC_KPA for v in lines.pressure]
    sections = ternary_sections(
        T,
        p,
        at isa Real ? [Float64(at)] : at,
        Float64(tol),
        Float64(ptol),
    )
    isempty(sections) && throw(ArgumentError("no tie line of the data is at $(at) K"))
    if length(sections) > maxpanels
        total = length(sections)
        richest = sort!(sortperm(length.(sections); rev = true)[1:maxpanels])
        sections = sections[richest]
        @info "the data have $total temperatures and pressures; the $maxpanels with most tie lines are drawn (choose with `at = ...` or raise `maxpanels`)"
    end
    groups = tie_line_groups(lines, o)
    entries = model === nothing ? Tuple{String,Any}[] : model_entries(model, labels)
    panels = map(sections) do rows
        level, pressure = sum(T[rows]) / length(rows), sum(p[rows]) / length(rows)
        gas = any(i -> is_gas_phase(lines.phase2[i]), rows)
        layers = triangle_layers(parts, grid, o)
        for (k, (label, m)) in enumerate(entries)
            phases = ternary_phases(m, level, 1000 * pressure, compounds; gas)
            append!(
                layers,
                ternary_model_layers(
                    phases,
                    tie_lines;
                    color = model_color(o.style, k, length(entries)),
                    linestyle = model_linestyle(k, length(entries)),
                    label,
                ),
            )
        end
        append!(layers, measured_tie_line_layers(lines, rows, groups, gas, o))
        return PanelSpec(;
            layers,
            title = "T = $(compact_number(level)) K, p = $(compact_number(pressure)) kPa",
            colormap = o.style.colormap,
            triangle_panel(parts)...,
        )
    end
    n = length(panels)
    nc = ncols === nothing ? min(3, n) : min(Int(ncols), n)
    tags = panel_tags(n, panel_labels, n > 1)
    return FigureSpec(;
        panels = [with_tag(panel, tags[i]) for (i, panel) in enumerate(panels)],
        nrows = cld(n, nc),
        ncols = nc,
        style = o.style,
        size = n == 1 ? (760, 560) : grid_size(nc, cld(n, nc); legend = true),
    )
end

# The groups of the legend of the tie lines, from their points: the references, the methods, ...
function tie_line_groups(lines, o)
    positions = map(first, getfield(lines, :rows))
    order = sortperm(positions)
    d = plotdata(chosen_points(getfield(lines, :view), positions))
    groups = point_groups(d, o.marker_by; label_style = o.label_style)
    # the points of the selection are in the order of the database, the tie lines may not be
    return [PointGroup(g.label, order[g.rows], g.highlight) for g in groups]
end

# The measured tie lines `rows`: a thin line between two markers, the open one for the gas.
function measured_tie_line_layers(lines, rows, groups, gas::Bool, o)
    fg = o.style.foreground
    ends(i) = (ternary_xy(lines.x2[i], lines.x3[i]), ternary_xy(lines.y2[i], lines.y3[i]))
    layers = Layer[]
    for i in rows
        a, b = ends(i)
        push!(
            layers,
            Layer(;
                kind = :lines,
                x = [a[1], b[1]],
                y = [a[2], b[2]],
                color = fg,
                alpha = 0.5,
                width = 0.8,
            ),
        )
    end
    inside = Set(rows)
    for (k, g) in enumerate(groups)
        mine = filter(in(inside), g.rows)
        isempty(mine) && continue
        marker, _, highlight = group_look(o.style, g, k)
        color = something(highlight, o.style.palette[1])
        liquids, gases = TrianglePoint[], TrianglePoint[]
        for i in mine
            a, b = ends(i)
            push!(liquids, a)
            push!(is_gas_phase(lines.phase2[i]) ? gases : liquids, b)
        end
        for (points, filled) in ((liquids, true), (gases, false))
            isempty(points) && continue
            push!(
                layers,
                Layer(;
                    kind = :scatter,
                    x = first.(points),
                    y = last.(points),
                    color,
                    marker,
                    filled,
                    label = filled ? g.label : "",
                    size = o.style.markersize,
                ),
            )
        end
    end
    if gas
        for (label, filled) in (("liquid", true), ("gas", false))
            push!(
                layers,
                Layer(; kind = :scatter, x = [NaN], y = [NaN], color = fg, filled, label),
            )
        end
    end
    return layers
end
