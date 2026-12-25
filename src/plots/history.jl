# The figure of the history of a fit: how the loss, the gradient, the step, the loss of each group,
# the parameters and the balance of the groups evolve along the iterations. Made of the same layers
# as the other figures, so that both backends draw it.

# The points of a series that can go on a logarithmic axis.
function log_series(x, y)
    keep = [i for i in eachindex(y) if isfinite(y[i]) && y[i] > 0]
    return Float64.(x[keep]), Float64.(y[keep])
end

# A label in text (the labels of the axes are LaTeX): roman letters with the spaces kept.
roman(text::AbstractString) = string(raw"\mathrm{", replace(text, " " => raw"\ "), "}")

function history_panel(; title, ylabel, layers, yscale = :linear, legend = false)
    return PanelSpec(;
        layers,
        xlabel = roman("iteration"),
        ylabel = roman(ylabel),
        title,
        yscale,
        legend,
    )
end

# The vertical lines of the events of the fit (restarts, change of solver, stop) and the start of
# each round of the balance.
function history_marks(h::FitHistory, style::PlotStyle)
    layers = Layer[]
    starts = Float64[]
    for k = 2:length(h.iteration)
        h.round[k] != h.round[k-1] && push!(starts, h.iteration[k])
    end
    isempty(starts) || push!(
        layers,
        Layer(;
            kind = :vline,
            x = starts,
            color = style.foreground,
            linestyle = :dot,
            alpha = 0.6,
            width = 1.0,
            label = "round of the balance",
        ),
    )
    for (kind, label, color) in (
        (:restart, "restart", style.palette[min(5, end)]),
        (:switch, "other solver", style.palette[min(6, end)]),
        (:stop, "stop", style.palette[min(2, end)]),
    )
        at = [Float64(e.iteration) for e in h.events if e.kind === kind]
        isempty(at) || push!(
            layers,
            Layer(;
                kind = :vline,
                x = at,
                color,
                linestyle = :dash,
                alpha = 0.8,
                width = 1.2,
                label,
            ),
        )
    end
    return layers
end

function figure_history(result; kwargs...)
    opts = (; (k => v for (k, v) in kwargs if k in (:style, :colormap, :unitformat))...)
    o = resolve_options(; opts...)
    h = result isa FitHistory ? result : result.history
    h === nothing && throw(
        ArgumentError(
            "this result has no history: the backend `:optimization` records it (`history = :full`)",
        ),
    )
    isempty(h.iteration) && throw(ArgumentError("the history has no iterations"))
    style = o.style
    palette = style.palette
    colour(k) = palette[mod1(k, length(palette))]
    x = Float64.(h.iteration)
    marks = history_marks(h, style)
    panels = PanelSpec[]

    loss_layers = Layer[]
    lx, ly = log_series(x, h.loss)
    push!(
        loss_layers,
        Layer(;
            kind = :lines,
            x = lx,
            y = ly,
            color = colour(1),
            label = "training",
            width = 2.0,
        ),
    )
    vx, vy = log_series(x, h.validation)
    isempty(vx) || push!(
        loss_layers,
        Layer(;
            kind = :lines,
            x = vx,
            y = vy,
            color = colour(5),
            label = "validation",
            linestyle = :dash,
            width = 2.0,
        ),
    )
    push!(
        panels,
        history_panel(;
            title = "loss",
            ylabel = "loss",
            layers = vcat(loss_layers, marks),
            yscale = :log10,
            legend = true,
        ),
    )

    gx, gy = log_series(x, h.gradient_norm)
    isempty(gx) || push!(
        panels,
        history_panel(;
            title = "gradient",
            ylabel = "norm of the gradient",
            layers = vcat(
                [Layer(; kind = :lines, x = gx, y = gy, color = colour(1), width = 2.0)],
                marks,
            ),
            yscale = :log10,
        ),
    )

    sx, sy = log_series(x, h.step)
    isempty(sx) || push!(
        panels,
        history_panel(;
            title = "step of the line search",
            ylabel = "step",
            layers = vcat(
                [Layer(; kind = :lines, x = sx, y = sy, color = colour(1), width = 2.0)],
                marks,
            ),
            yscale = :log10,
        ),
    )

    with_groups = !isempty(h.group_losses) && all(!isempty, h.group_losses)
    if with_groups
        layers = Layer[]
        for (i, (property, phase, region)) in enumerate(h.groups)
            gx, gy = log_series(x, [v[i] for v in h.group_losses])
            isempty(gx) && continue
            push!(
                layers,
                Layer(;
                    kind = :lines,
                    x = gx,
                    y = gy,
                    color = colour(i),
                    label = group_label(property, phase_label(phase, region)),
                    width = 2.0,
                ),
            )
        end
        isempty(layers) || push!(
            panels,
            history_panel(;
                title = "loss of each group",
                ylabel = "loss of the group",
                layers = vcat(layers, marks),
                yscale = :log10,
                legend = true,
            ),
        )
    end

    last = h.parameters[end]
    layers = Layer[]
    for (i, name) in enumerate(h.names)
        reference = last[i] == 0 ? 1.0 : last[i]
        push!(
            layers,
            Layer(;
                kind = :lines,
                x,
                y = [θ[i] / reference for θ in h.parameters],
                color = colour(i),
                label = string(name),
                width = 2.0,
            ),
        )
    end
    length(layers) <= 12 && push!(
        panels,
        history_panel(;
            title = "parameters",
            ylabel = "parameter / final value",
            layers = vcat(layers, marks),
            legend = true,
        ),
    )

    if length(h.weights) > 1
        rounds = Float64.(0:(length(h.weights)-1))
        layers = Layer[]
        for (i, (property, phase, region)) in enumerate(h.groups)
            push!(
                layers,
                Layer(;
                    kind = :lines,
                    x = rounds,
                    y = [w[i] for w in h.weights],
                    color = colour(i),
                    label = group_label(property, phase_label(phase, region)),
                    width = 2.0,
                    marker = :circle,
                ),
            )
        end
        push!(
            panels,
            PanelSpec(;
                layers,
                xlabel = roman("round of the balance"),
                ylabel = roman("weight of the group"),
                title = "balance of the groups",
                yscale = :log10,
                legend = true,
            ),
        )
    end

    n = length(panels)
    ncols = n == 1 ? 1 : 2
    nrows = cld(n, ncols)
    tagged = [with_tag(p, t) for (p, t) in zip(panels, panel_tags(n, :auto, n > 1))]
    return FigureSpec(;
        panels = tagged,
        nrows,
        ncols,
        style,
        size = (460 * ncols + 40, 320 * nrows + 40),
    )
end

group_label(property, phase) =
    isempty(phase) ? property : string(property, " (", phase, ")")

"""
    plot_history(result; style, colormap, ...)
    plot_history(history::FitHistory; ...)

How a fit went, from the [`FitHistory`](@ref) of the `result` that [`fit_parameters`](@ref)
returns (`result.history`, or the history itself): the loss of the training points (and of the validation points, when
there are), the norm of the gradient, the step of the line search, the loss of each group, the
parameters as a fraction of their final value and, with `balance = :auto`, the weight that each
group had in each round. Vertical lines mark the restarts, the change of solver and the stop (dashed) and
the start of each round of the balance (dotted).

How to read it: a loss that falls and flattens with a gradient that goes to zero is a converged
search; a loss that flattens with a gradient that does not go to zero, and a step that shrinks, is
a search that is stuck (restart it, or give a `fallback` solver); a validation loss that rises
while the training loss falls is overfitting (`keep_best = :validation`); a parameter that keeps
moving while the loss is flat is one that the data do not determine.

`style`, `colormap` and `unitformat` are those of the other figures; `backend`, `size` and
`spec = true` as well.
"""
plot_history(result; kwargs...) = draw(figure_history, result; kwargs...)
