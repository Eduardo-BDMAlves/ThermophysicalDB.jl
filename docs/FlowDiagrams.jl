# Flowcharts for the pages of the documentation, drawn as SVG.
#
# A flowchart is a list of boxes (`box`) and the arrows between them (`arrow`); the functions
# below only turn that description into an image that Documenter embeds, in the colours of the
# other diagrams of the site. No package is needed, so the charts build with the rest of the page.

module FlowDiagrams

export FlowFigure,
    box,
    arrow,
    flowchart,
    objective_evaluation,
    fit_algorithm,
    helmholtz_overview,
    helmholtz_iteration,
    helmholtz_phases,
    helmholtz_critical_rule

struct FlowFigure
    svg::String
end

Base.show(io::IO, ::MIME"image/svg+xml", figure::FlowFigure) = print(io, figure.svg)
Base.show(io::IO, ::MIME"text/plain", figure::FlowFigure) =
    print(io, "FlowFigure(", length(figure.svg), " bytes of SVG)")

const BACKGROUND = "#090b17"
const TEXT = "#e8ecff"
const MUTED = "#9aa3c7"
const MONO = "ui-monospace,Consolas,monospace"

# The colour of each kind of box.
const KINDS = Dict(
    :data => "#2fe0ff",
    :model => "#5c8dff",
    :loss => "#ff7a1a",
    :solver => "#ffb000",
    :decision => "#d98cff",
    :result => "#58ff7a",
    :balance => "#ff6fae",
)

"""
    box(id, x, y, w, h, lines; kind = :data, shape = :box)

A box of a flowchart: its centre `(x, y)`, its size, the `lines` of text (the first one in bold) and
the `kind` that sets the colour (`:data`, `:model`, `:loss`, `:solver`, `:decision`, `:result`,
`:balance`). `shape = :diamond` draws a decision.
"""
function box(id, x, y, w, h, lines; kind::Symbol = :data, shape::Symbol = :box)
    return (;
        id = Symbol(id),
        x = Float64(x),
        y = Float64(y),
        w = Float64(w),
        h = Float64(h),
        lines = lines isa AbstractString ? [lines] : collect(String, lines),
        kind,
        shape,
    )
end

"""
    arrow(from, to; from_side = :b, to_side = :t, via = [], label = "", label_at = nothing,
          dashed = false)

An arrow from a side (`:t`, `:b`, `:l`, `:r`) of the box `from` to a side of the box `to`, through
the points `via` (a vector of `(x, y)`, for the arrows that go around the boxes), with an optional
`label` placed at `label_at`.
"""
function arrow(
    from,
    to;
    from_side::Symbol = :b,
    to_side::Symbol = :t,
    via = Tuple{Float64,Float64}[],
    label::AbstractString = "",
    label_at = nothing,
    dashed::Bool = false,
)
    return (;
        from = Symbol(from),
        to = Symbol(to),
        from_side,
        to_side,
        via = [(Float64(p[1]), Float64(p[2])) for p in via],
        label = String(label),
        label_at = label_at === nothing ? nothing :
                   (Float64(label_at[1]), Float64(label_at[2])),
        dashed,
    )
end

escape(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;")

function anchor(b, side::Symbol)
    side === :t && return (b.x, b.y - b.h / 2)
    side === :b && return (b.x, b.y + b.h / 2)
    side === :l && return (b.x - b.w / 2, b.y)
    side === :r && return (b.x + b.w / 2, b.y)
    throw(ArgumentError("side is :t, :b, :l or :r, got $(repr(side))"))
end

number(x) = string(round(x; digits = 1))

function draw_box(b)
    color = KINDS[b.kind]
    x0, y0 = b.x - b.w / 2, b.y - b.h / 2
    shape = if b.shape === :diamond
        points = join(
            (
                string(number(px), ",", number(py)) for (px, py) in (
                    (b.x, y0),
                    (b.x + b.w / 2, b.y),
                    (b.x, b.y + b.h / 2),
                    (b.x - b.w / 2, b.y),
                )
            ),
            " ",
        )
        """<polygon points="$points" fill="$color" fill-opacity="0.10" stroke="$color" stroke-width="1.6"/>"""
    else
        """<rect x="$(number(x0))" y="$(number(y0))" width="$(number(b.w))" height="$(number(b.h))" rx="9" fill="$color" fill-opacity="0.10" stroke="$color" stroke-width="1.6"/>"""
    end
    n = length(b.lines)
    line_height = 17.0
    first_y = b.y - (n - 1) * line_height / 2 + 5
    text = IOBuffer()
    for (i, line) in enumerate(b.lines)
        weight = i == 1 ? "700" : "400"
        fill = i == 1 ? TEXT : MUTED
        mono = startswith(line, "`") && endswith(line, "`")
        content = mono ? line[2:(end-1)] : replace(line, "`" => "")
        family = mono ? MONO : "system-ui,Segoe UI,sans-serif"
        print(
            text,
            """<text x="$(number(b.x))" y="$(number(first_y + (i - 1) * line_height))" text-anchor="middle" font-family="$family" font-size="13.5" font-weight="$weight" fill="$fill">$(escape(content))</text>""",
        )
    end
    return shape * String(take!(text))
end

function draw_arrow(a, boxes)
    from, to = boxes[a.from], boxes[a.to]
    points = [anchor(from, a.from_side); a.via; [anchor(to, a.to_side)]]
    path = join((string(number(p[1]), ",", number(p[2])) for p in points), " ")
    dash = a.dashed ? """ stroke-dasharray="6 5" """ : ""
    out = """<polyline points="$path" fill="none" stroke="$MUTED" stroke-width="1.6"$dash marker-end="url(#head)"/>"""
    if !isempty(a.label)
        at = a.label_at === nothing ? points[max(1, length(points) ÷ 2)] : a.label_at
        out *= """<text x="$(number(at[1]))" y="$(number(at[2]))" font-family="system-ui,Segoe UI,sans-serif" font-size="12" font-style="italic" fill="$TEXT">$(escape(a.label))</text>"""
    end
    return out
end

"""
    flowchart(boxes, arrows; width, height, title = "") -> FlowFigure

The image of a flowchart on a dark background. `boxes` are made by [`box`](@ref) and `arrows` by
[`arrow`](@ref).
"""
function flowchart(boxes, arrows; width::Real, height::Real, title::AbstractString = "")
    index = Dict(b.id => b for b in boxes)
    for a in arrows
        haskey(index, a.from) && haskey(index, a.to) || throw(
            ArgumentError("the arrow $(a.from) -> $(a.to) names a box that does not exist"),
        )
    end
    io = IOBuffer()
    print(
        io,
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 $(number(width)) $(number(height))" width="100%" role="img" aria-label="$(escape(title))">""",
        """<defs><marker id="head" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="$MUTED"/></marker></defs>""",
        """<rect width="100%" height="100%" rx="12" fill="$BACKGROUND"/>""",
    )
    for a in arrows
        print(io, draw_arrow(a, index))
    end
    for b in boxes
        print(io, draw_box(b))
    end
    print(io, "</svg>")
    return FlowFigure(String(take!(io)))
end

# ----------------------------------------------------------------------------------
# The two charts of the tutorial of the fit of an equation of state
# ----------------------------------------------------------------------------------

"""
    objective_evaluation() -> FlowFigure

What happens every time the solver asks for the loss at some parameters `θ`: the model is built,
evaluated at the points, and the deviations become the number that the solver minimizes.
"""
function objective_evaluation()
    boxes = [
        box(
            :theta,
            300,
            45,
            440,
            62,
            [
                "free parameters θ",
                "`segment, sigma, epsilon`  (the solver works in z = θ / s)",
            ];
            kind = :data,
        ),
        box(
            :build,
            300,
            145,
            440,
            72,
            [
                "build the model",
                "`ClapeyronModel`: PC-SAFT with these m, σ, ε/k",
                "(dual numbers go through when it is differentiated)",
            ];
            kind = :model,
        ),
        box(
            :eval,
            300,
            255,
            440,
            78,
            [
                "evaluate every group",
                "ρ(P, T) and w(P, T) at the points, in their phase",
                "the root of the volume of the Helmholtz energy at (P, T)",
            ];
            kind = :model,
        ),
        box(
            :dev,
            300,
            365,
            440,
            78,
            [
                "deviation of each point",
                "r = 100 (measured − calculated) / measured",
                "no root (NaN) counts as the deviation `penalty`",
            ];
            kind = :loss,
        ),
        box(
            :loss,
            300,
            465,
            440,
            62,
            ["loss of each point", "Huber: r²/2 up to δ, linear after it"];
            kind = :loss,
        ),
        box(
            :points,
            300,
            560,
            440,
            62,
            [
                "weight of the point, mean over the group",
                "(1/n) Σ wᵢ · lossᵢ,   wᵢ = 1/uᵢ² (mean 1)",
            ];
            kind = :loss,
        ),
        box(
            :group,
            300,
            655,
            440,
            62,
            ["multiplier of the group", "group_weights  ×  weight of the balance"];
            kind = :balance,
        ),
        box(
            :objective,
            300,
            745,
            440,
            56,
            ["objective(θ) = sum over the groups"];
            kind = :result,
        ),
        box(
            :solver,
            740,
            440,
            250,
            190,
            [
                "solver (L-BFGS, ...)",
                "gradient by ForwardDiff:",
                "exact, through the whole model",
                "line search: step α along",
                "the descent direction",
                "records loss, |∇|, α, θ",
            ];
            kind = :solver,
        ),
    ]
    arrows = [
        arrow(:theta, :build),
        arrow(:build, :eval),
        arrow(:eval, :dev),
        arrow(:dev, :loss),
        arrow(:loss, :points),
        arrow(:points, :group),
        arrow(:group, :objective),
        arrow(
            :objective,
            :solver;
            from_side = :r,
            to_side = :b,
            via = [(740, 745)],
            label = "value and gradient",
            label_at = (560, 735),
        ),
        arrow(
            :solver,
            :theta;
            from_side = :t,
            to_side = :r,
            via = [(740, 45)],
            label = "next θ",
            label_at = (640, 36),
        ),
    ]
    return flowchart(
        boxes,
        arrows;
        width = 900,
        height = 800,
        title = "Evaluation of the loss of a fit",
    )
end

"""
    fit_algorithm() -> FlowFigure

The whole of `fit_parameters(problem; balance = :auto, stagnation = ..., restarts = ...)`: the
search of the solver, the restart when it stagnates and the rounds of the balance of the groups.
"""
function fit_algorithm()
    boxes = [
        box(
            :data,
            300,
            45,
            500,
            62,
            [
                "fit_data: the points become groups",
                "outliers left out · weights by uncertainty · split of the points",
            ];
            kind = :data,
        ),
        box(
            :problem,
            300,
            140,
            500,
            62,
            [
                "FitProblem: data + model + ParameterSpace",
                "initial values, bounds, fixed parameters, loss, deviation",
            ];
            kind = :data,
        ),
        box(
            :scale,
            300,
            235,
            500,
            62,
            [
                "scale the parameters: z = θ / s",
                "`scale = :auto`: s is the size of each initial value",
            ];
            kind = :solver,
        ),
        box(
            :round0,
            300,
            335,
            500,
            66,
            [
                "round 0: the solver, from the initial parameters",
                "no balance yet: only your group_weights count",
            ];
            kind = :solver,
        ),
        box(
            :stagnation,
            300,
            455,
            420,
            120,
            [
                "stagnation?",
                "loss fell by less than tolerance",
                "in the last window iterations",
            ];
            kind = :decision,
            shape = :diamond,
        ),
        box(
            :restart,
            740,
            455,
            270,
            100,
            [
                "restart",
                "from the same point, with the",
                "memory of L-BFGS erased;",
                "then the `fallback` solver",
            ];
            kind = :solver,
        ),
        box(
            :stop,
            300,
            565,
            500,
            66,
            [
                "the search ends",
                "converged · `maxiters` · `patience`",
                "`keep_best = :validation` keeps the best iterate",
            ];
            kind = :solver,
        ),
        box(
            :balance,
            300,
            675,
            500,
            90,
            [
                "balance round k = 1 … `balance_rounds`",
                "σ² = u² + s² for each group  (u: measurements, s: model error)",
                "weight 1/σ², geometric mean 1, ratio ≤ R, damped in the log",
            ];
            kind = :balance,
        ),
        box(
            :more,
            300,
            795,
            380,
            100,
            ["more rounds?", "yes: fit again from the last θ"];
            kind = :decision,
            shape = :diamond,
        ),
        box(
            :result,
            300,
            905,
            500,
            66,
            ["FitResult", "θ · history · balance_report · group_report · bound_report"];
            kind = :result,
        ),
    ]
    arrows = [
        arrow(:data, :problem),
        arrow(:problem, :scale),
        arrow(:scale, :round0),
        arrow(:round0, :stagnation),
        arrow(
            :stagnation,
            :restart;
            from_side = :r,
            to_side = :l,
            label = "yes",
            label_at = (525, 445),
        ),
        arrow(
            :restart,
            :round0;
            from_side = :t,
            to_side = :r,
            via = [(740, 335)],
            label = "search again",
            label_at = (610, 326),
        ),
        arrow(:stagnation, :stop; label = "no", label_at = (310, 530)),
        arrow(:stop, :balance),
        arrow(:balance, :more),
        arrow(
            :more,
            :round0;
            from_side = :l,
            to_side = :l,
            via = [(25, 795), (25, 335)],
            label = "yes, new weights",
            label_at = (34, 600),
        ),
        arrow(:more, :result; label = "no", label_at = (310, 865)),
    ]
    return flowchart(
        boxes,
        arrows;
        width = 900,
        height = 960,
        title = "How fit_parameters works",
    )
end

# ----------------------------------------------------------------------------------
# The charts of the tutorial of the fit of an empirical Helmholtz equation
# ----------------------------------------------------------------------------------

# Boxes of a column: each spec is `(id, lines, kind)` or `(id, lines, kind, shape)`; the boxes are
# stacked from `top` with `gap` between them, each as high as its lines need (a diamond needs more).
function stack(specs; x = 450.0, width = 640.0, top = 20.0, gap = 38.0)
    boxes = []
    y = top
    for spec in specs
        id, lines, kind = spec[1], spec[2], spec[3]
        shape = length(spec) >= 4 ? spec[4] : :box
        w = length(spec) >= 5 ? spec[5] : width
        h = shape === :diamond ? 96.0 : 24.0 + 17.0 * length(lines)
        push!(boxes, box(id, x, y + h / 2, w, h, lines; kind, shape))
        y += h + gap
    end
    return boxes, y - gap
end

# The arrows between consecutive boxes of a column.
chain(boxes) = [arrow(boxes[i].id, boxes[i+1].id) for i = 1:(length(boxes)-1)]

"""
    helmholtz_overview() -> FlowFigure

What `fit_helmholtz(view, fluid)` does, from the points of the database to the report.
"""
function helmholtz_overview()
    boxes, bottom = stack(
        [
            (
                :view,
                [
                    "the points of the database (a view)",
                    "`points(db; ...)`: ρ(p, T), c_p, w, p_sat of one substance",
                ],
                :data,
            ),
            (
                :split,
                [
                    "`fit_data`: groups, weights and split",
                    "groups by property and phase · weight 1/u² · train, validation, test",
                ],
                :data,
            ),
            (
                :critical,
                [
                    "critical constants Tc, pc, ρc",
                    "given → fixed · points agree → fixed · otherwise fitted",
                ],
                :decision,
            ),
            (
                :start,
                [
                    "structure and starting point",
                    "the terms (exponents) of `fluid`; every coefficient nᵢ = 0",
                ],
                :model,
            ),
            (
                :solver,
                [
                    "the solver: damped Gauss–Newton",
                    "repeats the next figure until the cost stops changing",
                ],
                :solver,
            ),
            (
                :after,
                [
                    "covariance and optimality of the result",
                    "Cov(n) = s²(JᵀWJ)⁻¹ · gradient projected on the constraints",
                ],
                :result,
            ),
            (
                :fit,
                [
                    "`HelmholtzFit`",
                    "coefficients, Clapeyron `SingleFluid`, rows, validation history",
                ],
                :result,
            ),
            (
                :report,
                [
                    "`fit_report(fit, data)`",
                    "deviation by subset, property, region · uncertainty",
                ],
                :result,
            ),
        ];
        x = 370.0,
        width = 600.0,
    )
    constraints = box(
        :constraints,
        790,
        boxes[5].y,
        200,
        96,
        ["constraints", "critical point as", "equalities in the", "null space of J"];
        kind = :balance,
    )
    arrows = vcat(
        chain(boxes),
        [arrow(:constraints, :solver; from_side = :l, to_side = :r, dashed = true)],
    )
    return flowchart(
        vcat(boxes, [constraints]),
        arrows;
        width = 900,
        height = bottom + 25,
        title = "How fit_helmholtz works",
    )
end

"""
    helmholtz_iteration() -> FlowFigure

One iteration of the solver: from the coefficients to the next ones.
"""
function helmholtz_iteration()
    boxes, bottom = stack([
        (:n, ["coefficients n and damping λ", "the equation of this iteration"], :data),
        (
            :build,
            [
                "build the equation",
                "αʳ(δ, τ) = Σ nᵢ δ^dᵢ τ^tᵢ exp(−δ^lᵢ) + ... as a Clapeyron `SingleFluid`",
            ],
            :model,
        ),
        (
            :rows,
            [
                "evaluate every row: J (derivatives), r (deviations), w (weights)",
                "density: the pressure at the measured ρ · other properties: at the volume root V(p, T)",
                "vapor pressure: the saturation state of the equation (phase 3 only)",
            ],
            :model,
        ),
        (
            :robust,
            [
                "robust weights ωᵢ",
                "Tukey biweight of the studentized residuals: a point far from the equation weighs less",
            ],
            :loss,
        ),
        (
            :step,
            [
                "the step Δn",
                "minimize ‖W(r − JΔn)‖² + λ‖Δn‖² with the equalities exactly satisfied (SVD in the null space)",
            ],
            :solver,
        ),
        (
            :search,
            ["cost lower at n + αΔn ?", "α = 1, ½, ¼, ... (9 trials)"],
            :decision,
            :diamond,
            420.0,
        ),
        (
            :update,
            [
                "accept: n ← n + αΔn",
                "λ decreases · the validation cost of the new equation is recorded",
            ],
            :data,
        ),
        (:stop, ["stop?", "cost, step, patience, budget"], :decision, :diamond, 420.0),
        (
            :end,
            [
                "converged equation",
                "the best validation iterate if `keep_best = :validation`",
            ],
            :result,
        ),
    ])
    index = Dict(b.id => b for b in boxes)
    arrows = vcat(
        chain(boxes[1:6]),
        [
            arrow(:search, :update; label = "yes", label_at = (460, index[:search].y + 78)),
            arrow(:update, :stop),
            arrow(:stop, :end; label = "yes", label_at = (460, index[:stop].y + 78)),
            arrow(
                :search,
                :step;
                from_side = :r,
                to_side = :r,
                via = [(790, index[:search].y), (790, index[:step].y)],
                label = "no: raise λ",
                label_at = (800, (index[:search].y + index[:step].y) / 2),
            ),
            arrow(
                :stop,
                :build;
                from_side = :l,
                to_side = :l,
                via = [(40, index[:stop].y), (40, index[:build].y)],
                label = "no",
                label_at = (48, (index[:stop].y + index[:build].y) / 2),
            ),
        ],
    )
    return flowchart(
        boxes,
        arrows;
        width = 900,
        height = bottom + 25,
        title = "One iteration of fit_helmholtz",
    )
end

"""
    helmholtz_phases() -> FlowFigure

The three phases of the solver: the pressure rows, all the rows, and the saturation rows.
"""
function helmholtz_phases()
    boxes, bottom = stack(
        [
            (
                :one,
                [
                    "phase 1: the pressure rows only",
                    "p(ρ, T) is linear in nᵢ: one least-squares step gives a first equation",
                ],
                :solver,
            ),
            (
                :two,
                [
                    "phase 2: every row except the vapor pressure",
                    "c_p, w², ... need the volume root: Gauss–Newton until no step helps",
                ],
                :solver,
            ),
            (
                :three,
                [
                    "phase 3: the saturation rows come in",
                    "weight 10⁻³, ×10 per iteration up to 1 (the line of a free equation can be far)",
                ],
                :solver,
            ),
            (
                :done,
                [
                    "converged or stalled",
                    "`fit.stop` says which one · `fit.converged` is the data's uncertainty",
                ],
                :result,
            ),
        ];
        width = 700.0,
    )
    return flowchart(
        boxes,
        chain(boxes);
        width = 900,
        height = bottom + 25,
        title = "The phases of the solver",
    )
end

"""
    helmholtz_critical_rule() -> FlowFigure

How `fit_helmholtz` decides whether a critical constant is fixed or fitted.
"""
function helmholtz_critical_rule()
    boxes = [
        box(
            :given,
            250,
            80,
            300,
            96,
            ["given by the user?", "`critical = (T =, p =, ...)`"];
            kind = :decision,
            shape = :diamond,
        ),
        box(
            :fixed_user,
            700,
            80,
            240,
            62,
            ["fixed", "the value of the user"];
            kind = :result,
        ),
        box(
            :points,
            250,
            230,
            300,
            96,
            ["points in the view?", "Tc, pc, ρc of the archive"];
            kind = :decision,
            shape = :diamond,
        ),
        box(
            :birge,
            250,
            380,
            300,
            96,
            ["references agree?", "Birge ratio ≤ 3"];
            kind = :decision,
            shape = :diamond,
        ),
        box(
            :fixed_data,
            700,
            380,
            240,
            62,
            ["fixed", "weighted mean of the points"];
            kind = :result,
        ),
        box(:fitted, 250, 520, 240, 62, ["fitted", "the data determine it"]; kind = :loss),
        box(
            :impose,
            700,
            520,
            300,
            62,
            ["all three fixed?", "the critical point is imposed"];
            kind = :balance,
        ),
    ]
    arrows = [
        arrow(
            :given,
            :fixed_user;
            from_side = :r,
            to_side = :l,
            label = "yes",
            label_at = (420, 70),
        ),
        arrow(:given, :points; label = "no", label_at = (260, 165)),
        arrow(:points, :birge; label = "yes", label_at = (260, 315)),
        arrow(
            :birge,
            :fixed_data;
            from_side = :r,
            to_side = :l,
            label = "yes",
            label_at = (420, 370),
        ),
        arrow(:birge, :fitted; label = "no", label_at = (260, 465)),
        arrow(
            :points,
            :fitted;
            from_side = :l,
            to_side = :l,
            via = [(40, 230), (40, 520)],
            label = "no",
            label_at = (48, 380),
        ),
        arrow(:fixed_data, :impose),
        arrow(
            :fixed_user,
            :impose;
            from_side = :r,
            to_side = :r,
            via = [(870, 80), (870, 520)],
            dashed = true,
        ),
    ]
    return flowchart(
        boxes,
        arrows;
        width = 900,
        height = 580,
        title = "The rule of the critical constants",
    )
end

end
