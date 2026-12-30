# The plans of the fits that have solvers of their own: the Helmholtz equation of a pure fluid
# (`fit_helmholtz`) and the pairs of a multifluid model (`fit_multifluid`). They are made, shown,
# changed and run by the functions of every other plan (`fit_plan`, `edit_plan`, `fit_model`); the
# methods that need Clapeyron are in its extension.

"""
    HelmholtzPlan

The plan of the fit of a Helmholtz equation of a pure fluid, which [`fit_plan`](@ref) makes for
`SingleFluid`: the `model` that the fit starts from, the `terms` of the residual energy, the `data` (a
[`FitData`](@ref)), the [`HelmholtzOptions`](@ref) in `options` and, in `origins`, where each part comes
from. [`fit_model`](@ref) runs it with the solver of [`fit_helmholtz`](@ref) and returns a
[`FitResult`](@ref), whose `solution` is the [`HelmholtzFit`](@ref).
"""
struct HelmholtzPlan{M<:AbstractModel}
    name::String
    model::M
    terms::HelmholtzTerms{Float64}
    data::FitData
    options::HelmholtzOptions
    critical_origin::NamedTuple{(:T, :p, :rho),NTuple{3,Symbol}}
    # what the plan takes from elsewhere (the equation, the ideal gas, ...) and from where
    origins::Vector{Pair{String,String}}
    left_out::Vector{String}
end

"""
    MultifluidPlan

The plan of the fit of the pairs of a multifluid model, which [`fit_plan`](@ref) makes for `GERG2008`,
`EOS_CG` and `EOS_LNG`: the [`MultifluidSpec`](@ref) in `spec`, one row for each pair in `pairs` (`(; a, b,
points, origin, departure, selected)`: the points of the binary, where its values come from, whether it
has a departure function and whether the fit changes it), the number of points of mixtures of more
components in `wider`, and the keywords of [`fit_multifluid`](@ref) in `options`. [`fit_model`](@ref) runs
it and returns a [`MultifluidFit`](@ref).
"""
struct MultifluidPlan{S,O<:NamedTuple}
    source::S
    spec::MultifluidSpec
    pairs::Vector{
        @NamedTuple{
            a::String,
            b::String,
            points::Int,
            origin::Symbol,
            departure::Bool,
            selected::Bool,
        },
    }
    wider::Int
    options::O
    origins::Vector{Pair{String,String}}
end

show_origins(io::IO, origins) =
    for (what, from) in origins
        println(io, "    ", rpad(what, 36), from)
    end

const CRITICAL_ORIGIN_TEXT = Dict(
    :given => "given by the user, imposed",
    :equation => "the equation of the start, imposed",
    :data => "the critical points of the data, imposed",
    :fitted => "not imposed: what the equation gives",
)

# How the data of a plan are shown: the numbers of points and one line for each group.
function show_data(io::IO, d::FitData, left_out)
    println(
        io,
        "  data: ",
        npoints(d, :train),
        " training, ",
        npoints(d, :validation),
        " validation and ",
        npoints(d, :test),
        " test points in ",
        length(d.groups),
        " groups",
    )
    for g in d.groups
        counts = map(s -> length(subset_range(g, s)), (:train, :validation, :test))
        println(
            io,
            "    ",
            rpad(g.property, 42),
            rpad(phase_label(first(g.phase, 18), g.region), 34),
            lpad(sum(counts), 6),
            "  (",
            join(counts, "/"),
            ")",
            g.region === :all ? "" :
            "  weight " * short(region_weight(d.critical_region, g.property)),
        )
    end
    return show_left_out(io, d, left_out)
end

# The points near the critical point, and what the plan left out by itself.
function show_left_out(io::IO, d::FitData, left_out)
    near = [length(g) for g in d.groups if g.region === :near_critical]
    isempty(near) ||
        println(io, "    near critical: ", sum(near), " points ", d.critical_region)
    critical = filter(in(CRITICAL_PROPERTIES), left_out)
    isempty(critical) || println(
        io,
        "    left out: ",
        join(critical, ", "),
        " (`critical_point = true` keeps them)",
    )
    for text in left_out
        text in CRITICAL_PROPERTIES || println(io, "    left out: ", text)
    end
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", plan::HelmholtzPlan)
    println(io, "HelmholtzPlan of ", plan.name)
    show_data(io, plan.data, plan.left_out)
    return show_equation(io, plan)
end

# The equation of the plan and its solver.
function show_equation(io::IO, plan::HelmholtzPlan)
    println(io, "  equation:")
    counts = plan.terms.counts
    families = ("polynomial", "exponential", "Gaussian", "non-analytic")
    text = join(("$n $f" for (n, f) in zip(counts, families) if n > 0), ", ")
    println(io, "    ", rpad("coefficients", 36), length(plan.terms), " (", text, ")")
    show_origins(io, plan.origins)
    for (name, key) in (
        ("critical temperature", :T),
        ("critical pressure", :p),
        ("critical density", :rho),
    )
        println(io, "    ", rpad(name, 36), CRITICAL_ORIGIN_TEXT[plan.critical_origin[key]])
    end
    o = plan.options
    return print(
        io,
        "  solver: linear least squares of the coefficients, at most ",
        o.solver.iterations,
        " iterations, robust = ",
        repr(o.robust.loss),
        ", balance = ",
        repr(o.balance.balance),
    )
end

Base.show(io::IO, plan::HelmholtzPlan) = print(
    io,
    "HelmholtzPlan(",
    plan.name,
    "; ",
    npoints(plan.data, :train),
    " points, ",
    length(plan.terms),
    " coefficients)",
)

function Base.show(io::IO, ::MIME"text/plain", plan::MultifluidPlan)
    o = plan.options
    println(io, "MultifluidPlan of ", join(plan.spec.components, " + "))
    println(io, "  base: ", plan.spec.base)
    show_origins(io, plan.origins)
    println(io, "  data: ", join(o.properties, ", "))
    println(io, "  pairs:")
    for p in plan.pairs
        what =
            !p.selected ? "kept (not asked for)" :
            p.points < o.min_points ? "kept (fewer than $(o.min_points) points)" : "fitted"
        println(
            io,
            "    ",
            rpad(p.a * " + " * p.b, 36),
            lpad(p.points, 6),
            " points, ",
            p.origin,
            p.departure ? " with a departure function" : "",
            ": ",
            what,
        )
    end
    stages = ["reducing functions of each pair"]
    o.departure && push!(stages, "departure function of each pair")
    o.departure &&
        o.joint &&
        plan.wider > 0 &&
        push!(
            stages,
            "every departure function together (with $(plan.wider) points of mixtures of more components)",
        )
    println(io, "  stages: ", join(stages, "; "))
    return print(
        io,
        "  every stage is kept, and the log gives the loss before and after each one",
    )
end

Base.show(io::IO, plan::MultifluidPlan) = print(
    io,
    "MultifluidPlan(",
    join(plan.spec.components, " + "),
    "; ",
    count(p -> p.selected && p.points >= plan.options.min_points, plan.pairs),
    " of ",
    length(plan.pairs),
    " pairs to fit)",
)

# The names of the options of a Helmholtz fit: the groups of `HelmholtzOptions` and the flat ones.
is_helmholtz_option(name::Symbol) =
    name in fieldnames(HelmholtzOptions) || any(names -> name in names, HELMHOLTZ_FLAT)

"""
    edit_plan(plan::HelmholtzPlan; drop = (), group_weights, critical_region, terms = plan.terms, options...) -> HelmholtzPlan

A copy of the plan of a Helmholtz equation with some changes: `drop`, `group_weights` and
`critical_region` as in the other plans, `terms` another
start ([`HelmholtzTerms`](@ref) or the name of a structure) and any option of [`HelmholtzOptions`](@ref) by
its flat name (`stability = true`, `balance = :none`, `iterations = 100`).
"""
function edit_plan(
    plan::HelmholtzPlan;
    drop = (),
    group_weights = nothing,
    critical_region = group_weights === :sum ? nothing : plan.data.critical_region,
    terms = plan.terms,
    options...,
)
    haskey(options, :critical) && throw(
        ArgumentError(
            "the critical point is part of the start of the equation: give `critical` to `fit_plan`",
        ),
    )
    data = weighted_plan_data(plan, drop, group_weights, critical_region)
    return HelmholtzPlan(
        plan.name,
        plan.model,
        terms isa Symbol ? HelmholtzTerms(terms) : terms,
        data,
        update_options(plan.options; options...),
        plan.critical_origin,
        plan.origins,
        plan.left_out,
    )
end

"""
    edit_plan(plan::MultifluidPlan; pairs = nothing, options...) -> MultifluidPlan

A copy of the plan of a multifluid model with some changes: `pairs`, the pairs to fit (as the names of their
two components), and any keyword of [`fit_multifluid`](@ref) (`departure = false`, `min_points = 50`). The
`properties` choose the points, so they are given to [`fit_plan`](@ref).
"""
function edit_plan(plan::MultifluidPlan; pairs = nothing, options...)
    unknown = setdiff(keys(options), keys(plan.options))
    isempty(unknown) || throw(
        ArgumentError(
            "a multifluid plan has no option $(join(repr.(unknown), ", ")); its options are $(join(keys(plan.options), ", "))",
        ),
    )
    haskey(options, :properties) &&
        throw(ArgumentError("give `property` to `fit_plan`: it chooses the points"))
    rows = plan.pairs
    if pairs !== nothing
        wanted = selected_pairs(plan.spec, pairs)
        rows = [merge(r, (; selected = minmax(r.a, r.b) in wanted)) for r in rows]
    end
    return MultifluidPlan(
        plan.source,
        plan.spec,
        rows,
        plan.wider,
        merge(plan.options, values(options)),
        plan.origins,
    )
end

# The pairs of the user, as sorted names of their components.
function selected_pairs(spec::MultifluidSpec, pairs)
    list = pairs isa Tuple{AbstractString,AbstractString} ? (pairs,) : pairs
    return Set(
        map(collect(list)) do p
            length(p) == 2 ||
                throw(ArgumentError("a pair has two components, got $(repr(p))"))
            a, b = String.(Tuple(p))
            (a in spec.components && b in spec.components && a != b) || throw(
                ArgumentError(
                    "$(repr(a)), $(repr(b)) are not two different components of the model ($(join(spec.components, ", ")))",
                ),
            )
            minmax(a, b)
        end,
    )
end
