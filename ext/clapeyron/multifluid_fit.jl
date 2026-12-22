# ---- a multifluid model fitted pair by pair, then together (fit_multifluid) -----------------

# The sets of `k` or more of the components, as positions.
function component_sets(n::Int, k::Int)
    sets = Vector{Int}[]
    for mask = 1:((1<<n)-1)
        count_ones(mask) >= k || continue
        push!(sets, [i for i = 1:n if (mask >> (i - 1)) & 1 == 1])
    end
    return sets
end

# A selection of a database keeps the repeated points that it was made with.
keeps_repeats(source) = source isa ThermophysicalDB.DatabaseView

system_points(source, names, properties) = ThermophysicalDB.points(
    source;
    (keeps_repeats(source) ? (; duplicate = true) : (;))...,
    component = names,
    exact = true,
    match = :all,
    property = properties,
)

# The pair of the description `fitted` for the components `a` and `b`, written into `spec`.
function with_pair_of(spec::MultifluidSpec, fitted::MultifluidSpec, a, b)
    p = spec_pair(fitted, a, b)
    p === nothing && return spec
    pairs = [q for q in spec.pairs if minmax(q.a, q.b) != minmax(a, b)]
    push!(pairs, p)
    return MultifluidSpec(spec.components; base = spec.base, pures = spec.pures, pairs)
end

# The optimizer of the reducing functions of a binary: with `:auto`, the default one for a pair that has
# no values, where a departure function alone would have to make up for them, and none for the others.
function reducing_optimizer(reducing, binary::MultifluidSpec)
    reducing === :auto || return reducing
    origin = only(ThermophysicalDB.multifluid_pairs(binary)).origin
    return origin in (:default, :estimated) ? :robust : nothing
end

# The two stages of the reducing functions of a binary (see the tutorial of the multifluid fit).
function fit_reducing(
    source,
    sel,
    binary::MultifluidSpec,
    vle,
    optimizer,
    data_settings,
    problem_settings,
    options,
)
    stages = Any[]
    model = ClapeyronModel(binary)
    vle_points = system_points(source, binary.components, vle)
    if length(vle_points) > 0
        data = ThermophysicalDB.fit_data(vle_points, model; data_settings...)
        space =
            ThermophysicalDB.default_parameters(model; pairs = (:beta_T, :gamma_T)).parameters
        result = ThermophysicalDB.fit_pairs(
            FitProblem(data, model, space; problem_settings...);
            optimizer,
            options...,
        )
        binary = ThermophysicalDB.with_fitted_pairs(binary, result)
        push!(stages, result)
    end
    if length(vle_points) < length(sel)
        model = ClapeyronModel(binary)
        data = ThermophysicalDB.fit_data(sel, model; data_settings...)
        space = ThermophysicalDB.default_parameters(model).parameters
        result = ThermophysicalDB.fit_pairs(
            FitProblem(data, model, space; problem_settings...);
            optimizer,
            merge((; grid = 4), options)...,
        )
        binary = ThermophysicalDB.with_fitted_pairs(binary, result)
        push!(stages, result)
    end
    return binary, stages
end

function ThermophysicalDB.fit_multifluid(
    source,
    spec::MultifluidSpec;
    properties = ["Vapor or sublimation pressure", "Mass density"],
    pairs = nothing,
    reducing = :auto,
    departure::Bool = true,
    joint::Bool = true,
    estimate::Union{Nothing,Symbol} = :linear,
    min_points::Integer = 20,
    split = (0.5, 0.25, 0.25),
    split_by::Symbol = :stratified,
    seed::Integer = 1,
    loss = ThermophysicalDB.HuberLoss(1.0),
    penalty::Real = 10.0,
    ridge::Real = 1.0e-3,
    structure::Symbol = :gerg2008_generalized,
    maxiters::Integer = 30,
    data_options::NamedTuple = (;),
    fit_options::NamedTuple = (;),
    reducing_options::NamedTuple = (;),
    verbose::Bool = false,
)
    names = spec.components
    length(names) >= 2 ||
        throw(ArgumentError("a multifluid fit needs two or more components"))
    vle = "Vapor or sublimation pressure"
    props =
        properties isa AbstractString ? [String(properties)] : collect(String, properties)
    data_settings = merge((; split, split_by, seed), data_options)
    problem_settings = (; loss, penalty)
    departure_settings = merge((; loss, penalty, ridge, structure, maxiters), fit_options)
    selected = Set(fitted_pair_indices(spec, pairs))
    current = spec
    rows = NamedTuple{
        (:a, :b, :points, :status, :reducing, :departure),
        Tuple{String,String,Int,Symbol,Vector{Any},Any},
    }[]
    fitted_pairs = Tuple{String,String}[]
    selections = Any[]
    for i in eachindex(names), j = (i+1):length(names)
        a, b = names[i], names[j]
        sel = system_points(source, [a, b], props)
        n = length(sel)
        n > 0 && push!(selections, sel)
        if !((i, j) in selected) || n < min_points
            status = (i, j) in selected ? :few_points : :kept
            push!(rows, (; a, b, points = n, status, reducing = Any[], departure = nothing))
            continue
        end
        verbose && @info "fit_multifluid: $a + $b" points = n
        binary = MultifluidSpec(current, [a, b])
        stages = Any[]
        optimizer = reducing_optimizer(reducing, binary)
        if optimizer !== nothing
            binary, stages = fit_reducing(
                source,
                sel,
                binary,
                vle,
                optimizer,
                data_settings,
                problem_settings,
                merge(fit_options, reducing_options),
            )
        end
        fd = nothing
        if departure
            data = ThermophysicalDB.fit_data(sel, ClapeyronModel(binary); data_settings...)
            fd = ThermophysicalDB.fit_departure(data, binary; departure_settings...)
            binary = fd.spec
            push!(fitted_pairs, (a, b))
        end
        current = with_pair_of(current, binary, a, b)
        push!(
            rows,
            (; a, b, points = n, status = :fitted, reducing = stages, departure = fd),
        )
    end
    # the pairs without values, and those with too few points that have none
    if estimate !== nothing
        before = Set(
            (r.a, r.b) for
            r in ThermophysicalDB.multifluid_pairs(current) if r.origin === :default
        )
        current = ThermophysicalDB.with_estimated_pairs(current; rule = estimate)
        for (k, r) in enumerate(rows)
            (r.a, r.b) in before && (rows[k] = merge(r, (; status = :estimated)))
        end
    end
    # every fitted departure function, together, when there are mixtures of more components
    joint_fit = nothing
    if joint && departure && !isempty(fitted_pairs)
        wider = Any[]
        for set in component_sets(length(names), 3)
            sel = system_points(source, names[set], props)
            length(sel) > 0 && push!(wider, sel)
        end
        if !isempty(wider)
            all_points = reduce(
                (a, b) -> union(a, b; duplicate = keeps_repeats(source)),
                vcat(selections, wider),
            )
            data = ThermophysicalDB.fit_data(
                all_points,
                ClapeyronModel(current);
                data_settings...,
            )
            verbose && @info "fit_multifluid: joint fit" points =
                ThermophysicalDB.npoints(data, :train)
            joint_fit = ThermophysicalDB.fit_departure(
                data,
                current;
                pairs = fitted_pairs,
                departure_settings...,
            )
            current = joint_fit.spec
        end
    end
    return ThermophysicalDB.MultifluidFit(current, rows, joint_fit)
end
