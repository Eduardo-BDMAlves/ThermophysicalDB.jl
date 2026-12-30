# Starts from group contributions. A component without parameters in Clapeyron takes those that a
# group contribution method gives, as files of the constructor (like `pures`), and a pair without
# parameters takes the ones that agree best with the activity coefficients of UNIFAC. They are
# starts only: the parameters of the groups are never fitted and no value of UNIFAC is data.

# the name of the files with the values from groups, by which the catalogue tells their origin
const GROUP_FILES = "groupstart"

# The group contribution method of each equation, and the constructors that take its values.
const GROUP_METHODS = (
    SAFTgammaMie = (Clapeyron.SAFTVRMie,),
    gcPCPSAFT = (Clapeyron.PCSAFT, Clapeyron.PCPSAFT, Clapeyron.sPCSAFT),
    # not `tcPR` and `tcRK`, which do not read the `userlocations` of the equation
    Joback = (Clapeyron.PR, Clapeyron.PR78, Clapeyron.RK, Clapeyron.SRK),
)
group_method(eos) = findfirst(list -> any(e -> e === eos, list), GROUP_METHODS)

# ---- the groups of a component -----------------------------------------------------------------

# What the user gave for a component: its groups, or a `NamedTuple` with those of each method.
given_groups(groups::Symbol, name, method) = nothing
function given_groups(groups, name, method)
    for (component, value) in groups
        String(component) == name || continue
        value isa NamedTuple && return get(value, method, nothing)
        # a plain list is of the method of the equation
        return method === :UNIFAC ? nothing : value
    end
    return nothing
end

function check_groups(groups, components)
    groups isa Symbol && return groups in (:auto, :none) || throw(
        ArgumentError(
            "`groups` is `:auto`, `:none` or the groups of the components, got $(repr(groups))",
        ),
    )
    for (component, value) in groups
        String(component) in components ||
            throw(ArgumentError("$(component) of `groups` is not a component of the model"))
        value isa NamedTuple || continue
        for method in keys(value)
            method === :UNIFAC ||
                haskey(GROUP_METHODS, method) ||
                throw(
                    ArgumentError(
                        "`groups` has no method $(method); the methods are $(join((keys(GROUP_METHODS)..., :UNIFAC), ", "))",
                    ),
                )
        end
    end
    return true
end

# The groups of a component in the list of `method`, from the user or from the structure of the
# compound; `nothing` when neither gives them.
function component_groups(groups, source, name, method::Symbol)
    mine = given_groups(groups, name, method)
    mine === nothing ||
        return Pair{String,Int}[String(first(g)) => Int(last(g)) for g in mine]
    ThermophysicalDB.can_identify_groups() || return nothing
    smiles = ThermophysicalDB.component_smiles(source, name)
    smiles === nothing && return nothing
    try
        return ThermophysicalDB.identify_groups(smiles, Val(method))
    catch err
        # GCIdentifier has no other error for a structure that its groups do not cover
        err isa ErrorException || rethrow()
        return nothing
    end
end

# ---- the parameters of a component -------------------------------------------------------------

# Whether the constructor has no values for the component. Any other error is left for the
# constructor of the whole model, which says it better.
function lacks_values(constructor, name; keywords...)
    try
        constructor([name]; keywords...)
        return false
    catch err
        return err isa MissingException
    end
end

with_groups_error(name, method) = ArgumentError(
    "Clapeyron has no parameters for $(name), and its groups for a start from $(method) are not known: give them (`groups = ($(repr(name)) => [\"CH3\" => 2, ...],)`), or run `using GCIdentifier` to find them from the structure in the compound database; `userlocations` takes parameters of your own",
)

# The values of the components without parameters, as files for the constructor, and the names of
# those components.
function with_groups(eos, components, chosen, pures, groups, source)
    check_groups(groups, components)
    started = String[]
    method = groups === :none ? nothing : group_method(eos)
    fitted = String[only(Clapeyron.component_list(pure_model(r))) for r in pures]
    equation = (; (k => v for (k, v) in pairs(chosen) if k !== :idealmodel)...)
    ideal = get(chosen, :idealmodel, nothing)
    ideal_files = get(chosen, :ideal_userlocations, String[])
    files = Dict{Symbol,Vector{String}}()
    dir = mktempdir()
    # values that the user gave as numbers are of all the components, not of one
    whole = any(v -> v isa Union{NamedTuple,AbstractDict}, values(chosen))
    for (i, name) in enumerate(components)
        name in fitted && continue
        location = mkpath(joinpath(dir, string(i)))
        if method !== nothing
            asked = given_groups(groups, name, method) !== nothing
            if asked || (!whole && lacks_values(eos, name; equation...))
                found = component_groups(groups, source, name, method)
                found === nothing && throw(with_groups_error(name, method))
                for (keyword, file) in group_files(Val(method), name, found, location)
                    push!(get!(files, keyword, String[]), file)
                end
                push!(started, name)
            end
        end
        has_ideal_form(ideal) && !whole || continue
        lacks_values(ideal, name; userlocations = ideal_files) || continue
        found = ideal_file(ideal, name, groups, source, location)
        if found === nothing
            groups === :none && continue       # the constructor says which value is missing
            throw(with_groups_error(name, :Joback))
        end
        file, from_groups = found
        push!(get!(files, :ideal_userlocations, String[]), file)
        from_groups && !(name in started) && push!(started, name)
    end
    isempty(files) && return chosen, started
    return add_locations(chosen, files), started
end

group_table(type, table, location) =
    Clapeyron.ParamTable(type, table; name = GROUP_FILES, location)

# The sites of a component made of groups, `CH2OH/e1`, by the names of the components of Clapeyron,
# `H` and `e`: with other names a component would associate through both sets. Two groups that
# associate keep their own names, and the names of Clapeyron then have no sites.
function component_sites(model)
    names, counts = String.(model.sites.sites[1]), model.sites.n_sites[1]
    single = allequal(first(split(n, '/')) for n in names)
    short(n) = single ? replace(last(split(n, '/')), r"[0-9]+$" => "") : n
    renamed = short.(names)
    # two kinds of electron sites of one group would become one
    allunique(renamed) || (renamed = names)
    columns = Dict{String,Int}("H" => 0, "e" => 0)
    for (n, count) in zip(renamed, counts)
        columns[n] = Int(count)
    end
    return Dict(zip(names, renamed)), sort!(collect(columns))
end

# The tables of a SAFT model of one component, with the lengths in Å as in the files of Clapeyron.
function saft_files(model, name, location, extra)
    p = model.params
    renamed, columns = component_sites(model)
    single = (;
        species = [name],
        Mw = [p.Mw.values[1]],
        segment = [p.segment.values[1]],
        sigma = [1.0e10 * p.sigma.values[1, 1]],
        epsilon = [p.epsilon.values[1, 1]],
        extra...,
        (Symbol("n_", site) => [n] for (site, n) in columns)...,
    )
    files = [:userlocations => group_table(:like, single, location)]
    energy, volume = p.epsilon_assoc.values, p.bondvol.values
    isempty(energy.values) && return files
    sites = String.(model.sites.sites[1])
    pairs_ = map(energy.indices) do index
        _, _, a, b = Clapeyron.Compressed4DMatrices.idx_to_ijab(index)
        return (renamed[sites[a]], renamed[sites[b]])
    end
    association = (;
        species1 = fill(name, length(pairs_)),
        species2 = fill(name, length(pairs_)),
        site1 = first.(pairs_),
        site2 = last.(pairs_),
        epsilon_assoc = Float64.(energy.values),
        bondvol = Float64.(volume.values),
    )
    push!(files, :userlocations => group_table(:assoc, association, location))
    return files
end

function group_files(::Val{:SAFTgammaMie}, name, groups, location)
    model = Clapeyron.SAFTgammaMie([(name, groups)]).vrmodel
    p = model.params
    extra = (; lambda_r = [p.lambda_r.values[1, 1]], lambda_a = [p.lambda_a.values[1, 1]])
    return saft_files(model, name, location, extra)
end

function group_files(::Val{:gcPCPSAFT}, name, groups, location)
    model = Clapeyron.HomogcPCPSAFT([(name, groups)]).pcpmodel
    return saft_files(model, name, location, (; dipole = [model.params.dipole.values[1]]))
end

function group_files(::Val{:Joback}, name, groups, location)
    model = Clapeyron.JobackIdeal([(name, groups)])
    Tc = only(Clapeyron.JobackGC.T_c(model))
    Pc = only(Clapeyron.JobackGC.P_c(model))
    table = (;
        species = [name],
        Mw = [model.params.Mw.values[1]],
        Tc = [Tc],
        Pc = [Pc],
        Vc = [only(Clapeyron.JobackGC.V_c(model))],
        acentricfactor = [lee_kesler_acentric(only(Clapeyron.JobackGC.T_b(model)), Tc, Pc)],
    )
    file = group_table(:like, table, location)
    return [
        :userlocations => file,
        :alpha_userlocations => file,
        :translation_userlocations => file,
    ]
end

# The acentric factor from the normal boiling point and the critical point (Lee and Kesler, 1975).
function lee_kesler_acentric(Tb, Tc, Pc)
    θ = Tb / Tc
    f0 = 5.92714 - 6.09648 / θ - 1.28862 * log(θ) + 0.169347 * θ^6
    f1 = 15.2518 - 15.6875 / θ - 13.4721 * log(θ) + 0.43577 * θ^6
    return (log(101325.0 / Pc) - f0) / f1
end

# ---- the pairs of a mixture --------------------------------------------------------------------

# The states where a model is compared with UNIFAC: the temperatures (K) where its parameters were
# fitted, the mole fractions of the first component, and a pressure (Pa) that keeps most liquids
# compressed.
const UNIFAC_TEMPERATURES = (298.15, 323.15, 348.15)
const UNIFAC_FRACTIONS = (0.05, 0.25, 0.5, 0.75, 0.95)
const UNIFAC_PRESSURE = 1.0e6
const UNIFAC_ITERATIONS = 50
# The largest `k` of a start, and the size of a step in it.
const UNIFAC_K = 0.3
const UNIFAC_K_SCALE = 0.1

# The mixture with a start from UNIFAC in the pairs that have no parameters. Nothing changes for a
# pair whose groups are not known or whose groups UNIFAC has no interaction for.
function with_unifac(m::ClapeyronModel, groups, source)
    n = length(m.components)
    n > 1 && groups !== :none && !is_multifluid(m.model) || return m
    activity = activity_of(m.model)
    activity !== nothing && activity_parameters(activity) === nothing && return m
    # Margules and van Laar have two parameters and no pairs in Clapeyron
    known = map(name -> component_groups(groups, source, name, :UNIFAC), m.components)
    model = m.model
    origins = Dict{Symbol,Symbol}()
    for i = 1:n, j = (i+1):n
        (known[i] === nothing || known[j] === nothing) && continue
        kinds = activity === nothing ? (:k,) : activity_parameters(activity).fitted
        settings = pair_settings(model, activity, kinds, i, j)
        isempty(settings) && continue
        all(s -> iszero_pair(pair_value(model, s)), settings) || continue
        target = unifac_target(m.components[[i, j]], known[[i, j]])
        target === nothing && continue
        model === m.model && (model = deepcopy(m.model))
        found = pair_start(log_activities, model, activity, settings, i, j, target)
        found === nothing && continue
        write_start!(model, activity, settings, found, i, j, origins, :unifac)
    end
    isempty(origins) && return m
    recombine_model!(model)
    return ClapeyronModel(
        model,
        m.constructor,
        m.components,
        merge(m.options, (; pair_origins = origins)),
    )
end

# Writes the start `found` of the pair (i, j) in the model, with the start of the parameters that the
# comparison held (the non-randomness of NRTL), and keeps where they come from.
function write_start!(model, activity, settings, found, i, j, origins, origin::Symbol)
    for (s, x) in zip(settings, found)
        set_pairs!(model, [s], 1:1, [x])
        origins[s.name] = origin
    end
    activity === nothing && return model
    p = activity_parameters(activity)
    others = filter(k -> haskey(p.start, k), p.others)
    for s in pair_settings(model, activity, others, i, j)
        iszero_pair(pair_value(model, s)) || continue
        set_pairs!(model, [s], 1:1, [p.start[s.alias]])
        origins[s.name] = :package
    end
    return model
end

iszero_pair(x) = !isfinite(x) || abs(x) < 1.0e-10

# The mixture with a start for the parameters that a fit does not change by itself (the non-randomness of
# NRTL) in the pairs that have none, also those that UNIFAC does not have (carbon dioxide). Clapeyron gives them
# zero, and then NRTL is gᴱ/RT = x₁x₂(τ₁₂ + τ₂₁): a fit of its four parameters only sees two sums. A zero that the user
# gave is not missing, and stays.
function with_others(m::ClapeyronModel)
    n = length(m.components)
    n > 1 && !is_multifluid(m.model) || return m
    activity = activity_of(m.model)
    p = activity === nothing ? nothing : activity_parameters(activity)
    p === nothing && return m
    others = filter(k -> haskey(p.start, k), p.others)
    isempty(others) && return m
    model = m.model
    origins = Dict{Symbol,Symbol}()
    for i = 1:n, j = (i+1):n, s in pair_settings(model, activity, others, i, j)
        missing_ = getpath(model, s.path).ismissingvalues[s.i, s.j]
        missing_ && iszero_pair(pair_value(model, s)) || continue
        model === m.model && (model = deepcopy(m.model))
        set_pairs!(model, [s], 1:1, [p.start[s.alias]])
        origins[s.name] = :package
    end
    isempty(origins) && return m
    recombine_model!(model)
    before = get(m.options, :pair_origins, Dict{Symbol,Symbol}())
    return ClapeyronModel(
        model,
        m.constructor,
        m.components,
        merge(m.options, (; pair_origins = merge(before, origins))),
    )
end

# The settings of the pair (i, j): one for each kind, in both orders for an activity model. Empty
# when the equation does not use the kind (the `k` of some mixing rules).
function pair_settings(model, activity, kinds, i::Int, j::Int)
    n = length(model)
    places = activity === nothing ? [(i, j)] : [(i, j), (j, i)]
    names =
        [ThermophysicalDB.pair_name(kind, a, b, n) for kind in kinds for (a, b) in places]
    try
        return [
            pair_setting(
                model,
                ThermophysicalDB.pair_name(kind, a, b, n),
                kind,
                a,
                b,
                names,
            ) for kind in kinds for (a, b) in places
        ]
    catch err
        err isa ArgumentError || rethrow()
        return PairParameter[]
    end
end

# The main group of each group of UNIFAC. The file of the interactions writes the groups of a main
# group together (`CH3~|~CH2~|~CH~|~C`).
const UNIFAC_MAIN = OncePerProcess{Dict{String,String}}() do
    main = Dict{String,String}()
    file =
        joinpath(CLAPEYRON_FILES, "database", "Activity", "UNIFAC", "UNIFAC_unlike.csv")
    for line in Iterators.drop(eachline(file), 3), cell in first(split(line, ','), 2)
        for group in split(cell, "~|~")
            main[String(group)] = String(cell)
        end
    end
    return main
end

# Whether UNIFAC has the interactions between all the groups of a mixture. Clapeyron takes the ones
# without a value as zero, which would be an ideal mixture and not a prediction.
function has_interactions(model)
    groups, A = model.groups.flattenedgroups, model.params.A
    main(g) = get(UNIFAC_MAIN(), g, g)
    return all(CartesianIndices(A.values)) do k
        a, b = Tuple(k)
        return !A.ismissingvalues[k] || main(groups[a]) == main(groups[b])
    end
end

# The logarithm of the activity coefficients of UNIFAC for a binary; `nothing` without them.
function unifac_target(names, groups)
    model = try
        Clapeyron.UNIFAC(
            [(name, g) for (name, g) in zip(names, groups)];
            puremodel = Clapeyron.BasicIdeal,
        )
    catch err
        err isa MissingException || rethrow()
        return nothing
    end
    has_interactions(model) || return nothing
    values = log_activities(model)
    return all(isfinite, values) ? values : nothing
end

# The logarithm of the activity coefficients of a binary at the states of the comparison, `NaN`
# where the model has no liquid.
function log_activities(model)
    out = Float64[]
    for T in UNIFAC_TEMPERATURES, x in UNIFAC_FRACTIONS
        γ = try
            Clapeyron.activity_coefficient(
                model,
                UNIFAC_PRESSURE,
                T,
                [x, 1 - x];
                phase = :liquid,
            )
        catch err
            err isa InterruptException && rethrow()
            (NaN, NaN)
        end
        append!(out, (g > 0 ? log(Float64(g)) : NaN for g in γ))
    end
    return out
end

# The parameters of the pair (i, j) whose activity coefficients, `calculated(binary)` in logarithm, are
# closest to `target`, by damped least squares in the binary from the values that the pair has; `nothing`
# when the model has too few liquids to compare.
function pair_start(
    calculated::F,
    model,
    activity,
    settings,
    i::Int,
    j::Int,
    target,
) where {F}
    binary = only(Clapeyron.split_model(activity === nothing ? model : activity, [[i, j]]))
    known = activity === nothing ? nothing : activity_parameters(activity)
    kinds = unique!([s.alias for s in settings])
    mine = pair_settings(binary, activity === nothing ? nothing : binary, kinds, 1, 2)
    if known === nothing
        value = pair_value(binary, only(mine))
        scale, x = [UNIFAC_K_SCALE], [isfinite(value) ? value : 0.0]
        lower, upper = [-UNIFAC_K], [UNIFAC_K]
    else
        specs = [activity_spec(binary, known, s.alias, pair_value(binary, s)) for s in mine]
        scale = [known.width[s.alias] / 20 for s in mine]
        x, lower, upper = first.(specs), getindex.(specs, 2), getindex.(specs, 3)
        for kind in known.others
            haskey(known.start, kind) && start_others!(binary, known, kind)
        end
    end
    function residuals(θ)
        for (s, v) in zip(mine, θ)
            set_pairs!(binary, [s], 1:1, [v])
        end
        recombine_model!(binary)
        return calculated(binary) .- target
    end
    kept = findall(isfinite, residuals(x))
    2 * length(kept) >= length(target) || return nothing
    return damped_fit(θ -> residuals(θ)[kept], x, scale, lower, upper)
end

# The parameters that the fit of a plan does not change but that need a value of their own (the
# non-randomness of NRTL), where they have none.
function start_others!(model, known, kind)
    for s in pair_settings(model, model, (kind,), 1, 2)
        iszero_pair(pair_value(model, s)) || continue
        set_pairs!(model, [s], 1:1, [known.start[kind]])
    end
    return model
end

# A small problem of least squares with the damped steps of the fits and differences for the
# derivatives: these models are cheap, and not all of them take dual numbers.
function damped_fit(residuals::F, x, scale, lower, upper) where {F}
    θ = clamp.(x, lower, upper)
    r = residuals(θ)
    μ = ThermophysicalDB.DAMPING_START
    J = Matrix{Float64}(undef, length(r), length(θ))
    for _ = 1:UNIFAC_ITERATIONS
        for k in eachindex(θ)
            h = 1.0e-4 * scale[k]
            shifted = copy(θ)
            shifted[k] += h
            J[:, k] .= (residuals(shifted) .- r) ./ 1.0e-4
        end
        all(isfinite, J) || break
        before = sum(abs2, r)
        accepted = false
        for _ = 1:ThermophysicalDB.DAMPING_TRIALS
            z = θ ./ scale
            step, _ = ThermophysicalDB.damped_step(J, r, z, z, 0.0, μ)
            trial = clamp.(θ .+ step .* scale, lower, upper)
            s = residuals(trial)
            if all(isfinite, s) && sum(abs2, s) < before
                θ, r, accepted = trial, s, true
                μ = max(μ / ThermophysicalDB.DAMPING_DOWN, ThermophysicalDB.DAMPING_MIN)
                break
            end
            μ *= ThermophysicalDB.DAMPING_UP
        end
        accepted && before - sum(abs2, r) > 1.0e-10 * before || break
    end
    return θ
end
