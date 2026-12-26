# ---- multifluid models from a description (MultifluidSpec) -----------------------------------
# The model is built by the public constructor of Clapeyron, `MultiFluid`, from the files of the
# base model and from files written from the description in a temporary folder: one JSON per pure
# fluid of the description (a file found later in the list replaces one of the base), and one
# table of the reducing functions of the pairs that the description sets or that no file has. The
# format of those files is in this one place.

# The files of the base models in the database of Clapeyron (0.6).
const MULTIFLUID_FILES = Dict(
    :EOS_CG => (
        pures = "@DB/Empiric/EOS_CG/pures",
        mixing = "@DB/Empiric/EOS_CG/mixing/EOS_CG_mixing_unlike.csv",
        departure = "@DB/Empiric/EOS_CG/departure/EOS_CG_departure_unlike.csv",
    ),
    :GERG2008 => (
        pures = "@DB/Empiric/GERG2008/pures",
        mixing = "@DB/Empiric/GERG2008/mixing/GERG2008_mixing_unlike.csv",
        departure = "@DB/Empiric/GERG2008/departure/GERG2008_departure_unlike.csv",
    ),
    :EOS_LNG => (
        pures = "@DB/Empiric/GERG2008/pures",
        mixing = "@DB/Empiric/EOS_LNG/mixing/EOS_LNG_mixing_unlike.csv",
        departure = "@DB/Empiric/EOS_LNG/departure/EOS_LNG_departure_unlike.csv",
    ),
)

base_files(spec::MultifluidSpec, kind::Symbol) =
    spec.base === :none ? String[] : [getproperty(MULTIFLUID_FILES[spec.base], kind)]

# The reducing functions of the base model for the components of the description, and the pairs
# that it has: a mixing model read from the files of the base only.
function base_mixing(spec::MultifluidSpec)
    files = base_files(spec, :mixing)
    isempty(files) && return nothing
    return Clapeyron.AsymmetricMixing(
        spec.components;
        userlocations = ["@REMOVEDEFAULTS", files...],
    )
end

function base_departure(spec::MultifluidSpec)
    files = base_files(spec, :departure)
    isempty(files) && return nothing
    return Clapeyron.EmpiricDeparture(
        spec.components;
        userlocations = ["@REMOVEDEFAULTS", files...],
    )
end

has_base_pair(mixing, i, j) =
    mixing !== nothing &&
    !mixing.params.beta_T.ismissingvalues[i, j] &&
    !mixing.params.gamma_T.ismissingvalues[i, j]

function has_departure(departure, i, j)
    departure === nothing && return false
    S = departure.params.parameters.values
    return !iszero(S[i, j]) || !iszero(S[j, i])
end

# The pair of the description for the components `a` and `b`, in that order (`beta` inverted when
# the description gives the other order), or `nothing`.
function spec_pair(spec::MultifluidSpec, a::String, b::String)
    for p in spec.pairs
        p.a == a && p.b == b && return p
        if p.a == b && p.b == a
            return MultifluidPair(
                a,
                b;
                beta_T = inv(p.beta_T),
                gamma_T = p.gamma_T,
                beta_v = inv(p.beta_v),
                gamma_v = p.gamma_v,
                departure = p.departure,
                origin = p.origin,
                note = p.note,
            )
        end
    end
    return nothing
end

function ThermophysicalDB.multifluid_pairs(spec::MultifluidSpec)
    mixing = base_mixing(spec)
    departure = base_departure(spec)
    names = spec.components
    rows = NamedTuple[]
    for i in eachindex(names), j = (i+1):length(names)
        a, b = names[i], names[j]
        given = spec_pair(spec, a, b)
        dep = has_departure(departure, i, j)
        row = if given !== nothing
            (;
                a,
                b,
                given.beta_T,
                given.gamma_T,
                given.beta_v,
                given.gamma_v,
                departure = dep || given.departure !== nothing,
                given.origin,
                given.note,
            )
        elseif has_base_pair(mixing, i, j)
            P = mixing.params
            (;
                a,
                b,
                beta_T = P.beta_T.values[i, j],
                gamma_T = P.gamma_T.values[i, j],
                beta_v = P.beta_v.values[i, j],
                gamma_v = P.gamma_v.values[i, j],
                departure = dep,
                origin = :published,
                note = "$(spec.base) of Clapeyron",
            )
        else
            (;
                a,
                b,
                beta_T = 1.0,
                gamma_T = 1.0,
                beta_v = 1.0,
                gamma_v = 1.0,
                departure = dep,
                origin = :default,
                note = "no data: beta = gamma = 1",
            )
        end
        push!(rows, row)
    end
    return rows
end

# The table of the reducing functions of the pairs that the description sets or that the base does
# not have, in the format of the database of Clapeyron (an `unlike` table of
# `AsymmetricMixing`, `beta` in the order of the row). Each pair is written in both orders, with
# the inverse `beta` in the other: Clapeyron fills the other order of a pair only when it is
# missing, so a pair that replaces one of the base, written in one order, would leave the base
# value in the other, the one that its reducing functions read.
function write_mixing_table(path::AbstractString, rows)
    open(path, "w") do io
        println(io, "Clapeyron Database File")
        println(io, "Pairs set by ThermophysicalDB [csvtype = unlike]")
        println(io, "species1,cas1,species2,cas2,beta_v,gamma_v,beta_T,gamma_T,source")
        for r in rows
            for (a, b, βv, βT) in
                ((r.a, r.b, r.beta_v, r.beta_T), (r.b, r.a, inv(r.beta_v), inv(r.beta_T)))
                # the names between quotes: that of 2,3,3,3-tetrafluoroprop-1-ene has commas
                fields = (
                    "\"$a\"",
                    "",
                    "\"$b\"",
                    "",
                    repr(βv),
                    repr(r.gamma_v),
                    repr(βT),
                    repr(r.gamma_T),
                )
                println(io, join(fields, ','), ',', r.origin)
            end
        end
    end
    return path
end

# The departure functions that the description sets, in the format of the files of Clapeyron (one
# JSON list of terms of CoolProp per pair). The table is always written, empty when the description
# sets none, so that a model without a base (`base = :none`) has a departure model to read.
# Clapeyron keeps a departure function in the order of its file (it is not mirrored), and one in
# each order would count twice, so a pair that replaces one of the base model is written in the
# order of the base.
function write_departure_table(path::AbstractString, rows = ())
    open(path, "w") do io
        println(io, "Clapeyron Database File")
        println(io, "Departure functions set by ThermophysicalDB [sep = ;, csvtype = pair]")
        println(io, "species1;species2;F;parameters")
        for r in rows
            println(io, r.a, ';', r.b, ';', repr(r.F), ';', r.json)
        end
    end
    return path
end

function departure_rows(spec::MultifluidSpec)
    base = base_departure(spec)
    names = spec.components
    rows = NamedTuple{(:a, :b, :F, :json),Tuple{String,String,Float64,String}}[]
    for p in spec.pairs
        p.departure === nothing && continue
        i, j = findfirst(==(p.a), names), findfirst(==(p.b), names)
        stored_reversed = base !== nothing && !iszero(base.params.parameters.values[j, i])
        a, b = stored_reversed ? (p.b, p.a) : (p.a, p.b)
        push!(
            rows,
            (;
                a,
                b,
                F = p.departure.F,
                json = ThermophysicalDB.departure_json(p.departure),
            ),
        )
    end
    return rows
end

# The folder of the JSON files of the pure fluids of the description.
function write_pures(spec::MultifluidSpec, dir::AbstractString = mktempdir())
    pures = joinpath(dir, "pures")
    mkpath(pures)
    for p in spec.pures
        write(joinpath(pures, p.name * ".json"), p.json)
    end
    return pures
end

function ThermophysicalDB.ClapeyronModel(
    spec::MultifluidSpec;
    molar_mass = :pubchem,
    database = nothing,
    verbose::Bool = false,
)
    for name in spec.components
        occursin(r"[;\"\n]", name) && throw(
            ArgumentError(
                "a component of a multifluid model has no semicolon, quote or line break in its name, got $(repr(name))",
            ),
        )
    end
    dir = mktempdir()
    pures = write_pures(spec, dir)
    written = filter(
        r -> r.origin !== :published || spec_pair(spec, r.a, r.b) !== nothing,
        ThermophysicalDB.multifluid_pairs(spec),
    )
    table = write_mixing_table(joinpath(dir, "mixing.csv"), written)
    model = Clapeyron.MultiFluid(
        spec.components;
        mixing = Clapeyron.AsymmetricMixing,
        departure = Clapeyron.EmpiricDeparture,
        pure_userlocations = ["@REMOVEDEFAULTS", base_files(spec, :pures)..., pures],
        mixing_userlocations = ["@REMOVEDEFAULTS", base_files(spec, :mixing)..., table],
        departure_userlocations = [
            "@REMOVEDEFAULTS",
            base_files(spec, :departure)...,
            write_departure_table(joinpath(dir, "departure.csv"), departure_rows(spec)),
        ],
        coolprop_userlocations = false,
        verbose,
    )
    names = copy(spec.components)
    set_molar_mass!(model, names, molar_mass, database)
    return wrap(model, spec, names, (;))
end

function ThermophysicalDB.with_fitted_pairs(
    spec::MultifluidSpec,
    result::FitResult;
    note::Union{Nothing,AbstractString} = nothing,
)
    recipe = result.problem.build
    recipe isa ClapeyronRecipe && !isempty(recipe.pairs) || throw(
        ArgumentError("the result is not a fit of the pair parameters of a ClapeyronModel"),
    )
    # the fitted model may be a part of the description (a binary of a model of five fluids)
    fitted_names = recipe.template.components
    missing_names = setdiff(fitted_names, spec.components)
    isempty(missing_names) || throw(
        ArgumentError(
            "the fitted model has components that the description does not have: $(join(missing_names, ", ")) (the description has $(join(spec.components, ", ")))",
        ),
    )
    any(p -> p.alias === :F, recipe.pairs) && throw(
        ArgumentError(
            "the description keeps the reducing functions of the pairs; the factor F of a departure function is not kept yet",
        ),
    )
    mixing = result.model.model.mixing.params
    fitted = ThermophysicalDB.free_names(result.problem.space)
    data = result.problem.data
    text =
        note === nothing ?
        "fitted $(join(fitted, ", ")) to $(ThermophysicalDB.npoints(data, :train)) training points of $(length(data.references)) references" :
        String(note)
    touched = unique([minmax(p.i, p.j) for p in recipe.pairs if p.name in fitted])
    pairs = copy(spec.pairs)
    for (i, j) in touched
        a, b = fitted_names[i], fitted_names[j]
        # the departure function that the description gives for the pair stays
        previous = spec_pair(spec, a, b)
        filter!(p -> !(minmax(p.a, p.b) == minmax(a, b)), pairs)
        push!(
            pairs,
            MultifluidPair(
                a,
                b;
                beta_T = mixing.beta_T.values[i, j],
                gamma_T = mixing.gamma_T.values[i, j],
                beta_v = mixing.beta_v.values[i, j],
                gamma_v = mixing.gamma_v.values[i, j],
                departure = previous === nothing ? nothing : previous.departure,
                origin = :fitted,
                note = text,
            ),
        )
    end
    return MultifluidSpec(spec.components; base = spec.base, pures = spec.pures, pairs)
end

# The reducing temperature and volume of each pure fluid of the model of a description.
function pure_reducing_values(spec::MultifluidSpec)
    params = ClapeyronModel(spec; molar_mass = :clapeyron).model.params
    return params.Tr.values, params.Vr.values
end

function ThermophysicalDB.with_estimated_pairs(spec::MultifluidSpec; rule::Symbol = :linear)
    rule === :linear ||
        throw(ArgumentError("the rule of the estimate is :linear, got $(repr(rule))"))
    rows = ThermophysicalDB.multifluid_pairs(spec)
    any(r -> r.origin === :default, rows) || return spec
    Tc, vc = pure_reducing_values(spec)
    position = Dict(name => k for (k, name) in enumerate(spec.components))
    pairs = copy(spec.pairs)
    for r in rows
        r.origin === :default || continue
        i, j = position[r.a], position[r.b]
        filter!(p -> minmax(p.a, p.b) != minmax(r.a, r.b), pairs)
        push!(
            pairs,
            MultifluidPair(
                r.a,
                r.b;
                gamma_T = (Tc[i] + Tc[j]) / (2 * sqrt(Tc[i] * Tc[j])),
                gamma_v = 4 * (vc[i] + vc[j]) / (cbrt(vc[i]) + cbrt(vc[j]))^3,
                origin = :estimated,
                note = "no data: reducing temperature and volume linear in the composition",
            ),
        )
    end
    return MultifluidSpec(spec.components; base = spec.base, pures = spec.pures, pairs)
end
