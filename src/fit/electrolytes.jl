# Electrolyte solutions: the ions of a salt, read from its InChI, and the model whose components are
# solvents and salts, as the data have them, over an equation of state whose components are solvents
# and ions. The extension of Clapeyron adds the equations.

# ---- the ions of a salt -----------------------------------------------------------------------

# One kind of ion of a salt: its InChI (without the prefix), its charge and how many the salt has.
struct SaltIon
    inchi::String
    charge::Int
    count::Int
end

# The parts of a layer of an InChI, one for each component of the formula: `2*1H;` is `1H`, `1H` and
# an empty part. `nothing` when they are not `n`.
function inchi_parts(layer::AbstractString, n::Int)
    parts = String[]
    for text in eachsplit(layer, ';')
        m = match(r"^(\d+)\*(.*)$", text)
        times = m === nothing ? 1 : parse(Int, something(m[1]))
        append!(parts, fill(m === nothing ? String(text) : String(something(m[2])), times))
    end
    return length(parts) == n ? parts : nothing
end

# The components of the formula layer: `2ClH.Ca` is `ClH`, `ClH` and `Ca`.
function inchi_formulas(layer::AbstractString)
    formulas = String[]
    for text in eachsplit(layer, '.')
        m = match(r"^(\d*)(.+)$", text)
        m === nothing && continue
        times = isempty(something(m[1])) ? 1 : parse(Int, something(m[1]))
        append!(formulas, fill(String(something(m[2])), times))
    end
    return formulas
end

# Acids whose salts with ammonia and the amines have no charge in the InChI, which writes ammonium
# chloride as `ClH.H3N`.
const MINERAL_ACIDS =
    ("ClH", "BrH", "HI", "FH", "HNO3", "H2O4S", "H3O4P", "ClHO4", "CH2O3", "C2H4O2")
# Ions whose standard InChI is not that of the acid without its proton.
const INCHI_ALIASES = Dict("HNO3/c2-1(3)4/h(H,2,3,4)/p-1" => "NO3/c2-1(3)4/q-1")

# The protons that each component loses (negative) or takes, from the `total` of the InChI: the
# components of one acid share them. `nothing` when more than one acid could lose them.
function proton_shares(formulas, charges, total::Int)
    n = length(formulas)
    shares = zeros(Int, n)
    neutral = findall(iszero, charges)
    if iszero(total)
        all(iszero, charges) || return shares
        acids = findall(in(MINERAL_ACIDS), formulas)
        bases = findall(f -> !(f in MINERAL_ACIDS) && occursin(r"N(?![a-z])", f), formulas)
        (isempty(acids) || isempty(bases) || length(acids) + length(bases) < n) &&
            return shares
        allequal(formulas[acids]) || return nothing
        rem(length(bases), length(acids)) == 0 || return nothing
        shares[bases] .= 1
        shares[acids] .= -div(length(bases), length(acids))
        return shares
    end
    if total > 0
        bases = filter(i -> occursin(r"N(?![a-z])", formulas[i]), neutral)
        (isempty(bases) || !allequal(formulas[bases]) || rem(total, length(bases)) != 0) &&
            return nothing
        shares[bases] .= div(total, length(bases))
        return shares
    end
    acids = filter(i -> occursin(r"H(?![a-z])", formulas[i]), neutral)
    # the bases of a salt of ammonia keep their protons, and water is an acid only by itself
    others = filter(i -> !(formulas[i] in ("H3N", "H2O")), acids)
    isempty(others) || (acids = others)
    (isempty(acids) || !allequal(formulas[acids])) && return nothing
    rem(total, length(acids)) == 0 || return nothing
    shares[acids] .= div(total, length(acids))
    return shares
end

"""
    salt_ions(inchi) -> Union{Nothing,Vector{SaltIon}}

The ions of the salt with this InChI, cations first, with their charges and their number in the
formula; `nothing` when the compound is not a salt, or when its InChI does not say which component has
the charge (a double salt of two acids) or has a neutral component (a hydrate).
"""
function salt_ions(inchi::AbstractString)
    layers = split(inchi_body(inchi), '/')
    formulas = inchi_formulas(first(layers))
    n = length(formulas)
    n > 1 || return nothing
    layer(c) =
        (k = findfirst(l -> startswith(l, c), layers[2:end])) === nothing ? nothing :
        layers[k+1][2:end]
    texts = map(('c', 'h', 'q')) do c
        text = layer(c)
        text === nothing ? fill("", n) : inchi_parts(text, n)
    end
    any(isnothing, texts) && return nothing
    connections, hydrogens, charge_texts = something.(texts)
    charges = [isempty(q) ? 0 : tryparse(Int, q) for q in charge_texts]
    any(isnothing, charges) && return nothing
    charges = Int.(charges)
    protons = tryparse(Int, something(layer('p'), "0"))
    protons === nothing && return nothing
    shares = proton_shares(formulas, charges, protons)
    shares === nothing && return nothing
    counts = Dict{Tuple{String,Int},Int}()
    for i = 1:n
        charge = charges[i] + shares[i]
        charge == 0 && return nothing
        text = formulas[i]
        isempty(connections[i]) || (text *= "/c" * connections[i])
        isempty(hydrogens[i]) || (text *= "/h" * hydrogens[i])
        signed(x) = x > 0 ? "+$x" : string(x)
        iszero(charges[i]) || (text *= "/q" * signed(charges[i]))
        iszero(shares[i]) || (text *= "/p" * signed(shares[i]))
        key = (get(INCHI_ALIASES, text, text), charge)
        counts[key] = get(counts, key, 0) + 1
    end
    ions = [SaltIon(inchi, charge, count) for ((inchi, charge), count) in counts]
    sort!(ions; by = i -> (-i.charge, i.inchi))
    sum(i -> i.charge * i.count, ions) == 0 || return nothing
    return ions
end

# ---- the ions and the salts in the compound database ------------------------------------------

# The rows of the compound database with this InChI.
rows_of_inchi(compounds::CompoundDB, inchi::AbstractString) =
    get(exact_index(compounds).inchi, inchi_body(inchi), Int32[])

inchi_charge(inchi::AbstractString) = sum(eachsplit(inchi_body(inchi), '/')) do layer
    startswith(layer, r"[qp]") ? something(tryparse(Int, SubString(layer, 2)), 0) : 0
end

# `calcium(2+)`, the name of the ion of an element in the compound database, as `calcium`.
ion_key(name::AbstractString) = normalize_name(replace(name, r"\s*\(\d*[+-]\)$" => ""))

# The ion that `name` is, as its InChI and its charge: the row of that name whose InChI has a charge. The
# name of an element (`calcium`) is that of its ion, when it has only one.
function find_ion(compounds::CompoundDB, name::AbstractString)
    found = Tuple{String,Int}[]
    function add!(text)
        records = lookup_local(compounds, text; limit = 100, approximate = false)
        for (id, how) in zip(records.id, records.match)
            how in (:contains, :similar, :formula) && continue
            body = inchi_body(compounds.inchi[id])
            (isempty(body) || occursin('.', first(eachsplit(body, '/')))) && continue
            charge = inchi_charge(body)
            iszero(charge) || push!(found, (body, charge))
        end
    end
    add!(name)
    isempty(found) && foreach(q -> add!("$name($q)"), ("1+", "2+", "3+", "4+"))
    unique!(found)
    length(found) == 1 && return only(found)
    throw(
        ArgumentError(
            isempty(found) ? "no ion is called $(repr(name)) in the compound database" :
            "$(repr(name)) is the name of $(length(found)) ions ($(join(first.(found), ", ")))",
        ),
    )
end

# The name by which an equation of state knows the ion: one of `known` (names with their charges, since
# copper has two ions) that is a name of the ion in the compound database, or the first name there.
function ion_name(compounds::CompoundDB, ion::SaltIon, known)
    names = String[]
    for id in rows_of_inchi(compounds, ion.inchi)
        append!(names, compounds.names[id])
    end
    mine = Set(ion_key(n) for n in names)
    for (name, charge) in known
        charge == ion.charge && ion_key(name) in mine && return String(name)
    end
    isempty(names) || return first(names)
    throw(ArgumentError("the ion $(ion.inchi) is not in the compound database"))
end

"""
    ElectrolyteSystem

The solvents, the salts and the ions of a solution: `solvents` and `salts` by name, with their InChIKeys
in `keys` (solvents first), the `ions` by the names of the equation of state with their `inchis` and `charges`,
and `stoichiometry`, the number of each ion (row) in the formula of each salt (column).
"""
struct ElectrolyteSystem
    solvents::Vector{String}
    salts::Vector{String}
    keys::Vector{String}
    ions::Vector{String}
    inchis::Vector{String}
    charges::Vector{Int}
    stoichiometry::Matrix{Int}
end

function build_system(compounds, solvents, solvent_keys, salts, salt_keys, found, known)
    kinds = unique((i.inchi, i.charge) for ions in found for i in ions)
    # cations first, in the order of the salts
    sort!(kinds; by = k -> last(k) < 0)
    names = [ion_name(compounds, SaltIon(first(k), last(k), 1), known) for k in kinds]
    allunique(names) ||
        throw(ArgumentError("two ions have the same name: $(join(names, ", "))"))
    stoichiometry = zeros(Int, length(kinds), length(salts))
    for (j, ions) in enumerate(found), i in ions
        stoichiometry[findfirst(==((i.inchi, i.charge)), kinds)::Int, j] = i.count
    end
    return ElectrolyteSystem(
        solvents,
        salts,
        [solvent_keys; salt_keys],
        names,
        first.(kinds),
        last.(kinds),
        stoichiometry,
    )
end

# The InChIKey and the InChI of a component given by name. A name that isotopes share is that of the
# compound without them.
function component_record(compounds::CompoundDB, name::AbstractString)
    records = lookup_local(compounds, name; limit = 100, approximate = false)
    ids = [
        id for (id, how) in zip(records.id, records.match) if
        !(how in (:contains, :similar, :formula)) &&
            !isempty(compounds.inchikey[id]) &&
            !occursin("/i", compounds.inchi[id])
    ]
    if !allequal(compounds.inchikey[ids])
        filter!(
            id -> normalize_name(primary_name(compounds, id)) == normalize_name(name),
            ids,
        )
    end
    key =
        !isempty(ids) && allequal(compounds.inchikey[ids]) ?
        compounds.inchikey[first(ids)] :
        component_inchikey(name; database = compounds, online = false)
    rows = get(exact_index(compounds).inchikey, key, Int32[])
    return key, isempty(rows) ? "" : compounds.inchi[first(rows)]
end

"""
    electrolyte_system(compounds, components; known = ()) -> ElectrolyteSystem
    electrolyte_system(compounds, solvents, ions; known = (), measured = nothing) -> ElectrolyteSystem

The system of the solvents and the salts in `components` (the compounds with ions are the salts), or
of every salt of one cation and one anion of `ions` in the compound database, of those in `measured`
(a set of InChIKeys) when it is given. `known` are the ions that the equation has, as `name => charge`.
"""
function electrolyte_system(compounds::CompoundDB, components; known = ())
    solvents, solvent_keys = String[], String[]
    salts, salt_keys, found = String[], String[], Vector{SaltIon}[]
    for name in components
        key, inchi = component_record(compounds, name)
        ions = salt_ions(inchi)
        if ions === nothing
            body = inchi_body(inchi)
            (occursin('.', first(eachsplit(body, '/'))) || !iszero(inchi_charge(body))) &&
                throw(
                    ArgumentError(
                        "the ions of $(repr(name)) cannot be read from its InChI ($(inchi)), as for a hydrate: give the solvents and the ions apart, `[\"water\"], [\"sodium\", \"chloride\"]`",
                    ),
                )
            push!(solvents, name)
            push!(solvent_keys, key)
        else
            push!(salts, name)
            push!(salt_keys, key)
            push!(found, ions)
        end
    end
    check_system(solvents, salts)
    return build_system(compounds, solvents, solvent_keys, salts, salt_keys, found, known)
end

function electrolyte_system(
    compounds::CompoundDB,
    solvents,
    ions;
    known = (),
    measured = nothing,
)
    wanted = Dict(find_ion(compounds, name) => String(name) for name in ions)
    length(wanted) == length(ions) || throw(ArgumentError("an ion is given twice"))
    solvent_keys = [first(component_record(compounds, name)) for name in solvents]
    salts, salt_keys, found = String[], String[], Vector{SaltIon}[]
    for id in eachindex(compounds.inchi)
        inchi = compounds.inchi[id]
        occursin('.', inchi) || continue
        key = compounds.inchikey[id]
        (measured === nothing || key in measured) && !(key in salt_keys) || continue
        mine = salt_ions(inchi)
        (mine !== nothing && length(mine) == 2) || continue
        all(i -> haskey(wanted, (i.inchi, i.charge)), mine) || continue
        # a dimer (Na2Cl2), and the same salt with another InChIKey
        (gcd(mine[1].count, mine[2].count) == 1 && !any(==(mine), found)) || continue
        push!(salts, primary_name(compounds, id))
        push!(salt_keys, key)
        push!(found, mine)
    end
    check_system(solvents, salts)
    system = build_system(
        compounds,
        collect(String, solvents),
        solvent_keys,
        salts,
        salt_keys,
        found,
        [[name => last(ion) for (ion, name) in wanted]; collect(known)],
    )
    missing_ions = setdiff(ions, system.ions)
    isempty(missing_ions) || throw(
        ArgumentError(
            "no salt of $(join(missing_ions, ", ")) with the other ions " * (
                measured === nothing ? "is in the compound database" :
                "has data in the source"
            ),
        ),
    )
    return system
end

function check_system(solvents, salts)
    isempty(solvents) && throw(ArgumentError("an electrolyte solution needs a solvent"))
    isempty(salts) && throw(
        ArgumentError(
            "none of the components is a salt whose ions are known: $(join(solvents, ", "))",
        ),
    )
    return nothing
end

# ---- the model ---------------------------------------------------------------------------------

"""
    ElectrolyteModel(eos, components; database = nothing, molar_mass = :pubchem, kwargs...)
    ElectrolyteModel(eos, solvents, ions; database = nothing, molar_mass = :pubchem, kwargs...)

A model of a solution of salts with an electrolyte equation of state of Clapeyron (`ePCSAFT`,
`eSAFTVRMie`, `SAFTVREMie`, `ESElectrolyte`). It is written with the names of the salts,
`["water", "sodium chloride"]`, or as in Clapeyron, with the solvents and the ions,
`["water"], ["sodium", "chloride"]`: the salts are then those of one cation and one anion of the
list. The compound database ([`compound_database`](@ref), or `database`) gives the ions of each salt.

The components of the model are the solvents and the salts, as the data have them: the conditions
`:z1, :z2, ...` are the mole fractions of the solvents and of the formulas of the salts. It gives, for
the liquid:

| property | notes |
| :-- | :-- |
| `"Mass density"`, `"Specific volume"` | |
| `"Mean ionic activity coefficient"` | of each salt, on the scale of molality |
| `"Osmotic coefficient"`, `"(Relative) activity"` of the solvent | one solvent |
| `"Bubble pressure"` | the vapor pressure of the solution; the ions stay in the liquid |
| `"Speed of sound"`, `"Molar heat capacity at constant pressure"`, `"Specific heat capacity at constant pressure"` | they need an ideal gas term, see below |
| `"Solubility of a crystal (mole fraction)"` | of each salt, with `solid`, in water or a solvent with water |
| `"Saturation ratio of a crystal"` | of each salt, with `solid`: `(IAP / Ks)^(1/ν)` of the solution, 1 when it is saturated |

`molar_mass = :pubchem` takes the molar masses of the solvents and of the ions from the compound
database, and `:clapeyron` keeps those of the files of Clapeyron. `kwargs` go to the constructor of
Clapeyron (`neutralmodel_userlocations`, `ionmodel`, `RSPmodel`, ...).

The ideal gas term is `ReidIdeal`, with the coefficients of Clapeyron for the solvents. The heat capacity of an ion is
that of an atom (5R/2) or of a rigid molecule (4R), without its vibrations. `idealmodel` and `ideal_userlocations` give
another. When Clapeyron has no coefficients of a solvent the term is `BasicIdeal`, and the model does not give the heat
capacities and the speed of sound.

`solid = SolidKs` adds the crystals of the salts. Clapeyron has the values of few of them; `solid_userlocations = (; Gform,
Hform, Tref)` gives others, in the order of the salts, and a fit starts the rest from the data. `hydrates = ("calcium
chloride" => 6,)` is the water of the formula of a crystal, for one solvent.

The parameters that a fit changes ([`parameter_catalogue`](@ref)) are those of the pairs of a solvent
and an ion and of a cation and an anion, `k_water_sodium` and `k_sodium_chloride` (`epsilon_...` where
the equation has no `k`), and the diameter of each ion, `sigma_sodium` (in angstrom). With several solvents there are
their pairs (`k_water_ethanol`), and with `solid` the `Gform_sodium_chloride` and `Hform_sodium_chloride` of each crystal.
[`fit_model`](@ref) fits them in stages.

```julia
m = ElectrolyteModel(ePCSAFT, ["water", "sodium chloride"])
x = 0.0177    # 1 mol/kg
evaluate(m, "Mass density", 1.0e5, 298.15, 1 - x, x; phase = "Liquid")
```
"""
struct ElectrolyteModel{M,C,O<:NamedTuple,K} <: AbstractModel
    model::M
    constructor::C
    system::ElectrolyteSystem
    options::O
    crystals::K
end
ElectrolyteModel(model, constructor, system::ElectrolyteSystem, options::NamedTuple) =
    ElectrolyteModel(model, constructor, system, options, nothing)

"""
    SaltCrystals

The crystals of the salts of an [`ElectrolyteModel`](@ref), in their order: the Gibbs energy `Gform` and the enthalpy
`Hform` of each one against its ions at infinite dilution in water (J/mol) at the temperature `Tref` (K), as in the
`SolidKs` of Clapeyron, and the `water` molecules of its formula. A salt without values has `NaN`.
"""
struct SaltCrystals{T<:Real}
    Gform::Vector{T}
    Hform::Vector{T}
    Tref::Vector{Float64}
    water::Vector{Int}
end
has_crystal(c::SaltCrystals, k::Int) = isfinite(c.Gform[k]) && isfinite(c.Hform[k])

model_components(m::ElectrolyteModel) = [m.system.solvents; m.system.salts]
component_keys_of(m::ElectrolyteModel) = m.system.keys

# A molality is per kilogram of solvent, and the points without salt (or without solvent, a melt) say
# nothing of the parameters of the ions.
composition_options(m::ElectrolyteModel) =
    (; solvent = m.system.keys[1:length(m.system.solvents)])
function takes_composition(m::ElectrolyteModel, x)
    n = length(m.system.solvents)
    return any(>(0), @view x[1:n]) && any(>(0), @view x[(n+1):end])
end

saturated_salts(m::ElectrolyteModel) =
    m.crystals === nothing ? (1:0) : (length(m.system.solvents)+1):length(m.system.keys)

# the solubility of a salt in steam is not of a solution of ions
takes_solubility(::ElectrolyteModel, phase) = startswith(phase, "Liquid")

# The properties of the data that the model calculates.
const SOLUTION_PROPERTIES = (
    "Mass density",
    "Specific volume",
    "Mean ionic activity coefficient",
    "Osmotic coefficient",
    "(Relative) activity",
    "Vapor or sublimation pressure",
    "Boiling temperature at pressure P",
    "Speed of sound",
    "Molar heat capacity at constant pressure",
    "Specific heat capacity at constant pressure",
)
function solution_properties(m::ElectrolyteModel)
    names = collect(String, SOLUTION_PROPERTIES)
    append!(names, filter(name -> supports_relative(m, name), keys(RELATIVE_PROPERTIES)))
    m.crystals === nothing || append!(names, SOLUBILITY_SCALES)
    # the vapour of several solvents
    length(m.system.solvents) > 1 && push!(names, MOLE_FRACTION)
    return unique!(names)
end

# The points of the solutions of the salts: those with a salt, a solvent and nothing else.
plan_points(source, m::ElectrolyteModel, components) =
    solution_points(source, m.system, solution_properties(m))
function solution_points(
    source,
    s::ElectrolyteSystem,
    property = collect(String, SOLUTION_PROPERTIES),
)
    n = length(s.solvents)
    found = points(source; component = s.keys[(n+1):end], match = :any, property)
    solvents = Set(s.keys[1:n])
    known = Set(s.keys)
    # without the crystals, the mole fractions are those of the vapour
    vapour_only = MOLE_FRACTION in property && !(MASS_FRACTION in property)
    parts = map(found.parts) do part
        ds = part.dataset
        kept = solution_experiments(ds, solvents, known)
        m = ds.measurements
        measured(r) =
            !vapour_only ||
            ds.properties.label[m.property[r]] != MOLE_FRACTION ||
            is_gas_phase(pool_string(ds.phases, m.phase[r]))
        return DataView(ds, filter(r -> kept[m.experiment[r]] && measured(r), part.rows))
    end
    return DatabaseView(found.database, found.index, parts, found.repeats)
end

function solution_experiments(ds::Dataset, solvents, known)
    ex = ds.experiments
    return map(eachindex(ex.ncomp)) do e
        mine = (ds.compounds.key[ex.components[j][e]] for j = 1:Int(ex.ncomp[e]))
        any(in(solvents), mine) && all(in(known), mine)
    end
end

# The keys of the salts that have points in `view` (see `solution_points`).
function measured_salts(view::DatabaseView, s::ElectrolyteSystem)
    salts = s.keys[(length(s.solvents)+1):end]
    found = Set{String}()
    for part in view.parts
        ds = part.dataset
        ex = ds.experiments
        for e in unique(ds.measurements.experiment[r] for r in part.rows),
            j = 1:Int(ex.ncomp[e])

            key = ds.compounds.key[ex.components[j][e]]
            key in salts && push!(found, key)
        end
    end
    return found
end

# The system with only the salts of `kept`, and the ions of those.
function with_salts(s::ElectrolyteSystem, kept)
    n = length(s.solvents)
    columns = findall(in(kept), s.keys[(n+1):end])
    stoichiometry = s.stoichiometry[:, columns]
    rows = findall(r -> any(!iszero, r), eachrow(stoichiometry))
    return ElectrolyteSystem(
        s.solvents,
        s.salts[columns],
        s.keys[[1:n; n .+ columns]],
        s.ions[rows],
        s.inchis[rows],
        s.charges[rows],
        stoichiometry[rows, :],
    )
end

function Base.show(io::IO, m::ElectrolyteModel)
    print(io, "ElectrolyteModel(", nameof(typeof(m.model)), ", ", model_components(m), ")")
end

"""
    IonParameter

One parameter of an [`ElectrolyteModel`](@ref) that a fit changes: its `name`, its `kind` (`:k`,
`:epsilon`, `:sigma`, `:Gform` or `:Hform`), and the positions `i` and `j` of the solvent or the ions in the equation
(equal for a parameter of one ion), or the position of the salt of a crystal.
"""
struct IonParameter
    name::Symbol
    kind::Symbol
    i::Int
    j::Int
end

# The function of the parameters that builds the model of a fit: `parameters` set on a copy of
# `template`.
struct ElectrolyteRecipe{T<:ElectrolyteModel}
    template::T
    parameters::Vector{IonParameter}
end

Base.show(io::IO, r::ElectrolyteRecipe) =
    print(io, "ElectrolyteRecipe(", r.template, ", ", [p.name for p in r.parameters], ")")

# ---- what can be told apart ----------------------------------------------------------------------

"""
    separable_ions(stoichiometry, charges) -> Vector{Int}

The ions whose interaction with the solvent can be fitted to data of the salts, `stoichiometry` with a
row for each ion. The properties of a solution add up the contributions of its ions, so the data of salts
that share ions fix every contribution but one: in each group of salts joined by their ions, the anion
of most salts keeps its value and is not in the result. An ion of a group of one salt is not either,
since one salt cannot tell the cation from the anion.
"""
function separable_ions(stoichiometry::AbstractMatrix{<:Integer}, charges)
    n = size(stoichiometry, 1)
    group = collect(1:n)
    for salt in eachcol(stoichiometry)
        joined = Set(group[findall(!iszero, salt)])
        replace!(g -> g in joined ? minimum(joined) : g, group)
    end
    out = Int[]
    for g in unique(group)
        ions = findall(==(g), group)
        salts = count(s -> any(!iszero, s[ions]), eachcol(stoichiometry))
        salts > 1 || continue
        uses(i) = count(!iszero, stoichiometry[i, :])
        reference = argmax(i -> (charges[i] < 0, uses(i), -i), ions)
        append!(out, filter(!=(reference), ions))
    end
    return sort!(out)
end
