# The groups of a compound, for the starts that a fit takes from group contributions when a component
# has no parameters (see `groups` in `fit_plan`).

"""
    identify_groups(smiles, ::Val{method}) -> Vector{Pair{String,Int}}

The groups of the compound with this SMILES in the list of a group contribution method:
`:SAFTgammaMie`, `:gcPCPSAFT`, `:Joback` or `:UNIFAC`. The methods come with GCIdentifier.jl
(`using GCIdentifier`).
"""
function identify_groups end

# Whether GCIdentifier is loaded.
can_identify_groups() = !isempty(methods(identify_groups))

# The SMILES of a compound from the compound database attached to `source`; `nothing` when `source`
# has none, or when the text is not the exact name of one structure.
component_smiles(source, name) = nothing
component_smiles(view::DatabaseView, name) = component_smiles(view.database, name)

# A source whose components have keys (`component_keys` of the data), for the names that are of more
# than one compound.
struct KeyedSource{S}
    source::S
    keys::Dict{String,String}
end
keyed_source(source, components, ::Nothing) = source
keyed_source(source, components, keys) =
    KeyedSource(source, Dict{String,String}(zip(components, keys)))
component_smiles(keyed::KeyedSource, name) =
    component_smiles(keyed.source, get(keyed.keys, name, name))

# The compound database attached to `source`; `nothing` without one.
source_compounds(source) = nothing
source_compounds(db::Database) = compounds_of(db)
source_compounds(view::DatabaseView) = compounds_of(view.database)
source_compounds(keyed::KeyedSource) = source_compounds(keyed.source)
source_key(source, name) = name
source_key(keyed::KeyedSource, name) = get(keyed.keys, name, name)

# The molar mass (g/mol) of the compound of that name or key in the database: `NaN` when it is not
# there, or when the name is of compounds with different molar masses.
function exact_molar_mass(compounds::CompoundDB, name::AbstractString)
    records = lookup_local(compounds, name; limit = 100, approximate = false)
    named = findall(!in((:contains, :similar, :formula)), records.match)
    masses = filter(m -> isfinite(m) && m > 0, records.molar_mass[named])
    isempty(masses) && return NaN
    lo, hi = extrema(masses)
    return hi - lo <= 1.0e-4 * hi ? first(masses) : NaN
end

function component_smiles(db::Database, name)
    compounds = compounds_of(db)
    compounds === nothing && return nothing
    records = lookup_local(compounds, name; limit = 25, approximate = false)
    found = String[]
    for (id, match) in zip(records.id, records.match)
        match in (:contains, :similar, :formula) && continue
        isempty(compounds.smiles[id]) || push!(found, compounds.smiles[id])
    end
    unique!(found)
    return length(found) == 1 ? only(found) : nothing
end
