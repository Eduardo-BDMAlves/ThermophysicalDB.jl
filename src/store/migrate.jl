# Reading a database of the user or of the literature written by an earlier version of the
# schema. The cache of the ThermoML archive is never migrated: it is rebuilt from the archive.
#
# Version 8 -> 9: the state variables that take the place of the pressure (densities, volumes,
# the molar entropy of single-phase points, see `StateTable`) move from the conditions to the
# table of states. The columns of version 8 are read as they are, the table of states and its
# pool start empty, and the conditions that are states are moved. The uncertainty terms gain
# the columns of the full uncertainty model of ThermoML: every term of version 8 is symmetric,
# without a stated distribution, assessment, evaluator, text or count of repetitions. The
# conditions gain the details of their phase (`detail`, `bio`), which version 8 does not keep;
# the compounds gain the identifiers of ThermoML (the CAS number of a compound keyed by it is
# read from its key) and the table of the kinds of compounds starts empty, as do the tables of
# the equations.
#
# Version 9 -> 10: version 9 was the schema of the development of the above, whose files may lack
# any of the columns that version 8 lacks; each column that such a file does not have is read as
# for version 8, and those it has are read as they are.
#
# Version 10 -> 11: the references gain the version of the ThermoML file they were read from
# (0.0, not known, for the rows of version 10), and the purity steps keep the significant digits
# of each amount instead of those of the stated purity alone: the digits of version 10 go to the
# stated purity and the other amounts have none.

"Schema versions of a database of the user that are read and brought to `SCHEMA_VERSION`."
const MIGRATABLE_VERSIONS = (8, 9, 10)

# Keys that version 8 does not have, with their empty columns.
const V8_MISSING = (
    "pool/state_units" => String[],
    "states/row" => Int32[],
    "states/quantity" => UInt8[],
    "states/value" => Float64[],
    "states/unit" => Int32[],
    "states/digits" => UInt8[],
    "compound_kinds/compound" => Int32[],
    "compound_kinds/field" => UInt8[],
    "compound_kinds/value" => Float64[],
    "compound_kinds/text" => Int32[],
    "compound_kinds/component" => Int32[],
    "equations/experiment" => Int32[],
    "equations/name" => Int32[],
    "equations/standard" => Bool[],
    "equations/url" => Int32[],
    "equation_terms/equation" => Int32[],
    "equation_terms/role" => UInt8[],
    "equation_terms/number" => Int32[],
    "equation_terms/symbol" => Int32[],
    "equation_terms/target" => Int32[],
    "equation_terms/component" => Int32[],
    "equation_terms/indices" => Int32[],
    "equation_terms/unit" => Int32[],
    "equation_terms/value" => Float64[],
    "equation_terms/digits" => UInt8[],
    "equation_terms/low" => Float64[],
    "equation_terms/high" => Float64[],
    "equation_covariances/equation" => Int32[],
    "equation_covariances/first" => Int32[],
    "equation_covariances/second" => Int32[],
    "equation_covariances/value" => Float64[],
    "equation_covariances/level" => Float64[],
)

# Columns of the uncertainty terms that version 8 does not have, with the value of every row.
const V8_UNCERTAINTY_DEFAULTS = (
    "negative" => NaN,
    "side" => 0x01,
    "distribution" => 0x00,
    "method_text" => NO_ID,
    "evaluator" => NO_ID,
    "curve" => NO_ID,
    "assessment" => Int16(0),
    "repetitions" => Int16(0),
    "relative" => false,
)

function migration_source(source, version::Integer)
    version in MIGRATABLE_VERSIONS ||
        throw(ArgumentError("no migration from schema version $version"))
    defaults = v10_defaults(source)
    version == 10 && return key -> haskey(defaults, key) ? defaults[key] : source(key)
    merge!(defaults, v8_defaults(source))
    version == 8 && return key -> haskey(defaults, key) ? defaults[key] : source(key)
    return function (key)
        key == "schema_version" && return SCHEMA_VERSION
        haskey(defaults, key) || return source(key)
        try
            return source(key)
        catch err
            err isa KeyError || rethrow()
            return defaults[key]
        end
    end
end

# The columns that version 10 does not have, for the rows of `source`; `schema_version` and
# the old column of purity digits are answered for every version up to 10.
function v10_defaults(source)
    defaults = Dict{String,Any}("schema_version" => SCHEMA_VERSION)
    nreferences = length(source("references/doi"))
    defaults["references/version_major"] = zeros(Int16, nreferences)
    defaults["references/version_minor"] = zeros(Int16, nreferences)
    old = try
        source("purity_steps/digits")
    catch err
        err isa KeyError || rethrow()
        return defaults   # a file written with the columns of version 11
    end
    amounts =
        [source("purity_steps/$name") for name in ("mass", "mole", "volume", "unknown")]
    digits = ntuple(_ -> fill(NO_DIGITS, length(old)), 8)
    for i in eachindex(old)
        k = findfirst(a -> !isnan(a[i]), amounts)
        k === nothing || (digits[k][i] = old[i])
    end
    for k = 1:8
        defaults["purity_steps/digits/$k"] = digits[k]
    end
    return defaults
end

# The columns that version 8 does not have, for the rows of `source`.
function v8_defaults(source)
    defaults = Dict{String,Any}("schema_version" => SCHEMA_VERSION)
    for (key, value) in V8_MISSING
        defaults[key] = copy(value)
    end
    ncompounds = length(source("compounds/key"))
    defaults["compounds/cas"] = Int64[
        startswith(k, "cas:") ? cas_number(k[5:end]) : 0 for k in source("compounds/key")
    ]
    defaults["compounds/pubchem"] = zeros(Int64, ncompounds)
    for name in ("smiles", "iupac", "cas_name")
        defaults["compounds/$name"] = fill("", ncompounds)
    end
    nconditions = length(source("conditions/row"))
    defaults["conditions/detail"] = fill(NO_ID, nconditions)
    defaults["conditions/bio"] = fill(NO_ID, nconditions)
    nterms = length(source("uncertainties/row"))
    for (name, value) in V8_UNCERTAINTY_DEFAULTS
        defaults["uncertainties/$name"] = fill(value, nterms)
    end
    return defaults
end

"""
    migrate_states!(ds::Dataset) -> Int

Move the conditions that are state variables of single-phase points (see [`StateTable`](@ref))
to the table of states, with the rule that the parser follows: the experiment has a single
phase, none of its points states a pressure, and the condition is a density, a volume or the
molar entropy of the whole system, in the phase of the system or without a phase. A
constraint becomes a state of every point of its experiment. Returns the number of states made.
"""
function migrate_states!(ds::Dataset)
    cd, m, ex = ds.conditions, ds.measurements, ds.experiments
    nex = length(ex)
    phase_name = fill("", nex)
    phase_count = zeros(Int, nex)
    for i in eachindex(cd.row)
        (cd.scope[i] == 1 && cd.role[i] == 3) || continue
        e = cd.row[i]
        name = pool_string(ds.condition_labels, cd.label[i])
        if phase_count[e] == 0
            phase_name[e] = name
            phase_count[e] = 1
        elseif name != phase_name[e]
            phase_count[e] += 1
        end
    end
    has_points = falses(nex)
    no_pressure = trues(nex)
    for r in eachindex(m.experiment)
        e = m.experiment[r]
        has_points[e] = true
        isnan(m.pressure[r]) || (no_pressure[e] = false)
    end
    eligible =
        BitVector(has_points[e] && no_pressure[e] && phase_count[e] == 1 for e = 1:nex)

    function code_of(i)
        cd.component[i] == NO_ID || return 0x00
        cd.role[i] == 3 && return 0x00
        isfinite(cd.value[i]) || return 0x00
        e = cd.scope[i] == 1 ? cd.row[i] : m.experiment[cd.row[i]]
        eligible[e] || return 0x00
        phase = pool_string(ds.phases, cd.phase[i])
        isempty(phase) || phase == phase_name[e] || return 0x00
        return thermoml_state_code(
            pool_string(ds.condition_groups, cd.group[i]),
            pool_string(ds.condition_labels, cd.label[i]),
        )
    end

    entries = Tuple{Int32,UInt8,Float64,UInt8}[]   # (row, quantity, value, digits)
    keep = trues(length(cd))
    rows_of = nothing
    for i in eachindex(cd.row)
        code = code_of(i)
        code == 0x00 && continue
        keep[i] = false
        if cd.scope[i] == 1
            if rows_of === nothing
                rows_of = [Int32[] for _ = 1:nex]
                for r in eachindex(m.experiment)
                    push!(rows_of[m.experiment[r]], Int32(r))
                end
            end
            for r in rows_of[cd.row[i]]
                push!(entries, (r, code, cd.value[i], cd.digits[i]))
            end
        else
            push!(entries, (cd.row[i], code, cd.value[i], cd.digits[i]))
        end
    end
    isempty(entries) && return 0
    # constraints first and then variables, in the order of the conditions, for each point
    sort!(entries; by = first, alg = Base.Sort.DEFAULT_STABLE)
    st = ds.states
    for (row, code, value, digits) in entries
        q = STATE_QUANTITIES[code]
        add_state!(
            st;
            row,
            quantity = code,
            value,
            unit = intern!(ds.state_units, q.unit),
            digits,
        )
    end
    idx = findall(keep)
    for name in fieldnames(ConditionTable)
        column = getfield(cd, name)
        kept = column[idx]
        empty!(column)
        append!(column, kept)
    end
    return length(entries)
end
