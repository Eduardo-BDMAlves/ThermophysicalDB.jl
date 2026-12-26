# Evaluated and predicted values (ThermoML `CriticalEvaluation` and `Prediction`, G13) and
# values given only as a limit (`PropLimit`, G3). Both are extras (the kind of the method on the
# block of the property, the limit on the point), so the archive, which has neither, pays
# nothing for them: a selection that does not ask about them never reads the extras.

# The extra of a point given as a limit, and its values (codes 1 and 2).
const LIMIT_KEY = "limit"
const LIMIT_TEXTS = ("upper", "lower")

# The values of the extra `METHOD_KIND_KEY` (codes 1 and 2; 0, no extra, is an experiment).
const METHOD_KIND_TEXTS = ("evaluated", "predicted")

# What a table writes for the points of a part of a selection that has no such column.
const PROVENANCE_BLANKS = (method_kind = "experimental", limit = "")

"""
    extra_codes(ds, key, texts) -> Union{Nothing,Vector{UInt8}}

For each point of `ds`, the position in `texts` of the text extra `key` of the point, or of its
block when the point has none (0 when neither has it, or a text that is not in `texts`);
`nothing`, without reading the extras, when no row has the key.
"""
function extra_codes(ds::Dataset, key::AbstractString, texts)
    key_id = get(ds.extra_keys.index, key, NO_ID)
    key_id == NO_ID && return nothing
    ex = ds.extras
    n = length(ds.measurements)
    codes = zeros(UInt8, n)
    point_scope, block_scope = scope_code(:measurement), scope_code(:block)
    at_block = Dict{Int32,UInt8}()
    for i in eachindex(ex.row)
        (ex.key[i] == key_id && ex.text[i] != NO_ID) || continue
        code = text_code(pool_string(ds.extra_texts, ex.text[i]), texts)
        if ex.scope[i] == point_scope
            codes[ex.row[i]] = code
        elseif ex.scope[i] == block_scope
            at_block[ex.row[i]] = code
        end
    end
    isempty(at_block) && return codes
    blocks = ds.measurements.block
    @inbounds for r = 1:n
        (codes[r] == 0x00 && blocks[r] != NO_ID) || continue
        codes[r] = get(at_block, blocks[r], 0x00)
    end
    return codes
end

function text_code(text::AbstractString, texts)
    k = findfirst(==(text), texts)
    return k === nothing ? 0x00 : UInt8(k)
end

method_kind_codes(ds::Dataset) = extra_codes(ds, METHOD_KIND_KEY, METHOD_KIND_TEXTS)
limit_codes(ds::Dataset) = extra_codes(ds, LIMIT_KEY, LIMIT_TEXTS)

# The kinds of method asked for, by code + 1 (`nothing`: any).
function method_kind_mask(method_kind)
    method_kind === nothing && return nothing
    wanted = method_kind isa Symbol ? (method_kind,) : Tuple(method_kind)
    for k in wanted
        k in METHOD_KINDS || throw(
            ArgumentError(
                "method_kind is one of $(METHOD_KINDS) or a list of them, got $(repr(k))",
            ),
        )
    end
    return ntuple(c -> METHOD_KINDS[c] in wanted, length(METHOD_KINDS))
end

check_limits(limits) =
    limits in (false, true, :only) ||
    throw(ArgumentError("limits is false, true or :only, got $(repr(limits))"))

"""
    provenance_mask(ds, method_kind, limits) -> Union{Nothing,BitVector}

The points of `ds` that `points(...; method_kind, limits)` keeps, `nothing` when it keeps them
all (the archive, for the defaults).
"""
function provenance_mask(ds::Dataset, method_kind, limits)
    check_limits(limits)
    kinds = method_kind_mask(method_kind)
    kind_codes = kinds === nothing ? nothing : method_kind_codes(ds)
    point_limits = limits === true ? nothing : limit_codes(ds)
    every_kind = kinds === nothing || (kind_codes === nothing && kinds[1])
    every_kind && point_limits === nothing && limits !== :only && return nothing
    return provenance_rows(kinds, kind_codes, limits, point_limits, length(ds.measurements))
end

function provenance_rows(kinds, kind_codes, limits, point_limits, n::Int)
    ok = trues(n)
    @inbounds for r = 1:n
        if kinds !== nothing
            code = kind_codes === nothing ? 0x00 : kind_codes[r]
            kinds[code+1] || (ok[r] = false; continue)
        end
        limits === true && continue
        is_limit = point_limits !== nothing && point_limits[r] != 0x00
        ok[r] = limits === :only ? is_limit : !is_limit
    end
    return ok
end

# The columns `method_kind` and `limit` of a table, each one only when a point of the selection
# is not an experimental value or is a limit, so that a table of the archive does not change.
function provenance_columns(view::DataView)
    ds = view.dataset
    rows = view.rows
    columns = (;)
    kinds = method_kind_codes(ds)
    if kinds !== nothing && any(r -> kinds[r] != 0x00, rows)
        columns = merge(
            columns,
            (;
                method_kind = String[
                    kinds[r] == 0x00 ? "experimental" : METHOD_KIND_TEXTS[kinds[r]] for
                    r in rows
                ],
            ),
        )
    end
    limits = limit_codes(ds)
    if limits !== nothing && any(r -> limits[r] != 0x00, rows)
        columns = merge(
            columns,
            (;
                limit = String[
                    limits[r] == 0x00 ? "" : LIMIT_TEXTS[limits[r]] for r in rows
                ]
            ),
        )
    end
    return columns
end

# A table of a selection made only of experimental values that are not limits, as a fit takes
# them: a selection of the package is selected again, a table loses the other rows. The repeated
# points of a selection of a database were decided when it was made: they are looked for again only
# when `duplicate` is given.
function experimental_values(source, method_kind, duplicate = nothing)
    if source isa Database
        return points(source; method_kind, duplicate = something(duplicate, false))
    elseif source isa DatabaseView
        return points(source; method_kind, duplicate = something(duplicate, true))
    end
    duplicate === nothing || throw(
        ArgumentError(
            "duplicate is for a database or a selection of one, got a $(nameof(typeof(source)))",
        ),
    )
    if source isa Union{DataView,Dataset}
        return points(source; method_kind)
    end
    t = source isa PlotData ? source.table : source
    t isa PointTable || return source
    keep = trues(length(t))
    haskey(t, :limit) && (keep .&= isempty.(t.limit))
    kinds = method_kind_mask(method_kind)
    if kinds !== nothing && haskey(t, :method_kind)
        keep .&= [kinds[findfirst(==(Symbol(k)), METHOD_KINDS)] for k in t.method_kind]
    end
    all(keep) && return source
    return source isa PlotData ? subset_data(source, keep) : t[keep]
end
