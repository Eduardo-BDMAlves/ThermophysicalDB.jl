# Corrections of the data of a file of the archive, applied in memory when a database is read.
#
# A correction names the work (its DOI), the systems it changes and the evidence. It changes
# what the file says about the data only where the article itself says otherwise, so that the
# data is read as it was published; the file on disk is never changed. Each correction is
# idempotent: it recognizes the systems as the file gives them, and leaves them alone once they
# are corrected.

"""
    DataCorrection

A correction of the data of one work of the archive, applied when a database is read (see
[`data_corrections`](@ref)). `doi` is the work, `components` the InChIKeys of the components of
the systems that it changes, in the order of the file, `change` what it does and `evidence`
where the article says it.

The only change is `:swap_components`: in a binary system whose composition the file gives as
the amount of one component while the article gives the amount of the other, the two components
are swapped, with their samples and the kinds of their amounts, so that the amounts belong to
the component of the article.
"""
struct DataCorrection
    doi::String
    components::NTuple{2,String}
    change::Symbol
    evidence::String
end

const METHANE_INCHIKEY = "VNWKTOKETHGBQD-UHFFFAOYSA-N"
const CARBON_DIOXIDE_INCHIKEY = "CURLTUGMZLYLDI-UHFFFAOYSA-N"

const DATA_CORRECTIONS = (
    DataCorrection(
        "10.1016/j.fluid.2013.11.009",
        (METHANE_INCHIKEY, CARBON_DIOXIDE_INCHIKEY),
        :swap_components,
        "Ahmad, Gernert and Wilbers (2013), Table A1: the amount of the methane + carbon " *
        "dioxide mixtures is the concentration of methane (2.5 and 5.3 %), and the file gives " *
        "it as that of carbon dioxide; the bubble and dew points agree with GERG-2008 when read " *
        "as the article gives them (4.23 MPa measured and 4.26 MPa from the model at 277.95 K).",
    ),
)

"""
    data_corrections() -> Vector{DataCorrection}

The corrections that are applied to the data of the archive when a database is read, each with
the evidence for it. A point of a corrected system has the text of its correction in the column
`correction` of `table(...; details = true)`.
"""
data_corrections() = collect(DataCorrection, DATA_CORRECTIONS)

function Base.show(io::IO, c::DataCorrection)
    return print(io, "DataCorrection(", c.doi, ", :", c.change, ")")
end

# The InChIKeys of the two components of experiment `e`, in its order (`nothing` when it is not a
# binary).
function binary_identities(ds::Dataset, e::Integer)
    ex = ds.experiments
    ex.ncomp[e] == 2 || return nothing
    a, b = ex.components[1][e], ex.components[2][e]
    (a == NO_ID || b == NO_ID) && return nothing
    return (ds.compounds.inchikey[a], ds.compounds.inchikey[b])
end

# The experiments of the work of `c`, as rows of the experiment table.
function correction_experiments(ds::Dataset, c::DataCorrection)
    ref = get(ds.references.index, c.doi, NO_ID)
    ref == NO_ID && return Int32[]
    return Int32[
        e for e in eachindex(ds.experiments.reference) if ds.experiments.reference[e] == ref
    ]
end

function swap_components!(ex::ExperimentTable, e::Integer)
    for column in (ex.components, ex.kinds, ex.samples)
        column[1][e], column[2][e] = column[2][e], column[1][e]
    end
    return ex
end

"""
    apply_data_corrections!(ds) -> Int

Apply [`data_corrections`](@ref) to the dataset `ds`, in memory; the number of experiments that
were changed. A system already corrected is left as it is.
"""
function apply_data_corrections!(ds::Dataset)
    changed = 0
    for c in DATA_CORRECTIONS
        c.change === :swap_components || continue
        for e in correction_experiments(ds, c)
            binary_identities(ds, e) == c.components || continue
            swap_components!(ds.experiments, e)
            changed += 1
        end
    end
    return changed
end

# The text of the correction of each experiment that one has changed (`""` for the others): a
# corrected system has the components of the correction in the order that it gives them.
function correction_texts(ds::Dataset)
    texts = fill("", length(ds.experiments))
    for c in DATA_CORRECTIONS
        corrected = reverse(c.components)
        for e in correction_experiments(ds, c)
            binary_identities(ds, e) == corrected && (texts[e] = c.evidence)
        end
    end
    return texts
end
