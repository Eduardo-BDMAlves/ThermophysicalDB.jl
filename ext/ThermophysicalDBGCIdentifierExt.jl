# The groups of a compound from its structure, with GCIdentifier.jl. Loaded when the user runs
# `using GCIdentifier`.
module ThermophysicalDBGCIdentifierExt

using GCIdentifier: GCIdentifier
using ThermophysicalDB: ThermophysicalDB

const LISTS = (
    SAFTgammaMie = GCIdentifier.SAFTgammaMieGroups,
    gcPCPSAFT = GCIdentifier.gcPCPSAFTGroups,
    Joback = GCIdentifier.JobackGroups,
    UNIFAC = GCIdentifier.UNIFACGroups,
)

function ThermophysicalDB.identify_groups(smiles::AbstractString, ::Val{M}) where {M}
    _, groups = GCIdentifier.get_groups_from_smiles(String(smiles), getproperty(LISTS, M))
    return Pair{String,Int}[String(g) => Int(n) for (g, n) in groups]
end

end
