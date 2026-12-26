# Core schema: the ThermoML data model flattened into five relational tables, stored as
# structs of arrays (one concrete `Vector` per column) so scans are cache friendly and
# type stable. Anything a source cannot express in these columns goes to the extras
# mechanism, which is additive and lives outside this file.

"Maximum number of components of a system. The archive never exceeds three."
const MAX_COMPONENTS = 3

# ----------------------------------------------------------------------------------
# References
# ----------------------------------------------------------------------------------

"""
    WorkKey

What tells a reference apart from another one when two databases are compared (see
`duplicates.jl`): the DOI, the first author, the year and the title, normalised, and the label to
show.
"""
struct WorkKey
    doi::String        # lower case, empty when there is none
    surname::String    # of the first author, normalised
    year::Int
    title::String      # normalised
    label::String      # to show: the DOI, or "Surname year"
end

"""
    RepublishedSeries()

The points of a dataset that repeat a point of an earlier work of the same first author (a series
published again under another DOI), as pairs of rows of the measurements: `kept[k]` is the point
of the earlier work, `dropped[k]` the one of the later work, and `ignored[k]` the criteria that a
side did not have (see `duplicates.jl`). They are found for the whole dataset once and kept, with
what they were found for: the number of measurements, the time of the last edit of the dataset
and the rules (`rows == -1`: never found).
"""
mutable struct RepublishedSeries
    rows::Int
    modified::Float64
    rules::NTuple{5,Float64}
    kept::Vector{Int32}
    dropped::Vector{Int32}
    ignored::Vector{UInt8}
end

RepublishedSeries() =
    RepublishedSeries(-1, 0.0, ntuple(_ -> NaN, 5), Int32[], Int32[], UInt8[])

"""
    WorkKeys()

The `WorkKey` of each reference of a table, made the first time it is asked for and kept: building
one normalises strings, and the search for repeated points asks for the key of every reference of
a selection each time. A reference is never changed after it is added (rows are only appended), so
a key never goes stale; the cache grows with the table and is under a lock, because selections
can be searched from several threads. `series` keeps the series published again of the dataset
(`RepublishedSeries`), under the same lock.
"""
struct WorkKeys
    keys::Vector{Union{Nothing,WorkKey}}
    series::RepublishedSeries
    lock::ReentrantLock
end

WorkKeys() = WorkKeys(Union{Nothing,WorkKey}[], RepublishedSeries(), ReentrantLock())

"""
    ReferenceTable()

One row per publication. Rows are deduplicated by DOI when a DOI is known. `version_major` and
`version_minor` are the version of the ThermoML file the reference was read from (0 and 0
when it was not read from one).
"""
struct ReferenceTable
    doi::Vector{String}
    title::Vector{String}
    journal::Vector{String}
    year::Vector{Int16}
    volume::Vector{String}
    pages::Vector{String}
    authors::Vector{Vector{String}}
    source::Vector{Int32}
    version_major::Vector{Int16}
    version_minor::Vector{Int16}
    index::Dict{String,Int32}
    works::WorkKeys
end

function ReferenceTable()
    return ReferenceTable(
        String[],
        String[],
        String[],
        Int16[],
        String[],
        String[],
        Vector{String}[],
        Int32[],
        Int16[],
        Int16[],
        Dict{String,Int32}(),
        WorkKeys(),
    )
end

Base.length(t::ReferenceTable) = length(t.doi)

function add_reference!(
    t::ReferenceTable;
    doi::AbstractString = "",
    title::AbstractString = "",
    journal::AbstractString = "",
    year::Integer = 0,
    volume::AbstractString = "",
    pages::AbstractString = "",
    authors::AbstractVector{<:AbstractString} = String[],
    source::Integer = NO_ID,
    version::Tuple{Integer,Integer} = (0, 0),
)
    if !isempty(doi)
        existing = get(t.index, doi, NO_ID)
        existing != NO_ID && return existing
    end
    push!(t.doi, doi)
    push!(t.title, title)
    push!(t.journal, journal)
    push!(t.year, Int16(year))
    push!(t.volume, volume)
    push!(t.pages, pages)
    push!(t.authors, String.(authors))
    push!(t.source, Int32(source))
    push!(t.version_major, Int16(version[1]))
    push!(t.version_minor, Int16(version[2]))
    id = Int32(length(t.doi))
    isempty(doi) || (t.index[String(doi)] = id)
    return id
end

# ----------------------------------------------------------------------------------
# Compounds
# ----------------------------------------------------------------------------------

"""
    NameIndex

Normalised-name lookup of a [`CompoundTable`](@ref), built lazily on first use and rebuilt
when compounds or names have been added since. It is derived data: never stored in the
cache, and not a column of the table. `ids` maps a normalised name to the compounds that
carry it and `keys` lists the distinct normalised names (for approximate matching).
"""
struct NameIndex
    ncompounds::Int
    nnames::Int
    ids::Dict{String,Vector{Int32}}
    keys::Vector{String}
end

# Fields that are derived from the columns (lookups, caches) and therefore neither stored nor described.
const DERIVED_FIELDS = (:index, :lookup, :works)

"""
    CompoundTable()

One row per distinct chemical species, shared by every source. The identity key is the
standard InChIKey; when a record has none, the lower-cased first name is used instead
(prefixed with `"name:"` so the two kinds of key cannot collide). Data of the user may give
a CAS number instead, which makes the key `"cas:<number>"`.

The other identifiers of ThermoML are columns too, empty when the source does not give them:
`cas` (the CAS registry number as an integer, `64175` for 64-17-5, `0` for none; see
[`cas_text`](@ref)), `pubchem` (the PubChem CID, `0` for none), `smiles`, `iupac` (the IUPAC
name) and `cas_name` (the CAS index name). What a compound is besides a molecule (a polymer, an
ion, a biomaterial, a mixture of fixed composition) is in [`CompoundKindTable`](@ref).
"""
struct CompoundTable
    key::Vector{String}
    inchikey::Vector{String}
    inchi::Vector{String}
    formula::Vector{String}
    names::Vector{Vector{String}}
    cas::Vector{Int64}
    pubchem::Vector{Int64}
    smiles::Vector{String}
    iupac::Vector{String}
    cas_name::Vector{String}
    index::Dict{String,Int32}
    lookup::Base.RefValue{Union{Nothing,NameIndex}}
end

function CompoundTable()
    return CompoundTable(
        String[],
        String[],
        String[],
        String[],
        Vector{String}[],
        Int64[],
        Int64[],
        String[],
        String[],
        String[],
        Dict{String,Int32}(),
        Ref{Union{Nothing,NameIndex}}(nothing),
    )
end

"""
    cas_number(text) -> Int64

The CAS registry number of `text` (`"64-17-5"` or `"64175"`) as an integer, `0` when `text`
is not one: two to seven digits, two digits and the check digit, which is verified.
"""
function cas_number(text::AbstractString)
    t = strip(text)
    m = match(r"^(\d{2,7})-?(\d{2})-?(\d)$", t)
    m === nothing && return Int64(0)
    head, middle, last = (String(something(m[k], "")) for k = 1:3)
    digits::String = head * middle
    check = sum(i * (digits[end-i+1] - '0') for i = 1:length(digits)) % 10
    check == last[1] - '0' || return Int64(0)
    return parse(Int64, digits * last)
end
cas_number(n::Integer) = n > 0 && cas_number(string(n)) == n ? Int64(n) : Int64(0)

"""
    cas_text(n::Integer) -> String

The CAS registry number `n` (see [`CompoundTable`](@ref)) as it is written, `"64-17-5"` for
`64175`; `""` for `0`.
"""
function cas_text(n::Integer)
    n <= 0 && return ""
    t = string(n)
    return string(t[1:(end-3)], '-', t[(end-2):(end-1)], '-', t[end])
end

# The identifiers that a new record of a compound adds to a known one: what is empty is filled.
function enrich_identifiers!(t::CompoundTable, id, cas, pubchem, smiles, iupac, cas_name)
    t.cas[id] == 0 && (t.cas[id] = cas)
    t.pubchem[id] == 0 && (t.pubchem[id] = pubchem)
    isempty(t.smiles[id]) && (t.smiles[id] = smiles)
    isempty(t.iupac[id]) && (t.iupac[id] = iupac)
    isempty(t.cas_name[id]) && (t.cas_name[id] = cas_name)
    return id
end

Base.length(t::CompoundTable) = length(t.key)

function compound_key(
    inchikey::AbstractString,
    names::AbstractVector{<:AbstractString};
    cas::AbstractString = "",
)
    isempty(inchikey) || return String(inchikey)
    # A compound given by its CAS number only (the user's data, until an InChIKey is known).
    isempty(cas) || return "cas:" * String(cas)
    isempty(names) &&
        throw(ArgumentError("a compound needs an InChIKey or at least one name"))
    return "name:" * lowercase(strip(first(names)))
end

function add_compound!(
    t::CompoundTable;
    inchikey::AbstractString = "",
    inchi::AbstractString = "",
    formula::AbstractString = "",
    names::AbstractVector{<:AbstractString} = String[],
    cas::AbstractString = "",
    cas_registry::Integer = cas_number(cas),
    pubchem::Integer = 0,
    smiles::AbstractString = "",
    iupac::AbstractString = "",
    cas_name::AbstractString = "",
)
    key = compound_key(inchikey, names; cas)
    id = get(t.index, key, NO_ID)
    if id != NO_ID
        # Keep the first record but enrich it with what the new one adds.
        isempty(t.inchi[id]) && (t.inchi[id] = inchi)
        isempty(t.formula[id]) && (t.formula[id] = formula)
        for name in names
            name in t.names[id] || push!(t.names[id], name)
        end
        return enrich_identifiers!(t, id, cas_registry, pubchem, smiles, iupac, cas_name)
    end
    push!(t.key, key)
    push!(t.inchikey, inchikey)
    push!(t.inchi, inchi)
    push!(t.formula, formula)
    push!(t.names, String.(names))
    push!(t.cas, Int64(cas_registry))
    push!(t.pubchem, Int64(pubchem))
    push!(t.smiles, String(smiles))
    push!(t.iupac, String(iupac))
    push!(t.cas_name, String(cas_name))
    id = Int32(length(t.key))
    t.index[key] = id
    return id
end

# ----------------------------------------------------------------------------------
# Kinds of compounds (polymers, ions, biomaterials, mixtures of fixed composition)
# ----------------------------------------------------------------------------------

"""
    CompoundKindField

A field of [`CompoundKindTable`](@ref): `kind` is what it says the compound is (`:polymer`,
`:ion`, `:biomaterial`, `:multicomponent`, or `:any` for what any compound can have), `name`
the name in the API, `tag` the element of ThermoML, and `text` whether its value is a text.
"""
struct CompoundKindField
    kind::Symbol
    name::Symbol
    tag::String
    text::Bool
end

"""
The fields of [`CompoundKindTable`](@ref); the position is the code stored on disk. The molar
masses of a polymer are in g/mol, as ThermoML gives them. An `:org_id` is the identifier of an
organization, stored as `"organization: identifier"`.
"""
const COMPOUND_KIND_FIELDS = (
    CompoundKindField(:polymer, :number_average_molar_mass, "nNumberAvgMolMass", false),
    CompoundKindField(:polymer, :peak_average_molar_mass, "nPeakAvgMolMass", false),
    CompoundKindField(
        :polymer,
        :viscosity_average_molar_mass,
        "nViscosityAvgMolMass",
        false,
    ),
    CompoundKindField(:polymer, :mass_average_molar_mass, "nMassAvgMolMass", false),
    CompoundKindField(:polymer, :z_average_molar_mass, "nZAvgMolMass", false),
    CompoundKindField(:polymer, :molar_mass_dispersity, "nMolarMassDispersity", false),
    CompoundKindField(
        :polymer,
        :polymerization_dispersity,
        "nDegOfPolymerizationDispersity",
        false,
    ),
    CompoundKindField(:ion, :charge, "nCharge", false),
    CompoundKindField(:biomaterial, :ec_number, "sECNumber", true),
    CompoundKindField(:biomaterial, :pdb, "sPDBIdentifier", true),
    CompoundKindField(:multicomponent, :amount, "nAmount", false),
    CompoundKindField(:any, :speciation_state, "eSpeciationState", true),
    CompoundKindField(:any, :org_id, "sOrgID", true),
)

"The kinds of compound of ThermoML, in the order of the schema."
const COMPOUND_KINDS = (:polymer, :ion, :biomaterial, :multicomponent)

function compound_kind_field_code(name::Symbol)
    code = findfirst(f -> f.name === name, COMPOUND_KIND_FIELDS)
    code === nothing && throw(
        ArgumentError(
            "a field of a kind of compound is one of $(join(map(f -> f.name, COMPOUND_KIND_FIELDS), ", ")), got :$name",
        ),
    )
    return UInt8(code)
end

"""
    CompoundKindTable()

What a compound is besides a molecule, for the few that the sources say it of (sparse, long
format): row `i` gives the field `field[i]` (see [`COMPOUND_KIND_FIELDS`](@ref)) of the
compound `compound[i]`, a number `value[i]` (`NaN` for a text) or a text `text[i]` (pool
`extra_texts`, `NO_ID` for a number). A mixture of fixed composition (a ThermoML
`MulticomponentSubstance`) has one `:amount` row per part, whose `component` is the compound
of the part (`NO_ID` otherwise). A compound has fields of one kind at most.
"""
struct CompoundKindTable
    compound::Vector{Int32}
    field::Vector{UInt8}
    value::Vector{Float64}
    text::Vector{Int32}
    component::Vector{Int32}
end

CompoundKindTable() = CompoundKindTable(Int32[], UInt8[], Float64[], Int32[], Int32[])

Base.length(t::CompoundKindTable) = length(t.compound)
Base.isempty(t::CompoundKindTable) = isempty(t.compound)

function add_compound_kind!(
    t::CompoundKindTable;
    compound::Integer,
    field::Integer,
    value::Real = NaN,
    text::Integer = NO_ID,
    component::Integer = NO_ID,
)
    push!(t.compound, Int32(compound))
    push!(t.field, UInt8(field))
    push!(t.value, Float64(value))
    push!(t.text, Int32(text))
    push!(t.component, Int32(component))
    return length(t.compound)
end

# ----------------------------------------------------------------------------------
# Properties
# ----------------------------------------------------------------------------------

"""
    PropertyTable()

One row per distinct (label, native unit) pair, e.g. `("Mass density", "kg/m3")`.
`group` is an identifier into the dataset's group pool (`"VolumetricProp"`, ...).
A dimensionless property has `unit == ""`.
"""
struct PropertyTable
    label::Vector{String}
    unit::Vector{String}
    group::Vector{Int32}
    index::Dict{Tuple{String,String},Int32}
end

PropertyTable() =
    PropertyTable(String[], String[], Int32[], Dict{Tuple{String,String},Int32}())

Base.length(t::PropertyTable) = length(t.label)

function add_property!(
    t::PropertyTable,
    label::AbstractString,
    unit::AbstractString = "";
    group::Integer = NO_ID,
)
    key = (String(label), String(unit))
    id = get(t.index, key, NO_ID)
    id != NO_ID && return id
    push!(t.label, key[1])
    push!(t.unit, key[2])
    push!(t.group, Int32(group))
    id = Int32(length(t.label))
    t.index[key] = id
    return id
end

# ----------------------------------------------------------------------------------
# Samples
# ----------------------------------------------------------------------------------

"Code of an absent digit count (`UInt8`); counts of significant digits are small."
const NO_DIGITS = 0xff

"Amount basis of a purity; `purity_kind` columns hold the position, `0` meaning no purity."
const PURITY_KINDS = (:mass, :mole, :volume, :unspecified)

"Origin of a purity value; `purity_basis` holds the position, `0` meaning unknown."
const PURITY_BASES = (:supplier, :measured, :estimated)

"""
    SampleTable()

One row per sample described in a publication (a ThermoML `Sample` of a `Compound`),
identified by (reference, compound, sample number). Every experiment points at the samples
of its components (see [`ExperimentTable`](@ref)); an experiment whose sample is not
described points at [`NO_ID`](@ref).

The purity is kept twice: step by step in the [`PurityStepTable`](@ref) and as a summary
in this table, so the common questions need no join.

- `origin` (pool `origins`): `"Commercial source"`, `"Synthesized by the authors"`, ...
  `status` (pool `statuses`): why a sample may be undescribed (`"notDescribed"`, ...).
- `supplier` (pool `suppliers`): the name of the supplier when the source states one. The
  ThermoML database has no such field, so it is `NO_ID` for every archive sample; samples
  declared by the user can fill it.
- `purity`: final purity, the last purification step that states a number, as a fraction
  (`NaN` when there is none) and `purity_kind` its basis (index in [`PURITY_KINDS`](@ref)).
  `purity_initial` and `purity_initial_kind` are the first stated purity, only when the
  sample has at least two steps with a purity.
- `water`: water content of the final step as a mass fraction, `NaN` when not stated.
- `purity_basis`: where the final purity comes from (index in [`PURITY_BASES`](@ref)):
  stated by the supplier, measured by the authors, or estimated by the compiler.
- `nsteps`: number of purity steps.
- `analysis`, `purification` (pools `analyses`, `purifications`): every method of any step.
"""
struct SampleTable
    reference::Vector{Int32}
    compound::Vector{Int32}
    number::Vector{Int32}
    origin::Vector{Int32}
    status::Vector{Int32}
    supplier::Vector{Int32}
    nsteps::Vector{UInt8}
    purity::Vector{Float64}
    purity_kind::Vector{UInt8}
    purity_initial::Vector{Float64}
    purity_initial_kind::Vector{UInt8}
    water::Vector{Float64}
    purity_basis::Vector{UInt8}
    analysis::Vector{Vector{Int32}}
    purification::Vector{Vector{Int32}}
    index::Dict{Tuple{Int32,Int32,Int32},Int32}
end

function SampleTable()
    return SampleTable(
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        Int32[],
        UInt8[],
        Float64[],
        UInt8[],
        Float64[],
        UInt8[],
        Float64[],
        UInt8[],
        Vector{Int32}[],
        Vector{Int32}[],
        Dict{Tuple{Int32,Int32,Int32},Int32}(),
    )
end

Base.length(t::SampleTable) = length(t.reference)

"""
    add_sample!(t::SampleTable; reference, compound, number = 1, origin = NO_ID,
                status = NO_ID, supplier = NO_ID) -> Int32

Add a sample, or return the existing one with the same (reference, compound, number). The
summary columns start empty; the ingest of an article fills them from the steps.
"""
function add_sample!(
    t::SampleTable;
    reference::Integer,
    compound::Integer,
    number::Integer = 1,
    origin::Integer = NO_ID,
    status::Integer = NO_ID,
    supplier::Integer = NO_ID,
)
    key = (Int32(reference), Int32(compound), Int32(number))
    existing = get(t.index, key, NO_ID)
    existing != NO_ID && return existing
    push!(t.reference, key[1])
    push!(t.compound, key[2])
    push!(t.number, key[3])
    push!(t.origin, Int32(origin))
    push!(t.status, Int32(status))
    push!(t.supplier, Int32(supplier))
    push!(t.nsteps, 0x00)
    push!(t.purity, NaN)
    push!(t.purity_kind, 0x00)
    push!(t.purity_initial, NaN)
    push!(t.purity_initial_kind, 0x00)
    push!(t.water, NaN)
    push!(t.purity_basis, 0x00)
    push!(t.analysis, Int32[])
    push!(t.purification, Int32[])
    id = Int32(length(t.reference))
    t.index[key] = id
    return id
end

"""
    PurityStepTable()

One row per purification step of a sample (`purity` element of a ThermoML `Sample`).
Amounts are fractions (the archive gives per cent): `mass`, `mole`, `volume` and `unknown`
are the purity on that basis (`NaN` when the step does not state it; `unknown` is a purity
with no stated basis), `water_mass`/`water_mole` and `halide_mass`/`halide_mole` the water
and halide contents. `digits` holds the number of significant digits of each of these eight
amounts, in the order of `PURITY_DIGIT_FIELDS` ([`NO_DIGITS`](@ref) when not given);
[`stated_digits`](@ref) gives those of the stated purity. `analysis` and `purification` list the methods
(pools `analyses` and `purifications`); `analysis_text` and `purification_text` are the
free-text descriptions (pool `extra_texts`).
"""
struct PurityStepTable
    sample::Vector{Int32}
    step::Vector{Int32}
    mass::Vector{Float64}
    mole::Vector{Float64}
    volume::Vector{Float64}
    unknown::Vector{Float64}
    digits::NTuple{8,Vector{UInt8}}
    water_mass::Vector{Float64}
    water_mole::Vector{Float64}
    halide_mass::Vector{Float64}
    halide_mole::Vector{Float64}
    analysis::Vector{Vector{Int32}}
    analysis_text::Vector{Int32}
    purification::Vector{Vector{Int32}}
    purification_text::Vector{Int32}
end

function PurityStepTable()
    return PurityStepTable(
        Int32[],
        Int32[],
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        ntuple(_ -> UInt8[], 8),
        Float64[],
        Float64[],
        Float64[],
        Float64[],
        Vector{Int32}[],
        Int32[],
        Vector{Int32}[],
        Int32[],
    )
end

Base.length(t::PurityStepTable) = length(t.sample)

"The amounts of a purity step whose significant digits `PurityStepTable.digits` holds, in order."
const PURITY_DIGIT_FIELDS =
    (:mass, :mole, :volume, :unknown, :water_mass, :water_mole, :halide_mass, :halide_mole)

"""
    stated_digits(t::PurityStepTable, i) -> UInt8

The significant digits of the purity that step `i` states first (by mass, mole, volume or with
no basis), or [`NO_DIGITS`](@ref).
"""
function stated_digits(t::PurityStepTable, i::Integer)
    for (k, column) in enumerate((t.mass, t.mole, t.volume, t.unknown))
        isnan(column[i]) || return t.digits[k][i]
    end
    return NO_DIGITS
end

function add_purity_step!(
    t::PurityStepTable;
    sample::Integer,
    step::Integer = 1,
    mass::Real = NaN,
    mole::Real = NaN,
    volume::Real = NaN,
    unknown::Real = NaN,
    digits::Union{Integer,NTuple{8,Integer}} = NO_DIGITS,
    water_mass::Real = NaN,
    water_mole::Real = NaN,
    halide_mass::Real = NaN,
    halide_mole::Real = NaN,
    analysis::AbstractVector{<:Integer} = Int32[],
    analysis_text::Integer = NO_ID,
    purification::AbstractVector{<:Integer} = Int32[],
    purification_text::Integer = NO_ID,
)
    push!(t.sample, Int32(sample))
    push!(t.step, Int32(step))
    push!(t.mass, Float64(mass))
    push!(t.mole, Float64(mole))
    push!(t.volume, Float64(volume))
    push!(t.unknown, Float64(unknown))
    # an integer is the digits of the stated purity
    stated = digits isa Integer ? findfirst(!isnan, (mass, mole, volume, unknown)) : nothing
    for k = 1:8
        d = digits isa Integer ? (k === stated ? digits : NO_DIGITS) : digits[k]
        push!(t.digits[k], UInt8(d))
    end
    push!(t.water_mass, Float64(water_mass))
    push!(t.water_mole, Float64(water_mole))
    push!(t.halide_mass, Float64(halide_mass))
    push!(t.halide_mole, Float64(halide_mole))
    push!(t.analysis, Int32.(analysis))
    push!(t.analysis_text, Int32(analysis_text))
    push!(t.purification, Int32.(purification))
    push!(t.purification_text, Int32(purification_text))
    return Int32(length(t.sample))
end

# ----------------------------------------------------------------------------------
# Experiments
# ----------------------------------------------------------------------------------

"""
    ExperimentTable()

One row per studied system in a publication (a ThermoML `PureOrMixtureData` block): a
reference plus up to [`MAX_COMPONENTS`](@ref) compounds. `kinds[i]` is the identifier
(in the dataset's composition-kind pool) of the variable that expresses the amount of
component `i`, e.g. `"Mole fraction"` or `"Molality, mol/kg"`. `samples[i]` is the row of
the [`SampleTable`](@ref) that describes the sample of component `i` (`NO_ID` when the
source does not describe it) and `purpose` the purpose of the experiment (pool `purposes`,
e.g. `"Principal objective of the work"`).
"""
struct ExperimentTable
    reference::Vector{Int32}
    source::Vector{Int32}
    number::Vector{Int32}
    ncomp::Vector{UInt8}
    components::NTuple{MAX_COMPONENTS,Vector{Int32}}
    kinds::NTuple{MAX_COMPONENTS,Vector{Int32}}
    samples::NTuple{MAX_COMPONENTS,Vector{Int32}}
    purpose::Vector{Int32}
end

function ExperimentTable()
    return ExperimentTable(
        Int32[],
        Int32[],
        Int32[],
        UInt8[],
        ntuple(_ -> Int32[], MAX_COMPONENTS),
        ntuple(_ -> Int32[], MAX_COMPONENTS),
        ntuple(_ -> Int32[], MAX_COMPONENTS),
        Int32[],
    )
end

Base.length(t::ExperimentTable) = length(t.reference)

function add_experiment!(
    t::ExperimentTable;
    reference::Integer,
    components::AbstractVector{<:Integer},
    kinds::AbstractVector{<:Integer} = Int32[],
    source::Integer = NO_ID,
    number::Integer = 0,
    samples::AbstractVector{<:Integer} = Int32[],
    purpose::Integer = NO_ID,
)
    n = length(components)
    n <= MAX_COMPONENTS || throw(
        ArgumentError("systems with more than $MAX_COMPONENTS components are unsupported"),
    )
    length(kinds) <= n || throw(ArgumentError("more composition kinds than components"))
    length(samples) <= n || throw(ArgumentError("more samples than components"))
    push!(t.reference, Int32(reference))
    push!(t.source, Int32(source))
    push!(t.number, Int32(number))
    push!(t.ncomp, UInt8(n))
    for i = 1:MAX_COMPONENTS
        push!(t.components[i], i <= n ? Int32(components[i]) : NO_ID)
        push!(t.kinds[i], i <= length(kinds) ? Int32(kinds[i]) : NO_ID)
        push!(t.samples[i], i <= length(samples) ? Int32(samples[i]) : NO_ID)
    end
    push!(t.purpose, Int32(purpose))
    return Int32(length(t.reference))
end

# ----------------------------------------------------------------------------------
# Measurements
# ----------------------------------------------------------------------------------

"""
    MeasurementTable()

One row per measured property value (the "long" format). Numbers are `Float64` in the
unit the source used (see [`PropertyTable`](@ref)); `NaN` marks an absent number.

- `unc`: uncertainty exactly as reported, with `unc_k` (coverage factor) and `unc_level`
  (level of confidence as a fraction) when the source gave them. The `k = 2` version is
  derived on demand, so changing the policy never leaves stale data on disk.
  `unc_method` is how the uncertainty was evaluated (pool `unc_methods`), and `unc_k` the
  coverage factor when the source states it. `evaluator` (pool `evaluators`) names who
  evaluated it and `assessment` is the assessment number of the source (`NaN` when absent).
- `block`: the measured property of an experiment that the point belongs to, given as the
  row of the first point of that block (`0` when the point has no block). The extras that
  are the same for every point of the block (the solvent, the component a property refers
  to, ...) are stored once, with the scope `:block` and that row, instead of once per
  point; [`extra_numbers`](@ref) and [`extra_texts`](@ref) still return them for every
  point, and an extra attached to one point (`:measurement`) takes precedence.
- To keep the table small, `property`, `phase`, `unc_method` and `method` use the narrowest
  unsigned integer that holds their pool (`UInt8`, or `UInt16` for the methods), and
  `unc_k`, `unc_level` and `assessment` are [`PooledFloats`](@ref): a byte per row that
  points into the few distinct values. Reading them gives the same numbers as a plain
  `Vector{Float64}`; adding more distinct values than the code can hold throws an
  `ArgumentError`.
- `digits`, `temperature_digits`, `pressure_digits` and `composition_digits[i]` are the
  numbers of significant digits the source gave for the value, the temperature, the
  pressure and the amount of component `i` ([`NO_DIGITS`](@ref) when not given).
- `temperature` (K) and `pressure` (kPa) are the state conditions of the point.
- `composition[i]` is the amount of component `i`, expressed as `kinds[i]` of its
  experiment.
"""
struct MeasurementTable
    experiment::Vector{Int32}
    property::Vector{UInt8}
    method::Vector{UInt16}
    phase::Vector{UInt8}
    value::Vector{Float64}
    unc::Vector{Float64}
    unc_k::PooledFloats{UInt8}
    unc_level::PooledFloats{UInt8}
    temperature::Vector{Float64}
    pressure::Vector{Float64}
    composition::NTuple{MAX_COMPONENTS,Vector{Float64}}
    unc_method::Vector{UInt8}
    evaluator::Vector{UInt16}
    assessment::PooledFloats{UInt8}
    block::Vector{Int32}
    digits::Vector{UInt8}
    temperature_digits::Vector{UInt8}
    pressure_digits::Vector{UInt8}
    composition_digits::NTuple{MAX_COMPONENTS,Vector{UInt8}}
end

function MeasurementTable()
    return MeasurementTable(
        Int32[],
        UInt8[],
        UInt16[],
        UInt8[],
        Float64[],
        Float64[],
        PooledFloats{UInt8}(),
        PooledFloats{UInt8}(),
        Float64[],
        Float64[],
        ntuple(_ -> Float64[], MAX_COMPONENTS),
        UInt8[],
        UInt16[],
        PooledFloats{UInt8}(),
        Int32[],
        UInt8[],
        UInt8[],
        UInt8[],
        ntuple(_ -> UInt8[], MAX_COMPONENTS),
    )
end

Base.length(t::MeasurementTable) = length(t.value)

function add_measurement!(
    t::MeasurementTable;
    experiment::Integer,
    property::Integer,
    value::Real,
    method::Integer = NO_ID,
    phase::Integer = NO_ID,
    unc::Real = NaN,
    unc_k::Real = NaN,
    unc_level::Real = NaN,
    temperature::Real = NaN,
    pressure::Real = NaN,
    composition::NTuple{MAX_COMPONENTS,<:Real} = (NaN, NaN, NaN),
    unc_method::Integer = NO_ID,
    evaluator::Integer = NO_ID,
    assessment::Real = NaN,
    block::Integer = NO_ID,
    digits::Integer = NO_DIGITS,
    temperature_digits::Integer = NO_DIGITS,
    pressure_digits::Integer = NO_DIGITS,
    composition_digits::NTuple{MAX_COMPONENTS,<:Integer} = (
        NO_DIGITS,
        NO_DIGITS,
        NO_DIGITS,
    ),
)
    push!(t.experiment, Int32(experiment))
    push!(t.property, narrow(UInt8, property, "property"))
    push!(t.method, narrow(UInt16, method, "method"))
    push!(t.phase, narrow(UInt8, phase, "phase"))
    push!(t.value, Float64(value))
    push!(t.unc, Float64(unc))
    push!(t.unc_k, Float64(unc_k))
    push!(t.unc_level, Float64(unc_level))
    push!(t.temperature, Float64(temperature))
    push!(t.pressure, Float64(pressure))
    for i = 1:MAX_COMPONENTS
        push!(t.composition[i], Float64(composition[i]))
    end
    push!(t.unc_method, narrow(UInt8, unc_method, "uncertainty method"))
    push!(t.evaluator, narrow(UInt16, evaluator, "uncertainty evaluator"))
    push!(t.assessment, assessment)
    push!(t.block, Int32(block))
    push!(t.digits, UInt8(digits))
    push!(t.temperature_digits, UInt8(temperature_digits))
    push!(t.pressure_digits, UInt8(pressure_digits))
    for i = 1:MAX_COMPONENTS
        push!(t.composition_digits[i], UInt8(composition_digits[i]))
    end
    return length(t.value)
end

# ----------------------------------------------------------------------------------
# Extras
# ----------------------------------------------------------------------------------

"Tables an extra field can be attached to; the position is the code stored on disk."
const EXTRA_SCOPES = (:reference, :compound, :experiment, :measurement, :block)

function scope_code(scope::Symbol)
    code = findfirst(==(scope), EXTRA_SCOPES)
    code === nothing &&
        throw(ArgumentError("scope must be one of $(EXTRA_SCOPES), got :$scope"))
    return UInt8(code)
end

"""
    ExtraTable()

Sparse key-value store (long format) for fields that have no column in the core schema.
Row `i` says: in the table given by `scope[i]`, row `row[i]` has the field `key[i]` with
the numeric value `number[i]` (`NaN` for text) or the text `text[i]` (`NO_ID` for a
number). Keys and texts are identifiers into the dataset's `extra_keys` and
`extra_texts` pools (there are at most 255 distinct keys, which keeps `key` to one byte). Core queries never touch this table.
"""
struct ExtraTable
    scope::Vector{UInt8}
    row::Vector{Int32}
    key::Vector{UInt8}
    number::Vector{Float64}
    text::Vector{Int32}
end

ExtraTable() = ExtraTable(UInt8[], Int32[], UInt8[], Float64[], Int32[])

Base.length(t::ExtraTable) = length(t.row)

# ----------------------------------------------------------------------------------
# Conditions
# ----------------------------------------------------------------------------------

"Rows a condition can be attached to; the position is the code stored on disk."
const CONDITION_SCOPES = (:experiment, :measurement)

"""
What a [`ConditionTable`](@ref) row describes; the position is the code stored on disk:
a `:constraint` (held fixed for the whole experiment), a `:variable` (its value changes
from point to point) or a `:phase` (a phase of the system, optionally of one component).
"""
const CONDITION_ROLES = (:constraint, :variable, :phase)

"""
    ConditionTable()

Conditions of an experiment that have no column of their own: everything besides the
temperature, the pressure and the composition of the components (frequency, density of a
second phase, the composition of a solvent, ...), and the phases of the system. One row
per condition, in the order of the source.

- `scope`/`row`: the row of the experiment (`:experiment`) or of the measurement
  (`:measurement`) the condition belongs to. A constraint and a phase belong to an
  experiment; the value of a variable belongs to a measurement.
- `role`: index in [`CONDITION_ROLES`](@ref).
- `group` (pool `condition_groups`): the kind of condition in the ThermoML schema, e.g.
  `"eMiscellaneous"` or `"eSolventComposition"`. `label` (pool `condition_labels`): the
  name written by the source, with its unit, e.g. `"Mass density, kg/m3"`; for a phase it
  is the name of the phase.
- `value`, `digits`: the number and its significant digits ([`NO_DIGITS`](@ref) when not
  given); `NaN` for a phase.
- `phase` (pool `phases`): the phase the condition refers to.
- `component`: the compound the condition refers to, [`NO_ID`](@ref) for the whole system.
  `phase_component`: the compound the phase is stated for, `NO_ID` for none.
- `detail` (pool `condition_labels`): what the source says of the phase besides its name, the
  crystal lattice (`"Cubic"`, ... see [`CRYSTAL_LATTICES`](@ref)) or a description of the phase
  (ThermoML `eCrystalLatticeType` or `sPhaseDescription`); `bio` (the same pool): the state of a
  biomaterial, `"Native"`, `"Denaturated"` or a text (`eBioState` or `sBioState`). `NO_ID` when
  the source says nothing.
"""
struct ConditionTable
    scope::Vector{UInt8}
    row::Vector{Int32}
    role::Vector{UInt8}
    group::Vector{Int32}
    label::Vector{Int32}
    value::Vector{Float64}
    digits::Vector{UInt8}
    phase::Vector{Int32}
    component::Vector{Int32}
    phase_component::Vector{Int32}
    detail::Vector{Int32}
    bio::Vector{Int32}
end

ConditionTable() = ConditionTable(
    UInt8[],
    Int32[],
    UInt8[],
    Int32[],
    Int32[],
    Float64[],
    UInt8[],
    Int32[],
    Int32[],
    Int32[],
    Int32[],
    Int32[],
)

"The crystal lattices of ThermoML (`eCrystalLatticeType`); another detail of a phase is a description."
const CRYSTAL_LATTICES = (
    "Cubic",
    "Tetragonal",
    "Hexagonal",
    "Rhombohedral",
    "Orthorhombic",
    "Monoclinic",
    "Triclinic",
)

"The states of a biomaterial of ThermoML (`eBioState`); another state is a text."
const BIO_STATES = ("Native", "Denaturated")

Base.length(t::ConditionTable) = length(t.row)

function condition_scope_code(scope::Symbol)
    code = findfirst(==(scope), CONDITION_SCOPES)
    code === nothing &&
        throw(ArgumentError("scope must be one of $(CONDITION_SCOPES), got :$scope"))
    return UInt8(code)
end

function condition_role_code(role::Symbol)
    code = findfirst(==(role), CONDITION_ROLES)
    code === nothing &&
        throw(ArgumentError("role must be one of $(CONDITION_ROLES), got :$role"))
    return UInt8(code)
end

"""
    add_condition!(t::ConditionTable; scope, row, role, group = NO_ID, label = NO_ID,
                   value = NaN, digits = NO_DIGITS, phase = NO_ID, component = NO_ID,
                   phase_component = NO_ID) -> Int

Append a condition (identifiers are pool positions, see [`ConditionTable`](@ref)) and
return its position.
"""
function add_condition!(
    t::ConditionTable;
    scope::Symbol,
    row::Integer,
    role::Symbol,
    group::Integer = NO_ID,
    label::Integer = NO_ID,
    value::Real = NaN,
    digits::Integer = NO_DIGITS,
    phase::Integer = NO_ID,
    component::Integer = NO_ID,
    phase_component::Integer = NO_ID,
    detail::Integer = NO_ID,
    bio::Integer = NO_ID,
)
    push!(t.scope, condition_scope_code(scope))
    push!(t.row, Int32(row))
    push!(t.role, condition_role_code(role))
    push!(t.group, Int32(group))
    push!(t.label, Int32(label))
    push!(t.value, Float64(value))
    push!(t.digits, UInt8(digits))
    push!(t.phase, Int32(phase))
    push!(t.component, Int32(component))
    push!(t.phase_component, Int32(phase_component))
    push!(t.detail, Int32(detail))
    push!(t.bio, Int32(bio))
    return length(t.row)
end

# ----------------------------------------------------------------------------------
# States (a second state variable in place of the pressure)
# ----------------------------------------------------------------------------------

"""
    StateQuantity

A quantity that can define the thermodynamic state of a point together with the
temperature, in place of the pressure (Gibbs phase rule: one phase of a pure fluid has two
degrees of freedom, and any independent pair fixes the state).

- `name`: the symbol used in the API (`:mass_density`, ...).
- `label`: the name without unit, as the ThermoML schema writes it when it has one.
- `unit`: the reference unit of the quantity. For the quantities of the ThermoML schema
  (`thermoml = true`, enumeration `eMiscellaneous`) it is the unit the schema prescribes,
  so `"\$label, \$unit"` is the enumeration value.
"""
struct StateQuantity
    name::Symbol
    label::String
    unit::String
    thermoml::Bool
end

"""
The quantities a [`StateTable`](@ref) row can hold; the position is the code stored on
disk, so new quantities are only ever appended.
"""
const STATE_QUANTITIES = (
    StateQuantity(:mass_density, "Mass density", "kg/m3", true),
    StateQuantity(:amount_density, "Amount density", "mol/m3", true),
    StateQuantity(:molar_volume, "Molar volume", "m3/mol", true),
    StateQuantity(:specific_volume, "Specific volume", "m3/kg", true),
    StateQuantity(:molar_entropy, "Molar entropy", "J/K/mol", true),
    StateQuantity(:specific_entropy, "Specific entropy", "J/K/kg", false),
    StateQuantity(:molar_enthalpy, "Molar enthalpy", "kJ/mol", false),
    StateQuantity(:specific_enthalpy, "Specific enthalpy", "kJ/kg", false),
    StateQuantity(:molar_internal_energy, "Molar internal energy", "kJ/mol", false),
    StateQuantity(:specific_internal_energy, "Specific internal energy", "kJ/kg", false),
)

"The names of [`STATE_QUANTITIES`](@ref), in the order of their codes."
const STATE_QUANTITY_NAMES = map(q -> q.name, STATE_QUANTITIES)

"""
    state_quantity_code(name::Symbol) -> UInt8

The code of a state quantity (see [`STATE_QUANTITIES`](@ref)); an `ArgumentError` lists the
quantities when `name` is not one of them.
"""
function state_quantity_code(name::Symbol)
    code = findfirst(==(name), STATE_QUANTITY_NAMES)
    code === nothing && throw(
        ArgumentError("a state quantity is one of $(STATE_QUANTITY_NAMES), got :$name"),
    )
    return UInt8(code)
end

"""
    thermoml_state_code(group, label) -> UInt8

The code of the state quantity that a ThermoML constraint or variable names (`group` is the
element of the schema, `label` its enumeration value, e.g. `"eMiscellaneous"` and
`"Mass density, kg/m3"`), or `0x00` when it does not name one.
"""
function thermoml_state_code(group::AbstractString, label::AbstractString)
    group == "eMiscellaneous" || return 0x00
    for (code, q) in enumerate(STATE_QUANTITIES)
        q.thermoml || continue
        n = ncodeunits(q.label)
        (
            ncodeunits(label) == n + 2 + ncodeunits(q.unit) &&
            startswith(label, q.label) &&
            endswith(label, q.unit) &&
            codeunit(label, n + 1) == UInt8(',') &&
            codeunit(label, n + 2) == UInt8(' ')
        ) && return UInt8(code)
    end
    return 0x00
end

"The enumeration value of ThermoML for a state quantity, e.g. `\"Mass density, kg/m3\"`."
thermoml_state_label(q::StateQuantity) = q.label * ", " * q.unit

"""
    StateTable()

The state variables that take the place of the pressure in single-phase points, one row per
(point, quantity): the density of an isochoric cell, the molar volume of a simulation, the
entropy of an isentropic expansion, ... It is sparse (about 0.25 % of the points of the
ThermoML archive have such a state) and sorted by `row`, so the entries of one point are
found by binary search and a selection is joined with it by a merge of two sorted lists.

- `row`: the point (row of the [`MeasurementTable`](@ref)). Several rows may share it (a
  point can state its density and its entropy).
- `quantity`: index in [`STATE_QUANTITIES`](@ref).
- `value`: the number in the unit `unit` (pool `state_units`), as the source gave it, with
  its significant digits `digits` ([`NO_DIGITS`](@ref) when not given).

Only the variable that fixes the state of a single-phase point is kept here: a density
stated for one of the phases of a multiphase experiment (a VLE cell) stays in the
[`ConditionTable`](@ref) with its phase, and the phase of a state is the phase of its point.
Its uncertainties are rows of the [`UncertaintyTable`](@ref) with the quantity `:state`
whose `row` is the row of this table.
"""
struct StateTable
    row::Vector{Int32}
    quantity::Vector{UInt8}
    value::Vector{Float64}
    unit::Vector{Int32}
    digits::Vector{UInt8}
end

StateTable() = StateTable(Int32[], UInt8[], Float64[], Int32[], UInt8[])

Base.length(t::StateTable) = length(t.row)

"""
    add_state!(t::StateTable; row, quantity, value, unit, digits = NO_DIGITS) -> Int

Append a state (`quantity` is a code of [`STATE_QUANTITIES`](@ref) and `unit` a position in
the pool `state_units`) and return its position. Rows are appended in ascending order of
`row`, which keeps the table sorted; an earlier row is an `ArgumentError`.
"""
function add_state!(
    t::StateTable;
    row::Integer,
    quantity::Integer,
    value::Real,
    unit::Integer,
    digits::Integer = NO_DIGITS,
)
    isempty(t.row) ||
        row >= last(t.row) ||
        throw(
            ArgumentError(
                "states are appended in the order of their points: row $row after row $(last(t.row))",
            ),
        )
    1 <= quantity <= length(STATE_QUANTITIES) ||
        throw(ArgumentError("unknown state quantity code $quantity"))
    isfinite(value) || throw(ArgumentError("a state needs a finite value, got $value"))
    push!(t.row, Int32(row))
    push!(t.quantity, UInt8(quantity))
    push!(t.value, Float64(value))
    push!(t.unit, Int32(unit))
    push!(t.digits, UInt8(digits))
    return length(t.row)
end

"""
    state_rows(t::StateTable, row) -> UnitRange{Int}

The positions of the states of the point `row` (empty when it has none), by binary search.
"""
@inline function state_rows(t::StateTable, row::Integer)
    r = Int32(row)
    return searchsortedfirst(t.row, r):searchsortedlast(t.row, r)
end

# ----------------------------------------------------------------------------------
# Uncertainties
# ----------------------------------------------------------------------------------

"""
What an [`UncertaintyTable`](@ref) row is attached to; the position is the code stored on
disk: an `:experiment` (a term shared by all its points, such as the specification of a
thermometer, or the uncertainty of a constraint on the temperature, pressure or composition),
a `:measurement` (a point), a `:condition` (a row of the [`ConditionTable`](@ref): a constraint
or a variable without a column), a `:state` (a row of the [`StateTable`](@ref)) or a `:block`
(the points of one property of an experiment, named by the row of its first point, as in the
[`ExtraTable`](@ref): what ThermoML states once per property, such as the rms deviation from a
curve).
"""
const UNCERTAINTY_SCOPES = (:experiment, :measurement, :condition, :state, :block)

"""
The quantity an [`UncertaintyTable`](@ref) row is about; the position is the code stored
on disk. `:composition1` ... are the compositions of the components in the order of the
experiment; `:condition` and `:state` are the value of the row of the [`ConditionTable`](@ref)
or [`StateTable`](@ref) that the scope of the same name points to.
"""
const UNCERTAINTY_QUANTITIES = (
    :property,
    :temperature,
    :pressure,
    :composition1,
    :composition2,
    :composition3,
    :condition,
    :state,
)

"""
What an [`UncertaintyTable`](@ref) row is; the position is the code stored on disk. With
the element of ThermoML (version 4.0) each one is read from and written to:

- `:statistical`: type A, from the scatter of repeated observations; the repeatability of
  ThermoML (`PropRepeatability`, `VarRepeatability`, `ConstrRepeatability`), with the number
  of `repetitions` and the method (standard deviation of a single value, biased or unbiased,
  or of the mean).
- `:device`: type B, from the specification of the instrument (`PropDeviceSpec`,
  `nPropDeviceSpecValue`, `VarDeviceSpec`, `ConstrDeviceSpec`), with the method (by the
  manufacturer, a third party or the experimentalist) and its level of confidence.
- `:combined`: the combined standard uncertainty (`nCombStdUncertValue`).
- `:expanded`: the combined uncertainty times a coverage factor (`nCombExpandUncertValue`).
  The first one of a property is also the `unc` of the point in the
  [`MeasurementTable`](@ref), which every function reads.
- `:assessment`: an uncertainty assessed by the author without saying how it combines
  (`PropUncertainty`, `VarUncertainty`, `ConstrUncertainty`): standard (`k = 1`) or expanded.
- `:curve_deviation`: the deviation of the point from a curve fitted to the data (`CurveDev`,
  `nCurveDevValue`, which can be negative), or the rms of those deviations for the block
  (`nCurveRmsDevValue`; `relative` for `nCurveRmsRelativeDevValue`).
"""
const UNCERTAINTY_KINDS =
    (:statistical, :device, :combined, :expanded, :assessment, :curve_deviation)

"Whether a row was stated by the source (`:given`) or computed by the package (`:derived`)."
const UNCERTAINTY_ORIGINS = (:given, :derived)

"""
Whether an uncertainty is the same on both sides of the value (`:symmetric`) or not
(`:asymmetric`: `value` is the positive side and `negative` the negative one, as ThermoML's
`AsymStdUncert` and `AsymExpandUncert`); the position is the code stored on disk.
"""
const UNCERTAINTY_SIDES = (:symmetric, :asymmetric)

"""
The probability distribution an uncertainty describes, when the source says it; the position
is the code stored on disk and `0` is "not stated". The fits read every uncertainty as the
expanded uncertainty of a normal distribution at `k = 2`; the code is kept for a later
treatment of other distributions.
"""
const UNCERTAINTY_DISTRIBUTIONS = (:normal, :rectangular, :triangular, :u_shaped)

@assert length(UNCERTAINTY_QUANTITIES) == 5 + MAX_COMPONENTS

"""
    UncertaintyRecord

One row of the [`UncertaintyTable`](@ref) as a value: what `t[i]` returns, what `push!(t, r)`
appends and what iterating the table gives. It is a plain immutable struct (no pointers, 64
bytes), built from the columns when it is read, so reading a row does not allocate and the
table keeps one vector per field, like every table of the package. What a source does not say
is a sentinel, never `nothing`: `NaN` for a number, [`NO_ID`](@ref) for a text of a pool and
`0` for a code.

Fields: `row` and `scope` (the row it is attached to, see [`UNCERTAINTY_SCOPES`](@ref)),
`quantity`, `kind`, `origin`, `side` and `distribution` (codes of
[`UNCERTAINTY_QUANTITIES`](@ref), [`UNCERTAINTY_KINDS`](@ref), [`UNCERTAINTY_ORIGINS`](@ref),
[`UNCERTAINTY_SIDES`](@ref) and [`UNCERTAINTY_DISTRIBUTIONS`](@ref)), `value` (the
uncertainty, the positive side when asymmetric) and `negative` (the negative side, `NaN` when
symmetric), `k` (coverage factor, `NaN` when not stated) and `level` (level of confidence as a
fraction, `NaN` when not stated), `method` (pool `unc_methods`: the enumerated method of
ThermoML, or how the package derived it), `method_text` (pool `method_texts`: the method in
words), `evaluator` (pool `evaluators`), `curve` (pool `method_texts`: the curve of a curve
deviation), `assessment` (the number of the assessment in ThermoML, `0` for none),
`repetitions` (`0` when not stated) and `relative` (the value is a fraction of the value of the
quantity).
"""
struct UncertaintyRecord
    row::Int32
    method::Int32
    method_text::Int32
    evaluator::Int32
    curve::Int32
    assessment::Int16
    repetitions::Int16
    scope::UInt8
    quantity::UInt8
    kind::UInt8
    origin::UInt8
    side::UInt8
    distribution::UInt8
    relative::Bool
    value::Float64
    negative::Float64
    k::Float64
    level::Float64
end

"""
    UncertaintyRecord(; scope, row, quantity, kind, value, k = NaN, level = NaN,
                      origin = :given, negative = NaN, method = NO_ID,
                      method_text = NO_ID, evaluator = NO_ID, curve = NO_ID,
                      assessment = 0, repetitions = 0, relative = false,
                      distribution = :none, side)

A record from names: the codes are given as symbols (`scope = :measurement`,
`kind = :statistical`, ...); `side` is `:asymmetric` when `negative` is given, and an
asymmetric uncertainty may state only one of its sides.
"""
function UncertaintyRecord(;
    scope::Symbol,
    row::Integer,
    quantity::Symbol,
    kind::Symbol,
    value::Real,
    k::Real = NaN,
    level::Real = NaN,
    origin::Symbol = :given,
    negative::Real = NaN,
    method::Integer = NO_ID,
    method_text::Integer = NO_ID,
    evaluator::Integer = NO_ID,
    curve::Integer = NO_ID,
    assessment::Integer = 0,
    repetitions::Integer = 0,
    relative::Bool = false,
    distribution::Symbol = :none,
    side::Symbol = isnan(negative) ? :symmetric : :asymmetric,
)
    return UncertaintyRecord(
        Int32(row),
        Int32(method),
        Int32(method_text),
        Int32(evaluator),
        Int32(curve),
        Int16(assessment),
        Int16(repetitions),
        symbol_code("scope", UNCERTAINTY_SCOPES, scope),
        symbol_code("quantity", UNCERTAINTY_QUANTITIES, quantity),
        symbol_code("kind", UNCERTAINTY_KINDS, kind),
        symbol_code("origin", UNCERTAINTY_ORIGINS, origin),
        symbol_code("side", UNCERTAINTY_SIDES, side),
        distribution === :none ? 0x00 :
        symbol_code("distribution", UNCERTAINTY_DISTRIBUTIONS, distribution),
        relative,
        Float64(value),
        Float64(negative),
        Float64(k),
        Float64(level),
    )
end

"""
    UncertaintyTable()

Uncertainty terms of the quantities of a point, of an experiment, of a condition or of a state,
one row per term: the uncertainty model of ThermoML 4.0 complete (see
[`UNCERTAINTY_KINDS`](@ref)), and the terms the user supplies (see [`set_uncertainty!`](@ref)).
It is sparse: the ThermoML archive states only the expanded uncertainty of the property (kept
in the `unc` columns of the measurements), so a database built from it has no rows.

The table is stored by columns, one vector per field of [`UncertaintyRecord`](@ref), as every
table of the package (a filter reads only the columns it tests); `t[i]` gives row `i` as an
`UncertaintyRecord`, `push!(t, record)` appends one, and iterating gives the records. The rows
are in the order they were added.

- `scope`/`row`: what the row is attached to, see [`UNCERTAINTY_SCOPES`](@ref).
- `quantity`, `kind`, `origin`, `side`, `distribution`: codes, see
  [`UncertaintyRecord`](@ref).
- `value`, `negative`: the uncertainty as stated, in the unit of the quantity (the positive and
  the negative side when asymmetric), so that the standard uncertainty is `value / k`. `k` is
  its coverage factor (`1` for a standard uncertainty) and `level` the level of confidence as a
  fraction; either is `NaN` when the source does not state it. A term the package derives
  always has both.
- `method` (pool `unc_methods`), `method_text`, `curve` (pool `method_texts`), `evaluator` (pool
  `evaluators`), `assessment`, `repetitions`, `relative`: see [`UncertaintyRecord`](@ref).
"""
struct UncertaintyTable
    scope::Vector{UInt8}
    row::Vector{Int32}
    quantity::Vector{UInt8}
    kind::Vector{UInt8}
    origin::Vector{UInt8}
    value::Vector{Float64}
    k::Vector{Float64}
    level::Vector{Float64}
    method::Vector{Int32}
    negative::Vector{Float64}
    side::Vector{UInt8}
    distribution::Vector{UInt8}
    method_text::Vector{Int32}
    evaluator::Vector{Int32}
    curve::Vector{Int32}
    assessment::Vector{Int16}
    repetitions::Vector{Int16}
    relative::Vector{Bool}
end

UncertaintyTable() = UncertaintyTable(
    UInt8[],
    Int32[],
    UInt8[],
    UInt8[],
    UInt8[],
    Float64[],
    Float64[],
    Float64[],
    Int32[],
    Float64[],
    UInt8[],
    UInt8[],
    Int32[],
    Int32[],
    Int32[],
    Int16[],
    Int16[],
    Bool[],
)

Base.length(t::UncertaintyTable) = length(t.row)
Base.size(t::UncertaintyTable) = (length(t),)
Base.eltype(::Type{UncertaintyTable}) = UncertaintyRecord
Base.firstindex(::UncertaintyTable) = 1
Base.lastindex(t::UncertaintyTable) = length(t)
Base.eachindex(t::UncertaintyTable) = Base.OneTo(length(t))

Base.@propagate_inbounds function Base.getindex(t::UncertaintyTable, i::Integer)
    @boundscheck checkbounds(t.row, i)
    @inbounds return UncertaintyRecord(
        t.row[i],
        t.method[i],
        t.method_text[i],
        t.evaluator[i],
        t.curve[i],
        t.assessment[i],
        t.repetitions[i],
        t.scope[i],
        t.quantity[i],
        t.kind[i],
        t.origin[i],
        t.side[i],
        t.distribution[i],
        t.relative[i],
        t.value[i],
        t.negative[i],
        t.k[i],
        t.level[i],
    )
end

function Base.iterate(t::UncertaintyTable, i::Int = 1)
    i > length(t) && return nothing
    return (@inbounds(t[i]), i + 1)
end

# The checks of one row, shared by `push!` and the validation of a dataset.
function check_uncertainty_record(r::UncertaintyRecord)
    (1 <= r.scope <= length(UNCERTAINTY_SCOPES)) ||
        throw(ArgumentError("unknown uncertainty scope code $(r.scope)"))
    (1 <= r.quantity <= length(UNCERTAINTY_QUANTITIES)) ||
        throw(ArgumentError("unknown uncertainty quantity code $(r.quantity)"))
    (1 <= r.kind <= length(UNCERTAINTY_KINDS)) ||
        throw(ArgumentError("unknown uncertainty kind code $(r.kind)"))
    (1 <= r.origin <= length(UNCERTAINTY_ORIGINS)) ||
        throw(ArgumentError("unknown uncertainty origin code $(r.origin)"))
    (1 <= r.side <= length(UNCERTAINTY_SIDES)) ||
        throw(ArgumentError("unknown uncertainty side code $(r.side)"))
    r.distribution <= length(UNCERTAINTY_DISTRIBUTIONS) ||
        throw(ArgumentError("unknown distribution code $(r.distribution)"))
    scope, quantity = UNCERTAINTY_SCOPES[r.scope], UNCERTAINTY_QUANTITIES[r.quantity]
    ((scope === :condition) == (quantity === :condition)) &&
    ((scope === :state) == (quantity === :state)) || throw(
        ArgumentError(
            "an uncertainty of :$quantity cannot be attached to the scope :$scope; " *
            ":condition and :state go with the scope of the same name",
        ),
    )
    deviation = UNCERTAINTY_KINDS[r.kind] === :curve_deviation
    # a deviation from a curve has a sign; an uncertainty does not
    good(x) = isfinite(x) && (deviation || x >= 0)
    ok =
        r.side == 0x02 ?
        (isnan(r.value) || good(r.value)) &&
        (isnan(r.negative) || good(r.negative)) &&
        (good(r.value) || good(r.negative)) : good(r.value) && isnan(r.negative)
    ok || throw(
        ArgumentError(
            "an uncertainty must be finite and not negative (a symmetric one has no " *
            "negative side), got $(r.value)" *
            (isnan(r.negative) ? "" : " and $(r.negative)"),
        ),
    )
    isnan(r.k) ||
        (isfinite(r.k) && r.k > 0) ||
        throw(ArgumentError("the coverage factor must be finite and positive, got $(r.k)"))
    isnan(r.level) ||
        0 < r.level < 1 ||
        throw(
            ArgumentError(
                "the level of confidence is a fraction in (0, 1), got $(r.level)",
            ),
        )
    r.assessment >= 0 && r.repetitions >= 0 || throw(
        ArgumentError("an assessment number and a count of repetitions are not negative"),
    )
    return nothing
end

function Base.push!(t::UncertaintyTable, r::UncertaintyRecord)
    check_uncertainty_record(r)
    push!(t.scope, r.scope)
    push!(t.row, r.row)
    push!(t.quantity, r.quantity)
    push!(t.kind, r.kind)
    push!(t.origin, r.origin)
    push!(t.value, r.value)
    push!(t.k, r.k)
    push!(t.level, r.level)
    push!(t.method, r.method)
    push!(t.negative, r.negative)
    push!(t.side, r.side)
    push!(t.distribution, r.distribution)
    push!(t.method_text, r.method_text)
    push!(t.evaluator, r.evaluator)
    push!(t.curve, r.curve)
    push!(t.assessment, r.assessment)
    push!(t.repetitions, r.repetitions)
    push!(t.relative, r.relative)
    return t
end

function symbol_code(name::AbstractString, options::Tuple, given::Symbol)
    code = findfirst(==(given), options)
    code === nothing && throw(ArgumentError("$name must be one of $(options), got :$given"))
    return UInt8(code)
end

"""
    add_uncertainty!(t::UncertaintyTable; scope, row, quantity, kind, value, k,
                     level = NaN, method = NO_ID, origin = :given, kwargs...)

Append one term (see [`UncertaintyTable`](@ref); the other fields of
[`UncertaintyRecord`](@ref) are keywords too) and return its position. This is the raw
insertion; [`set_uncertainty!`](@ref) also derives the missing combined and expanded terms.
"""
function add_uncertainty!(t::UncertaintyTable; kwargs...)
    push!(t, UncertaintyRecord(; kwargs...))
    return length(t.row)
end

# ----------------------------------------------------------------------------------
# Equations (ThermoML `Equation`: a correlation of the data of an experiment)
# ----------------------------------------------------------------------------------

"""
What a row of [`EquationTermTable`](@ref) is; the position is the code stored on disk: a
`:property`, a `:constraint` or a `:variable` of the experiment that the equation takes
(ThermoML `EqProperty`, `EqConstraint`, `EqVariable`), a fitted `:parameter` (`EqParameter`) or a
`:constant` (`EqConstant`).
"""
const EQUATION_ROLES = (:property, :constraint, :variable, :parameter, :constant)

"""
    EquationTable()

The equations that a source gives for the data of an experiment (ThermoML `Equation`, sparse):
`experiment` is the row of the experiment, `name` (pool `method_texts`) the name of the equation,
one of the standard names of ThermoML (`"ThermoML.Antoine.VaporPressure"`, ...) when `standard`,
and `url` (the same pool) the `urlMathSource` where the equation is defined. Its symbols and
numbers are in [`EquationTermTable`](@ref), and the covariances of its parameters in
[`EquationCovarianceTable`](@ref).
"""
struct EquationTable
    experiment::Vector{Int32}
    name::Vector{Int32}
    standard::Vector{Bool}
    url::Vector{Int32}
end

EquationTable() = EquationTable(Int32[], Int32[], Bool[], Int32[])

Base.length(t::EquationTable) = length(t.experiment)

"""
    EquationTermTable()

The symbols of the equations of [`EquationTable`](@ref), one row per symbol: `equation` is the
row of the equation and `role` its index in [`EQUATION_ROLES`](@ref). The texts are in the pool
`condition_labels`: `symbol` (`sEqSymbol`, `sEqParSymbol`, `sEqConstantSymbol`), `target` (what a
property, constraint or variable symbol stands for: the name with the unit of the property,
`"Mass density, kg/m3"`, or of the condition, `"Temperature, K"`), `indices` (the indices of the
symbol, `"1"` or `"2,1"`) and `unit` (`sOtherPropUnit`...); `NO_ID` for none. `component` is the
compound that a composition stands for (`NO_ID` otherwise). `number` is the
number of a parameter (`nEqParNumber`, which the covariances name; 0 for none); `value` and
`digits` are those of a parameter or a constant (`NaN` and `NO_DIGITS` otherwise); `low` and
`high` the range of a property, constraint or variable (`NaN` when not given).
"""
struct EquationTermTable
    equation::Vector{Int32}
    role::Vector{UInt8}
    number::Vector{Int32}
    symbol::Vector{Int32}
    target::Vector{Int32}
    component::Vector{Int32}
    indices::Vector{Int32}
    unit::Vector{Int32}
    value::Vector{Float64}
    digits::Vector{UInt8}
    low::Vector{Float64}
    high::Vector{Float64}
end

EquationTermTable() = EquationTermTable(
    Int32[],
    UInt8[],
    Int32[],
    Int32[],
    Int32[],
    Int32[],
    Int32[],
    Int32[],
    Float64[],
    UInt8[],
    Float64[],
    Float64[],
)

Base.length(t::EquationTermTable) = length(t.equation)

"""
    EquationCovarianceTable()

The covariances of the parameters of the equations (ThermoML `Covariance`): `equation`, the
numbers `first` and `second` of the two parameters (`nEqParNumber`), the `value` and its level of
confidence `level` as a fraction (`NaN` when not given; ThermoML gives one level for all the
covariances of an equation).
"""
struct EquationCovarianceTable
    equation::Vector{Int32}
    first::Vector{Int32}
    second::Vector{Int32}
    value::Vector{Float64}
    level::Vector{Float64}
end

EquationCovarianceTable() =
    EquationCovarianceTable(Int32[], Int32[], Int32[], Float64[], Float64[])

Base.length(t::EquationCovarianceTable) = length(t.equation)

function equation_role_code(role::Symbol)
    code = findfirst(==(role), EQUATION_ROLES)
    code === nothing &&
        throw(ArgumentError("the role of a symbol is one of $(EQUATION_ROLES), got :$role"))
    return UInt8(code)
end

"Add an equation of the experiment `experiment` to `t`; returns its row."
function add_equation!(
    t::EquationTable;
    experiment::Integer,
    name::Integer,
    standard::Bool = false,
    url::Integer = NO_ID,
)
    push!(t.experiment, Int32(experiment))
    push!(t.name, Int32(name))
    push!(t.standard, standard)
    push!(t.url, Int32(url))
    return length(t.experiment)
end

"Add a symbol of the equation `equation` to `t` (see [`EquationTermTable`](@ref)); returns its row."
function add_equation_term!(
    t::EquationTermTable;
    equation::Integer,
    role::Integer,
    symbol::Integer,
    number::Integer = 0,
    target::Integer = NO_ID,
    component::Integer = NO_ID,
    index::Integer = NO_ID,
    unit::Integer = NO_ID,
    value::Real = NaN,
    digits::Integer = NO_DIGITS,
    low::Real = NaN,
    high::Real = NaN,
)
    push!(t.equation, Int32(equation))
    push!(t.role, UInt8(role))
    push!(t.number, Int32(number))
    push!(t.symbol, Int32(symbol))
    push!(t.target, Int32(target))
    push!(t.component, Int32(component))
    push!(t.indices, Int32(index))
    push!(t.unit, Int32(unit))
    push!(t.value, Float64(value))
    push!(t.digits, UInt8(digits))
    push!(t.low, Float64(low))
    push!(t.high, Float64(high))
    return length(t.equation)
end

"Add a covariance of two parameters of the equation `equation` to `t`; returns its row."
function add_equation_covariance!(
    t::EquationCovarianceTable;
    equation::Integer,
    first::Integer,
    second::Integer,
    value::Real,
    level::Real = NaN,
)
    push!(t.equation, Int32(equation))
    push!(t.first, Int32(first))
    push!(t.second, Int32(second))
    push!(t.value, Float64(value))
    push!(t.level, Float64(level))
    return length(t.equation)
end
