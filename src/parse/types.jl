# Plain-data intermediate representation of one ThermoML article. Parsing produces these
# without touching shared state, so it can run on any thread; merging them into the
# global `Dataset` (which interns strings and deduplicates) is a separate, sequential step.

"A value an extra field can hold."
const ExtraValue = Union{String,Float64}
const ExtraPairs = Vector{Pair{String,ExtraValue}}

"One purification step of a sample; amounts are fractions, `NaN` when not stated."
struct ParsedPurityStep
    step::Int
    mass::Float64
    mole::Float64
    volume::Float64
    unknown::Float64        # purity without a stated basis
    digits::NTuple{8,UInt8} # significant digits, in the order of `PURITY_DIGIT_FIELDS`
    water_mass::Float64
    water_mole::Float64
    halide_mass::Float64
    halide_mole::Float64
    analysis::Vector{String}
    analysis_text::String
    purification::Vector{String}
    purification_text::String
end

struct ParsedSample
    number::Int             # number local to the article, within the compound
    origin::String          # eSource
    status::String          # eStatus
    steps::Vector{ParsedPurityStep}
end

"""
A field of a kind of compound (see `CompoundKindTable`): the code of the field, its number or
its text, and for a part of a mixture the number local to the article of the compound of the part
(`0` otherwise).
"""
struct ParsedKindField
    field::UInt8
    value::Float64
    text::String
    org::Int
end

struct ParsedCompound
    org_num::Int            # number local to the article
    inchikey::String
    inchi::String
    formula::String
    names::Vector{String}
    samples::Vector{ParsedSample}
    cas::Int64              # CAS registry number, 0 for none
    pubchem::Int64          # PubChem CID, 0 for none
    smiles::String          # the SMILES, several joined by "; "
    iupac::String
    cas_name::String
    kinds::Vector{ParsedKindField}
end

ParsedCompound(org_num, inchikey, inchi, formula, names, samples) = ParsedCompound(
    org_num,
    inchikey,
    inchi,
    formula,
    names,
    samples,
    Int64(0),
    Int64(0),
    "",
    "",
    "",
    ParsedKindField[],
)

"""
A condition with no column of its own (see `ConditionTable`): `group` is the element of the
schema that names its kind, `label` the exact name with its unit, `org` the component of
the article it refers to (`0` for the whole system).
"""
struct ParsedCondition
    group::String
    label::String
    value::Float64
    digits::UInt8
    phase::String
    org::Int
    phase_org::Int      # component the phase is stated for, `0` for none
    detail::String      # crystal lattice or description of the phase, "" for none
    bio::String         # state of a biomaterial, "" for none
end

ParsedCondition(group, label, value, digits, phase, org, phase_org) =
    ParsedCondition(group, label, value, digits, phase, org, phase_org, "", "")

"""
A phase of the system and the components of the article it is stated for (may be empty),
with its crystal lattice or description and the state of a biomaterial ("" for none).
"""
struct ParsedPhase
    phase::String
    orgs::Vector{Int}
    detail::String
    bio::String
end

ParsedPhase(phase, orgs) = ParsedPhase(phase, orgs, "", "")

"""
How the source evaluated one kind of uncertainty of a property or of a variable (the elements
`CombinedUncertainty`, `PropUncertainty`/`VarUncertainty`, `PropRepeatability`/
`VarRepeatability`, `PropDeviceSpec`/`VarDeviceSpec` and `CurveDev` of the definition): what
every value of that kind shares. `kind` is `:combined`, `:assessment`, `:statistical`,
`:device` or `:curve_deviation`; a field the source leaves out is `""`, `0` or `NaN`.
"""
struct UncertaintyDefinition
    kind::Symbol
    assessment::Int
    evaluator::String
    method::String          # the enumerated method of the schema
    method_text::String     # the method in words
    curve::String           # the curve of a curve deviation
    k::Float64
    level::Float64          # as a fraction
end

"""
One uncertainty of a point, of a constraint or of a block of a property, as the source states
it (see `UncertaintyRecord`). `target` says what it is about: `:property`, `:temperature`,
`:pressure`, `:composition` (component slot `index`), `:condition` (the `index`-th entry of the
conditions of the point), `:constraint` (the `index`-th constraint of the experiment) or
`:block` (the points of the `index`-th property).
"""
struct ParsedUncertainty
    target::Symbol
    index::Int
    kind::Symbol
    value::Float64
    negative::Float64       # the negative side of an asymmetric uncertainty, NaN otherwise
    asymmetric::Bool
    k::Float64
    level::Float64
    method::String
    method_text::String
    evaluator::String
    curve::String
    assessment::Int
    repetitions::Int
    relative::Bool
end

struct ParsedProperty
    number::Int
    label::String           # without unit; presentation qualifiers are appended
    unit::String            # native unit, "" when dimensionless
    group::String
    method::String
    method_text::Bool       # the method is free text (`sMethodName`), not an enumerated name
    phase::String
    level::Float64          # level of confidence as a fraction, NaN when not given
    coverage::Float64       # coverage factor, NaN when not given
    unc_method::String      # how the uncertainty was evaluated, "" when not given
    evaluator::String       # who evaluated the uncertainty, "" when not given
    assessment::Float64     # assessment number of the uncertainty, NaN when not given
    extras::ExtraPairs      # constant for every point of this property
    solvent_orgs::Vector{Int}           # components of the solvent, as numbered in the article
    phase_orgs::Vector{Int}             # components the phase of the property is stated for
    reference_phase_orgs::Vector{Int}   # the same for the reference phase
    uncertainty_definitions::Vector{UncertaintyDefinition}
end

struct ParsedMeasurement
    property::Int32         # position in `ParsedExperiment.properties`
    value::Float64
    unc::Float64
    temperature::Float64
    pressure::Float64
    composition::NTuple{MAX_COMPONENTS,Float64}
    digits::UInt8           # significant digits of value, temperature and pressure
    temperature_digits::UInt8
    pressure_digits::UInt8
    composition_digits::NTuple{MAX_COMPONENTS,UInt8}
    conditions::Union{Nothing,Vector{ParsedCondition}}   # variables without a column
    uncertainties::Union{Nothing,Vector{ParsedUncertainty}}   # of the point, beyond `unc`
    limit::UInt8            # `value` is a value (0), an upper (1) or a lower (2) limit
end

"""
A symbol of an equation (see `EquationTermTable`): its `role` (`:property`, `:constraint`,
`:variable`, `:parameter` or `:constant`), what a property, constraint or variable stands for
(`target`, the name with the unit as the source writes it, and `org`, the local number of its
compound, 0 for none) and the numbers of a parameter or a constant.
"""
struct ParsedEquationTerm
    role::Symbol
    number::Int
    symbol::String
    target::String
    org::Int
    index::String
    unit::String
    value::Float64
    digits::UInt8
    low::Float64
    high::Float64
end

"""
An equation that the source gives for the data of an experiment (ThermoML `Equation`): its
name, whether that is a standard name of ThermoML, the `urlMathSource`, its symbols and the
covariances `(first, second, value, level)` of its parameters.
"""
struct ParsedEquation
    name::String
    standard::Bool
    url::String
    terms::Vector{ParsedEquationTerm}
    covariances::Vector{NTuple{4,Float64}}
end

struct ParsedExperiment
    number::Int
    orgnums::Vector{Int}    # components, in the order of the article
    kinds::Vector{String}   # composition kind per component, "" when not given
    samples::Vector{Int}    # sample number per component, 0 when not given
    purpose::String         # eExpPurpose, "" when not given
    properties::Vector{ParsedProperty}
    measurements::Vector{ParsedMeasurement}
    extras::ExtraPairs
    constraints::Vector{ParsedCondition}   # every constraint of the experiment
    phases::Vector{ParsedPhase}
    uncertainties::Vector{ParsedUncertainty}   # of the constraints and of the blocks
    equations::Vector{ParsedEquation}
end

ParsedExperiment(
    number,
    orgnums,
    kinds,
    samples,
    purpose,
    properties,
    measurements,
    extras,
    constraints,
    phases,
    uncertainties,
) = ParsedExperiment(
    number,
    orgnums,
    kinds,
    samples,
    purpose,
    properties,
    measurements,
    extras,
    constraints,
    phases,
    uncertainties,
    ParsedEquation[],
)

struct ParsedArticle
    path::String
    doi::String
    title::String
    journal::String
    year::Int
    volume::String
    pages::String
    authors::Vector{String}
    version::Tuple{Int,Int} # of the ThermoML file, (0, 0) when it does not say
    extras::ExtraPairs
    compounds::Vector{ParsedCompound}
    experiments::Vector{ParsedExperiment}
    reaction_blocks::Int    # ReactionData blocks, not supported yet
    skipped::Vector{String} # experiments dropped while parsing, with the reason
    error::String           # "" when the article parsed
end

function failed_article(path::AbstractString, message::AbstractString)
    return ParsedArticle(
        path,
        "",
        "",
        "",
        0,
        "",
        "",
        String[],
        (0, 0),
        ExtraPairs(),
        ParsedCompound[],
        ParsedExperiment[],
        0,
        String[],
        message,
    )
end
