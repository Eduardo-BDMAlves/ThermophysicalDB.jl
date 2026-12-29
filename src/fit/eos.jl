# The registry of the properties that a family of models can calculate, and the model of an
# equation of state of Clapeyron.jl. The core does not depend on Clapeyron: the type is here, and
# the extension `ThermophysicalDBClapeyronExt` (loaded with `using Clapeyron`) adds its constructors
# and its methods of `evaluate`, `evaluate!` and `model_args`.

"""
    PropertySpec

How a family of models calculates one property: the `name` of the property as the archive writes
it, the conditions `args` that it takes (see [`model_args`](@ref)), the function `f(model, args...;
phase)` that gives the value in SI (`f(model, args...)` when `phased` is false, for the properties
of a saturation state, which have no phase), and the SI `unit` as text. Registered with
[`register_property!`](@ref).
"""
struct PropertySpec{F}
    name::String
    args::Tuple{Vararg{Symbol}}
    f::F
    phased::Bool
    unit::String
end

# family => (property name => spec). The extension of a family fills its part when it loads.
const PROPERTY_REGISTRY = Dict{Symbol,Dict{String,PropertySpec}}()

"""
    register_property!(family, name, f; args = (:pressure, :temperature), phased = args == (:pressure, :temperature), unit = "")

Teach the models of `family` (`:clapeyron`) to calculate the property `name` with
`f(model, args...; phase)`, which returns the value in SI. Registering again replaces the earlier
entry, so a package or a script can add a property that the extension does not have (or correct
one). [`registered_properties`](@ref) lists them.
"""
function register_property!(
    family::Symbol,
    name::AbstractString,
    f;
    args::Tuple{Vararg{Symbol}} = DEFAULT_MODEL_ARGS,
    phased::Bool = args == DEFAULT_MODEL_ARGS,
    unit::AbstractString = "",
)
    spec = PropertySpec(String(name), args, f, phased, String(unit))
    get!(() -> Dict{String,PropertySpec}(), PROPERTY_REGISTRY, family)[spec.name] = spec
    return spec
end

# A property that is a combination of other properties of the family, evaluated at the same
# conditions and phase.
struct DerivedFunction{S<:Tuple,P<:Tuple,C}
    specs::S
    picks::P
    combine::C
end

function (d::DerivedFunction)(model, conditions...; phase = :stable)
    values = map(d.specs, d.picks) do spec, idx
        c = map(i -> conditions[i], idx)
        spec.phased ? spec.f(model, c...; phase) : spec.f(model, c...)
    end
    return d.combine(values...)
end

"""
    register_derived!(family, name, dependencies, combine; args = (:pressure, :temperature), unit = "")

Register a property that is composed of others: its value is `combine(values...)`, where `values`
are those of the registered properties `dependencies` (names) at the same conditions and phase.
Every dependency takes some of the conditions `args` (the molar mass takes none). So a property
is written once for every family of models: the volumetric heat capacity is the molar one times
the amount density, the specific volume is the inverse of the mass density.
"""
function register_derived!(
    family::Symbol,
    name::AbstractString,
    dependencies,
    combine;
    args::Tuple{Vararg{Symbol}} = DEFAULT_MODEL_ARGS,
    unit::AbstractString = "",
)
    specs = map(d -> property_spec(family, d), Tuple(dependencies))
    for spec in specs
        all(in(args), spec.args) || throw(
            ArgumentError(
                "$(repr(spec.name)) takes the conditions $(spec.args), which $(repr(name)) $(args) does not have",
            ),
        )
    end
    picks = map(spec -> map(a -> findfirst(==(a), args)::Int, spec.args), specs)
    return register_property!(
        family,
        name,
        DerivedFunction(specs, picks, combine);
        args,
        phased = any(spec -> spec.phased, specs),
        unit,
    )
end

"""
    registered_properties(family) -> Vector{String}

The names of the properties that the models of `family` calculate, sorted.
"""
registered_properties(family::Symbol) =
    sort!(collect(keys(get(PROPERTY_REGISTRY, family, ()))))

"""
    property_spec(family, name) -> PropertySpec

The [`PropertySpec`](@ref) of the property `name` of `family`; an `ArgumentError` that lists the
registered names when there is none.
"""
function property_spec(family::Symbol, name::AbstractString)
    table = get(PROPERTY_REGISTRY, family, nothing)
    spec = table === nothing ? nothing : get(table, name, nothing)
    spec === nothing && throw(
        ArgumentError(
            "the models of $family give no value of $(repr(name)); they give: $(join(registered_properties(family), ", "))",
        ),
    )
    return spec
end

"""
    component_molar_mass(name; database = nothing, online = true) -> Float64

The molar mass in kg/mol (SI) of the compound `name` (a name, a CAS number, an InChIKey, a
SMILES, ... as [`lookup_compounds`](@ref) takes it), from the compound database of the package
([`compound_database`](@ref)), which comes from PubChem. With `online = true` a compound that the
database does not have is asked of PubChem (and kept in the database for the next time). It is
what [`ClapeyronModel`](@ref) uses as the molar mass of its components, so that the mass
densities and the specific heat capacities of a fit have the molar mass of the substance of the
data and not the one that an equation of state carries in its parameter files.

```julia
component_molar_mass("toluene")        # 0.09214 (kg/mol)
```

The compounds that PubChem gives for the text are compared. When they have different molar masses, it is that of
the compound with the text as its main name or, if none has it, as its IUPAC name. If that does not decide, it is an
error that lists them, and the text has to be more specific.
"""
function component_molar_mass(
    name::AbstractString;
    database::Union{Nothing,CompoundDB} = nothing,
    online::Bool = true,
)
    db = database === nothing ? compound_database() : database
    found = lookup_compounds(db, name; online, choose = :all)
    exact = findall(k -> k ∉ (:contains, :similar), found.match)
    isempty(exact) && throw(
        ArgumentError(
            "no compound is called $(repr(name)) in the compound database" *
            (online ? " or in PubChem" : "") *
            "; give the molar mass yourself (`molar_mass = 0.09214`, in kg/mol) or use the one of the equation (`molar_mass = :clapeyron`)",
        ),
    )
    masses = values_by_main_name(db, found, exact, name) do rows
        unique(m -> round(m; sigdigits = 6), found.molar_mass[rows])
    end
    length(masses) == 1 || throw(
        ArgumentError(
            "$(repr(name)) is more than one compound with different molar masses ($(join(round.(masses; sigdigits = 6), ", ")) g/mol); search by CAS number or InChIKey",
        ),
    )
    return masses[1] / 1000
end

"""
    ClapeyronModel(constructor, components; molar_mass = :pubchem, database = nothing, kwargs...)
    ClapeyronModel(model; molar_mass = :pubchem, database = nothing)

A model of [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl) for the fits and the
figures. `constructor` is the type of the equation (`PCSAFT`, `SAFTVRMie`, `PR`, `SRK`, `GERG2008`,
...) and `components` the names (or the groups) that it takes; `kwargs` go to the constructor of
Clapeyron (`userlocations`, `idealmodel`, `alpha`, ...). `ClapeyronModel(model)` wraps a model
that was already built. It is an [`AbstractModel`](@ref): it works in SI and gives the properties
that [`registered_properties`](@ref)`(:clapeyron)` lists, with the phase of the point.

`molar_mass` is where the molar mass of the components comes from, which turns the molar
quantities of the equation into mass densities, specific volumes and specific heat capacities:
`:pubchem` (the default) takes it from the compound database of the package with
[`component_molar_mass`](@ref) (`database` is another [`compound_database`](@ref)), `:clapeyron`
keeps the one of the parameter files of Clapeyron, and a number (kg/mol) or a vector of numbers
(one per component) gives it. The value is stored in the parameters of the equation, so that the
fit, the figures and the backend of Clapeyron all use the same one. The same substance can have
slightly different molar masses in the files of an equation of state (a rounded atomic mass, for
instance), which is a systematic offset in a mass density.

The constructors and the methods of this type are added when Clapeyron is loaded
(`using Clapeyron`).
"""
struct ClapeyronModel{M,C,O<:NamedTuple} <: AbstractModel
    model::M
    constructor::C
    components::Vector{String}
    options::O
end

function Base.show(io::IO, m::ClapeyronModel)
    print(io, "ClapeyronModel(", nameof(typeof(m.model)), ", ", m.components, ")")
end

model_components(m::ClapeyronModel) = m.components

"""
    PairParameter

A parameter of a pair of components of a [`ClapeyronModel`](@ref) of a mixture, as a
[`FitProblem`](@ref) fits it: `name` in the [`ParameterSpace`](@ref) (`:k12`, see
[`pair_parameter`](@ref)), `alias` the kind (`:k`, `:l`, or the name of a pair parameter of the
equation, such as `:epsilon`), `i` and `j` the components (in the order of the model), `rule` how
the value is set (`:upstream`, the `set_k!` and `set_l!` of Clapeyron; `:combining`, the factor
`1 - k` on the value of the combining rule of the equation; `:value`, the value itself;
`:reciprocal`, the value at `(i, j)` and its inverse at `(j, i)`, the `beta` of a multifluid model;
`:departure`, the factor `F` inside the departure function of the pair of a multifluid model;
`:entry`, the only value of `A12` or `A21` of Margules and van Laar) and
`path` the place of the matrix of the parameter in the model (`[:params, :epsilon]`), empty for
`:upstream`. `symmetric` sets the entry `(j, i)` too.
"""
struct PairParameter
    name::Symbol
    alias::Symbol
    i::Int
    j::Int
    rule::Symbol
    path::Vector{Symbol}
    symmetric::Bool
end

"""
    pair_parameter(model, kind, a, b) -> Symbol

The name of the parameter `kind` (`:k`, `:l`, or a pair parameter of the equation such as
`:epsilon`) of the components `a` and `b` (names, as in the model, or their positions) of a
[`ClapeyronModel`](@ref) of a mixture, as [`FitProblem`](@ref) and [`default_parameters`](@ref)
name it: `:k12` is the `k` of the first and the second component (`:k_1_12` past nine
components). The order of `a` and `b` matters only for a parameter that is not symmetric
(the parameters of an activity model).

```julia
m = ClapeyronModel(PR, ["carbon dioxide", "methane"])
pair_parameter(m, :k, "carbon dioxide", "methane")      # :k12
```
"""
function pair_parameter(model::ClapeyronModel, kind::Symbol, a, b)
    i, j = component_position(model, a), component_position(model, b)
    i == j && throw(ArgumentError("a pair parameter is of two different components"))
    return pair_name(kind, i, j, length(model.components))
end

pair_name(kind::Symbol, i::Integer, j::Integer, n::Integer) =
    n <= 9 ? Symbol(kind, i, j) : Symbol(kind, '_', i, '_', j)

function component_position(model::ClapeyronModel, c::Integer)
    1 <= c <= length(model.components) ||
        throw(ArgumentError("the model has $(length(model.components)) components, not $c"))
    return Int(c)
end

function component_position(model::ClapeyronModel, c::AbstractString)
    k = findfirst(==(c), model.components)
    k === nothing && throw(
        ArgumentError(
            "$(repr(c)) is not a component of the model; it has $(join(repr.(model.components), ", "))",
        ),
    )
    return k
end

# The kind and the components of the name of a pair parameter (`:k12`, `:epsilon_2_10`), or
# `nothing` when the name is not one.
function parse_pair_name(name::Symbol, n::Integer)
    s = String(name)
    m =
        n <= 9 ? match(r"^([A-Za-z][A-Za-z0-9_]*?)([1-9])([1-9])$", s) :
        match(r"^([A-Za-z][A-Za-z0-9_]*?)_([0-9]+)_([0-9]+)$", s)
    m === nothing && return nothing
    # Every group of the patterns takes part in a match, so none of the captures is `nothing`.
    kind, a, b = (m.captures[k]::SubString{String} for k = 1:3)
    i, j = parse(Int, a), parse(Int, b)
    (i == j || !(1 <= i <= n) || !(1 <= j <= n)) && return nothing
    return Symbol(kind), i, j
end

"""
    OwnParameter

A parameter of one component that the package sets in a [`ClapeyronModel`](@ref) by itself: `param`
in the parameters of the submodel at `path` (empty for the equation itself), at the component `i`,
as the number of the fit times `factor`. An association parameter sets the sites of the component
with itself.
"""
struct OwnParameter
    path::Vector{Symbol}
    param::Symbol
    i::Int
    factor::Float64
end

"""
    ClapeyronRecipe

The function that a [`FitProblem`](@ref) of a [`ClapeyronModel`](@ref) uses to build the model
from the parameters: it takes the `template` model, sets the fitted parameters of the equation on
a copy (with the element type of the parameters, so that it is differentiated with dual numbers)
and returns a new [`ClapeyronModel`](@ref). `estimation` is the description of the parameters
that Clapeyron's own estimation uses (`EstimationModel`), and `names` their names in the
[`ParameterSpace`](@ref). It is made by `FitProblem(data, model, parameters)`; the method that
calls it is added by the extension of Clapeyron.
"""
struct ClapeyronRecipe{T<:ClapeyronModel,E}
    template::T
    estimation::E
    names::Tuple{Vararg{Symbol}}
    # The parameters that sit in a submodel (the acentric factor of the alpha function, the
    # critical volume of the translation), which Clapeyron's estimation cannot reach: each is
    # the name of the parameter with its place in the model. The parameters of the components of a
    # mixture are here too. They come last in `names`.
    own::Vector{Pair{Symbol,OwnParameter}}
    # The parameters of pairs of components of a mixture (see `PairParameter`), before `own` in
    # `names`.
    pairs::Vector{PairParameter}
    # The `k` and `l` of the template, set again when a parameter of a component changes: Clapeyron
    # calculates the cross terms from the components without them.
    kept::Vector{Tuple{PairParameter,Float64}}
    # The last solution of each bubble and dew point of a fit, the start of the next one (`keep_starts!`).
    starts::Dict{Any,Any}
end

ClapeyronRecipe(template, estimation, names, own, pairs, kept) =
    ClapeyronRecipe(template, estimation, names, own, pairs, kept, Dict{Any,Any}())

ClapeyronRecipe(template, estimation, names) =
    ClapeyronRecipe(template, estimation, names, Pair{Symbol,OwnParameter}[])

ClapeyronRecipe(template, estimation, names, own) =
    ClapeyronRecipe(template, estimation, names, own, PairParameter[])

ClapeyronRecipe(template, estimation, names, own, pairs) =
    ClapeyronRecipe(template, estimation, names, own, pairs, Tuple{PairParameter,Float64}[])

Base.show(io::IO, r::ClapeyronRecipe) =
    print(io, "ClapeyronRecipe(", r.template, ", ", r.names, ")")

"""
    differentiation_hint(build) -> Symbol

The automatic differentiation that the function `build` of a [`FitProblem`](@ref) can go
through: `:forward` (dual numbers of ForwardDiff, the default) or `:finite` when the model cannot
carry dual numbers (a part of it has parameters of a fixed `Float64` type and no twin): such a fit
takes solvers without derivatives. The `:optimization` backend reads it when `ad = :auto`.
"""
differentiation_hint(build) = :forward

# Whether the critical point is data of the default fit of `model` ([`fit_plan`](@ref),
# `critical_point = :auto`): not for the SAFT equations and the CPA of the extension of Clapeyron.
fits_critical_point(model) = true

"""
    default_parameters(model; critical = nothing, free_critical = false, spread = 3.0, free = (), pairs = nothing)

The parameters to fit of an equation of state, as a `NamedTuple` `(; parameters, fixed)` to give
to `FitProblem(data, model, parameters; fixed)`; the methods are added by the extension of
Clapeyron for each family of equations:

  - SAFT (PC-SAFT, SAFT-VR Mie, ...): the segment number, the diameter (in angstrom), the energy
    and, when the substance associates, the association energy and volume; `critical` is not a
    parameter of these equations, give the critical point to the fit as data instead.
  - CPA: `a`, `b`, `c1` and the association parameters of the substance; `Tc` of the alpha
    function is fixed at the critical temperature of `critical`.
  - Cubic (PR, SRK, ...): `Tc` and `Pc`, fixed at the values of `critical` when it is given (the
    equation is built on them), and the acentric factor of the alpha function and, when the
    equation has a Peneloux translation, the critical volume that sets its shift. The last two are
    set by this package and not by Clapeyron (see `FitProblem`). An alpha function with parameters of its own (Twu, Mathias-Copeman, ...)
    gives those (`alpha_M`, `alpha_N`, ...) and a translation with a shift of its own
    `translation_v_shift`, which is fitted by default with `ConstantTranslation`.

An equation whose only parameters are the critical constants (`vdW`, `RK`, `LKP`) has them free, within the bounds.
The virial equations `AbbottVirial` and `TsonopoulosVirial` give the critical constants and the acentric factor of each
component, also in a mixture, whose cross terms follow from them.

The parameters of the ideal gas are not fitted by default: [`parameter_catalogue`](@ref) has every
parameter that a model can fit, with its bounds.

`critical` is a [`CriticalConstants`](@ref) (from [`critical_constants`](@ref)); with
`free_critical = true` the critical constants start at its values but are fitted. `spread` is the
width of the bounds around the initial value (`3.0` is from a quarter of it to four times it; a
parameter that can change sign goes three times its size to each side).
`free` names parameters that are fixed by default (`:Tc`, `:Pc`, `:acentricfactor`) and that the
fit may change.

A model of a mixture gives the parameters of its pairs instead (see [`pair_parameter`](@ref)), at
the values that the model has: the `k` of every pair, or for a multifluid model (GERG-2008,
EOS-CG-2021) the four parameters of its reducing functions, `beta_T`, `gamma_T`, `beta_v` and
`gamma_v`, bounded to ``[0.25, 4]``. An activity model, alone or inside the mixing rule of a cubic
(Huron-Vidal, MHV1, Wong-Sandler, ...), gives its own parameters in both orders of each pair: `a12`,
`a21`, `b12`, `b21` of NRTL, `g` of Wilson, `a` of UNIQUAC, `A` of Margules and van Laar (whose bounds keep the sign of the start, positive for
a pair without values: give negative ones for negative deviations from ideality). `pairs` names the kinds (`pairs = (:k, :l)`,
`pairs = (:beta_T, :gamma_T)`, `pairs = :F` for the factor of the departure function of the
pairs that have one).

A model that is not an equation of state of Clapeyron has no presets: the call raises an
`ArgumentError`, and the parameters of each model are given to [`compare_fits`](@ref) instead.
"""
function default_parameters(model; kwargs...)
    throw(
        ArgumentError(
            "there are no default parameters for a model of type $(typeof(model)); " *
            "they exist for the equations of state of Clapeyron (load Clapeyron.jl and wrap " *
            "the model with `ClapeyronModel`), otherwise give `parameters` to the comparison",
        ),
    )
end

"""
    with_vle(model::ClapeyronModel, mode::Symbol) -> ClapeyronModel

The same model, with the bubble and dew points of a fit (the points whose measured value is known,
see [`evaluate_near!`](@ref)) evaluated by `mode`:

  - `:solve` (the default): each point is solved, from the measured value.
  - `:measured`: from the fugacities at the measured state, without a search of the pressure or
    the temperature. For a bubble pressure, the fugacity coefficients of the liquid at the
    measured temperature and pressure, a few successive substitutions for the composition of the
    vapour at the same pressure, and the pressure ``p \\sum_i x_i K_i`` at which the fugacities
    would be equal, repeated three times at that pressure; a dew point is the same with the
    phases swapped, and a bubble or dew temperature comes from the pressures at the measured
    temperature and next to it (``\\ln p`` linear in ``1/T``). It only solves volumes at a fixed
    pressure and temperature: it costs a small fraction of a solved point and fails only where a
    phase does not exist (a point whose two phases have the same volume has no value). Close to
    the solved value where the model describes the point, it is an approximation away from it.

[`fit_pairs`](@ref) searches with `:measured` and polishes with `:solve`. Without a measured
value (an [`evaluate`](@ref) of the model) the points are always solved.
"""
function with_vle end

"""
    fit_pairs(problem; optimizer = :robust, grid = 7, maxiters = 200, polish = 30,
              search_penalty = 100.0, kwargs...) -> FitResult

Fit the pair parameters of a [`ClapeyronModel`](@ref) of a mixture (a [`FitProblem`](@ref) of
pair parameters) in two stages, so that a pair without a good start is fitted in seconds:

 1. A search with the bubble and dew points taken from the fugacities at the measured state
    ([`with_vle`](@ref) `:measured`), which costs milliseconds per evaluation of the loss: the
    loss at the start of the problem and on a grid of `grid` values of each free parameter
    within its bounds (`grid^n` points for `n ≤ 3`, else `grid^3` points of a Halton sequence),
    then `optimizer` from the best of them, with at most `maxiters` evaluations. A point without
    a value at the measured state is one whose phase does not exist there, so it counts as at
    least `search_penalty` percent: with the low `penalty` that a solved fit needs, the search
    would rather lose most points (where the model has no bubble point) than fit them.
 2. A polish with the points solved (the model as it is), with the bounds narrowed to ± 2 % of
    their width around its start and at most `polish` evaluations. It starts from the result of the
    search, or from the start of the problem when that has the lower loss with the points solved
    (the measured state stands in poorly for dew points close to the critical point of the
    mixture, for instance): a good start, such as the values of a published model or of a fit to
    part of the data, is not lost.

The loss of a solved point and of a point at the measured state differ where the model is far
from the point, which is why the search alone is not the result: the second stage, and the
reports of the result, use the solved points. Other keywords go to both calls of
[`fit_parameters`](@ref). `optimizer` is a solver without derivatives, such as
`NLopt.LN_BOBYQA()`. The default, `:robust`, is the default solver of [`fit_parameters`](@ref),
which has these two stages inside its chain (`polish` does not apply to it).
"""
function fit_pairs end
