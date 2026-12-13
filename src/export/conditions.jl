# The conditions of the experiments (constraints, variables and phases that have no column
# in `table`) as a Tables.jl table.

const CONDITION_ROLE_NAMES = ("constraint", "variable", "phase")

"""
    condition_table(x) -> NamedTuple

One row per condition of a [`Dataset`](@ref), or of the experiments and points behind a
[`DataView`](@ref): everything the ThermoML source states besides the temperature, the
pressure and the composition of the components (frequency, the composition of a solvent, a
second density, ...), and the phases of the system. A Tables.jl table with the columns

`role, doi, experiment, measurement, group, label, value, digits, phase, component,
phase_component, phase_detail, bio_state`.

- `role` is `"constraint"` (fixed for the whole experiment), `"variable"` (changes from
  point to point; `measurement` is the row of the point, the same row as in
  [`table`](@ref)'s source) or `"phase"` (a phase of the system; `label` is its name).
- `group` is the kind of condition in the ThermoML schema (`"eMiscellaneous"`,
  `"eSolventComposition"`, ...) and `label` its name with the unit, as the source wrote it.
- `digits` are the significant digits of `value` (`-1` when not given); `value` is `NaN`
  for a phase.
- `component` is the compound the condition refers to and `phase_component` the one its
  phase is stated for (`""` for none).
- `phase_detail` is what the source says of the phase besides its name, a crystal lattice
  (`"Cubic"`...) or a description, and `bio_state` the state of a biomaterial (`"Native"`,
  `"Denaturated"` or a text); `""` when it says nothing.
"""
function condition_table(ds::Dataset; view::Union{Nothing,DataView} = nothing)
    cd, ex, m = ds.conditions, ds.experiments, ds.measurements
    keep = trues(length(cd))
    if view !== nothing
        used_experiment = falses(length(ex))
        used_row = falses(length(m))
        for r in view.rows
            used_row[r] = true
            used_experiment[m.experiment[r]] = true
        end
        for i in eachindex(cd.row)
            keep[i] = cd.scope[i] == 1 ? used_experiment[cd.row[i]] : used_row[cd.row[i]]
        end
    end
    ids = findall(keep)
    name(c) = c == NO_ID ? "" : compound_label(ds.compounds, c)
    experiment_of(i) = cd.scope[i] == 1 ? cd.row[i] : m.experiment[cd.row[i]]
    return (;
        role = String[CONDITION_ROLE_NAMES[cd.role[i]] for i in ids],
        doi = String[ds.references.doi[ex.reference[experiment_of(i)]] for i in ids],
        experiment = Int32[experiment_of(i) for i in ids],
        measurement = Int32[cd.scope[i] == 2 ? cd.row[i] : NO_ID for i in ids],
        group = String[pool_string(ds.condition_groups, cd.group[i]) for i in ids],
        label = String[pool_string(ds.condition_labels, cd.label[i]) for i in ids],
        value = cd.value[ids],
        digits = Int[cd.digits[i] == NO_DIGITS ? -1 : Int(cd.digits[i]) for i in ids],
        phase = String[pool_string(ds.phases, cd.phase[i]) for i in ids],
        component = String[name(cd.component[i]) for i in ids],
        phase_component = String[name(cd.phase_component[i]) for i in ids],
        phase_detail = String[pool_string(ds.condition_labels, cd.detail[i]) for i in ids],
        bio_state = String[pool_string(ds.condition_labels, cd.bio[i]) for i in ids],
    )
end

condition_table(view::DataView) = condition_table(view.dataset; view)

"""
    compound_kind_table(x) -> NamedTuple

What the compounds of a [`Dataset`](@ref) (or of the points of a [`DataView`](@ref)) are besides
molecules, as ThermoML says it (see [`CompoundKindTable`](@ref)): one row per field, with the
columns `compound, kind, field, value, text, component`. `kind` is `"polymer"`, `"ion"`,
`"biomaterial"`, `"multicomponent"` or `"any"` (a speciation state, an identifier of an
organization), `field` the name of the field (`"charge"`, `"number_average_molar_mass"` in
g/mol, ...), `value` its number (`NaN` for a text) and `component` the compound of a part of a
mixture (`""` otherwise). The ions of a selection, for example, are
`filter(r -> r.field == "charge", Tables.rowtable(compound_kind_table(view)))`.
"""
function compound_kind_table(ds::Dataset; view::Union{Nothing,DataView} = nothing)
    t = ds.compound_kinds
    ids = collect(eachindex(t.compound))
    if view !== nothing
        used = falses(length(ds.compounds))
        ex, m = ds.experiments, ds.measurements
        for r in view.rows, column in ex.components
            c = column[m.experiment[r]]
            c == NO_ID || (used[c] = true)
        end
        filter!(i -> used[t.compound[i]], ids)
    end
    name(c) = c == NO_ID ? "" : compound_label(ds.compounds, c)
    field(i) = COMPOUND_KIND_FIELDS[t.field[i]]
    return (;
        compound = String[name(t.compound[i]) for i in ids],
        kind = String[String(field(i).kind) for i in ids],
        field = String[String(field(i).name) for i in ids],
        value = t.value[ids],
        text = String[pool_string(ds.extra_texts, t.text[i]) for i in ids],
        component = String[name(t.component[i]) for i in ids],
    )
end

compound_kind_table(view::DataView) = compound_kind_table(view.dataset; view)
