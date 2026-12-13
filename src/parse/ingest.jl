# Merging parsed articles into the global Dataset. This part is sequential: it interns
# strings, deduplicates compounds and references, and appends rows in file order, so the
# identifiers a build produces are reproducible regardless of the thread count.

"Bookkeeping of one build, returned next to the dataset."
mutable struct BuildReport
    articles::Int
    experiments::Int
    reaction_blocks::Int
    failed::Vector{String}
    skipped::Vector{String}
end

BuildReport() = BuildReport(0, 0, 0, String[], String[])

const BLOCK_SCOPE = scope_code(:block)

# Extras converted once to identifiers, so a property with 500 points interns its keys
# a single time instead of 500.
const PreparedExtra = Tuple{UInt8,Float64,Int32}

function prepare_extras(ds::Dataset, pairs::ExtraPairs)
    prepared = PreparedExtra[]
    for (key, value) in pairs
        key_id = extra_key_code(ds, key)
        if value isa String
            push!(prepared, (key_id, NaN, intern!(ds.extra_texts, value)))
        elseif !isnan(value)
            push!(prepared, (key_id, value, NO_ID))
        end
    end
    return prepared
end

function push_prepared!(ex::ExtraTable, code::UInt8, row::Integer, prepared)
    for (key_id, number, text_id) in prepared
        push!(ex.scope, code)
        push!(ex.row, Int32(row))
        push!(ex.key, key_id)
        push!(ex.number, number)
        push!(ex.text, text_id)
    end
    return nothing
end

function intern_all!(pool::StringPool, labels::Vector{String})
    return Int32[intern!(pool, l) for l in labels]
end

# Add one parsed sample with its steps and summary; returns the row of the sample.
function ingest_sample!(
    ds::Dataset,
    reference::Integer,
    compound::Integer,
    sample::ParsedSample,
)
    t = ds.samples
    before = length(t)
    id = add_sample!(
        t;
        reference,
        compound,
        number = sample.number,
        origin = intern!(ds.origins, sample.origin),
        status = intern!(ds.statuses, sample.status),
    )
    length(t) == before && return id    # the same sample was already added
    for step in sample.steps
        add_purity_step!(
            ds.purity_steps;
            sample = id,
            step = step.step,
            mass = step.mass,
            mole = step.mole,
            volume = step.volume,
            unknown = step.unknown,
            digits = step.digits,
            water_mass = step.water_mass,
            water_mole = step.water_mole,
            halide_mass = step.halide_mass,
            halide_mole = step.halide_mole,
            analysis = intern_all!(ds.analyses, step.analysis),
            analysis_text = intern!(ds.extra_texts, step.analysis_text),
            purification = intern_all!(ds.purifications, step.purification),
            purification_text = intern!(ds.extra_texts, step.purification_text),
        )
    end
    summary = summarize_purity(sample.steps)
    t.nsteps[id] = UInt8(min(length(sample.steps), 255))
    t.purity[id] = summary.purity
    t.purity_kind[id] = UInt8(summary.kind)
    t.purity_initial[id] = summary.initial
    t.purity_initial_kind[id] = UInt8(summary.initial_kind)
    t.water[id] = summary.water
    t.purity_basis[id] = UInt8(summary.basis)
    append!(t.analysis[id], intern_all!(ds.analyses, summary.analysis))
    append!(t.purification[id], intern_all!(ds.purifications, summary.purification))
    return id
end

# The compounds of a solvent or of a phase, as the positions in the compound table.
function ids_text(orgs::AbstractVector{Int}, compound_ids)
    ids = Int32[get(compound_ids, o, NO_ID) for o in orgs]
    filter!(!=(NO_ID), ids)
    return join(ids, ",")
end

function property_extras_with_ids(p::ParsedProperty, compound_ids; definition::Bool = false)
    extras = copy(p.extras)
    if definition && !isempty(p.unc_method)
        push!(extras, "uncertainty_method" => p.unc_method)
        isempty(p.evaluator) || push!(extras, "uncertainty_evaluator" => p.evaluator)
        isnan(p.level) || push!(extras, "uncertainty_level" => p.level)
        isnan(p.coverage) || push!(extras, "uncertainty_coverage" => p.coverage)
        isnan(p.assessment) || push!(extras, "uncertainty_assessment" => p.assessment)
    end
    for (key, orgs) in (
        "solvent_ids" => p.solvent_orgs,
        "phase_ids" => p.phase_orgs,
        "reference_phase_ids" => p.reference_phase_orgs,
    )
        text = ids_text(orgs, compound_ids)
        isempty(text) || push!(extras, key => text)
    end
    return extras
end

function add_phase_condition!(
    ds::Dataset,
    experiment,
    phase::String,
    component,
    detail::String = "",
    bio::String = "",
)
    add_condition!(
        ds.conditions;
        scope = :experiment,
        row = experiment,
        role = :phase,
        label = intern!(ds.condition_labels, phase),
        component,
        detail = optional_label(ds, detail),
        bio = optional_label(ds, bio),
    )
    return nothing
end

function add_parsed_condition!(
    ds::Dataset,
    scope::Symbol,
    row,
    role::Symbol,
    c::ParsedCondition,
    compound_ids,
)
    return add_condition!(
        ds.conditions;
        scope,
        row,
        role,
        group = intern!(ds.condition_groups, c.group),
        label = intern!(ds.condition_labels, c.label),
        value = c.value,
        digits = c.digits,
        phase = intern!(ds.phases, c.phase),
        component = c.org == 0 ? NO_ID : get(compound_ids, c.org, NO_ID),
        phase_component = c.phase_org == 0 ? NO_ID : get(compound_ids, c.phase_org, NO_ID),
        detail = optional_label(ds, c.detail),
        bio = optional_label(ds, c.bio),
    )
end

# The kinds of the compounds of an article (see `CompoundKindTable`). A compound that already
# has fields of its kind keeps them: the first source that describes it wins, as for its names.
function add_parsed_kinds!(ds::Dataset, compounds, compound_ids)
    any(c -> !isempty(c.kinds), compounds) || return nothing
    t = ds.compound_kinds
    described = Set{Int32}(t.compound)
    for c in compounds
        isempty(c.kinds) && continue
        id = get(compound_ids, c.org_num, NO_ID)
        (id == NO_ID || id in described) && continue
        for k in c.kinds
            component = k.org == 0 ? NO_ID : get(compound_ids, k.org, NO_ID)
            # a part whose compound has no identity cannot be kept
            k.org != 0 && component == NO_ID && continue
            add_compound_kind!(
                t;
                compound = id,
                field = k.field,
                value = k.value,
                text = isempty(k.text) ? NO_ID : intern!(ds.extra_texts, k.text),
                component,
            )
        end
        push!(described, id)
    end
    return nothing
end

# The equations of an experiment, with their symbols and covariances.
function add_parsed_equations!(ds::Dataset, experiment, equations, compound_ids)
    label(text) = isempty(text) ? NO_ID : intern!(ds.condition_labels, text)
    for q in equations
        e = add_equation!(
            ds.equations;
            experiment,
            name = intern!(ds.method_texts, q.name),
            standard = q.standard,
            url = isempty(q.url) ? NO_ID : intern!(ds.method_texts, q.url),
        )
        for t in q.terms
            add_equation_term!(
                ds.equation_terms;
                equation = e,
                role = equation_role_code(t.role),
                number = t.number,
                symbol = label(t.symbol),
                target = label(t.target),
                component = t.org == 0 ? NO_ID : get(compound_ids, t.org, NO_ID),
                index = label(t.index),
                unit = label(t.unit),
                value = t.value,
                digits = t.digits,
                low = t.low,
                high = t.high,
            )
        end
        for (a, b, value, level) in q.covariances
            add_equation_covariance!(
                ds.equation_covariances;
                equation = e,
                first = round(Int, a),
                second = round(Int, b),
                value,
                level,
            )
        end
    end
    return nothing
end

# A text of the pool of condition labels, `NO_ID` when empty.
optional_label(ds::Dataset, text::AbstractString) =
    isempty(text) ? NO_ID : intern!(ds.condition_labels, text)

# Whether a density, volume or entropy of the experiment takes the place of the pressure: the
# system has a single phase, so the temperature and that quantity fix the state of a pure
# fluid (phase rule), and no point states a pressure. A density stated for one phase of a
# multiphase experiment (a VLE cell) is not a state of the point and stays a condition.
function state_defines_point(pe::ParsedExperiment)
    isempty(pe.measurements) && return false
    all(m -> isnan(m.pressure), pe.measurements) || return false
    names = unique(ph.phase for ph in pe.phases)
    return length(names) == 1
end

# The code of the state quantity a condition of the experiment names, `0x00` for none. Its
# phase, when it states one, must be the phase of the system, and it must be of the whole system.
function state_code(pe::ParsedExperiment, c::ParsedCondition)
    c.org == 0 || return 0x00
    isnan(c.value) && return 0x00
    isempty(c.phase) || c.phase == pe.phases[1].phase || return 0x00
    return thermoml_state_code(c.group, c.label)
end

function add_parsed_state!(ds::Dataset, row, code::UInt8, c::ParsedCondition)
    q = STATE_QUANTITIES[code]
    return add_state!(
        ds.states;
        row,
        quantity = code,
        value = c.value,
        unit = intern!(ds.state_units, q.unit),
        digits = c.digits,
    )
end

const PARSED_COMPOSITION_QUANTITIES = (:composition1, :composition2, :composition3)
@assert length(PARSED_COMPOSITION_QUANTITIES) == MAX_COMPONENTS

# One parsed uncertainty, attached to `row` of `scope` and about `quantity`.
function add_parsed_uncertainty!(
    ds::Dataset,
    scope::Symbol,
    row::Integer,
    quantity::Symbol,
    u::ParsedUncertainty,
)
    intern_or_none(pool, text) = isempty(text) ? NO_ID : intern!(pool, text)
    return add_uncertainty!(
        ds.uncertainties;
        scope,
        row,
        quantity,
        kind = u.kind,
        value = u.value,
        negative = u.negative,
        side = u.asymmetric ? :asymmetric : :symmetric,
        k = u.k,
        level = u.level,
        method = intern_or_none(ds.unc_methods, u.method),
        method_text = intern_or_none(ds.method_texts, u.method_text),
        evaluator = intern_or_none(ds.evaluators, u.evaluator),
        curve = intern_or_none(ds.method_texts, u.curve),
        assessment = u.assessment,
        repetitions = u.repetitions,
        relative = u.relative,
    )
end

# The uncertainties of the point `row`; `condition_place[i]` is where the `i`-th condition of
# the point went: `(:condition, row)` or `(:state, row)`.
function add_point_uncertainties!(
    ds::Dataset,
    row::Integer,
    list::Vector{ParsedUncertainty},
    condition_place,
)
    for u in list
        if u.target === :condition
            scope, at = condition_place[u.index]
            add_parsed_uncertainty!(ds, scope, at, scope, u)
        else
            quantity =
                u.target === :composition ? PARSED_COMPOSITION_QUANTITIES[u.index] :
                u.target
            add_parsed_uncertainty!(ds, :measurement, row, quantity, u)
        end
    end
    return nothing
end

function ingest!(ds::Dataset, article::ParsedArticle, source::Integer, report::BuildReport)
    report.articles += 1
    if !isempty(article.error)
        push!(report.failed, article.path * ": " * article.error)
        return nothing
    end
    report.reaction_blocks += article.reaction_blocks
    append!(report.skipped, article.skipped)

    reference = add_reference!(
        ds.references;
        doi = article.doi,
        title = article.title,
        journal = article.journal,
        year = article.year,
        volume = article.volume,
        pages = article.pages,
        authors = article.authors,
        source,
        version = article.version,
    )
    for (key, value) in article.extras
        add_extra!(ds, :reference, reference, key, value)
    end

    compound_ids = Dict{Int,Int32}()
    sample_ids = Dict{Tuple{Int,Int},Int32}()
    for c in article.compounds
        (isempty(c.inchikey) && isempty(c.names)) && continue
        compound = add_compound!(
            ds.compounds;
            inchikey = c.inchikey,
            inchi = c.inchi,
            formula = c.formula,
            names = c.names,
            cas_registry = c.cas,
            pubchem = c.pubchem,
            smiles = c.smiles,
            iupac = c.iupac,
            cas_name = c.cas_name,
        )
        compound_ids[c.org_num] = compound
        for sample in c.samples
            sample_ids[(c.org_num, sample.number)] =
                ingest_sample!(ds, reference, compound, sample)
        end
    end
    add_parsed_kinds!(ds, article.compounds, compound_ids)

    for pe in article.experiments
        components = Int32[get(compound_ids, o, NO_ID) for o in pe.orgnums]
        if any(==(NO_ID), components)
            push!(
                report.skipped,
                "$(article.path), system $(pe.number): a component has no usable identity",
            )
            continue
        end
        report.experiments += 1
        experiment = add_experiment!(
            ds.experiments;
            reference,
            components,
            kinds = Int32[intern!(ds.kinds, k) for k in pe.kinds],
            source,
            number = pe.number,
            samples = Int32[
                get(sample_ids, (o, n), NO_ID) for (o, n) in zip(pe.orgnums, pe.samples)
            ],
            purpose = intern!(ds.purposes, pe.purpose),
        )
        for (key, value) in pe.extras
            if startswith(key, "variable_phase_org:")
                # stored as the compound of the dataset, not the number in the article
                id = get(compound_ids, round(Int, value), NO_ID)
                id == NO_ID || add_extra!(
                    ds,
                    :experiment,
                    experiment,
                    "variable_phase_component:" *
                    key[(length("variable_phase_org:")+1):end],
                    Float64(id),
                )
            else
                add_extra!(ds, :experiment, experiment, key, value)
            end
        end
        add_parsed_equations!(ds, experiment, pe.equations, compound_ids)
        for ph in pe.phases
            if isempty(ph.orgs)
                add_phase_condition!(ds, experiment, ph.phase, NO_ID, ph.detail, ph.bio)
            else
                for o in ph.orgs
                    add_phase_condition!(
                        ds,
                        experiment,
                        ph.phase,
                        get(compound_ids, o, NO_ID),
                        ph.detail,
                        ph.bio,
                    )
                end
            end
        end
        single_phase = state_defines_point(pe)
        state_constraints = ParsedCondition[]
        state_constraint_of = Int[]   # the position of each in `pe.constraints`
        constraint_row = zeros(Int32, length(pe.constraints))   # its condition, 0 for a state
        for (i, c) in enumerate(pe.constraints)
            if single_phase && state_code(pe, c) != 0x00
                push!(state_constraints, c)
                push!(state_constraint_of, i)
            else
                constraint_row[i] = add_parsed_condition!(
                    ds,
                    :experiment,
                    experiment,
                    :constraint,
                    c,
                    compound_ids,
                )
            end
        end
        for u in pe.uncertainties
            u.target === :constraint || continue
            r = constraint_row[u.index]
            r == 0 || add_parsed_uncertainty!(ds, :condition, r, :condition, u)
        end

        property_ids = Int32[
            add_property!(
                ds.properties,
                p.label,
                p.unit;
                group = intern!(ds.groups, p.group),
            ) for p in pe.properties
        ]
        method_ids = Int32[intern!(ds.methods, p.method) for p in pe.properties]
        for p in pe.properties
            p.method_text && intern!(ds.method_texts, p.method)
        end
        phase_ids = Int32[intern!(ds.phases, p.phase) for p in pe.properties]
        unc_method_ids = Int32[intern!(ds.unc_methods, p.unc_method) for p in pe.properties]
        evaluator_ids = Int32[intern!(ds.evaluators, p.evaluator) for p in pe.properties]
        # the combined uncertainty of a property is stored with the points that have one; a
        # property none of whose points has one keeps how it was evaluated as extras
        with_unc = falses(length(pe.properties))
        for m in pe.measurements
            isnan(m.unc) || (with_unc[m.property] = true)
        end
        prepared = [
            prepare_extras(
                ds,
                property_extras_with_ids(p, compound_ids; definition = !with_unc[k]),
            ) for (k, p) in enumerate(pe.properties)
        ]

        block_row = zeros(Int32, length(pe.properties))   # first point of each block
        for m in pe.measurements
            k = Int(m.property)
            if block_row[k] == 0
                block_row[k] = Int32(length(ds.measurements) + 1)
                push_prepared!(ds.extras, BLOCK_SCOPE, block_row[k], prepared[k])
            end
            row = add_measurement!(
                ds.measurements;
                experiment,
                property = property_ids[k],
                value = m.value,
                method = method_ids[k],
                phase = phase_ids[k],
                unc = m.unc,
                unc_k = isnan(m.unc) ? NaN : pe.properties[k].coverage,
                unc_level = isnan(m.unc) ? NaN : pe.properties[k].level,
                unc_method = isnan(m.unc) ? NO_ID : unc_method_ids[k],
                evaluator = evaluator_ids[k],
                assessment = pe.properties[k].assessment,
                block = block_row[k],
                digits = m.digits,
                temperature_digits = m.temperature_digits,
                pressure_digits = m.pressure_digits,
                composition_digits = m.composition_digits,
                temperature = m.temperature,
                pressure = m.pressure,
                composition = m.composition,
            )
            # an isochore (a constraint) is a state of every point of the experiment, and so
            # are its uncertainties
            for (j, c) in enumerate(state_constraints)
                at = add_parsed_state!(ds, row, state_code(pe, c), c)
                for u in pe.uncertainties
                    (u.target === :constraint && u.index == state_constraint_of[j]) &&
                        add_parsed_uncertainty!(ds, :state, at, :state, u)
                end
            end
            place = Tuple{Symbol,Int32}[]
            if m.conditions !== nothing
                for c in m.conditions
                    code = single_phase ? state_code(pe, c) : 0x00
                    if code == 0x00
                        at = add_parsed_condition!(
                            ds,
                            :measurement,
                            row,
                            :variable,
                            c,
                            compound_ids,
                        )
                        push!(place, (:condition, Int32(at)))
                    else
                        at = add_parsed_state!(ds, row, code, c)
                        push!(place, (:state, Int32(at)))
                    end
                end
            end
            m.uncertainties === nothing ||
                add_point_uncertainties!(ds, row, m.uncertainties, place)
            m.limit == 0x00 ||
                add_extra!(ds, :measurement, row, LIMIT_KEY, LIMIT_TEXTS[m.limit])
        end
        # what a property states once for all its points, such as the rms deviation from a curve
        for u in pe.uncertainties
            u.target === :block || continue
            b = block_row[u.index]
            b == 0 || add_parsed_uncertainty!(ds, :block, b, :property, u)
        end
    end
    return nothing
end
