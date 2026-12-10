# Equations of the data of an experiment (ThermoML `Equation`): what the sources give, read with
# `equations`, and the equations of a fit, added with `add_equation!` and written back by the
# ThermoML export.

"""
    EquationSpec(; name, standard = false, url = "", parameters = [], constants = [],
                 symbols = [], covariances = [])

An equation to add to an experiment with [`add_equation!`](@ref). `name` is the name of the
equation, one of the standard names of ThermoML (`"ThermoML.Antoine.VaporPressure"`, ...) when
`standard`, and `url` the `urlMathSource` where it is defined. `parameters` and `constants` are
`(; symbol, index = Int[], value, digits = 15)` (a parameter may give its `number`, which the
`covariances` `(; first, second, value, level = NaN)` name); `symbols` are the properties,
constraints and variables it takes, `(; role, symbol, target, component = nothing, index = Int[],
unit = "", low = NaN, high = NaN)` with `role` one of `:property`, `:constraint` or `:variable`
and `target` the name with the unit that the ThermoML export writes for it (`"Temperature, K"`,
`"Mass density, kg/m3"`). [`equation_spec`](@ref) builds one from a fit.
"""
Base.@kwdef struct EquationSpec
    name::String
    standard::Bool = false
    url::String = ""
    parameters::Vector{Any} = Any[]
    constants::Vector{Any} = Any[]
    symbols::Vector{Any} = Any[]
    covariances::Vector{Any} = Any[]
end

index_label(index) = join(string.(Int.(collect(index))), ",")

"""
    add_equation!(ds::Dataset, experiment, spec::EquationSpec) -> Int

Add the equation `spec` (see [`EquationSpec`](@ref)) to the experiment `experiment` (its row in
`ds.experiments`) of a dataset of your own; returns its row in `ds.equations`. The ThermoML export
writes it after the points of the experiment, and [`equations`](@ref) reads it.
"""
function add_equation!(ds::Dataset, experiment::Integer, spec::EquationSpec)
    1 <= experiment <= length(ds.experiments) ||
        throw(ArgumentError("experiment $experiment is not in the dataset"))
    isempty(spec.name) && throw(ArgumentError("an equation needs a name"))
    label(text) = isempty(text) ? NO_ID : intern!(ds.condition_labels, String(text))
    e = add_equation!(
        ds.equations;
        experiment,
        name = intern!(ds.method_texts, spec.name),
        standard = spec.standard,
        url = isempty(spec.url) ? NO_ID : intern!(ds.method_texts, spec.url),
    )
    for s in spec.symbols
        role = Symbol(s.role)
        role in (:property, :constraint, :variable) || throw(
            ArgumentError("the role of a symbol is :property, :constraint or :variable"),
        )
        component = get(s, :component, nothing)
        add_equation_term!(
            ds.equation_terms;
            equation = e,
            role = equation_role_code(role),
            symbol = label(s.symbol),
            target = label(s.target),
            component = component === nothing ? NO_ID : Int32(component),
            index = label(index_label(get(s, :index, Int[]))),
            unit = label(get(s, :unit, "")),
            low = get(s, :low, NaN),
            high = get(s, :high, NaN),
        )
    end
    for (role, list) in ((:parameter, spec.parameters), (:constant, spec.constants))
        for p in list
            isfinite(p.value) ||
                throw(ArgumentError("$(p.symbol): the value of a $role must be finite"))
            add_equation_term!(
                ds.equation_terms;
                equation = e,
                role = equation_role_code(role),
                number = get(p, :number, 0),
                symbol = label(p.symbol),
                index = label(index_label(get(p, :index, Int[]))),
                value = p.value,
                digits = get(p, :digits, 15),
            )
        end
    end
    for c in spec.covariances
        add_equation_covariance!(
            ds.equation_covariances;
            equation = e,
            first = c.first,
            second = c.second,
            value = c.value,
            level = get(c, :level, NaN),
        )
    end
    validate_equations(ds)
    touch!(ds)
    return e
end

"""
    equation_spec(fit::FitResult; name, url = "", standard = false, digits = 15,
                  covariance = nothing, symbols = [], constants = []) -> EquationSpec

The parameters of a fit as an equation (see [`EquationSpec`](@ref)): one parameter per entry of
`fit.parameters`, named by it and numbered in that order, with `digits` significant digits;
`covariance` (a matrix in the same order) adds their covariances.
"""
function equation_spec(
    fit::FitResult;
    name::AbstractString,
    url::AbstractString = "",
    standard::Bool = false,
    digits::Integer = 15,
    covariance::Union{Nothing,AbstractMatrix} = nothing,
    symbols = Any[],
    constants = Any[],
)
    parameters = Any[
        (; number = i, symbol = String(k), value = Float64(v), digits) for
        (i, (k, v)) in enumerate(pairs(fit.parameters))
    ]
    return EquationSpec(;
        name = String(name),
        standard,
        url = String(url),
        parameters,
        constants = collect(Any, constants),
        symbols = collect(Any, symbols),
        covariances = covariance_entries(covariance, length(parameters)),
    )
end

"""
    equation_spec(fit::HelmholtzFit; name = "ThermophysicalDB.Helmholtz", url = "", digits = 15,
                  constants = [], symbols = []) -> EquationSpec

A fitted empirical Helmholtz equation as an equation (see [`EquationSpec`](@ref)): the
coefficients `n` are the parameters (index and number `k`, the position of the term) with their
covariance (`fit.covariance`), and the exponents of each term (`t`, `d`, `l`, `g`, `eta`, `beta`,
`gamma`, `epsilon`, and `A`, `B`, `C`, `D`, `a`, `b`, `betana` of the non-analytic terms) are
constants with the index of their term. Add the reducing constants (the critical temperature and
density) with `constants = [(; symbol = "Tc", value = 304.1282)]`.
"""
function equation_spec(
    fit::HelmholtzFit;
    name::AbstractString = "ThermophysicalDB.Helmholtz",
    url::AbstractString = "",
    digits::Integer = 15,
    constants = Any[],
    symbols = Any[],
)
    terms = fit.terms
    N = length(terms.n)
    parameters = Any[
        (; number = k, symbol = "n", index = [k], value = terms.n[k], digits) for k = 1:N
    ]
    npoly, nexp, ngauss, _ = terms.counts
    all_constants = Any[]
    exponents(symbol, values, first) =
        for (j, v) in enumerate(values)
            push!(
                all_constants,
                (; symbol, index = [first + j - 1], value = Float64(v), digits),
            )
        end
    exponents("t", terms.t, 1)
    exponents("d", terms.d, 1)
    exponents("l", terms.l, npoly + 1)
    exponents("g", terms.g, npoly + 1)
    for s in (:eta, :beta, :gamma, :epsilon)
        exponents(String(s), getfield(terms, s), npoly + nexp + 1)
    end
    for s in (:A, :B, :C, :D, :a, :b, :betana)
        exponents(String(s), getfield(terms, s), npoly + nexp + ngauss + 1)
    end
    append!(all_constants, constants)
    C = size(fit.covariance, 1) >= N ? fit.covariance[1:N, 1:N] : nothing
    return EquationSpec(;
        name = String(name),
        url = String(url),
        parameters,
        constants = all_constants,
        symbols = collect(Any, symbols),
        covariances = covariance_entries(C, N),
    )
end

# The entries of the upper triangle of a covariance matrix, the diagonal included.
function covariance_entries(C, n)
    C === nothing && return Any[]
    size(C) == (n, n) ||
        throw(ArgumentError("the covariance is $(size(C)), the parameters are $n"))
    return Any[
        (; first = i, second = j, value = Float64(C[i, j])) for i = 1:n for
        j = i:n if isfinite(C[i, j])
    ]
end

"""
    equations(x) -> Vector{NamedTuple}

The equations of the experiments of a [`Dataset`](@ref), or of the experiments of the points of
a [`DataView`](@ref) (see [`EquationTable`](@ref)): one entry per equation with its
`experiment`, the `reference` (DOI) of the experiment, the `name`, whether it is `standard`, the
`url`, and three Tables.jl tables: `parameters` and `constants` with the columns
`number, symbol, index, value, digits`, `symbols` with `role, symbol, target, component, index,
unit, low, high`; and the `covariance` of the parameters, a symmetric matrix in the order of the
parameters (`NaN` where none is given; empty without covariances).
"""
function equations(ds::Dataset; view::Union{Nothing,DataView} = nothing)
    q, t, c = ds.equations, ds.equation_terms, ds.equation_covariances
    rows = collect(eachindex(q.experiment))
    if view !== nothing
        used = falses(length(ds.experiments))
        for r in view.rows
            used[ds.measurements.experiment[r]] = true
        end
        filter!(i -> used[q.experiment[i]], rows)
    end
    label(id) = pool_string(ds.condition_labels, id)
    index_of(id) = (s = label(id); isempty(s) ? Int[] : parse.(Int, split(s, ',')))
    compound(id) = id == NO_ID ? "" : compound_label(ds.compounds, id)
    out = []
    for e in rows
        ids = findall(==(Int32(e)), t.equation)
        of_role(role) = filter(i -> EQUATION_ROLES[t.role[i]] === role, ids)
        number_table(list) = (;
            number = Int[t.number[i] for i in list],
            symbol = String[label(t.symbol[i]) for i in list],
            index = Vector{Int}[index_of(t.indices[i]) for i in list],
            value = t.value[list],
            digits = Int[t.digits[i] == NO_DIGITS ? 0 : Int(t.digits[i]) for i in list],
        )
        p = of_role(:parameter)
        s = filter(
            i -> EQUATION_ROLES[t.role[i]] in (:property, :constraint, :variable),
            ids,
        )
        cov_rows = findall(==(Int32(e)), c.equation)
        numbers = Int[t.number[i] for i in p]
        C =
            isempty(cov_rows) ? Matrix{Float64}(undef, 0, 0) :
            fill(NaN, length(p), length(p))
        for i in cov_rows
            a, b = findfirst(==(c.first[i]), numbers), findfirst(==(c.second[i]), numbers)
            (a === nothing || b === nothing) && continue
            C[a, b] = C[b, a] = c.value[i]
        end
        experiment = q.experiment[e]
        push!(
            out,
            (;
                experiment = Int(experiment),
                reference = ds.references.doi[ds.experiments.reference[experiment]],
                name = pool_string(ds.method_texts, q.name[e]),
                standard = q.standard[e],
                url = pool_string(ds.method_texts, q.url[e]),
                parameters = number_table(p),
                constants = number_table(of_role(:constant)),
                symbols = (;
                    role = Symbol[EQUATION_ROLES[t.role[i]] for i in s],
                    symbol = String[label(t.symbol[i]) for i in s],
                    target = String[label(t.target[i]) for i in s],
                    component = String[compound(t.component[i]) for i in s],
                    index = Vector{Int}[index_of(t.indices[i]) for i in s],
                    unit = String[label(t.unit[i]) for i in s],
                    low = t.low[s],
                    high = t.high[s],
                ),
                covariance = C,
            ),
        )
    end
    return [x for x in out]
end

equations(view::DataView) = equations(view.dataset; view)
