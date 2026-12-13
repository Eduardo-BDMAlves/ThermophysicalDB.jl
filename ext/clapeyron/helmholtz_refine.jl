# Refinement of the nonlinear parameters of an empirical Helmholtz equation: a search of a bank of terms for the
# exponents and a derivative-free (compass search) polish of the continuous parameters. Only the validation cost
# decides, so the result does not follow the noise of the training points.
#
# The bank of terms follows Setzmann and Wagner, Int. J. Thermophys. 10, 1103 (1989), and its use with simultaneous
# optimization in Span and Wagner, J. Phys. Chem. Ref. Data 25, 1509 (1996) (doi 10.1063/1.555991). The compass
# search is the classical direct search of Hooke and Jeeves, see Kolda, Lewis and Torczon, SIAM Review 45, 385
# (2003) (doi 10.1137/S003614450242889). Fitting the exponents together with the coefficients pays off only where
# highly accurate data exist (Lemmon and Span, J. Chem. Eng. Data 51, 785, 2006, doi 10.1021/je050186n).

# The terms with other exponents and shape parameters; the coefficients are those of `n`.
function with_parameters(
    terms::ThermophysicalDB.HelmholtzTerms{T},
    n;
    t = terms.t,
    d = terms.d,
    l = terms.l,
    eta = terms.eta,
    beta = terms.beta,
    gamma = terms.gamma,
    epsilon = terms.epsilon,
) where {T}
    return ThermophysicalDB.HelmholtzTerms{T}(
        collect(T, n),
        collect(T, t),
        collect(T, d),
        collect(T, l),
        terms.g,
        collect(T, eta),
        collect(T, beta),
        collect(T, gamma),
        collect(T, epsilon),
        terms.A,
        terms.B,
        terms.C,
        terms.D,
        terms.a,
        terms.b,
        terms.betana,
        terms.counts,
    )
end

# The options of the quick fits that compare candidates: few iterations, the validation points decide, no
# saturation rows (they make a trial slow and are not what a different exponent changes), no robust weights.
function screening_options(opts)
    ref = opts.refinement
    return ThermophysicalDB.update_options(
        opts;
        iterations = ref.screening_iterations,
        saturation = false,
        robust = :none,
        keep_best = :validation,
        structure = :none,
        perturbations = 0,
        bank = false,
        polish = false,
        restarts = 0,
        patience = nothing,
    )
end

# Validation cost of a quick fit of `terms` (`Inf` if it fails or has no validation points).
function screening_score(data, terms, template, opts)
    f = try
        helmholtz_fit_once(data, terms, template, opts, nothing)
    catch
        return Inf, nothing
    end
    v = final_validation(f)
    return (isfinite(v) ? v : Inf), f
end

# The values of a sorted `bank` next to `x` (the neighbours), for local moves: the two around it if `x` is not in the
# bank, the previous and the next one if it is.
function bank_neighbours(bank::AbstractVector, x::Real)
    i = searchsortedlast(bank, x + 1.0e-12)
    near = Float64[]
    if i >= 1 && abs(bank[i] - x) <= 1.0e-12
        i > 1 && push!(near, bank[i-1])
    else
        i >= 1 && push!(near, bank[i])
    end
    i < length(bank) && push!(near, bank[i+1])
    return near
end

# Exponents `(t, d, l)` of a term index `k`; `l` is `NaN` for a polynomial term.
function term_exponents(terms, k)
    np, ne, ng, _ = terms.counts
    l = np < k <= np + ne ? terms.l[k-np] : NaN
    return (terms.t[k], terms.d[k], l)
end

# Replace the exponents of term `k`.
function replace_term(terms, k, t, d, l)
    np, ne, _, _ = terms.counts
    ts, ds, ls = copy(terms.t), copy(terms.d), copy(terms.l)
    ts[k] = t
    ds[k] = d
    np < k <= np + ne && (ls[k-np] = l)
    n = copy(terms.n)
    n[k] = 0.0          # the old coefficient does not belong to the new term
    return with_parameters(terms, n; t = ts, d = ds, l = ls)
end

# Candidates of a term: the neighbours of its exponents in the bank and a random sample of the bank (without those that
# repeat the exponents of another term, which would make two columns equal).
function bank_candidates(terms, k, ref, state)
    np, ne, _, _ = terms.counts
    poly = k <= np
    tb, db = poly ? (ref.poly_t, ref.poly_d) : (ref.exp_t, ref.exp_d)
    lb = poly ? [NaN] : ref.exp_l
    t0, d0, l0 = term_exponents(terms, k)
    taken = Set(term_exponents(terms, j) for j = 1:(np+ne) if j != k)
    found = Set{NTuple{3,Float64}}()
    out = NTuple{3,Float64}[]
    function add(c)
        c == (t0, d0, l0) && return
        (c in taken || c in found) && return
        push!(found, c)
        push!(out, c)
    end
    for t in bank_neighbours(tb, t0)
        add((t, d0, l0))
    end
    for d in bank_neighbours(db, d0)
        add((t0, d, l0))
    end
    poly || for l in bank_neighbours(lb, l0)
        add((t0, d0, l))
    end
    tries = 0
    while length(out) < ref.candidates && tries < 20 * ref.candidates
        tries += 1
        u1, state[] = next_uniform(state[])
        u2, state[] = next_uniform(state[])
        u3, state[] = next_uniform(state[])
        add((
            tb[1+floor(Int, u1*length(tb))],
            db[1+floor(Int, u2*length(db))],
            lb[1+floor(Int, u3*length(lb))],
        ))
    end
    return out
end

# The search of the bank. Returns the terms with the best exponents found (the coefficients of the last quick fit).
function refine_bank(terms, data, template, opts, free)
    ref = opts.refinement
    sopts = screening_options(opts)
    state = Ref(UInt64(ref.seed) * 0x9e3779b97f4a7c15 + 1)
    best, fit0 = screening_score(data, terms, template, sopts)
    fit0 === nothing && return terms
    terms = ThermophysicalDB.with_coefficients(terms, fit0.terms.n)
    np, ne, _, _ = terms.counts
    for _ = 1:ref.sweeps
        improved = false
        importance = fit0.importance
        for k in sortperm(importance[1:(np+ne)])
            free[k] || continue
            winner = nothing
            for (t, d, l) in bank_candidates(terms, k, ref, state)
                trial = replace_term(terms, k, t, d, l)
                score, f = screening_score(data, trial, template, sopts)
                if score < best * (1 - ref.improvement) &&
                   (winner === nothing || score < winner[1])
                    winner = (score, f)
                end
            end
            if winner !== nothing
                best, fit0 = winner
                terms = fit0.terms
                improved = true
            end
        end
        improved || break
    end
    return terms
end

# Continuous parameters as (field, index) pairs and their values.
function polish_parameters(terms, which, free)
    np, ne, ng, _ = terms.counts
    list = Tuple{Symbol,Int}[]
    if which in (:t, :both)
        for k = 1:(np+ne+ng)
            free[k] && !iszero(terms.n[k]) && push!(list, (:t, k))
        end
    end
    if which in (:gaussian, :both)
        for j = 1:ng
            free[np+ne+j] || continue
            for f in (:eta, :beta, :gamma, :epsilon)
                push!(list, (f, j))
            end
        end
    end
    return list
end

parameter_value(terms, (f, i)) = Float64(getfield(terms, f)[i])

function set_parameter(terms, (f, i), x)
    v = copy(getfield(terms, f))
    v[i] = x
    return with_parameters(terms, terms.n; (f => v,)...)
end

# eta, beta and the exponents of tau stay positive.
parameter_allowed(f::Symbol, x::Real) =
    f in (:gamma, :epsilon) || x > 0 || (f === :t && x >= 0)

# Compass search of the continuous parameters (the coefficients are refitted at each trial).
function refine_polish(terms, data, template, opts, free)
    ref = opts.refinement
    sopts = screening_options(opts)
    list = polish_parameters(terms, ref.polish_parameters, free)
    isempty(list) && return terms
    best, f0 = screening_score(data, terms, template, sopts)
    f0 === nothing && return terms
    terms = ThermophysicalDB.with_coefficients(terms, f0.terms.n)
    steps = [ref.polish_step * max(abs(parameter_value(terms, p)), 0.1) for p in list]
    for _ = 1:ref.polish_iterations
        improved = false
        for (j, p) in enumerate(list)
            x = parameter_value(terms, p)
            for sign in (1.0, -1.0)
                x2 = x + sign * steps[j]
                parameter_allowed(p[1], x2) || continue
                trial = set_parameter(terms, p, x2)
                score, f = screening_score(data, trial, template, sopts)
                if score < best * (1 - 1.0e-9)
                    best, terms = score, f.terms
                    improved = true
                    break
                end
            end
        end
        improved || (steps ./= 2)
        maximum(
            steps[j] / max(abs(parameter_value(terms, p)), 0.1) for
            (j, p) in enumerate(list)
        ) < ref.polish_tolerance && break
    end
    return terms
end

# The refinement of a fit: bank, polish, and a refit with the full options; the original one if nothing is gained.
function refine_terms(
    fit::ThermophysicalDB.HelmholtzFit,
    data,
    template,
    opts,
    robust_weights,
)
    ref = opts.refinement
    isnan(final_validation(fit)) && throw(
        ArgumentError(
            "the refinement of the exponents needs validation points: split the data (`validation` in `fit_data`)",
        ),
    )
    free = free_mask(fit.terms, opts.constraints.fixed)
    terms = fit.terms
    ref.bank && (terms = refine_bank(terms, data, template, opts, free))
    ref.polish && (terms = refine_polish(terms, data, template, opts, free))
    terms === fit.terms && return fit
    refined = helmholtz_fit_once(data, terms, template, opts, robust_weights)
    return fit_score(refined) < fit_score(fit) ? refined : fit
end

function ThermophysicalDB.refine_helmholtz(
    fit::ThermophysicalDB.HelmholtzFit,
    data::FitData;
    options::ThermophysicalDB.HelmholtzOptions = fit.options,
)
    return refine_terms(fit, data, fit.fluid, options, nothing)
end
