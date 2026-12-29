# Which parameters of the pairs of a mixture the data can tell apart. The derivatives of the points in the parameters
# say it before the fit: a parameter that changes no point cannot be fitted, and one whose changes
# are a combination of those of the others leaves the fit with a valley instead of a minimum.
#
# The choice takes the parameters one by one, each time the one with the largest effect that the chosen ones do not
# have, as in the estimability analysis of K. Z. Yao, B. M. Shaw, B. Kou, K. B. McAuley, D. W. Bacon, "Modeling
# Ethylene/Butene Copolymerization with Multi-site Catalysts: Parameter Estimability and Experimental Design", Polym.
# React. Eng. 11 (2003) 563-588, https://doi.org/10.1081/PRE-120024426. The two measures, the size of the effect and
# its near linear dependence on the others, are those of R. Brun, P. Reichert, H. R. Künsch, "Practical identifiability
# analysis of large environmental simulation models", Water Resour. Res. 37 (2001) 1015-1030,
# https://doi.org/10.1029/2000WR900350.

# The points that measure the effects: a sample with points of every group, as the parcels of a fit.
const SENSITIVITY_POINTS = 300
# A parameter that goes over all its range changes the points by this much at least (in the unit of the deviations,
# percent by default; root of the weighted mean of the squares).
const LEAST_EFFECT = 1.0
# The share of the effect of a parameter that the others do not have.
const LEAST_OWN_SHARE = 0.1
# How far from the start a parameter without an effect there is measured again, as a share of its range.
const OFF_START = 0.02
# The training points for each free parameter of a pair.
const POINTS_PER_PARAMETER = 5

"""
    pair_candidates(model) -> Vector{Symbol}

The parameters of the pairs of a mixture that [`fit_plan`](@ref) frees when the data determine them: the binary
corrections `k` and `l`, the cross association and the parameters of the activity model. Empty for a model that has
none, whose plan keeps the ones of [`default_parameters`](@ref).
"""
pair_candidates(model) = Symbol[]

"""
    fitted_pairs(build) -> Vector{Symbol}

The parameters of pairs among those of the function `build` that makes the models of a fit.
"""
fitted_pairs(build) = Symbol[]
fitted_pairs(r::ClapeyronRecipe) = Symbol[p.name for p in r.pairs]

"""
    parameter_effects(problem, θ) -> Matrix{Float64}

How much each free parameter of `problem` changes the training points around `θ`: one row for each point of a
sample of every group, one column for each parameter, as the change of the deviation for the whole range of the parameter.
Each row has the weight of its point in the loss, with those of all the rows adding up to one, so the norm of a column
is a mean change in the unit of the deviations. A point without a value or a derivative has no effect.
"""
function parameter_effects(problem::FitProblem, θ::Vector{Float64})
    sample = parcel_problem(problem, :train, SENSITIVITY_POINTS, 1)
    J = block_jacobian(z -> target_residuals(sample, z, :train), θ)
    now = FitEvaluation(sample, θ, :train)
    reweight!(J, now, sqrt.(now.weights))
    for i in axes(J, 1)
        all(isfinite, view(J, i, :)) || (view(J, i, :) .= 0.0)
    end
    data = sample.data
    total = sum(enumerate(data.groups); init = 0.0) do (i, g)
        balance = isempty(sample.balance) ? 1.0 : sample.balance[i]
        balance * g.scale * (data.mean ? 1.0 : length(subset_range(g, :train)))
    end
    ranges = free_upper(problem.space) .- free_lower(problem.space)
    return J .* (ranges' ./ sqrt(total))
end

"""
    start_effects(problem, θ) -> Matrix{Float64}

The effects of the parameters ([`parameter_effects`](@ref)) at the start `θ` of a fit. A parameter can be silent only
there: the non-randomness `c` of the NRTL changes nothing while its `a` and `b` are zero. So when one has no effect, the
points are also measured with every parameter moved by $(OFF_START) of its range, and the rows of the two
places are together.
"""
function start_effects(problem::FitProblem, θ::Vector{Float64})
    effects = parameter_effects(problem, θ)
    all(>=(LEAST_EFFECT), map(column_norm, eachcol(effects))) && return effects
    lower, upper = free_lower(problem.space), free_upper(problem.space)
    moved = map(θ, lower, upper) do x, l, u
        step = OFF_START * (u - l)
        x + step <= u ? x + step : x - step
    end
    return vcat(effects, parameter_effects(problem, moved)) ./ sqrt(2)
end

# What is left of `effect` without its part along the orthonormal `basis` (twice, against the rounding).
function own_effect(effect::AbstractVector{Float64}, basis)
    own = Vector{Float64}(effect)
    for _ = 1:2, q in basis
        own .-= dot(q, own) .* q
    end
    return own
end

column_norm(v) = sqrt(sum(abs2, v))

# The column of `others` whose direction is the closest to that of `effect`.
nearest_column(effects::Matrix{Float64}, k::Int, others) = argmax(others) do j
    a, b = view(effects, :, k), view(effects, :, j)
    abs(dot(a, b)) / max(column_norm(a) * column_norm(b), floatmin())
end

"""
    determined_parameters(names, effects, first_ones, npoints) -> (free, reasons)

The parameters of `names` that the data determine, from their `effects` ([`parameter_effects`](@ref)), and why each of the
others is not. Those in `first_ones` are taken first, and only one without an effect stays out; then the others
one by one, by the largest effect that the chosen ones do not have, while that is at least $(LEAST_EFFECT) and $(LEAST_OWN_SHARE) of
the whole effect of the parameter, and there are $(POINTS_PER_PARAMETER) of the `npoints` for each.
"""
function determined_parameters(names, effects::Matrix{Float64}, first_ones, npoints::Int)
    reasons = Dict{Symbol,String}()
    sizes = [column_norm(view(effects, :, k)) for k in eachindex(names)]
    chosen, left = Int[], Int[]
    for k in eachindex(names)
        if sizes[k] < LEAST_EFFECT
            reasons[names[k]] = "the data hardly depend on it"
        else
            push!(names[k] in first_ones ? chosen : left, k)
        end
    end
    basis = Vector{Float64}[]
    function take!(k)
        own = own_effect(view(effects, :, k), basis)
        size_ = column_norm(own)
        size_ > 0 && push!(basis, own ./ size_)
        return nothing
    end
    foreach(take!, chosen)
    while !isempty(left)
        own = [column_norm(own_effect(view(effects, :, k), basis)) for k in left]
        allowed = findall(i -> own[i] >= LEAST_OWN_SHARE * sizes[left[i]], eachindex(left))
        filter!(i -> own[i] >= LEAST_EFFECT, allowed)
        enough = npoints >= POINTS_PER_PARAMETER * (length(chosen) + 1)
        if isempty(allowed) || !enough
            for k in left
                reasons[names[k]] =
                    enough ?
                    "the data do not tell it from $(names[nearest_column(effects, k, chosen)])" :
                    "too few points for one more parameter"
            end
            break
        end
        i = argmax(i -> own[i], allowed)
        push!(chosen, left[i])
        take!(left[i])
        deleteat!(left, i)
    end
    return [names[k] for k in sort(chosen)], reasons
end

"""
    undetermined_parameters(problem, θ) -> Vector{Pair{Symbol,String}}

The free parameters of the pairs of a mixture that the data do not determine at `θ`, the result of a fit, each with the
reason. The measures are those of the choice of [`fit_plan`](@ref), with all the free parameters together.
"""
function undetermined_parameters(problem::FitProblem, θ::Vector{Float64})
    found = Pair{Symbol,String}[]
    names = collect(Symbol, free_names(problem.space))
    pairs_ = intersect(names, fitted_pairs(problem.build))
    (isempty(pairs_) || differentiation_hint(problem.build) !== :forward) && return found
    ranges = free_upper(problem.space) .- free_lower(problem.space)
    all(isfinite, ranges) || return found
    effects = parameter_effects(problem, θ)
    for k in eachindex(names)
        names[k] in pairs_ || continue
        size_ = column_norm(view(effects, :, k))
        if size_ < LEAST_EFFECT
            push!(found, names[k] => "the data hardly depend on it")
            continue
        end
        others = setdiff(eachindex(names), k)
        isempty(others) && continue
        basis = Vector{Float64}[]
        for j in others
            own = own_effect(view(effects, :, j), basis)
            n = column_norm(own)
            n > 1.0e-10 * column_norm(view(effects, :, j)) && push!(basis, own ./ n)
        end
        column_norm(own_effect(view(effects, :, k), basis)) >= LEAST_OWN_SHARE * size_ ||
            push!(
                found,
                names[k] => "not told from $(names[nearest_column(effects, k, others)])",
            )
    end
    return found
end
