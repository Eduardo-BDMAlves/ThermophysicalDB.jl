# The stages without derivatives of a `SolverChain`: a Gauss-Newton search on residuals interpolated
# from the evaluations (in the manner of DFO-LS), and the fallbacks that build no model of the loss,
# NOMAD (mesh adaptive direct search) and CMA-ES (covariance matrix adaptation). The package
# computes no finite differences: a model that cannot carry dual numbers is fitted by these stages.

"""
    InterpolatedGaussNewtonStage()

A trust-region Gauss-Newton search on the residuals of the points without their derivatives, in the
manner of DFO-LS (Cartis, Fiala, Marteau and Roberts, 2019): the Jacobian is the one of the linear
interpolation of the residuals at `n + 1` points (`n` free parameters), which every evaluation
updates, so the search costs one evaluation of the model per iteration and uses the residual of
each point, not only the loss. The first stage of the default chain of a model without derivatives;
a problem of Optimization.jl without residuals skips it.
"""
struct InterpolatedGaussNewtonStage <: ChainStage end

stage_name(::InterpolatedGaussNewtonStage) = :interpolated_gauss_newton
stage_kind(::InterpolatedGaussNewtonStage) = :least_squares
uses_gradient(::InterpolatedGaussNewtonStage) = false

# The first radius of the trust region (scaled parameters), its smallest and largest values, the
# share of the predicted decrease that keeps or widens it, and the worst conditioning of the
# directions of the interpolation before one of them is replaced by a step across them.
const DFO_RADIUS = 0.1
const DFO_RADIUS_MIN = 1.0e-8
const DFO_RADIUS_MAX = 10.0
const DFO_SHRINK = 0.1           # the ratio of the decreases below which the radius shrinks
const DFO_EXPAND = 0.7           # and above which it widens
const DFO_DECREASE = 0.5
const DFO_CONDITION = 1.0e8

# The residuals and the loss at the scaled parameters `z`, the loss noted when it is the best;
# `nothing` where the model has no value.
function interpolation_point(g::GuardedLoss, z::Vector{Float64})
    θ = z .* g.scale
    g.evaluations += 1
    r = try
        target_residuals(g.problem, θ, g.subset)
    catch err
        is_numerical_error(err) || rethrow()
        nothing
    end
    (r === nothing || !all(isfinite, r)) && return nothing
    l = sum(abs2, r) / 2
    note!(g, θ, l)
    return Vector{Float64}(r), l
end

# The Gauss-Newton step inside the radius `Δ`: the Levenberg-Marquardt step whose length is the
# radius (by bisection on the damping), or the full step when it is shorter.
function trust_region_step(J::Matrix{Float64}, r::Vector{Float64}, Δ::Float64)
    A = J' * J
    b = J' * r
    n = size(A, 1)
    scale = max(maximum(abs, diag(A)), 1.0e-300)
    step(μ) = -((Symmetric(A + (μ * scale) * I)) \ b)
    s = try
        step(1.0e-12)
    catch err
        err isa Union{SingularException,PosDefException} || rethrow()
        fill(NaN, n)
    end
    all(isfinite, s) && norm(s) <= Δ && return s
    lo, hi = 1.0e-12, 1.0
    while norm(step(hi)) > Δ && hi < 1.0e12
        lo, hi = hi, 10hi
    end
    for _ = 1:60
        mid = sqrt(lo * hi)
        norm(step(mid)) > Δ ? (lo = mid) : (hi = mid)
        hi / lo < 1.0001 && break
    end
    s = step(hi)
    return s .* min(1.0, Δ / max(norm(s), 1.0e-300))
end

# The Jacobian of the linear interpolation through the points `Y` (columns) with residuals `R`
# (columns) around the column `b`; `nothing` when the directions are degenerate.
function interpolated_jacobian(Y::Matrix{Float64}, R::Matrix{Float64}, b::Int)
    others = [j for j in axes(Y, 2) if j != b]
    D = Y[:, others] .- Y[:, b]
    F = R[:, others] .- R[:, b]
    σ = svdvals(D)
    (last(σ) > 0 && first(σ) / last(σ) < DFO_CONDITION) || return nothing, D
    return F / D, D
end

function stage_solve!(::InterpolatedGaussNewtonStage, s, lower, upper, step, maxiters)
    g = s.loss
    target_residuals(g.problem, g.θ, g.subset) === nothing &&
        return "the problem has no residuals"
    n = length(g.θ)
    z0 = clamp.(g.θ ./ g.scale, lower, upper)
    widths = upper .- lower
    Δ = min(something(step, DFO_RADIUS), minimum(w -> isfinite(w) ? w / 4 : Inf, widths))
    Δ > 0 || return "the box has no width"
    Δmin = s.noisy ? ROBUST_NOISE_STEP : DFO_RADIUS_MIN
    first_point = interpolation_point(g, z0)
    first_point === nothing && return "the model has no value at the start"
    m = length(first_point[1])
    Y = Matrix{Float64}(undef, n, n + 1)
    R = Matrix{Float64}(undef, m, n + 1)
    L = Vector{Float64}(undef, n + 1)
    Y[:, 1], R[:, 1], L[1] = z0, first_point[1], first_point[2]
    evaluations = 1
    # a step along each parameter, to the other side where the bound is near
    for j = 1:n
        y = copy(z0)
        y[j] = z0[j] + Δ <= upper[j] ? z0[j] + Δ : z0[j] - Δ
        point = interpolation_point(g, y)
        evaluations += 1
        point === nothing && return "the model has no value a step from the start"
        Y[:, j+1], R[:, j+1], L[j+1] = y, point[1], point[2]
        record_iteration!(s, y, nothing, evaluations) && return ""
    end
    while evaluations < maxiters && Δ >= Δmin
        b = argmin(L)
        J, D = interpolated_jacobian(Y, R, b)
        if J === nothing
            # the points lie close to a line or a plane: a step across them
            U = svd(D).U
            direction = U[:, end]
            y = clamp.(Y[:, b] .+ Δ .* direction, lower, upper)
            y == Y[:, b] && (y = clamp.(Y[:, b] .- Δ .* direction, lower, upper))
            far = argmax([j == b ? -Inf : norm(Y[:, j] .- Y[:, b]) for j = 1:(n+1)])
            point = interpolation_point(g, y)
            evaluations += 1
            point === nothing && (Δ /= 2; continue)
            Y[:, far], R[:, far], L[far] = y, point[1], point[2]
            record_iteration!(s, y, nothing, evaluations) && return ""
            continue
        end
        r = R[:, b]
        d = trust_region_step(J, r, Δ)
        trial = clamp.(Y[:, b] .+ d, lower, upper)
        d = trial .- Y[:, b]
        predicted = L[b] - sum(abs2, r .+ J * d) / 2
        if !(predicted > 0) || norm(d) < Δmin
            Δ *= DFO_DECREASE
            continue
        end
        point = interpolation_point(g, trial)
        evaluations += 1
        if point === nothing
            Δ *= DFO_DECREASE
            continue
        end
        ρ = (L[b] - point[2]) / predicted
        Δ =
            ρ < DFO_SHRINK ? Δ * DFO_DECREASE :
            ρ > DFO_EXPAND && norm(d) >= 0.9Δ ? min(2Δ, DFO_RADIUS_MAX) : Δ
        # the new point replaces the one farthest from the best of the two
        center = point[2] < L[b] ? trial : Y[:, b]
        far = argmax([norm(Y[:, j] .- center) for j = 1:(n+1)])
        far == b && point[2] >= L[b] && continue
        Y[:, far], R[:, far], L[far] = trial, point[1], point[2]
        record_iteration!(s, trial, nothing, evaluations) && return ""
    end
    return ""
end

# ---- the fallbacks that build no model of the loss ----------------------------------------------

# NOMAD takes no callback: its evaluations are recorded by the loss, and a point where the model has
# no value is outside its domain (a hidden constraint), not a high loss.
function nomad_solve!(solver, s, lower, upper, maxiters)
    g = s.loss
    count = 0
    stop = false
    f = function (z, _)
        stop && return Inf
        l = raw_loss(g, z)
        count += 1
        stop = record_iteration!(s, z, nothing, count)
        return isfinite(l) ? l : Inf
    end
    box = finite_box(g, lower, upper)
    u0 = clamp.(g.θ ./ g.scale, box...)
    problem = Optimization.OptimizationProblem(
        Optimization.OptimizationFunction(f),
        u0;
        lb = box[1],
        ub = box[2],
    )
    Optimization.solve(problem, solver; maxiters, display_degree = 0, seed = 1)
    return ""
end

# CMA-ES samples a population around the best point; its first spread is the step of the stage,
# and its seed is fixed, so that a fit gives one result.
function cmaes_solve!(solver, s, lower, upper, step, maxiters, callback)
    g = s.loss
    box = finite_box(g, lower, upper)
    u0 = clamp.(g.θ ./ g.scale, box...)
    problem = Optimization.OptimizationProblem(
        Optimization.OptimizationFunction(g),
        u0;
        lb = box[1],
        ub = box[2],
    )
    # `maxiters` counts the generations of CMA-ES, of `popsize` evaluations each
    popsize = 4 + floor(Int, 3 * log(length(u0)))
    Optimization.solve(
        problem,
        solver;
        maxiters = cld(maxiters, popsize),
        callback,
        sigma0 = something(step, 0.1),
        seed = UInt(1),
    )
    return ""
end

# The bounds of a stage that needs them finite: an infinite side at the size of the parameter from
# the best point (`1` in the scaled parameters).
function finite_box(g::GuardedLoss, lower, upper)
    z = g.θ ./ g.scale
    lo = [isfinite(l) ? l : x - 1.0 for (l, x) in zip(lower, z)]
    hi = [isfinite(u) ? u : x + 1.0 for (u, x) in zip(upper, z)]
    return lo, hi
end
