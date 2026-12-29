# The chain of solvers of the default fit (`optimizer = :robust`), as an algorithm of
# Optimization.jl: a sequence of stages of growing order (a damped Gauss-Newton, Newton, Chebyshev)
# that ends in solvers without derivatives, each one from the best point of the ones before.

"""
    ChainStage

One solver of a [`SolverChain`](@ref). The stages of the package are
[`LevenbergMarquardtStage`](@ref), [`NewtonStage`](@ref), [`ChebyshevStage`](@ref) and
[`SolverStage`](@ref), which runs any algorithm of Optimization.jl inside the chain.

A new stage is a subtype with methods of `ThermophysicalDB.stage_name(stage)` (a `Symbol`, the
name in [`RobustSolution`](@ref)), `ThermophysicalDB.stage_kind(stage)` (a `Symbol`: the chain
ends when a stage of each other kind confirms the result of a stage) and
`ThermophysicalDB.stage_solve!(stage, search, lower, upper, step, maxiters)`, which minimizes
`search.loss` (a callable of the scaled parameters that keeps the best point it has seen) inside
`lower`, `upper`, records each iteration with `ThermophysicalDB.record_iteration!` and returns a
message (empty when the stage ran to its end, the reason otherwise: a stage with a message is not
tried again).
"""
abstract type ChainStage end

"""
    LevenbergMarquardtStage(; acceleration = true, curvature = true)

The damped Gauss-Newton search on the residuals of the points (one for each point, so that half
the sum of their squares is the [`objective`](@ref)), with their Jacobian by dual numbers. The first
stage of the default chain of a model with derivatives; a problem of Optimization.jl without
residuals skips it.

With `acceleration` each step is bent by the geodesic acceleration of Transtrum, Machta and Sethna
(Phys. Rev. E 83, 036701, 2011, [doi:10.1103/physreve.83.036701](https://doi.org/10.1103/physreve.83.036701); limit of its size from
[arXiv:1201.5885](https://arxiv.org/abs/1201.5885)), which follows the narrow curved valleys of parameters that make up for one
another. The second derivative of the residuals along the step comes from the residuals of the step
itself, so a corrected step costs one evaluation of the loss, made only when it is expected to be better.

With `curvature` the part of the Hessian that Gauss-Newton leaves out, the residuals times their second
derivatives, is estimated from the Jacobians of the iterations before, as in NL2SOL (Dennis, Gay and Welsch,
ACM Trans. Math. Softw. 7, 1981, [doi:10.1145/355958.355965](https://doi.org/10.1145/355958.355965)). It matters where the
model cannot reach the points, and needs no second derivative. Each iteration takes the model of the loss, with
or without it, that predicted the last step better.
"""
struct LevenbergMarquardtStage <: ChainStage
    acceleration::Bool
    curvature::Bool
end

LevenbergMarquardtStage(; acceleration::Bool = true, curvature::Bool = true) =
    LevenbergMarquardtStage(acceleration, curvature)

"""
    TensorGaussNewtonStage(; memory = :auto)

A tensor method for nonlinear least squares (Bouaricha and Schnabel, SIAM J. Sci. Comput. 21, 1199, 1999,
[doi:10.1137/s1064827596297549](https://doi.org/10.1137/s1064827596297549)): each step minimizes a quadratic model of the residuals,
`r + J d + K[d, d] / 2`, where [`LevenbergMarquardtStage`](@ref) has the linear one. The second derivatives `K` come from
the iterations before (the last `memory` ones; `:auto`, one for each parameter), as the change of the Jacobian along
each step; those authors take them from past values of the residuals. An iteration so costs the same as one of
Levenberg-Marquardt, with nothing else to calculate or to compile.

The past residuals check the second derivative of each point, which is left out where the two do not agree (a point too
far, or one that lost its solution). An iteration without a better step of the quadratic model takes that of the linear
one.
"""
struct TensorGaussNewtonStage <: ChainStage
    memory::Int                         # 0: one for each parameter
end

TensorGaussNewtonStage(; memory::Union{Symbol,Integer} = :auto) =
    TensorGaussNewtonStage(memory_option(memory))

"""
    NewtonStage()

Newton's method on the loss (order 2): the gradient and the Hessian by dual numbers (forward over
forward), damped towards the gradient until the step lowers the loss (a trust region).
"""
struct NewtonStage <: ChainStage end

"""
    ChebyshevStage(; memory = :auto, exact = false)

Chebyshev's method on the loss (order 3): the Newton step `s` corrected by the third derivative,
`s - H⁻¹ T[s, s] / 2`, with `T[s, s]` the gradient of the second derivative of the loss along `s`. A step
that does not lower the loss is replaced by the Newton step. Only for a function of Optimization.jl is it part of
the default chain: the Hessian of an equation of state takes minutes and gigabytes of memory to compile, and
[`TensorGaussNewtonStage`](@ref) needs none.

The third derivative comes from the Hessians of the last `memory` iterations (`:auto`: one for each parameter,
which can see every direction), which are kept (the change of the Hessian along a step is the third derivative
along it; Schnabel and Chow, SIAM J. Optim. 1, 293, 1991, [doi:10.1137/0801020](https://doi.org/10.1137/0801020), use past
iterations in the same spirit), so an iteration costs the same as one of [`NewtonStage`](@ref); the first one is a
Newton step. The gradients of those iterations give the same derivative in another way: an iteration where the
two disagree is too far to be used. `exact = true` calculates it by three levels of
dual numbers, which take long to compile for an equation of state.
"""
struct ChebyshevStage <: ChainStage
    memory::Int                         # 0: one for each parameter
    exact::Bool
end

ChebyshevStage(; memory::Union{Symbol,Integer} = :auto, exact::Bool = false) =
    ChebyshevStage(memory_option(memory), exact)

# The number of iterations that a stage remembers; 0 is one for each parameter.
function memory_option(memory)
    memory === :auto ||
        (memory isa Integer && memory >= 1) ||
        throw(ArgumentError("memory is :auto or at least 1, got $(repr(memory))"))
    return memory === :auto ? 0 : Int(memory)
end

"""
    SolverStage(solver; name)

An algorithm of Optimization.jl as a stage of a [`SolverChain`](@ref) (`OptimizationOptimJL.LBFGS()`,
`NLopt.LN_NELDERMEAD()`, ...), or one of the solvers that the package sets up by name: `:lbfgs`,
`:bobyqa`, `:sbplx`, `:cobyla` (NLopt, without derivatives), `:nomad` (NOMAD, mesh adaptive direct
search), `:cmaes` (CMA-ES, with a fixed seed) and `:global_direct` (DIRECT-L of NLopt over the whole box). `name` is the name in [`RobustSolution`](@ref).
"""
struct SolverStage{A} <: ChainStage
    solver::A
    name::Symbol
end

SolverStage(solver::Symbol; name::Symbol = solver) = SolverStage{Symbol}(solver, name)
SolverStage(solver; name::Symbol = Symbol(lowercase(string(nameof(typeof(solver)))))) =
    SolverStage{typeof(solver)}(solver, name)

# A stage that runs only when the ones before it do not confirm their result (`run_chain!`): the tensor
# stage in the default chain, which rarely lowers what Levenberg-Marquardt found.
struct OnDemandStage{S<:ChainStage} <: ChainStage
    stage::S
end

is_on_demand(::ChainStage) = false
is_on_demand(::OnDemandStage) = true
unwrap_stage(s::ChainStage) = s
unwrap_stage(s::OnDemandStage) = s.stage

stage_name(s::OnDemandStage) = stage_name(s.stage)
stage_kind(s::OnDemandStage) = stage_kind(s.stage)
stage_name(::LevenbergMarquardtStage) = :levenberg_marquardt
stage_name(::TensorGaussNewtonStage) = :tensor_gauss_newton
stage_name(::NewtonStage) = :newton
stage_name(::ChebyshevStage) = :chebyshev
stage_name(s::SolverStage) = s.name

# The kind of a stage: Gauss-Newton and Newton are both of order 2.
stage_kind(::LevenbergMarquardtStage) = :second
stage_kind(::TensorGaussNewtonStage) = :third
stage_kind(::NewtonStage) = :second
stage_kind(::ChebyshevStage) = :third
# NOMAD and CMA-ES are fallbacks: they run when a stage before them fails or leaves points without a
# value, not to confirm a result (see `run_chain!`).
stage_kind(s::SolverStage) =
    s.solver isa Symbol ?
    (
        s.solver === :lbfgs ? :first :
        s.solver === :global_direct ? :global :
        s.solver in (:nomad, :cmaes) ? :fallback : :free
    ) : SciMLBase.requiresgradient(s.solver) ? :first : :free

is_fallback(stage::ChainStage) = stage_kind(stage) === :fallback

# Whether the stage differentiates the loss.
uses_gradient(::ChainStage) = true
uses_gradient(s::SolverStage) = stage_kind(s) === :first

"""
    SolverChain(stages::ChainStage...; global_search = :auto, grid = 7, parcels = :auto)

The default solver of [`fit_parameters`](@ref) (`optimizer = :robust` is `SolverChain()`), also an
algorithm of Optimization.jl: `solve(problem, SolverChain())` on an `OptimizationProblem` with or
without bounds.

Each stage starts from the best point of the ones before, and the chain goes around its stages
until a stage of each other kind (order 2, order 3, a gradient, without derivatives) has confirmed
the result of the last stage that lowered the loss. A stage that fails (a model without dual
numbers in a stage with derivatives, for example) is not tried again. Then the result is probed on
both sides of each parameter, where a solver can stop in front of a step of the loss (a point that
loses its solution), and the chain runs again from a better probe. A search that gets nowhere from
the start ends with DIRECT over the whole box (`global_search = :auto`; `:always`, `:never`).

Without stages, the chain is the one of the problem: for a model with derivatives
[`LevenbergMarquardtStage`](@ref) and BOBYQA of NLopt, which confirms its result without
derivatives (with one parameter, [`InterpolatedGaussNewtonStage`](@ref)), and
[`TensorGaussNewtonStage`](@ref) (steps of higher order from the past Jacobians) only when they
do not confirm each other or Levenberg-Marquardt fails; for a model without them (its parameters cannot carry dual numbers)
[`InterpolatedGaussNewtonStage`](@ref) and BOBYQA. BOBYQA needs two parameters. NOMAD and CMA-ES
follow as fallbacks, run only when the stages before them fail or do not confirm one another. No
stage computes finite differences.
`grid` is the number of values of each parameter in the search of the start of a fit of pairs
(see [`search_problem`](@ref)).

`parcels` is the number of small parcels of the training points that look for the start of [`fit_parameters`](@ref):
each has points of every group, spread over the temperature, and is fitted by Levenberg-Marquardt from a start of its
own. The three results that are the best with all the points take four iterations with all of them, and the best one
starts the chain (the scheme of FAST-LTS, Rousseeuw and Van Driessen 2006, https://doi.org/10.1007/s10618-005-0024-4).
With `:auto` there are 8 parcels, of 20 points or 5 for each free parameter, when the model has derivatives, two
parameters or more are free, the chain has no stages of yours and there are at least twice as many points as the parcels
take. 0 turns them off. A fit that has an `initial` starts there.
"""
struct SolverChain{S<:Union{Nothing,Vector{ChainStage}}} <:
       SciMLBase.AbstractOptimizationAlgorithm
    stages::S
    global_search::Symbol
    grid::Int
    parcels::Union{Symbol,Int}
    function SolverChain(
        stages::S,
        global_search::Symbol,
        grid::Int,
        parcels::Union{Symbol,Int},
    ) where {S}
        global_search in (:auto, :always, :never) || throw(
            ArgumentError(
                "global_search is :auto, :always or :never, got $(repr(global_search))",
            ),
        )
        grid >= 1 || throw(ArgumentError("grid is at least 1, got $grid"))
        parcels === :auto ||
            parcels isa Int && parcels >= 0 ||
            throw(
                ArgumentError(
                    "parcels is :auto or a number of parcels, got $(repr(parcels))",
                ),
            )
        return new{S}(stages, global_search, grid, parcels)
    end
end

SolverChain(
    stages::ChainStage...;
    global_search::Symbol = :auto,
    grid::Integer = 7,
    parcels::Union{Symbol,Integer} = :auto,
) = SolverChain(
    isempty(stages) ? nothing : ChainStage[stages...],
    global_search,
    Int(grid),
    parcels isa Integer ? Int(parcels) : parcels,
)

function Base.show(io::IO, c::SolverChain)
    print(io, "SolverChain(")
    c.stages === nothing ? print(io, "stages of the problem") :
    join(io, (stage_name(s) for s in c.stages), " → ")
    return print(io, ")")
end

SciMLBase.allowsbounds(::SolverChain) = true
SciMLBase.allowscallback(::SolverChain) = true
SciMLBase.requiresgradient(::SolverChain) = false

# The stages of a problem: `hint` is the differentiation of its model. With derivatives,
# Levenberg-Marquardt and a stage without derivatives to confirm it, and the stages of higher order
# only when that does not happen; without, the Gauss-Newton search on interpolated
# residuals and BOBYQA (NLopt; it needs two parameters). Then the fallbacks, each more robust and
# more expensive than the one before: NOMAD and CMA-ES.
function default_stages(hint::Symbol, n::Int)
    fallbacks = ChainStage[SolverStage(:nomad), SolverStage(:cmaes)]
    bobyqa = n >= 2 ? ChainStage[SolverStage(:bobyqa)] : ChainStage[]
    hint === :forward && return ChainStage[
        LevenbergMarquardtStage(),
        (n>=2 ? bobyqa : (InterpolatedGaussNewtonStage(),))...,
        OnDemandStage(TensorGaussNewtonStage()),
        fallbacks...,
    ]
    return ChainStage[InterpolatedGaussNewtonStage(), bobyqa..., fallbacks...]
end

chain_stages(c::SolverChain, hint::Symbol, n::Int) =
    c.stages === nothing ? default_stages(hint, n) : c.stages

# ---- what a stage optimizes ---------------------------------------------------------------------

# A function of Optimization.jl, `f(θ, p)`, as the target of a chain (a `FitProblem` is the other).
struct FunctionTarget{F,P}
    f::F
    p::P
end

target_loss(t::FitProblem, θ, subset::Symbol) = augmented_objective(t, θ; subset)
target_loss(t::FunctionTarget, θ, ::Symbol) = t.f(θ, t.p)

# The stages for a function of Optimization.jl, which has no residuals for the Gauss-Newton stages:
# Chebyshev, with the Hessian, takes the place of the tensor stage and leads the default chain.
function function_stages(stages::Vector{ChainStage})
    needs_residuals(st) =
        st isa
        Union{LevenbergMarquardtStage,TensorGaussNewtonStage,InterpolatedGaussNewtonStage}
    replaced(st) = st isa TensorGaussNewtonStage ? ChebyshevStage(st.memory, false) : st
    leading = ChainStage[replaced(unwrap_stage(st)) for st in stages if is_on_demand(st)]
    kept = filter(st -> !is_on_demand(st) && !needs_residuals(st), stages)
    return ChainStage[leading; kept]
end

# The residuals whose half sum of squares is the loss, or `nothing`.
target_residuals(t::FitProblem, θ, subset::Symbol) = augmented_residuals(t, θ; subset)
target_residuals(::FunctionTarget, θ, ::Symbol) = nothing

"""
    fit_residuals(problem, θ; subset = :train) -> Vector

One residual for each point of `subset`, so that half the sum of their squares is the
[`objective`](@ref) of the parameters `θ`: the deviation of the point times the square root of its
weight, of the balance and of the multiplier of its group (and of `1/n` when the groups count by
their mean). For a loss other than [`SquaredLoss`](@ref) the residual is the signed square root of
twice the loss of the deviation. The element type is the one of `θ`.
"""
function fit_residuals(
    p::FitProblem,
    θ::AbstractVector{T};
    subset::Symbol = :train,
) where {T}
    model = build_model(p, θ)
    data = p.data
    out = T[]
    sizehint!(out, npoints(data, subset))
    for (i, g) in enumerate(data.groups)
        range = subset_range(g, subset)
        n = length(range)
        n == 0 && continue
        calc = group_calculated(g, model, range, T; estimated = Vector{Bool}(undef, n))
        spec = deviation_of(p.deviation, g.property)
        factor = unit_factor(spec)
        c = (isempty(p.balance) ? 1.0 : p.balance[i]) * g.scale * (data.mean ? 1 / n : 1.0)
        weighted = !isempty(g.weights)
        for k = 1:n
            r =
                factor *
                deviation_value(spec.kind, g.y[range[k]], calc[k], spec.alpha, spec.epsilon)
            spec.absolute_value && (r = abs(r))
            v = isnan(r) ? T(p.penalty) : r
            w = weighted ? c * g.weights[range[k]] : c
            push!(out, sqrt(w) * residual_value(p.loss, v))
        end
    end
    return out
end

# The residual of a deviation `v`: `residual_value(loss, v)^2 / 2 == loss_value(loss, v)`.
residual_value(::SquaredLoss, v) = v
residual_value(l::HuberLoss, v) =
    abs(v) <= l.delta ? v : sign(v) * sqrt(2 * l.delta * (abs(v) - l.delta / 2))
residual_value(l::AbstractLoss, v) = sign(v) * sqrt(2 * loss_value(l, v))

# ---- the stages with derivatives ----------------------------------------------------------------

# Iterations of one stage with derivatives.
const TAYLOR_ITERATIONS = 50
# Levenberg-Marquardt and the tensor stage end after this number of iterations in a row that take less than this share
# of the loss each: they follow a valley where the parameters make up for one another.
const SLOW_ITERATIONS = 3
const SLOW_GAIN = 5.0e-5

"""
    record_iteration!(search, z, gradient, iteration) -> Bool

Record an iteration of a stage of a [`SolverChain`](@ref) at the scaled parameters `z`, with the
loss of the best point; `true` when the fit must stop (the budget, the validation, the caller).
"""
function record_iteration!(s, z, gradient, iteration::Int)
    state = (; u = z, iter = iteration, grad = gradient, original = nothing)
    return record!(s.recorder, state, s.loss.best) || finished(s)
end

# The Jacobian of the residuals is taken in blocks of a fixed number of parameters, with one type of dual numbers
# for every fit. The size that ForwardDiff chooses follows the number of free parameters, and its tag the
# function that is derived, so each fit with another number of parameters or another problem compiled the whole
# equation of state again: minutes, for a Jacobian that takes a tenth of a second.
const JACOBIAN_BLOCK = 5
struct ResidualTag end
const JacobianTag = ForwardDiff.Tag{ResidualTag,Float64}
const JacobianDual = ForwardDiff.Dual{JacobianTag,Float64,JACOBIAN_BLOCK}
# ForwardDiff orders the levels of nested dual numbers by when each tag was first compiled, an order that a
# precompiled package does not keep. The parameters of a fit are always the first level: whatever is derived inside a
# model comes after them.
ForwardDiff.:≺(::Type{JacobianTag}, ::Type{ForwardDiff.Tag{F,V}}) where {F,V} = true
ForwardDiff.:≺(::Type{ForwardDiff.Tag{F,V}}, ::Type{JacobianTag}) where {F,V} = false
ForwardDiff.:≺(::Type{JacobianTag}, ::Type{JacobianTag}) = false

"""
    block_jacobian(f, z) -> Matrix{Float64}

The Jacobian of the vector function `f` at `z` by dual numbers, `JACOBIAN_BLOCK` parameters at a time. The last block
carries zeros in the places that are left, so every block has the same type.
"""
function block_jacobian(f::F, z::Vector{Float64}) where {F}
    n = length(z)
    duals = Vector{JacobianDual}(undef, n)
    J = Matrix{Float64}(undef, 0, 0)
    for first_ = 1:JACOBIAN_BLOCK:n
        for i = 1:n
            seed = ntuple(k -> Float64(first_ + k - 1 == i), Val(JACOBIAN_BLOCK))
            duals[i] = JacobianDual(z[i], ForwardDiff.Partials(seed))
        end
        values = f(duals)
        first_ == 1 && (J = Matrix{Float64}(undef, length(values), n))
        fill_block!(J, values, first_)
    end
    return J
end

# The columns of `J` from `first_` on, from the dual numbers of one block (a function of its own, compiled for the
# type of `values`: a residual that does not depend on the parameters can be a plain number).
function fill_block!(J::Matrix{Float64}, values, first_::Int)
    for k = first_:min(first_+JACOBIAN_BLOCK-1, size(J, 2)), i in eachindex(values)
        J[i, k] = ForwardDiff.partials(JacobianTag, values[i], k - first_ + 1)
    end
    return J
end

# The gradient of the loss in the scaled parameters; `nothing` where it is not a number.
function loss_gradient(g, z)
    d = ForwardDiff.gradient(g, z)
    return all(isfinite, d) ? d : nothing
end

# The parameters that one pass of nested dual numbers derives. With all of 10 parameters each number carries 121
# values, and the code of an equation of state for them takes more memory than many computers have to compile;
# with 5 it carries 36, in 4 passes with 1.2 times the operations.
const NESTED_CHUNK = 5
nested_chunk(n::Int) = ForwardDiff.Chunk{cld(n, cld(n, NESTED_CHUNK))}()

# The gradient and the Hessian of the loss by dual numbers (forward over forward), in blocks of parameters;
# `nothing` where they are not numbers. The Hessian is made exactly symmetric.
function loss_derivatives(g, z::Vector{Float64})
    result = ForwardDiff.DiffResults.HessianResult(z)
    config = ForwardDiff.HessianConfig(g, result, z, nested_chunk(length(z)))
    result = ForwardDiff.hessian!(result, g, z, config)
    gr = copy(ForwardDiff.DiffResults.gradient(result))
    H = ForwardDiff.DiffResults.hessian(result)
    (all(isfinite, gr) && all(isfinite, H)) || return nothing
    return gr, (H .+ H') ./ 2
end

# The third derivative of the loss contracted twice with `s`, T[s, s] = ∇(sᵀ ∇²L s): the gradient
# of the second derivative of the loss along `s`, by three levels of dual numbers. `nothing` where
# it is not a number.
function loss_third(g, z::Vector{Float64}, s::Vector{Float64})
    along(x) = ForwardDiff.derivative(
        a -> ForwardDiff.derivative(b -> g(x .+ (a + b) .* s), zero(a)),
        zero(eltype(x)),
    )
    config = ForwardDiff.GradientConfig(along, z, nested_chunk(length(z)))
    T = ForwardDiff.gradient(along, z, config)
    return all(isfinite, T) ? T : nothing
end

# Whether the model has a value at the scaled parameters `z` for as many points as at the best point
# before the stage: a step that loses points is shortened, as one that raises the loss.
keeps_points(s, z) = s.lost < 0 || unsolved_points(s.loss, z .* s.loss.scale) <= s.lost

# The loss fell by less than the tolerance (relative) at an iteration: the stage has converged. A
# loss from iterative solvers has noise in its last digits.
converged(previous, current, s) =
    previous - current <=
    (s.noisy ? ROBUST_NOISE : ROBUST_GAIN) * abs(previous) + ROBUST_ZERO

# The gradients and the Hessians of the last iterations, for the third derivative of the loss without
# calculating it.
struct HessianMemory
    length::Int
    z::Vector{Vector{Float64}}
    gradient::Vector{Vector{Float64}}
    H::Vector{Matrix{Float64}}
end

HessianMemory(length::Int) =
    HessianMemory(length, Vector{Float64}[], Vector{Float64}[], Matrix{Float64}[])

function remember!(m::HessianMemory, z, gradient, H)
    if length(m.z) == m.length
        foreach(popfirst!, (m.z, m.gradient, m.H))
    end
    push!(m.z, z)
    push!(m.gradient, gradient)
    push!(m.H, H)
    return m
end

# How far apart the two estimates of a third derivative may be (a share of the larger one), and the smallest
# singular value of the directions of the past steps, over the largest, that is used.
const MEMORY_AGREEMENT = 0.5
const MEMORY_DIRECTIONS = 0.1

# T[p, p] along the step `p` from a past iteration, in two ways: `2 (g(z - p) - g(z) + H p)` and
# `(H(z) - H(z - p)) p`. They differ by the fourth derivative, `Q[p, p, p] / 6`, so they agree where the third one
# describes the loss from there to here.
function memory_agrees(p, gradient, H, old_gradient, old_H)
    Hp = H * p
    a = 2 .* (old_gradient .- gradient .+ Hp)
    b = Hp .- old_H * p
    return norm(a .- b) <= MEMORY_AGREEMENT * max(norm(a), norm(b))
end

# T[s, s] of `loss_third` from the Hessians of the iterations before: along a past step `p` the third
# derivative is the change of the Hessian, `T[p] ≈ H(z) - H(z - p)`. With `s = q + e`, `q` the part of `s`
# in the space of the past steps, the symmetry of `T` gives `T[s, s] = T[q](s + e) + T[e, e]`, and only the last
# term, of second order in what the past steps do not see, is lost. `nothing` without past steps to use.
function remembered_third(m::HessianMemory, z, gradient, H, s)
    steps = [z .- old for old in m.z]
    used = filter(eachindex(steps)) do k
        !iszero(steps[k]) && memory_agrees(steps[k], gradient, H, m.gradient[k], m.H[k])
    end
    isempty(used) && return nothing
    sizes = [norm(steps[k]) for k in used]
    P = reduce(hcat, (steps[k] ./ n for (k, n) in zip(used, sizes)))
    # (steps that are almost parallel would give large coefficients of opposite signs)
    F = svd(P)
    kept = F.S .> MEMORY_DIRECTIONS * F.S[1]
    α = F.V[:, kept] * ((F.U[:, kept]' * s) ./ F.S[kept])
    v = 2 .* s .- P * α
    T = zeros(length(s))
    for (a, n, k) in zip(α, sizes, used)
        T .+= (a / n) .* (H * v .- m.H[k] * v)
    end
    return T
end

third_derivative(::NewtonStage, g, memory, z, gradient, H, s) = nothing
third_derivative(st::ChebyshevStage, g, memory, z, gradient, H, s) =
    st.exact ? loss_third(g, z, s) : remembered_third(memory, z, gradient, H, s)
memory_length(::NewtonStage, n::Int) = 1
memory_length(st::Union{ChebyshevStage,TensorGaussNewtonStage}, n::Int) =
    st.memory == 0 ? n : st.memory

function stage_solve!(
    st::Union{NewtonStage,ChebyshevStage},
    s,
    lower,
    upper,
    step,
    maxiters,
)
    g = s.loss
    z = clamp.(g.θ ./ g.scale, lower, upper)
    current = g(z)
    previous = current
    μ = 0.0
    memory = HessianMemory(memory_length(st, length(z)))
    for iteration = 1:min(maxiters, TAYLOR_ITERATIONS)
        derivatives = loss_derivatives(g, z)
        derivatives === nothing && return "the gradient or the Hessian is not a number"
        gr, H = derivatives
        size_H = max(maximum(abs, diag(H)), 1.0e-12)
        accepted = false
        for _ = 1:DAMPING_TRIALS
            damped = H + (μ * size_H) * I
            newton = bounded_step(gr, z, lower, upper) do d, i, fixed
                newton_step(damped, gr, d, i, fixed)
            end
            if newton === nothing
                μ = max(DAMPING_UP * μ, DAMPING_START)
                continue
            end
            # a step whose quadratic model expects no gain is a minimum: nothing to evaluate
            expected = -(dot(gr, newton) + dot(newton, H, newton) / 2)
            improves(current, current - expected) || break
            T = third_derivative(st, g, memory, z, gr, H, newton)
            correction =
                T === nothing ? nothing :
                bounded_step(T ./ 2, z .+ newton, lower, upper) do d, i, fixed
                    newton_step(damped, T ./ 2, d, i, fixed)
                end
            corrected = correction === nothing ? newton : newton .+ correction
            steps =
                correction === nothing || !is_small_correction(corrected, newton) ?
                (newton,) : (corrected, newton)
            for d in steps
                trial = clamp.(z .+ d, lower, upper)
                l = g(trial)
                if improves(current, l) && keeps_points(s, trial)
                    remember!(memory, z, gr, H)
                    previous, current, z = current, l, trial
                    accepted = true
                    break
                end
            end
            accepted && break
            μ = max(DAMPING_UP * μ, DAMPING_START)
        end
        accepted || return ""
        μ = μ / DAMPING_DOWN < DAMPING_MIN ? 0.0 : μ / DAMPING_DOWN
        record_iteration!(s, z, gr, iteration) && return ""
        converged(previous, current, s) && return ""
    end
    return ""
end

# A correction of second order is taken only while the series of the step looks convergent: twice its
# size at most this share of the step (Transtrum and Sethna 2012 use 0.75).
const CORRECTION_LIMIT = 0.75
is_small_correction(corrected, step) =
    all(isfinite, corrected) && 2 * norm(corrected .- step) <= CORRECTION_LIMIT * norm(step)

# The step from `z` inside the bounds. `solve(d, i, fixed)` gives the step of the free parameters `i` with those
# of `fixed` at their steps in `d` (`nothing` where the Hessian is not positive). A parameter at a bound that the
# loss pushes outwards stays there, and one whose step crosses a bound stops at it; the others are solved again
# without it. To cut the step at the bounds instead makes a search crawl along them, since the others move for a
# parameter that does not.
function bounded_step(solve::F, gradient, z, lower, upper) where {F}
    n = length(z)
    d = zeros(n)
    held = [
        (z[k] <= lower[k] && gradient[k] > 0) || (z[k] >= upper[k] && gradient[k] < 0)
        for k = 1:n
    ]
    for _ = 1:n
        i, fixed = findall(!, held), findall(held)
        isempty(i) && break
        x = solve(d, i, fixed)
        x === nothing && return nothing
        d[i] .= x
        crossed = false
        for k in i
            lower[k] <= z[k] + d[k] <= upper[k] && continue
            d[k] = clamp(z[k] + d[k], lower[k], upper[k]) - z[k]
            held[k] = crossed = true
        end
        crossed || break
    end
    return d
end

# The Newton step of the free parameters `i`, or `nothing` where the Hessian `H` is not positive.
function newton_step(H, gradient, d, i, fixed)
    C = cholesky!(Symmetric(H[i, i]); check = false)
    issuccess(C) || return nothing
    return .-(C \ (gradient[i] .+ H[i, fixed] * d[fixed]))
end

# The damped Gauss-Newton equations of one Jacobian for several dampings and residuals: the points
# are reduced once, to the `R` of `J = Q R`, and each step solves a system of the size of the parameters.
struct GaussNewton{Q}
    J::Matrix{Float64}
    Q::Q
    R::Matrix{Float64}
    d::Vector{Float64}                  # the damping of each parameter (Marquardt)
end

function GaussNewton(J::Matrix{Float64})
    F = qr(J)
    squares = vec(sum(abs2, J; dims = 1))
    d = sqrt.(max.(squares, 1.0e-12 * max(1.0, maximum(squares; init = 0.0))))
    return GaussNewton(J, F.Q, F.R, d)
end

# The step of the free parameters `i` that minimizes `|r + J step|² + μ |d step|²`, with those of `fixed` at
# their steps in `d`. `b` is `Q' r`.
function free_step(s::GaussNewton, ::Nothing, gradient, b, μ, d, i, fixed)
    A = [s.R[:, i]; sqrt(μ) * Diagonal(s.d[i])]
    return qr!(A) \ [.-(b .+ s.R[:, fixed] * d[fixed]); zeros(length(i))]
end

# The same with the curvature `S` of the residuals; `nothing` where the Hessian is not positive. (In units of
# the damping of each parameter, so that the factorization sees one scale.)
function free_step(s::GaussNewton, S::Matrix{Float64}, gradient, b, μ, d, i, fixed)
    H = s.R' * s.R .+ S
    D = s.d[i]
    M = Symmetric((H[i, i] ./ D) ./ D' + μ * I)
    C = cholesky!(M; check = false)
    issuccess(C) || return nothing
    return .-(C \ ((gradient[i] .+ H[i, fixed] * d[fixed]) ./ D)) ./ D
end

# The damped step from `z` of the residuals `r`, with the curvature `S` or without it (`nothing`).
function damped_step(s::GaussNewton, S, gradient, r, μ, z, lower, upper)
    b = (s.Q'*r)[1:size(s.R, 1)]
    return bounded_step(gradient, z, lower, upper) do d, i, fixed
        free_step(s, S, gradient, b, μ, d, i, fixed)
    end
end

# From the Jacobian of the residuals (whose half squares are the loss) to that of the reweighted
# deviations `√w v`, in place, and these. Both have the gradient of the loss; the linear model of the first
# one steps to about twice the distance where a Huber loss is not quadratic, and the one of the second
# is a bound of the loss there.
function reweight!(J, e::FitEvaluation, roots::Vector{Float64})
    r = roots .* e.deviations
    @inbounds for i in eachindex(r)
        k = iszero(r[i]) ? 1.0 : e.residuals[i] / r[i]
        k == 1.0 || (view(J, i, :) .*= k)
    end
    return r
end

# What a stage on the residuals knows of their curvature, besides the linear model of Gauss-Newton:
#   - `remember!(c, z, J, roots, now, r, gradient, old)`: learn from the step from `old` to `z`;
#   - `curved_step(c, system, gradient, r, μ, z, lower, upper)`: the damped step with it, or `nothing`;
#   - `curved_loss(c, r, J, d)`: half the sum of the squares of the residuals that it expects after the step `d`.
struct NoCurvature end

remember!(c::NoCurvature, args...) = c
curved_step(::NoCurvature, args...) = nothing
curved_loss(::NoCurvature, r, J, d) = sum(abs2, r .+ J * d) / 2

# The estimate `S` of the part of the Hessian that Gauss-Newton leaves out, the sum of the residuals times
# their second derivatives.
mutable struct ResidualCurvature
    S::Matrix{Float64}
end

ResidualCurvature(n::Int) = ResidualCurvature(zeros(n, n))

# The factor that takes a past deviation of each point to the weight of now.
weight_ratio(roots, old_roots) = [b > 0 ? a / b : 0.0 for (a, b) in zip(roots, old_roots)]

# From the Jacobians of the reweighted deviations before (`old`) and after the step `p` (`J`): `S p` is the
# change of the Jacobian times the residuals `r`, with the weights of now. The update is that of Dennis, Gay
# and Welsch: symmetric, the closest one to the `S` before, which is first made smaller where it was too large
# (the residuals shrink along a fit).
function remember!(c::ResidualCurvature, z, J, roots, now, r, gradient, old)
    p = z .- old.z
    y = gradient .- old.gradient
    yp = dot(y, p)
    yp > 1.0e-12 * norm(y) * norm(p) || return c
    target = gradient .- old.J' * (r .* weight_ratio(roots, old.roots))
    Sp = c.S * p
    pSp = dot(p, Sp)
    τ = iszero(pSp) ? 1.0 : min(1.0, abs(dot(p, target) / pSp))
    e = target .- τ .* Sp
    S = τ .* c.S .+ (e * y' .+ y * e') ./ yp .- (dot(p, e) / yp^2) .* (y * y')
    all(isfinite, S) && (c.S = S)
    return c
end

curved_step(c::ResidualCurvature, system, gradient, r, μ, z, lower, upper) =
    damped_step(system, c.S, gradient, r, μ, z, lower, upper)
curved_loss(c::ResidualCurvature, r, J, d) = sum(abs2, r .+ J * d) / 2 + dot(d, c.S, d) / 2

# The second derivatives of the residuals from the last iterations. Along the unit direction `k` of a past step,
# `K[k]` is the matrix `A[k]` (a row for each point, a column for each parameter); `C` gives the coordinates of a
# step in those directions, the columns of `P`.
mutable struct ResidualHistory
    const length::Int
    const past::Vector{
        @NamedTuple{
            z::Vector{Float64},
            J::Matrix{Float64},
            roots::Vector{Float64},
            deviations::Vector{Float64},
        },
    }
    A::Vector{Matrix{Float64}}
    P::Matrix{Float64}
    C::Matrix{Float64}
end

ResidualHistory(length::Int) =
    ResidualHistory(length, [], Matrix{Float64}[], zeros(0, 0), zeros(0, 0))

function remember!(c::ResidualHistory, z, J, roots, now, r, gradient, old)
    length(c.past) == c.length && popfirst!(c.past)
    push!(c.past, (; old.z, old.J, old.roots, old.deviations))
    empty!(c.A)
    directions = Vector{Float64}[]
    for e in c.past
        p = z .- e.z
        size = norm(p)
        iszero(size) && continue
        K = J .- weight_ratio(roots, e.roots) .* e.J
        # K[p, p] of each point from the Jacobians and from the values, as for the Hessians (`memory_agrees`)
        a, b = K * p, 2 .* (roots .* e.deviations .- r .+ J * p)
        for i in eachindex(a)
            agree = abs(a[i] - b[i]) <= MEMORY_AGREEMENT * max(abs(a[i]), abs(b[i]))
            K[i, :] .*= agree ? 1 / size : 0.0
        end
        all(isfinite, K) || continue
        push!(directions, p ./ size)
        push!(c.A, K)
    end
    isempty(directions) && return c
    c.P = reduce(hcat, directions)
    F = svd(c.P)
    kept = F.S .> MEMORY_DIRECTIONS * F.S[1]
    c.C = F.V[:, kept] * (F.U[:, kept]' ./ F.S[kept])
    return c
end

# The quadratic model of the residuals at the step `d`, and its Jacobian. With `d = q + e`, `q` in the space of the
# past steps, `K[d, d] = K[q](d + e) + K[e, e]`, and the last term, which they do not see, is left out.
function quadratic_model(c::ResidualHistory, r, J, d)
    α = c.C * d
    v = 2 .* d .- c.P * α
    m = r .+ J * d
    Jm = copy(J)
    turn = (2I - c.P * c.C) ./ 2
    for (k, A) in enumerate(c.A)
        Av = A * v ./ 2
        m .+= α[k] .* Av
        Jm .+= Av * c.C[k, :]' .+ α[k] .* (A * turn)
    end
    return m, Jm
end

# The sum of the residuals `m` of the quadratic model times their second derivatives, which are constant.
function model_curvature(c::ResidualHistory, m)
    W = reduce(hcat, (A' * m for A in c.A))
    M = c.C' * W' * (2I - c.P * c.C)
    return (M .+ M') ./ 2
end

curved_loss(c::ResidualHistory, r, J, d) =
    isempty(c.A) ? sum(abs2, r .+ J * d) / 2 :
    sum(abs2, first(quadratic_model(c, r, J, d))) / 2

# Iterations for the minimum of the quadratic model, where nothing of the equation of state is evaluated.
const MODEL_ITERATIONS = 10

# The minimum of the damped quadratic model, from the step of the linear one, by Newton inside the bounds
# (Gauss-Newton where the Hessian is not positive).
function curved_step(c::ResidualHistory, system, gradient, r, μ, z, lower, upper)
    isempty(c.A) && return nothing
    D = sqrt(μ) .* system.d
    cost(m, d) = sum(abs2, m) + sum(abs2, D .* d)
    d = damped_step(system, nothing, gradient, r, μ, z, lower, upper)
    m, Jm = quadratic_model(c, r, system.J, d)
    all(isfinite, m) || return nothing
    for _ = 1:MODEL_ITERATIONS
        rows, residuals = [Jm; Diagonal(D)], [m; D .* d]
        equations, slope = GaussNewton(rows), rows' * residuals
        change = damped_step(
            equations,
            model_curvature(c, m),
            slope,
            residuals,
            0.0,
            z .+ d,
            lower,
            upper,
        )
        if change === nothing
            change =
                damped_step(equations, nothing, slope, residuals, 0.0, z .+ d, lower, upper)
        end
        all(isfinite, change) || break
        before, gained = cost(m, d), false
        for _ = 1:5
            next = d .+ change
            m2, J2 = quadratic_model(c, r, system.J, next)
            if cost(m2, next) < before
                d, m, Jm, gained = next, m2, J2, true
                break
            end
            change ./= 4
        end
        (gained && cost(m, d) < (1 - 1.0e-6) * before) || break
    end
    return d
end

curvature_of(st::LevenbergMarquardtStage, n::Int) =
    st.curvature ? ResidualCurvature(n) : NoCurvature()
curvature_of(st::TensorGaussNewtonStage, n::Int) = ResidualHistory(memory_length(st, n))

# Whether a step is bent with the residuals of the step itself (`accelerated_step`).
uses_acceleration(st::LevenbergMarquardtStage) = st.acceleration
uses_acceleration(::TensorGaussNewtonStage) = true

function stage_solve!(
    st::Union{LevenbergMarquardtStage,TensorGaussNewtonStage},
    s,
    lower,
    upper,
    step,
    maxiters,
)
    g = s.loss
    residuals(z) = target_residuals(g.problem, z .* g.scale, g.subset)
    # (a loss that was just calculated has its residuals: nothing is evaluated again)
    known(z) = known_evaluation(g.memo, z .* g.scale, g.subset)
    g.problem isa FitProblem || return "the problem has no residuals"
    z = clamp.(g.θ ./ g.scale, lower, upper)
    current = g(z)
    previous = current
    μ = DAMPING_START
    curvature = curvature_of(st, length(z))
    active = st isa TensorGaussNewtonStage
    old = nothing                       # the point before the last step
    slow = 0                            # the last iterations with almost no gain
    for iteration = 1:min(maxiters, TAYLOR_ITERATIONS)
        now = known(z)
        now === nothing && return "the model has no value at the start of the step"
        all(isfinite, now.residuals) || return "the residuals are not numbers"
        J = block_jacobian(residuals, z)
        all(isfinite, J) || return "the Jacobian is not a number"
        roots = sqrt.(now.weights)
        r = reweight!(J, now, roots)
        half = sum(abs2, r) / 2
        gradient = J' * r
        system = GaussNewton(J)
        old === nothing || remember!(curvature, z, J, roots, now, r, gradient, old)
        curved = active
        accepted = false
        for _ = 1:DAMPING_TRIALS
            bent_step =
                curved ? curved_step(curvature, system, gradient, r, μ, z, lower, upper) :
                nothing
            curved = bent_step !== nothing
            d =
                bent_step === nothing ?
                damped_step(system, nothing, gradient, r, μ, z, lower, upper) : bent_step
            linear = r .+ J * d
            # what the two models of the loss expect
            plain = current + sum(abs2, linear) / 2 - half
            bent = current + curved_loss(curvature, r, J, d) - half
            if curved && !improves(current, bent)
                curved = false
                continue
            end
            if !improves(current, curved ? bent : plain)
                # the linear model expects no gain: a minimum, with nothing to evaluate
                break
            end
            trial = clamp.(z .+ d, lower, upper)
            l = g(trial)
            taken = improves(current, l) && keeps_points(s, trial)
            # the model that was closer to this loss gives the next steps
            isfinite(l) && (active = abs(bent - l) < abs(plain - l))
            # (the curvature already bends the step)
            tried = uses_acceleration(st) && !curved ? known(trial) : nothing
            if tried !== nothing
                bend = roots .* tried.deviations
                second = accelerated_step(system, μ, z, d, linear, bend, l, lower, upper)
                if second !== nothing && improves(taken ? l : current, second.expected)
                    l2 = g(second.z)
                    if improves(taken ? l : current, l2) && keeps_points(s, second.z)
                        trial, l, taken = second.z, l2, true
                    end
                end
            end
            if taken
                old = (; z, J, roots, gradient, now.deviations)
                previous, current, z = current, l, trial
                accepted = true
                μ = max(μ / DAMPING_DOWN, DAMPING_MIN)
                break
            end
            if curved
                # the step of Gauss-Newton at the same damping, before a shorter one
                curved = false
                continue
            end
            μ *= DAMPING_UP
        end
        accepted || return ""
        record_iteration!(s, z, gradient, iteration) && return ""
        converged(previous, current, s) && return ""
        slow = previous - current <= SLOW_GAIN * abs(previous) ? slow + 1 : 0
        slow >= SLOW_ITERATIONS && return ""
    end
    return ""
end

# The step `d` with its geodesic acceleration: what the residuals at `z + d` have over the linear model is
# half their second derivative along `d`, and the same equations solved for it bend the step along the
# valley. Nothing is evaluated here; `expected` is the loss that the residuals with that curvature
# give. `nothing` when the correction is not small.
function accelerated_step(system::GaussNewton, μ, z, d, linear, r_trial, l, lower, upper)
    all(isfinite, r_trial) || return nothing
    curved = r_trial .- linear
    a = damped_step(system, nothing, system.J' * curved, curved, μ, z .+ d, lower, upper)
    bent = d .+ a
    is_small_correction(bent, d) || return nothing
    next = clamp.(z .+ bent, lower, upper)
    expected =
        l + (sum(abs2, r_trial .+ system.J * (next .- z .- d)) - sum(abs2, r_trial)) / 2
    return (; z = next, expected)
end

# ---- the chain as an algorithm of Optimization.jl -----------------------------------------------

function SciMLBase.__solve(
    prob::SciMLBase.OptimizationProblem,
    alg::SolverChain,
    args...;
    maxiters::Union{Nothing,Integer} = nothing,
    callback = nothing,
    kwargs...,
)
    θ0 = Vector{Float64}(prob.u0)
    n = length(θ0)
    lower = prob.lb === nothing ? fill(-Inf, n) : Vector{Float64}(prob.lb)
    upper = prob.ub === nothing ? fill(Inf, n) : Vector{Float64}(prob.ub)
    budget = maxiters === nothing ? 1000 : Int(maxiters)
    s = parameter_scale(θ0, lower, upper, :auto)
    lo, hi = search_box(θ0, lower, upper, s)
    guarded = GuardedLoss(FunctionTarget(prob.f.f, prob.p), s, :train, θ0)
    recorder = Recorder(
        nothing,
        nothing,
        s,
        :none,
        false,
        nothing,
        1,
        FitMonitor(StopRules(; maxiters = budget)),
    )
    search = RobustSearch(
        guarded,
        lower ./ s,
        upper ./ s,
        :forward,
        false,
        :auto,
        recorder,
        function_stages(chain_stages(alg, :forward, n)),
        budget,
        empty(eltype(fieldtype(RobustSolution, :stages))[]),
        false,
        -1,
        copy(θ0),
        nothing,
    )
    callback === nothing || (
        recorder.user =
            (state, l) -> callback(state, l) === true && (search.stopped = true)
    )
    time = @elapsed begin
        guarded(θ0 ./ s)
        confirmed = run_probed_chain!(search, lo, hi)
        if (
            alg.global_search === :always ||
            alg.global_search === :auto &&
            !any_gain(search) &&
            all(isfinite, lower) &&
            all(isfinite, upper)
        ) && !finished(search)
            run_stage!(
                search,
                SolverStage(:global_direct);
                maxiters = min(remaining(search), ROBUST_GLOBAL * (n + 1)),
                lower = lo ./ s,
                upper = hi ./ s,
            ) && (
                confirmed = run_probed_chain!(search, lo, hi; step = ROBUST_CHECK_STEP)
            )
        end
    end
    retcode =
        search.stopped ? SciMLBase.ReturnCode.Terminated :
        confirmed ? SciMLBase.ReturnCode.Success :
        remaining(search) <= 0 ? SciMLBase.ReturnCode.MaxIters :
        SciMLBase.ReturnCode.Stalled
    stats = SciMLBase.OptimizationStats(;
        iterations = recorder.monitor.iterations,
        time,
        fevals = guarded.evaluations,
    )
    return SciMLBase.build_solution(
        SciMLBase.DefaultOptimizationCache(prob.f, prob.p),
        alg,
        guarded.θ,
        guarded.best;
        retcode,
        original = RobustSolution(search.stages, 0, 0),
        stats,
    )
end
