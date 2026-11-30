```@meta
CurrentModule = ThermophysicalDB
```

# [Fitting a Tammann–Tait equation](@id tutorial_tait_fit)

The Tammann–Tait equation describes the density of a liquid under pressure,

```math
\rho(T, p) = \frac{\rho_0(T)}{1 - C \ln\dfrac{B(T) + p}{B(T) + p_0}} ,
```

where ``\rho_0(T)`` is the density along the reference isobar ``p_0`` and ``B(T)`` has the dimension of a pressure. ``\rho_0`` and ``B`` are polynomials in ``T - T_\mathrm{ref}``, and the degrees are a choice of the modeller. This page builds the equation with degrees that can be changed, fits it with the tools of the package and checks the result. The blocks are not executed by the documentation, because the solvers are optional packages; the complete script is [`examples/tammann_tait.jl`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/blob/main/examples/tammann_tait.jl).

## The pieces

A fit has four parts: the data ([`fit_data`](@ref)), a function that builds the model from the parameters, the parameters with their bounds ([`ParameterSpace`](@ref)) and the solver ([`fit_parameters`](@ref)). The solver comes from [Optimization.jl](https://docs.sciml.ai/Optimization/stable/) and loads with it; the derivatives through the model come from ForwardDiff.jl.

```julia
using ThermophysicalDB
using Optimization, OptimizationOptimJL, ForwardDiff
```

## The equation with the degrees of your choice

The coefficients are named `a0, a1, …` for ``\rho_0`` and `b0, b1, …` for ``B``; the degrees are two constants.

```julia
const DEG_RHO0 = 2          # degree of rho0(T)
const DEG_B = 2             # degree of B(T)
const T_REF = 300.0         # K
const P_REF = 1.0e5         # Pa

rho0_coeffs(p) = ntuple(i -> getfield(p, Symbol(:a, i - 1)), DEG_RHO0 + 1)
b_coeffs(p) = ntuple(i -> getfield(p, Symbol(:b, i - 1)), DEG_B + 1)

function tait_density(P, T, p)
    t = T - T_REF
    rho0 = evalpoly(t, rho0_coeffs(p))
    B = evalpoly(t, b_coeffs(p))                 # in MPa
    return rho0 / (1 - p.c * log((B + P / 1.0e6) / (B + P_REF / 1.0e6)))
end

build(p) = FunctionModel("Mass density" => ((P, T) -> tait_density(P, T, p)))
```

A model works in SI: the pressure arrives in pascal and the temperature in kelvin, and the density leaves in kg/m³. `evalpoly` takes the coefficients as a tuple, so the whole function is allocation-free and the derivatives pass through it. To use another form of ``B(T)`` (an exponential, ``B = b_0 \exp(-b_1 t)``, for instance) change only `tait_density`.

## The parameters

[`ParameterSpace`](@ref) takes `name => (initial, lower, upper)` for the fitted parameters and `name => value` for those that stay fixed. The pairs are built from the degrees:

```julia
function make_space(rho_ref, b_ref)
    pairs = Pair{Symbol,Any}[]
    for i = 0:DEG_RHO0
        init = i == 0 ? rho_ref : 0.0
        scale = i == 0 ? 0.3 * rho_ref : 10.0^(-i) * 10
        push!(pairs, Symbol(:a, i) => (init, init - scale, init + scale))
    end
    for i = 0:DEG_B
        init = i == 0 ? b_ref : 0.0
        scale = i == 0 ? 0.9 * b_ref : 10.0^(-i) * 10
        push!(pairs, Symbol(:b, i) => (init, i == 0 ? 1.0 : init - scale, init + scale))
    end
    push!(pairs, :c => (0.09, 0.01, 0.3))
    return ParameterSpace(pairs...)
end
```

Fixing a parameter is `ParameterSpace(pairs...; fixed = (:b2,))` with a value for `b2`. The fixed ones stay out of the optimization and are in the model.

## The data and the fit

With the real database the points come from [`points`](@ref) with the filters of the other tutorials (one component, `property = "Mass density"`, the liquid phase). [`fit_data`](@ref) needs a model only to learn which conditions each property needs; the split is in the points, at random and stratified by article by default (`split_by = :stratified`), so that an article with an offset against the others does not fake a deviation of the validation. `split_by = :point` draws from all the points without stratifying, and `split_by = :reference` keeps whole articles apart (the harder test of extrapolation to another laboratory).

```julia
pts = points(db; component = "…", property = "Mass density", phase = "Liquid")
data = fit_data(pts, build(start); split = (0.7, 0.15, 0.15), seed = 1)

problem = FitProblem(data, build, make_space(850.0, 80.0); loss = HuberLoss(1.0))
result = fit_parameters(problem; optimizer = OptimizationOptimJL.LBFGS(), maxiters = 2000)
```

The deviation that the loss uses is the relative one, ``100(\rho_\mathrm{exp} - \rho_\mathrm{calc})/\rho_\mathrm{exp}``, and `HuberLoss` limits the weight of the points that are far from the model. `SquaredLoss()` is the least-squares loss. `result` has the parameters, the loss of the training, validation and test points and the return code of the solver; `build_model(result)` gives the model, which the figures of the manual accept.

## Other solvers and checks

- Derivative-free: `fit_parameters(problem; optimizer = NelderMead(), ad = nothing, bounds = false)`. This solver takes no bounds, so a bad step can leave the physical region; the objective then returns a large penalty for the points where the model gives `NaN`.
- Global or heuristic solvers (`OptimizationBBO`, `OptimizationMetaheuristics`) take `ad = nothing` and the bounds of the space.
- The parameters ``B`` and ``C`` are correlated, which is the usual reason for a flat objective: if the fit moves along a valley, fix ``C`` or lower the degree of ``B(T)``.
- A training loss far below the validation loss means too many parameters for the data; a validation loss much larger when the split is by article points to the offset of one article.
