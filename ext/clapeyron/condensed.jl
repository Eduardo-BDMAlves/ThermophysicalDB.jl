# The temperatures of the equilibria between condensed phases: two liquids, and a liquid and a crystal.
#
# Clapeyron solves both (`LLE_temperature`, `sle_solubility_T`). This file gives it the start, checks the
# solution and, for the solid, carries the derivatives in the parameters of a fit.

const LIQUID_LIQUID = "Liquid-liquid equilibrium temperature"
const SOLID_LIQUID = "Solid-liquid equilibrium temperature"
const LIQUID_FRACTION = ThermophysicalDB.LIQUID_FRACTION
const SOLUBILITY = ThermophysicalDB.SOLUBILITY
const SATURATION = ThermophysicalDB.SATURATION
const CRYSTAL_PROPERTIES = (SOLUBILITY, SATURATION)
const BINODAL = ThermophysicalDB.BINODAL

# ---- two liquids ------------------------------------------------------------------------------

# The temperatures of the search for two liquids, as factors of the measured one. The two liquids of a
# model can end below the measured temperature (an upper consolute point) or begin above it.
const LIQUID_SEARCH = (1.0, 0.97, 1.03, 0.92, 1.08, 0.85, 1.15, 0.75, 1.3)
# without a measured temperature the search starts here
const LIQUID_START = 298.15
# a solution farther than this factor from the start is not the measured point
const FARTHEST_TEMPERATURE = 1.5

# The start of `LLE_temperature` at the temperature `T`, from the flash of Clapeyron: the temperature, the
# logarithms of the volumes of the two liquids and the composition of the one that is not `z`.
function liquid_start(primal, p, T, z)
    found =
        search_two_phases(primal, T, p, z, first(FLASH_SUBSTITUTIONS); equilibrium = :lle)
    found === nothing && return nothing
    a, b = last(found).compositions
    w = sum(abs2, a .- z) > sum(abs2, b .- z) ? a : b
    v, vw = (Clapeyron.volume(primal, p, T, x; phase = :liquid) for x in (z, w))
    all(x -> isfinite(x) && x > 0, (v, vw)) || return nothing
    return Float64[T, log10(v), log10(vw), w[1:(end-1)]...]
end

"""
    liquid_liquid_state(model, p, z, guess) -> Union{Nothing,Tuple}

The temperature at which the liquid of composition `z` begins to separate at the pressure `p`, with the
volumes of the two liquids and the composition of the second one, or `nothing` when the model has no such point
near `guess` (the measured temperature, in a fit). Clapeyron solves the point (`LLE_temperature`) from the
two liquids that its flash finds near `guess`. The state is in plain numbers, without the derivatives in the
parameters of `model` (see [`liquid_liquid_temperature`](@ref)).
"""
function liquid_liquid_state(model, p, z, guess::Real = NaN)
    T0 = isfinite(guess) && guess > 0 ? Float64(guess) : LIQUID_START
    primal = Clapeyron.Solvers.primalval(model)
    for factor in LIQUID_SEARCH
        start = try
            liquid_start(primal, p, factor * T0, z)
        catch err
            numerical_failure(err) || rethrow()
            nothing
        end
        start === nothing && continue
        state = state_or_nothing(primal, p, z) do model, p, z
            Clapeyron.LLE_temperature(model, p, z; v0 = start)
        end
        state === nothing && continue
        T, w = first(state), last(state)
        T0 / FARTHEST_TEMPERATURE < T < T0 * FARTHEST_TEMPERATURE || continue
        # equal phases are a solution at any temperature
        all(isfinite, w) && maximum(abs, w .- z) > SAME_LIQUID && return state
    end
    return nothing
end

# two liquids closer than this in every mole fraction are taken as one
const SAME_LIQUID = 1.0e-3

# The condition of equilibrium of the liquid `z` and the second liquid `w` that begins to form, zero at the
# temperature of the equilibrium: `sum(w[i] * (ln f[i](z) - ln f[i](w)))`.
function liquid_condition(model, p, T, z, w)
    a = Clapeyron.fugacity_coefficient(model, p, T, z; phase = :liquid)
    b = Clapeyron.fugacity_coefficient(model, p, T, w; phase = :liquid)
    # a component that the mixture does not have
    return sum(
        iszero(w[i]) ? zero(a[i]) : w[i] * (log(a[i] * z[i]) - log(b[i] * w[i])) for
        i in eachindex(w)
    )
end

"""
    liquid_liquid_temperature(model, p, z; guess)

The temperature of [`liquid_liquid_state`](@ref), or `NaN`. The derivatives in the parameters of a fit come from the
condition of equilibrium `F(T, θ) = 0`: `dT/dθ = -(∂F/∂θ) / (∂F/∂T)`, one step of Newton from the solution. The
composition of the second liquid changes `F` only in second order (the equation of Gibbs and Duhem), so it stays.
"""
function liquid_liquid_temperature(model, p, z; guess::Real = NaN)
    state = liquid_liquid_state(model, p, z, guess)
    state === nothing && return NaN
    T, w = first(state), last(state)
    F = liquid_condition(model, p, T, z, w)
    primal = Clapeyron.Solvers.primalval(model)
    slope = ForwardDiff.derivative(T -> liquid_condition(primal, p, T, z, w), T)
    isfinite(slope) && !iszero(slope) || return NaN
    return T - F / slope
end

# The feeds of the search for the two liquids of a binary next to `z`. A measured liquid is at the edge of the
# region of two liquids, where a model can have one phase, so the others are between `z` and the other side.
function liquid_feeds(z)
    present = findall(>(0), z)
    length(present) == 2 || return (z,)
    i, j = z[present[1]] <= z[present[2]] ? present : reverse(present)
    x = z[i] / (z[i] + z[j])
    return map((x, (x + 0.5) / 2, 0.5, x / 2, 1 - x)) do w
        feed = zeros(typeof(x), length(z))
        feed[i], feed[j] = w, 1 - w
        return feed
    end
end

# The mole fraction of the component `k` of the liquid next to `z` when the mixture separates at `(T, p)`: the
# property that a model of activity coefficients gives, since `LLE_temperature` needs an equation of state.
function liquid_fraction(model, T, p, k, z)
    primal = Clapeyron.Solvers.primalval(model)
    for substitutions in FLASH_SUBSTITUTIONS, inner in liquid_feeds(z)
        found = search_two_phases(primal, T, p, inner, substitutions; equilibrium = :lle)
        found === nothing && continue
        feed, result = found
        # once more from the solution, for the derivatives in the parameters
        method = Clapeyron.MichelsenTPFlash(;
            equilibrium = :lle,
            flash_result = result,
            second_order = true,
        )
        state = two_phases(clapeyron_flash(model, T, p, feed, method))
        state === nothing && continue
        a, b = state
        own = sum(abs2, a .- z) <= sum(abs2, b .- z) ? a : b
        return component_fraction(own, k)
    end
    return NaN
end

# ---- a liquid and a crystal -------------------------------------------------------------------
# The solid of a mixture is in the options of its `ClapeyronModel`: the fits change the fluid, and every
# other property is that of the fluid.

solid_of(m::ClapeyronModel) = get(m.options, :solid, nothing)

# The fluid of a `CompositeModel` of a mixture as a model of the package, with the solid in its options.
function split_solid(model::Clapeyron.CompositeModel)
    fluid = model.fluid
    # the solubilities depend on the activity model alone
    fluid isa Clapeyron.GammaPhi && (fluid = fluid.activity)
    solid = (;
        model = model.solid,
        mapping = model.mapping,
        reference = model.solid_reference_state,
    )
    return fluid, solid
end

has_mixture_solid(model) = false
has_mixture_solid(model::Clapeyron.CompositeModel) =
    model.solid !== nothing && length(model.components) > 1

with_solid(fluid, components, solid) =
    Clapeyron.CompositeModel(components, fluid, solid.model, solid.mapping, solid.reference)

"""
    Clapeyron.CompositeModel(m::ClapeyronModel)

The model of Clapeyron with the fluid and the solid of `m`, a mixture made from a `CompositeModel` or
fitted with `solid = ...`.
"""
function Clapeyron.CompositeModel(m::ClapeyronModel)
    solid = solid_of(m)
    solid === nothing && throw(ArgumentError("the model has no solid"))
    return with_solid(m.model, m.components, solid)
end

# The condition of equilibrium of the crystal `j` and the liquid `z`, the logarithm of a ratio of activities: zero
# at the temperature of the equilibrium.
function solid_condition(model, p, T, z, j::Int)
    F = Vector{Base.promote_eltype(model.fluid, T, z)}(undef, 1)
    Clapeyron.obj_sle_solubility_T(F, model, p, T, z, j)
    return F[1]
end

# the condition of a solution of the solver of Clapeyron, which returns its last step also when it fails
const SOLID_TOLERANCE = 1.0e-6

"""
    solid_liquid_temperature(model, p, z; guess)

The temperature at which the first crystal is in equilibrium with the liquid `z` at the pressure `p`: the
highest one of the crystals of `model`, a `CompositeModel` with a solid. Clapeyron solves it
(`sle_solubility_T`). Its solver returns plain numbers, so the derivatives in the parameters of a fit come from
the condition of equilibrium `F(T, θ) = 0`: `dT/dθ = -(∂F/∂θ) / (∂F/∂T)`, one step of Newton from the solution.
"""
function solid_liquid_temperature(model, p, z; guess::Real = NaN)
    model isa Clapeyron.CompositeModel || return NaN
    primal = primal_composite(model)
    names = Clapeyron.component_list(model.solid)
    absent = iszero.(z)
    # the condition of Clapeyron has no value without one of the components, so the liquid has a trace of it
    z = [iszero(x) ? x + DILUTE_TRACE : x for x in z]
    best, crystal = NaN, 0
    for j in eachindex(names)
        # a crystal of a component that the liquid does not have
        any(k -> absent[k], first(Clapeyron.sle_mapping(primal, j))) && continue
        T = crystal_temperature(primal, p, z, j, names[j], guess)
        isfinite(T) && !(T <= best) && ((best, crystal) = (T, j))
    end
    crystal == 0 && return NaN
    F = solid_condition(model, p, best, z, crystal)
    slope = ForwardDiff.derivative(T -> solid_condition(primal, p, T, z, crystal), best)
    isfinite(slope) && !iszero(slope) || return NaN
    return best - F / slope
end

function crystal_temperature(primal, p, z, j::Int, name, guess)
    reference = Clapeyron.sle_T_ref(primal.solid)
    for start in (reference === nothing ? NaN : Float64(reference[j]), Float64(guess))
        isfinite(start) || continue
        T = try
            Clapeyron.sle_solubility_T(primal, z, p; solute = [name], x0 = [start])
        catch err
            numerical_failure(err) || rethrow()
            NaN
        end
        isfinite(T) && T > 0 || continue
        abs(solid_condition(primal, p, T, z, j)) < SOLID_TOLERANCE && return T
    end
    return NaN
end

# The composite model with a fluid of plain numbers.
primal_composite(model::Clapeyron.CompositeModel) = with_solid(
    Clapeyron.Solvers.primalval(model.fluid),
    model.components,
    (;
        model = model.solid,
        mapping = model.mapping,
        reference = model.solid_reference_state,
    ),
)

"""
    crystal_solubility(model, p, T, k, z; guess)

The mole fraction of the component `k` in the liquid saturated with its crystal at the pressure `p` and the temperature
`T`; `z` is the composition of the solvent, and the amount of `k` in it does not count. `NaN` without a crystal of `k`
alone, and above its melting temperature. Clapeyron solves it (`sle_solubility`), and the derivatives in the
parameters of a fit come from the condition of equilibrium at the solution, as in [`solid_liquid_temperature`](@ref).
"""
function crystal_solubility(model, p, T, k, z; guess::Real = NaN)
    model isa Clapeyron.CompositeModel || return NaN
    solute = Int(k)
    1 <= solute <= length(z) || return NaN
    primal = primal_composite(model)
    names = Clapeyron.component_list(model.solid)
    j = findfirst(eachindex(names)) do j
        first(Clapeyron.sle_mapping(primal, j)) == [solute]
    end
    j === nothing && return NaN
    solvent = [
        q == solute ? zero(x) : iszero(x) ? x + DILUTE_TRACE : x for (q, x) in enumerate(z)
    ]
    total = sum(solvent)
    total > 2 * length(z) * DILUTE_TRACE || return NaN
    solvent ./= total
    saturated(x) = [q == solute ? x : (1 - x) * w for (q, w) in enumerate(solvent)]
    x = solubility_solution(primal, p, T, solvent, solute, j, names[j], guess) do x
        solid_condition(primal, p, T, saturated(x), j)
    end
    isfinite(x) || return NaN
    F = solid_condition(model, p, T, saturated(x), j)
    slope = ForwardDiff.derivative(x -> solid_condition(primal, p, T, saturated(x), j), x)
    isfinite(slope) && !iszero(slope) || return NaN
    return x - F / slope
end

# The solution of Clapeyron from the measured value and from its own start: the first that meets the condition.
function solubility_solution(
    condition::F,
    primal,
    p,
    T,
    solvent,
    solute::Int,
    j::Int,
    name,
    guess,
) where {F}
    starts = 0 < guess < 1 ? ([log10(guess / (1 - guess))], nothing) : (nothing,)
    for x0 in starts
        x = try
            Clapeyron.sle_solubility(primal, p, T, solvent; solute = [name], x0)[solute]
        catch err
            numerical_failure(err) || rethrow()
            NaN
        end
        0 < x < 1 && abs(condition(x)) < SOLID_TOLERANCE && return x
    end
    return NaN
end

function register_condensed!()
    for (name, f) in (
        LIQUID_LIQUID => liquid_liquid_temperature,
        SOLID_LIQUID => solid_liquid_temperature,
    )
        register_property!(
            MIXTURE,
            name,
            f;
            args = (:pressure, :composition),
            phased = false,
            unit = "K",
        )
    end
    register_property!(
        MIXTURE,
        BINODAL,
        BinodalComposition();
        args = (:temperature, :pressure, :component, :composition),
        phased = false,
        unit = "1",
    )
    register_property!(
        MIXTURE,
        LIQUID_FRACTION,
        liquid_fraction;
        args = (:temperature, :pressure, :component, :composition),
        phased = false,
        unit = "1",
    )
    register_property!(
        MIXTURE,
        SOLUBILITY,
        crystal_solubility;
        args = (:pressure, :temperature, :component, :composition),
        phased = false,
        unit = "1",
    )
    return nothing
end
