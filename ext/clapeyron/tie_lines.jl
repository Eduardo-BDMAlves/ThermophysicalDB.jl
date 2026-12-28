# The tie lines of a mixture of three or more components: the compositions of two fluid phases in equilibrium
# at a temperature and a pressure, compared with the measured ones.
#
# At given T and p a system of n components with two phases still has n - 2 degrees of freedom, so a model
# has many tie lines. The one to compare with a measurement is that of the flash of Clapeyron
# (`MichelsenTPFlash`) of a feed between the two measured phases, their equimolar mixture, from the measured
# compositions. Clapeyron gives the derivatives of the flash in the parameters.

# The mole fraction of the component `k` in the phase of composition `own` that is in equilibrium with
# a phase close to `other`. `gas` says which of them is a gas: 1 for `own`, 2 for `other` and 0 for none.
struct TieLineComposition <: Function end

function (::TieLineComposition)(model, T, p, k, gas, own, other)
    state = tie_line_state(model, T, p, own, other, Int(gas))
    return state === nothing ? NaN : component_fraction(first(state), k)
end

const TIE_LINE_PROPERTY = "Tie line mole fraction"

# A model of activity coefficients alone has two liquids, and no gas.
ThermophysicalDB.tie_line_property(m::ClapeyronModel, gas::Bool = false) =
    length(m.components) > 2 && !(gas && m.model isa Clapeyron.ActivityModel) ?
    TIE_LINE_PROPERTY : nothing

# the amount of a component that one phase has and the source gives as zero for the other
const TIE_LINE_TRACE = 1.0e-8
# two phases closer than this in every mole fraction are one
const SAME_PHASE = 1.0e-6

tie_line_key(T, p, x, y) = (:tie_line, Float64(T), Float64(p), x, y)

function composition_evaluate!(
    out,
    m::ClapeyronModel,
    ::TieLineComposition,
    args::Tuple;
    guess = nothing,
    phase = :stable,
)
    states = model_states(m)
    nan = convert(eltype(out), NaN)
    # the search of a fit that takes the equilibria at the measured state solves no flash
    vle_mode(m) === :measured &&
        return estimate_tie_lines!(fill!(out, nan), nothing, m, args)
    @inbounds for i in eachindex(out)
        own, other = measured_phases(args, length(m.components), i)
        # the points of both phases read the same solution
        swapped = isless(other, own)
        x, y = swapped ? (other, own) : (own, other)
        gas = Int(args[4][i])
        swapped && gas > 0 && (gas = 3 - gas)
        solve() = tie_line_state(m.model, args[1][i], args[2][i], x, y, gas)
        state =
            states === nothing ? solve() :
            get!(solve, states, tie_line_key(args[1][i], args[2][i], x, y))
        value =
            state === nothing ? nan :
            component_fraction(swapped ? last(state) : first(state), args[3][i])
        out[i] = isfinite(value) ? value : nan
    end
    return out
end

measured_phases(args, nc::Int, i::Int) =
    [Float64(args[4+j][i]) for j = 1:nc], [Float64(args[4+nc+j][i]) for j = 1:nc]

# The tie line of `model` for the feed between the phases `x` and `y`: the two compositions, or `nothing` when the flash
# of Clapeyron does not find two phases.
function tie_line_state(model, T, p, x, y, gas::Int = 0)
    all(isfinite, x) && all(isfinite, y) && isfinite(T) && isfinite(p) || return nothing
    if gas == 1
        # the gas is the second phase of the flash
        state = tie_line_state(model, T, p, y, x, 2)
        return state === nothing ? nothing : reverse(state)
    end
    x0, y0 = without_zeros(x, y), without_zeros(y, x)
    method = Clapeyron.MichelsenTPFlash(;
        equilibrium = gas == 0 ? :lle : :vle,
        x0,
        y0,
        second_order = true,
    )
    state = two_phases(clapeyron_flash(model, T, p, (x0 .+ y0) ./ 2, method))
    state === nothing && return nothing
    a, b = state
    far(u, v) = sum(abs2, u .- x0) + sum(abs2, v .- y0)
    return far(a, b) <= far(b, a) ? (a, b) : (b, a)
end

# The result of the flash of Clapeyron, or `nothing` when it fails. A feed of one component alone, which a search can
# reach, has no composition to split, and Clapeyron asks for a saturation pressure that an activity model may not have.
function clapeyron_flash(model, T, p, feed, method)
    count(>(4 * eps(Float64)), feed) > 1 || return nothing
    try
        return Clapeyron.tp_flash2(model, p, T, feed, method)
    catch err
        numerical_failure(err) || rethrow()
        return nothing
    end
end

# The compositions of the two phases of a flash, that of the smaller molar volume first; `nothing` when it did not
# find two different phases.
function two_phases(result)
    result === nothing && return nothing
    Clapeyron.numphases(result, true) == 2 || return nothing
    a, b = result.compositions
    all(isfinite, a) && all(isfinite, b) || return nothing
    maximum(abs, a .- b) > SAME_PHASE || return nothing
    return result.volumes[1] <= result.volumes[2] ? (a, b) : (b, a)
end

# The composition `w` with a trace of the components that only the other phase has. One that no phase has stays at zero,
# and the flash leaves it out.
function without_zeros(w, other)
    v = [w[i] > 0 || other[i] <= 0 ? w[i] : TIE_LINE_TRACE for i in eachindex(w, other)]
    return v ./ sum(v)
end

# The fugacity coefficients of a phase, of the gas or of a liquid; those of the stable phase when the model has no such
# root (a dense phase above the critical temperature).
function fugacity_coefficients(model, T, p, w, gas::Bool)
    φ = Clapeyron.fugacity_coefficient(model, p, T, w; phase = gas ? :vapour : :liquid)
    return all(isfinite, φ) ? φ : Clapeyron.fugacity_coefficient(model, p, T, w)
end

# the fugacity coefficients are only used as ratios between two liquids
fugacity_coefficients(model::Clapeyron.ActivityModel, T, p, w, gas::Bool) =
    Clapeyron.activity_coefficient(model, p, T, w)

# The points of a tie line that the model does not have get an estimate from the fugacities at the measured
# state, as the bubble points do (`measured_pressure`): the composition that equal fugacities with the measured
# other phase give, x ∝ y φ_other / φ_own. It is the measured one when the model has that equilibrium, and it
# moves toward it with the parameters.
function estimate_tie_lines!(out, estimated, m::ClapeyronModel, args)
    nc = length(m.components)
    @inbounds for i in eachindex(out)
        isfinite(out[i]) && continue
        own, other = measured_phases(args, nc, i)
        all(isfinite, own) && all(isfinite, other) || continue
        w = try
            T, p, gas = args[1][i], args[2][i], Int(args[4][i])
            φ(w, k) = fugacity_coefficients(m.model, T, p, w, gas == k)
            ratio = φ(without_zeros(other, own), 2) ./ φ(without_zeros(own, other), 1)
            # a component that no phase has: its coefficient may not be a number
            [other[j] > 0 ? other[j] * ratio[j] : zero(ratio[j]) for j = 1:nc]
        catch err
            numerical_failure(err) || rethrow()
            continue
        end
        value = component_fraction(w, args[3][i]) / sum(w)
        isfinite(value) || continue
        out[i] = value
        estimated === nothing || (estimated[i] = true)
    end
    return out
end

# ---- the diagram of a ternary ----------------------------------------------------------------

# The whole diagram at a temperature and a pressure is the `phase_diagram` of Clapeyron, with its phases refined by
# the flash. Its regions are in the order of the components of the model.
function ThermophysicalDB.ternary_phases(
    m::ClapeyronModel,
    T,
    p,
    compounds;
    gas::Bool = true,
)
    place = indexin(compounds, ThermophysicalDB.component_keys_of(m))
    length(m.components) == 3 && !any(isnothing, place) || throw(
        ArgumentError(
            "the diagram needs a model of the three components of the data; this one is of $(join(m.components, " + "))",
        ),
    )
    diagram = try
        Clapeyron.phase_diagram(
            m.model,
            p,
            T;
            equilibrium = gas ? :auto : :lle,
            polish = Clapeyron.MichelsenTPFlash(; second_order = true),
        )
    catch err
        numerical_failure(err) || rethrow()
        @warn "the phase diagram of $(ThermophysicalDB.model_label(m)) at $T K and $p Pa was not found" exception =
            err
        return []
    end
    return [
        (; compositions = [x[place] for x in f.compositions], states = f.states) for
        f in diagram.facets
    ]
end
