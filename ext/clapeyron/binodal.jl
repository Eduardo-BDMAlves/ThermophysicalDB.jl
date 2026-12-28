# ---- the binodal of a mixture of three components --------------------------------------------------------------
# A cloud point is a liquid that begins to separate, and the source gives its composition without that of the second
# liquid. One component is added to a mixture of the other two until the second liquid appears, so the model is compared
# along that line: the mole fraction of the measured component at the binodal, with the other two in their measured ratio.

# The distances from the measured point, as a share of the way to each end of its line, of the search for the binodal.
const BINODAL_SEARCH = (0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.9, 0.98)
# the width of the interval, in mole fraction, at which the search gives way to the condition of equilibrium
const BINODAL_WIDTH = 2.0e-3
# the flashes of a point, the steps of its condition, and when a mole fraction stays
const BINODAL_FLASHES = 40
const BINODAL_STEPS = 40
const BINODAL_TOLERANCE = 1.0e-8
# the share of the second liquid in the feed of the flash
const BINODAL_SHARE = 0.01

# The mixture with the mole fraction `x` of the component `k` and the others in the ratio of `z`.
function along_line(z, k, x)
    rest = 1 - z[k]
    return [i == k ? x : (1 - x) * z[i] / rest for i in eachindex(z)]
end

# The two liquids of the feed `z` by the flash of Clapeyron: the one closer to `near`, the other and the share of the
# other. `nothing` when the feed is one liquid.
function liquids_of_feed(model, T, p, z, near)
    for substitutions in FLASH_SUBSTITUTIONS
        method = Clapeyron.MichelsenTPFlash(;
            equilibrium = :lle,
            second_order = true,
            substitutions...,
        )
        result = clapeyron_flash(model, T, p, z, method)
        two_phases(result) === nothing && continue
        a, b = two_phases(settled_flash(model, T, p, z, result, :lle))
        sum(abs2, a .- near) <= sum(abs2, b .- near) || ((a, b) = (b, a))
        share = sum((z .- a) .* (b .- a)) / sum(abs2, b .- a)
        0 < share < 1 && return a, b, share
    end
    return nothing
end

# The interval of the line of the component `k` that has the binodal closest to `z`: the mole fraction of a feed with one
# liquid, that of a feed with two, and the liquids of this one. `nothing` when all the feeds of the search are alike.
function binodal_interval(model, T, p, z, k)
    liquids(x, near) = liquids_of_feed(model, T, p, along_line(z, k, x), near)
    start = z[k]
    first_liquids = liquids(start, z)
    two = first_liquids !== nothing
    # the last mole fraction of each side with as many liquids as the start
    last_x = [start, start]
    for d in BINODAL_SEARCH, side in (start <= 0.5 ? (1, 2) : (2, 1))
        x = side == 1 ? start * (1 - d) : start + d * (1 - start)
        found = liquids(x, z)
        if (found !== nothing) != two
            one, other = two ? (x, last_x[side]) : (last_x[side], x)
            found = two ? liquids(other, along_line(z, k, one)) : found
            return found === nothing ? nothing :
                   narrow_interval(liquids, z, k, one, other, found)
        end
        last_x[side] = x
    end
    return nothing
end

# Halves the interval between the feed `one` (one liquid) and the feed `two` (two liquids).
function narrow_interval(liquids, z, k, one, two, found)
    while abs(two - one) > BINODAL_WIDTH
        x = (one + two) / 2
        state = liquids(x, along_line(z, k, one))
        state === nothing ? (one = x) : ((two, found) = (x, state))
    end
    return one, two, found
end

"""
    binodal_state(model, T, p, k, z) -> Union{Nothing,Tuple}

The mole fraction of the component `k` at the binodal on the line through `z` (see [`binodal_fraction`](@ref)) and the
second liquid, in plain numbers, or `nothing` when the model has no two liquids near `z`. Feeds with one and with two
liquids bound the mole fraction, because the condition of equilibrium has other roots along the line. The second liquid
is that of the flash of Clapeyron, for a feed with a small share of it: the flash is not reliable at the binodal itself,
where that liquid has no amount.
"""
function binodal_state(model, T, p, k, z)
    interval = binodal_interval(model, T, p, z, k)
    interval === nothing && return nothing
    one, two, liquids = interval
    # the liquid that disappears is the one far from the feed with one liquid
    here = along_line(z, k, one)
    other =
        sum(abs2, liquids[1] .- here) <= sum(abs2, liquids[2] .- here) ? liquids[2] :
        liquids[1]
    margin = abs(two - one)
    low, high = max(0.0, min(one, two) - margin), min(1.0, max(one, two) + margin)
    x = (one + two) / 2
    for _ = 1:BINODAL_FLASHES
        next = point_of_condition(model, T, p, k, z, x, other, low, high)
        isfinite(next) || return nothing
        abs(next - x) < BINODAL_TOLERANCE && return next, other
        x = next
        here = along_line(z, k, x)
        found = liquids_of_feed(model, T, p, here .+ BINODAL_SHARE .* (other .- here), here)
        found === nothing && return nothing
        other = found[2]
    end
    return nothing
end

# The point of the line between `low` and `high` where the condition of equilibrium with the liquid `w` is zero, by the
# method of Newton from `x`, or `NaN`.
function point_of_condition(model, T, p, k, z, x, w, low, high)
    F(x) = binodal_condition(model, T, p, along_line(z, k, x), w)
    for _ = 1:BINODAL_STEPS
        step = F(x) / ForwardDiff.derivative(F, x)
        isfinite(step) || return NaN
        # (a step out of the interval goes half of the way to its end)
        next = x - step
        next = next <= low ? (x + low) / 2 : next >= high ? (x + high) / 2 : next
        # (at an end of the interval the condition has no zero inside it)
        abs(next - x) < BINODAL_TOLERANCE &&
            return abs(step) < 10 * BINODAL_TOLERANCE ? next : NaN
        x = next
    end
    return NaN
end

# The condition of equilibrium of the liquid `z` and the second liquid `w` that begins to form.
function binodal_condition(model, T, p, z, w)
    a = fugacity_coefficients(model, T, p, z, false)
    b = fugacity_coefficients(model, T, p, w, false)
    return sum(
        iszero(w[i]) ? zero(a[i]) : w[i] * (log(a[i] * z[i]) - log(b[i] * w[i])) for
        i in eachindex(w)
    )
end

"""
    binodal_fraction(model, T, p, k, z)

The mole fraction of the component `k` at which the mixture begins to separate at `(T, p)`, with the others in the ratio
of `z`, or `NaN`. The last step is one of Newton in the condition of equilibrium with the second liquid, which also has
the derivatives in the parameters of a fit: the composition of the second liquid changes the condition only in second
order (the equation of Gibbs and Duhem).
"""
function binodal_fraction(model, T, p, k, z)
    0 < z[k] < 1 || return NaN
    primal = Clapeyron.Solvers.primalval(model)
    state = binodal_state(primal, T, p, k, z)
    state === nothing && return NaN
    x, w = state
    F = binodal_condition(model, T, p, along_line(z, k, x), w)
    slope = ForwardDiff.derivative(
        x -> binodal_condition(primal, T, p, along_line(z, k, x), w),
        x,
    )
    isfinite(slope) && !iszero(slope) || return NaN
    value = x - F / slope
    return 0 < value < 1 ? value : oftype(value, NaN)
end

function composition_evaluate!(
    out,
    m::ClapeyronModel,
    ::BinodalComposition,
    args::Tuple;
    guess = nothing,
    phase = :liquid,
)
    nc = length(m.components)
    nan = convert(eltype(out), NaN)
    @inbounds for i in eachindex(out)
        T, p, k = args[1][i], args[2][i], Int(args[3][i])
        z = [args[3+j][i] for j = 1:nc]
        out[i] = try
            1 <= k <= nc ? binodal_fraction(m.model, T, p, k, z) : nan
        catch err
            numerical_failure(err) || rethrow()
            nan
        end
    end
    return out
end
