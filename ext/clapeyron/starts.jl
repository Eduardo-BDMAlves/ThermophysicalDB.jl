# ---- starts of the saturation from the liquid -------------------------------------------------
# Clapeyron starts a saturation point from the critical point of the pure fluids and from liquid volumes
# searched upwards from the covolume. Some equations break one of the two: softSAFT and CKSAFT have
# spurious roots at volumes that no liquid has, and LKP has no critical point for some fluids. When the
# normal calculation finds nothing, these functions give Clapeyron another start, and its solver does the
# rest.

# The volumes, in units of the covolume, where the liquid is searched, from the largest one.
const LIQUID_VOLUMES = 3.5:-0.05:1.05
# The pressure of the liquid of a start (Pa): the volume of a liquid hardly depends on it.
const START_PRESSURE = 1.0e5
const START_STEPS = 6

# The volume of the liquid `x` at `T`: the root of the largest volume, started where the pressure first
# goes above `p` as the volume decreases from that of a gas. `NaN` without one.
function start_liquid(model, T, x; p::Float64 = START_PRESSURE)
    b = Clapeyron.primalval(Clapeyron.lb_volume(model, T, x))
    for r in LIQUID_VOLUMES
        Clapeyron.primalval(Clapeyron.pressure(model, r * b, T, x)) > p || continue
        # already compressed at the largest volume: there is no liquid at this temperature
        r == first(LIQUID_VOLUMES) && return NaN
        return Float64(
            Clapeyron.primalval(
                Clapeyron.volume(model, p, T, x; phase = :liquid, vol0 = r * b),
            ),
        )
    end
    return NaN
end

# The pressure of each component over the liquid `x` of volume `V` for one mole fraction of it, with a
# vapor that is an ideal gas: equal chemical potentials give p_i = x_i (RT / V) exp(mu_i^res / RT).
function start_volatilities(model, V::Float64, T, x)
    RT = Clapeyron.Rgas(model) * T
    μ = Clapeyron.VT_chemical_potential_res(model, V, T, x)
    return [Float64(RT / V * exp(Clapeyron.primalval(m) / RT)) for m in μ]
end

# The start of a saturation point at `T` of the phase `z`: the pressure, the volumes of the liquid and of
# the vapor and the composition of the other phase. `nothing` when the model has no liquid there.
function saturation_start(model, T, z, bubble::Bool)
    x = collect(Float64, z)
    K = similar(x)
    V = p = NaN
    for _ = 1:(bubble ? 1 : START_STEPS)
        V = start_liquid(model, T, x)
        isfinite(V) || return nothing
        K = start_volatilities(model, V, T, x)
        p = bubble ? sum(x .* K) : inv(sum(z ./ K))
        isfinite(p) && p > 0 || return nothing
        bubble || (x = p .* z ./ K)
    end
    other = bubble ? x .* K ./ p : x
    vapor = Float64(Clapeyron.Rgas(model) * T / p)
    return (; p, volumes = (V, vapor), other)
end

# The temperature where the vapor pressure of a start is `p`, for a pure fluid: ln p is close to linear in
# 1 / T. `NaN` when it is not found.
function start_temperature(model, p)
    ln_p(T) = (s = saturation_start(model, T, [1.0], true); s === nothing ? NaN : log(s.p))
    scale = Float64(Clapeyron.primalval(Clapeyron.T_scale(model, [1.0])))
    for factor in (0.7, 1.0, 1.4)
        a, b = factor * scale, 1.05 * factor * scale
        fa, fb = ln_p(a), ln_p(b)
        for _ = 1:START_STEPS
            isfinite(fa) && isfinite(fb) && fa != fb || break
            c = inv(1 / b + (log(p) - fb) * (1 / b - 1 / a) / (fb - fa))
            isfinite(c) && c > 0 || break
            abs(c - b) < 1.0e-3 * b && return c
            a, fa, b, fb = b, fb, c, ln_p(c)
        end
    end
    return NaN
end

# The bubble or dew point that `solve` of Clapeyron finds from the start of the liquid, or `nothing`. `given`
# is the temperature or the pressure of the point, `guess` its measured value.
function state_from_liquid(
    solve::F,
    method::M,
    key::Symbol,
    model,
    given,
    z,
    guess,
) where {F,M}
    pressure = key === :p0
    T = pressure ? given : guess
    isfinite(T) && T > 0 || return nothing
    bubble = solve === Clapeyron.bubble_pressure || solve === Clapeyron.bubble_temperature
    start = try
        saturation_start(model, T, z, bubble)
    catch err
        numerical_failure(err) || rethrow()
        nothing
    end
    start === nothing && return nothing
    value = isfinite(guess) ? Float64(Clapeyron.primalval(guess)) : start.p
    composition = bubble ? :y0 : :x0
    return state_or_nothing(
        solve,
        model,
        given,
        z,
        method(;
            NamedTuple{(key, composition)}((value, start.other))...,
            vol0 = start.volumes,
        ),
    )
end

# `(value, V_liquid, V_vapor)` of the saturation of a pure fluid: the default of Clapeyron, and when it finds
# nothing its solver of equal chemical potentials from the start of the liquid.
function pure_saturation(solve::F, model, given) where {F}
    state = state_or_nothing(solve, model, given)
    state === nothing || return state
    # an equation that has its own saturation line, or none
    Clapeyron.has_a_res(model) || return solve(model, given)
    T = solve === Clapeyron.saturation_pressure ? given : start_or_nan(model, given)
    isfinite(T) || return map(_ -> oftype(float(given), NaN), (1, 2, 3))
    start = try
        saturation_start(model, T, [1.0], true)
    catch err
        numerical_failure(err) || rethrow()
        nothing
    end
    failed = map(_ -> oftype(float(given), NaN), (1, 2, 3))
    start === nothing && return failed
    vl, vv = start.volumes
    method =
        solve === Clapeyron.saturation_pressure ?
        Clapeyron.ChemPotVSaturation(; vl, vv, crit_retry = false) :
        Clapeyron.AntoineSaturation(; T0 = T, vl, vv)
    state = state_or_nothing(solve, model, given, method)
    # the same volume twice is not an equilibrium
    return state === nothing || !(state[3] > 1.01 * state[2]) ? failed : state
end

function start_or_nan(model, p)
    return try
        start_temperature(model, p)
    catch err
        numerical_failure(err) || rethrow()
        NaN
    end
end
