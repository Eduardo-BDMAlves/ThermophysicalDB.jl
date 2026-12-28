# The activity coefficients and the activities of the components of a mixture, from Clapeyron, and the
# starts of the pairs from those measured at infinite dilution.

const ACTIVITY_COEFFICIENT = ThermophysicalDB.ACTIVITY_COEFFICIENT
const INFINITE_DILUTION = ThermophysicalDB.INFINITE_DILUTION
const RELATIVE_ACTIVITY = ThermophysicalDB.RELATIVE_ACTIVITY
const ACTIVITY_DATA = (ACTIVITY_COEFFICIENT, INFINITE_DILUTION, RELATIVE_ACTIVITY)

# The mole fraction of a component at infinite dilution. An equation of state gives the coefficient of a
# component from its chemical potential, which is infinite where it is absent; with this trace the
# coefficient is within 0.01 % of its limit (PC-SAFT, Peng-Robinson and SAFT-VR Mie, ethanol in water).
const DILUTE_TRACE = 1.0e-8

# The activity coefficient of the component `k` of the liquid, relative to the pure liquid at the same
# temperature and pressure.
function component_activity_coefficient(model, p, T, k, z; phase = :liquid)
    j = Int(k)
    1 <= j <= length(z) || return NaN
    w = [iszero(x) ? x + DILUTE_TRACE : x for x in z]
    # always of the liquid: with no phase the pure component at a low pressure would be its vapor
    return Clapeyron.activity_coefficient(model, p, T, w; phase = :liquid)[j]
end

# The activity `γ x`. (`Clapeyron.activity` of an activity model fails in 0.6.32.)
function component_activity(model, p, T, k, z; phase = :liquid)
    j = Int(k)
    1 <= j <= length(z) || return NaN
    return component_activity_coefficient(model, p, T, k, z) * z[j] / sum(z)
end

function register_activities!()
    for (name, f) in (
        ACTIVITY_COEFFICIENT => component_activity_coefficient,
        INFINITE_DILUTION => component_activity_coefficient,
        RELATIVE_ACTIVITY => component_activity,
    )
        register_property!(
            MIXTURE,
            name,
            f;
            args = (:pressure, :temperature, :component, :composition),
            phased = true,
            unit = "1",
        )
    end
    return nothing
end

# The activity of a liquid hardly depends on the pressure (0.5 % from 1 bar to 100 bar for ethanol and
# water with PC-SAFT), and a third of the points do not state it: they take the atmospheric one.
function ThermophysicalDB.adapt_condition(
    m::ClapeyronModel,
    property::AbstractString,
    name::Symbol,
    column,
    temperature,
)
    is_mixture(m) &&
    name === :pressure &&
    (property in ACTIVITY_DATA || property == SOLUBILITY) || return column
    return [isfinite(p) ? p : ATMOSPHERE for p in column]
end

function ThermophysicalDB.component_masses(m::ClapeyronModel)
    masses = try
        m.model isa Clapeyron.aspenNRTLModel ?
        [1000 * Clapeyron.molecular_weight(pure) for pure in m.model.puremodel.pure] :
        Float64.(Clapeyron.mw(m.model))
    catch err
        err isa Union{MethodError,FieldError,ErrorException} || rethrow()
        return nothing
    end
    return length(masses) == length(m.components) && all(>(0), masses) ? masses : nothing
end

# ---- the starts of the pairs ----------------------------------------------------------------

# The points that a start is compared with, at most: the search is for a start, and a pair can have
# hundreds of points.
const DILUTION_POINTS = 40

# The training points at infinite dilution of the pair (i, j) alone, `(p, T, component, ln γ)` with the
# component 1 for `i` and 2 for `j`, spread over their temperatures.
function dilution_points(data::FitData, i::Int, j::Int)
    found = NTuple{4,Float64}[]
    for g in data.groups
        g.property == INFINITE_DILUTION || continue
        p, T, k = g.conditions[1], g.conditions[2], g.conditions[3]
        z = g.conditions[4:end]
        for q in ThermophysicalDB.subset_range(g, :train)
            Int(k[q]) in (i, j) || continue
            other = Int(k[q]) == i ? j : i
            # the solvent is the other one of the pair, with no third component
            z[other][q] > 1 - 1.0e-4 || continue
            push!(found, (p[q], T[q], Int(k[q]) == i ? 1.0 : 2.0, log(g.y[q])))
        end
    end
    sort!(found; by = x -> (x[3], x[2]))
    length(found) <= DILUTION_POINTS && return found
    return found[round.(Int, range(1, length(found); length = DILUTION_POINTS))]
end

# The logarithm of the coefficients of a binary model at the states of `points`, `NaN` where it has none.
function log_dilution(model, points)
    return map(points) do (p, T, k, _)
        γ = try
            component_activity_coefficient(model, p, T, k, k == 1 ? [0.0, 1.0] : [1.0, 0.0])
        catch err
            err isa InterruptException && rethrow()
            NaN
        end
        γ > 0 ? log(Float64(γ)) : NaN
    end
end

# Two measured liquids closer than this in mole fraction say little about the pair.
const LIQUIDS_APART = 0.05

# The two liquids of the pair (i, j) alone in the training points, `(p, T, x, y)` with the mole fractions of `i`.
# The archive has the temperature of each liquid by itself, so the other one is interpolated at that
# temperature in the points of the other side.
function liquid_points(data::FitData, i::Int, j::Int)
    points = NTuple{3,Float64}[]
    for g in data.groups
        g.property in (LIQUID_LIQUID, LIQUID_FRACTION) || continue
        turned = g.property == LIQUID_FRACTION
        z = g.conditions[(turned ? 4 : 2):end]
        for q in ThermophysicalDB.subset_range(g, :train)
            z[i][q] + z[j][q] > 1 - 1.0e-8 || continue
            p, T =
                turned ? (g.conditions[2][q], g.conditions[1][q]) :
                (g.conditions[1][q], g.y[q])
            push!(points, (p, T, z[i][q]))
        end
    end
    found = NTuple{4,Float64}[]
    length(points) < 2 && return found
    sort!(points; by = last)
    split = between_liquids(points)
    sides = (filter(q -> q[3] < split, points), filter(q -> q[3] >= split, points))
    for (own, other) in (sides, reverse(sides))
        sort!(other; by = q -> q[2])
        for (p, T, x) in own
            y = other_liquid(other, T)
            abs(y - x) > LIQUIDS_APART && push!(found, (p, T, x, y))
        end
    end
    length(found) <= DILUTION_POINTS && return found
    return found[round.(Int, range(1, length(found); length = DILUTION_POINTS))]
end

# The composition between the two liquids: the middle of a wide gap without points, otherwise that of the
# consolute point, the highest temperature when both ends of the curve are colder than its middle and the
# lowest one when not. `points` are in the order of their composition.
function between_liquids(points)
    x = last.(points)
    gap, at = findmax(diff(x))
    gap > 0.3 && return (x[at] + x[at+1]) / 2
    T = getindex.(points, 2)
    upper = (first(T) + last(T)) / 2 < sort(T)[(end+1)÷2]
    return x[upper ? argmax(T) : argmin(T)]
end

# The composition of the liquid of `side` (in the order of the temperature) at `T`, `NaN` out of its range.
function other_liquid(side, T)
    k = searchsortedfirst(side, T; by = q -> q isa Tuple ? q[2] : q)
    k <= length(side) || return NaN
    side[k][2] == T && return side[k][3]
    k == 1 && return NaN
    (_, Ta, xa), (_, Tb, xb) = side[k-1], side[k]
    return xa + (xb - xa) * (T - Ta) / (Tb - Ta)
end

# The equal activities of each component in the two liquids of `points`, `ln(γ x) - ln(γ' x')`, as a function of
# a binary model (the start of the correlations of liquid-liquid equilibria, Sorensen et al. 1979).
function equal_activities(points)
    return binary -> begin
        out = Float64[]
        for (p, T, x, y) in points, k = 1:2
            a, b = map((x, y)) do w
                try
                    Float64(component_activity(binary, p, T, k, [w, 1 - w]))
                catch err
                    err isa InterruptException && rethrow()
                    NaN
                end
            end
            push!(out, a > 0 && b > 0 ? log(a / b) : NaN)
        end
        return out
    end
end

# The number of measured points where the model has one liquid.
function one_liquid_points(model, points, i::Int, j::Int)
    n = length(Clapeyron.component_list(model))
    return count(points) do (p, T, x, y)
        # between the two measured liquids
        w = (x + y) / 2
        z = [k == i ? w : k == j ? 1 - w : 0.0 for k = 1:n]
        search_two_phases(
            model,
            T,
            p,
            z,
            first(FLASH_SUBSTITUTIONS);
            equilibrium = :lle,
        ) === nothing
    end
end

# The pairs without published parameters start from the ones that agree best with the coefficients measured
# at infinite dilution, or with the two liquids measured at about the same temperature, searched from their value
# so far (that of UNIFAC, when it has one). A published parameter and one that the user gave stay, unless they
# leave more of the measured points with one liquid than the new start does: a fit has no derivative there.
function ThermophysicalDB.measured_start(m::ClapeyronModel, data::FitData)
    is_correlation(m) && return correlation_start(m, data)
    n = length(m.components)
    n > 1 && !is_multifluid(m.model) || return m
    measured = (INFINITE_DILUTION, LIQUID_LIQUID, LIQUID_FRACTION)
    any(g -> g.property in measured, data.groups) || return m
    activity = activity_of(m.model)
    activity !== nothing && activity_parameters(activity) === nothing && return m
    kinds = activity === nothing ? (:k,) : activity_parameters(activity).fitted
    before = get(m.options, :pair_origins, Dict{Symbol,Symbol}())
    origins = Dict{Symbol,Symbol}()
    model = m.model
    for i = 1:n, j = (i+1):n
        settings = pair_settings(model, activity, kinds, i, j)
        isempty(settings) && continue
        open = all(settings) do s
            get(before, s.name, :none) === :unifac || iszero_pair(pair_value(model, s))
        end
        points = open ? dilution_points(data, i, j) : NTuple{4,Float64}[]
        origin = :dilution
        if isempty(points)
            points = liquid_points(data, i, j)
            isempty(points) && continue
            lost = open ? typemax(Int) : one_liquid_points(m.model, points, i, j)
            lost == 0 && continue
            origin = :two_liquids
            found = pair_start(
                equal_activities(points),
                model,
                activity,
                settings,
                i,
                j,
                zeros(2 * length(points)),
            )
        else
            found = pair_start(model, activity, settings, i, j, last.(points)) do binary
                log_dilution(binary, points)
            end
        end
        found === nothing && continue
        changed = deepcopy(model)
        write_start!(changed, activity, settings, found, i, j, origins, origin)
        if origin === :two_liquids && !open
            recombine_model!(changed)
            if one_liquid_points(changed, points, i, j) >= lost
                foreach(s -> delete!(origins, s.name), settings)
                continue
            end
        end
        model = changed
    end
    isempty(origins) && return m
    recombine_model!(model)
    return ClapeyronModel(
        model,
        m.constructor,
        m.components,
        merge(m.options, (; pair_origins = merge(before, origins))),
    )
end
