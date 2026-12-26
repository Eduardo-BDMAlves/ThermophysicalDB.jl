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
    is_mixture(m) && name === :pressure && property in ACTIVITY_DATA || return column
    return [isfinite(p) ? p : ATMOSPHERE for p in column]
end

function ThermophysicalDB.component_masses(m::ClapeyronModel)
    masses = try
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

# The pairs without published parameters start from the ones that agree best with the coefficients measured
# at infinite dilution, searched from their value so far (that of UNIFAC, when it has one). A published
# parameter and one that the user gave stay.
function ThermophysicalDB.measured_start(m::ClapeyronModel, data::FitData)
    n = length(m.components)
    n > 1 && !is_multifluid(m.model) || return m
    any(g -> g.property == INFINITE_DILUTION, data.groups) || return m
    activity = activity_of(m.model)
    activity !== nothing && activity_parameters(activity) === nothing && return m
    kinds = activity === nothing ? (:k,) : activity_parameters(activity).fitted
    before = get(m.options, :pair_origins, Dict{Symbol,Symbol}())
    origins = Dict{Symbol,Symbol}()
    model = m.model
    for i = 1:n, j = (i+1):n
        points = dilution_points(data, i, j)
        isempty(points) && continue
        settings = pair_settings(model, activity, kinds, i, j)
        isempty(settings) && continue
        all(settings) do s
            get(before, s.name, :none) === :unifac || iszero_pair(pair_value(model, s))
        end || continue
        found = pair_start(model, activity, settings, i, j, last.(points)) do binary
            log_dilution(binary, points)
        end
        found === nothing && continue
        model === m.model && (model = deepcopy(m.model))
        write_start!(model, activity, settings, found, i, j, origins, :dilution)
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
