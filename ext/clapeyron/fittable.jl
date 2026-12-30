# ---- the equations that a fit cannot take -------------------------------------------------------
# A clear message before a fit starts, in place of the error or of the `NaN` that Clapeyron gives later.

# The states of the check, a liquid and a gas, as volumes in units of the covolume, and factors of the
# temperature of `probe`. One of them is enough: a fit uses the phases that the data and the equation have.
const CHECKED_VOLUMES = (2.0, 300.0)
const CHECKED_TEMPERATURES = (1.0, 1.4)

"""
    check_fittable(m::ClapeyronModel) -> m

An `ArgumentError` for an equation whose parameters belong to groups or that is predictive, and for one that
Clapeyron cannot evaluate with these components neither as a liquid nor as a gas. The second check calculates the equation,
so an equation that a later version of Clapeyron corrects passes it.
"""
function check_fittable(m::ClapeyronModel)
    model = m.model
    model isa Clapeyron.ElectrolyteModel && return m
    model isa Clapeyron.ActivityModel && return check_activity(m)
    (Clapeyron.has_groups(model) || model isa Clapeyron.gcPCPSAFTModel) &&
        throw(ArgumentError(predictive_message(model, "its parameters belong to groups")))
    is_multifluid(model) &&
        model.mixing isa Clapeyron.TillnerRothFriendMixing &&
        throw(
            ArgumentError(
                "TillnerRothFriend is an equation of ammonia + water alone, with its coefficients in the code of Clapeyron and no parameters to fit; calculate and compare it with the data as `ClapeyronModel(TillnerRothFriend(...))`, or fit an equation such as PCSAFT or EOS_LNG",
            ),
        )
    model isa Clapeyron.EoSModel && Clapeyron.has_a_res(model) || return m
    cause = "the Helmholtz energy of the liquid and of the gas is NaN"
    for f in CHECKED_TEMPERATURES, r in CHECKED_VOLUMES
        value = try
            # a fit calculates the cross parameters of its models again
            is_multifluid(model) || recombine_model!(deepcopy(model))
            checked_value(with_activity_start(model), f, r)
        catch err
            # Clapeyron fails in several ways: an undefined name, a missing method, a field of `nothing`
            err isa InterruptException && rethrow()
            cause = first(split(sprint(showerror, err), '\n'))
            NaN
        end
        isfinite(value) && return m
    end
    throw(
        ArgumentError(
            "Clapeyron $(pkgversion(Clapeyron)) does not calculate $(join(last.(part_names(model)), " + ")) for $(join(m.components, " + ")), so there is nothing to fit ($cause); take another equation, mixing rule or translation",
        ),
    )
end

# `model` with the start of a fit in the pair parameters of an activity model that cannot be calculated where they are
# zero (van Laar is 0/0 there).
function with_activity_start(model)
    activity = activity_of(model)
    (activity === nothing || !one_sign(activity)) && return model
    started = deepcopy(model)
    params = activity_of(started).params
    for param in (params.A12, params.A21)
        all(iszero, param.values) &&
            fill!(param.values, activity_parameters(activity).start[:A])
    end
    return started
end

# An activity model that Clapeyron stops with an error, whatever its parameters.
function check_activity(m::ClapeyronModel)
    try
        probe(m.model)
    catch err
        err isa InterruptException && rethrow()
        cause = first(split(sprint(showerror, err), '\n'))
        throw(
            ArgumentError(
                "Clapeyron $(pkgversion(Clapeyron)) does not calculate $(nameof(typeof(m.model))) for $(join(m.components, " + ")), so there is nothing to fit ($cause); take another activity model",
            ),
        )
    end
    return m
end

predictive_message(model, reason) = predictive_message(nameof(typeof(model)), reason)
predictive_message(
    name::Symbol,
    reason,
) = "$name is not for a fit of components: $reason; evaluate it as it is, or fit an equation with parameters of its own for each component, such as PCSAFT"

function checked_value(model, f, r)
    n = length(model)
    z = [Float64(i) for i = 1:n] ./ (n * (n + 1) / 2)
    T = f * probe_temperature(model)
    V = r * least_volume(model, T, z)
    return Float64(Clapeyron.eos_res(model, V, T, z))
end
