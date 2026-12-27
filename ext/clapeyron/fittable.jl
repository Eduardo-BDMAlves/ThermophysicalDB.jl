# ---- the equations that a fit cannot take -------------------------------------------------------
# A clear message before a fit starts, in place of the error or of the `NaN` that Clapeyron gives later.

# The states of the check, a liquid and a gas, as volumes in units of the covolume, and factors of the
# temperature of `probe`. An equation has to have both at one of the temperatures.
const CHECKED_VOLUMES = (2.0, 300.0)
const CHECKED_TEMPERATURES = (1.0, 1.4)

"""
    check_fittable(m::ClapeyronModel) -> m

An `ArgumentError` for an equation whose parameters belong to groups or that is predictive, and for one that
Clapeyron cannot evaluate with these components as a liquid and as a gas. The second check calculates the equation,
so an equation that a later version of Clapeyron corrects passes it.
"""
function check_fittable(m::ClapeyronModel)
    model = m.model
    model isa Union{Clapeyron.ActivityModel,Clapeyron.ElectrolyteModel} && return m
    (Clapeyron.has_groups(model) || model isa Clapeyron.gcPCPSAFTModel) &&
        throw(ArgumentError(predictive_message(model, "its parameters belong to groups")))
    model isa Clapeyron.EoSModel && Clapeyron.has_a_res(model) || return m
    cause = "the Helmholtz energy of the liquid or of the gas is NaN"
    for f in CHECKED_TEMPERATURES
        value = try
            # a fit calculates the cross parameters of its models again
            is_multifluid(model) || recombine_model!(deepcopy(model))
            sum(r -> checked_value(model, f, r), CHECKED_VOLUMES)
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

predictive_message(model, reason) = predictive_message(nameof(typeof(model)), reason)
predictive_message(
    name::Symbol,
    reason,
) = "$name is not for a fit of components: $reason; evaluate it as it is, or fit an equation with parameters of its own for each component, such as PCSAFT"

function checked_value(model, f, r)
    n = length(model)
    z = [Float64(i) for i = 1:n] ./ (n * (n + 1) / 2)
    T = f * probe_temperature(model)
    V = r * Float64(Clapeyron.lb_volume(model, T, z))
    return Float64(Clapeyron.eos_res(model, V, T, z))
end
