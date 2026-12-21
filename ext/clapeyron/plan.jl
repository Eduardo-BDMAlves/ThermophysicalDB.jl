# `fit_plan` and `fit_model` from the constructor of an equation of state of Clapeyron and the
# names of the components.

# The keywords of a constructor of Clapeyron that the plan takes: the submodels and the values of
# the parameters (`userlocations`).
const PLAN_SUBMODELS =
    (:mixing, :activity, :alpha, :translation, :idealmodel, :userlocations, :verbose)

function plan_model(eos, components, submodels)
    chosen = (; (k => v for (k, v) in pairs(submodels) if v !== nothing)...)
    return ClapeyronModel(
        eos(collect(String, components); chosen...);
        molar_mass = :clapeyron,
    )
end

function split_submodels(kwargs)
    submodels = (; (k => v for (k, v) in pairs(kwargs) if k in PLAN_SUBMODELS)...)
    rest = (; (k => v for (k, v) in pairs(kwargs) if !(k in PLAN_SUBMODELS))...)
    return submodels, rest
end

function ThermophysicalDB.fit_plan(
    source,
    eos::Type{<:Clapeyron.EoSModel},
    components::AbstractVector{<:AbstractString};
    kwargs...,
)
    submodels, rest = split_submodels(kwargs)
    return ThermophysicalDB.fit_plan(
        source,
        plan_model(eos, components, submodels);
        rest...,
    )
end

function ThermophysicalDB.fit_model(
    source,
    eos::Type{<:Clapeyron.EoSModel},
    components::AbstractVector{<:AbstractString};
    kwargs...,
)
    submodels, rest = split_submodels(kwargs)
    return ThermophysicalDB.fit_model(
        source,
        plan_model(eos, components, submodels);
        rest...,
    )
end
