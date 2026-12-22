# `fit_plan` and `fit_model` from the constructor of an equation of state of Clapeyron and the
# names of the components.

# The keywords of a constructor of Clapeyron that the plan takes: the submodels and the values of
# the parameters (`userlocations`).
const PLAN_SUBMODELS = (
    :mixing,
    :activity,
    :alpha,
    :translation,
    :idealmodel,
    :cubicmodel,
    :radial_dist,
    :puremodel,
    :assoc_options,
    :reference_state,
    :userlocations,
    :mixing_userlocations,
    :activity_userlocations,
    :alpha_userlocations,
    :translation_userlocations,
    :ideal_userlocations,
    :pure_userlocations,
    :verbose,
)

# The parameters that Clapeyron has no values for, with the value that the package gives.
function package_values(chosen, n::Int)
    get(chosen, :translation, nothing) === Clapeyron.ConstantTranslation &&
    !haskey(chosen, :translation_userlocations) || return (;), ()
    return (; translation_userlocations = (; v_shift = zeros(n))), (:translation_v_shift,)
end

function plan_model(eos, components, submodels)
    chosen = (; (k => v for (k, v) in pairs(submodels) if v !== nothing)...)
    extra, names = package_values(chosen, length(components))
    m = ClapeyronModel(
        eos(collect(String, components); chosen..., extra...);
        molar_mass = :clapeyron,
    )
    isempty(names) && return m
    return ClapeyronModel(
        m.model,
        m.constructor,
        m.components,
        merge(m.options, (; package_values = names)),
    )
end

function split_submodels(kwargs)
    submodels = (; (k => v for (k, v) in pairs(kwargs) if k in PLAN_SUBMODELS)...)
    rest = (; (k => v for (k, v) in pairs(kwargs) if !(k in PLAN_SUBMODELS))...)
    return submodels, rest
end

function ThermophysicalDB.fit_plan(
    source,
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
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
    eos::Union{Type{<:Clapeyron.EoSModel},Function},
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
