# The ideal gas of an equation in a fit: the coefficients of its heat capacity that a fit changes,
# the points measured in the ideal gas, and the start of a component that the model of the ideal gas
# has no values for.

# The ideal gas of a model; the model itself when it has none.
ideal_part(model::Clapeyron.IdealModel) = model
function ideal_part(model)
    ideal = Clapeyron.idealmodel(model)
    return ideal === nothing ? model : ideal
end

# The coefficients that a fit changes by default, for the models with a heat capacity of each
# component: those that enter it linearly, up to a quadratic correction of the curve in the
# temperature. The others keep the shape of the curve that the model starts with; three more of them
# would be the same correction again in the range of most data. The models of groups (Joback, Walker,
# Burkhardt) and those that follow from the molar mass have none.
ideal_coefficients(ideal) = ()
ideal_coefficients(::Clapeyron.ReidIdeal) = (:a, :b, :c)
ideal_coefficients(::Clapeyron.ShomateIdeal) = (:a, :b, :c)
ideal_coefficients(::Clapeyron.AlyLeeIdeal) = (:A, :B, :D)
ideal_coefficients(::Clapeyron.PPDSIdeal) = (:B, :C, :D)

# The temperature (K) where the bounds of a coefficient are set.
const IDEAL_TEMPERATURE = 500.0

ideal_heat_capacity(ideal, T) = Clapeyron.VT_isobaric_heat_capacity(ideal, 1.0, T)

# (initial, lower, upper) of a coefficient of a pure ideal gas: the bounds change the heat capacity
# by `SPREAD` times its own value. A share of the coefficient, as for the other parameters, says little here: the
# terms of a polynomial cancel each other. `nothing` for a coefficient without an effect.
function ideal_spec(ideal, param::Symbol)
    own = OwnParameter(Symbol[], param, 1, 1.0)
    x = own_value(ideal, own)
    step = iszero(x) ? 1.0e-3 : 1.0e-3 * abs(x)
    changed = deepcopy(ideal)
    set_own!(changed, own, x + step)
    Clapeyron.recombine!(changed)
    before = ideal_heat_capacity(ideal, IDEAL_TEMPERATURE)
    slope = abs(ideal_heat_capacity(changed, IDEAL_TEMPERATURE) - before) / step
    width = SPREAD * abs(before) / slope
    return isfinite(width) ? (x, x - width, x + width) : nothing
end

function ThermophysicalDB.ideal_parameters(m::ClapeyronModel)
    found = Pair{Symbol,NTuple{3,Float64}}[]
    is_mixture(m) && return (;)
    ideal = ideal_part(m.model)
    alone = ideal === m.model
    for param in ideal_coefficients(ideal)
        spec = ideal_spec(ideal, param)
        spec === nothing && continue
        push!(found, (alone ? param : Symbol(:ideal_, param)) => spec)
    end
    return (; found...)
end

# ---- the coefficients from data of the ideal gas -----------------------------------------------

# The coefficients that data of the ideal gas alone can give, in the order in which they come with
# more data. With a narrow range of temperatures only the first three: more of them would follow the
# scatter of the points and leave the curve outside that range.
measured_coefficients(ideal) = ideal_coefficients(ideal)
measured_coefficients(::Union{Clapeyron.ReidIdeal,Clapeyron.ShomateIdeal}) =
    (:a, :b, :c, :d, :e)
const IDEAL_WIDE_RANGE = 300.0
const IDEAL_ITERATIONS = 20

# The heat capacities do not depend on the pressure, and the coefficients (nearly all linear) follow
# from least squares of the relative deviations, each at its own scale.
function ThermophysicalDB.with_measured_ideal(m::ClapeyronModel, groups)
    model = deepcopy(m.model)
    ideal = ideal_part(model)
    temperatures =
        reduce(vcat, (g.conditions[findfirst(==(:temperature), g.args)] for g in groups))
    low, high = extrema(temperatures)
    different = length(unique!(round.(temperatures; digits = 1)))
    all_of_them = measured_coefficients(ideal)
    most = high - low < IDEAL_WIDE_RANGE ? 3 : length(all_of_them)
    # some points more than coefficients, so that they do not follow the scatter
    params = all_of_them[1:clamp(different-2, 1, min(most, length(all_of_them)))]
    owns = [OwnParameter(Symbol[], p, 1, 1.0) for p in params]
    copy_ = ClapeyronModel(model, m.constructor, m.components, m.options)
    function residuals(θ)
        foreach((own, x) -> set_own!(ideal, own, x), owns, θ)
        Clapeyron.recombine!(ideal)
        out = Float64[]
        for g in groups
            calculated = similar(g.y)
            ThermophysicalDB.evaluate!(
                calculated,
                copy_,
                g.property,
                g.conditions;
                phase = g.phase,
            )
            w = isempty(g.weights) ? ones(length(g)) : g.weights
            append!(out, sqrt.(w) .* (calculated .- g.y) ./ g.y)
        end
        return out
    end
    θ = [own_value(ideal, own) for own in owns]
    scale = [own_scale(ideal, p) for p in params]
    r = residuals(θ)
    all(isfinite, r) || throw(
        ArgumentError(
            "the model has no value for some heat capacities of the ideal gas; `ideal = :fixed` leaves them out",
        ),
    )
    J = Matrix{Float64}(undef, length(r), length(θ))
    for _ = 1:IDEAL_ITERATIONS
        for k in eachindex(θ)
            shifted = copy(θ)
            shifted[k] += 1.0e-3 * scale[k]
            J[:, k] .= (residuals(shifted) .- r) ./ 1.0e-3
        end
        trial = θ .- (J \ r) .* scale
        s = residuals(trial)
        better = all(isfinite, s) && sum(abs2, s) < (1 - 1.0e-10) * sum(abs2, r)
        better || break
        θ, r = trial, s
    end
    residuals(θ)
    alone = ideal === model
    names = Tuple(alone ? p : Symbol(:ideal_, p) for p in params)
    return ClapeyronModel(
        model,
        m.constructor,
        m.components,
        merge(m.options, (; measured_ideal = names)),
    )
end

# The change of a coefficient that changes the heat capacity by its own value.
function own_scale(ideal, param::Symbol)
    spec = ideal_spec(ideal, param)
    spec === nothing && return 1.0
    return spec[3] - spec[1]
end

# ---- the start of a component without values ---------------------------------------------------

# The name of the files with the coefficients that follow the curve of Reid.
const IDEAL_FILES = "idealstart"

# The temperatures (K) where the curve of another model is followed.
const IDEAL_GRID = 250.0:50.0:1000.0

# The constant term of Aly-Lee and PPDS over R: the translation and rotation of a molecule that is
# not linear.
const IDEAL_CONSTANT = 4.0

# The models of the ideal gas with values of each component that a curve can give.
has_ideal_form(constructor) = any(
    e -> e === constructor,
    (
        Clapeyron.ReidIdeal,
        Clapeyron.ShomateIdeal,
        Clapeyron.AlyLeeIdeal,
        Clapeyron.PPDSIdeal,
    ),
)

# The least squares of `y` in the columns that `basis(T)` gives, each at its own scale, and the sum
# of the squares of what is left.
function curve_fit(basis::F, y) where {F}
    J = reduce(vcat, (permutedims(collect(Float64, basis(T))) for T in IDEAL_GRID))
    scale = maximum(abs, J; dims = 1)
    θ = (J ./ scale) \ y
    return θ ./ vec(scale), sum(abs2, (J ./ scale) * θ .- y)
end

# The coefficients of a model whose heat capacity follows `cp` (J/(mol K), on `IDEAL_GRID`).
function ideal_curve(::Type{<:Clapeyron.ReidIdeal}, cp)
    θ, _ = curve_fit(T -> (1.0, T, T^2, T^3, T^4), cp)
    return (; a = θ[1], b = θ[2], c = θ[3], d = θ[4], e = θ[5])
end
function ideal_curve(::Type{<:Clapeyron.ShomateIdeal}, cp)
    θ, _ = curve_fit(T -> (1.0, T, T^2, T^3, 1 / T^2), cp)
    return (; a = θ[1], b = θ[2], c = θ[3], d = θ[4], e = θ[5])
end
function ideal_curve(::Type{<:Clapeyron.AlyLeeIdeal}, cp)
    y = cp ./ Clapeyron.R̄ .- IDEAL_CONSTANT
    best, least = nothing, Inf
    # two characteristic temperatures on a grid, and the amplitudes linear at each
    for C = 500.0:100.0:3000.0, E = 200.0:100.0:2000.0
        θ, left = curve_fit(T -> ((C / T / sinh(C / T))^2, (E / T / cosh(E / T))^2), y)
        left < least || continue
        least = left
        best = (;
            A = IDEAL_CONSTANT,
            B = θ[1],
            C,
            D = θ[2],
            E,
            F = 0.0,
            G = 0.0,
            H = 0.0,
            I = 0.0,
        )
    end
    return best
end
function ideal_curve(::Type{<:Clapeyron.PPDSIdeal}, cp)
    y = cp ./ Clapeyron.R̄ .- IDEAL_CONSTANT
    best, least = nothing, Inf
    for A = 100.0:50.0:2000.0
        s(T) = T / (A + T)
        θ, left = curve_fit(T -> (s(T)^2, s(T)^2 * (s(T) - 1), s(T)^3 * (s(T) - 1)), y)
        # `D` and `E` are divided by the amplitude `C - B`
        left < least && abs(θ[1]) > 1.0e-3 || continue
        least = left
        best = (;
            A,
            B = IDEAL_CONSTANT,
            C = IDEAL_CONSTANT + θ[1],
            D = θ[2] / θ[1],
            E = θ[3] / θ[1],
            F = 0.0,
            G = 0.0,
        )
    end
    return best
end

# The file with the coefficients of the component for `constructor`, from the values of Reid of
# Clapeyron or, without them, from the groups of Joback; and whether it came from the groups.
# `nothing` when neither is known.
function ideal_file(constructor, name, groups, source, location)
    location = mkpath(joinpath(location, "ideal"))
    if constructor !== Clapeyron.ReidIdeal && !lacks_values(Clapeyron.ReidIdeal, name)
        curve = Clapeyron.ReidIdeal([name])
        return ideal_table(constructor, name, curve, IDEAL_FILES, location), false
    end
    groups === :none && return nothing
    found = component_groups(groups, source, name, :Joback)
    found === nothing && return nothing
    curve = Clapeyron.JobackIdeal([(name, found)])
    return ideal_table(constructor, name, curve, GROUP_FILES, location), true
end

function ideal_table(constructor, name, curve, file, location)
    # the polynomial of Joback is that of Reid
    coefficients = if constructor === Clapeyron.ReidIdeal
        a, b, c, d, e = curve.params.coeffs.values[1]
        (; a, b, c, d, e)
    else
        ideal_curve(constructor, [ideal_heat_capacity(curve, T) for T in IDEAL_GRID])
    end
    table = (;
        species = [name],
        Mw = [Float64(curve.params.Mw.values[1])],
        map(x -> [x], coefficients)...,
    )
    return Clapeyron.ParamTable(:like, table; name = file, location)
end

# `Clapeyron.recombine!` of a model, also with the `CPLNGEstIdeal`: that one is recombined as a
# `ReidIdeal`, whose `a`, ..., `e` it does not have (0.6.32), and it has nothing to calculate again.
#
# Clapeyron 0.6.32 has more equations that `recombine!` does not calculate again. BACKSAFT, ADPCSAFT and DAPT
# stop it, because it asks for the association volume of the sites, which none of them has. It leaves the
# cross terms of LJSAFT as they were. Their combining rules are those of their constructors in Clapeyron.
const OwnRecombine =
    Union{Clapeyron.BACKSAFTModel,Clapeyron.ADPCSAFTModel,Clapeyron.DAPTModel}
# (the virial equations have nothing to calculate again, and their acentric factor is not that of an alpha function)
needs_own_recombine(model) = model isa Union{OwnRecombine,Clapeyron.SecondVirialModel}

recombine_model!(model::Clapeyron.SecondVirialModel) = model

function recombine_model!(model::OwnRecombine)
    Clapeyron.recombine!(model.idealmodel)
    Clapeyron.sigma_LorentzBerthelot!(model.params.sigma)
    Clapeyron.epsilon_LorentzBerthelot!(model.params.epsilon)
    return model
end

# SAFT-VRQ Mie has no sites, and `recombine!` of Clapeyron 0.6.32 asks for them. The rules are those of its
# constructor (`transform_params`).
function recombine_model!(model::Clapeyron.SAFTVRQMieModel)
    params = model.params
    Clapeyron.recombine!(model.idealmodel)
    Clapeyron.sigma_LorentzBerthelot!(params.sigma)
    Clapeyron.epsilon_HudsenMcCoubrey!(params.epsilon, params.sigma)
    Clapeyron.lambda_LorentzBerthelot!(params.lambda_a)
    Clapeyron.lambda_LorentzBerthelot!(params.lambda_r)
    return model
end

# The values `θ` of the parameters of an `EstimationModel` in `model`, and its cross terms calculated again.
set_estimated!(model, estimation, θ) = Clapeyron._set_eos_parameters!(model, estimation, θ)

# Clapeyron ends with its `recombine!`, which fails for SAFT-VRQ Mie (above)
function set_estimated!(model::Clapeyron.SAFTVRQMieModel, estimation, θ)
    chosen = estimation.toestimate
    for (k, places) in enumerate(chosen.range_indices)
        param = getproperty(model.params, chosen.params[k])
        for (place, value) in zip(chosen.indices[k], view(θ, places))
            Clapeyron.__modify_param!(
                param,
                place,
                value,
                chosen.factor[k],
                chosen.recombine[k],
                chosen.symmetric[k],
                chosen.cross_assoc[k],
            )
        end
    end
    return recombine_model!(model)
end

function recombine_model!(model::Clapeyron.LJSAFTModel)
    Clapeyron.recombine!(model)
    Clapeyron.epsilon_LorentzBerthelot!(model.params.T_tilde)
    # the size of a segment is the cube root of `b`
    b = model.params.b
    for j in axes(b.values, 2), i in axes(b.values, 1)
        i != j && b.ismissingvalues[i, j] || continue
        b.values[i, j] = ((cbrt(b.values[i, i]) + cbrt(b.values[j, j])) / 2)^3
    end
    return model
end

function recombine_model!(model)
    if !(hasproperty(model, :idealmodel) && model.idealmodel isa Clapeyron.CPLNGEstIdeal)
        Clapeyron.recombine!(model)
        return finite_association!(model)
    end
    Clapeyron.has_sites(model) && Clapeyron.recombine!(Clapeyron.getsites(model))
    Clapeyron.has_groups(model) && Clapeyron.recombine!(model.groups)
    Clapeyron.recombine_impl!(model)
    return finite_association!(model)
end

# A combining rule of the association takes the square root of the volumes, also between two sites that do not bond:
# their volume of zero has then a derivative that is not a number, which reaches every property. Two
# such sites have no association whatever the parameters are, so the derivative is zero.
function finite_association!(model)
    hasproperty(model, :params) || return model
    for name in (:epsilon_assoc, :bondvol)
        p = hasproperty(model.params, name) ? getproperty(model.params, name) : nothing
        p isa Clapeyron.AssocParam || continue
        # (without these entries, as in the model of plain numbers)
        without_nan!(Clapeyron.raw_values(p)) && Clapeyron.dropzeros!(p.values)
    end
    return model
end

# Whether an element of zero had a derivative that is not a number; it is a plain zero then.
without_nan!(v) = false
function without_nan!(v::AbstractVector{<:ForwardDiff.Dual})
    changed = false
    for k in eachindex(v)
        iszero(ForwardDiff.value(v[k])) || continue
        all(isfinite, ForwardDiff.partials(v[k])) && continue
        v[k] = zero(v[k])
        changed = true
    end
    return changed
end
