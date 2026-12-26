# ---- the fit of the departure functions of a multifluid model (fit_departure) ----------------
# The residual Helmholtz energy of a multifluid model is linear in the coefficients of the departure
# functions: the model at the coefficients θ₀ + s is the model at θ₀ plus Σ sₖ xᵢxⱼ δ^dₖ τ^tₖ. So
# `DepartureShift` (the model of Clapeyron plus that sum, with `s` of any number type) is the model
# at any coefficients, not an approximation, and with `s` a dual number of zero value it gives the
# derivative of every property in the coefficients at a state. The derivatives of a solved state
# (the volume at a pressure, a bubble point) come from the implicit function theorem: one linear
# solve with the Jacobian of the equations of the state, at the state that Clapeyron found.

const FD = Clapeyron.ForwardDiff

# The coefficients are differentiated with a tag of their own, the innermost of every nesting:
# Clapeyron tags its derivatives by the type of the state (a `Float64` volume), not by the type of
# the model, so its derivatives of a model with dual coefficients are taken outside them.
struct DepartureTag end
FD.:≺(::Type{DepartureTag}, ::Type) = true
FD.:≺(::Type, ::Type{DepartureTag}) = false
FD.:≺(::Type{DepartureTag}, ::Type{DepartureTag}) = false

# The departure function of a fitted pair, as the shift reads it: the components `i` and `j`, the
# exponents of its terms, and the position of its first coefficient in θ (minus one).
struct ShiftPair
    i::Int
    j::Int
    d::Vector{Float64}
    t::Vector{Float64}
    offset::Int
end

struct DepartureShift{M<:Clapeyron.EoSModel,T<:Real} <: Clapeyron.EoSModel
    model::M
    pairs::Vector{ShiftPair}
    step::Vector{T}
end

Base.length(w::DepartureShift) = length(w.model)
Clapeyron.molecular_weight(w::DepartureShift, z) = Clapeyron.molecular_weight(w.model, z)
Clapeyron.Rgas(w::DepartureShift) = Clapeyron.Rgas(w.model)
Clapeyron.idealmodel(w::DepartureShift) = Clapeyron.idealmodel(w.model)
Clapeyron.eos_impl(w::DepartureShift, V, T, z) =
    Clapeyron.eos_impl(w.model, V, T, z) +
    sum(z) * Clapeyron.Rgas(w.model) * T * departure_shift(w, V, T, z)
Clapeyron.a_res(w::DepartureShift, V, T, z) =
    Clapeyron.a_res(w.model, V, T, z) + departure_shift(w, V, T, z)

# Σ sₖ xᵢxⱼ δ^dₖ τ^tₖ, the change of the reduced residual Helmholtz energy.
function departure_shift(w::DepartureShift, V, T, z)
    Σz = sum(z)
    δ, τ = Clapeyron.reduced_delta_tau(w.model, V, T, z, Σz)
    lnδ, lnτ = log(δ), log(τ)
    total = zero(Base.promote_eltype(w.step, δ, τ, z))
    for p in w.pairs
        xx = z[p.i] * z[p.j]
        iszero(xx) && continue
        sum_pair = zero(total)
        @inbounds for k in eachindex(p.d)
            sum_pair += w.step[p.offset+k] * exp(p.d[k] * lnδ + p.t[k] * lnτ)
        end
        total += xx * sum_pair
    end
    return total / (Σz * Σz)
end

# The step of zero value whose partial derivatives are those of the coefficients of the pairs that
# are present (the others do not change the point).
function seeded_step(nθ::Int, active::Vector{Int}, ::Val{N}) where {N}
    step = fill(FD.Dual{DepartureTag}(0.0, FD.Partials(ntuple(_ -> 0.0, Val(N)))), nθ)
    for (c, k) in enumerate(active)
        step[k] =
            FD.Dual{DepartureTag}(0.0, FD.Partials(ntuple(q -> Float64(q == c), Val(N))))
    end
    return step
end

dual_partials(x::FD.Dual{DepartureTag}) = collect(FD.partials(x))

# ---- properties -------------------------------------------------------------------------------
# The homogeneous properties of a mixture as functions of the volume: the function, and the root of
# the volume that its loss uses (started from the measured value, for the densities).
molar_volume_vt(model, V, T, z) = V / sum(z)
specific_volume_vt(model, V, T, z) = inv(Clapeyron.VT_mass_density(model, V, T, z))
specific_cp_vt(model, V, T, z) =
    Clapeyron.VT_isobaric_heat_capacity(model, V, T, z) /
    Clapeyron.molecular_weight(model, z)
specific_cv_vt(model, V, T, z) =
    Clapeyron.VT_isochoric_heat_capacity(model, V, T, z) /
    Clapeyron.molecular_weight(model, z)
cp_cv_vt(model, V, T, z) =
    Clapeyron.VT_isobaric_heat_capacity(model, V, T, z) /
    Clapeyron.VT_isochoric_heat_capacity(model, V, T, z)

const STATE_PROPERTIES = Dict{String,Tuple{Any,Symbol}}(
    "Molar volume" => (molar_volume_vt, :volume),
    "Mass density" => (Clapeyron.VT_mass_density, :mass_density),
    "Amount density" => (Clapeyron.VT_molar_density, :amount_density),
    "Compressibility factor" => (Clapeyron.VT_compressibility_factor, :none),
    "Isothermal compressibility" => (Clapeyron.VT_isothermal_compressibility, :none),
    "Isobaric coefficient of expansion" => (Clapeyron.VT_isobaric_expansivity, :none),
    "Speed of sound" => (Clapeyron.VT_speed_of_sound, :none),
    "Molar heat capacity at constant pressure" =>
        (Clapeyron.VT_isobaric_heat_capacity, :none),
    "Molar heat capacity at constant volume" =>
        (Clapeyron.VT_isochoric_heat_capacity, :none),
    "Joule-Thomson coefficient" => (Clapeyron.VT_joule_thomson_coefficient, :none),
    "Molar enthalpy" => (Clapeyron.VT_enthalpy, :none),
    "Molar entropy" => (Clapeyron.VT_entropy, :none),
    "Excess molar enthalpy (molar enthalpy of mixing)" =>
        (Clapeyron.VT_enthalpy, :excess),
    "Excess molar volume" => (molar_volume_vt, :excess),
    "Specific volume" => (specific_volume_vt, :none),
    "Specific heat capacity at constant pressure" => (specific_cp_vt, :none),
    "Specific heat capacity at constant volume" => (specific_cv_vt, :none),
    "Heat capacity ratio cp/cv" => (cp_cv_vt, :none),
    "Adiabatic compressibility" => (Clapeyron.VT_isentropic_compressibility, :none),
)

# The excess properties: the property of the mixture minus the mole-fraction-weighted ones of the
# pure fluids at the same pressure, temperature and phase, which a departure function does not
# change (it vanishes for a pure fluid).
const EXCESS_FUNCTIONS = Dict(
    "Excess molar enthalpy (molar enthalpy of mixing)" => Clapeyron.enthalpy,
    "Excess molar volume" => Clapeyron.volume,
)

# The bubble and dew points: the solved variable (the pressure or the temperature), the phase whose
# composition is known, and the solver.
const SATURATION_PROPERTIES = Dict{String,Tuple{Symbol,Symbol,Any}}(
    "Bubble pressure" => (:pressure, :liquid, Clapeyron.bubble_pressure),
    "Dew pressure" => (:pressure, :vapour, Clapeyron.dew_pressure),
    "Bubble temperature" => (:temperature, :liquid, Clapeyron.bubble_temperature),
    "Dew temperature" => (:temperature, :vapour, Clapeyron.dew_temperature),
)

# The methods of the saturation solvers, tried in turn as `saturation` tries them: from the measured
# value of the point, from the default start, and the fugacity method.
function saturation_methods(variable::Symbol, known::Symbol, guess::Real)
    ok = isfinite(guess) && guess > 0
    if variable === :pressure
        started =
            known === :liquid ? Clapeyron.ChemPotBubblePressure :
            Clapeyron.ChemPotDewPressure
        fallback =
            known === :liquid ? Clapeyron.FugBubblePressure() : Clapeyron.FugDewPressure()
        return (ok ? started(; p0 = Float64(guess)) : nothing, :default, fallback)
    end
    started =
        known === :liquid ? Clapeyron.ChemPotBubbleTemperature :
        Clapeyron.ChemPotDewTemperature
    fallback =
        known === :liquid ? Clapeyron.FugBubbleTemperature() : Clapeyron.FugDewTemperature()
    return (ok ? started(; T0 = Float64(guess)) : nothing, :default, fallback)
end

# The solution `(value, vl, vv, composition of the other phase)` of a bubble or dew point, or
# `nothing`.
function saturation_solution(solve::F, model, x, z, methods) where {F}
    for method in methods
        method === nothing && continue
        sol = try
            method === :default ? solve(model, x, z) : solve(model, x, z, method)
        catch err
            numerical_failure(err) || rethrow()
            nothing
        end
        sol === nothing && continue
        all(isfinite, (sol[1], sol[2], sol[3])) && all(isfinite, sol[4]) && return sol
    end
    return nothing
end

# ---- the points of the fit --------------------------------------------------------------------
struct DepartureGroup
    group::Int
    property::String
    kind::Symbol                 # :state or :saturation
    f::Any                       # the function of the volume, or the saturation solver
    guess::Symbol                # the root of the volume (:volume, :mass_density, ...), :excess
    variable::Symbol             # the solved variable of a saturation point
    known::Symbol                # the phase whose composition a saturation point gives
    phase::Symbol
    ip::Int                      # the positions of the pressure, the temperature and the
    it::Int                      # composition in the conditions (0 when absent)
    xs::Vector{Int}
    weight::Float64              # the factor of the group in the loss, see `row_weight`
end

struct DeparturePoints
    groups::Vector{DepartureGroup}
    group::Vector{Int}           # for each point, its group (an index of `groups`) and its row
    row::Vector{Int}
    weight::Vector{Float64}      # the factor W of the point: W² times its loss is its term
    offset::Vector{Float64}      # the pure-fluid part of an excess property
end

function departure_group(data::FitData, ig::Int, nc::Int, balance)
    g = data.groups[ig]
    xs = [j for (j, a) in enumerate(g.args) if ThermophysicalDB.is_composition_arg(a)]
    length(xs) == nc || throw(
        ArgumentError(
            "the group $(repr(g.property)) has $(length(xs)) mole fractions and the model $nc components: make the data with `fit_data` for `ClapeyronModel(spec)`",
        ),
    )
    ip = something(findfirst(==(:pressure), g.args), 0)
    it = something(findfirst(==(:temperature), g.args), 0)
    phase = clapeyron_phase(g.phase)
    phase === nothing && (phase = :none)
    b = isempty(balance) ? 1.0 : Float64(balance[ig])
    if haskey(SATURATION_PROPERTIES, g.property)
        variable, known, solve = SATURATION_PROPERTIES[g.property]
        return DepartureGroup(
            ig,
            g.property,
            :saturation,
            solve,
            :none,
            variable,
            known,
            phase,
            ip,
            it,
            xs,
            b * g.scale,
        )
    end
    haskey(STATE_PROPERTIES, g.property) || throw(
        ArgumentError(
            "`fit_departure` does not fit $(repr(g.property)); it fits $(join(sort!([collect(keys(STATE_PROPERTIES)); collect(keys(SATURATION_PROPERTIES))]), ", "))",
        ),
    )
    (ip > 0 || !isempty(g.density)) && it > 0 || throw(
        ArgumentError(
            "the group $(repr(g.property)) has no pressure and temperature among its conditions $(g.args)",
        ),
    )
    f, guess = STATE_PROPERTIES[g.property]
    return DepartureGroup(
        ig,
        g.property,
        :state,
        f,
        guess,
        :none,
        :none,
        phase,
        ip,
        it,
        xs,
        b * g.scale,
    )
end

function departure_points(data::FitData, model, nc::Int, subset::Symbol, balance)
    groups = DepartureGroup[]
    group, row = Int[], Int[]
    weight, offset = Float64[], Float64[]
    for ig in eachindex(data.groups)
        g = data.groups[ig]
        range = ThermophysicalDB.subset_range(g, subset)
        isempty(range) && continue
        dg = departure_group(data, ig, nc, balance)
        push!(groups, dg)
        n = length(range)
        for i in range
            w = isempty(g.weights) ? 1.0 : g.weights[i]
            push!(group, length(groups))
            push!(row, i)
            push!(weight, sqrt(dg.weight * w / (data.mean ? n : 1)))
            push!(offset, excess_offset(dg, g, i, model))
        end
    end
    return DeparturePoints(groups, group, row, weight, offset)
end

point_composition(g::FitGroup, dg::DepartureGroup, i::Int) =
    [g.conditions[j][i] for j in dg.xs]

# The pure-fluid part of an excess property at a point: Σ xᵢ fᵢ(p, T), which the departure
# functions do not change; zero for the other properties.
function excess_offset(dg::DepartureGroup, g::FitGroup, i::Int, model)
    dg.guess === :excess || return 0.0
    p, T = g.conditions[dg.ip][i], g.conditions[dg.it][i]
    z = point_composition(g, dg, i)
    f = EXCESS_FUNCTIONS[dg.property]
    return try
        f(model, p, T, z; phase = dg.phase) -
        mixing_property(model, p, T, z, f; phase = dg.phase)
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
end

# The volume of a homogeneous point: that of a point that states its density, or the root at its
# pressure, started from the measured value for a density (as the loss of the fit solves it).
function point_volume(model, dg::DepartureGroup, g::FitGroup, i::Int, z)
    if !isempty(g.density) && isfinite(g.density[i])
        return g.density[i] > 0 ? 1 / g.density[i] : NaN, true
    end
    p, T, y = g.conditions[dg.ip][i], g.conditions[dg.it][i], g.y[i]
    vol0 =
        dg.guess === :volume ? y :
        dg.guess === :mass_density ? Clapeyron.molecular_weight(model, z) / y :
        dg.guess === :amount_density ? inv(y) : NaN
    if isfinite(vol0) && vol0 > 0
        V = try
            Clapeyron.volume(model, p, T, z; phase = dg.phase, vol0)
        catch err
            numerical_failure(err) ? NaN : rethrow()
        end
        isfinite(V) && return V, false
    end
    V = try
        Clapeyron.volume(model, p, T, z; phase = dg.phase)
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
    return V, false
end

# ---- the value of a point and its derivatives in the coefficients ----------------------------
# The value of the model at a point (`NaN` without one) and, when `gradient` is given, its partial
# derivatives in the coefficients written there (zero where the model has no value). The second
# result says whether the value is the estimate of a point that the solver did not find.
function point_value!(
    gradient::Union{Nothing,AbstractVector{Float64}},
    model,
    pairs::Vector{ShiftPair},
    nθ::Int,
    dg::DepartureGroup,
    g::FitGroup,
    i::Int,
    offset::Float64,
)
    gradient === nothing || fill!(gradient, 0.0)
    dg.phase === :none && return NaN, false
    z = point_composition(g, dg, i)
    active = Int[]
    for p in pairs
        iszero(z[p.i] * z[p.j]) && continue
        append!(active, (p.offset+1):(p.offset+length(p.d)))
    end
    if dg.kind === :state
        return state_value!(gradient, model, pairs, nθ, active, dg, g, i, z, offset), false
    end
    return saturation_value!(gradient, model, pairs, nθ, active, dg, g, i, z)
end

function state_value!(gradient, model, pairs, nθ, active, dg, g, i, z, offset)
    V, fixed = point_volume(model, dg, g, i, z)
    isfinite(V) || return NaN
    T = g.conditions[dg.it][i]
    f = dg.f
    value = try
        f(model, V, T, z) - offset
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
    (gradient === nothing || isempty(active) || !isfinite(value)) && return value
    return state_gradient!(gradient, f, model, pairs, nθ, active, V, T, z, fixed, value)
end

function state_gradient!(
    gradient,
    f::F,
    model,
    pairs,
    nθ,
    active,
    V,
    T,
    z,
    fixed,
    value,
) where {F}
    N = length(active)
    w = DepartureShift(model, pairs, seeded_step(nθ, active, Val(N)))
    # the volume at the measured pressure moves with the coefficients: dV = -(∂p/∂θ) / (∂p/∂V)
    Vd = if fixed
        V
    else
        dpdθ = FD.partials(Clapeyron.pressure(w, V, T, z))
        dpdV = FD.derivative(v -> Clapeyron.pressure(model, v, T, z), V)
        FD.Dual{DepartureTag}(V, -dpdθ / dpdV)
    end
    result = try
        f(w, Vd, T, z)
    catch err
        numerical_failure(err) ? NaN : rethrow()
    end
    result isa FD.Dual || return value
    d = FD.partials(result)
    all(isfinite, d) || return value
    @inbounds for (c, k) in enumerate(active)
        gradient[k] = d[c]
    end
    return value
end

function saturation_value!(gradient, model, pairs, nθ, active, dg, g, i, z)
    x = g.conditions[dg.variable === :pressure ? dg.it : dg.ip][i]
    guess = g.y[i]
    sol = saturation_solution(
        dg.f,
        model,
        x,
        z,
        saturation_methods(dg.variable, dg.known, guess),
    )
    if sol === nothing
        # the estimate of the measured state, as the loss of the fit counts the point
        bubble = dg.known === :liquid
        estimate =
            dg.variable === :pressure ? measured_pressure(model, x, guess, z, bubble) :
            measured_temperature(model, x, guess, z, bubble)
        return estimate, isfinite(estimate)
    end
    value = Float64(sol[1])
    (gradient === nothing || isempty(active)) && return value, false
    Vk, Vo = dg.known === :liquid ? (sol[2], sol[3]) : (sol[3], sol[2])
    other = collect(Float64, sol[4])
    saturation_gradient!(
        gradient,
        model,
        pairs,
        nθ,
        active,
        dg.variable,
        x,
        value,
        z,
        Vk,
        Vo,
        other,
    )
    return value, false
end

# The equations of a bubble or dew point: equal chemical potentials of the two phases (over RT),
# equal pressures, and mole fractions of the other phase that add to one. The unknowns `u` are
# log Vk, log Vo and the composition of the other phase (the pressure is solved) or the
# temperature, log Vk, log Vo and that composition (the temperature is solved, at the pressure P).
# The chemical potentials, by the function of Clapeyron for a model of `Float64` (whose states are
# dual numbers in the Jacobian of the equations), and by a gradient in the composition for a model
# with dual coefficients (the function of Clapeyron fixes the type of its result by the state).
chemical_potentials(model, V, T, z) = Clapeyron.VT_chemical_potential(model, V, T, z)
chemical_potentials(model::DepartureShift, V, T, z) =
    FD.gradient(c -> Clapeyron.eos(model, V, T, c), z)

function saturation_equations(model, u, variable::Symbol, x, P, z)
    n = length(z)
    if variable === :pressure
        T = x
        Vk, Vo = exp(u[1]), exp(u[2])
        w = u[3:(n+2)]
    else
        T = u[1]
        Vk, Vo = exp(u[2]), exp(u[3])
        w = u[4:(n+3)]
    end
    RT = Clapeyron.Rgas(model) * T
    μk = chemical_potentials(model, Vk, T, z)
    μo = chemical_potentials(model, Vo, T, w)
    pk = Clapeyron.pressure(model, Vk, T, z)
    po = Clapeyron.pressure(model, Vo, T, w)
    if variable === :pressure
        return [(μk .- μo) ./ RT; (pk - po) / P; sum(w) - 1]
    end
    return [(μk .- μo) ./ RT; (pk - P) / P; (po - P) / P; sum(w) - 1]
end

# `value` is the solved pressure or temperature of the point, `x` the given temperature or pressure.
function saturation_gradient!(
    gradient,
    model,
    pairs,
    nθ,
    active,
    variable,
    x,
    value,
    z,
    Vk,
    Vo,
    other,
)
    u0 =
        variable === :pressure ? [log(Vk); log(Vo); other] :
        [value; log(Vk); log(Vo); other]
    # the pressure of the point: the solved one, or the given one
    Pscale = variable === :pressure ? value : x
    J = try
        FD.jacobian(u -> saturation_equations(model, u, variable, x, Pscale, z), u0)
    catch err
        numerical_failure(err) ? nothing : rethrow()
    end
    (J === nothing || !all(isfinite, J)) && return gradient
    N = length(active)
    w = DepartureShift(model, pairs, seeded_step(nθ, active, Val(N)))
    Fθ = saturation_equations(w, u0, variable, x, Pscale, z)
    B = [FD.partials(Fθ[r])[c] for r in eachindex(Fθ), c = 1:N]
    du = try
        -(J \ B)
    catch err
        numerical_failure(err) ? nothing : rethrow()
    end
    (du === nothing || !all(isfinite, du)) && return gradient
    if variable === :pressure
        T = x
        dp = FD.partials(Clapeyron.pressure(w, Vk, T, z))
        dpdV = FD.derivative(v -> Clapeyron.pressure(model, v, T, z), Vk)
        @inbounds for (c, k) in enumerate(active)
            gradient[k] = dp[c] + dpdV * Vk * du[1, c]
        end
    else
        @inbounds for (c, k) in enumerate(active)
            gradient[k] = du[1, c]
        end
    end
    return gradient
end

# ---- residuals --------------------------------------------------------------------------------
# A loss as a least-squares residual: the signed root of twice the loss, so that half its square is
# the loss of the point.
signed_root(::SquaredLoss, r) = r
signed_root(l::ThermophysicalDB.HuberLoss, r) =
    abs(r) <= l.delta ? r : copysign(sqrt(l.delta * (2 * abs(r) - l.delta)), r)
signed_root(l, r) = throw(
    ArgumentError(
        "`fit_departure` takes `SquaredLoss()` or `HuberLoss(delta)`, got $(typeof(l))",
    ),
)

struct ResidualSettings{L}
    loss::L
    deviation::PropertyDeviations
    penalty::Float64
end

# The residuals of the points (and, with `J`, their Jacobian) for the model `model`, whose
# departure functions are at θ. Returns the number of points that the model gives no value at, or
# only the estimate.
function departure_residuals!(
    r::Vector{Float64},
    J::Union{Nothing,Matrix{Float64}},
    model,
    pairs::Vector{ShiftPair},
    nθ::Int,
    data::FitData,
    points::DeparturePoints,
    s::ResidualSettings,
)
    # the deviation of each group and the factor of its unit
    specs = map(data.groups) do g
        spec = ThermophysicalDB.deviation_of(s.deviation, g.property)
        return spec, ThermophysicalDB.unit_factor(spec)
    end
    unsolved = Threads.Atomic{Int}(0)
    Threads.@threads for q in eachindex(points.row)
        dg = points.groups[points.group[q]]
        g = data.groups[dg.group]
        spec, factor = specs[dg.group]
        i = points.row[q]
        gradient = J === nothing ? nothing : zeros(nθ)
        value, estimated =
            point_value!(gradient, model, pairs, nθ, dg, g, i, points.offset[q])
        (estimated || !isfinite(value)) && Threads.atomic_add!(unsolved, 1)
        W = points.weight[q]
        dev(c) =
            factor *
            ThermophysicalDB.deviation_value(spec.kind, g.y[i], c, spec.alpha, spec.epsilon)
        d = isfinite(value) ? dev(value) : NaN
        if !isfinite(d)
            r[q] = W * signed_root(s.loss, s.penalty)
            J === nothing || (J[q, :] .= 0.0)
            continue
        end
        r[q] = W * signed_root(s.loss, d)
        J === nothing && continue
        if estimated
            J[q, :] .= 0.0
            continue
        end
        slope =
            FD.derivative(dev, value) * FD.derivative(x -> signed_root(s.loss, x), d) * W
        @inbounds for k = 1:nθ
            J[q, k] = slope * gradient[k]
        end
    end
    return unsolved[]
end

# ---- the model at the coefficients ------------------------------------------------------------
# The positions of the departure functions of the fitted pairs among the stored ones of the model.
function departure_slots(model, pairs::Vector{ShiftPair})
    return map(pairs) do p
        found = departure_entries(model, p.i, p.j)
        length(found) == 1 || throw(
            ArgumentError(
                "the model has $(length(found)) departure functions for the pair ($(p.i), $(p.j)), expected one",
            ),
        )
        only(found)
    end
end

function set_coefficients!(model, pairs::Vector{ShiftPair}, slots::Vector{Int}, θ)
    values = Clapeyron.SparseArrays.nonzeros(model.departure.params.parameters.values)
    for (p, k) in zip(pairs, slots)
        K = length(p.d)
        terms = Dict{Symbol,Any}(
            :type => "ResidualHelmholtzPower",
            :n => θ[(p.offset+1):(p.offset+K)],
            :d => p.d,
            :t => p.t,
            :l => zeros(K),
        )
        values[k] = Clapeyron.create_departure(terms, 1.0)
    end
    return model
end

# ---- the fit ----------------------------------------------------------------------------------
function fitted_pair_indices(spec::MultifluidSpec, pairs)
    names = spec.components
    n = length(names)
    pairs === nothing && return [(i, j) for i = 1:n for j = (i+1):n]
    out = Tuple{Int,Int}[]
    for p in pairs
        length(p) == 2 || throw(ArgumentError("a pair is two components, got $(repr(p))"))
        a, b = p
        i = a isa Integer ? Int(a) : findfirst(==(String(a)), names)
        j = b isa Integer ? Int(b) : findfirst(==(String(b)), names)
        (i === nothing || j === nothing || !(1 <= i <= n) || !(1 <= j <= n) || i == j) &&
            throw(
                ArgumentError(
                    "the pair $(repr(p)) is not two different components of $(join(names, ", "))",
                ),
            )
        push!(out, (min(i, j), max(i, j)))
    end
    allunique(out) || throw(ArgumentError("each pair is given once"))
    return out
end

function start_coefficients(spec::MultifluidSpec, indices, d, t, start)
    K = length(d)
    if start isa AbstractVector
        length(start) == K * length(indices) || throw(
            DimensionMismatch(
                "`start` has $(length(start)) coefficients and the pairs $(K * length(indices))",
            ),
        )
        return Vector{Float64}(start)
    end
    start in (:auto, :zero, :generalized) || throw(
        ArgumentError(
            "`start` is :auto, :zero, :generalized or a vector of the coefficients, got $(repr(start))",
        ),
    )
    θ = Float64[]
    for (i, j) in indices
        if start === :generalized
            append!(θ, ThermophysicalDB.GERG2008_GENERALIZED_N)
            continue
        end
        given = spec_pair(spec, spec.components[i], spec.components[j])
        dep = given === nothing ? nothing : given.departure
        if start === :auto && dep !== nothing && ThermophysicalDB.same_exponents(dep, d, t)
            append!(θ, dep.F .* dep.n)
        else
            append!(θ, zeros(K))
        end
    end
    return θ
end

# The description with the departure functions of the pairs at θ.
function with_departures(spec::MultifluidSpec, indices, d, t, θ, note::AbstractString)
    rows = ThermophysicalDB.multifluid_pairs(spec)
    pairs = copy(spec.pairs)
    K = length(d)
    for (q, (i, j)) in enumerate(indices)
        a, b = spec.components[i], spec.components[j]
        dep = MultifluidDeparture(θ[((q-1)*K+1):(q*K)], d, t)
        row = only(r for r in rows if minmax(r.a, r.b) == minmax(a, b))
        given = spec_pair(spec, a, b)
        filter!(p -> minmax(p.a, p.b) != minmax(a, b), pairs)
        βT, γT, βv, γv =
            given === nothing ?
            (
                row.a == a ? (row.beta_T, row.gamma_T, row.beta_v, row.gamma_v) :
                (inv(row.beta_T), row.gamma_T, inv(row.beta_v), row.gamma_v)
            ) : (given.beta_T, given.gamma_T, given.beta_v, given.gamma_v)
        # the pair is fitted; the note keeps where its reducing functions come from
        text = string(
            note,
            "; reducing functions: ",
            given === nothing ? row.note : given.note,
        )
        push!(
            pairs,
            MultifluidPair(
                a,
                b;
                beta_T = βT,
                gamma_T = γT,
                beta_v = βv,
                gamma_v = γv,
                departure = dep,
                origin = :fitted,
                note = text,
            ),
        )
    end
    return MultifluidSpec(spec.components; base = spec.base, pures = spec.pures, pairs)
end

# ---- the problem ------------------------------------------------------------------------------
# The `build` of a `FitProblem` of departure functions: the model of `spec` with a departure function
# of the exponents `d` and `t` in each of the `pairs`, at the coefficients that it is called with.
struct DepartureRecipe{M<:ClapeyronModel}
    spec::MultifluidSpec
    template::M
    pairs::Vector{ShiftPair}
    slots::Vector{Int}
    structure::Symbol
end

Base.show(io::IO, r::DepartureRecipe) =
    print(io, "DepartureRecipe(", r.template, ", ", length(r.pairs), " pairs)")

pair_indices(r::DepartureRecipe) = [(p.i, p.j) for p in r.pairs]

# The coefficients set the departure functions of Clapeyron, which hold `Float64`.
ThermophysicalDB.differentiation_hint(::DepartureRecipe) = :finite

function (r::DepartureRecipe)(p::NamedTuple)
    model = deepcopy(r.template.model)
    set_coefficients!(model, r.pairs, r.slots, collect(Float64, values(p)))
    return ClapeyronModel(
        model,
        r.template.constructor,
        r.template.components,
        r.template.options,
    )
end

function ThermophysicalDB.departure_problem(
    data::FitData,
    spec::MultifluidSpec;
    pairs = nothing,
    structure::Symbol = :gerg2008_generalized,
    start = :auto,
    loss = SquaredLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 10.0,
)
    length(spec.components) >= 2 || throw(
        ArgumentError(
            "a departure function is a function of a pair; the model has one component",
        ),
    )
    indices = fitted_pair_indices(spec, pairs)
    isempty(indices) && throw(ArgumentError("there are no pairs to fit"))
    d, t = ThermophysicalDB.departure_exponents(structure)
    K = length(d)
    θ0 = start_coefficients(spec, indices, d, t, start)
    shift_pairs = [ShiftPair(i, j, d, t, (q - 1) * K) for (q, (i, j)) in enumerate(indices)]
    # the model with a departure function of the structure in every fitted pair
    template =
        ClapeyronModel(with_departures(spec, indices, d, t, θ0, "start of fit_departure"))
    slots = departure_slots(template.model, shift_pairs)
    names = [Symbol("n", k, "_", i, j) for (i, j) in indices for k = 1:K]
    return FitProblem(
        data,
        DepartureRecipe(spec, template, shift_pairs, slots, structure),
        ParameterSpace([name => n for (name, n) in zip(names, θ0)]);
        loss,
        deviation,
        penalty,
    )
end

# The residuals of the problem with their exact Jacobian, for the backend `:least_squares`.
function ThermophysicalDB.least_squares_system(
    problem::FitProblem{<:DepartureRecipe},
    subset::Symbol,
)
    recipe, data = problem.build, problem.data
    signed_root(problem.loss, 1.0)          # an error for a loss that is not a sum of squares
    nθ = sum(p -> length(p.d), recipe.pairs)
    length(free_initial(problem.space)) == nθ || throw(
        ArgumentError(
            "the backend :least_squares fits all the coefficients of the departure functions; some are fixed",
        ),
    )
    working = deepcopy(recipe.template.model)
    nc = length(recipe.spec.components)
    points = departure_points(data, working, nc, subset, problem.balance)
    settings = ResidualSettings(problem.loss, problem.deviation, problem.penalty)
    function residuals!(r, J, θ)
        set_coefficients!(working, recipe.pairs, recipe.slots, θ)
        return departure_residuals!(r, J, working, recipe.pairs, nθ, data, points, settings)
    end
    return ThermophysicalDB.LeastSquaresSystem(
        residuals!,
        [points.groups[g].group for g in points.group],
    )
end

# The departure functions of a fit written into a description, which may have more components than
# the fitted model.
function ThermophysicalDB.with_fitted_pairs(
    spec::MultifluidSpec,
    result::FitResult{<:FitProblem{<:DepartureRecipe}};
    note::Union{Nothing,AbstractString} = nothing,
)
    recipe = result.problem.build
    position(k) =
        something(findfirst(==(recipe.spec.components[k]), spec.components), Some(nothing))
    indices = map(pair_indices(recipe)) do (i, j)
        a, b = position(i), position(j)
        (a === nothing || b === nothing) && throw(
            ArgumentError(
                "the fitted pair ($(recipe.spec.components[i]), $(recipe.spec.components[j])) is not one of the description",
            ),
        )
        minmax(a, b)
    end
    data = result.problem.data
    text =
        note === nothing ?
        "departure function fitted to $(ThermophysicalDB.npoints(data, :train)) training points of $(length(data.references)) references ($(recipe.structure))" :
        String(note)
    first_pair = first(recipe.pairs)
    return with_departures(spec, indices, first_pair.d, first_pair.t, result.θ, text)
end

function ThermophysicalDB.fit_departure(
    data::FitData,
    spec::MultifluidSpec;
    pairs = nothing,
    structure::Symbol = :gerg2008_generalized,
    start = :auto,
    loss = SquaredLoss(),
    deviation = PropertyDeviations(),
    penalty::Real = 10.0,
    kwargs...,
)
    problem = ThermophysicalDB.departure_problem(
        data,
        spec;
        pairs,
        structure,
        start,
        loss,
        deviation,
        penalty,
    )
    result = ThermophysicalDB.fit_parameters(problem; backend = :least_squares, kwargs...)
    names = spec.components
    return ThermophysicalDB.DepartureFit(
        ThermophysicalDB.with_fitted_pairs(spec, result),
        result.model,
        [(names[i], names[j]) for (i, j) in pair_indices(problem.build)],
        collect(Symbol, ThermophysicalDB.free_names(problem.space)),
        result.θ,
        free_initial(problem.space),
        result.solution.stderror,
        result.losses,
        result.history,
        result.retcode,
        result.solution.points,
        result.solution.unsolved,
        result,
    )
end
