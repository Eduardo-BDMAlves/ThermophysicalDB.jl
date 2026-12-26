# `fit_helmholtz`: estimate the coefficients of a residual Helmholtz energy from the data of a `FitData`
# and return the equation as a `SingleFluid` of Clapeyron.jl.
#
# The rows are made from the groups of the data (one group per property and phase, made for a
# `ClapeyronModel` of the fluid, so the conditions are pressure in pascal and temperature in kelvin and the
# values are in SI). These kinds of rows are understood (see `helmholtz_row!`):
#
#   density (mass, amount, molar volume, specific volume) -> a pressure row at the measured density
#   isochoric heat capacity (molar, specific)             -> a `:cv` row
#   isobaric heat capacity (molar, specific)              -> a `:cp` row (Gauss-Newton)
#   speed of sound                                         -> a `:w2` row (Gauss-Newton)
#   isothermal / adiabatic compressibility                 -> `:kappaT` / `:kappaS` rows (Gauss-Newton)
#   second virial coefficient                              -> a `:B` row (linear)
#   heat capacities of the ideal gas (phase "Ideal gas")   -> `:cv0` / `:cp0` rows, with `ideal = :fit`
#
# A density is a state `(rho, T)` with the pressure as the value, so its row needs no model density;
# the rows of the other properties are given at `(p, T)` and the density of the state is that of the
# current equation (Clapeyron's volume solver), so those properties are linearized at the density of
# the previous iterate and iterated. A point that states its density in place of the pressure (an isochore,
# `FitGroup.density`) is a row at that density: `:cv` is then exact and linear, and the others are linearized
# only in the coefficients, with no density to solve for. Vapor pressures and saturated densities are rows on the saturation line
# of the current equation (`helmholtz_saturation.jl`). Properties of other kinds (enthalpy...) are left out
# and named in a warning.

# kind, and the factor from the SI unit of the group to the model unit of the row
function helmholtz_row_spec(property::AbstractString)
    property == "Mass density" && return (:pressure, :mass)
    property == "Amount density" && return (:pressure, :amount)
    property == "Molar volume" && return (:pressure, :molar_volume)
    property == "Specific volume" && return (:pressure, :specific_volume)
    property == "Molar heat capacity at constant volume" && return (:cv, :molar)
    property == "Specific heat capacity at constant volume" && return (:cv, :specific)
    property == "Molar heat capacity at constant pressure" && return (:cp, :molar)
    property == "Specific heat capacity at constant pressure" && return (:cp, :specific)
    property == "Speed of sound" && return (:w2, :direct)
    property == "Isothermal compressibility" && return (:kappaT, :direct)
    property == "Adiabatic compressibility" && return (:kappaS, :direct)
    startswith(property, "Second virial coefficient") && return (:B, :direct)
    property == "Vapor or sublimation pressure" && return (:satp, :direct)
    return nothing
end

# ---- the ideal part: c_v0 / R = c0 + sum_i n_i psi(t_i tau), linear in (c0, n_i) at fixed exponents ----------------

# Planck-Einstein function x^2 e^x / (e^x - 1)^2 = (x / 2 sinh(x / 2))^2, even in x.
@inline function planck_einstein(x::Real)
    h = abs(x) / 2
    h < 1.0e-8 && return 1.0
    return (h / sinh(h))^2
end

# `psi` of one temperature: 1 for the constant term and one Planck-Einstein function for each exponent.
function ideal_basis!(
    psi::AbstractVector{Float64},
    t::AbstractVector{Float64},
    Tr::Real,
    T::Real,
)
    psi[1] = 1.0
    @inbounds for i in eachindex(t)
        psi[i+1] = planck_einstein(t[i] * Tr / T)
    end
    return psi
end

# Starting amplitudes `[c0; n_i]` of the template for the exponents `t` (zero for an exponent that the
# template does not have), and the check that the template has the Wagner form of the ideal part.
function ideal_start(template::Clapeyron.SingleFluid, exponents)
    id = template.ideal
    id isa Clapeyron.SingleFluidIdealParam || throw(
        ArgumentError(
            "`ideal = :fit` needs a template with a `SingleFluidIdealParam`, got $(typeof(id))",
        ),
    )
    (all(==(1.0), id.c_gpe) && all(==(-1.0), id.d_gpe)) || throw(
        ArgumentError(
            "`ideal = :fit` needs the Planck-Einstein form `n log(1 - exp(t tau))` of the template",
        ),
    )
    t =
        exponents === nothing ? copy(id.t_gpe) :
        convert(Vector{Float64}, collect(exponents))
    all(<(0), t) || throw(
        ArgumentError(
            "the exponents of the ideal part are negative (`n log(1 - exp(t tau))` with t = -theta / Tc), got $(t)",
        ),
    )
    n = [(j = findfirst(==(ti), id.t_gpe); j === nothing ? 0.0 : id.n_gpe[j]) for ti in t]
    return t, vcat(Float64(id.c0), n)
end

# The template with the amplitudes `m = [c0; n_i]` at the exponents `t` in its ideal part.
function with_ideal(
    template::Clapeyron.SingleFluid,
    t::Vector{Float64},
    m::AbstractVector{Float64},
)
    id = template.ideal
    new = Clapeyron.SingleFluidIdealParam(
        id.a1,
        id.a2,
        m[1],
        m[2:end],
        t,
        ones(length(t)),
        fill(-1.0, length(t)),
        copy(id.n_p),
        copy(id.t_p),
        copy(id.n_gerg),
        copy(id.v_gerg),
        id.R0,
        id.c1,
    )
    new.ref_a .= id.ref_a
    return Clapeyron.SingleFluid(
        copy(template.components),
        deepcopy(template.properties),
        deepcopy(template.ancillaries),
        new,
        deepcopy(template.residual),
        copy(template.references),
    )
end

# The same constraints with `M` columns of zeros for the coefficients of the ideal part.
function pad_constraints(cons::ThermophysicalDB.LinearConstraints, M::Integer)
    M == 0 && return cons
    return ThermophysicalDB.LinearConstraints(
        hcat(cons.rows, zeros(size(cons.rows, 1), M)),
        cons.rhs,
    )
end


struct HelmholtzRows
    kind::Vector{Symbol}
    group::Vector{Int}
    phase::Vector{Symbol}
    p::Vector{Float64}
    T::Vector{Float64}
    rho::Vector{Float64}          # measured molar density (mol/m3) of a pressure row, the stated density of a
    # point given at (rho, T) in place of (p, T), NaN otherwise
    y::Vector{Float64}            # value in the model unit: Pa, J/(mol K), m2/s2
    urel::Vector{Float64}         # relative standard uncertainty of the measured number
    wscale::Vector{Float64}       # weight of the point and of its group
end

function helmholtz_rows(
    data::FitData,
    subset::Symbol,
    Mw::Float64,
    default_uncertainty::Float64;
    ideal::Bool = false,
    saturation::Bool = true,
    warn::Bool = true,
)
    kind = Symbol[]
    group = Int[]
    phase = Symbol[]
    p = Float64[]
    T = Float64[]
    rho = Float64[]
    y = Float64[]
    urel = Float64[]
    wscale = Float64[]
    names = String[]
    skipped = String[]
    M = Mw / 1000                 # kg/mol
    for (ig, g) in enumerate(data.groups)
        spec = helmholtz_row_spec(g.property)
        if spec === nothing
            push!(skipped, g.property)
            continue
        end
        k, how = spec
        satp = k === :satp
        if satp && !saturation
            push!(skipped, g.property * " (`saturation = false`)")
            continue
        end
        expected = satp ? (:temperature,) : (:pressure, :temperature)
        g.args == expected || throw(
            ArgumentError(
                "`fit_helmholtz` needs the conditions $(expected) in `$(g.property)`, got $(g.args)",
            ),
        )
        ph = clapeyron_phase(g.phase)
        ph === nothing && continue
        gas = (k === :cv || k === :cp) && occursin("ideal gas", lowercase(g.phase))
        if gas
            if !ideal
                push!(skipped, g.property * " (ideal gas; `ideal = :fit` uses it)")
                continue
            end
            ph = :stable
        end
        range = ThermophysicalDB.subset_range(g, subset)
        isempty(range) && continue
        known = [u for u in g.uncertainty[range] if isfinite(u)]
        fallback =
            isempty(known) ? default_uncertainty : sort!(known)[(length(known)+1)÷2] / 2
        ng = length(range)
        norm_group = data.mean ? 1 / sqrt(ng) : 1.0
        for i in range
            v = g.y[i]
            Ti = satp ? g.conditions[1][i] : g.conditions[2][i]
            pi_ = satp ? NaN : g.conditions[1][i]
            (isfinite(v) && isfinite(Ti)) || continue
            # a point that states its density is a row at that density, with no root of the equation to find
            state_rho = (satp || isempty(g.density)) ? NaN : g.density[i]
            at_state = !satp && !isfinite(pi_) && isfinite(state_rho) && k !== :pressure
            # a density without pressure is a saturated density: its pressure is the vapor pressure of the equation
            sat_density = false
            if !satp && !isfinite(pi_) && !at_state
                (k === :pressure && saturation && (ph === :liquid || ph === :vapour)) ||
                    continue
                sat_density = true
            end
            u =
                (!isempty(g.uncertainty) && isfinite(g.uncertainty[i])) ?
                g.uncertainty[i] / 2 : fallback
            ρ = NaN
            value = v
            if k === :pressure
                ρ =
                    how === :mass ? v / M :
                    how === :amount ? v : how === :molar_volume ? 1 / v : 1 / (v * M)
                value = sat_density ? ρ : pi_
            elseif k === :cv || k === :cp
                how === :specific && (value = v * M)
            elseif k === :w2
                value = v^2
                u *= 2
            end
            at_state && (ρ = state_rho)
            # `weights = :uncertainty` of `fit_data` is the `1/u²` that the division of the row by its
            # uncertainty already gives: only the weights of data without uncertainties are left to apply
            pw = isempty(g.weights) || !isempty(known) ? 1.0 : g.weights[i]
            wt = sqrt(pw * g.scale) * norm_group
            rowkind =
                satp ? :satp :
                sat_density ? (ph === :liquid ? :satDL : :satDV) :
                gas ? (k === :cp ? :cp0 : :cv0) : k
            push!(kind, rowkind)
            push!(group, ig)
            push!(phase, ph)
            push!(p, pi_)
            push!(T, Ti)
            push!(rho, sat_density ? NaN : ρ)
            push!(y, value)
            push!(urel, max(u, 1.0e-12))
            push!(wscale, wt)
        end
    end
    (isempty(skipped) || !warn) ||
        @warn "`fit_helmholtz` left out properties it has no row for" properties =
            unique(skipped)
    return HelmholtzRows(kind, group, phase, p, T, rho, y, urel, wscale)
end

# The design matrix, the residuals and the weights at the coefficients of `terms`, with the equation
# `fluid` built from them. `only_pressure` keeps the rows that need no model density.
function helmholtz_system(
    rows::HelmholtzRows,
    terms,
    fluid,
    only_pressure::Bool,
    ideal_t::Union{Nothing,Vector{Float64}} = nothing,
    saturation_on::Bool = true,
    saturation_scale::Float64 = 1.0,
)
    pr = fluid.properties
    R = pr.Rgas
    M0 = pr.Mw / 1000
    ideal = Clapeyron.idealmodel(fluid)
    N = length(terms)
    keep = Int[]
    M = ideal_t === nothing ? 0 : length(ideal_t) + 1       # coefficients of the ideal part
    Jfull = Matrix{Float64}(undef, length(rows.kind), N + M)   # filled row by row, trimmed at the end
    row = Vector{Float64}(undef, N)
    psi = Vector{Float64}(undef, M)
    col = Vector{Float64}(undef, M)
    r = Float64[]
    w = Float64[]
    sigma = Float64[]
    U = Matrix{Float64}(undef, 6, N)
    Ul = Matrix{Float64}(undef, 6, N)
    Uv = Matrix{Float64}(undef, 6, N)
    satcache = Dict{Float64,Union{Nothing,NTuple{3,Float64}}}()
    for i in eachindex(rows.kind)
        k = rows.kind[i]
        only_pressure && k !== :pressure && continue
        if k in SATURATION_KINDS
            saturation_on || continue
            st = get!(() -> eos_saturation(fluid, rows.T[i]), satcache, rows.T[i])
            st === nothing && continue
            f = saturation_row!(row, k, terms, pr, st, rows.T[i], Ul, Uv)
            residual = rows.y[i] - f
            σ = abs(rows.y[i]) * rows.urel[i]
            if k === :satp
                # the vapor pressure is close to exponential in the coefficients: work with its logarithm
                row ./= f
                residual = log(rows.y[i] / f)
                σ = rows.urel[i]
                f = log(f)
            end
            (
                isfinite(f) &&
                isfinite(residual) &&
                isfinite(σ) &&
                σ > 0 &&
                all(isfinite, row)
            ) || continue
            push!(keep, i)
            Jfull[length(keep), 1:N] = row
            M > 0 && (Jfull[length(keep), (N+1):(N+M)] .= 0.0)
            push!(r, residual)
            push!(sigma, σ)
            push!(w, saturation_scale * rows.wscale[i] / σ)
            continue
        end
        kr = k
        T = rows.T[i]
        τ = pr.Tr / T
        if kr === :pressure
            δ = rows.rho[i] / pr.rhor
            a0tt = 0.0
        elseif k === :B
            δ = 1.0e-8              # the limit of vanishing density
            a0tt = 0.0
        elseif k === :cv0 || k === :cp0
            δ = 1.0                 # no residual part: any density
            a0tt = -Clapeyron.VT_isochoric_heat_capacity(ideal, 1.0, T) / (R * τ^2)
        else
            # a stated density fixes the state; otherwise an intermediate equation can have no root at (p, T),
            # and the row waits for the next iterate
            V = if isfinite(rows.rho[i])
                1 / rows.rho[i]
            else
                try
                    Float64(Clapeyron.volume(fluid, rows.p[i], T; phase = rows.phase[i]))
                catch
                    NaN
                end
            end
            (isfinite(V) && V > 0) || continue
            δ = 1 / (V * pr.rhor)
            cv0 = Clapeyron.VT_isochoric_heat_capacity(ideal, V, T)
            a0tt = -cv0 / (R * τ^2)
        end
        (isfinite(δ) && δ > 0) || continue
        ThermophysicalDB.unit_matrix!(U, terms, δ, τ)
        f = ThermophysicalDB.helmholtz_row!(
            row,
            U,
            kr,
            terms,
            δ,
            τ;
            T,
            rhor = pr.rhor,
            a0tt,
            R,
            molar_mass = M0,
        )
        residual = rows.y[i] - f
        # standard uncertainty of the number in the unit of the row
        σ = if kr === :pressure
            n = terms.n
            αδ = αδδ = 0.0
            @inbounds for j = 1:N
                αδ += n[j] * U[2, j]
                αδδ += n[j] * U[4, j]
            end
            D = abs(1 + 2δ * αδ + δ^2 * αδδ)
            R * T * D * rows.rho[i] * rows.urel[i]
        else
            abs(rows.y[i]) * rows.urel[i]
        end
        (isfinite(f) && isfinite(residual) && isfinite(σ) && σ > 0 && all(isfinite, row)) ||
            continue
        push!(keep, i)
        Jfull[length(keep), 1:N] = row
        if M > 0
            ideal_basis!(psi, ideal_t, pr.Tr, T)
            ThermophysicalDB.helmholtz_ideal_row!(
                col,
                kr,
                psi,
                U,
                terms,
                δ,
                τ;
                T,
                rhor = pr.rhor,
                a0tt,
                R,
                molar_mass = M0,
            )
            Jfull[length(keep), (N+1):(N+M)] = col
        end
        push!(r, residual)
        push!(sigma, σ)
        push!(w, rows.wscale[i] / σ)
    end
    J = Jfull[1:length(keep), :]
    return (; J, r, w, sigma, keep)
end


# The cost that the saturation phase lowers: the weighted sum of squares of the rows, with a charge for each
# saturation row that the equation cannot give (it has no saturation state at that temperature).
const MISSING_SATURATION_CHARGE = 100.0
function phase_cost(
    sys,
    w,
    rows::HelmholtzRows,
    n_saturation::Integer,
    n_other::Integer = 0,
)
    n_sat = count(in(SATURATION_KINDS), view(rows.kind, sys.keep))
    missing = (n_saturation - n_sat) + max(0, n_other - (length(sys.keep) - n_sat))
    return sum(abs2, w .* sys.r) + MISSING_SATURATION_CHARGE * missing
end

# ---- robust weights (iteratively reweighted least squares) ---------------------------------------

const ROBUST_LOSSES = (:none, :huber, :cauchy, :tukey)

# Weight factor of the loss on the standardized deviation `u`: `psi(u) / u`, so that the weighted squares
# reproduce the loss. Huber: 1 up to `k` and `k / |u|` beyond (convex, the safe default); Cauchy:
# `1 / (1 + (u / k)^2)` and Tukey's biweight `(1 - (u / k)^2)^2` (zero beyond `k`) redescend: a gross error
# ends with no pull at all, which Huber's constant pull cannot offer (not convex, hence the Huber warm-up).
@inline function robust_factor(loss::Symbol, u::Real, k::Real)
    a = abs(u)
    loss === :huber && return a <= k ? 1.0 : k / a
    loss === :tukey && return a >= k ? 0.0 : (1 - (a / k)^2)^2
    return 1 / (1 + (u / k)^2)
end

# Median of the absolute values, without Statistics.
function median_abs(z::AbstractVector{<:Real})
    a = sort!(abs.(z))
    n = length(a)
    return isodd(n) ? a[(n+1)÷2] : (a[n÷2] + a[n÷2+1]) / 2
end

# Leverage (diagonal of the hat matrix) of the weighted rows over the free coefficients, at the numerical rank.
function row_leverage(
    J::AbstractMatrix{Float64},
    w::AbstractVector{Float64},
    free::AbstractVector{Bool},
)
    A = J .* w
    s = [norm(view(A, :, j)) for j in axes(A, 2)]
    live = [j for j in axes(A, 2) if s[j] > 0 && free[j]]
    isempty(live) && return zeros(size(A, 1))
    F = svd(A[:, live] ./ s[live]')
    k = count(>(1.0e-10 * F.S[1]), F.S)
    return vec(sum(abs2, view(F.U, :, 1:k); dims = 2))
end

# Updates `omega` (one factor per row of `rows`) from the deviations of the current equation. The deviation
# of a group is standardized by its uncertainty and, when the group as a whole is worse than declared, by
# a robust scale (`1.4826 * median |z|`, never below 1): a group whose uncertainties are optimistic is not
# thrown away, only its isolated points are.
function update_robust!(omega, rows, sys, loss::Symbol, k::Real, leverage = nothing)
    for ig in unique(rows.group[sys.keep])
        idx = [j for (j, i) in enumerate(sys.keep) if rows.group[i] == ig]
        z = sys.r[idx] ./ sys.sigma[idx]
        # studentized: a row that the equation follows by itself (high leverage) shows a smaller deviation than it has
        leverage === nothing ||
            (z = z ./ sqrt.(1 .- clamp.(view(leverage, idx), 0.0, 0.95)))
        if loss === :trim
            # concentration step (as in least trimmed squares): the fraction `k` of the rows with the smallest
            # deviations keeps its weight, the others none
            cut = sort!(abs.(z))[clamp(ceil(Int, k * length(z)), 1, length(z))]
            for (jj, j) in enumerate(idx)
                omega[sys.keep[j]] = abs(z[jj]) <= max(cut, 1.0) ? 1.0 : 0.0
            end
            continue
        end
        scale = max(1.0, 1.4826 * median_abs(z))
        for (jj, j) in enumerate(idx)
            omega[sys.keep[j]] = robust_factor(loss, z[jj] / scale, k)
        end
    end
    return omega
end

# ---- values that the user sets --------------------------------------------------------------------

const PROPERTY_FIELDS = (
    :Mw,
    :Tr,
    :rhor,
    :lb_volume,
    :Tc,
    :Pc,
    :rhoc,
    :Ttp,
    :ptp,
    :rhov_tp,
    :rhol_tp,
    :acentricfactor,
    :Rgas,
    :pseudo_pure,
)

function critical_values(critical::NamedTuple, Mw::Real)
    for k in keys(critical)
        k in (:T, :p, :rho, :rho_mass) || throw(
            ArgumentError(
                "unknown critical value `$k`; use `T` (K), `p` (Pa), `rho` (mol/m3) or `rho_mass` (kg/m3)",
            ),
        )
    end
    T = get(critical, :T, nothing)
    p = get(critical, :p, nothing)
    rho = get(critical, :rho, nothing)
    if rho === nothing && haskey(critical, :rho_mass)
        rho = critical.rho_mass / Mw * 1000
    end
    return (T = T, p = p, rho = rho)
end

function critical_values(c::ThermophysicalDB.CriticalConstants, Mw::Real)
    val(x) = x === nothing ? nothing : Float64(x.value)
    rho = val(c.density)
    return (
        T = val(c.temperature),
        p = val(c.pressure),
        rho = rho === nothing ? nothing : rho / Mw * 1000,
    )
end

critical_values(::Nothing, Mw::Real) = (T = nothing, p = nothing, rho = nothing)

"""
Template with the values that the user sets adopted: `properties` (any field of Clapeyron's
`SingleFluidProperties`, for example `Mw`, `Rgas`, `Ttp`, `ptp`, `Tr`, `rhor`) and `critical` (`T`, `p`, `rho`
or `rho_mass`, or a `CriticalConstants`). A critical value is adopted as the critical constant of the fluid
and, unless `Tr` or `rhor` are given, as its reducing parameter.
"""
function adopt_values(template::Clapeyron.SingleFluid, critical, properties::NamedTuple)
    pr = template.properties
    for k in keys(properties)
        k in PROPERTY_FIELDS || throw(
            ArgumentError(
                "unknown property `$k`; the fields are $(join(PROPERTY_FIELDS, ", "))",
            ),
        )
    end
    Mw = Float64(get(properties, :Mw, pr.Mw))
    cv = critical_values(critical, Mw)
    values = Dict{Symbol,Any}(k => getfield(pr, k) for k in PROPERTY_FIELDS)
    cv.T === nothing || (values[:Tc] = Float64(cv.T); values[:Tr] = Float64(cv.T))
    cv.p === nothing || (values[:Pc] = Float64(cv.p))
    cv.rho === nothing || (values[:rhoc] = Float64(cv.rho); values[:rhor] = Float64(cv.rho))
    for (k, v) in pairs(properties)
        values[k] = v isa Bool ? v : convert(typeof(getfield(pr, k)), v)
    end
    new = Clapeyron.SingleFluidProperties(
        ntuple(i -> values[PROPERTY_FIELDS[i]], length(PROPERTY_FIELDS))...,
    )
    return Clapeyron.SingleFluid(
        copy(template.components),
        new,
        deepcopy(template.ancillaries),
        deepcopy(template.ideal),
        deepcopy(template.residual),
        copy(template.references),
    ),
    cv
end

const FAMILIES = (:polynomial, :exponential, :gaussian, :nonanalytic)

# Boolean mask of the coefficients that are estimated: everything except `fixed`, which lists indices or
# families.
function free_mask(terms::ThermophysicalDB.HelmholtzTerms, fixed)
    N = length(terms)
    free = trues(N)
    fixed === nothing && return free
    npoly, nexp, ngauss, nna = terms.counts
    bounds = cumsum((0, npoly, nexp, ngauss, nna))
    for f in (fixed isa Union{Symbol,Integer} ? (fixed,) : fixed)
        if f isa Symbol
            i = findfirst(==(f), FAMILIES)
            i === nothing &&
                throw(ArgumentError("unknown family `$f`; use $(join(FAMILIES, ", "))"))
            free[(bounds[i]+1):bounds[i+1]] .= false
        elseif f isa Integer
            1 <= f <= N || throw(BoundsError(free, f))
            free[f] = false
        else
            throw(
                ArgumentError(
                    "`fixed` lists indices of coefficients or families, not $(repr(f))",
                ),
            )
        end
    end
    return free
end

# Constraints of the shape of the equation outside the data: the critical point (equalities, when the
# critical point is adopted) and, optionally, stability grids (inequalities).
function shape_constraints(
    terms::ThermophysicalDB.HelmholtzTerms,
    fluid_template::Clapeyron.SingleFluid,
    cv,
    rows,
    critical_point::Bool,
    stability::Bool,
    heat_capacity::Bool,
    margin::Real,
    grid::Integer,
    extrapolate::Real,
)
    pr = fluid_template.properties
    R = pr.Rgas
    eq = ThermophysicalDB.LinearConstraints(length(terms))
    ineq = ThermophysicalDB.LinearConstraints(length(terms))
    δc = pr.rhoc / pr.rhor
    τc = pr.Tr / pr.Tc
    if critical_point
        pressure = cv.p === nothing ? nothing : pr.Pc / (pr.rhoc * R * pr.Tc)
        eq = ThermophysicalDB.critical_point_constraints(terms, δc, τc; pressure)
    end
    if stability || heat_capacity
        Tmax = isempty(rows.T) ? 2 * pr.Tc : maximum(rows.T)
        Tmin = isempty(rows.T) ? 0.5 * pr.Tc : minimum(rows.T)
        dens = filter(isfinite, rows.rho)
        δmax = isempty(dens) ? 2.0 : maximum(dens) / pr.rhor
        δs = collect(range(0.02, extrapolate * max(δmax, δc); length = grid))
        if stability
            Ts = collect(range(pr.Tc, extrapolate * max(Tmax, pr.Tc); length = grid))
            δg = repeat(δs, inner = length(Ts))
            τg = repeat(pr.Tr ./ Ts, outer = length(δs))
            ineq = vcat(ineq, ThermophysicalDB.stability_constraints(terms, δg, τg; margin))
        end
        if heat_capacity
            ideal = Clapeyron.idealmodel(fluid_template)
            a0tt = function (τ)
                T = pr.Tr / τ
                V = 1 / (pr.rhor * 1.0)
                return -Clapeyron.VT_isochoric_heat_capacity(ideal, V, T) / (R * τ^2)
            end
            Ts = collect(
                range(min(Tmin, pr.Tc), extrapolate * max(Tmax, pr.Tc); length = grid),
            )
            δg = repeat(δs, inner = length(Ts))
            τg = repeat(pr.Tr ./ Ts, outer = length(δs))
            ineq = vcat(
                ineq,
                ThermophysicalDB.heat_capacity_constraints(terms, δg, τg, a0tt; margin),
            )
        end
    end
    return eq, ineq
end

# The condition `c_v / R >= margin` on a grid of states when the ideal part is fitted too: the rows have the
# columns of the residual terms and those of the ideal part (`psi`), and the part of the ideal heat capacity
# that is not fitted (what the template has beyond `c0` and the Planck-Einstein terms) is in the right-hand side.
function ideal_heat_capacity_constraints(
    terms,
    template,
    t,
    m,
    rows,
    margin,
    grid,
    extrapolate,
)
    pr = template.properties
    R = pr.Rgas
    N = length(terms)
    M = length(m)
    ideal = Clapeyron.idealmodel(template)
    Tmax = isempty(rows.T) ? 2 * pr.Tc : maximum(rows.T)
    Tmin = isempty(rows.T) ? 0.5 * pr.Tc : minimum(rows.T)
    dens = filter(isfinite, rows.rho)
    δmax = isempty(dens) ? 2.0 : maximum(dens) / pr.rhor
    δs = collect(range(0.02, extrapolate * max(δmax, pr.rhoc / pr.rhor); length = grid))
    Ts = collect(range(min(Tmin, pr.Tc), extrapolate * max(Tmax, pr.Tc); length = grid))
    psi = zeros(M)
    A = zeros(length(δs) * length(Ts), N + M)
    b = zeros(size(A, 1))
    i = 0
    for δ in δs, T in Ts
        i += 1
        τ = pr.Tr / T
        ideal_basis!(psi, t, pr.Tr, T)
        for k = 1:N
            A[i, k] = -τ^2 * ThermophysicalDB.unit_derivatives(terms, k, δ, τ)[6]
        end
        A[i, (N+1):(N+M)] = psi
        fitted = sum(m .* psi)                                   # c_v0 / R of the fitted part
        rest = Clapeyron.VT_isochoric_heat_capacity(ideal, 1.0, T) / R - fitted   # not fitted
        b[i] = margin - rest
    end
    return ThermophysicalDB.drop_nonfinite(ThermophysicalDB.LinearConstraints(A, b))
end

"""
    fit_helmholtz(data::FitData, terms::HelmholtzTerms, template::SingleFluid;
                  subset = :train, ridge = 1e-10, iterations = 30, tolerance = 1e-8,
                  default_uncertainty = 1e-3) -> HelmholtzFit

Estimate the coefficients `terms.n` (the exponents and shape parameters stay as given) so that the
residual Helmholtz energy describes `data`, and return a [`HelmholtzFit`](@ref) whose `fluid` is a
`SingleFluid` of Clapeyron.jl with the reducing parameters and the ideal part of `template` (unless
`ideal = :fit`) and with ancillary equations (saturation pressure and densities) fitted to the saturation
line of the new equation. A fluid with no equation in Clapeyron starts from [`helmholtz_template`](@ref).

`data` is a [`FitData`](@ref) made for a `ClapeyronModel` of the fluid, for example
`fit_data(points(db; component = ...), ClapeyronModel(template); property = [...])`, with the
properties: density (mass, amount, molar volume, specific volume), heat capacity at constant volume and at
constant pressure (molar, specific) and speed of sound; others are left out with a warning. The weight of
each row is `1 / sigma`, with `sigma` the standard uncertainty (`U / 2` of the data, `default_uncertainty`
as a relative value when the data give none, and the median of the group when only some give it) times
the weight of the group of `data` (`weights = :uncertainty` of `fit_data` adds nothing: it is the `1 / sigma^2` that
the rows already have); a density row is weighted through the
compressibility of the current equation (`sigma_p = (dp/drho) sigma_rho`), the usual way to turn an error of
density into the error of pressure that the linear rows use.

Density rows are exactly linear in the coefficients. The other properties are given at `(p, T)`, so
their state is the density of the current equation: they are linearized at that density and iterated
(`iterations`, until the weighted sum of squares changes by less than `tolerance` relatively). When all the
starting coefficients are zero and there are density rows, the first step uses only them, to have a
density to linearize the rest at. `ridge` is the relative Tikhonov weight (see [`helmholtz_step`](@ref));
the condition number of the problem is [`conditioning`](@ref)`(fit)`.

Values that the user sets are adopted, not fitted: `critical = (T = K, p = Pa, rho = mol/m3)` (or `rho_mass`
in kg/m3, or a [`CriticalConstants`](@ref); any subset) becomes the critical constants of the fluid and its
reducing parameters, and with `critical_point = true` (the default when `critical` is given) the equation is
made to have that critical point exactly (`dp/drho = 0`, `d2p/drho2 = 0`, and `p = p_c` when `p` is given);
`properties = (Mw = ..., Rgas = ..., Ttp = ..., ...)` replaces any field of the properties of the template;
`fixed` lists coefficients (indices or the families `:polynomial`, `:exponential`, `:gaussian`,
`:nonanalytic`) that keep their starting values. The non-analytic terms are singular at the critical
point and are not part of its conditions: fix them when the critical point is imposed.

`stability = true` adds the inequality `(dp/drho)_T >= margin` on a `grid x grid` of supercritical states
up to `extrapolate` times the largest temperature and density of the data, and `heat_capacity = true` the
inequality `c_v / R >= margin` on a grid of states; both keep the equation physical where the data end.
They are solved by the interior-point method of [`solve_helmholtz_qp`](@ref) (no extra package).
The equalities are exact (`equality_method = :nullspace`: the step is searched in the null space of the
constraints, with a column-pivoted QR that drops dependent rows); `equality_method = :penalty` uses heavily
weighted rows instead, kept for comparison.

The ideal part: `ideal = :fit` fits the ideal-gas heat capacity together with the residual terms,
`c_v0 / R = c0 + sum_i n_i psi(t_i tau)` with the Planck-Einstein functions `psi` of the exponents `t_i`
(`ideal_exponents`, by default those of the template), which are linear in `c0` and `n_i`: the rows of `c_v`,
`c_p`, the speed of sound, the adiabatic compressibility and the ideal-gas heat capacities carry those columns.
The template needs the form `n log(1 - exp(t tau))` of Wagner and coworkers; its reference constants `a1`
and `a2` stay as they are. `ideal = :fixed` (the default) keeps the ideal part of the template and leaves out
the ideal-gas rows with a warning. With `heat_capacity = true` the inequality `c_v / R >= margin` includes the
ideal coefficients.

Saturation: groups of "Vapor or sublimation pressure" (conditions `(:temperature,)`) and liquid or vapor density
groups with no pressure (`NaN`: a saturated density) become rows on the saturation line of the equation itself.
At fixed `p` and `T` the derivative of `g / RT` with respect to a coefficient is `alpha^r_k`, so the vapor pressure
changes by `RT (alpha^r_k(l) - alpha^r_k(v)) / (v_v - v_l)` and the Gibbs-energy equality (Maxwell) needs no row
of its own; the vapor pressure is fitted as `ln p_s` and a saturated density follows from `p(rho, n) = p_s(n)`.
The rows start after the other rows have converged, with a weight that rises from 1e-3 to 1 by powers of ten: a free
equation has an arbitrary saturation line, and the rows are strongly nonlinear in the coefficients (the iteration
budget grows by 30 for them). Temperatures at which the current equation has no saturation state are left out for
that iteration. `saturation = false` leaves these rows out (with a warning). The fit needs data on both sides of the
saturation line (liquid and gas density), as the rest of the fit does.

Robustness: `robust = :tukey` (the default; `:cauchy`, `:huber` or `:none`) reweights the rows iteratively
(IRLS) from the deviations of the current equation, so that a few gross errors of the literature data do not
move the coefficients: the deviation of each group is standardized by its uncertainty (and by a robust scale,
never below 1, when the group is worse than declared) and a deviation beyond `robust_threshold`
(4.685 for Tukey's biweight, which gives it no weight at all; 2.385 for Cauchy; 1.345 for Huber, which
only lowers it as `k / |u|`, too mild for gross errors in a flexible equation) is down-weighted. `fit.robust_weights` holds the final
factors (the groups of `fit.groups` count the rows below 0.5 as `outliers`); pass them back as
`robust_weights = fit.robust_weights` to keep them fixed, which is what a comparison of structures needs
(fits with different weights are not comparable). `:cauchy` and `:tukey` redescend (a gross error ends
with no pull, which Huber's constant pull cannot offer) but are not convex: they start with `robust_warmup`
(4) trimmed updates, which keep the fraction `robust_trim` (0.8) of the rows of each group with the smallest
deviations (a concentration step of least trimmed squares), so that the first equation does not come from
the gross errors. With a flexible equation and few rows the errors can be absorbed, and no residual shows them.

Balance: `balance = :auto` fits, lowers the weight of the properties that the equation misses by more than their
uncertainty and fits again, in the rounds of [`fit_parameters`](@ref) (see [`BalanceOptions`](@ref)). When the groups
end more than 10 % farther from their uncertainty than in the fit without the balance, that one is returned, with a warning. `stagnation`,
`patience`, `keep_best` and `restarts` are the rules of every fit of the package ([`SelectionOptions`](@ref)).

`HelmholtzFit.groups` gives, for each property, the root-mean-square and the mean of the deviation in
units of the standard uncertainty: near 1 and 0 for a fit within the uncertainty of the data.
"""
function ThermophysicalDB.fit_helmholtz(
    data::FitData,
    terms::ThermophysicalDB.HelmholtzTerms,
    template::Clapeyron.SingleFluid;
    options::ThermophysicalDB.HelmholtzOptions = ThermophysicalDB.HelmholtzOptions(),
    robust_weights::Union{Nothing,AbstractVector{<:Real}} = nothing,
    changes...,
)
    # the options of the call: the struct, with the keywords that were given flat (`ridge = 1e-9`) on top
    opts = isempty(changes) ? options : ThermophysicalDB.update_options(options; changes...)
    fit =
        opts.balance.balance === :auto ?
        balanced_helmholtz(data, terms, template, opts, robust_weights) :
        helmholtz_fit_full(data, terms, template, opts, robust_weights)
    # the ancillary equations of the template describe the saturation line of another equation
    return ThermophysicalDB.with_fields(fit; fluid = with_own_ancillaries(fit.fluid))
end

# A fit with everything that the options ask for after the first one: the perturbed restarts, the selection of
# the structure and the refinement of the exponents.
function helmholtz_fit_full(data, terms, template, opts, robust_weights)
    fit = if opts.selection.structure === :none
        perturbed_restarts(
            helmholtz_fit_once(data, terms, template, opts, robust_weights),
            data,
            template,
            opts,
            robust_weights,
        )
    else
        select_structure(data, terms, template, opts, robust_weights)
    end
    ref = opts.refinement
    (ref.bank || ref.polish) &&
        (fit = refine_terms(fit, data, template, opts, robust_weights))
    return fit
end

# The parts of the relative scale of each group that the balance uses, in the unit of its rows: the standard
# uncertainty that the rows are divided by and the robust deviation of the equation, as `group_scales`.
function helmholtz_scales(data::FitData, fit::ThermophysicalDB.HelmholtzFit)
    opts = fit.options
    rows = helmholtz_rows(
        data,
        opts.solver.subset,
        Float64(fit.fluid.properties.Mw),
        opts.solver.default_uncertainty;
        ideal = opts.ideal.mode === :fit,
        saturation = opts.saturation.enabled,
        warn = false,
    )
    sys = helmholtz_system(rows, fit.terms, fit.fluid, false)
    n = length(data.groups)
    measurement, modelled, counts = fill(NaN, n), fill(NaN, n), zeros(Int, n)
    for ig in unique(rows.group)
        idx = [j for (j, i) in enumerate(sys.keep) if rows.group[i] == ig]
        isempty(idx) && continue
        counts[ig] = length(idx)
        u = rows.urel[sys.keep[idx]]
        # the square of a speed of sound has twice its relative deviation and uncertainty
        half = rows.kind[sys.keep[first(idx)]] === :w2 ? 0.5 : 1.0
        measurement[ig] = half * median_abs(u)
        length(idx) >= ThermophysicalDB.BALANCE_MIN_POINTS || continue
        modelled[ig] = half * 1.4826 * median_abs(sys.r[idx] ./ sys.sigma[idx] .* u)
    end
    return (; measurement, model = modelled, counts)
end

# The weight of each group: `1 / (u² + s²)` in units of the `1 / u²` that its rows already have.
function helmholtz_balance_target(scales, ratio::Real)
    floor = ThermophysicalDB.BALANCE_SIGMA_FLOOR
    return map(scales.measurement, scales.model) do u, s
        (isfinite(u) && isfinite(s)) || return 1.0
        v = max(u, floor)^2
        max(v / (v + s^2), 1 / ratio)
    end
end

# The data with the weights of the balance on top of the multipliers of the groups.
function with_group_weights(data::FitData, weights::Vector{Float64})
    groups = map(data.groups, weights) do g, w
        typeof(g)(
            (n === :scale ? g.scale * w : getfield(g, n) for n in fieldnames(typeof(g)))...,
        )
    end
    return FitData(
        (n === :groups ? groups : getfield(data, n) for n in fieldnames(FitData))...,
    )
end

# A mean deviation 10 % larger is a worse fit; less than that is the price of the balance.
const BALANCE_WORSE = log(1.1)

# How far a fit is from the uncertainty of the data over the groups, each with the same say whatever its number of
# points: the mean logarithm of the deviation in standard uncertainties, a group within its uncertainty counting as 1.
# It does not depend on the weights, so fits with other weights compare.
function group_misfit(fit::ThermophysicalDB.HelmholtzFit)
    isempty(fit.groups) && return Inf
    s = sum(log(max(g.rms, 1.0)) for g in fit.groups) / length(fit.groups)
    return isfinite(s) ? s : Inf
end

# The fit with the balance of the properties, by the rounds of every other fit. The rounds before the last are
# plain fits: what the options ask for after a fit is for the final weights.
function balanced_helmholtz(data, terms, template, opts, robust_weights)
    b = opts.balance
    plain = ThermophysicalDB.update_options(
        opts;
        balance = :none,
        structure = :none,
        perturbations = 0,
        bank = false,
        polish = false,
    )
    last_options = ThermophysicalDB.update_options(opts; balance = :none)
    ratio = ThermophysicalDB.balance_ratio_of(b.balance_ratio)
    report = ThermophysicalDB.BalanceRow[]
    function record!(round, weights, scales)
        for (g, w, u, s, n) in
            zip(data.groups, weights, scales.measurement, scales.model, scales.counts)
            n == 0 && continue
            row = (;
                round,
                g.property,
                g.phase,
                g.region,
                n,
                weight = w,
                sigma_measurement = u,
                sigma_model = s,
            )
            push!(report, row)
        end
    end
    first_fit = helmholtz_fit_once(data, terms, template, plain, robust_weights)
    fit = ThermophysicalDB.run_balance(
        first_fit,
        length(data.groups);
        rounds = b.balance_rounds,
        damping = b.balance_damping,
        target = f -> begin
            scales = helmholtz_scales(data, f)
            (helmholtz_balance_target(scales, ratio), scales)
        end,
    ) do previous, weights, scales, round
        if round == 1
            none = fill(NaN, length(weights))
            start = (; measurement = none, model = none, scales.counts)
            record!(0, ones(length(weights)), start)
        end
        record!(round, weights, scales)
        balanced = with_group_weights(data, weights)
        round == b.balance_rounds ?
        helmholtz_fit_full(
            balanced,
            previous.terms,
            template,
            last_options,
            robust_weights,
        ) :
        helmholtz_fit_once(balanced, previous.terms, template, plain, robust_weights)
    end
    # The weights of the rounds can lead the fit to another minimum, where the robust weights leave out a whole
    # property (the vapor pressure of 2,3,3,3-tetrafluoroprop-1-ene): the fit without them is then the better one.
    before, after = group_misfit(first_fit), group_misfit(fit)
    if after > before + BALANCE_WORSE
        @warn "fit_helmholtz: the balance of the properties took the mean deviation of the groups from $(round(exp(before); sigdigits = 3)) to $(round(exp(after); sigdigits = 3)) standard uncertainties; kept the fit without it"
        sel, ref = opts.selection, opts.refinement
        extras =
            sel.structure !== :none ||
            opts.globalization.perturbations > 0 ||
            ref.bank ||
            ref.polish
        fit =
            extras ?
            helmholtz_fit_full(data, terms, template, last_options, robust_weights) :
            first_fit
    end
    return ThermophysicalDB.with_fields(fit; options = opts, balance = report)
end

# Score to compare two fits of the same data: converged first, then the validation cost (the training one without
# validation points).
function fit_score(f::ThermophysicalDB.HelmholtzFit)
    v = final_validation(f)
    return (!f.converged, isnan(v) ? training_chi2(f) : v)
end

# A uniform number in (0, 1) from a 64-bit state (SplitMix64): the perturbations need no random-number package.
function next_uniform(state::UInt64)
    state += 0x9e3779b97f4a7c15
    z = state
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    z = z ⊻ (z >> 31)
    return (Float64(z >> 11) + 0.5) / 2.0^53, state
end

# More fits from the coefficients of the first one perturbed by a relative amount (a coefficient that is zero stays
# zero); the best by `fit_score` is returned. A perturbed start that cannot be fitted is left out.
function perturbed_restarts(fit, data, template, opts, robust_weights)
    gl = opts.globalization
    gl.perturbations == 0 && return fit
    state = UInt64(gl.perturbation_seed) * 0x9e3779b97f4a7c15 + 1
    best = fit
    for _ = 1:gl.perturbations
        n2 = similar(fit.terms.n)
        for j in eachindex(n2)
            u1, state = next_uniform(state)
            u2, state = next_uniform(state)
            n2[j] =
                fit.terms.n[j] *
                (1 + gl.perturbation_scale * sqrt(-2log(u1)) * cos(2pi * u2))
        end
        f = try
            helmholtz_fit_once(
                data,
                ThermophysicalDB.with_coefficients(fit.terms, n2),
                template,
                opts,
                robust_weights,
            )
        catch
            continue
        end
        fit_score(f) < fit_score(best) && (best = f)
    end
    return best
end

# Final validation cost of a fit: the reduced chi-square of the validation points at the iterate that it returns.
function final_validation(fit::ThermophysicalDB.HelmholtzFit)
    v = fit.validation
    isempty(v) && return NaN
    return fit.options.selection.keep_best === :validation ? minimum(v) : v[end]
end

function training_chi2(fit::ThermophysicalDB.HelmholtzFit)
    n = sum(g.n for g in fit.groups)
    return sum(g.n * g.rms^2 for g in fit.groups) / n
end

# Backward elimination of terms: fit, remove the `drop_fraction` of the terms of least importance (coefficient times
# the norm of its weighted column), fit again from the remaining ones, and so on. The validation points decide: the
# smallest equation whose validation cost is within `structure_tolerance` of the lowest one is returned.
function select_structure(data, terms, template, opts, robust_weights)
    sel = opts.selection
    inner = ThermophysicalDB.update_options(opts; structure = :none)
    fit = helmholtz_fit_once(data, terms, template, inner, robust_weights)
    isnan(final_validation(fit)) && throw(
        ArgumentError(
            "the structure selection needs validation points: split the data (`validation` in `fit_data`)",
        ),
    )
    fits = [fit]
    fixed0 = opts.constraints.fixed
    fixed_list =
        fixed0 === nothing ? Union{Int,Symbol}[] :
        Union{Int,Symbol}[(fixed0 isa Union{Symbol,Integer} ? (fixed0,) : fixed0)...]
    frozen = .!free_mask(fit.terms, fixed0)
    dropped = falses(length(fit.terms))
    best = final_validation(fit)
    worse = 0
    while count(.!dropped .& .!frozen) > sel.min_terms
        active = findall(.!dropped .& .!frozen)
        ndrop = min(
            max(1, round(Int, sel.drop_fraction * length(active))),
            length(active) - sel.min_terms,
        )
        idx = active[sortperm(fit.importance[active])[1:ndrop]]
        dropped[idx] .= true
        n2 = copy(fit.terms.n)
        n2[idx] .= 0
        o2 = ThermophysicalDB.update_options(
            inner;
            fixed = Union{Int,Symbol}[fixed_list; findall(dropped)],
        )
        fit = helmholtz_fit_once(
            data,
            ThermophysicalDB.with_coefficients(fit.terms, n2),
            template,
            o2,
            robust_weights,
        )
        push!(fits, fit)
        v = final_validation(fit)
        if v < best
            best = v
            worse = 0
        elseif v > best * (1 + sel.structure_tolerance)
            worse += 1
            worse >= 2 && break
        end
    end
    count_terms(f) = count(!iszero, f.terms.n)
    ok = [
        i for (i, f) in enumerate(fits) if
        final_validation(f) <= best * (1 + sel.structure_tolerance)
    ]
    chosen = ok[argmin([count_terms(fits[i]) for i in ok])]
    path = [
        (
            terms = count_terms(f),
            validation = final_validation(f),
            training = training_chi2(f),
            selected = i == chosen,
        ) for (i, f) in enumerate(fits)
    ]
    return ThermophysicalDB.with_fields(fits[chosen]; options = opts, selection = path)
end

# Reduced chi-square of the rows of `sys` that are not on the saturation line, in units of their standard
# uncertainty (the deviations of `HelmholtzFit.groups`, without the robust and group weights of the solver).
function rest_chi2(sys, rows::HelmholtzRows)
    s, n = 0.0, 0
    @inbounds for (j, i) in enumerate(sys.keep)
        rows.kind[i] in SATURATION_KINDS && continue
        s += abs2(sys.r[j] / sys.sigma[j])
        n += 1
    end
    return n == 0 ? NaN : s / n
end

# Whether the saturation rows made the rest of the fit much worse: the reduced chi-square of the other rows
# grew by more than `threshold` times, against at least 1 (the uncertainty of the data), so that a fit of
# exact pseudo-data, whose chi-square is far below 1 before the saturation rows, is not taken for a poor one.
saturation_degraded(before::Real, after::Real, threshold::Real) =
    isfinite(before) && (!isfinite(after) || after > threshold * max(before, 1.0))

# One fit, with the safety net of `SaturationOptions(retry = true)`: when the saturation rows degraded the rest
# of the fit, the continuation landed on a poor solution of the saturation line (it jumps between solutions for
# small changes of the coefficients, so that a change of rounding can be enough); the fit is made again with a
# gentler continuation and the one of lower training cost is kept.
function helmholtz_fit_once(data, terms, template, opts, robust_weights)
    fit, before, after = helmholtz_fit_core(data, terms, template, opts, robust_weights)
    s = opts.saturation
    (s.retry && saturation_degraded(before, after, s.retry_threshold)) || return fit
    gentle = ThermophysicalDB.SaturationOptions(;
        enabled = s.enabled,
        initial_weight = s.initial_weight / 10,
        weight_ratio = sqrt(s.weight_ratio),
        extra_iterations = 2 * s.extra_iterations,
        retry = false,
        retry_threshold = s.retry_threshold,
    )
    second = try
        first(
            helmholtz_fit_core(
                data,
                terms,
                template,
                ThermophysicalDB.update_options(opts; saturation = gentle),
                robust_weights,
            ),
        )
    catch err
        @warn "fit_helmholtz: the saturation rows raised the reduced chi-square of the other rows from $(round(before; sigdigits = 3)) to $(round(after; sigdigits = 3)), and the refit with a gentler continuation failed" exception =
            err
        return fit
    end
    kept = training_chi2(second) < training_chi2(fit) ? second : fit
    @warn "fit_helmholtz: the saturation rows raised the reduced chi-square of the other rows from $(round(before; sigdigits = 3)) to $(round(after; sigdigits = 3)); refitted with a gentler continuation (initial_weight = $(gentle.initial_weight), weight_ratio = $(round(gentle.weight_ratio; sigdigits = 3))), training chi-square $(round(training_chi2(fit); sigdigits = 3)) -> $(round(training_chi2(second); sigdigits = 3)); kept the $(kept === second ? "refit" : "first fit")"
    return kept
end

# The iterations of one fit. Returns the fit and the reduced chi-square of the rows that are not saturation rows
# just before the saturation rows came in and at the end (`NaN` before when they never came in).
function helmholtz_fit_core(data, terms, template, opts, robust_weights)
    (; subset, ridge, iterations, tolerance, default_uncertainty) = opts.solver
    robust = opts.robust.loss
    robust_threshold = ThermophysicalDB.robust_threshold(opts.robust)
    robust_warmup, robust_trim = opts.robust.warmup, opts.robust.trim
    saturation = opts.saturation.enabled
    ideal, ideal_exponents = opts.ideal.mode, opts.ideal.exponents
    (;
        critical,
        properties,
        fixed,
        stability,
        heat_capacity,
        margin,
        grid,
        extrapolate,
        equality_method,
    ) = opts.constraints
    critical_point =
        opts.constraints.critical_point === nothing ? critical !== nothing :
        opts.constraints.critical_point
    template, cv = adopt_values(template, critical, properties)
    pr = template.properties
    fit_ideal = ideal === :fit
    ideal_t, m = fit_ideal ? ideal_start(template, ideal_exponents) : (nothing, Float64[])
    Mi = length(m)
    base_template = template
    # where the ridge holds the coefficients that the data do not determine
    center =
        opts.solver.ridge_to === :start ? vcat(convert(Vector{Float64}, terms.n), m) :
        nothing
    rows = helmholtz_rows(
        data,
        subset,
        pr.Mw,
        Float64(default_uncertainty);
        ideal = fit_ideal,
        saturation,
    )
    isempty(rows.kind) &&
        throw(ArgumentError("there are no rows to fit in `data` (subset $(repr(subset)))"))
    current = ThermophysicalDB.with_coefficients(terms, convert(Vector{Float64}, terms.n))
    # the rows of the saturation line are in the fit from the first iteration when the start describes it
    from_start = opts.saturation.from_start
    saturation_on = from_start || !any(in(SATURATION_KINDS), rows.kind)     # the saturation rows come in after the others converge
    n_saturation = count(in(SATURATION_KINDS), rows.kind)
    saturation_scale =
        n_saturation > 0 && !from_start ? opts.saturation.initial_weight : 1.0        # weight of the saturation rows, raised to 1 by continuation (see below)
    only_pressure = all(iszero, current.n) && any(==(:pressure), rows.kind)
    free = free_mask(current, fixed)
    equalities, inequalities = shape_constraints(
        current,
        template,
        cv,
        rows,
        critical_point,
        stability,
        heat_capacity && !fit_ideal,
        margin,
        grid,
        extrapolate,
    )
    equalities = pad_constraints(equalities, Mi)
    inequalities = pad_constraints(inequalities, Mi)
    if fit_ideal && heat_capacity
        inequalities = vcat(
            inequalities,
            ideal_heat_capacity_constraints(
                current,
                template,
                ideal_t,
                m,
                rows,
                margin,
                grid,
                extrapolate,
            ),
        )
    end
    free_all = vcat(free, trues(Mi))
    inequalities = isempty(inequalities) ? nothing : inequalities
    equalities = isempty(equalities) ? nothing : equalities
    omega = ones(length(rows.kind))
    frozen = robust_weights !== nothing
    if frozen
        length(robust_weights) == length(omega) || throw(
            DimensionMismatch(
                "`robust_weights` needs $(length(omega)) entries (one per row), it has $(length(robust_weights))",
            ),
        )
        omega .= robust_weights
    end
    updating = robust !== :none && !frozen
    omega_previous = copy(omega)
    updates = 0
    converged = false
    step = ThermophysicalDB.HelmholtzStep(Float64[], Float64[], 0, 0.0, 0.0, 0.0)
    done = 0
    sse_previous = Inf
    tol = updating ? max(tolerance, 1.0e-5) : tolerance   # the weights change with the equation: converge slower
    sel = opts.selection
    # validation points: watched at each iteration (never part of the fit)
    val_rows =
        sel.monitor && subset !== :validation ?
        helmholtz_rows(
            data,
            :validation,
            pr.Mw,
            Float64(default_uncertainty);
            ideal = fit_ideal,
            saturation,
            warn = false,
        ) : nothing
    val_rows !== nothing && isempty(val_rows.kind) && (val_rows = nothing)
    val_history = Float64[]
    # the rules that every fit shares; the budget of iterations is the one of the loop
    monitor = FitMonitor(
        StopRules(;
            keep_best = sel.keep_best,
            patience = sel.patience,
            stagnation = sel.stagnation,
            restarts = sel.restarts,
            stalls = true,
        ),
    )
    ridge0 = ridge
    gl = opts.globalization
    rejections = 0
    stable_count = 0
    restored = false          # whether the start was checked against the constraints
    stop = :budget
    chi2_before_saturation = NaN          # reduced chi-square of the other rows when the saturation rows come in
    # the saturation rows come in after the others have converged and take their own iterations
    budget = saturation_on ? iterations : iterations + opts.saturation.extra_iterations
    gl.adaptive_ridge && (budget += gl.max_rejections)
    for it = 1:budget
        fluid = ThermophysicalDB.helmholtz_fluid(
            current,
            fit_ideal ? with_ideal(base_template, ideal_t, m) : base_template,
        )
        sys = helmholtz_system(
            rows,
            current,
            fluid,
            only_pressure,
            ideal_t,
            saturation_on,
            saturation_scale,
        )
        isempty(sys.r) && throw(ArgumentError("no row of `data` could be evaluated"))
        # robust weights from the deviations of the current equation (not at the first step from zero
        # coefficients: every deviation is then the whole measured value)
        if updating && !only_pressure
            omega_previous .= omega
            redescending = robust === :cauchy || robust === :tukey
            warm = redescending && updates < robust_warmup
            lev =
                gl.studentize ?
                row_leverage(sys.J, sys.w .* sqrt.(view(omega, sys.keep)), free_all) :
                nothing
            update_robust!(
                omega,
                rows,
                sys,
                warm ? :trim : robust,
                warm ? robust_trim : robust_threshold,
                lev,
            )
            updates += 1
        end
        w = sys.w .* sqrt.(view(omega, sys.keep))
        J, r, wd = sys.J, sys.r, w
        # A start that violates the constraints (a warm start from an equation fitted without them) is first moved to the
        # feasible set with the least change of what the equation gives at the points (the Gauss-Newton step for zero
        # residuals). The constraints are linear in the coefficients, so every later step keeps them satisfied and the line
        # search can compare iterates by the cost of the data alone; without this the step that restores feasibility
        # raises that cost and is rejected at every iteration.
        if !restored &&
           !only_pressure &&
           (equalities !== nothing || inequalities !== nothing)
            restored = true
            nvec = vcat(current.n, m)
            if ThermophysicalDB.constraint_violation(nvec, equalities, inequalities) >
               1.0e-9
                fstep = ThermophysicalDB.helmholtz_step(
                    J,
                    zero(r),
                    wd,
                    nvec;
                    ridge = ridge0,
                    center,
                    free = free_all,
                    equalities,
                    inequalities,
                    equality_method,
                )
                current = ThermophysicalDB.with_coefficients(
                    current,
                    current.n .+ fstep.delta_n[1:length(current)],
                )
                m .+= fstep.delta_n[(length(current)+1):end]
                sse_previous = Inf
                continue
            end
        end
        step = ThermophysicalDB.helmholtz_step(
            J,
            r,
            wd,
            vcat(current.n, m);
            ridge,
            center,
            free = free_all,
            equalities,
            inequalities,
            equality_method,
        )
        N = length(current)
        relstep = norm(wd .* (J * step.delta_n)) / max(norm(wd .* r), eps())
        # The saturation rows are strongly nonlinear in the coefficients: the Gauss-Newton step is shortened (halved)
        # until the true cost, at the new coefficients, is lower than at the present ones.
        alpha = 1.0
        stalled = false
        rejected = false
        if !only_pressure && gl.line_search !== :none
            n_active = saturation_on ? n_saturation : 0
            n_other =
                length(sys.keep) - count(in(SATURATION_KINDS), view(rows.kind, sys.keep))
            cost0 = phase_cost(sys, w, rows, n_active, n_other)
            best_alpha, best_cost = 0.0, cost0
            trial_alpha = 1.0
            worse_after = 0
            for _ = 1:9
                trial = ThermophysicalDB.with_coefficients(
                    current,
                    current.n .+ trial_alpha .* step.delta_n[1:N],
                )
                m_trial = m .+ trial_alpha .* step.delta_n[(N+1):end]
                f_trial = ThermophysicalDB.helmholtz_fluid(
                    trial,
                    fit_ideal ? with_ideal(base_template, ideal_t, m_trial) : base_template,
                )
                sys_trial = helmholtz_system(
                    rows,
                    trial,
                    f_trial,
                    false,
                    ideal_t,
                    saturation_on,
                    saturation_scale,
                )
                w_trial = sys_trial.w .* sqrt.(view(omega, sys_trial.keep))
                c = phase_cost(sys_trial, w_trial, rows, n_active, n_other)
                if c < best_cost
                    best_alpha, best_cost = trial_alpha, c
                    worse_after = 0
                    gl.line_search === :first && break
                elseif best_alpha > 0
                    worse_after += 1
                    worse_after >= 2 && break          # past the minimum along the step (the first two worse ones)
                end
                trial_alpha /= 2
            end
            # at a minimum no step lowers the cost by more than rounding: a negligible step is simply taken
            best_alpha == 0 && relstep <= 1.0e-3 && (best_alpha = 1.0)
            alpha = best_alpha
            if alpha > 0
                rejections = 0
                ridge = max(ridge0, ridge * gl.ridge_down)
            elseif gl.adaptive_ridge &&
                   ridge < gl.ridge_max &&
                   rejections < gl.max_rejections
                # Levenberg-Marquardt: no step lowers the cost, damp more and take the step again
                rejections += 1
                ridge = min(ridge * gl.ridge_up, gl.ridge_max)
                rejected = true
            elseif use_restart!(monitor)
                # restart from where the fit is with a stronger ridge: it forgets the direction that stalled
                ridge *= sel.restart_ridge
                rejected = true
            else
                # no step lowers the cost: the iterate is a minimum of it to the precision that the saturation line
                # of the equation allows (it jumps between solutions for small changes of the coefficients)
                stalled = true
                converged =
                    saturation_scale >= 1 &&
                    (cost0 <= 2.0 * length(sys.r) || relstep <= 1.0e-4)    # reduced chi-square at most 2
                (converged || saturation_scale < 1) ||
                    @warn "fit_helmholtz: no step lowers the cost before the fit reached the uncertainty of the data (reduced chi-square $(round(cost0 / length(sys.r); sigdigits = 3)))"
            end
        end
        if stalled && !saturation_on && n_saturation > 0
            # the rest cannot be lowered any more: the saturation rows come in
            chi2_before_saturation = rest_chi2(sys, rows)
            saturation_on = true
            sse_previous = Inf
            forget!(monitor)
            ridge = ridge0
            rejections = 0
            continue
        end
        if stalled && saturation_scale >= 1
            done = it
            stop = converged ? :converged : :stalled
            break
        end
        current = ThermophysicalDB.with_coefficients(
            current,
            current.n .+ alpha .* step.delta_n[1:N],
        )
        m .+= alpha .* step.delta_n[(N+1):end]
        done = it
        if rejected
            sse_previous = Inf
            continue
        end
        if only_pressure
            only_pressure = false          # the density rows gave a first equation: use every row from now on
            sse_previous = Inf
            continue
        end
        if val_rows !== nothing && saturation_on && saturation_scale >= 1
            fv = ThermophysicalDB.helmholtz_fluid(
                current,
                fit_ideal ? with_ideal(base_template, ideal_t, m) : base_template,
            )
            sv = helmholtz_system(val_rows, current, fv, false, ideal_t)
            if !isempty(sv.r)
                cv_now = sum(abs2, sv.r ./ sv.sigma) / length(sv.r)
                push!(val_history, cv_now)
                watch_validation!(() -> (copy(current.n), copy(m)), monitor, cv_now)
                if out_of_patience(monitor)
                    stop = :patience
                    break
                end
            end
        end
        stable =
            !updating || (
                updates > robust_warmup &&
                sum(abs, omega .- omega_previous) <= 1.0e-3 * length(omega)
            )
        stable_count = updating && stable ? stable_count + 1 : 0
        if updating && gl.freeze_after > 0 && stable_count >= gl.freeze_after
            updating = false          # the weights stop moving: refine the coefficients with them
            tol = tolerance
        end
        hit =
            alpha == 1 && (
                stable &&
                isfinite(sse_previous) &&
                abs(sse_previous - step.sse_after) <= tol * max(step.sse_before, eps()) ||
                stable && step.sse_before <= tol * length(sys.r) ||
                stable && relstep <= gl.step_tolerance
            )
        if saturation_on && saturation_scale < 1
            # continuation: the saturation line of an equation fitted without it can be far from the data, and the rows
            # are strongly nonlinear in the coefficients; they enter with a rising weight so that the steps stay small
            saturation_scale = min(1.0, opts.saturation.weight_ratio * saturation_scale)
            sse_previous = Inf
            forget!(monitor)
            continue
        end
        if hit
            if !saturation_on && any(in(SATURATION_KINDS), rows.kind)
                # the rest has converged: the saturation rows start from an equation that already has a saturation line
                chi2_before_saturation = rest_chi2(sys, rows)
                saturation_on = true
                sse_previous = Inf
                forget!(monitor)
                continue
            end
            converged = true
            stop = :converged
            break
        end
        watch_loss!(monitor, step.sse_after)
        if stagnated(monitor)
            if !saturation_on && n_saturation > 0
                chi2_before_saturation = rest_chi2(sys, rows)
                saturation_on = true
                sse_previous = Inf
                forget!(monitor)
                continue
            elseif use_restart!(monitor)
                ridge *= sel.restart_ridge
                sse_previous = Inf
                continue
            end
            stop = :stagnation
            break
        end
        sse_previous = step.sse_after
    end
    if sel.keep_best === :validation && monitor.best !== nothing
        n_best, m = monitor.best
        current = ThermophysicalDB.with_coefficients(current, n_best)
    end
    fluid = ThermophysicalDB.helmholtz_fluid(
        current,
        fit_ideal ? with_ideal(base_template, ideal_t, m) : base_template,
    )
    sys = helmholtz_system(rows, current, fluid, false, ideal_t)
    wfinal = sys.w .* sqrt.(view(omega, sys.keep))
    importance = [
        abs(current.n[k]) * sqrt(sum(abs2, wfinal .* view(sys.J, :, k))) for
        k = 1:length(current)
    ]
    cov = ThermophysicalDB.helmholtz_covariance(
        sys.J,
        sys.r,
        wfinal;
        free = free_all,
        equalities,
    )
    optimality = ThermophysicalDB.helmholtz_optimality(
        sys.J,
        sys.r,
        wfinal;
        free = free_all,
        equalities,
    )
    # deviation of each group in units of the standard uncertainty
    summary = NamedTuple{
        (:property, :phase, :region, :n, :rms, :bias, :outliers),
        Tuple{String,String,Symbol,Int,Float64,Float64,Int},
    }[]
    for ig in unique(rows.group[sys.keep])
        idx = [j for (j, i) in enumerate(sys.keep) if rows.group[i] == ig]
        z = sys.r[idx] ./ sys.sigma[idx]
        g = data.groups[ig]
        push!(
            summary,
            (
                property = g.property,
                phase = g.phase,
                region = g.region,
                n = length(idx),
                rms = sqrt(sum(abs2, z) / length(z)),
                bias = sum(z) / length(z),
                outliers = count(<(0.5), view(omega, sys.keep[idx])),
            ),
        )
    end
    fit = ThermophysicalDB.HelmholtzFit(
        current,
        fluid,
        done,
        converged,
        step.singular_values,
        step.rank,
        length(sys.r),
        summary,
        omega,
        opts,
        importance,
        val_history,
        NamedTuple{
            (:terms, :validation, :training, :selected),
            Tuple{Int,Float64,Float64,Bool},
        }[],
        stop,
        cov.covariance,
        cov.s2,
        (T = :fitted, p = :fitted, rho = :fitted),
        optimality,
        ThermophysicalDB.BalanceRow[],
    )
    return fit, chi2_before_saturation, rest_chi2(sys, rows)
end

# The fitted equation as a model of the package, so that the statistics evaluate it at the points of the data.
ThermophysicalDB.helmholtz_model(fit::ThermophysicalDB.HelmholtzFit) =
    ThermophysicalDB.ClapeyronModel(fit.fluid; molar_mass = :clapeyron)

# Gradient of the property of a group with respect to the coefficients, at (T, p): of its logarithm for a positive
# property (the speed of sound through its square), of the property itself for a virial coefficient. The row of a
# density is the pressure at the density of the equation, whose implicit derivative at fixed (p, T) is
# -(dp/dn) / (dp/drho).
function ThermophysicalDB.helmholtz_gradients(
    fit::ThermophysicalDB.HelmholtzFit,
    g::FitGroup,
    T::AbstractVector{<:Real},
    p::AbstractVector{<:Real},
)
    spec = helmholtz_row_spec(g.property)
    spec === nothing && return nothing
    k, how = spec
    k === :satp && return nothing
    ph = clapeyron_phase(g.phase)
    ph === nothing && return nothing
    (k === :cv || k === :cp) && occursin("ideal gas", lowercase(g.phase)) && return nothing
    fluid = fit.fluid
    n = length(T)
    rho = fill(NaN, n)
    y = ones(n)
    if k === :pressure
        for i = 1:n
            rho[i] = try
                Float64(Clapeyron.molar_density(fluid, p[i], T[i]; phase = ph))
            catch
                NaN
            end
            y[i] = p[i]
        end
    end
    rows = HelmholtzRows(
        fill(k, n),
        fill(1, n),
        fill(ph, n),
        collect(Float64, p),
        collect(Float64, T),
        rho,
        y,
        ones(n),
        ones(n),
    )
    sys = helmholtz_system(rows, fit.terms, fluid, false, nothing)
    N = length(fit.terms)
    G = fill(NaN, n, N)
    for (j, i) in enumerate(sys.keep)
        row = view(sys.J, j, 1:N)
        f = y[i] - sys.r[j]
        if k === :pressure
            G[i, :] .= .-row ./ sys.sigma[j]
        elseif k === :B
            G[i, :] .= row
        elseif k === :w2
            G[i, :] .= row ./ (2f)
        else
            G[i, :] .= row ./ f
        end
    end
    return G, k !== :B
end

# ---- the entry point: a view of the database and a fluid -----------------------------------------------

const CRITICAL_PROPERTIES =
    ("Critical temperature", "Critical pressure", "Critical density")

# Critical constants of a fit from the user and the data: what the user gives is fixed; what is missing is taken from the
# points of the view when they agree (Birge ratio at most `birge_limit`, or a single point), and otherwise left free.
function resolve_critical(source, critical, birge_limit::Real, filters)
    given = Dict{Symbol,Float64}()
    if critical isa ThermophysicalDB.CriticalConstants
        critical.temperature === nothing || (given[:T] = critical.temperature.value)
        critical.pressure === nothing || (given[:p] = critical.pressure.value)
        critical.density === nothing || (given[:rho_mass] = critical.density.value)
    elseif critical !== nothing
        for k in (:T, :p, :rho, :rho_mass)
            haskey(critical, k) &&
                critical[k] !== nothing &&
                (given[k] = Float64(critical[k]))
        end
    end
    data = try
        ThermophysicalDB.critical_constants(source; filters...)
    catch
        ThermophysicalDB.CriticalConstants(nothing, nothing, nothing)
    end
    fixed = Dict{Symbol,Float64}()
    origin = Dict{Symbol,Symbol}()
    for (k, keys_, d) in (
        (:T, (:T,), data.temperature),
        (:p, (:p,), data.pressure),
        (:rho, (:rho, :rho_mass), data.density),
    )
        key = findfirst(in(keys(given)), keys_)
        if key !== nothing
            fixed[keys_[key]] = given[keys_[key]]
            origin[k] = :given
        elseif d !== nothing && (isnan(d.birge) || d.birge <= birge_limit)
            fixed[k === :rho ? :rho_mass : k] = d.value
            origin[k] = :data
        else
            origin[k] = :fitted
        end
    end
    return (; (k => v for (k, v) in fixed)...),
    (T = origin[:T], p = origin[:p], rho = origin[:rho])
end

"""
    fit_helmholtz(source, fluid::Clapeyron.SingleFluid; options = HelmholtzOptions(), data = DataOptions(),
                  terms = nothing, critical = nothing, birge_limit = 3.0, report = true, name = "",
                  filters = (;), option_changes...)

Fits an empirical Helmholtz equation of `fluid` to the points of a view of the database (`source`, selected by the
`filters` (a `NamedTuple` as in [`fit_data`](@ref): `(; component = ..., exact = true)`; `property = [...]` there chooses
the properties); flat options such as `ridge = 1e-8` are as in the other method) and returns `(; fit, data, report)`: the
[`HelmholtzFit`](@ref), the [`FitData`](@ref) that it used and its [`HelmholtzReport`](@ref) (`nothing` with
`report = false`). Every property of the view is fitted in one coupled problem; one that the equation does not
give is an error (filter the view, or give `property = ...` in the `filters` to choose among them).

The critical temperature, pressure and density follow one rule: **what the user gives (`critical = (T =, p =, rho_mass =)`
or a [`CriticalConstants`](@ref)) is fixed and not fitted; what is missing is taken from the critical points of the view when the
references agree (Birge ratio at most `birge_limit`) and is then also fixed; otherwise it is left free** and the data fit it.
The critical point is imposed on the equation only when the three are fixed. `fit.critical_origin` says which was which.
`terms` is the structure to start from (a [`HelmholtzTerms`](@ref), for a new component): by default the terms of `fluid`
with zero coefficients.
"""
function ThermophysicalDB.fit_helmholtz(
    source,
    fluid::Clapeyron.SingleFluid;
    options::ThermophysicalDB.HelmholtzOptions = ThermophysicalDB.HelmholtzOptions(),
    data::ThermophysicalDB.DataOptions = ThermophysicalDB.DataOptions(),
    terms::Union{Nothing,ThermophysicalDB.HelmholtzTerms} = nothing,
    critical = nothing,
    birge_limit::Real = 3.0,
    report::Bool = true,
    name::AbstractString = "",
    filters::NamedTuple = (;),
    changes...,
)
    isempty(changes) || (options = ThermophysicalDB.update_options(options; changes...))
    model = ThermophysicalDB.ClapeyronModel(fluid; molar_mass = :clapeyron)
    explicit = get(filters, :property, nothing)
    selection = (; (k => v for (k, v) in pairs(filters) if k !== :property)...)
    names = if explicit === nothing
        present =
            ThermophysicalDB.properties(ThermophysicalDB.plotdata(source; selection...))
        unsupported = [
            n for n in present if
            !(n in CRITICAL_PROPERTIES) && helmholtz_row_spec(n) === nothing
        ]
        isempty(unsupported) || throw(
            ArgumentError(
                "`fit_helmholtz` does not fit $(join(repr.(unsupported), ", ")); filter the view or choose the properties with `property = [...]`",
            ),
        )
        [n for n in present if !(n in CRITICAL_PROPERTIES)]
    else
        chosen =
            explicit isa AbstractString ? [String(explicit)] : collect(String, explicit)
        bad = [n for n in chosen if helmholtz_row_spec(n) === nothing]
        isempty(bad) || throw(
            ArgumentError("`fit_helmholtz` does not fit $(join(repr.(bad), ", "))"),
        )
        chosen
    end
    isempty(names) && throw(ArgumentError("the view has no property to fit"))
    fixed_critical, origin = resolve_critical(
        source,
        critical === nothing ? options.constraints.critical : critical,
        birge_limit,
        selection,
    )
    all_three = all(!=(:fitted), values(origin))
    opts = ThermophysicalDB.update_options(
        options;
        critical = isempty(fixed_critical) ? nothing : fixed_critical,
        critical_point = all_three,
    )
    fitdata = ThermophysicalDB.fit_data(source, model, data; property = names, selection...)
    start =
        terms === nothing ?
        ThermophysicalDB.with_coefficients(
            ThermophysicalDB.HelmholtzTerms(fluid),
            zeros(length(ThermophysicalDB.HelmholtzTerms(fluid))),
        ) : terms
    fit = ThermophysicalDB.fit_helmholtz(fitdata, start, fluid; options = opts)
    fit = ThermophysicalDB.with_fields(fit; critical_origin = origin)
    rep = report ? ThermophysicalDB.fit_report(fit, fitdata; name) : nothing
    return (; fit, data = fitdata, report = rep)
end
