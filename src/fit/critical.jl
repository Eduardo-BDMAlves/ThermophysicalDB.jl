# The critical point of a substance from the points that the literature measured: the mean of
# each constant weighted by the inverse of the variance of its points.

"""
    CriticalValue

One critical constant in SI: the weighted `value`, its standard `uncertainty` (k = 1), the number
of points `n` (and `n_weighted` with a stated uncertainty) and the Birge ratio `birge`, the
spread of the points over what their uncertainties say (1 when they agree, `NaN` with one point).
"""
struct CriticalValue
    value::Float64
    uncertainty::Float64
    n::Int
    n_weighted::Int
    birge::Float64
end

"""
    CriticalConstants

The critical temperature, pressure and density of a substance ([`CriticalValue`](@ref) each, in
K, Pa and kg/m3; `nothing` when the data have no point of one), made by
[`critical_constants`](@ref).
"""
struct CriticalConstants
    temperature::Union{CriticalValue,Nothing}
    pressure::Union{CriticalValue,Nothing}
    density::Union{CriticalValue,Nothing}
end

# The critical temperature (K) that is a parameter of a model of a pure fluid, `NaN` for a model without one.
model_critical_temperature(model) = NaN

critical_pair(c::CriticalConstants) =
    c.temperature === nothing || c.pressure === nothing ? nothing :
    (; T = Float64(c.temperature.value), p = Float64(c.pressure.value))

function Base.show(io::IO, ::MIME"text/plain", c::CriticalConstants)
    println(io, "CriticalConstants")
    for (label, v, unit) in
        (("Tc", c.temperature, "K"), ("pc", c.pressure, "Pa"), ("rhoc", c.density, "kg/m3"))
        v === nothing && continue
        print(io, "  ", label, " = ", round(v.value; sigdigits = 7), " ± ")
        print(io, round(v.uncertainty; sigdigits = 2), " ", unit, "  (", v.n, " points")
        println(
            io,
            isnan(v.birge) ? "" : string(", Birge ratio ", round(v.birge; digits = 2)),
            ")",
        )
    end
end

"""
    weighted_mean(values, uncertainties; missing_uncertainty = :median) -> CriticalValue

The mean of `values` weighted by `1 / u²`, with `u` the standard uncertainty (a `NaN` or a
non-positive one is a point without uncertainty). A point without uncertainty takes the median
relative uncertainty of the others (`:median`), is left out (`:drop`) or takes a relative
uncertainty that is given; when no point has an uncertainty, the mean is the plain one.

The uncertainty of the mean is the internal one, `1 / √Σw`, times the Birge ratio `√(χ² / (n-1))`
when it is above 1: the points that disagree by more than their uncertainties say widen it, as
the critical points of the literature often do.
"""
function weighted_mean(
    values::AbstractVector{<:Real},
    uncertainties::AbstractVector{<:Real};
    missing_uncertainty = :median,
)
    length(values) == length(uncertainties) ||
        throw(DimensionMismatch("one uncertainty for each value"))
    isempty(values) && throw(ArgumentError("there are no values"))
    stated = [isfinite(u) && u > 0 for u in uncertainties]
    n_weighted = count(stated)
    x = Float64.(values)
    u = Float64.(uncertainties)
    if n_weighted == 0
        m = sum(x) / length(x)
        s = length(x) > 1 ? sqrt(sum(abs2, x .- m) / (length(x) - 1) / length(x)) : NaN
        return CriticalValue(m, s, length(x), 0, NaN)
    end
    relative = u[stated] ./ abs.(x[stated])
    fill_in = if missing_uncertainty === :median
        sort(relative)[(length(relative)+1)÷2]
    elseif missing_uncertainty === :drop
        nothing
    elseif missing_uncertainty isa Real && missing_uncertainty > 0
        Float64(missing_uncertainty)
    else
        throw(
            ArgumentError(
                "missing_uncertainty is :median, :drop or a positive relative uncertainty, got $(repr(missing_uncertainty))",
            ),
        )
    end
    for i in eachindex(u)
        stated[i] || fill_in === nothing || (u[i] = fill_in * abs(x[i]))
    end
    keep = [isfinite(u[i]) && u[i] > 0 for i in eachindex(u)]
    x, u = x[keep], u[keep]
    w = 1 ./ u .^ 2
    m = sum(w .* x) / sum(w)
    internal = 1 / sqrt(sum(w))
    n = length(x)
    birge = n > 1 ? sqrt(sum(w .* (x .- m) .^ 2) / (n - 1)) : NaN
    return CriticalValue(
        m,
        internal * (isnan(birge) ? 1.0 : max(1.0, birge)),
        n,
        n_weighted,
        birge,
    )
end

"""
    critical_constants(source; missing_uncertainty = :median, kwargs...) -> CriticalConstants

The critical temperature, pressure and density of a substance from the points that the
literature measured, each the mean of its points weighted by the inverse of the variance of
their uncertainties (see [`weighted_mean`](@ref)). `source` and `kwargs` select the points as
in [`fit_data`](@ref) (`component = "methanol", exact = true`, ...); the values are converted to
SI.

The mean is what a cubic equation takes as its fixed `Tc` and `Pc` (the equation is built on the
critical point, so the literature value is the best information that it can have), and the
uncertainty and the Birge ratio say how well the references agree.
"""
function critical_constants(source; missing_uncertainty = :median, kwargs...)
    d = plotdata(
        source;
        property = ["Critical temperature", "Critical pressure", "Critical density"],
        kwargs...,
    )
    return critical_constants(d, missing_uncertainty)
end

# The same from the points of `d`, whatever other properties it has.
function critical_constants(d::PlotData, missing_uncertainty)
    property, value, unit, unc =
        column(d, :property), column(d, :value), column(d, :unit), column(d, :unc_k2)
    function constant(prefix)
        rows = [
            i for i in eachindex(property) if
            startswith(property[i], prefix) && isfinite(value[i])
        ]
        isempty(rows) && return nothing
        factors = [unit_si_factor(unit[i]) for i in rows]
        standard = [
            positive_finite(unc[i]) ? unc[i] / 2 * factors[k] : NaN for
            (k, i) in enumerate(rows)
        ]
        return weighted_mean(value[rows] .* factors, standard; missing_uncertainty)
    end
    return CriticalConstants(
        constant("Critical temperature"),
        constant("Critical pressure"),
        constant("Critical density"),
    )
end
