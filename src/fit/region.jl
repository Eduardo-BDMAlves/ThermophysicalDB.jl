# The region near the critical point of a pure fluid, whose points are groups of their own in a fit.

# The weight of the points of the region when the user gives none.
const CRITICAL_REGION_WEIGHT = 0.2

"""
    CriticalRegion(; radius = 0.05, weight = 0.2, point = nothing)

The region near the critical point of a pure fluid, for `critical_region` in [`fit_data`](@ref),
[`fit_plan`](@ref) and [`edit_plan`](@ref). It is the only region that is taken apart: every other point
is in the group of its property and of the phase that its source gives.

  - `radius`: a point is in the region when `sqrt((T/Tc - 1)^2 + (p/pc - 1)^2) <= radius`, whatever its
    phase.
  - `weight`: what the points of the region count in the loss, relative to the others of their property: a
    number for every property, or a dictionary of property names (`Dict("Mass density" => 0.5)`, 0.2 for
    those that are not in it).
  - `point`: the critical point, `(; T, p)` in K and Pa or a [`CriticalConstants`](@ref). With `nothing` it
    is the mean of the measured ones in the data, or in the whole database of the data when the filters left
    them out, or else that of the model.
"""
struct CriticalRegion
    radius::Float64
    weight::Union{Float64,Dict{String,Float64}}
    point::Union{Nothing,@NamedTuple{T::Float64,p::Float64}}
    function CriticalRegion(;
        radius = 0.05,
        weight = CRITICAL_REGION_WEIGHT,
        point = nothing,
    )
        radius > 0 ||
            throw(ArgumentError("`radius` of CriticalRegion must be positive, got $radius"))
        return new(radius, region_weights(weight), critical_pair(point))
    end
end

function checked_weight(w)
    w isa Real && isfinite(w) && w >= 0 || throw(
        ArgumentError(
            "a `weight` of CriticalRegion is a number that is not negative, got $(repr(w))",
        ),
    )
    return Float64(w)
end
region_weights(w) = checked_weight(w)
region_weights(w::AbstractDict) =
    Dict{String,Float64}(String(k) => checked_weight(v) for (k, v) in w)

# The critical point as `(; T, p)`; `nothing` when one of the two is not known.
critical_pair(::Nothing) = nothing
function critical_pair(c::NamedTuple{names}) where {names}
    :T in names && :p in names || throw(
        ArgumentError("`point` of CriticalRegion needs `T` (K) and `p` (Pa), got $(names)"),
    )
    return (; T = Float64(c.T), p = Float64(c.p))
end

# The weight of the points of a property in the region (1 without a region).
region_weight(::Nothing, ::AbstractString) = 1.0
region_weight(r::CriticalRegion, property::AbstractString) =
    r.weight isa Float64 ? r.weight : get(r.weight, property, CRITICAL_REGION_WEIGHT)

# Whether a temperature can be that of a state of the region.
near_critical_temperature(r::CriticalRegion, T::Real) = abs(T / r.point.T - 1) <= r.radius

# Whether a state is in the region; `p` is `NaN` for a saturation point, whose pressure is `saturation(T)`.
function near_critical(r::CriticalRegion, T::Real, p::Real, saturation)
    near_critical_temperature(r, T) || return false
    Tr = T / r.point.T
    isfinite(p) || Tr < 1 || return false
    pr = (isfinite(p) ? p : saturation(T)) / r.point.p
    return hypot(Tr - 1, pr - 1) <= r.radius
end

function Base.show(io::IO, r::CriticalRegion)
    print(io, "within ", short(r.radius), " of ")
    r.point === nothing ? print(io, "the critical point") :
    print(
        io,
        "the critical point (",
        short(r.point.T),
        " K, ",
        short(r.point.p / 1.0e6),
        " MPa)",
    )
    return print(io, " in T/Tc and p/pc")
end
