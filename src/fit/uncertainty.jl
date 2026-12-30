# Uncertainty of an empirical Helmholtz equation by region of the state: the covariance of the coefficients of
# the weighted least squares, Cov(n) = s^2 (A' A)^-1 in the null space of the equality constraints (truncated at the
# numerical rank), propagated to the properties at the points of the data, which are then grouped by region.

"""
    helmholtz_covariance(J, r, w; free = nothing, equalities = nothing, rank_tolerance = 1e-10)

Covariance of the coefficients of a weighted least-squares fit with the Jacobian `J` (rows by coefficients),
residuals `r` and weights `w` (the inverse of the standard uncertainty of each row, times its robust weight).
The coefficients of `free == false` have no variance; the equality constraints (`LinearConstraints`) remove
the directions that they fix (the covariance lives in their null space); singular values below `rank_tolerance`
times the largest are dropped (the directions that the data do not determine have no variance, so the
uncertainty that follows is a lower bound there). `s2` is the reduced chi-square of the fit, which scales the
covariance. Returns `(; covariance, s2, rank, dof)`.
"""
function helmholtz_covariance(
    J::AbstractMatrix{Float64},
    r::AbstractVector{Float64},
    w::AbstractVector{Float64};
    free::Union{Nothing,AbstractVector{Bool}} = nothing,
    equalities::Union{Nothing,LinearConstraints} = nothing,
    rank_tolerance::Real = 1.0e-10,
)
    m, N = size(J)
    A = J .* w
    s = [norm(view(A, :, j)) for j = 1:N]
    live = [j for j = 1:N if s[j] > 0 && (free === nothing || free[j])]
    nl = length(live)
    cov = zeros(N, N)
    nl == 0 && return (; covariance = cov, s2 = NaN, rank = 0, dof = m)
    As = A[:, live] ./ s[live]'
    Z = Matrix{Float64}(I, nl, nl)
    nconstraints = 0
    if equalities !== nothing && !isempty(equalities)
        C = equalities.rows[:, live] ./ s[live]'
        F = svd(C; full = true)
        nconstraints = count(>(rank_tolerance * max(F.S[1], eps())), F.S)
        Z = F.V[:, (nconstraints+1):end]
    end
    B = As * Z
    G = svd(B)
    k = count(>(rank_tolerance * max(G.S[1], eps())), G.S)
    dof = max(m - k - nconstraints, 1)
    s2 = sum(abs2, w .* r) / dof
    V = view(G.V, :, 1:k)
    covz = Z * (V * Diagonal(1 ./ view(G.S, 1:k) .^ 2) * V') * Z'
    cov[live, live] .= s2 .* covz ./ (s[live] * s[live]')
    return (; covariance = cov, s2, rank = k, dof)
end

"""
    helmholtz_optimality(J, r, w; free = nothing, equalities = nothing)

First-order optimality (KKT) of a weighted least-squares fit with the Jacobian `J`, residuals `r` and weights `w`, in
the variables scaled to unit column norm. The gradient of the cost is `g = A' (w r)` with `A = W J`; the
equality constraints `C n = c` (`equalities`) take the part `C' lambda` of it (the Lagrange multipliers `lambda`),
and what is left, the gradient projected on the null space of `C`, is zero at a constrained minimum.
Returns `(; gradient, kkt, multipliers)`: `kkt` is the norm of the projected gradient (the KKT residual),
`gradient` is `kkt / (norm(A) norm(w r))` (norm of `A` in the Frobenius sense), a dimensionless measure that is
about `1e-6` or less at a well converged fit, and `multipliers` are the multipliers of the equalities in the
scaled variables (a large one marks a constraint that costs the fit much). The ridge, the robust weights frozen
in `w` and the inequality constraints are not part of it. See Nocedal and Wright, *Numerical Optimization*, 2nd ed.
(Springer, 2006), chapter 12.
"""
function helmholtz_optimality(
    J::AbstractMatrix{Float64},
    r::AbstractVector{Float64},
    w::AbstractVector{Float64};
    free::Union{Nothing,AbstractVector{Bool}} = nothing,
    equalities::Union{Nothing,LinearConstraints} = nothing,
    rank_tolerance::Real = 1.0e-10,
)
    A = J .* w
    s = [norm(view(A, :, j)) for j in axes(A, 2)]
    live = [j for j in axes(A, 2) if s[j] > 0 && (free === nothing || free[j])]
    isempty(live) && return (; gradient = 0.0, kkt = 0.0, multipliers = Float64[])
    As = A[:, live] ./ s[live]'
    b = w .* r
    g = As' * b
    multipliers = Float64[]
    projected = g
    if equalities !== nothing && !isempty(equalities)
        C = equalities.rows[:, live] ./ s[live]'
        F = svd(C; full = true)
        k = count(>(rank_tolerance * max(F.S[1], eps())), F.S)
        # C' lambda = g in the least-squares sense: lambda = U S^-1 V' g
        multipliers = F.U[:, 1:k] * ((F.V[:, 1:k]' * g) ./ F.S[1:k])
        projected = F.V[:, (k+1):end]' * g
    end
    kkt = norm(projected)
    return (; gradient = kkt / max(norm(As) * norm(b), eps()), kkt, multipliers)
end

"""
    helmholtz_gradients(fit, group, T, p)

The gradient of the property of `group` with respect to the coefficients of the equation of `fit`, at the
temperatures `T` and pressures `p`: `(G, relative)` with a row for each point (`NaN` where the equation gives no
value) and `relative = true` when the gradient is that of the logarithm of the property. `nothing` for a property
that the equation has no gradient for. The method is in the Clapeyron extension.
"""
function helmholtz_gradients end

"""
    FitUncertainty

What [`fit_uncertainty`](@ref) returns: for each property (and phase) and region the number of points `n` of the
data in it and the mean, median and maximum of the expanded uncertainty (`coverage` times the standard one) that
the covariance of the coefficients gives at those points, in `unit` (`%` of the property, or the SI unit for a property without a
sign). A Tables.jl table.
"""
struct FitUncertainty
    rows::Vector{NamedTuple}
    coverage::Float64
    title::String
end

Tables.istable(::Type{FitUncertainty}) = true
Tables.rowaccess(::Type{FitUncertainty}) = true
Tables.rows(u::FitUncertainty) = u.rows
Tables.schema(u::FitUncertainty) = Tables.schema(u.rows)
Base.length(u::FitUncertainty) = length(u.rows)
Base.getindex(u::FitUncertainty, i) = u.rows[i]
Base.iterate(u::FitUncertainty, args...) = iterate(u.rows, args...)

const UNCERTAINTY_LABELS =
    ["property", "phase", "region", "n", "mean", "median", "max", "unit"]

function uncertainty_matrix(rows)
    matrix = Matrix{String}(undef, length(rows), length(UNCERTAINTY_LABELS))
    for (i, r) in enumerate(rows)
        matrix[i, :] .= (
            r.property,
            r.phase,
            String(r.region),
            fmt_count(r.n),
            fmt_number(r.mean),
            fmt_number(r.median),
            fmt_number(r.max),
            bracketed(r.unit),
        )
    end
    return matrix
end

"""
    table_string(u::FitUncertainty; backend = :text)

The table of the uncertainty by property, phase and region, as text, `:markdown`, `:html` or `:latex`.
"""
function table_string(u::FitUncertainty; backend::Symbol = :text)
    io = IOBuffer()
    title = string(
        isempty(u.title) ? "" : u.title * ", ",
        "expanded uncertainty (k = ",
        u.coverage,
        ") from the covariance of the coefficients",
    )
    print_table(
        io,
        uncertainty_matrix(u.rows),
        UNCERTAINTY_LABELS;
        title,
        backend,
        left = 3,
    )
    return String(take!(io))
end

Base.show(io::IO, ::MIME"text/plain", u::FitUncertainty) = print(io, table_string(u))
Base.show(io::IO, u::FitUncertainty) =
    print(io, "FitUncertainty(", length(u.rows), " rows)")
