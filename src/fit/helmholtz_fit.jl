# Linear and Gauss-Newton estimation of the coefficients of a residual Helmholtz energy.
#
# Every row of the fit is one measured number `y` (a pressure, a heat capacity, a speed of sound) at a
# state `(delta, tau)`, with a model value `f(n)` that depends on the coefficients `n` through the
# derivatives of the unit terms (`unit_derivatives`). The properties of the first two kinds are exactly
# linear in `n`; the other two are ratios and are linearized about the current coefficients:
#
#   :pressure   p        = rho R T (1 + delta a_d)                              (linear)
#   :cv         c_v      = -R tau^2 (a0_tt + a_tt)                              (linear)
#   :cp         c_p      = c_v + R a^2 / D                                      (Gauss-Newton)
#   :w2         w^2      = (R T / M) (D + a^2 / g)                              (Gauss-Newton)
#   :kappaT     k_T      = 1 / (rho R T D)  (isothermal compressibility)        (Gauss-Newton)
#   :kappaS     k_S      = 1 / (rho R T (D + a^2 / g))  (adiabatic compressibility) (Gauss-Newton)
#   :cv0, :cp0  ideal-gas heat capacities (no residual part: they only inform the ideal part)  (linear)
#   :B          B(T)     = a_d(delta -> 0) / rho_r  (second virial coefficient)  (linear)
#
# with `a = 1 + delta a_d - delta tau a_dt`, `D = 1 + 2 delta a_d + delta^2 a_dd`, `g = -tau^2 (a0_tt + a_tt)`
# and `a_x` the derivatives of the residual energy. Every step solves one weighted least-squares problem
# with scaled columns (QR with column pivoting), which is the only well conditioned way to treat a bank of
# terms whose columns span many decades.

const HELMHOLTZ_ROW_KINDS = (:pressure, :cv, :cp, :w2, :kappaT, :kappaS, :B, :cv0, :cp0)

"""
    unit_matrix!(U, terms, delta, tau) -> U

Fill the `6 x length(terms)` matrix `U` with the value and the five derivatives of every unit term
(column `k` is [`unit_derivatives`](@ref)`(terms, k, delta, tau)`).
"""
function unit_matrix!(U::AbstractMatrix{Float64}, terms::HelmholtzTerms, δ::Real, τ::Real)
    size(U) == (6, length(terms)) ||
        throw(DimensionMismatch("`U` must be 6 x $(length(terms)), it is $(size(U))"))
    @inbounds for k = 1:length(terms)
        x = unit_derivatives(terms, k, δ, τ)
        for j = 1:6
            U[j, k] = x[j]
        end
    end
    return U
end

"""
    helmholtz_row!(row, U, kind, terms, delta, tau; T, rhor, a0tt, R, molar_mass) -> value

The model value of a property (`kind` is `:pressure`, `:cv`, `:cp`, `:w2`, `:kappaT`, `:kappaS` or `:B`) and, in `row`, its
derivatives with respect to the coefficients, from the unit-term matrix `U` of
[`unit_matrix!`](@ref) at the same `(delta, tau)`. `a0tt` is the second derivative of the ideal part with
respect to `tau`, `R` the gas constant of the equation, `rhor` the reducing density (mol/m3) and
`molar_mass` in kg/mol. The value is in Pa, J/(mol K), m2/s2 (`w2` is the square of the speed of
sound), 1/Pa (`kappaT`, `kappaS`) and m3/mol (`B`, the second virial coefficient, at `delta -> 0`). For the properties that are linear in the coefficients the row is exact; for `:cp` and `:w2` it
is the Jacobian at the current coefficients.
"""
function helmholtz_row!(
    row::AbstractVector{Float64},
    U::AbstractMatrix{Float64},
    kind::Symbol,
    terms::HelmholtzTerms,
    δ::Real,
    τ::Real;
    T::Real,
    rhor::Real,
    a0tt::Real,
    R::Real,
    molar_mass::Real,
)
    N = length(terms)
    length(row) == N || throw(DimensionMismatch("`row` needs $N entries"))
    n = terms.n
    αδ = αδδ = αδτ = αττ = 0.0
    @inbounds for k = 1:N
        c = n[k]
        αδ += c * U[2, k]
        αδδ += c * U[4, k]
        αδτ += c * U[5, k]
        αττ += c * U[6, k]
    end
    if kind === :pressure
        ρRT = δ * rhor * R * T
        @inbounds for k = 1:N
            row[k] = ρRT * δ * U[2, k]
        end
        return ρRT * (1 + δ * αδ)
    elseif kind === :cv
        @inbounds for k = 1:N
            row[k] = -R * τ^2 * U[6, k]
        end
        return -R * τ^2 * (a0tt + αττ)
    elseif kind === :cv0 || kind === :cp0
        fill!(row, 0.0)
        return -R * τ^2 * a0tt + (kind === :cp0 ? R : 0.0)
    elseif kind === :B
        @inbounds for k = 1:N
            row[k] = U[2, k] / rhor
        end
        return αδ / rhor
    elseif kind === :kappaT
        D = 1 + 2δ * αδ + δ^2 * αδδ
        f = 1 / (δ * rhor * R * T)
        @inbounds for k = 1:N
            row[k] = -f * (2δ * U[2, k] + δ^2 * U[4, k]) / D^2
        end
        return f / D
    elseif kind === :kappaS
        a = 1 + δ * αδ - δ * τ * αδτ
        D = 1 + 2δ * αδ + δ^2 * αδδ
        g = -τ^2 * (a0tt + αττ)
        q = D + a^2 / g
        f = 1 / (δ * rhor * R * T)
        @inbounds for k = 1:N
            da = δ * U[2, k] - δ * τ * U[5, k]
            dD = 2δ * U[2, k] + δ^2 * U[4, k]
            dg = -τ^2 * U[6, k]
            row[k] = -f * (dD + (2a * da * g - a^2 * dg) / g^2) / q^2
        end
        return f / q
    elseif kind === :cp || kind === :w2
        a = 1 + δ * αδ - δ * τ * αδτ
        D = 1 + 2δ * αδ + δ^2 * αδδ
        g = -τ^2 * (a0tt + αττ)
        if kind === :cp
            @inbounds for k = 1:N
                da = δ * U[2, k] - δ * τ * U[5, k]
                dD = 2δ * U[2, k] + δ^2 * U[4, k]
                row[k] = -R * τ^2 * U[6, k] + R * (2a * da * D - a^2 * dD) / D^2
            end
            return R * g + R * a^2 / D
        else
            f = R * T / molar_mass
            @inbounds for k = 1:N
                da = δ * U[2, k] - δ * τ * U[5, k]
                dD = 2δ * U[2, k] + δ^2 * U[4, k]
                dg = -τ^2 * U[6, k]
                row[k] = f * (dD + (2a * da * g - a^2 * dg) / g^2)
            end
            return f * (D + a^2 / g)
        end
    end
    throw(ArgumentError("a row kind is one of $(HELMHOLTZ_ROW_KINDS), got $(repr(kind))"))
end


"""
    helmholtz_ideal_row!(col, kind, psi, U, terms, delta, tau; T, rhor, a0tt, R, molar_mass)

The derivatives of the model value of a row with respect to the coefficients of the ideal part, in `col`
(one entry for each entry of `psi`). The ideal heat capacity is `c_v0 / R = sum_j m_j psi_j(T) + (what is
not fitted)`, with `psi_1 = 1` (the coefficient of `log tau`) and `psi_j` the Planck-Einstein functions of the
fitted exponents, so that the rows are linear in `m` for `:cv`, `:cp`, `:cv0` and `:cp0`, and ratios for
`:w2` and `:kappaS` (linearized at the current coefficients). The pressure-like rows (`:pressure`, `:kappaT`,
`:B`) do not depend on the ideal part and give zeros.
"""
function helmholtz_ideal_row!(
    col::AbstractVector{Float64},
    kind::Symbol,
    psi::AbstractVector{Float64},
    U::AbstractMatrix{Float64},
    terms::HelmholtzTerms,
    δ::Real,
    τ::Real;
    T::Real,
    rhor::Real,
    a0tt::Real,
    R::Real,
    molar_mass::Real,
)
    length(col) == length(psi) ||
        throw(DimensionMismatch("`col` and `psi` need the same length"))
    if kind === :cv || kind === :cp || kind === :cv0 || kind === :cp0
        @. col = R * psi
        return col
    elseif kind === :w2 || kind === :kappaS
        N = length(terms)
        n = terms.n
        αδ = αδτ = αττ = 0.0
        @inbounds for k = 1:N
            c = n[k]
            αδ += c * U[2, k]
            αδτ += c * U[5, k]
            αττ += c * U[6, k]
        end
        a = 1 + δ * αδ - δ * τ * αδτ
        g = -τ^2 * (a0tt + αττ)
        if kind === :w2
            f = R * T / molar_mass
            # g is the dimensionless c_v / R: dg / dm_j = psi_j
            @. col = -f * a^2 * psi / g^2
        else
            αδδ = 0.0
            @inbounds for k = 1:N
                αδδ += n[k] * U[4, k]
            end
            D = 1 + 2δ * αδ + δ^2 * αδδ
            q = D + a^2 / g
            f = 1 / (δ * rhor * R * T)
            @. col = f * a^2 * psi / (g^2 * q^2)
        end
        return col
    end
    fill!(col, 0.0)
    return col
end

"""
    HelmholtzStep

The result of one weighted least-squares step: the change `delta_n` of the coefficients, the singular
values of the scaled design matrix (`singular_values`, whose ratio is the conditioning that matters),
the `rank` at the tolerance `rank_tolerance`, the weighted sum of squares of the residual before
(`sse_before`) and after (`sse_after`) the step, and the `status` of the solution (`:solved`, or `:maxiter` when the interior-point method of the inequalities stopped at its iteration limit).
"""
struct HelmholtzStep
    delta_n::Vector{Float64}
    singular_values::Vector{Float64}
    rank::Int
    rank_tolerance::Float64
    sse_before::Float64
    sse_after::Float64
    status::Symbol
end

HelmholtzStep(dn, sv, rank, tol, before, after) =
    HelmholtzStep(dn, sv, rank, tol, before, after, :solved)

"""
    solve_helmholtz_qp(A, b, G, h; tolerance = 1e-10, maxiter = 80) -> (z, status)

Minimize `||A z - b||^2` subject to `G z >= h` with a primal-dual interior-point method (Mehrotra
predictor-corrector) on the problem reduced by a QR factorization, `||R z - c||^2`. Each Newton step is a
least-squares problem on the stacked matrix `[R; sqrt(D) G]` solved by QR, never through the normal
equations: the matrices of these fits have condition numbers of `1e8` or more, and forming `A' A` would
square them. The problems are small and dense (tens of coefficients, hundreds of states), so a
factorization per iteration costs milliseconds. `status` is `:solved` (feasible and the complementarity
`mu` below `tolerance`) or `:maxiter` (the last iterate, feasible to the tolerance of the iteration).
"""
function solve_helmholtz_qp(
    A::AbstractMatrix{Float64},
    b::AbstractVector{Float64},
    G::AbstractMatrix{Float64},
    h::AbstractVector{Float64};
    tolerance::Real = 1.0e-10,
    maxiter::Integer = 80,
)
    nz = size(A, 2)
    m = size(G, 1)
    F = qr(A)
    R = Matrix{Float64}(F.R)
    c = (F.Q'*b)[1:nz]
    z = R \ c
    s = max.(G * z .- h, 1.0)
    lam = ones(m)
    scale_d = 1 + norm(R' * c, Inf)
    scale_p = 1 + norm(h, Inf)
    status = :maxiter
    for _ = 1:maxiter
        res = R * z .- c
        rp = G * z .- s .- h
        mu = dot(s, lam) / m
        if max(norm(R' * res .- G' * lam, Inf) / scale_d, norm(rp, Inf) / scale_p, mu) <
           tolerance
            status = :solved
            break
        end
        D = lam ./ s
        QM = qr(vcat(R, sqrt.(D) .* G))
        direction = function (rc)
            w = (-rc .- lam .* rp) ./ s
            dz = QM \ vcat(-res, (lam .+ w) ./ sqrt.(D))
            ds = G * dz .+ rp
            return dz, ds, (-rc .- lam .* ds) ./ s
        end
        dz, ds, dl = direction(s .* lam)
        alpha = max_step(s, ds, lam, dl)
        sigma = (dot(s .+ alpha .* ds, lam .+ alpha .* dl) / m / mu)^3
        dz, ds, dl = direction(s .* lam .- sigma * mu .+ ds .* dl)
        alpha = min(1.0, 0.99 * max_step(s, ds, lam, dl))
        z .+= alpha .* dz
        s .+= alpha .* ds
        lam .+= alpha .* dl
    end
    return z, status
end

# largest step in [0, 1] that keeps s and lambda positive
function max_step(s, ds, lam, dl)
    alpha = 1.0
    @inbounds for i in eachindex(s)
        ds[i] < 0 && (alpha = min(alpha, -s[i] / ds[i]))
        dl[i] < 0 && (alpha = min(alpha, -lam[i] / dl[i]))
    end
    return alpha
end

# Least squares with equality constraints by the method of weighting: each condition (scaled to unit
# norm) is appended to the rows with a weight that makes its violation negligible against the data rows.
# The null-space method is exact in exact arithmetic but amplifies the noise of a rank test when the
# conditions are almost dependent after the column scaling, which the conditions of a critical point are.
function equality_least_squares(
    A::Matrix{Float64},
    b::Vector{Float64},
    C::Matrix{Float64},
    d::Vector{Float64};
    weight::Real = 1.0e8,
)
    rn = [max(norm(view(C, i, :)), floatmin(Float64)) for i = 1:size(C, 1)]
    Cn = C ./ rn
    dn = d ./ rn
    z = qr(vcat(A, weight .* Cn), ColumnNorm()) \ vcat(b, weight .* dn)
    viol = norm(Cn * z - dn)
    viol <= 1.0e-6 * (1 + norm(dn)) ||
        @warn "the equality constraints are satisfied only to $viol (scaled)"
    return z
end

"""
    helmholtz_step(J, r, w, n; ridge = 1e-10, rank_tolerance = 1e-13, free = nothing,
                   equalities = nothing, inequalities = nothing, center = nothing) -> HelmholtzStep

Minimize `sum_i (w_i (J_i . dn - r_i))^2 + ridge^2 sum_j (s_j (n_j + dn_j))^2` over `dn`, where `J` is the
design matrix (one row per data point), `r` the residuals `y - f(n)`, `w` the weights (`1 / sigma`) and
`s_j` the norm of the weighted column `j` (the columns are scaled to unit norm before the solution, so
`ridge` is relative: `1e-10` only keeps a singular problem solvable, `1e-3` regularizes strongly). A column
whose norm is below `column_floor` times the largest is scaled by that floor, so that terms that the data
hardly see stay bounded when constraints use them.

With `center` (a vector of coefficients) the ridge is `ridge^2 sum_j (s_j (n_j + dn_j - center_j))^2`: what the data
do not determine stays at `center`, and not near zero. There can be fewer rows than coefficients.

  - `free`: a vector of booleans; the coefficients that are `false` are kept (their change is zero), which
    is how a value that the user sets is adopted and not fitted.
  - `equalities`, `inequalities`: [`LinearConstraints`](@ref) on the total coefficients (`rows * n = rhs`,
    `rows * n >= rhs`). Equalities alone are solved exactly by the null space (no extra package);
    inequalities use the interior-point method of [`solve_helmholtz_qp`](@ref) (no extra package).

The unconstrained solution uses QR with column pivoting. A column of zeros is dropped.
"""
function helmholtz_step(
    J::AbstractMatrix{Float64},
    r::AbstractVector{Float64},
    w::AbstractVector{Float64},
    n::AbstractVector{Float64};
    ridge::Real = 1.0e-10,
    rank_tolerance::Real = 1.0e-13,
    column_floor::Real = 1.0e-6,
    free::Union{Nothing,AbstractVector{Bool}} = nothing,
    equalities::Union{Nothing,LinearConstraints} = nothing,
    inequalities::Union{Nothing,LinearConstraints} = nothing,
    equality_method::Symbol = :nullspace,
    equality_tolerance::Real = 1.0e-10,
    center::Union{Nothing,AbstractVector{Float64}} = nothing,
)
    equality_method in (:nullspace, :penalty) || throw(
        ArgumentError(
            "`equality_method` is :nullspace or :penalty, got $(repr(equality_method))",
        ),
    )
    m, N = size(J)
    (length(r) == m && length(w) == m && length(n) == N) ||
        throw(DimensionMismatch("sizes of `J`, `r`, `w` and `n` do not agree"))
    free === nothing ||
        length(free) == N ||
        throw(DimensionMismatch("`free` needs $N entries"))
    center === nothing ||
        length(center) == N ||
        throw(DimensionMismatch("`center` needs $N entries"))
    A = J .* w
    b = r .* w
    s = [norm(view(A, :, j)) for j = 1:N]
    live = [j for j = 1:N if s[j] > 0 && (free === nothing || free[j])]
    # a column that the data hardly see (a term far from every state) is scaled as if it had a minimum
    # sensitivity: the constraints cannot then ask for absurd coefficients through terms that the ridge,
    # relative to the data, would leave free
    s0 = copy(s)
    smax = isempty(live) ? 1.0 : maximum(s[live])
    s = max.(s, column_floor * smax)
    nl = length(live)
    As = A[:, live] ./ s[live]'
    sse_before = sum(abs2, b)
    λ = Float64(ridge)
    # One QR of the data rows, `As = Q R`: everything after it (ridge, constraints, singular values) works on
    # the factor `R` (`nl x nl`, or `m x nl` with fewer rows than coefficients) and on `c = Q' b`, so the cost of the data is `O(m nl^2)` once per step and
    # the rest does not depend on the number of rows.
    F = qr(As)
    R = Matrix{Float64}(F.R)
    c = (F.Q'*b)[1:min(m, nl)]
    outside = max(sse_before - sum(abs2, c), 0.0)      # the part of `b` that no coefficient can reach
    aug = vcat(R, λ * Matrix{Float64}(I, nl, nl))
    away = center === nothing ? n[live] : n[live] .- center[live]
    rhs = vcat(c, -λ .* (s[live] .* away))
    # the constraints in the scaled variables z_j = dn_j s_j
    function scaled(cons::LinearConstraints)
        size(cons.rows, 2) == N ||
            throw(DimensionMismatch("the constraints need $N columns"))
        M = cons.rows[:, live] ./ s[live]'
        v = cons.rhs - cons.rows * n
        scale = [max(norm(view(M, i, :)), floatmin(Float64)) for i = 1:size(M, 1)]
        return M ./ scale, v ./ scale
    end
    status = :solved
    eqs = equalities === nothing ? LinearConstraints(N) : equalities
    ineqs = inequalities === nothing ? LinearConstraints(N) : inequalities
    have_ineq = !isempty(ineqs)
    have_eq = !isempty(eqs)
    C, d = have_eq ? scaled(eqs) : (zeros(0, nl), Float64[])
    z = if have_eq && equality_method === :nullspace
        # exact equalities: z = zp + Z y, with zp the minimum-norm solution of C z = d and Z a basis of the
        # null space of C, from a column-pivoted QR of C' whose rank is read with a relative tolerance (the
        # rows are normalized and the columns scaled, so the tolerance has a meaning). The data and the
        # ridge, and the inequalities, are then solved in the reduced variables y.
        Fc = qr(Matrix(C'), ColumnNorm())
        Rc = Fc.R
        d1 = abs(Rc[1, 1])
        rc = count(i -> abs(Rc[i, i]) > equality_tolerance * d1, 1:min(size(Rc)...))
        perm = Fc.p
        # rows of C dependent on the others are dropped (their right-hand side is then consistent or not:
        # the residual of the dropped rows is reported through the status)
        keep = sort(perm[1:rc])
        Ck, dk = C[keep, :], d[keep]
        Fk = qr(Matrix(Ck'))                      # Ck' = Q [R; 0]
        Q = Matrix(Fk.Q * Matrix{Float64}(I, nl, nl))
        Rk = Matrix{Float64}(Fk.R)[1:rc, 1:rc]
        zp = Q[:, 1:rc] * (UpperTriangular(Rk)' \ dk)
        Z = Q[:, (rc+1):nl]
        if any(>(1.0e-6 * (1 + norm(d))), abs.(C * zp .- d))
            status = :inconsistent_equalities
        end
        if size(Z, 2) == 0
            zp
        elseif have_ineq
            G, h = scaled(ineqs)
            y, st = solve_helmholtz_qp(aug * Z, rhs .- aug * zp, G * Z, h .- G * zp)
            status === :solved && (status = st)
            zp .+ Z * y
        else
            zp .+ Z * (qr(aug * Z, ColumnNorm()) \ (rhs .- aug * zp))
        end
    elseif have_ineq
        G, h = scaled(ineqs)
        # penalty: the equalities enter as heavily weighted rows
        zq, status =
            solve_helmholtz_qp(vcat(aug, 1.0e5 .* C), vcat(rhs, 1.0e5 .* d), G, h)
        zq
    elseif have_eq
        equality_least_squares(aug, rhs, C, d)
    else
        qr(aug, ColumnNorm()) \ rhs
    end
    # singular values of the data rows with the columns scaled to unit norm (not to the floor)
    sv = svdvals(R .* (s[live] ./ s0[live])')
    dn = zeros(N)
    dn[live] = z ./ s[live]
    rank = isempty(sv) ? 0 : count(>(rank_tolerance * sv[1]), sv)
    sse_after = sum(abs2, R * z .- c) + outside
    return HelmholtzStep(
        dn,
        sv,
        rank,
        Float64(rank_tolerance),
        sse_before,
        sse_after,
        status,
    )
end

"""
    HelmholtzFit

The result of [`fit_helmholtz`](@ref): the fitted `terms` (a [`HelmholtzTerms`](@ref)), the `fluid` (a
model of Clapeyron.jl, so every property function of that package works on it), the number of
`iterations`, whether the coefficients `converged`, the singular values of the last scaled design matrix
and its `rank`, the number of `rows` used, and `groups`, a table of the weighted deviation of each
property: `(property, phase, n, rms, bias, outliers)` in units of the standard uncertainty (a fit that describes the
data within their uncertainty has `rms` near 1). `options` are the [`HelmholtzOptions`](@ref) of the fit; `importance` is `|n_k|` times the norm of the weighted column of each coefficient (what
the structure selection ranks by); `validation` is the reduced chi-square of the validation points at each iteration
(empty without them), `selection` the path of the structure selection (empty without it) and `stop` why the
iterations ended (`:converged`, `:stalled`, `:stagnation`, `:patience` or `:budget`); `covariance` is the covariance of the coefficients
(see [`helmholtz_covariance`](@ref)) and `s2` the reduced chi-square of the fit. `critical_origin` says where
each critical constant came from: `:given` (by the user, kept fixed), `:data` (the consensus of the points of the view,
kept fixed) or `:fitted` (free: it is what the equation gives). `optimality` is the first-order optimality of the
final iterate ([`helmholtz_optimality`](@ref)): the relative projected `gradient` (about 1e-6 or less at a converged
fit), the KKT residual `kkt` and the `multipliers` of the equality constraints. `balance` has the weight of each
property in each round of `balance = :auto` (empty without it), as [`balance_report`](@ref) gives it.
"""
struct HelmholtzFit{F}
    terms::HelmholtzTerms{Float64}
    fluid::F
    iterations::Int
    converged::Bool
    singular_values::Vector{Float64}
    rank::Int
    rows::Int
    groups::Vector{
        NamedTuple{
            (:property, :phase, :region, :n, :rms, :bias, :outliers),
            Tuple{String,String,Symbol,Int,Float64,Float64,Int},
        },
    }
    robust_weights::Vector{Float64}
    options::HelmholtzOptions
    importance::Vector{Float64}
    validation::Vector{Float64}
    selection::Vector{
        NamedTuple{
            (:terms, :validation, :training, :selected),
            Tuple{Int,Float64,Float64,Bool},
        },
    }
    stop::Symbol
    covariance::Matrix{Float64}
    s2::Float64
    critical_origin::NamedTuple{(:T, :p, :rho),Tuple{Symbol,Symbol,Symbol}}
    optimality::NamedTuple{
        (:gradient, :kkt, :multipliers),
        Tuple{Float64,Float64,Vector{Float64}},
    }
    balance::Vector{BalanceRow}
end

# The same fit with some fields changed.
function with_fields(f::HelmholtzFit; changes...)
    names = fieldnames(HelmholtzFit)
    new = NamedTuple(changes)
    return HelmholtzFit((get(() -> getfield(f, n), new, n) for n in names)...)
end

balance_report(f::HelmholtzFit) = copy(f.balance)

"""
    conditioning(fit) -> Float64

The condition number of the scaled design matrix of the last step (largest over smallest singular
value). Above `1e10` the coefficients are not determined by the data: use a larger `ridge`, fewer
terms or more constraints.
"""
conditioning(fit::HelmholtzFit) =
    isempty(fit.singular_values) ? NaN : fit.singular_values[1] / fit.singular_values[end]

"""
    HelmholtzReport

What [`fit_report`](@ref) returns for a [`HelmholtzFit`](@ref): the structure of the equation (terms by family,
rank, condition number, iterations, the weights of the robust fit) and its [`FitStatistics`](@ref) by subset,
property and region. `report.statistics` is a table (Tables.jl); `table_string(report)` gives it as text,
Markdown, HTML or LaTeX.
"""
struct HelmholtzReport
    structure::NamedTuple
    statistics::FitStatistics
    options::HelmholtzOptions
    uncertainty::Union{Nothing,FitUncertainty}
end

Tables.istable(::Type{HelmholtzReport}) = true
Tables.rowaccess(::Type{HelmholtzReport}) = true
Tables.rows(r::HelmholtzReport) = Tables.rows(r.statistics)
Tables.schema(r::HelmholtzReport) = Tables.schema(r.statistics)

"""
    helmholtz_model(fit::HelmholtzFit)

The fitted equation as a model that the statistics can evaluate (a `ClapeyronModel`); the method is in the
Clapeyron extension (this one, for any argument, says so).
"""
helmholtz_model(fit) = throw(
    ArgumentError(
        "`helmholtz_model` is in the Clapeyron extension: load it with `using Clapeyron` and pass a `HelmholtzFit`",
    ),
)

"""
    fit_report(fit::HelmholtzFit, data::FitData; options = ReportOptions(), name = "") -> HelmholtzReport

The report of an empirical Helmholtz equation: its structure and the statistics of the deviation from the points of
`data` by subset (training, validation and test), property (and phase) and region of the state
([`ReportOptions`](@ref)). The validation points guide the fit and the test points are only used here.
"""
function fit_report(
    fit::HelmholtzFit,
    data::FitData;
    options::ReportOptions = ReportOptions(),
    name::AbstractString = "",
)
    stats = fit_statistics(data, helmholtz_model(fit); options, title = name)
    npoly, nexp, ngauss, nna = term_counts(fit.terms)
    counts = (polynomial = npoly, exponential = nexp, gaussian = ngauss, nonanalytic = nna)
    structure = (;
        terms = length(fit.terms),
        counts,
        rank = fit.rank,
        condition = conditioning(fit),
        iterations = fit.iterations,
        converged = fit.converged,
        rows = fit.rows,
        down_weighted = count(<(0.5), fit.robust_weights),
    )
    uncertainty =
        options.uncertainty ? fit_uncertainty(fit, data; options, title = name) : nothing
    return HelmholtzReport(structure, stats, fit.options, uncertainty)
end

"""
    fit_uncertainty(fit::HelmholtzFit, data::FitData; options = ReportOptions(), context) -> FitUncertainty

The uncertainty of the properties of a [`HelmholtzFit`](@ref) at the points of `data`, by region
([`RegionOptions`](@ref)): the covariance of the coefficients (`fit.covariance`) propagated through the gradient of
each property. Positive properties give the relative uncertainty in `%`. The uncertainty of the coefficients of the ideal
part (`ideal = :fit`) is not propagated, and the vapor pressure and the saturated densities have no gradient
here. It is the uncertainty of the equation given the data, not the one of the data: a flexible
equation with many terms can show a small value where the data are sparse, so read it with the
deviations of the test points.
"""
function fit_uncertainty(
    fit::HelmholtzFit,
    data::FitData;
    options::ReportOptions = ReportOptions(),
    context = region_context(helmholtz_model(fit)),
    title::AbstractString = "",
)
    N = length(fit.terms)
    C = fit.covariance[1:N, 1:N]
    rows = NamedTuple[]
    k = options.coverage
    model = helmholtz_model(fit)
    data = join_regions(data)
    for (ig, g) in enumerate(data.groups)
        ip = findfirst(==(:pressure), g.args)
        it = findfirst(==(:temperature), g.args)
        (ip === nothing || it === nothing) && continue
        range = 1:length(g.y)
        conds = statistics_conditions(g, range, context, model)
        res = helmholtz_gradients(fit, g, conds[it], conds[ip])
        res === nothing && continue
        G, relative = res
        u = [
            all(isfinite, view(G, i, 1:N)) ?
            sqrt(max(dot(view(G, i, 1:N), C * view(G, i, 1:N)), 0.0)) : NaN for
            i in range
        ]
        value = relative ? 100 * k .* u : k .* u
        unit = relative ? "%" : "SI"
        base = (; group = ig, property = g.property, phase = g.phase, unit)
        function cell(region, idx)
            v = filter(isfinite, view(value, idx))
            isempty(v) && return nothing
            sort!(v)
            return merge(
                base,
                (;
                    region,
                    n = length(v),
                    mean = sum(v) / length(v),
                    median = sorted_quantile(v, 0.5),
                    max = v[end],
                ),
            )
        end
        c = cell(:all, range)
        c === nothing && continue
        push!(rows, c)
        if options.by_region && context !== nothing
            region_p = region_pressure(g, conds, ip, range)
            regions = [
                classify_region(
                    options.regions,
                    conds[it][j],
                    region_p[j],
                    context;
                    phase = g.phase,
                ) for j in range
            ]
            for region in unique(regions)
                c = cell(region, findall(==(region), regions))
                c === nothing || push!(rows, c)
            end
        end
    end
    return FitUncertainty(rows, k, String(title))
end

function Base.show(io::IO, ::MIME"text/plain", r::HelmholtzReport)
    s = r.structure
    families = join(("$(k) $(v)" for (k, v) in pairs(s.counts)), ", ")
    println(io, "Helmholtz equation: ", s.terms, " terms (", families, ")")
    println(
        io,
        "  ",
        s.rows,
        " rows, ",
        s.converged ? "converged" : "NOT converged",
        " in ",
        s.iterations,
        " iterations; rank ",
        s.rank,
        ", condition ",
        round(s.condition; sigdigits = 3),
        s.down_weighted > 0 ? ", " * string(s.down_weighted) * " rows down-weighted" : "",
    )
    println(io)
    show(io, MIME("text/plain"), r.statistics)
    if r.uncertainty !== nothing
        println(io, "\n")
        show(io, MIME("text/plain"), r.uncertainty)
    end
    return nothing
end

table_string(r::HelmholtzReport; kwargs...) = table_string(r.statistics; kwargs...)

function Base.show(io::IO, fit::HelmholtzFit)
    print(
        io,
        "HelmholtzFit(",
        length(fit.terms),
        " terms, ",
        fit.rows,
        " rows, ",
        fit.converged ? "converged" : "not converged",
        " in ",
        fit.iterations,
        " iterations, ",
        "rank ",
        fit.rank,
        ", cond ",
        round(conditioning(fit); sigdigits = 3),
        ", gradient ",
        round(fit.optimality.gradient; sigdigits = 2),
        ")",
    )
    for g in fit.groups
        print(
            io,
            "\n  ",
            rpad(g.property * (isempty(g.phase) ? "" : " [" * g.phase * "]"), 56),
            "n = ",
            lpad(g.n, 5),
            "   rms = ",
            lpad(round(g.rms; sigdigits = 4), 9),
            "   bias = ",
            lpad(round(g.bias; sigdigits = 4), 9),
            g.outliers > 0 ? "   down-weighted = " * string(g.outliers) : "",
        )
    end
end

"""
    refine_helmholtz(fit::HelmholtzFit, data; options = fit.options) -> HelmholtzFit

Refine the nonlinear parameters (exponents and shape parameters) of the terms of `fit` against the validation
points of `data` with the [`RefinementOptions`](@ref) of `options.refinement` (a search of a bank of terms
with `bank = true` and a derivative-free polish of the continuous parameters with `polish = true`), and refit the
coefficients. The fit that it returns is never worse in validation than `fit`. The method is in the Clapeyron extension.
"""
function refine_helmholtz end

"""
    fit_helmholtz(data, terms, template; kwargs...) -> HelmholtzFit

Estimate the coefficients of the residual Helmholtz energy `terms` from `data` (a [`FitData`](@ref) made for
a `ClapeyronModel` of the fluid) and return the equation as a `SingleFluid` of Clapeyron.jl in
`fit.fluid`, with the reducing parameters and ideal part of `template` and ancillary equations fitted to
its own saturation line ([`helmholtz_template`](@ref) makes the template of a new fluid). The method is in the Clapeyron extension (`using Clapeyron`); see there for the keywords.
"""
function fit_helmholtz(data, terms, template; kwargs...)
    throw(
        ArgumentError(
            "`fit_helmholtz` is in the Clapeyron extension: load it with `using Clapeyron` and pass " *
            "a `FitData`, a `HelmholtzTerms` and a `SingleFluid` template",
        ),
    )
end
