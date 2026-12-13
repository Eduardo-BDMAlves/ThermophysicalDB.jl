# The quadratic-programming solver of the fits of Helmholtz equations, with Clarabel.jl (pure Julia,
# interior point). Loaded when the user runs `using Clarabel`.
#
# The problem of a step is: minimize ||A z - b||^2 subject to C z = d and G z >= h. It is written with
# the residual `e = A z - b` as a variable (minimize 1/2 ||e||^2 subject to A z - e = b), so that the
# matrix `A' A`, whose condition number is the square of that of `A`, is never formed.
module ThermophysicalDBClarabelExt

using Clarabel: Clarabel
using LinearAlgebra: I, qr
using ThermophysicalDB: ThermophysicalDB

const SOLVED = (:SOLVED, :ALMOST_SOLVED)

function ThermophysicalDB.solve_helmholtz_qp(
    A::AbstractMatrix{Float64},
    b::AbstractVector{Float64},
    C::AbstractMatrix{Float64},
    d::AbstractVector{Float64},
    G::AbstractMatrix{Float64},
    h::AbstractVector{Float64},
)
    # ||A z - b|| = ||R z - Q' b|| + const, with R square: fewer variables and a better scaled problem
    nz = size(A, 2)
    F = qr(A)
    A = Matrix{Float64}(F.R)
    b = (F.Q'*b)[1:nz]
    m = nz
    nc = size(C, 1)
    ng = size(G, 1)
    # variables x = [z; e]
    P = Clarabel.sparse([(nz+1):(nz+m);], [(nz+1):(nz+m);], ones(m), nz + m, nz + m)
    q = zeros(nz + m)
    Aeq = Clarabel.sparse(
        vcat(
            hcat(A, -Matrix{Float64}(I, m, m)),
            hcat(C, zeros(nc, m)),
            hcat(-G, zeros(ng, m)),
        ),
    )
    beq = vcat(b, d, -h)
    cones = Clarabel.SupportedCone[Clarabel.ZeroConeT(m + nc)]
    ng > 0 && push!(cones, Clarabel.NonnegativeConeT(ng))
    settings = Clarabel.Settings(;
        verbose = false,
        max_iter = 400,
        static_regularization_enable = true,
    )
    solver = Clarabel.Solver()
    Clarabel.setup!(solver, P, q, Aeq, beq, cones, settings)
    result = Clarabel.solve!(solver)
    status = Symbol(result.status)
    if status in (:PRIMAL_INFEASIBLE, :ALMOST_PRIMAL_INFEASIBLE)
        throw(
            ArgumentError(
                "the constraints cannot be satisfied together with the fixed coefficients ($(status)); " *
                "relax the margins or free more terms",
            ),
        )
    end
    status in SOLVED ||
        @warn "the QP solver did not reach an optimal solution" status = status
    return Vector{Float64}(result.x[1:nz]), status
end

end # module
