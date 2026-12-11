@testitem "Helmholtz constraints: critical point, stability, Maxwell row and the constrained step" tags =
    [:fit] begin
    using LinearAlgebra
    using ThermophysicalDB

    terms = HelmholtzTerms(;
        n = [0.8, -1.2, 0.3, 0.2],
        t = [0.25, 1.0, 2.0, 0.5],
        d = [1.0, 1.0, 2.0, 3.0],
        l = [1.0],
        g = [1.0],
        eta = [1.0],
        beta = [1.0],
        gamma = [1.0],
        epsilon = [1.0],
    )
    N = length(terms)

    # critical-point rows are linear in n and reproduce the closed form from the unit derivatives
    cp = critical_point_constraints(terms, 1.0, 1.0; pressure = 0.3)
    @test size(cp.rows) == (3, N)
    k = 2
    u = unit_derivatives(terms, k, 1.0, 1.0)
    @test cp.rows[1, k] ≈ 2u[2] + u[4]
    @test cp.rhs ≈ [-1.0, 0.0, -0.7]

    # a constrained solve satisfies the equalities exactly (null space) and leaves the free ones alone
    J = randn(40, N)
    r = randn(40)
    w = ones(40)
    n0 = zeros(N)
    step = helmholtz_step(J, r, w, n0; equalities = cp)
    @test norm(cp.rows * step.delta_n - cp.rhs) < 1.0e-8
    # exact equalities (null space) agree with the weighted rows and a dependent row is tolerated
    pen = helmholtz_step(J, r, w, n0; equalities = cp, equality_method = :penalty)
    @test step.delta_n ≈ pen.delta_n rtol = 1.0e-4 atol = 1.0e-8
    dup = LinearConstraints(vcat(cp.rows, cp.rows[1:1, :]), vcat(cp.rhs, cp.rhs[1]))
    sdup = helmholtz_step(J, r, w, n0; equalities = dup)
    @test sdup.status == :solved
    @test sdup.delta_n ≈ step.delta_n rtol = 1.0e-6 atol = 1.0e-9
    bad = LinearConstraints(vcat(cp.rows, cp.rows[1:1, :]), vcat(cp.rhs, cp.rhs[1] + 1.0))
    @test helmholtz_step(J, r, w, n0; equalities = bad).status == :inconsistent_equalities
    @test_throws ArgumentError helmholtz_step(J, r, w, n0; equality_method = :other)
    fixed = helmholtz_step(J, r, w, n0; free = [true, false, true, true])
    @test fixed.delta_n[2] == 0

    # inequalities: the interior-point method respects them
    ineq = stability_constraints(terms, [0.5, 1.5], [1.2, 1.1]; margin = 0.1)
    qp = helmholtz_step(J, r, w, n0; inequalities = ineq)
    @test qp.status in (:solved, :maxiter)
    @test all(ineq.rows * qp.delta_n .- ineq.rhs .>= -1.0e-6)

    # an inactive inequality gives the unconstrained solution; an active one costs fit but is respected
    free_step = helmholtz_step(J, r, w, n0)
    loose = LinearConstraints(ones(1, N), [-1.0e6])
    @test helmholtz_step(J, r, w, n0; inequalities = loose).delta_n ≈ free_step.delta_n rtol =
        1.0e-5
    active =
        LinearConstraints(reshape([1.0; zeros(N - 1)], 1, N), [free_step.delta_n[1] + 1.0])
    tight = helmholtz_step(J, r, w, n0; inequalities = active)
    @test tight.delta_n[1] >= free_step.delta_n[1] + 1.0 - 1.0e-6
    @test tight.sse_after >= free_step.sse_after

    # the Maxwell row equals the finite difference of the Gibbs energy balance
    Ul = zeros(6, N)
    Uv = zeros(6, N)
    unit_matrix!(Ul, terms, 2.5, 0.9)
    unit_matrix!(Uv, terms, 0.1, 0.9)
    row = zeros(N)
    val = maxwell_row!(row, Ul, Uv, 2.5, 0.1, terms)
    @test val ≈ log(25) + dot(row, terms.n)

    @test_throws DimensionMismatch LinearConstraints(ones(2, 3), ones(3))
end
