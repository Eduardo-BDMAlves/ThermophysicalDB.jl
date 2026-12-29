# The start of a fit from parcels of the data. A few small parcels of the training points, each with points of every
# group, are fitted from starts far from one another; all the points choose the best results, which take a few
# iterations with all of them, and the best one is where the fit starts. A parcel costs a small share of one iteration of the whole
# fit, so this looks at several valleys of the loss for about the time of a short fit.
#
# The scheme of concentrating many small subsets and going on with the best few is that of FAST-LTS (P. J. Rousseeuw,
# K. Van Driessen, "Computing LTS Regression for Large Data Sets", Data Min. Knowl. Discov. 12 (2006) 29-45,
# https://doi.org/10.1007/s10618-005-0024-4); the choice of a model by all the points is also that of RANSAC (M. A.
# Fischler, R. C. Bolles, Commun. ACM 24 (1981) 381-395, https://doi.org/10.1145/358669.358692).

# The points of a parcel: this many, or this many for each free parameter when that is more.
const PARCEL_POINTS = 20
const PARCEL_POINTS_EACH = 5
# The parcels of a fit by default.
const PARCEL_COUNT = 8
# The iterations in a parcel, how many results go on, and their iterations with all the points.
const PARCEL_ITERATIONS = 30
const PARCEL_FINALISTS = 3
const PARCEL_POLISH = 4
# The starts are this share of the box of the parameters around the start of the problem.
const PARCEL_BOX = 0.25
# With fewer points than this for each point of the parcels, the whole fit is as fast as they are.
const PARCEL_LEAST = 2

parcel_size(n::Int) = max(PARCEL_POINTS, PARCEL_POINTS_EACH * n)

# How many points each group gives to a parcel of `n`: the groups take turns, and each gives one at least.
function parcel_quotas(sizes::Vector{Int}, n::Int)
    quotas = zeros(Int, length(sizes))
    left = min(max(n, count(>(0), sizes)), sum(sizes))
    while left > 0
        for k in eachindex(sizes)
            (left > 0 && quotas[k] < sizes[k]) || continue
            quotas[k] += 1
            left -= 1
        end
    end
    return quotas
end

# `q` of the rows `rows` of a group: one of each stretch of the first condition (the temperature of most
# groups), at a place that changes with the parcel `k`.
function parcel_rows(g::FitGroup, rows, q::Int, k::Int)
    sorted = collect(Int, rows)
    isempty(g.conditions) || sort!(sorted; by = i -> g.conditions[1][i])
    m = length(sorted)
    return map(1:q) do j
        first_, last_ = (j - 1) * m ÷ q + 1, j * m ÷ q
        u = radical_inverse(k * q + j, 2)
        sorted[first_+floor(Int, u*(last_-first_+1))]
    end
end

taken(v::Vector, rows) = isempty(v) ? v : v[rows]

# The problem with the points of the parcel `k` alone, all of them for the training.
function parcel_problem(p::FitProblem, subset::Symbol, n::Int, k::Int)
    groups = p.data.groups
    quotas = parcel_quotas([length(subset_range(g, subset)) for g in groups], n)
    kept = findall(>(0), quotas)
    parcel = map(kept) do i
        g, q = groups[i], quotas[i]
        rows = parcel_rows(g, subset_range(g, subset), q, k)
        with_fields(
            g;
            conditions = map(c -> c[rows], g.conditions),
            y = g.y[rows],
            reference = g.reference[rows],
            ranges = (1:q, (q+1):q, (q+1):q),
            weights = taken(g.weights, rows),
            uncertainty = taken(g.uncertainty, rows),
            density = taken(g.density, rows),
        )
    end
    return FitProblem(
        with_fields(p.data; groups = parcel),
        p.build,
        p.space,
        p.loss,
        p.deviation,
        p.penalty,
        taken(p.balance, kept),
        p.lagrangian,
    )
end

# The start of the parcel `k`: that of the problem for the first one, then points spread around it.
function parcel_start(θ0::Vector{Float64}, lo, hi, k::Int)
    k == 1 && return copy(θ0)
    return map(eachindex(θ0)) do j
        u = radical_inverse(k, HALTON_PRIMES[j]) - 0.5
        clamp(θ0[j] + 2 * PARCEL_BOX * u * (hi[j] - lo[j]), lo[j], hi[j])
    end
end

# The number of parcels of a fit: those of the user, or none where they do not help (one parameter, no derivatives, few
# points, groups that count by their number of points, whose balance a parcel would change).
function parcel_count(parcels, problem::FitProblem, subset::Symbol, hint::Symbol)
    n = nfree(problem.space)
    possible = 2 <= n <= length(HALTON_PRIMES) && hint === :forward && problem.data.mean
    parcels isa Integer && return possible ? Int(parcels) : 0
    enough = PARCEL_LEAST * PARCEL_COUNT * parcel_size(n)
    return possible && npoints(problem.data, subset) >= enough ? PARCEL_COUNT : 0
end

# Levenberg-Marquardt alone on `problem` from `θ0`: the best parameters and their loss.
function short_fit(s::RobustSearch, problem::FitProblem, θ0, subset::Symbol, maxiters::Int)
    inner = GuardedLoss(problem, s.loss.scale, subset, θ0)
    recorder = Recorder(
        problem,
        nothing,
        s.loss.scale,
        :none,
        false,
        nothing,
        1,
        FitMonitor(StopRules(; maxiters)),
        inner.memo,
    )
    stage = LevenbergMarquardtStage()
    search = RobustSearch(
        inner,
        s.lower,
        s.upper,
        s.hint,
        s.noisy,
        s.ad,
        recorder,
        ChainStage[stage],
        maxiters,
        empty(s.stages),
        false,
        -1,
        copy(θ0),
        nothing,
    )
    inner(θ0 ./ s.loss.scale)
    run_stage!(search, stage; maxiters)
    return (; θ = copy(inner.θ), loss = inner.best)
end

# The start of the fit from `count` parcels, as one stage of the search. The start of the problem stays when no
# parcel leads to a lower loss.
function start_from_parcels!(s::RobustSearch, θ0::Vector{Float64}, lo, hi, count::Int)
    g = s.loss
    before, lost = g.best, unsolved_points(g, θ0)
    n = parcel_size(length(θ0))
    # (apart from the loss of the search, which takes a result only when it does not lose points)
    trial = GuardedLoss(g.problem, g.scale, g.subset, θ0; g.memo)
    found = map(1:count) do k
        small = parcel_problem(g.problem, g.subset, n, k)
        θ =
            short_fit(s, small, parcel_start(θ0, lo, hi, k), :train, PARCEL_ITERATIONS).θ
        # all the points judge the result
        (; θ, loss = trial(θ ./ g.scale))
    end
    sort!(found; by = f -> isfinite(f.loss) ? f.loss : Inf)
    log_note(
        s.log,
        "$count parcels of $n points: with all the points their losses are $(join((short(f.loss) for f in found), ", ")); the best go on",
    )
    for f in Iterators.take(found, PARCEL_FINALISTS)
        finalist = short_fit(s, g.problem, f.θ, g.subset, PARCEL_POLISH)
        improves(g.best, finalist.loss) || continue
        unsolved_points(g, finalist.θ) <= lost && note!(g, finalist.θ, finalist.loss)
    end
    s.lost = -1
    push_stage!(
        s,
        (;
            method = :parcels,
            before,
            loss = g.best,
            evaluations = trial.evaluations,
            status = improves(before, g.best) ? :improved : :confirmed,
            message = "",
        ),
    )
    return nothing
end
