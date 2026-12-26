# Repeated points between databases. The same measurement can be in two databases (the archive and
# the literature points of the user, say); `points(db; duplicate = false)` leaves out the copy of the
# database with the lower priority. Two points are the same when they come from the same work and
# agree in the conditions and the value (see `DuplicateRules`). A work is told by its DOI, or by its
# first author and year (and the title, when both have one): with no information on where a point
# comes from, two points are never taken for the same, however close they are. Inside one database
# (the archive too) a series that its first author published again in a later work, under another
# DOI, is also a repeat: the points of the later work are left out. No database is ever changed.

function surname_of(author::AbstractString)
    s = strip(author)
    isempty(s) && return ""
    s = occursin(',', s) ? first(split(s, ',')) : last(split(s))
    return normalize_name(s)
end

# The key of reference `r`, made once (see `WorkKeys`).
function work_key(ds::Dataset, r::Integer)
    cache = ds.references.works
    lock(cache.lock)
    try
        n = length(ds.references)
        length(cache.keys) > n && empty!(cache.keys)
        while length(cache.keys) < n
            push!(cache.keys, nothing)
        end
        key = cache.keys[r]
        if key === nothing
            key = compute_work_key(ds, r)
            cache.keys[r] = key
        end
        return key
    finally
        unlock(cache.lock)
    end
end

function compute_work_key(ds::Dataset, r::Integer)
    rf = ds.references
    doi = lowercase(strip(rf.doi[r]))
    authors = rf.authors[r]
    first_author = isempty(authors) ? "" : String(strip(first(authors)))
    year = Int(rf.year[r])
    label =
        !isempty(strip(rf.doi[r])) ? String(strip(rf.doi[r])) :
        isempty(first_author) ? "" :
        first(split(first_author, ',')) * (year > 0 ? " $year" : "")
    return WorkKey(doi, surname_of(first_author), year, normalize_name(rf.title[r]), label)
end

# Two titles are the same when one contains the other (a subtitle or a short form is still the same).
function titles_agree(a::AbstractString, b::AbstractString)
    (isempty(a) || isempty(b)) && return true
    return occursin(a, b) || occursin(b, a)
end

# Two DOIs decide by themselves; without one of them it takes the first author, the year, and the
# titles when both have one. No author or no year: not the same work.
function same_work(a::WorkKey, b::WorkKey)
    !isempty(a.doi) && !isempty(b.doi) && return a.doi == b.doi
    (isempty(a.surname) || isempty(b.surname) || a.year == 0 || b.year == 0) && return false
    (a.surname == b.surname && a.year == b.year) || return false
    return titles_agree(a.title, b.title)
end

# ----------------------------------------------------------------------------------
# One point, with what is compared, in the numbers of all the databases
# ----------------------------------------------------------------------------------

struct Point
    part::Int32                    # the position of its database in the selection (priority order)
    experiment::Int32              # the points of one experiment are never repeats of each other
    row::Int32
    comp::NTuple{3,Int32}          # global compounds, in ascending order, 0 when absent
    prop::Int32                    # global property
    temperature::Float64
    pressure::Float64
    value::Float64
    amount::NTuple{3,Float64}      # in the order of `comp`
    kind::NTuple{3,Int32}          # the scale of each amount, in the order of `comp`
end

struct ExperimentInfo
    comp::NTuple{3,Int32}
    order::NTuple{3,Int8}          # position of each sorted compound among the components
    kind::NTuple{3,Int32}
    ncomp::Int
end

function experiment_info(
    ds::Dataset,
    reg::Registry,
    m::Integer,
    e::Integer,
    kinds::Dict{String,Int32},
)
    ex = ds.experiments
    n = Int(ex.ncomp[e])
    global_ids = ntuple(i -> i <= n ? reg.compound[m][ex.components[i][e]] : Int32(0), 3)
    order = sortperm(collect(global_ids[1:n]))
    comp = ntuple(i -> i <= n ? global_ids[order[i]] : Int32(0), 3)
    kind_of(i) = begin
        id = ex.kinds[i][e]
        id == NO_ID && return Int32(0)
        get!(kinds, ds.kinds.strings[id], Int32(length(kinds) + 1))
    end
    kind = ntuple(i -> i <= n ? kind_of(order[i]) : Int32(0), 3)
    return ExperimentInfo(comp, ntuple(i -> i <= n ? Int8(order[i]) : Int8(0), 3), kind, n)
end

# ----------------------------------------------------------------------------------
# Comparing two points
# ----------------------------------------------------------------------------------

# A little room for the rounding of the subtraction: 293.15 and 293.25 are 0.1 K apart.
within(a::Float64, b::Float64, tol::Float64) =
    abs(a - b) <= tol + 8 * eps(max(abs(a), abs(b)))
relative_within(a::Float64, b::Float64, tol::Float64) =
    abs(a - b) <= tol * max(abs(a), abs(b))

# `:duplicate`, `:conflict` or `nothing`, and the criteria that were left out because a side did not
# have them. The temperature of both is given and within the tolerance (the caller checks it).
function compare_points(a::Point, b::Point, n::Int, rules::DuplicateRules)
    value_close = relative_within(a.value, b.value, rules.value)
    ignored = 0x00
    pressure_close = true
    if isnan(a.pressure) || isnan(b.pressure)
        ignored |= 0x01
    else
        pressure_close = within(a.pressure, b.pressure, rules.pressure)
    end
    composition_close = true
    composition_exact = true
    composition_known = true
    for c = 1:n
        x, y = a.amount[c], b.amount[c]
        if isnan(x) || isnan(y)
            composition_exact &= isnan(x) && isnan(y)
            (isnan(x) && isnan(y)) || (ignored |= 0x02)
            continue
        end
        if a.kind[c] != b.kind[c]
            # Two scales cannot be compared without converting: not comparable, both are kept.
            composition_known = false
            break
        end
        composition_close &= relative_within(x, y, rules.composition)
        composition_exact &= x == y
    end
    composition_known || return (nothing, ignored)
    if value_close && pressure_close && composition_close
        return (:duplicate, ignored)
    end
    # Same temperature, pressure and composition (exactly) and a different value.
    if !value_close &&
       a.temperature == b.temperature &&
       isequal(a.pressure, b.pressure) &&
       composition_exact
        return (:conflict, ignored)
    end
    return (nothing, ignored)
end

function ignored_text(bits::UInt8)
    parts = String[]
    bits & 0x01 != 0 && push!(parts, "pressure")
    bits & 0x02 != 0 && push!(parts, "composition")
    return join(parts, ", ")
end

# ----------------------------------------------------------------------------------
# Series published again by the same first author, inside one dataset
# ----------------------------------------------------------------------------------

# What the points of experiment `e` have in common, in the numbers of its own dataset (local compounds,
# properties and scales: the comparison stays inside the dataset).
function local_experiment(ex::ExperimentTable, e::Integer)
    n = Int(ex.ncomp[e])
    ids = ntuple(i -> i <= n ? Int32(ex.components[i][e]) : typemax(Int32), 3)
    order = sorted_positions(ids)       # the absent ones (typemax) go last
    comp = ntuple(i -> i <= n ? ids[order[i]] : Int32(0), 3)
    kind_of(i) = (id = ex.kinds[i][e]; id == NO_ID ? Int32(0) : Int32(id))
    kind = ntuple(i -> i <= n ? kind_of(order[i]) : Int32(0), 3)
    return ExperimentInfo(comp, order, kind, n)
end

# The stable order of three numbers, without an allocation.
function sorted_positions(x::NTuple{3,Int32})
    i, j, k = Int8(1), Int8(2), Int8(3)
    x[j] < x[i] && ((i, j) = (j, i))
    x[k] < x[j] && ((j, k) = (k, j))
    x[j] < x[i] && ((i, j) = (j, i))
    return (i, j, k)
end

# The point at row `r` of experiment `e`, whose description is `info`.
function local_point(m::MeasurementTable, info::ExperimentInfo, e::Integer, r::Integer)
    amount = ntuple(i -> i <= info.ncomp ? m.composition[info.order[i]][r] : NaN, 3)
    return Point(
        1,
        Int32(e),
        Int32(r),
        info.comp,
        Int32(m.property[r]),
        m.temperature[r],
        m.pressure[r],
        m.value[r],
        amount,
        info.kind,
    )
end

# The order in which the works of one author were published: the year (a work without one goes
# last), then the order in which the references were added.
publication_order(key::WorkKey, ref::Integer) =
    (key.year > 0 ? key.year : typemax(Int), ref)

"""
    find_republished(ds, rules) -> (kept, dropped, ignored)

The points of `ds` that repeat a point of an earlier work of the same first author, as pairs of rows
(see `RepublishedSeries`). The experiments are put together by the surname of the first author of
their reference and by their compounds, so only the experiments of one author on one system are
compared; two experiments are a series published again when they are of different works and share
at least `rules.republished` points (of the later one) that are the same by the tolerances of
`rules`. Each pair is in the order of publication.
"""
function find_republished(ds::Dataset, rules::DuplicateRules)
    kept, dropped, ignored = Int32[], Int32[], UInt8[]
    rules.republished > 0 || return (kept, dropped, ignored)
    m, ex = ds.measurements, ds.experiments
    nexp = length(ex.reference)
    nrows = length(m)
    # The rows of each experiment, without copying the table (rows of an experiment need not be
    # contiguous): a counting sort by experiment.
    start = zeros(Int, nexp + 1)
    for r = 1:nrows
        start[Int(m.experiment[r])+1] += 1
    end
    for e = 1:nexp
        start[e+1] += start[e]
    end
    rows = Vector{Int32}(undef, nrows)
    fill_at = copy(start)
    for r = 1:nrows
        e = Int(m.experiment[r])
        fill_at[e] += 1
        rows[fill_at[e]] = Int32(r)
    end
    rows_of(e) = view(rows, (start[e]+1):start[e+1])

    # The key of the work of each reference, read many times below.
    keys = [work_key(ds, ref) for ref = 1:length(ds.references)]
    # The experiments of each author and system.
    groups = Dict{Tuple{String,NTuple{3,Int32}},Vector{Int32}}()
    for e = 1:nexp
        start[e+1] == start[e] && continue
        key = keys[ex.reference[e]]
        isempty(key.surname) && continue
        comp = local_experiment(ex, e).comp
        push!(get!(Vector{Int32}, groups, (key.surname, comp)), Int32(e))
    end

    pts = Point[]
    shared = Dict{Tuple{Int32,Int32},Vector{Tuple{Int32,Int32,UInt8}}}()
    for (_, es) in groups
        length(es) < 2 && continue
        refs = unique(ex.reference[e] for e in es)
        length(refs) < 2 && continue
        empty!(pts)
        for e in es
            info = local_experiment(ex, e)
            for r in rows_of(e)
                isnan(m.temperature[r]) || push!(pts, local_point(m, info, e, r))
            end
        end
        length(pts) < 2 && continue        # a point without temperature is never compared
        sort!(pts; by = p -> (p.prop, p.temperature))
        ncomp = count(!=(0), pts[1].comp)
        empty!(shared)
        n = length(pts)
        for i = 1:n
            pa = pts[i]
            ra = ex.reference[pa.experiment]
            ka = keys[ra]
            for j = (i+1):n
                pb = pts[j]
                pb.prop == pa.prop || break
                pb.temperature - pa.temperature >
                rules.temperature + 8 * eps(pb.temperature) && break
                rb = ex.reference[pb.experiment]
                ra == rb && continue
                kb = keys[rb]
                same_work(ka, kb) && continue
                kind, bits = compare_points(pa, pb, ncomp, rules)
                kind === :duplicate || continue
                first_pt, other =
                    publication_order(ka, ra) < publication_order(kb, rb) ? (pa, pb) :
                    (pb, pa)
                push!(
                    get!(
                        Vector{Tuple{Int32,Int32,UInt8}},
                        shared,
                        (first_pt.experiment, other.experiment),
                    ),
                    (first_pt.row, other.row, bits),
                )
            end
        end
        for (_, list) in shared
            # A series, not a point: enough distinct points of the later experiment.
            length(unique(t[2] for t in list)) >= rules.republished || continue
            for (a, b, bits) in list
                push!(kept, a)
                push!(dropped, b)
                push!(ignored, bits)
            end
        end
    end
    # In the order of the dropped rows, the earliest kept one first: the same result whatever the
    # order of the dictionaries.
    order = sortperm(collect(zip(dropped, kept)))
    return (kept[order], dropped[order], ignored[order])
end

republished_key(rules::DuplicateRules) = (
    rules.temperature,
    rules.pressure,
    rules.value,
    rules.composition,
    Float64(rules.republished),
)

# The series published again of `ds` (`find_republished`), found once for each state of the dataset
# and kept (see `RepublishedSeries`).
function republished_rows(ds::Dataset, rules::DuplicateRules)
    works = ds.references.works
    cache = works.series
    lock(works.lock)
    try
        nrows = length(ds.measurements)
        modified = getfield(ds, :stamps).modified
        key = republished_key(rules)
        if !(cache.rows == nrows && cache.modified == modified && cache.rules == key)
            kept, dropped, ignored = find_republished(ds, rules)
            cache.kept, cache.dropped, cache.ignored = kept, dropped, ignored
            cache.rows, cache.modified, cache.rules = nrows, modified, key
        end
        return (cache.kept, cache.dropped, cache.ignored)
    finally
        unlock(works.lock)
    end
end

# One pair of a report: row `r1` of `ds1` (database `name1`), the one that is kept, and row `r2`.
function push_pair!(
    report::DuplicateReport,
    kind::Symbol,
    work::AbstractString,
    how::Symbol,
    property::AbstractString,
    name1::AbstractString,
    ds1::Dataset,
    r1::Integer,
    name2::AbstractString,
    ds2::Dataset,
    r2::Integer,
    bits::UInt8,
)
    m1, m2 = ds1.measurements, ds2.measurements
    push!(report.kind, kind)
    push!(report.work, work)
    push!(report.how, how)
    push!(report.property, property)
    push!(report.compounds, compound_label(ds1, m1.experiment[r1]))
    push!(report.database, name1)
    push!(report.row, r1)
    push!(report.value, m1.value[r1])
    push!(report.temperature, m1.temperature[r1])
    push!(report.pressure, m1.pressure[r1])
    push!(report.other_database, name2)
    push!(report.other_row, r2)
    push!(report.other_value, m2.value[r2])
    push!(report.other_temperature, m2.temperature[r2])
    push!(report.other_pressure, m2.pressure[r2])
    push!(report.ignored, ignored_text(bits))
    return report
end

function property_text(reg::Registry, global_property::Integer)
    prop = reg.property_keys[global_property]
    return isempty(prop[2]) ? prop[1] : prop[1] * ", " * prop[2]
end

# The series published again inside each part of a selection: a pair counts when both of its
# points are selected (the later copy is kept when the earlier one is not in the selection).
function add_republished!(
    report::DuplicateReport,
    removed::Vector{Set{Int32}},
    db::Database,
    index::AbstractVector{<:Integer},
    parts::AbstractVector{DataView},
    rules::DuplicateRules,
)
    rules.republished > 0 || return 0
    reg = db.registry
    found = 0
    for (p, view) in enumerate(parts)
        isempty(view.rows) && continue
        ds = view.dataset
        kept, dropped, ignored = republished_rows(ds, rules)
        isempty(kept) && continue
        m, ex = ds.measurements, ds.experiments
        selected = falses(length(m))
        selected[view.rows] .= true
        name = db.members[index[p]].name
        for k in eachindex(kept)
            a, b = kept[k], dropped[k]
            (selected[a] && selected[b]) || continue
            b in removed[p] && continue
            push!(removed[p], b)
            found += 1
            work =
                work_key(ds, ex.reference[m.experiment[a]]).label *
                " / " *
                work_key(ds, ex.reference[m.experiment[b]]).label
            prop = property_text(reg, reg.property[index[p]][Int(m.property[a])])
            push_pair!(
                report,
                :duplicate,
                work,
                :republished,
                prop,
                name,
                ds,
                a,
                name,
                ds,
                b,
                ignored[k],
            )
        end
    end
    return found
end

# ----------------------------------------------------------------------------------
# The search
# ----------------------------------------------------------------------------------

function compound_label(ds::Dataset, e::Integer)
    ex = ds.experiments
    names = String[]
    for i = 1:Int(ex.ncomp[e])
        c = ex.components[i][e]
        push!(
            names,
            isempty(ds.compounds.names[c]) ? ds.compounds.key[c] :
            first(ds.compounds.names[c]),
        )
    end
    return join(names, " + ")
end

# Union-find over the references that are selected, to put the ones of one work together.
function find_root!(parent::Vector{Int}, i::Int)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

function union!(parent::Vector{Int}, i::Int, j::Int)
    a, b = find_root!(parent, i), find_root!(parent, j)
    a == b || (parent[max(a, b)] = min(a, b))
    return nothing
end

"""
    find_repeats(db, index, parts, rules) -> (report, removed)

The pairs of repeated points and conflicts between the `parts` of a selection (a `DataView` of each
database of `index`, in the order of priority), and for each part the rows that are repeated of a
database that wins. Only the references that are in two parts are looked at, and only their points.
"""
function find_repeats(
    db::Database,
    index::AbstractVector{<:Integer},
    parts::AbstractVector{DataView},
    rules::DuplicateRules,
)
    np = length(parts)
    removed = [Set{Int32}() for _ = 1:np]
    report = DuplicateReport(rules)
    reg = db.registry
    # Inside each database, the archive too: the series that their first author published again.
    add_republished!(report, removed, db, index, parts, rules)
    republished = [copy(s) for s in removed]
    # The archive is curated and never holds the same work twice; the databases of the user can
    # (the same file imported again), so their experiments are also compared with each other.
    inside = [db.members[i].kind !== :thermoml for i in index]
    (np < 2 && !any(inside)) && return (report, removed)

    # The references that the selected points belong to, with what tells them apart.
    entries = Tuple{Int,Int32,WorkKey}[]    # (part, reference, key)
    slot = [Dict{Int32,Int}() for _ = 1:np]
    for (p, view) in enumerate(parts)
        ds = view.dataset
        m, ex = ds.measurements, ds.experiments
        seen = falses(length(ds.references))
        for r in view.rows
            seen[ex.reference[m.experiment[r]]] = true
        end
        for ref in findall(seen)
            push!(entries, (p, Int32(ref), work_key(ds, ref)))
            slot[p][Int32(ref)] = length(entries)
        end
    end

    # Put the references of one work together: the same DOI, or the same author and year when one
    # of them has no DOI. References of the same database are never put together by a pair.
    parent = collect(1:length(entries))
    by_doi = Dict{String,Vector{Int}}()
    by_author = Dict{Tuple{String,Int},Vector{Int}}()
    for (i, (_, _, key)) in enumerate(entries)
        isempty(key.doi) || push!(get!(Vector{Int}, by_doi, key.doi), i)
        if !isempty(key.surname) && key.year > 0
            push!(get!(Vector{Int}, by_author, (key.surname, key.year)), i)
        end
    end
    for list in values(by_doi), a = 1:length(list), b = (a+1):length(list)
        p, q = entries[list[a]][1], entries[list[b]][1]
        (p != q || inside[p]) && union!(parent, list[a], list[b])
    end
    for list in values(by_author), a = 1:length(list), b = (a+1):length(list)
        i, j = list[a], list[b]
        entries[i][1] == entries[j][1] && !inside[entries[i][1]] && continue
        same_work(entries[i][3], entries[j][3]) && union!(parent, i, j)
    end
    # A reference entered twice with nothing that tells the work (no DOI, no author) is the same
    # one when every field is the same.
    by_record = Dict{Tuple{Int,Tuple},Int}()
    for (i, (p, ref, _)) in enumerate(entries)
        inside[p] || continue
        rf = view_references(parts[p])
        record = (
            lowercase(strip(rf.doi[ref])),
            normalize_name(rf.title[ref]),
            normalize_name(rf.journal[ref]),
            Int(rf.year[ref]),
            strip(rf.volume[ref]),
            strip(rf.pages[ref]),
            [normalize_name(a) for a in rf.authors[ref]],
        )
        first_one = get!(by_record, (p, record), i)
        first_one == i || union!(parent, first_one, i)
    end
    group_parts = Dict{Int,Set{Int}}()
    for (i, (p, _, _)) in enumerate(entries)
        push!(get!(Set{Int}, group_parts, find_root!(parent, i)), p)
    end
    shared =
        Set(root for (root, ps) in group_parts if length(ps) > 1 || any(p -> inside[p], ps))
    isempty(shared) && return (report, removed)
    group_id = Dict(root => g for (g, root) in enumerate(sort!(collect(shared))))
    ngroups = length(group_id)

    # The points of those works, with what is compared.
    kinds = Dict{String,Int32}()
    groups = [Point[] for _ = 1:ngroups]
    how = fill(:doi, ngroups)
    label = fill("", ngroups)
    for (i, (_, _, key)) in enumerate(entries)
        g = get(group_id, find_root!(parent, i), 0)
        g == 0 && continue
        isempty(key.doi) && (how[g] = :authors)
        isempty(label[g]) && (label[g] = key.label)
    end
    skipped = 0
    for (p, view) in enumerate(parts)
        ds = view.dataset
        m, ex = ds.measurements, ds.experiments
        mi = index[p]
        infos = Dict{Int32,ExperimentInfo}()
        for r in view.rows
            e = m.experiment[r]
            ref = ex.reference[e]
            i = get(slot[p], ref, 0)
            i == 0 && continue
            g = get(group_id, find_root!(parent, i), 0)
            g == 0 && continue
            if isnan(m.temperature[r])
                skipped += 1
                continue
            end
            info = get!(infos, e) do
                experiment_info(ds, reg, mi, e, kinds)
            end
            amount =
                ntuple(c -> c <= info.ncomp ? m.composition[Int(info.order[c])][r] : NaN, 3)
            push!(
                groups[g],
                Point(
                    p,
                    e,
                    r,
                    info.comp,
                    reg.property[mi][Int(m.property[r])],
                    m.temperature[r],
                    m.pressure[r],
                    m.value[r],
                    amount,
                    info.kind,
                ),
            )
        end
    end

    compared = 0
    names = [db.members[i].name for i in index]
    for g = 1:ngroups
        pts = groups[g]
        sort!(pts; by = x -> (x.comp, x.prop, x.temperature))
        n = length(pts)
        compared += n
        a = 1
        while a <= n
            # The block of one system and property.
            z = a
            while z < n && pts[z+1].comp == pts[a].comp && pts[z+1].prop == pts[a].prop
                z += 1
            end
            ncomp = count(!=(0), pts[a].comp)
            for i = a:z
                pa = pts[i]
                for j = (i+1):z
                    pb = pts[j]
                    pb.temperature - pa.temperature >
                    rules.temperature + 8 * eps(pb.temperature) && break
                    pa.part == pb.part && pa.experiment == pb.experiment && continue
                    kind, ignored = compare_points(pa, pb, ncomp, rules)
                    kind === nothing && continue
                    # The first of the pair is the one of the database that wins; in one database
                    # the first experiment that was added.
                    first_pt, other =
                        (pa.part, pa.experiment) < (pb.part, pb.experiment) ? (pa, pb) :
                        (pb, pa)
                    if kind === :duplicate
                        # Already left out as a series published again: one pair is enough.
                        other.row in republished[other.part] && continue
                        push!(removed[other.part], other.row)
                    end
                    push_pair!(
                        report,
                        kind,
                        label[g],
                        how[g],
                        property_text(reg, first_pt.prop),
                        names[first_pt.part],
                        parts[first_pt.part].dataset,
                        first_pt.row,
                        names[other.part],
                        parts[other.part].dataset,
                        other.row,
                        ignored,
                    )
                end
            end
            a = z + 1
        end
    end
    full = DuplicateReport(
        rules,
        report.kind,
        report.work,
        report.how,
        report.property,
        report.compounds,
        report.database,
        report.row,
        report.value,
        report.temperature,
        report.pressure,
        report.other_database,
        report.other_row,
        report.other_value,
        report.other_temperature,
        report.other_pressure,
        report.ignored,
        ngroups,
        compared,
        skipped,
    )
    return (full, removed)
end

# ----------------------------------------------------------------------------------
# What the user calls
# ----------------------------------------------------------------------------------

view_references(view::DataView) = view.dataset.references

duplicate_rules(::Bool) = DEFAULT_DUPLICATE_RULES
duplicate_rules(rules::DuplicateRules) = rules
function duplicate_rules(x)
    throw(
        ArgumentError(
            "duplicate must be false (leave out the repeated points, the default), true (keep every point) or a DuplicateRules, got $(repr(x))",
        ),
    )
end

# The selection without the points that another database holds too (the one with the higher
# priority is kept), with the report that says which ones they are.
function leave_out_repeats(v::DatabaseView, rules::DuplicateRules)
    report, removed = find_repeats(v.database, v.index, v.parts, rules)
    index, parts = Int[], DataView[]
    for (i, part, gone) in zip(v.index, v.parts, removed)
        rows = isempty(gone) ? part.rows : Int32[r for r in part.rows if r ∉ gone]
        isempty(rows) && continue
        push!(index, i)
        push!(parts, DataView(part.dataset, rows))
    end
    # A selection always has a part, even when nothing is left: the first one, empty.
    if isempty(parts) && !isempty(v.parts)
        push!(index, v.index[1])
        push!(parts, DataView(v.parts[1].dataset, Int32[]))
    end
    return DatabaseView(v.database, index, parts, report)
end

function apply_duplicate(v::DatabaseView, duplicate)
    duplicate === true && return v
    return leave_out_repeats(v, duplicate_rules(duplicate))
end

function report_of(v::DatabaseView, rules)
    rules === nothing && v.repeats !== nothing && return v.repeats
    found, _ = find_repeats(
        v.database,
        v.index,
        v.parts,
        rules === nothing ? DEFAULT_DUPLICATE_RULES : rules,
    )
    return found
end

"""
    duplicates(view; rules = nothing) -> DuplicateReport
    duplicates(db; rules = nothing, kwargs...) -> DuplicateReport

The points of a selection that two databases hold both, as pairs: the point of the database that
wins and the other one. A selection made with `points(db; duplicate = false)` gives the report that
left them out, with the points that are gone; `kwargs` are those of [`points`](@ref).

Two points are the same when

1. they come from the same work: the DOI is the same, or, when one reference has no DOI, the first
   author and the year are (and the titles agree when both have one). When nothing tells where a
   point comes from it is never taken for a repeated one, however close it is to another;
2. they are of the same compounds and property, the temperatures are within `rules.temperature`
   (0.1 K) and the values within `rules.value` (0.1 %);
3. the pressures are within `rules.pressure` (0.01 bar) and the amounts of the components within
   `rules.composition`. **A pressure or an amount that one of the points does not have is not
   compared**: if the temperature and the value agree, the points are the same. When the amounts
   are written in different scales they are not compared and both points are kept.

A point without temperature is never compared. The points of one experiment are never repeats of
each other (a database may measure the same state twice), but the same work entered twice in a
database of yours (the same file imported again) is: the points of the later experiment are the
repeats.

Inside one database, the archive too, a series that its first author published again in another
work (another DOI, a later year) is a repeat: two experiments of the same surname of first author
and the same compounds that share at least `rules.republished` (3) points that are the same by
criteria 2 and 3. The points of the later work are left out (by year, then by the order in which
the works were added); its other points stay. These pairs have `how == :republished` and the two
works in `work` ("earlier / later"); a pair counts only when both of its points are selected, so a
selection of the later work alone keeps all of it. The search runs once for each database and is
kept until its data change. No database is changed. See [`DuplicateRules`](@ref) and
[`conflicts`](@ref).
"""
function duplicates(v::DatabaseView; rules::Union{Nothing,DuplicateRules} = nothing)
    r = report_of(v, rules)
    return select_pairs(r, findall(==(:duplicate), r.kind))
end

duplicates(db::Database; rules::Union{Nothing,DuplicateRules} = nothing, kwargs...) =
    duplicates(points(db; duplicate = true, kwargs...); rules)

"""
    conflicts(view; rules = nothing) -> DuplicateReport
    conflicts(db; rules = nothing, kwargs...) -> DuplicateReport

The points of two databases that come from the same work, with exactly the same temperature,
pressure and composition, and a different value (beyond `rules.value`): the work reports two values
for one state, or two databases disagree on it. Both points are always kept, even with
the default `duplicate = false`: look at them with this report and choose. The points of one
experiment are not compared with each other. See [`duplicates`](@ref) for how a work is told.
"""
function conflicts(v::DatabaseView; rules::Union{Nothing,DuplicateRules} = nothing)
    r = report_of(v, rules)
    return select_pairs(r, findall(==(:conflict), r.kind))
end

conflicts(db::Database; rules::Union{Nothing,DuplicateRules} = nothing, kwargs...) =
    conflicts(points(db; duplicate = true, kwargs...); rules)

# ----------------------------------------------------------------------------------
# The notice of the data that were just added
# ----------------------------------------------------------------------------------

# The references of `ds` that are the reference `ref` entered again: the same work, or every field
# the same (a file without DOI or authors imported twice).
function references_alike(ds::Dataset, ref::Integer)
    rf = ds.references
    key = work_key(ds, ref)
    record(r) = (
        lowercase(strip(rf.doi[r])),
        normalize_name(rf.title[r]),
        normalize_name(rf.journal[r]),
        Int(rf.year[r]),
        strip(rf.volume[r]),
        strip(rf.pages[r]),
        [normalize_name(a) for a in rf.authors[r]],
    )
    mine = record(ref)
    return Int32[
        Int32(r) for r in eachindex(rf.doi) if
        r == ref || record(r) == mine || same_work(key, work_key(ds, r))
    ]
end

# The references of `ds` that are the work `key`.
function references_of_work(ds::Dataset, key::WorkKey)
    found = Int32[]
    rf = ds.references
    for r in eachindex(rf.doi)
        if !isempty(key.doi) && !isempty(rf.doi[r])
            lowercase(strip(rf.doi[r])) == key.doi && push!(found, Int32(r))
        elseif key.year > 0 && rf.year[r] == key.year && same_work(key, work_key(ds, r))
            push!(found, Int32(r))
        end
    end
    return found
end

function rows_of_references(ds::Dataset, refs)
    wanted = falses(length(ds.references))
    wanted[refs] .= true
    m, ex = ds.measurements, ds.experiments
    return Int32[r for r = 1:length(m) if wanted[ex.reference[m.experiment[r]]]]
end

# How to see the points of a work in every database, as text of a call.
function work_filter_text(ds::Dataset, ref::Integer)
    rf = ds.references
    if !isempty(strip(rf.doi[ref]))
        return "doi = \"$(strip(rf.doi[ref]))\""
    end
    author = isempty(rf.authors[ref]) ? "" : first(split(first(rf.authors[ref]), ','))
    return "author = \"$author\", year = $(rf.year[ref])"
end

# After the data of a reference were added to `member`: the same work in the other databases, how
# many of the new points repeat theirs and how to see both. A notice only, nothing is left out.
function notify_repeats(
    db::Database,
    member::Member,
    ref::Integer,
    added::Integer,
    rules::DuplicateRules = DEFAULT_DUPLICATE_RULES,
)
    ds = member_dataset(member)
    key = work_key(ds, ref)
    alike = references_alike(ds, ref)
    mine = rows_of_references(ds, alike)
    isempty(mine) && return nothing
    # The points that were just added are the last ones of the table.
    n = length(ds.measurements)
    fresh = Set(Int32.((n-added+1):n))
    index, parts, where = Int[], DataView[], String[]
    for (i, other) in enumerate(db.members)
        if other === member
            push!(index, i)
            push!(parts, DataView(ds, mine))
            continue
        end
        other_ds = member_dataset(other)
        refs = references_of_work(other_ds, key)
        isempty(refs) && continue
        rows = rows_of_references(other_ds, refs)
        isempty(rows) && continue
        push!(index, i)
        push!(parts, DataView(other_ds, rows))
        push!(where, "\"$(other.name)\" ($(length(rows)) points)")
    end
    report, _ = find_repeats(db, index, parts, rules)
    # How many of the new points are in a repeated pair, whichever side they are on.
    mine_rows = Set{Int32}()
    for k in eachindex(report.kind)
        report.kind[k] === :duplicate || continue
        report.database[k] == member.name &&
            report.row[k] in fresh &&
            push!(mine_rows, report.row[k])
        report.other_database[k] == member.name &&
            report.other_row[k] in fresh &&
            push!(mine_rows, report.other_row[k])
    end
    n_conflicts = count(==(:conflict), report.kind)
    # Only this database: say it when the new points repeat points that were already there.
    if isempty(where)
        isempty(mine_rows) && n_conflicts == 0 && return nothing
        push!(where, "\"$(member.name)\" (earlier points, entered before)")
    end
    filter = work_filter_text(ds, ref)
    work = isempty(key.label) ? "reference $ref" : key.label
    @warn "The data of this work are also in $(join(where, ", ")); nothing was removed or changed" work added_points =
        added repeated_points = length(mine_rows) conflicts = n_conflicts see_both = "points(db; $filter, duplicate = true)" one_copy = "points(db; $filter)" pairs = "duplicates(db; $filter)" disagreements = "conflicts(db; $filter)"
    return nothing
end
