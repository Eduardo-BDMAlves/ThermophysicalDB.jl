# ThermoML files into a database of your own.

"""
    add_thermoml!(db, path; database = nothing, on_conflict = :error, confirm = true, warn = true)
        -> NamedTuple

Read the ThermoML files at `path` (see [`read_thermoml`](@ref)) and add their articles to a
database of your own (`database`, which may be left out when you have only one). Each article
becomes a reference with its experiments and points, as the archive keeps them. When the
database already has a reference with the DOI of an article, `on_conflict` is `:error`
(default), `:merge` (join the experiments to it) or `:skip` (leave that article out). With
`confirm = false` nothing changes and the result says what would be added. `warn` is passed
to [`read_thermoml`](@ref).

Returns `(added, to, references, experiments, points, conflicts)`. The change is kept in
memory until [`save_database`](@ref).

```julia
add_thermoml!(db, "downloads/10.1016_j.jct.2024.107321.xml"; database = "lab")
```
"""
function add_thermoml!(
    db::Database,
    path::AbstractString;
    database::Union{Nothing,AbstractString} = nothing,
    on_conflict::Symbol = :error,
    confirm::Bool = true,
    warn::Bool = true,
)
    on_conflict in MOVE_CONFLICTS ||
        throw(ArgumentError("on_conflict is one of $(join(repr.(MOVE_CONFLICTS), ", "))"))
    dest = writable_member(db, database)
    source = "thermoml"
    ds = read_thermoml(path; source, warn)
    target = member_dataset(dest)
    subs = Tuple{Dataset,Int32}[]   # each article, and the reference it joins (NO_ID: new)
    conflicts = 0
    for r = 1:length(ds.references)
        sub = subset_dataset(
            ds,
            cascade(
                ds;
                drop_references = Int32[i for i = 1:length(ds.references) if i != r],
            ),
        )
        doi = sub.references.doi[1]
        existing = isempty(doi) ? NO_ID : get(target.references.index, doi, NO_ID)
        if existing != NO_ID
            conflicts += 1
            on_conflict === :error && throw(
                ArgumentError(
                    "\"$(dest.name)\" already has the reference with the DOI \"$doi\"; " *
                    "use on_conflict = :merge to join the experiments to it or :skip to leave it",
                ),
            )
            on_conflict === :skip && continue
        end
        push!(subs, (sub, existing))
    end
    counts = (;
        references = count(((_, e),) -> e == NO_ID, subs),
        experiments = sum(((s, _),) -> length(s.experiments), subs; init = 0),
        points = sum(((s, _),) -> length(s), subs; init = 0),
    )
    plan = (; to = dest.name, counts..., conflicts)
    (confirm && !isempty(subs)) || return (; added = false, plan...)
    grown = copy_dataset(target)
    for (sub, existing) in subs
        append_subset!(grown, sub; into = existing, rename = source => dest.name)
    end
    detail = "files=$(path) references=$(counts.references) experiments=$(counts.experiments) points=$(counts.points)"
    replace_dataset!(db, dest, grown, "thermoml_added", detail)
    return (; added = true, plan...)
end
