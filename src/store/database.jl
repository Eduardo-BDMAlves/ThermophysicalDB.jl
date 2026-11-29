# What users call: one function that gets them the data.

# (directory, dataset) of the last `database()` call, so asking again in the same session
# is instant and does not touch the network.
const DATABASE_MEMO = Ref{Union{Nothing,Tuple{String,Any}}}(nothing)

"Drop the in-session copy of the database (done after the archive is updated)."
function forget_database!()
    DATABASE_MEMO[] = nothing
    return nothing
end

"""
    database(; update = :notify, reload = false, rebuild = false, dir = thermoml_dir(),
             user_databases = true, compound_library = true) -> Database

The ThermoML database, ready to query with [`points`](@ref).

The first call ever downloads the ThermoML database, parses it and saves a binary cache
next to it, which takes a few minutes. Later sessions only check whether a newer
archive (`update` as in [`ensure_archive`](@ref): `:notify` warns, `:install` upgrades and
keeps the installed archive if the download fails, `:never` stays offline) and then load the
cache, which is much faster than parsing. A changed archive or schema version rebuilds the
cache automatically.

The databases of your own that were saved with [`save_database`](@ref) are opened too (from
`databases`, by default the folder `databases` next to `dir`; their tables are read only when a
query needs them). `user_databases = false` gives the archive alone.

With `compound_library = true` (the default) the compound database ([`compound_database`](@ref)) is
attached: a compound can be named by a synonym, a CAS number, a PubChem CID, an InChI or a SMILES in
[`points`](@ref), [`mixture`](@ref) and [`find_compounds`](@ref) (see [`link_compounds!`](@ref)).
Nothing is read or downloaded for this when `database()` is called: the compound database is
loaded the first time a name has to be understood, and if it cannot be loaded (no cache and no
network) a warning is shown and names are understood the way the dataset spells them.
`compound_library = false` gives the database without it; a compound database of your own can be
given instead (`compound_library = cdb`, attached at once), or a function that returns one
(loaded when it is first needed).

Every call also returns the settings of [`work_defaults`](@ref) to their starting values.

`prefetch_compounds = n` also asks PubChem, once the database is ready, for the `n` most
measured compounds that the compound database lacks (see [`prefetch_compounds!`](@ref); it
needs the network and downloads the compound database if it is not there yet). It is off by
default, and a failure only warns.

Calling `database()` again in the same session returns the same object immediately;
`reload = true` repeats the update check and the load, `rebuild = true` also ignores the
cache and parses the archive again.

```julia
db = database()
points(db; component = "hexane", property = "Thermal conductivity")
```
"""
function database(;
    update::Symbol = :notify,
    reload::Bool = false,
    rebuild::Bool = false,
    dir::AbstractString = thermoml_dir(),
    user_databases::Bool = true,
    databases = joinpath(dirname(dir), "databases"),
    progress::Bool = true,
    prefetch_compounds::Integer = 0,
    compound_library = true,
    fetch = fetch_latest_release,
    download = download_file,
)
    reset_work_defaults!()
    library_key = compound_library isa Bool ? compound_library : objectid(compound_library)
    memo_key = string(dir, '\0', user_databases ? databases : "", '\0', library_key)
    memo = DATABASE_MEMO[]
    if memo !== nothing && !reload && !rebuild && memo[1] == memo_key
        return memo[2]
    end
    manifest = ensure_archive(; update, dir, fetch, download)
    member = if !rebuild && cache_usable(dir, manifest)
        # The dataset is read from the cache file the first time a query needs it.
        Member("thermoml"; kind = :thermoml, path = cache_data_path(dir))
    else
        @info "Building the local database from the ThermoML database (needed once per ThermoML version)"
        ds, _ = build_dataset(archive_path(manifest; dir); progress)
        try
            write_cache(dir, ds, manifest)
        catch err
            err isa InterruptException && rethrow()
            @warn "The database was built but could not be cached; it will be rebuilt next time" reason =
                sprint(showerror, err)
        end
        Member("thermoml"; kind = :thermoml, path = cache_data_path(dir), dataset = ds)
    end
    members = [member]
    user_databases && append!(members, discover_members(databases; taken = [member.name]))
    db = Database(members)
    # The compound database is loaded the first time a name has to be understood, not now.
    attach_library!(db, compound_library, progress)
    prefetch_compounds > 0 &&
        prefetch_missing_compounds(member_dataset(member), prefetch_compounds, progress)
    DATABASE_MEMO[] = (memo_key, db)
    return db
end

# `database(; prefetch_compounds = n)`: ask PubChem for the n most measured compounds that the
# compound database lacks. A failure here must not make the database unusable.
function prefetch_missing_compounds(
    ds::Dataset,
    top::Integer,
    progress::Bool,
    load = () -> compound_database(; progress),
)
    try
        prefetch_compounds!(ds, load(); top = Int(top), progress)
    catch err
        err isa InterruptException && rethrow()
        @warn "The compounds could not be fetched from PubChem; the database is usable without them" reason =
            sprint(showerror, err)
    end
    return nothing
end
