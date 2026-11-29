const MIN_PROGRESS_BYTES = 1_048_576  # do not report progress for tiny files

function progress_printer(label::AbstractString)
    last_bucket = Ref(-1)
    return function (total::Integer, now::Integer)
        total < MIN_PROGRESS_BYTES && return nothing
        bucket = div(div(100 * now, total), 10)
        if bucket != last_bucket[]
            last_bucket[] = bucket
            @info "Downloading $label: $(10 * bucket)%"
        end
        return nothing
    end
end

# Digest of the archive to install: the one NIST publishes next to it. Built-in releases
# carry a copy, used when the digest file cannot be fetched.
function resolve_sha256(release::Release, download)::String
    tmp = tempname()
    try
        download(release.sha256_url, tmp)
        published = parse_sha256(read(tmp, String))
        if release.sha256 !== nothing && published != release.sha256
            @warn "Published SHA-256 differs from the built-in one; using it" version =
                release.version
        end
        return published
    catch err
        err isa InterruptException && rethrow()
        release.sha256 === nothing && rethrow()
        @warn "Could not fetch the SHA-256 digest; using the built-in value" version =
            release.version
        return release.sha256
    finally
        rm(tmp; force = true)
    end
end

"""
    install_release(release; dir = thermoml_dir(), download = download_file,
                    keep_old = false) -> Manifest

Download `release` into `dir`, verify its SHA-256 digest and record it in the manifest.
The archive is first written to a `.part` file and only moved into place after the digest
matches, and the manifest is written last, so an interrupted or corrupted download never
looks like a valid installation. Archives of other versions are deleted afterwards unless
`keep_old = true`. The first installation also logs a short notice on the origin and
conditions of use of the data.

`download(url, dest)` can be replaced, e.g. in tests.
"""
function install_release(
    release::Release;
    dir::AbstractString = thermoml_dir(),
    download = download_file,
    keep_old::Bool = false,
)::Manifest
    mkpath(dir)
    expected = resolve_sha256(release, download)
    final = joinpath(dir, release.archive_name)
    part = final * ".part"
    previous = read_manifest(dir)
    @info "Downloading ThermoML database $(release.version) from NIST"
    manifest = try
        download(release.archive_url, part)
        verify_logged(dir, release.version, part, expected)
        audited(dir, "archive_install", release.version) do
            mv(part, final; force = true)
            manifest = Manifest(
                MANIFEST_FORMAT,
                release.version,
                release.archive_name,
                expected,
                release.archive_url,
                utc_timestamp(),
                Int(filesize(final)),
            )
            write_manifest(dir, manifest)
            return manifest
        end
    finally
        rm(part; force = true)
    end
    # The first download is when the person meets the data: say where they come from and
    # under which conditions they may be used (the same wording as in every export).
    previous === nothing && @info first_download_message()
    if !keep_old && previous !== nothing && previous.archive_name != manifest.archive_name
        rm(joinpath(dir, previous.archive_name); force = true)
    end
    return manifest
end

# The manifest, provided the archive it describes is really there.
function installed_manifest(dir::AbstractString)::Union{Nothing,Manifest}
    manifest = read_manifest(dir)
    manifest === nothing && return nothing
    path = joinpath(dir, manifest.archive_name)
    if !isfile(path) || filesize(path) != manifest.size_bytes
        @warn "Manifest and archive on disk disagree; ignoring the local copy" path
        return nothing
    end
    return manifest
end

# Installs `release`. When that fails because the download did not complete or the file is not
# the one NIST published, and an archive is already installed, the installed one stays in use:
# an instability of the NIST servers must not take away data that works. Returns the manifest in
# use and whether it is the new one. With nothing installed the error is thrown, since there is
# nothing to fall back on; other errors (a full disk, a bug) are thrown too.
function install_or_keep(
    release::Release,
    installed::Union{Nothing,Manifest};
    dir::AbstractString,
    download,
)::Tuple{Manifest,Bool}
    try
        return install_release(release; dir, download), true
    catch err
        installed === nothing && rethrow()
        err isa Union{DownloadError,ChecksumMismatchError} || rethrow()
        @warn(
            "Could not install the newer ThermoML database; the installed one stays in use. " *
            "Run `update_database!()` again later.",
            installed_version = installed.version,
            latest_version = release.version,
            reason = brief_error(err),
        )
        return installed, false
    end
end

"""
    UpdateStatus

Result of [`check_update`](@ref).

# Fields

  - `state`: `:not_installed`, `:up_to_date`, `:update_available` or `:unknown` (the
    remote could not be queried and nothing newer is known).
  - `installed`: the local [`Manifest`](@ref), or `nothing`.
  - `latest`: the most recent [`Release`](@ref) known.
  - `source`: `:remote` if `latest` came from NIST, `:builtin` if NIST was unreachable,
    `:unrecognized` if NIST answered but its record held no archive link we recognise.
  - `reason`: why NIST could not be queried (empty when `source == :remote`).
  - `republished`: `true` when the version is the installed one but the checksum published
    by NIST differs from the one recorded at installation (same name, new content).
"""
struct UpdateStatus
    state::Symbol
    installed::Union{Nothing,Manifest}
    latest::Release
    source::Symbol
    reason::String
    republished::Bool
end

# Set once the person has been told that the NIST record is not recognised.
const UNRECOGNIZED_WARNED = Ref(false)

function warn_unrecognized(reason::AbstractString)
    UNRECOGNIZED_WARNED[] && return nothing
    UNRECOGNIZED_WARNED[] = true
    @warn(
        "NIST answered, but its dataset record holds no ThermoML database link this " *
        "version of the package recognises, so newer archives cannot be detected. The " *
        "local (or built-in) archive is used. Check $ARCHIVE_URL for a newer archive and " *
        "install it with `install_archive!(path)`; please report this at $ISSUES_URL.",
        reason,
    )
    return nothing
end

# The check for updates must never stall: one short attempt, no progress report.
quick_download(url, dest) =
    download_file(url, dest; progress = false, timeout = 10, attempts = 1)

# The downloader used by the check; the default one is replaced by the quick one.
check_downloader(download) = download === download_file ? quick_download : download

# Digest NIST publishes for `release` now, or `nothing` if it cannot be read.
function published_sha256(release::Release, download)::Union{Nothing,String}
    tmp = tempname()
    try
        download(release.sha256_url, tmp)
        return parse_sha256(read(tmp, String))
    catch err
        err isa InterruptException && rethrow()
        @debug "Could not read the published SHA-256" url = release.sha256_url exception =
            err
        return nothing
    finally
        rm(tmp; force = true)
    end
end

"""
    check_update(; dir = thermoml_dir()) -> UpdateStatus

Compare the local archive with the latest one published by NIST. Never throws because of
network problems: when NIST cannot be reached the built-in release list is used and
`source` is `:builtin`. When NIST answers but its record holds no archive link we
recognise, `source` is `:unrecognized` and a warning is logged, once per session.

An archive republished under the same name counts as an update: when the version is the
installed one but the `.sha256` published by NIST differs from the digest recorded at
installation, the state is `:update_available` and `republished` is `true`.
"""
function check_update(;
    dir::AbstractString = thermoml_dir(),
    fetch = fetch_latest_release,
    download = quick_download,
)
    installed = installed_manifest(dir)
    found = try
        (fetch()::Release, :remote, "")
    catch err
        err isa InterruptException && rethrow()
        kind = err isa NoReleaseError && err.reached ? :unrecognized : :builtin
        (builtin_latest()::Release, kind, sprint(showerror, err))
    end
    latest::Release, source::Symbol, reason::String = found
    source === :unrecognized && warn_unrecognized(reason)
    republished = false
    state = if installed === nothing
        :not_installed
    elseif latest.version > installed.version
        :update_available
    elseif source === :remote
        if latest.version == installed.version
            published = published_sha256(latest, download)
            republished = published !== nothing && published != installed.sha256
        end
        republished ? :update_available : :up_to_date
    else
        :unknown
    end
    return UpdateStatus(state, installed, latest, source, reason, republished)
end

"""
    ensure_archive(; update = :notify, dir = thermoml_dir()) -> Manifest

Make sure a verified ThermoML database is available locally and return its manifest (see
[`archive_path`](@ref) for the file). If nothing is installed, the latest archive is
downloaded. Otherwise `update` decides what happens when NIST has a newer one:

  - `:notify` (default): keep using the local archive and log a warning;
  - `:install`: download and switch to the newer archive; if the download fails (or the file
    is not the one NIST published) the installed archive stays in use and a warning says so;
  - `:never`: do not even contact NIST.
"""
function ensure_archive(;
    update::Symbol = :notify,
    dir::AbstractString = thermoml_dir(),
    fetch = fetch_latest_release,
    download = download_file,
)::Manifest
    update in (:notify, :install, :never) ||
        throw(ArgumentError("`update` must be :notify, :install or :never, got :$update"))
    installed = installed_manifest(dir)
    update === :never && installed !== nothing && return installed
    status = check_update(; dir, fetch, download = check_downloader(download))
    if status.state === :not_installed
        return install_release(status.latest; dir, download)
    elseif status.state === :update_available
        if update === :install
            manifest, _ = install_or_keep(status.latest, status.installed; dir, download)
            return manifest
        end
        installed_version = status.installed.version
        latest_version = status.latest.version
        message =
            status.republished ?
            "NIST republished the ThermoML database $installed_version with different content; run `update_database!()`" :
            "Newer ThermoML database available; run `update_database!()`"
        @warn(message, installed_version, latest_version)
    elseif status.state === :unknown
        @debug "Could not check for ThermoML updates" reason = status.reason
    end
    return installed::Manifest
end

"""
    update_database!(; dir = thermoml_dir()) -> Manifest

Install the latest ThermoML database if the local one is missing or outdated; otherwise
leave things as they are. Returns the manifest of the archive in use. If NIST has a newer
archive but it cannot be downloaded (or does not match its published SHA-256), the installed
archive stays in use and a warning says so; only when nothing is installed is the error thrown.
"""
function update_database!(;
    dir::AbstractString = thermoml_dir(),
    fetch = fetch_latest_release,
    download = download_file,
)::Manifest
    status = check_update(; dir, fetch, download = check_downloader(download))
    if status.state === :not_installed || status.state === :update_available
        manifest, switched = install_or_keep(status.latest, status.installed; dir, download)
        switched && forget_database!()
        return manifest
    end
    if status.state === :up_to_date
        @info "ThermoML database is up to date" version = status.installed.version
    elseif status.source === :unrecognized
        @info "NIST record not recognised; keeping the local archive" reason = status.reason
    else
        @info "Could not reach NIST; keeping the local archive" reason = status.reason
    end
    return status.installed::Manifest
end
