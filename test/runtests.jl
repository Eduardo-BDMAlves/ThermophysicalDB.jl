using ThermophysicalDB
using TestItemRunner

# Quiet by default: one line per file and the failures. THERMOPHYSICALDB_TEST_VERBOSE=true
# lists every test item; THERMOPHYSICALDB_TEST_FAILFAST=true stops at the first failure.
#
# THERMOPHYSICALDB_TEST_SUITE chooses what runs (the continuous integration sets it; it is "full"
# when it is not set, which is what a developer runs):
#   full         everything.
#   no-quality   everything but the checks of Aqua and JET (tag `:quality`), which do not depend
#                on the operating system and are run on Linux only.
#   platform     only the files that depend on the operating system (paths, files, downloads,
#                the cache, the spreadsheets), for the runners that cost the most.
#
# THERMOPHYSICALDB_TEST_SHARD ("2/3") runs one part of the files of the suite: every third one, from
# the second. The parts together run every file once. One process that compiles the whole suite grows
# until a small runner is several times slower, so the continuous integration gives macOS the parts.
#
# THERMOPHYSICALDB_TEST_FILES ("test-units.jl test-plots.jl") runs only those files; empty runs all.
# The continuous integration sets it for a draft pull request (.github/scripts/select_tests.sh).
const SUITE = get(ENV, "THERMOPHYSICALDB_TEST_SUITE", "full")
const PLATFORM_FILES =
    r"^test-(store|remote-.+|parse|precompile|template|user-database|share|export|thermoml|compounds|decimal|remove|conflicts|edit)\.jl$"

const FILES = split(get(ENV, "THERMOPHYSICALDB_TEST_FILES", ""))
let unknown = setdiff(FILES, readdir(@__DIR__))
    isempty(unknown) || error(
        "THERMOPHYSICALDB_TEST_FILES has names that are not in the folder test: $(join(unknown, ", "))",
    )
end

const SHARD = get(ENV, "THERMOPHYSICALDB_TEST_SHARD", "1/1")
const SHARD_FILES = let m = match(r"^(\d+)/(\d+)$", SHARD)
    m === nothing &&
        error("THERMOPHYSICALDB_TEST_SHARD is \"$SHARD\"; it must be like \"2/3\"")
    part, parts = parse(Int, m[1]), parse(Int, m[2])
    1 <= part <= parts ||
        error("THERMOPHYSICALDB_TEST_SHARD is \"$SHARD\": no such part")
    files = sort!(filter(f -> occursin(r"^test-.+\.jl$", f), readdir(@__DIR__)))
    isempty(FILES) || filter!(in(FILES), files)
    Set(files[part:parts:end])
end

function in_suite(item)
    basename(item.filename) in SHARD_FILES || return false
    SUITE == "full" && return true
    SUITE == "no-quality" && return :quality ∉ item.tags
    SUITE == "platform" && return occursin(PLATFORM_FILES, basename(item.filename))
    return error(
        "THERMOPHYSICALDB_TEST_SUITE is \"$SUITE\"; it must be full, no-quality or platform",
    )
end

@run_package_tests filter = in_suite verbose =
    (get(ENV, "THERMOPHYSICALDB_TEST_VERBOSE", "false") == "true") failfast =
    (get(ENV, "THERMOPHYSICALDB_TEST_FAILFAST", "false") == "true")
