```@meta
CurrentModule = ThermophysicalDB
```

# [Downloads, updates and cache](@id updates)

[`database`](@ref) hides all of this behind one call. This page explains what happens underneath, so you can control it and fix it when something goes wrong.

## Where the data live

Everything is stored under one root directory, returned by [`database_dir`](@ref):

| Platform | Default location |
| :-- | :-- |
| Windows | `%LOCALAPPDATA%\ThermophysicalDB` |
| macOS | `~/Library/Application Support/ThermophysicalDB` |
| Linux | `$XDG_DATA_HOME/ThermophysicalDB` (default `~/.local/share/ThermophysicalDB`) |

Inside it, each data source has its own folder. The ThermoML database lives in `thermoml/`:

| File | Content |
| :-- | :-- |
| `ThermoML.vYYYY-MM-DD.tgz` | the archive exactly as it is published |
| `manifest.toml` | version, SHA-256 digest, source URL, download date and size of the archive. Written last: a manifest on disk always describes a complete, verified archive. |
| `dataset.jld2` | the parsed database as flat arrays (the binary cache) |
| `dataset.toml` | which archive and schema version the cache was built from. Written last, so a cache without it is ignored. |

The list of compounds (see [Compounds and their identifiers](@ref compounds)) lives next to it, in `compounds/`, and is downloaded the first time `compound_database()` is called.

To keep the data somewhere else (a larger disk, a shared folder), use either of these. The environment variable wins when both are set:

```julia
set_database_dir!("D:/data/thermophysical")   # stored in the active environment's LocalPreferences.toml
```

```bash
export THERMOPHYSICALDB_DATA_DIR=/shared/thermophysical   # applies to every environment
```

Existing data are not moved. [`reset_database_dir!`](@ref) removes the preference again.

## What `database()` does

```julia
db = database()
```

1. Returns the object already built in this session, if there is one.
2. Makes sure a verified archive is installed (`ensure_archive`): downloads it if missing, or checks whether a newer one is published.
3. Loads the binary cache if it matches the installed archive; otherwise parses the archive and writes the cache.

The keywords change this behaviour:

| Keyword | Effect |
| :-- | :-- |
| `update = :notify` (default) | If a newer archive is published, keep the local one and log a warning. |
| `update = :install` | Download and switch to the newer archive. |
| `update = :never` | Do not contact the archive server at all. Use this offline. |
| `reload = true` | Repeat the update check and reload, even within the same session. |
| `rebuild = true` | Also ignore the cache and parse the archive again. |
| `progress = false` | No progress bars, useful in scripts and in CI. |
| `compound_library = true` (default) | Attach the [compound database](@ref compounds): a compound can be named by any synonym, CAS number, PubChem CID, InChI or SMILES. It is loaded only when a name has to be understood, so `database()` stays as fast (and as offline) as before. `false` attaches nothing; a compound database of your own (or a function that loads one) can be given instead. |

## Several databases that look like one

[`database`](@ref) returns a [`Database`](@ref): a list of independent databases, the *members*. Today it holds the ThermoML database (`:thermoml`); points you measure (`:user`) or take from the literature (`:literature`) are separate members with the same tables and the same fields, so nothing of the archive is ever changed by what you add. Every member lives in its own file and is read only when a query can find something in it.

```julia
db = database()
members(db)                            # the databases, first the one that wins on a repeated point
view = points(db; component = "methane")
parts(view)                            # one DataView for each database that has points
table(view)                            # all the points, with a column `database` when there are several
```

What makes this fast is a small index that is always in memory (the *registry*): it gives each compound, property and reference one number in all the members, and says which member has what. A question about a compound that only one member knows reads only that member. The tables of a member that are rarely needed (samples, purity, conditions and extra fields) are read the first time something asks for them; [`loaded_tables`](@ref) shows what is in memory.

- A compound is the same in two members when its key is: the InChIKey, or `name:...` for a compound that the archive knows only by name. Nothing is merged by guessing. A compound that has only a name is listed in `db.registry.unkeyed`, so you can give it an InChIKey.
- A property is the pair (label, unit) and a reference is a DOI.
- [`add_member!`](@ref) and [`remove_member!`](@ref) manage the members; `priority` (smaller first) decides which database wins when the same point is in several.
- `find_compounds(db, text)` joins the databases: one row for each compound, with the points of all of them, and its result can be given as the `component` of `points`.
- Functions that join the points of several databases (export, outliers, references) work on one database for now: use `parts(view)`.

## [Your own databases](@id data_management_own)

What you measure, or take from an article, goes into a database of your own: a member that starts empty, has the same tables as the archive and never touches it (the functions below refuse the archive). Nothing is written to disk until you call [`save_database`](@ref).

!!! warning "Changes live in the session until you save them"
    Everything that adds, changes or removes data of a database of your own (`add_reference!`, `add_experiment!`, `add_measurement!`, `add_reference_data!`, `update_points!`, `remove_points!`, `remove_reference!`, `clear_database!`) works on the database that is in memory in this Julia session. **Nothing reaches the disk until you call [`save_database`](@ref)**; if you close Julia or open the database again before that, the changes are lost and the saved version comes back. [`save_database`](@ref) also writes the changes in the audit log. The one function that acts on the disk at once is [`remove_database!`](@ref), which moves the folder of a saved database away (to a temporary folder, so it can be recovered until the system cleans it). A database with changes that were not saved is not removed unless `force = true`, and [`export_database`](@ref) warns that it exports the saved version.

```julia
db = database()
add_database!(db, "my_lab")                       # kind = :user; use kind = :literature for points from articles

ref = add_reference!(db; doi = "10.1000/example", authors = ["Silva, A."], year = 2024)
exp = add_experiment!(ref; components = ["water", "7647-14-5"], composition_scale = :molality)
add_measurement!(exp; property = "Mass density", unit = "kg/m3", value = 1038.1,
                 temperature = 293.15, pressure = 101.325, composition = [NaN, 1.0])

save_database(db, "my_lab")                       # from now on database() opens it in every session
```

A reference is an article; an experiment is the part of it that measured one system, so an article can have several. [`add_reference_data!`](@ref) adds everything an article measured at once, from columns, and checks all of it before adding anything:

```julia
add_reference_data!(db;
    reference = (doi = "10.1000/example", authors = ["Silva, A.", "Souza, B."], year = 2024),
    experiments = [
        (components = ["water", "7647-14-5"], composition_scale = :molality,
         property = "Mass density", unit = "kg/m3",
         temperature = [293.15, 298.15, 303.15], pressure = 101.325,
         x2 = [1.0, 1.0, 1.0], value = [1038.1, 1036.4, 1034.5]),
    ])
```

- **Compounds must be identified.** A component is an InChIKey, a CAS number, a name that the compound database knows exactly, or `(inchikey = ..., cas = ..., name = ...)`. A name that nobody knows is refused, never turned into a new compound. A CAS number that the compound database does not know is kept as the key `cas:<number>` until you give the InChIKey. The first CAS number or name may download the compound database once; pass `compounds =` a `CompoundDB` to avoid that.
- **Units.** The tables hold plain numbers: temperature in K, pressure in kPa, and each property in the unit its database already uses for it. What you give is converted on the way in, once, so a number can be plain, a text with a unit or a quantity of a units package (Unitful, DynamicQuantities, FlexUnits): `temperature = "20 degC"`, `pressure = 1u"atm"`, `value = "0.9982 g/cm3"`. A plain temperature is in K and a plain pressure in kPa.
  `unit` is the unit of a plain `value` and `unc`; if the databases already have that property (`"Mass density"` is in kg/m3 in the archive), the point is stored in their unit (`unit = "g/cm3", value = 0.9982` is stored as 998.2 kg/m3); a property that no database has is stored in the SI (`"cP"` becomes `"Pa*s"`, `"bar"` becomes `"Pa"`), and a unit that is already SI is kept as you wrote it. An uncertainty is converted as a difference (`unc = "0.5 kg/m3"`, or `"0.1 %"` of the value), so `"0.5 degC"` is 0.5 K. A unit of another quantity, a gauge pressure or a unit that cannot be read is refused, and with no `unit` and a plain number nothing is converted. The units are not kept in any struct: what is stored is always `Float64`.
- **Nothing is filled in.** What you do not give is `NaN` (a pure compound has no composition), and a point without a value, with a temperature that is not positive or with more amounts than components is refused with a message.
- **The order of the databases** decides which one wins when a point is in several; [`set_priority!`](@ref) changes it, and a saved database remembers it.
- **Where it is saved**: `<data directory>/databases/<name>/`, see [`databases_dir`](@ref). `database(user_databases = false)` opens the archive alone. To remove a database, see [Removing and emptying a database](@ref).
- Functions that join the points of several databases (export, outliers, references) work on one database for now: select with `parts(view)`, or open the archive alone.
- **Saved with an earlier version of the package.** A saved database records the schema version of its tables. One saved with an earlier version is read and brought to the current schema in memory when it is opened (the columns and tables it did not have start empty; state variables stored as conditions move to the table of states); the file on disk is left as it is, and is written in the current version the next time you call [`save_database`](@ref). The cache of the archive is never migrated: when its version differs it is rebuilt from the archive and replaced. A database of a version that the package cannot read is refused with a message that names both versions.

## [ThermoML files](@id thermoml_files)

Articles published after the archive, or sent by a colleague, often come as ThermoML files: the XML of the standard (TRC publishes one for each article it curates), the JSON of an article as in the archive, or the `.thermoml.json` of [`export_points`](@ref). [`read_thermoml`](@ref) reads a file, or every such file of a folder and its subfolders, into a new dataset, with the parser of the archive, so what the archive keeps is kept:

```julia
ds = read_thermoml("downloads/10.1016_j.jct.2024.107321.xml")
points(ds; property = "density")
```

[`add_thermoml!`](@ref) puts the articles of the files in a database of your own, one reference per article with its experiments and points. An article whose DOI the database already has is refused, unless `on_conflict = :merge` (join its experiments to the reference) or `:skip`; `confirm = false` says what would be added without adding it:

```julia
add_thermoml!(db, "downloads"; database = "my_lab", confirm = false)   # what would be added
add_thermoml!(db, "downloads"; database = "my_lab")
save_database(db, "my_lab")
```

Reading does not stop at a file that breaks the schema: what the schema does not allow is counted and summarized in a warning, and a file that cannot be read is skipped with a warning. [`check_thermoml`](@ref) gives the details, one [`ThermoMLCheck`](@ref) per article:

- **the structure of the schema**, which the package carries in a table made from ThermoML.xsd 4.0 (the elements each element allows, which repeat, which are numbers, which are required and the values each enumeration accepts): an element the schema does not have, a value that is not a number, a value outside its enumeration, an element repeated where one is allowed, a required element that is missing ([`ThermoMLIssue`](@ref));
- **what the package reads and does not keep**: the article is read and written back as ThermoML, and every element that comes out fewer times than it went in is listed with how many were lost;
- **the full validation** of the XML by `xmllint`, when it is installed and you give the schema (`schema = "ThermoML.xsd"`; NIST distributes it with the archive, the package does not).

```julia
checks = check_thermoml("downloads"; schema = "ThermoML.xsd")
filter(c -> !isempty(c.not_kept), checks)
```

A ThermoML file can hold values that were not measured: a property evaluated from the literature or by an equation of state (`CriticalEvaluation`) or predicted (`Prediction`: ab initio, molecular simulation, group contribution, ...), and a point given only as an upper or a lower limit of its value (`PropLimit`, "the solubility is below 1e-5"). The package keeps both (the archive has neither): `points(...; method_kind = :experimental)` (or `:evaluated`, `:predicted`, a list of them) selects by where the values come from, a limit is left out of a selection unless `limits = true` (or `:only`), a table of a selection that has such points has the columns `method_kind` and `limit`, a fit takes only measured values that are not limits, and the export writes them back as the schema says.

What a ThermoML file holds and the package does not keep yet: reactions (`ReactionData`), the auxiliary substances of an experiment, the solvent of a constraint or a variable, the blocks an equation takes its quantities from when they are other blocks, the attributes of a substance of several components, the samples of its parts, and the organization that numbered the compounds. The tests of the package read synthetic documents that together hold every element of the schema, so this list is checked at each release.

The archive has some values that ThermoML.xsd does not accept where they stand: phases newer than the schema (`"Metastable liquid"`) and methods of one property group used in another. They are read and kept as they are. The ThermoML export writes nothing the schema refuses: such a phase becomes the phase it is a case of (`"Liquid"`), with the value as read as the description of the phase, and such a method becomes free text (`sMethodName`); anything else is left out, and a warning counts both.

## Removing and emptying a database

[`remove_database!`](@ref) takes a database of your own out of the session and out of `databases_dir()`, and [`clear_database!`](@ref) keeps the database and empties it.

```julia
backup = remove_database!(db, "my_lab")          # the folder goes to the temporary directory; its path is returned
remove_database!(db, ["draft_1", "draft_2"])     # several at once

clear_database!(db, "my_lab")                    # same name, kind, priority and creation time, no data
# ... rebuild it from your script ...
save_database(db, "my_lab")                      # the folder on disk now has the new data
```

- **Nothing is deleted at once.** The folder of a saved database, with its audit log, is moved to `<tempdir()>/ThermophysicalDB-removed/<name>-<date>`, and the operating system deletes it in due course. If you want to keep a copy for good, copy that folder (the path is what the function returns) or [`export_database`](@ref) the database first. The event `database_removed` is written in the log before the folder moves.
- **Points that exist only in memory are not removed by accident.** A database with points that were not saved is refused, because nothing else has them; save it first or pass `force = true`.
- **The archive is never removed**, and if one of the names is wrong nothing is removed.
- `clear_database!` works in memory: the folder on disk changes at the next [`save_database`](@ref), so restarting Julia before that brings the saved data back.

### Removing one article

[`remove_reference!`](@ref) removes a reference of a database of your own with its experiments, points, samples, conditions and uncertainties, and returns what went (`(references, experiments, points)`):

```julia
remove_reference!(db, "10.1000/example")                    # by DOI
remove_reference!(db, "10.1000/example"; database = "lab")  # when there is more than one database of your own
```

The other references keep all their points with the same values. The rows are numbered again, so a reference or experiment that you hold from before stops being valid and says so when used; get it again from the database. The removal is in memory until [`save_database`](@ref), which writes `reference_removed` in the audit log.

### Adding points that are already there

When `add_reference_data!` is given points that the database already has, `on_conflict` says what to do. Two points are the same when [`duplicates`](@ref) says so: the same work, system and property, and the same conditions and value within the [`DuplicateRules`](@ref) (give others with `rules`). Points that are not there are no conflict.

| `on_conflict` | the new points that are already there | the old ones |
|:--|:--|:--|
| `:ask` (default) | you are asked (`s`, `r`, `k` or `c`); a session that cannot ask gets an error | |
| `:skip` | are left out | stay |
| `:replace` | stay | go (recorded as `points_replaced`) |
| `:keep` | stay | stay (the notice of repeated points is shown) |
| `:error` | nothing is added | stay |

```julia
add_reference_data!(db; reference = "10.1000/example", experiments = more, on_conflict = :skip)
```

A refused or cancelled addition leaves the database as it was.

### Adding one point

A single point goes into an experiment that exists, with [`add_measurement!`](@ref); the same call adds as many as you need one at a time:

```julia
ref = add_reference!(db; doi = "10.1000/example", year = 2024)
exp = add_experiment!(ref; components = ["water"])
add_measurement!(exp; property = "Mass density", unit = "kg/m3", value = 998.2, temperature = 293.15)
```

### Removing points

[`remove_points!`](@ref) removes the points of a selection, so the filters of [`points`](@ref) say which ones. It only says what would go until you confirm:

```julia
sel = points(db; source = "my_lab", doi = "10.1000/example", temperature = (300, nothing))
remove_points!(db, sel)                  # (points = 12, experiments = 0, ...): nothing was removed
remove_points!(db, sel; confirm = true)  # now they are
```

An experiment that is left without points goes with them; the references stay. The selection must have points of your own databases only (`source = "name"` leaves out the archive), and `points` leaves out a point that another database repeats unless you give `duplicate = true`. The rows are numbered again, so what you hold from before, selections included, stops being valid. The event `points_removed` is written in the audit log at the next [`save_database`](@ref).

### Changing points

[`update_points!`](@ref) changes columns of the points of a selection: `value`, `temperature`, `pressure`, `unc`, `unc_k`, `unc_level` and the amounts `x1`, `x2`, `x3`. Each one is a number for all the points (`NaN` clears it), a vector with a number for each point, or a function of the current number. `phase` is text, to say that points are at saturation (`phase = "Liquid (saturated)"`; see [Phases and saturation](@ref)) or to correct a phase:

```julia
sel = points(db; source = "my_lab", doi = "10.1000/example")
update_points!(db, sel; pressure = 101.325)       # the same for all
update_points!(db, sel; value = v -> v * 1.002)   # a calibration factor
update_points!(db, sel; temperature = T -> T + 0.05, unc = 0.01)
```

The numbers are the ones the database stores (the value in the unit `table` shows for the property, the temperature in K, the pressure in kPa). Everything is checked with the rules of an addition before anything is written, so a mistake changes nothing, and the digits the source gave for a number that changed are forgotten. Nothing is renumbered, so what you hold stays valid. If the change makes a point repeat another, `on_conflict` says what to do (`:ask`, `:keep` or `:error`, as for [adding points](@ref "Adding points that are already there")). The uncertainties of the conditions are not changed. The event `points_updated` is written at the next save.

## Filling in a spreadsheet

Typing the points of an article as columns in code is exact but tedious. With XLSX.jl loaded, the package writes a spreadsheet that you fill in, and imports it:

```julia
using ThermophysicalDB, XLSX

db = database()
export_template(db, "my_article.xlsx"; experiments = 3)      # a guide, the reference and the compounds, 3 pairs of sheets
# ... fill in the light blue cells in Excel or LibreOffice, save ...
report = import_template(db, "my_article.xlsx"; only_check = true) # the same checks, nothing is added
report.problems                                              # every mistake, with its sheet and cell
import_template(db, "my_article.xlsx")                        # add the data to the database named in the file
```

The workbook has a **Guide**, a **Reference** sheet (the DOI, the authors, and a list of up to 25 compounds with their samples) and, for each experiment, an **EXP-n** sheet (what was measured, the components, the method) and a **PTS-n** sheet (the points: composition, temperature, pressure, value, each with its unit, and the uncertainty). The menus (property, method, phase, source, supplier, purity analysis and purification) are filled, when the template is generated, with what your databases already hold, most used first and followed by generic choices, so what you pick is the text that already exists. The cells that you do not fill in are not given: nothing is guessed.

- **Units.** Each column has its unit cell (`degC`, `bar`, `g/cm3`, `%`...): the import converts as [`add_reference_data!`](@ref) does, to the units of the databases. The uncertainty of the value is absolute or relative (`%`), and has its coverage factor `k`.
- **More experiments.** The number of pairs is chosen when the file is written. [`add_template_experiments!`](@ref) adds more to a file that you have started; what you typed stays where it is. Copying the sheets by hand does not work, because each pair has its own names.
- **A work with more than 25 compounds.** Fill a second file with the same reference (the same DOI) and import both: `import_template(db, ["part1.xlsx", "part2.xlsx"])` joins the compounds by name and the experiments follow one another. Files of different works are refused.
- **The database** is the one named on the Reference sheet (`database = "name"` overrides it); one that does not exist is created (`create = false` refuses). Everything is checked before anything is added, and all the mistakes come at once.
- **Uncertainties of the conditions.** The columns `u(x1)`, `u(x2)`, `u(x3)`, `u(T)` and `u(P)` are stored in the uncertainty table ([`uncertainty_table`](@ref)), each with its coverage factor `k`. An absolute value is in the unit of its column and is a difference (0.05 degC is 0.05 K); a relative one (`%`) is taken of the temperature in K (also for degC and degF) and of the pressure in kPa, see [A percentage of a temperature is taken of the absolute scale](@ref).
- **A density in place of the pressure.** The last column of a PTS-n sheet, **State**, takes a density, a volume or an entropy that fixes the state of a single-phase point instead of the pressure (an isochore, for example; see [`StateTable`](@ref)). Choose its quantity in cell O6 (`Mass density` by default) and its unit in O5; a point fills either P or State, never both (Gibbs phase rule). Files of template format 1, without this column, are read as before.
- **What is not stored yet.** The data of the samples (purity, supplier), the notes and the place in the article are read but not kept; the import lists them in `ignored` and in a warning, and never drops them in silence.
- **Names, not addresses.** The importer finds each cell by a name defined in the workbook (`ref_doi`, `exp1_property`, `pts1_table`...), so a file that you filled in stays readable when the layout of the template changes.
- Paste values only (Paste Special > Values) into the template: a normal paste replaces the menus and the checks of the cells.

## [Repeated points](@id repeated_points)

The same measurement can be in two databases: the archive and the points you copied from the same article, for example. They are kept in both (so you can open just one), and `duplicate` decides what a selection shows. **By default the repeated points are left out of the selection** (they stay in the databases); `duplicate = true` shows every point:

```julia
points(db; doi = "10.1000/example")                      # one copy of each, from the database with the highest priority
points(db; doi = "10.1000/example", duplicate = true)    # every point of every database
duplicates(db; doi = "10.1000/example")                  # the pairs that are the same point
conflicts(db; doi = "10.1000/example")                   # the pairs that disagree
```

Two points are the same point when they come from the same work and agree:

1. **Same work.** The DOI is the same. When one reference has no DOI, the first author and the year are the same (and the titles agree, if both have one). Two different DOIs are two works. If nothing tells where a point comes from, it is **never** taken for a repeated one, however close it is to another: two independent measurements can agree by chance.
2. **Same system and property**, a temperature within 0.1 K and a value within 0.1 %.
3. **Pressure** within 0.01 bar (1 kPa) and the **amount of each component** within 0.1 %, in the scale the points were given in. A pressure or an amount that one of the points does not have is not compared: if the temperature and the value agree, they are the same point. When the amounts are in different scales they are not compared and both points are kept.

A point without a temperature is never compared. The points of one experiment are never repeats of each other (replicates are real data). The same work entered twice in a database of yours, for example the same spreadsheet imported again, is a repeat: the points of the experiment that was added later are the ones left out, and they stay in the database. A reference without DOI and authors counts as the same work when every field of it is the same. No database is changed.

A group sometimes publishes the same series again in a later article under another DOI (the values of a mixture in an article on another property, or the densities of the pure substances repeated in each article of a series). Inside each database, the archive too, two experiments of the same first author (by surname) and the same compounds that share at least 3 points that are the same by rules 2 and 3 are such a series: the points of the later article (by year) are left out and its other points stay.

In the archive, 778 pairs of articles do this, for 12,575 points, 60 % of them of pure substances. In [`duplicates`](@ref) these pairs have `how == :republished` and `work` names both articles, earlier first. A pair counts only when both of its points are selected: `points(db; doi = ...)` of the later article alone keeps every point of it. The search runs once for each database (0.3 s for the archive) and is kept until its data change; `DuplicateRules(republished = 0)` does not look for these series, and `republished = 5` asks for 5 shared points. The tolerances are those of [`DuplicateRules`](@ref): `points(db; duplicate = DuplicateRules(temperature = 0.05, value = 5e-4))`. They can be written with units, which are converted when the rules are made: `DuplicateRules(temperature = "0.1 degC", pressure = "0.01 bar", value = "0.1 %")` (a plain number is in K, in kPa, or a fraction).

When the same work, with the same conditions (exactly the same temperature, pressure and amounts), has a different value in two databases, the pair is a *conflict*: the default never chooses between them, both points stay, and [`conflicts`](@ref) lists them for you to decide. A selection that left points out says how many points it left out and how many conflicts there are, and `duplicates(view)` is the report of that selection.

[`add_reference_data!`](@ref) warns, after adding the data of an article, when the same work is already in another database: where, how many of the new points repeat points that are there, and the calls that show both (`points(db; doi = ...)`), the pairs. It also warns when the new points repeat points that were already in the same database. Nothing is removed: a selection leaves the repeated points out unless `duplicate = true`. `warn_duplicates = false` silences it.

## Checking and updating by hand

[`check_update`](@ref) compares the local archive with the latest one published. It never throws because of network problems: if the archive server cannot be reached it falls back to the releases the package knows, and says so in `source`.

```julia
status = check_update()
status.state       # :not_installed, :up_to_date, :update_available or :unknown
status.latest      # the most recent release known
status.source      # :remote if the server answered, :builtin otherwise
```

[`update_database!`](@ref) installs the latest archive only if the local one is missing or outdated. Old archives are deleted after a successful installation. If a newer archive is published but it cannot be downloaded (the server is unstable, or the file is not the one that was published), the archive you have stays in use and a warning says so; the next call tries again. Only when nothing is installed is the error thrown. [`database`](@ref) and [`ensure_archive`](@ref) with `update = :install` behave the same way.

## Integrity

Every installation follows the same safe sequence, whether the file was downloaded or supplied by you:

1. the archive is written to a temporary `.part` file;
2. its SHA-256 digest is compared with the one published with the archive (or with a digest that you provide);
3. only if they match is the file moved into place;
4. the manifest is written last.

A download that was interrupted, truncated or corrupted never looks like a valid installation, and a digest mismatch installs nothing.

## Sharing databases

[`export_database`](@ref) writes one or more of your databases to a single `.tdb` file, and [`import_database!`](@ref) reads it on another computer. Only what was **saved** is exported (you are warned when the copy in memory has more), and the ThermoML database is never exported.

```julia
export_database(db, "my_lab", "hexane.tdb")              # one database
export_database(db, nothing, "everything.tdb")           # every database of your own
import_database!(db, "hexane.tdb")                        # on the other computer
import_database!(db, "lab.tdb"; only = "articles", name = "articles_home")
```

A `.tdb` is not text: it is a gzip-compressed tar, so any tool that opens a `.tar.gz` lists its contents. Inside, each database has its data, its description and its audit log, and a `manifest.toml` has the SHA-256 of every file.

The log goes along so that bringing databases together can be audited. An import checks the digests and the chain of hashes of the log before writing anything, and a file that was changed is refused. Each computer keeps a log of its own: the destination records `database_imported` with the identifier, the number of lines and the last hash of the log that came, and the SHA-256 of the file, and keeps that log whole in the folder `imports/` of the database. `audit_log(db; event = ["database_exported", "database_imported"])` lists the trips of a database.

If the name is taken, `on_conflict = :error` (the default) refuses, `:rename` keeps both (`my_lab-2`) and `:replace` substitutes the old one (refused when it has unsaved data). Databases imported side by side are combined by `points` like any others; use `duplicates` and `conflicts` to see what they repeat.

## Audit log

Every permanent change that the package makes to the data on disk (an archive installed, a database saved, compounds saved) is appended to a plain text `audit.log` next to what it describes, and so are the failures of those operations. Each line carries a hash of the previous one, so an edit from outside breaks the chain and is found by [`verify_audit_log`](@ref).

```julia
audit_log(; database = "thermoml", event = "archive_installed")   # the archives that were installed
verify_audit_log()                                # is the chain intact?
audit_checkpoint(; database = "thermoml")         # to write down elsewhere: proof that the file was not rewritten
```

## When the download fails

The archive is served through a redirect, and some networks, proxies and firewalls refuse the connection. ThermophysicalDB.jl does not give up at the first error:

- A download makes up to **four attempts**, pausing 2, 5 and 10 seconds between them. Each pause is announced in a warning with the reason for the previous failure.
- Within each attempt it tries up to **three independent ways** of fetching the file: Julia's own downloader, the same downloader with a browser-style `User-Agent`, and the `curl` program of the operating system (which uses the system's network stack, certificates and proxy settings) when it is available.
- A transfer that receives no data is cancelled (after 20 seconds by Julia's downloader, after 30 by `curl`), so a server that accepts the connection and then stops sending cannot hold the download for ever. To also limit a transfer that keeps going slowly, set the environment variable `THERMOPHYSICALDB_DOWNLOAD_TIMEOUT` to the seconds that each try may last (there is no limit by default).
- What the system `curl` received before a try failed is kept next to the archive (`ThermoML.vYYYY-MM-DD.tgz.part.curl-part`), and its next try continues from there, so a server that stops sending now and then lets the download advance instead of starting again from zero. A later call continues too. The file is moved into place only when the transfer is complete, and it is discarded if the server cannot continue it. Whatever is continued is still checked against the SHA-256 that is published with the archive.
- A partial file is never left behind in place of the archive.

If every attempt fails, the error lists each try and what went wrong, and says what to do:

1. **Check the connection, VPN or proxy.** If your network requires a proxy, set the `HTTPS_PROXY` environment variable before starting Julia.
2. **Download the file in a browser** from [https://data.nist.gov/od/id/mds2-2422](https://data.nist.gov/od/id/mds2-2422) and install it with [`install_archive!`](@ref).
3. **Try again later.** The archive servers sometimes refuse requests temporarily.

## Installing an archive from a file

[`install_archive!`](@ref) installs a file that is already on your disk, exactly as a download would be installed: verified, copied into the data directory and recorded in the manifest.

```julia
install_archive!("C:/Users/me/Downloads/ThermoML.v2020-09-30.tgz")
db = database()
```

The digest is taken from the `sha256` keyword, else from a `ThermoML.v2020-09-30.tgz.sha256` file next to the archive, else from the releases that the package knows about. The version is read from the file name when `version` is not given. A file whose digest does not match is rejected and nothing is installed.

## In automated builds

Parsing the archive takes minutes, so a continuous-integration job should keep the data directory between runs. Point the package at a directory you can cache, and silence the progress bars:

```bash
export THERMOPHYSICALDB_DATA_DIR="$RUNNER_TEMP/thermophysicaldb"
```

```julia
db = database(progress = false)
```

The documentation of this package is built that way: the data directory is restored from the cache of the workflow, so only a change to the parser causes a new parse.
