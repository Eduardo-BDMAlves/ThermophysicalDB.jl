```@meta
CurrentModule = ThermophysicalDB
```

# [Normal use for a researcher](@id tutorial_own_data)

This page is a guided tour of the functions you use when you **measure points and keep them**: look for a gap in the literature, store your data, name and edit them, mark them as "This work" in tables and figures, and move them to the literature when the article is out. Each section starts with the question it answers and, where the package offers more than one route, compares the routes. All the numbers are invented, only to show the mechanics.

The questions, in order:

1. **Where is the gap?** Which conditions of a property have no point in the literature, so that a new measurement adds something.
2. **Where do my points live?** The ThermoML archive is read-only; your data and the articles it lacks go in databases of your own, searched together with the archive as if it were one (see [Several databases that look like one](@ref updates)).
3. **How do I add the data?** By code, in one call per article, or from an Excel template; with the units you write them in.
4. **How do I fix and name what I typed?** Edit or remove points, and label experiments so that they can be selected later.
5. **How do I show which points are mine?** "This work" in tables, figures and exports, for one article although the database holds more.
6. **What happens when the article is out?** The points move to the literature with the right reference.

Two filled spreadsheets are available: [`example-literature.xlsx`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/raw/main/docs/src/assets/example-literature.xlsx) and [`example-own-measurements.xlsx`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/raw/main/docs/src/assets/example-own-measurements.xlsx).

```@setup own
Main.DocsSetup.activate!()
```

## Creating databases of your own

**Question: where should my points go?** Not in the archive: it is a copy of the published archive and is replaced when the archive is updated. And not mixed with typed literature either, because the two differ in what is known about them: for your own measurements you know the sample and the instrument, for an article you only know what its authors wrote. Each database therefore has a *kind*, and the databases stay **separate**: a point belongs to one of them, and they are searched together only when you ask for it.

| Kind | For | Priority when the same point is in two databases |
| :-- | :-- | :-- |
| `:literature` | points taken from published work that the archive lacks | lower |
| `:user` (default) | your own measurements | higher |

The kind travels with every point, so a selection can ask for the literature only, or for your bench against everything else, and it decides how data are labelled "This work" (see below). The first command opens the archive (the tutorial works on a private copy, so what it adds stays on this page); the next two create `papers`, for articles that the archive lacks, and `my_lab`, for the bench.

```@example own
using ThermophysicalDB

# `database()` returns one object that every page of a session shares, so this tutorial works on a
# private database that holds the same archive and nothing else: the databases it adds stay here.
archive = first(m for m in members(database()) if m.kind === :thermoml)
db = ThermophysicalDB.Database([archive])
root = mktempdir()   # the databases of this tutorial live in a temporary folder

add_database!(db, "papers"; kind = :literature, dir = root)
add_database!(db, "my_lab"; dir = root)   # kind = :user is the default
members(db)
```

## Looking for a gap in the literature

**Question: where is the gap?** A new isotherm in a region that ten articles already cover adds little; the same isotherm outside that region adds a lot. The archive can show the covered region before any measurement.

The example property is the **mass density** of liquid ethanol, ``\rho = m/V``. [`plot_xpt`](@ref) draws the plane of temperature and pressure of a selection, one marker per point, so the empty areas are the conditions without data. The axes are in the units you ask for (°C and bar here), and the pressure is on a logarithmic scale, because it spans several decades and on a linear axis everything below 100 bar would collapse into the bottom line:

```@example own
using CairoMakie

survey = points(db; component = "ethanol", pure = true, property = "Mass density")
plot_xpt(
    survey;
    xunit = "°C",
    yunit = "bar",
    yscale = :log10,
    backend = :makie,
    size = (760, 460),
)
```

**What to read in it.** Points crowd at atmospheric pressure and near room temperature. Going up in temperature the literature thins out, and **above 150 °C it stops near 300 bar**: the corner of high temperature and high pressure is empty. A second reason to look there is physical. Ethanol has its critical point near 241 °C and 61 bar, so at 200 °C it is a liquid only under pressure, and close to the critical temperature the isothermal compressibility, ``\kappa_T = \rho^{-1} (\partial\rho/\partial P)_T``, grows (it diverges at the critical point). A small error in pressure then becomes a large error in density, and an equation of state is least constrained exactly there.

Two ways to show the same gap:

| Figure | Advantage | Disadvantage |
| :-- | :-- | :-- |
| One marker per point (above) | Shows each point, and colour can carry the value (here ``\rho``) | With thousands of points the markers overlap and hide the empty areas |
| Cells coloured by count (`color = :count`) | Scales to any number of points; an empty cell is unambiguous | Loses the individual points and their values; the result depends on `bins` |

`region = (xlow, xhigh, ylow, yhigh)` shades a rectangle in the units of the axes (`nothing` is an open end) in either figure. Here: above 150 °C and above 300 bar.

```@example own
gap = (150, nothing, 300, nothing)    # T > 150 °C and p > 300 bar

plot_xpt(
    survey;
    color = :count,
    xunit = "°C",
    yunit = "bar",
    yscale = :log10,
    bins = (24, 24),
    region = gap,
    backend = :makie,
    size = (760, 460),
)
```

The selection also says *who* measured there: `reference_summary(survey)` lists the articles (see [Tables for a paper: exporting points and references](@ref tutorial_export)). Read the articles next to the gap before choosing conditions, because an area can be empty for a reason, such as an instrument limit.

The rest of the page measures inside the shaded region: an isotherm at 160 °C and another at 200 °C, each from 350 to 650 bar. A second set of points is a volumetric heat capacity, added through a spreadsheet.

## Articles that the archive lacks, step by step

**Question: how does an article that the archive lacks get in?** It goes in a database of kind `:literature`, in the same structure the archive uses, so that a typed point and an archive point are the same to every filter and figure. A point has three layers, added one at a time: the reference (where it comes from), the experiment (which system was studied) and the points (what was measured).

The example article reports the **volumetric heat capacity at constant pressure**, ``\rho\, c_p`` in J K⁻¹ cm⁻³, of ethanol + water mixtures at 101.325 kPa: the heat absorbed per kelvin by one cubic centimetre of liquid. A calorimeter with a cell of fixed volume measures it directly (it is ``C_p/V``), without the density; the specific heat capacity ``c_p`` (J K⁻¹ kg⁻¹) needs the density of the same sample, which is why ThermoML lists them as different properties. The composition is a **mass fraction**, ``w_i = m_i / m_{\text{total}}``, which does not depend on temperature.

### 1. The reference

The reference is the work the points come from. [`add_reference!`](@ref) returns a [`ReferenceRef`](@ref), the handle that the next step needs:

```@example own
ref = add_reference!(
    db;
    database = "papers",
    doi = "10.5555/example.2026.001",
    title = "Volumetric heat capacity of ethanol + water mixtures (hypothetical example)",
    journal = "Journal of Hypothetical Data",
    year = 2026,
    volume = "12",
    pages = "100-108",
    authors = ["Silva, A.", "Souza, B."],
)
```

### 2. The experiment

An experiment is one *system*: a list of components and the scale of their amounts. Components are recognised by name, CAS number or InChIKey through the compound database, so `"water"` here is the same compound as `"water"` in the archive and both sets of points appear in one search:

```@example own
experiment = add_experiment!(
    ref;
    components = ["water", "ethanol"],
    composition_scale = :mass_fraction,
    purpose = "Heat capacity of ethanol + water",
)
```

`composition` has one amount per component, in the order of `components`, with `NaN` for the ones not given. The article gives the mass fraction of ethanol, the *second* component, and the first follows from ``w_1 = 1 - w_2``, so the entry for water is `NaN`. A system of ``N`` components has ``N - 1`` free amounts.

### 3. The points

[`add_measurement!`](@ref) adds one point. Temperature and pressure are numbers (K and kPa) or text with a unit. Every uncertainty states its **coverage factor** ``k``: a standard uncertainty is ``k = 1`` (about 68 % of a normal distribution) and ``k = 2`` gives about 95 %. Without ``k``, two values that both say "1 %" cannot be compared.

The uncertainties of the *conditions* matter because the property depends on them: ``u(T)``, ``u(P)`` and ``u(w)`` go in `unc_temperature`, `unc_pressure` and `unc_composition`. A plain number is a standard uncertainty, [`UncertaintyTerm`](@ref) states the coverage, and a text such as `"0.02 degC"` is a difference. Here all are expanded uncertainties with ``k = 2``:

```@example own
for (w, temperature, c) in (
    (0.2, "15 degC", 3.99),
    (0.2, "25 degC", 4.02),
    (0.4, "15 degC", 3.58),
    (0.4, "25 degC", 3.62),
)
    add_measurement!(
        experiment;
        property = "Heat capacity at constant pressure per volume",
        unit = "J/K/cm3",
        value = c,
        unc = 0.015 * c,                                        # 1.5 % of the value
        unc_k = 2,
        temperature,
        pressure = "101.325 kPa",
        composition = [NaN, w],
        unc_temperature = UncertaintyTerm("0.02 degC"; k = 2),
        unc_pressure = UncertaintyTerm(0.5; k = 2),             # kPa
        unc_composition = [NaN, UncertaintyTerm(0.0005; k = 2)],
        phase = "Liquid",
        method = "Differential scanning calorimetry",
    )
end
```

The unit is converted once, when the point is added: the database stores the property in J K⁻¹ m⁻³ (the ThermoML unit), so 3.99 J K⁻¹ cm⁻³ is stored as 3.99 × 10⁶ J K⁻¹ m⁻³. The points are in the joined view, with the database name as a column:

```@example own
literature = points(db; source = "papers")
table(literature)
```

`source` is the name of the database that holds the reference. If a filter such as `component` matches nothing in that database, the answer is that the source exists but nothing in it matches, not that the source is unknown.

The uncertainties of the conditions are in the uncertainty table, one row per term, with the coverage and how each was obtained (given, or derived: the combined standard uncertainty is ``u = U/k``):

```@example own
uncertainty_table(only(parts(literature)))
```

### Alternative: the whole article in one call

[`add_reference_data!`](@ref) takes the whole article in one piece. Everything is checked *before* anything is added, so an error in the fifth experiment leaves the database as it was, and `dry_run = true` only checks:

```julia
add_reference_data!(
    db;
    database = "papers",
    reference = (doi = "10.5555/example.2026.002", authors = ["Lima, C."], year = 2026),
    experiments = [
        (
            components = ["water", "ethanol"],
            composition_scale = :mass_fraction,
            property = "Heat capacity at constant pressure per volume", unit = "J/K/cm3",
            temperature = [288.15, 298.15], pressure = 101.325,
            x2 = [0.3, 0.3], value = [3.78, 3.81],
            unc_temperature = 0.01, unc_x2 = "0.1 %",
        ),
    ],
)
```

| Route | Advantage | Disadvantage |
| :-- | :-- | :-- |
| Step by step (above) | Each layer is visible; a loop can add points that a program produces | Several calls; a mistake in a later call leaves the earlier ones added |
| `add_reference_data!` | Atomic (all or nothing) and a `dry_run`; columns are vectors, one value for all points is repeated | The whole article has to be written at once, in one nested structure |

A column is a vector with one entry per point, or a single value that is repeated.

### A percentage of a temperature

An uncertainty can be written as a percentage of the value, `"0.01 %"`. For a temperature this needs a rule, because the zero of °C and °F is not the absolute zero: 1 % of 25 °C would be 0.25 K, but 1 % of 298.15 K is 2.98 K. The package always takes the percentage of the **absolute** temperature (K, or °R for °F, which is the same fraction), whatever unit the temperature was written in:

```@example own
e = add_experiment!(ref; components = ["ethanol"])
add_measurement!(e; property = "Heat capacity at constant pressure per volume", unit = "J/K/cm3",
                 value = 1.92, temperature = "25 degC", unc_temperature = "0.01 %")
pure = only(parts(points(db; source = "papers", component = "ethanol", exact = true)))
uncertainty_table(pure)
```

That is 0.01 % of 298.15 K, 0.0298 K, and not 0.01 % of 25 K. An absolute uncertainty with a unit is a difference, so `"0.05 degC"` is 0.05 K and `"0.09 degF"` is 0.05 K. The rule is in the uncertainty documentation: [A percentage of a temperature is taken of the absolute scale](@ref).

## Your own measurements, by code

**Question: how do I add my own points, and in which units?** By code, a few function calls per experiment. The package takes the **number with its unit** and stores it in the unit that the databases use, so a temperature can be written in °C and a pressure in bar with no conversion by hand. You also state the uncertainty of each point, with its coverage factor, which a literature typist often cannot.

### The notebook and the first isotherm

The work that holds your points is a reference without a DOI, a *notebook*: [`add_reference!`](@ref) creates it in `my_lab`, and each isotherm is an experiment of pure ethanol. The property is measured by a vibrating-tube densimeter, whose period of oscillation depends on the mass of the sample in the tube and so on its density:

```@example own
notebook = add_reference!(
    db;
    database = "my_lab",
    title = "Laboratory notebook of the densimeter, 2026 (example)",
    year = 2026,
    authors = ["Alves, E."],
)

isotherm_433 = add_experiment!(notebook; components = ["ethanol"], name = "measurement-1")
```

The temperature is `"160 °C"` and the pressures are in bar; the package converts them to kelvin and kilopascal, the units of the archive, so your points sit next to the literature with no extra step. Uncertainties that are differences only change scale (0.02 °C is 0.02 K; 0.5 bar is 50 kPa), so they are given in the stored unit, here with ``k = 2``. `unc = "0.05 %"` is relative to the value:

```@example own
for (P, ρ) in (("350 bar", 683.0), ("450 bar", 696.0), ("550 bar", 707.5), ("650 bar", 717.5))
    add_measurement!(
        isotherm_433;
        property = "Mass density",
        unit = "kg/m3",
        value = ρ,
        temperature = "160 °C",
        pressure = P,
        unc = "0.05 %",                                  # of the value
        unc_k = 2,
        unc_temperature = UncertaintyTerm(0.02; k = 2),  # K (a difference: the same in °C)
        unc_pressure = UncertaintyTerm(50.0; k = 2),     # kPa
        phase = "Liquid",
        method = "Vibrating tube densimeter",
    )
end

table(points(db; source = "my_lab"))
```

Check the table: 433.15 K and 35 000 kPa, whatever units were typed (the table can show other units, see the figures below). Density grows with pressure, as ``\kappa_T`` says, and the growth slows down, because the liquid is already more compact. A decrease with pressure would be a reason to check the input.

### The second isotherm and the names of the experiments

The second isotherm is another experiment of the same notebook. **Every experiment has a name**, so it can be found among many. Without `name` the package writes one, `<database>_yyyy_mm_dd_HH:MM`, followed by `_<compound>` for a pure substance; the two isotherms are called `measurement-1` and `measurement-2`, as they would be in the text of the article:

```@example own
isotherm_473 = add_experiment!(notebook; components = ["ethanol"], name = "measurement-2")

for (P, ρ) in (("350 bar", 636.0), ("450 bar", 652.0), ("550 bar", 666.0), ("650 bar", 678.5))
    add_measurement!(
        isotherm_473;
        property = "Mass density",
        unit = "kg/m3",
        value = ρ,
        temperature = "200 °C",
        pressure = P,
        unc = "0.05 %",
        unc_k = 2,
        unc_temperature = UncertaintyTerm(0.02; k = 2),
        unc_pressure = UncertaintyTerm(50.0; k = 2),
        phase = "Liquid",
        method = "Vibrating tube densimeter",
    )
end

experiment_names(points(db; source = "my_lab"))   # the names of the experiment of each point
```

### Editing what you typed

**Question: how do I correct what I typed?** [`update_points!`](@ref) changes columns of a selection with a number, a vector or a function of the current value; [`remove_points!`](@ref) removes a selection. Two example corrections: every density multiplied by 1.0004 (a calibration factor), and one point removed (200 °C, 450 bar). Like [`move_reference!`](@ref) and [`publish!`](@ref), `remove_points!` only reports what would go unless `confirm = true`.

| Route | Advantage | Disadvantage |
| :-- | :-- | :-- |
| `update_points!` / `remove_points!` | One call for any selection; recorded in the audit log | Works on points already in the database |
| Fix the spreadsheet and import again | The file stays the record of what was entered | The corrected points are added next to the old ones as duplicates (see [Repeated points](@ref repeated_points)); the old ones still have to be removed |
| `remove_reference!` and add again | Cleanest when the whole article is wrong | Everything of that reference has to be entered again |

```@example own
density = points(db; source = "my_lab", property = "Mass density")
update_points!(db, density; value = v -> v * 1.0004, on_conflict = :error)
```

```@example own
unstable = points(db; source = "my_lab", temperature = (472.0, 474.0), pressure = (44_000.0, 46_000.0))
remove_points!(db, unstable; confirm = true)
length(points(db; source = "my_lab"))
```

The changes are in memory, and each one is written to the audit log of the database when it is saved.

### Saving

Everything so far is in memory. [`save_database`](@ref) writes a database of your own to its folder, and it is read again, without a download, the next time [`database`](@ref) is called with the same folders:

```@example own
save_database(db, "my_lab")
```

## Your own measurements, with a spreadsheet

**Question: when is a spreadsheet better than code?** The package writes a template, you fill it in the units of the bench (each column has a unit menu), and the package reads it back, checks it and converts.

| Route | Advantage | Disadvantage |
| :-- | :-- | :-- |
| Code | Scriptable and reproducible; good for a program that produces points | Needs Julia; a typing mistake is found only when the call runs |
| Spreadsheet | Familiar to whoever collects the data; menus for units, properties and phases; `only_check` lists every problem with its cell before anything is added | One experiment per sheet, up to 200 points; the sample data (purity, supplier) are read but not stored yet |

The example is a second set of points, a **volumetric heat capacity** measured by a micro DSC (``\rho\, c_p``), entered through Excel. The spreadsheet functions load with the extension that is activated by loading `XLSX`:

```@example own
using XLSX   # loading it activates the spreadsheet functions

template = joinpath(root, "template.xlsx")
export_template(db, template; experiments = 2)
isfile(template)
```

The file has these sheets:

| Sheet | What you fill in |
| :-- | :-- |
| `Guide` | nothing: it explains the colours and lists your databases and the properties you can use |
| `Reference` | the target database, its kind (Literature or User), the DOI, the authors, the title and the compounds |
| `EXP-1`, `EXP-2`... | one experiment each: name, property, phase, method, components, composition scale, and below it the **units** and the **uncertainty type** (absolute or relative in %) of each column |
| `PTS-1`, `PTS-2`... | the points of the experiment: the amounts, `T`, `P`, the value and the uncertainty of each (`u(x)`, `u(T)`, `u(P)`, `u(value)`), one point per row (up to 200). Under each header, `u given as` chooses *absolute* or *relative (%)* and `k` is the coverage factor of that column |

The three kinds of sheet, as the filled example [`example-own-measurements.xlsx`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/raw/main/docs/src/assets/example-own-measurements.xlsx) shows them. In `Reference` the target database (`my_lab`), its kind (User), the work (here a notebook, with no DOI) and the compounds with their samples:

![The sheet Reference: the target database, the work and the compounds of the example](../assets/template-reference.png)

In each `EXP-n` sheet, the experiment: what was measured, the system and, calculated by the template, the coverage of its points:

![The sheet EXP-1: the experiment of the example](../assets/template-experiment.png)

And in `PTS-n` the points, one per row, with the unit, how the uncertainty is given (absolute or relative) and the coverage factor of each column. The temperature of this bench is in °C and the uncertainty of the value is relative, in %:

![The sheet PTS-1: three points with their uncertainties](../assets/template-points.png)

(The pictures are the example file drawn by LibreOffice; Excel shows the same cells.)

Only the input cells (the colours are explained in the `Guide`) are editable; the rest is protected. Property, method, phase, sample source, supplier, purity analysis, purification, units and scale are menus: the values already used in your databases come first (most used first), then generic choices, so a new point most likely joins what exists. Method and supplier also accept free text. Open `template.xlsx`, fill it in and save, or start from one of the examples:

- [`example-literature.xlsx`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/raw/main/docs/src/assets/example-literature.xlsx): the hypothetical article above plus a pure-water experiment (nine points), target `literature`, temperatures in K with `u(T)`, `u(P)` and `u(w)` as expanded uncertainties (``k = 2``).
- [`example-own-measurements.xlsx`](https://github.com/Eduardo-BDMAlves/ThermophysicalDB.jl/raw/main/docs/src/assets/example-own-measurements.xlsx): the volumetric heat capacity of ethanol and of water (a check of the instrument), temperatures in °C (six points), target `my_lab`. The ethanol sheet gives `u(T)` in °C, which is a difference; the water sheet gives `u(T)` and `u(P)` as relative (`%`), which the package takes of the value in K and kPa.

### Check before importing

**Question: is the file valid?** [`import_template`](@ref) with `only_check = true` reads the file and reports every problem with its cell, **without adding anything**, not even the database named in the file. A file with a wrong date, an unknown unit and a missing component gives all three at once. The report also says whether the data could be written as a valid ThermoML file and, when not, which criteria fail (listed at the end of this page):

```@example own
example = pkgdir(ThermophysicalDB, "docs", "src", "assets", "example-literature.xlsx")

report = import_template(db, example; only_check = true)
(
    ok = report.ok,
    imported = report.imported,
    points = report.points,
    problems = report.problems,
    thermoml_compatible = report.thermoml_compatible,
    thermoml_failures = report.thermoml_failures,
)
```

`ok = true` means that the file can be imported, not that it was: `imported` is `false`, and `points(db; source = "literature")` would still say that no such database exists.

### Import

When the report is clean, the same call without `only_check` adds the points; its result has the same `thermoml_compatible` and `thermoml_failures`, with `imported = true`. The database comes from the sheet `Reference` (created if it does not exist), so a single call can take several files, each for its own database:

```@example own
result = import_template(db, example; warn_duplicates = false)
result.points
```

```@example own
own = pkgdir(ThermophysicalDB, "docs", "src", "assets", "example-own-measurements.xlsx")
import_template(db, own; warn_duplicates = false).points
```

```@example own
points(db; source = "my_lab")
```

### Repeated points

**Question: what if the same points are entered twice?** The example file describes the article that was typed by hand at the start, so those points are now in two databases, `papers` and `literature`. Nothing is removed: [`duplicates`](@ref) lists the pairs, [`conflicts`](@ref) those that disagree beyond their uncertainties, and a selection keeps one copy of each by default (`duplicate = true` shows all). Importing the same file again does the same: the points enter the database and the later copy is left out of selections.

```@example own
duplicates(db)
```

What the template accepts and checks:

- the composition scales *Mole fraction*, *Mass fraction*, *Molality* and *Amount concentration*, and the unit chosen for the amounts must belong to the scale (mol/kg for a molality, not mol/L);
- a **relative** uncertainty (%) is turned into an absolute one with the value of each point, and the coverage factor goes with it; for `u(T)` the percentage is taken of the temperature in K (also when the column is in °C or °F), see [A percentage of a temperature is taken of the absolute scale](@ref);
- an **absolute** `u(T)` or `u(P)` is a difference in the unit of its column (0.05 degC is 0.05 K), and an absolute `u(x)` is in the unit of the amounts;
- several files of the same work (the same DOI, or the same first author and year) are joined into one reference: the compounds are matched by name and the experiments are put one after the other.

!!! warning "Not stored yet"
    The note column, the sample data of the `Reference` sheet (purity, supplier...) and the "where in the article" fields are read but **not stored yet**. The import says so with a warning and in `result.ignored`; nothing is lost silently.

## Naming the experiments

**Question: how do I find, later, the experiments of one work among all of them?** Two experiments of the same property, instrument and compound differ only in what you decided to do with them, and that is recorded in **names**. A name is a label on an *experiment* (not on a single point). [`points`](@ref) can search by it, a publication lists it, and it travels with the experiment when it moves to another database.

Every experiment has at least one name (see above). [`add_name!`](@ref) adds another to the experiments of a selection and keeps the existing ones, so one name can mark a group without removing the name of an experiment. Here the two density isotherms get one name (a group of experiments), and the heat-capacity experiments another:

```@example own
density = points(db; source = "my_lab", property = "Mass density")
add_name!(density, "density-isotherms")
```

```@example own
heat_capacity = points(db; source = "my_lab", property = "Heat capacity at constant pressure per volume")
add_name!(heat_capacity, "cp-micro-dsc")

experiment_names(points(db; source = "my_lab"))
```

Each point now lists the names of its experiment. `experiment` is a filter of [`points`](@ref) and takes a name, a `Regex` or a vector of names:

```@example own
table(points(db; experiment = "density-isotherms"))
```

### Changing and removing names

**Question: how do I change a name safely?** [`modify_name!`](@ref) renames a name in the whole database (every experiment that has it, and the publications that cite it follow, see below) or, with a selection, only on its experiments. [`remove_name!`](@ref) removes one name, several (a vector) or all (`true`) from a selection. As with [`remove_points!`](@ref), nothing happens unless `confirm = true`, and the call reports what would change, so a name that marks fifty experiments is not changed by accident:

```@example own
modify_name!(db, "cp-micro-dsc", "heat-capacity")                  # what would change
```

```@example own
modify_name!(db, "cp-micro-dsc", "heat-capacity"; confirm = true)
add_name!(points(db; experiment = "heat-capacity"), "check")        # a second name
remove_name!(points(db; experiment = "check"), "check"; confirm = true)
experiment_names(points(db; experiment = "heat-capacity"))
```

The same functions work on experiments of the ThermoML archive: `add_name!` on a selection of the archive labels "the ones I compare with" (the archive is not changed; the names are kept in a file beside it). A name can also be given when an experiment is added, with `name`, as in the next section.

### An experiment that the article does not use

One more point, at 180 °C and 500 bar (also inside the region), is measured but will not be in the article. It is `measurement-3`, and the publication below does not list it. A database holds everything that was measured, and the names say which experiments go into the article:

```@example own
later = add_experiment!(
    add_reference!(db; database = "my_lab", title = "Laboratory notebook, autumn (example)", year = 2026),
    components = ["ethanol"],
    name = "measurement-3",
)
add_measurement!(
    later;
    property = "Mass density",
    unit = "kg/m3",
    value = 681.0,
    temperature = "180 °C",
    pressure = "500 bar",
    unc = "0.05 %",
    unc_k = 2,
    method = "Vibrating tube densimeter",
)
length(points(db; source = "my_lab"))
```

## Calling your data "This work"

**Question: how do I mark the points of one article as "This work" when the database holds more?** Every output (table, figure, export) sorts its points into three groups:

- **"This work"**: the points of the article that you are writing, the ones the output is about;
- **"Own data"**: points that you measured (they are in your `:user` databases) but that are not part of the article, for instance a test run or an experiment that was left out;
- **"Literature"**: everything else, that is, the ThermoML database and the other sources.

The argument `this_work` says which points are the first group; the other two follow from where the points come from. The article is described by a **publication**: its title, authors, year, ... together with the names of the experiments that are its data. There are four ways to give `this_work`, from the one that needs nothing to the one that asks for the most:

| `this_work =` | "This work" is | Advantage | Disadvantage |
| :-- | :-- | :-- | :-- |
| `:auto` (default) | The experiments of the publication of the database, when it has exactly one; no publication means no "This work" | Nothing to type | With two or more publications an export refuses to guess and a table or a figure marks none, so one has to be named |
| `true` / `false` | `true`: every point of your `:user` databases, with no publication needed. `false`: no point | Simple when everything that you measured is the article | The group "Own data" is empty, so an experiment that you forgot to leave out is not noticed |
| `"ethanol-article"` or a `Publication` | The experiments that the publication lists | Says exactly which experiments are the article, so one that is not listed shows as "Own data"; follows renames; works across databases | The publication has to be created first (next section) |
| A selection of points, such as `points(db; source = "my_lab", temperature = (300.0, 400.0))` | Exactly those points | No publication; any criterion that `points` accepts | It is not recorded anywhere, so the same selection has to be repeated in every table, figure and export |

How to choose: with a single article and a single database, `:auto` is enough. If everything in your databases is the article, `true` is the shortest. When some measurements are not in the article, or the article has the data of several databases, a publication is the option that keeps the answer written down and checkable; a selection of points is the quick one for an exploration that will not be repeated.

### The publication of the article

A [`Publication`](@ref) has the fields of an article (title, authors, year, ...) and, in `experiments`, the names of the experiments that are its data. Here the article reports the two density isotherms and the heat capacities; `measurement-3` is left out on purpose:

```@example own
add_publication!(
    db,
    Publication(;
        name = "ethanol-article",
        title = "Density and heat capacity of ethanol at high temperature and pressure (example)",
        authors = ["Alves, E."],
        year = 2026,
        experiments = ["measurement-1", "measurement-2", "heat-capacity"],
    ),
)
publications(db)
```

A database usually has one publication at a time, the article that is being written; a second one is only needed when the same database holds the data of two articles (a measurement campaign that gives two papers, for instance). A publication refers to **names**, not to points: measuring more, adding a name or renaming one does not break it (a name that a publication uses cannot be removed), and the experiments of one article can be in several databases.

### In a table

`this_work = "ethanol-article"` in [`table`](@ref), in figures and in exports says which points are "This work" in that output. Points of your databases that are not in the publication are "Own data", and the literature is "Literature":

```@example own
mine = points(db; source = "my_lab", property = "Mass density")
t = table(mine; this_work = "ethanol-article")
unique(zip(t.work, t.temperature, t.pressure))
```

The point at 180 °C (453.15 K) is in the selection and in the database, and it is "Own data": `measurement-3` is not in the publication. That is what the group is for: the points that you measured and that the article does not use, either on purpose or because an experiment was forgotten in the list.

### In a figure

**Question: how do I show new data against the literature?** The points of the publication are one group, drawn on top and larger than the others, with the publication label in the legend. With `marker_by = :work` the literature is also one group, instead of one marker per article (twenty articles are a legend nobody reads). The marker of "This work" is set by `highlight_marker` in [`plot_style`](@ref), here a hexagon; the colour of every marker is the density, so new points are read against their neighbours. The figures have a faint grid (`plot_style(grid = false)` removes it), with lines between the labelled ticks, to read positions:

```@example own
density_all = points(db; component = "ethanol", pure = true, property = "Mass density")
plot_xpt(
    density_all;
    this_work = "ethanol-article",
    marker_by = :work,
    style = plot_style(highlight_marker = :hexagon),
    xunit = "°C",
    yunit = "bar",
    yscale = :log10,
    region = gap,
    backend = :makie,
    size = (760, 460),
)
```

The 180 °C point is in the database but not in the publication, so it is not highlighted. To see the values, keep the literature around the bench conditions (`temperature = (380.0, 480.0)`, in kelvin) and draw isotherms. This figure uses other units than the first: pressure in bar on a logarithmic x axis and density in g/cm³; every figure converts to the unit requested (`xunit`, `yunit`, `cunit`):

```@example own
nearby = points(
    db;
    component = "ethanol",
    pure = true,
    property = "Mass density",
    temperature = (380.0, 480.0),
)
plot_isotherms(
    nearby;
    this_work = "ethanol-article",
    marker_by = :work,
    style = plot_style(highlight_marker = :hexagon),
    xunit = "bar",
    xscale = :log10,
    yunit = "g/cm3",
    backend = :makie,
    size = (760, 460),
)
```

Each colour is one temperature (in kelvin, the unit of the data, since `cunit` was not given). If the new isotherm follows the trend of the literature, its points lie on the line of the points around them; if not, either the measurement or the article has a problem, and the figure is the quickest way to see it.

### The tables and the references of the paper

**Question: how does the paper cite the data?** A paper that contains its own data does not cite itself, but the articles it compares with belong in its bibliography. The publication records how its data are referred to, and the export builds the references from the selection. `cite` is stored in the `Publication`, and each export can choose again:

| `cite` | The `reference` column and the references table | The `.bib` | For |
| :-- | :-- | :-- | :-- |
| `:label` (default) | "This work" | no entry | the paper that publishes the data: it does not cite itself |
| `:unpublished` | the key of an `@unpublished` entry | that entry | an internal report, or a paper that cites your unpublished work |
| `:published` | the key of the article of the DOI | the entry of the DOI, from the resolver and completed with the fields of the publication | once the paper is out (needs `doi`) |

```@example own
comparison = points(db; component = "ethanol", pure = true, property = "Mass density")
out = mktempdir()

export_points(joinpath(out, "article"), comparison; this_work = "ethanol-article", formats = (:csv, :tex))
write_references(joinpath(out, "article_refs"), comparison; this_work = "ethanol-article", online = false, cache = false, progress = false)
sort(readdir(out))
```

A selection of several databases is written as one list: the points of each database one after the other in the same file (header once), the articles of all of them in one `.bib` (an article held by two databases with the same DOI is one entry), and one row of the references table for each property of your data. The ThermoML formats are for one database: export each part of `parts(view)`. The file has what the selection has: the 180 °C point is in the first export, as "Own data", and the selection by name leaves it out:

```@example own
only_article = points(db; experiment = ["measurement-1", "measurement-2", "heat-capacity"])
export_points(joinpath(out, "article_only"), only_article; this_work = "ethanol-article", formats = (:csv,))
```

### The same settings for the whole session

**Question: how do I make the tables and the figures of an article agree without repeating the arguments?** Three settings decide what a table, an export or a figure writes about your data: `this_work` (which data are the publication), `cite` (how the exports refer to them) and `label_style` (how a reference is written). `work_defaults` sets them once for the session, and every call that does not give its own follows them:

```@example own
work_defaults(this_work = "ethanol-article", label_style = :author_year)
export_points(joinpath(out, "session"), comparison; formats = (:csv,))
plot_xpt(comparison; marker_by = :work, backend = :makie, size = (760, 460))
```

| Way | Advantages | Disadvantages |
| :-- | :-- | :-- |
| An argument in each call | Explicit; the call says everything | Repeated; one call that forgets it writes a different label |
| `work_defaults(...)` at the start | One place; the tables of the references and the legends of the figures write the same text | State of the session: `work_defaults()` shows what is in force |
| The `Publication` in the database | Travels with the database; `cite` and the data that are "This work" are stored | Not for taste (`label_style`); it says nothing about the figures of another article |

An argument of a call wins over `work_defaults`, and `work_defaults` wins over what the database stores. The settings return to their starting values when the package is loaded and at each call of `database()`, and `reset_work_defaults!()` does it by hand. The first time a call uses a setting that is not the starting one, a message says so.

```@example own
reset_work_defaults!()
```

## When the article is published

**Question: how do my points become literature?** They stay in `my_lab` while they are yours. Once the article has a DOI they are literature: others can cite them, and later figures draw them like any article, with its reference. Databases never mix, so the move is explicit, and each function only reports what it would do until `confirm = true`:

| Function | Moves | Use when |
| :-- | :-- | :-- |
| [`publish!`](@ref) | The data of one publication (or of a selection) into a literature database, with the reference built from the DOI | The article is out: the usual case |
| [`move_experiments!`](@ref) | The experiments selected by name or selection; if only some points of an experiment are selected, they are copied and the others stay | You reorganise your own databases, with no DOI involved |
| [`move_reference!`](@ref) | A whole reference, with its experiments | A typed article was created in the wrong database |

The article is out. The destination is a literature database for your published data (a new one, because `papers` holds typed articles; any existing one works):

```@example own
add_database!(db, "papers_lit"; kind = :literature, dir = root)
```

First, what would happen. Check that the number of points and experiments matches the article; nothing changes yet:

```@example own
plan = publish!(db, "ethanol-article"; doi = "10.5555/example.2026.100", to = "papers_lit", online = false)
(plan.published, plan.points, plan.experiments, plan.references)
```

Then do it:

```@example own
publish!(db, "ethanol-article"; doi = "10.5555/example.2026.100", to = "papers_lit", online = false, confirm = true)
length(points(db; source = "papers_lit")), length(points(db; source = "my_lab"))
```

The points are now literature, with the reference of the article (its DOI), and are found by the name they kept. The 180 °C point (`measurement-3`) is still in `my_lab`, as "Own data":

```@example own
points(db; experiment = "measurement-1")
```

```@example own
publications(db)
```

`publish!(db; doi = ...)` with no name publishes all the data of your databases, the publication of [`set_publication!`](@ref), for when everything measured is one article; `publish!(db, selection; doi = ...)` takes any selection. The moves are in memory until [`save_database`](@ref), which writes the audit log of the move in both databases.

## What a reference needs

Two levels, two different questions. What the **package** needs to store a reference: when something is missing, the import refuses and lists the cell, and nothing is added. What **ThermoML** needs to write the same data as a valid ThermoML file: the package stores the data anyway, and `thermoml_failures` lists what fails, so it can be fixed now or later. Both apply to the spreadsheet and to the functions (`add_reference!`, `add_experiment!`, `add_measurement!`, `add_reference_data!`).

### Required to add a reference to a database

| Item | Where in the sheet | Rule |
| :-- | :-- | :-- |
| Database | `Reference!C5` (or `database = ...`) | A name that starts with a letter or a digit and has letters, digits, `_`, `.`, `-` or a space; it is created if it does not exist; `thermoml` is the archive's. |
| Kind of data | `Reference!C6` | `Literature` or `User`; it must be the kind of a database that already exists. |
| Identification of the work | `Reference!C9:C12` | The DOI, or the authors, or the title (at least one). |
| Year | `Reference!C14` | Required when there is no DOI; a whole number between 1500 and 2200. |
| Experiments | `EXP-n`, `PTS-n` | At least one experiment with at least one point; each has a name (`EXP-n!C5`) and the property (`C6`). |
| Components | `EXP-n!C12:E12` | From 1 to 3, filled from the first cell on, each one listed in the compounds of the `Reference` sheet (once) and identified by InChIKey, CAS number or exact name in the compound database. |
| Composition scale | `EXP-n!C15` | Needed for a mixture: mole fraction, mass fraction, molality or amount concentration; the unit of the amounts has to belong to the scale (mol/kg for a molality, not mol/L). |
| Value of each point | `PTS-n`, `value` | A finite number, in the unit of its column; a relative uncertainty needs it as a number. |
| Temperature and pressure | `PTS-n`, `T`, `P` | Optional; if given, ``T > 0`` K and an absolute ``P \ge 0`` (a gauge pressure is refused). |
| Uncertainties | `PTS-n`, `u(...)` | Optional; if given, a number that is not negative, with its `k` (row 7) as a number greater than zero. |

### Required by ThermoML (reported in `thermoml_failures`)

| Criterion | Rule | Why |
| :-- | :-- | :-- |
| Citation | The DOI, or the authors, the title and the year | The ThermoML citation has to identify the work; the file of an article is named by its DOI. |
| Property | A name in the ThermoML list (as the archive writes it; the sheet `Properties` shows them) | The schema accepts only the names of its list, each with its unit; the package converts the unit. |
| Phase | One of the ThermoML phases (`Liquid`, `Gas`, `Crystal`, `Glass`, `Solution`, `Ideal gas`...) or empty | The schema enumerates the phases. |
| Composition of a mixture | In every point, the ``N - 1`` amounts of a system of ``N`` components | Without the composition the state of the mixture is not defined. |
| Coverage of an uncertainty | A coverage factor ``k`` or a level of confidence with every uncertainty of the value | An expanded uncertainty is meaningless without how it was expanded. |

The package derives the rest when it writes the file, so you do not have to give it: the number of significant digits of every value (counted from the number as written), the free text `method not stated` when the method is empty, the compound numbers of the file, and the units of the schema.
