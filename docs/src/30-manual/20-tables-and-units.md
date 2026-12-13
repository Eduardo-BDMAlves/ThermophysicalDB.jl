```@meta
CurrentModule = ThermophysicalDB
```

# [Tables, units and Unitful](@id tables_units)

A selection becomes data you can compute with in two steps: [`table`](@ref) turns it into columns, and the unit options decide how those columns express the numbers.

```@setup tab
Main.DocsSetup.activate!()
```

```@example tab
using ThermophysicalDB, Unitful, DataFrames

db = database(progress = false)
v = points(db; component = "water", exact = true, property = "Vapor or sublimation pressure",
           temperature = (20u"°C", 30u"°C"))
```

## Columns

`table(v)` returns a [`PointTable`](@ref): a wrapper of a `NamedTuple` whose fields are plain vectors of equal length, one row per point. `t.temperature` and `t[:temperature]` are the same vector (see [Indexing a table](@ref) below).

```@example tab
t = table(v)
keys(t)
```

| Column | Type | Meaning |
| :-- | :-- | :-- |
| `source`, `doi` | `String` | database and article the point comes from |
| `year` | `Int16` | publication year |
| `components`, `xkind` | `String` | the system, as `"a + b"`, and the kind of composition (`"Mole fraction"`, `"Molality, mol/kg"`, …) |
| `property`, `method`, `phase` | `String` | what was measured, the experimental method and the phase |
| `temperature`, `pressure` | `Float64` | state conditions, in K and kPa (Pa with `units = :si`) |
| `x1`, `x2`, `x3` | `Float64` | composition of each component, in the order of `components` |
| `value`, `unit` | `Float64`, `String` | the measured value and its unit |
| `unc`, `unc_k`, `unc_level` | `Float64` | uncertainty as published, its coverage factor and its level of confidence (as a fraction) |
| `unc_k2` | `Float64` | expanded uncertainty restated at ``k = 2`` |

An absent number is always `NaN`, never `missing`, so every numeric column stays a dense `Vector{Float64}` and arithmetic and plotting need no special handling. Use `isfinite` to keep the points that have a value:

```@example tab
count(isfinite, t.unc_k2), length(t.unc_k2)
```

## Native units or SI

By default `value`, `unc`, `unc_k2` and `pressure` are reported in the unit of the source, written in the `unit` column. This is lossless and mirrors the publication. With `units = :si`, they are converted to the coherent SI unit of the same dimension:

```@example tab
native = table(v)
si = table(v; units = :si)

(native = (native.value[1], native.unit[1]), si = (si.value[1], si.unit[1]))
```

Temperatures are always kelvin, and compositions are never converted: `xkind` tells you what they express.

## Unitful columns

With `quantities = Unitful` (the module of the package, loaded with `using Unitful`), the columns `temperature`, `pressure`, `value`, `unc` and `unc_k2` hold `Unitful` quantities, so units travel with the numbers:

```@example tab
tu = table(v; quantities = Unitful)

uconvert.(u"°C", tu.temperature[1:3]), uconvert.(u"mbar", tu.value[1:3])
```

Vectors of quantities are fast only when every element has the same type, which means the same unit. That is why `quantities = Unitful` requires a selection with a single unit and tells you how to fix one that has several:

```@example tab
mixed = points(db; component = "water", exact = true, property = ["Mass density", "Viscosity"],
               temperature = (20u"°C", 30u"°C"))
try
    table(mixed; quantities = Unitful)
catch err
    println(sprint(showerror, err))
end
```

Narrow the selection by `property`, or leave `unitful` off and use the `unit` column, which handles any mixture of properties.

## Exact conversions

The package converts units on its own for the names of temperature and pressure (`reference_summary`) and for the unit catalog (`units = :si`). Nothing there is a typed-in decimal: each unit is written from its definition with rational numbers, so the inch is ``254/10\,000`` m, the pound is ``45\,359\,237/10^8`` kg, the standard gravity is ``980\,665/10^5`` m/s², and the psi is the pound-force per square inch derived from them, ``8\,896\,443\,230\,521/1\,290\,320\,000`` Pa. The rankine is exactly ``5/9`` K and the fahrenheit scale is the rankine scale shifted by 459.67 °R.

Conversions between units, such as °R to °F to °C to K, are composed in rationals, and the constants are rounded to `Float64` once, at the end. The result is the correctly rounded value of the exact conversion and no error accumulates along the chain. An arithmetic overflow throws an error and never gives a wrong number.

On a column the conversion is one pass over the data: the identity is a copy, a change of scale is a multiplication, and a scale with an offset (°C, °F) is one fused multiply-add. A difference of two values (an uncertainty) uses only the scale. After that, any other change of unit is left to the units package you use.

### The digits of a number

A number is stored as it was typed: `0.273233` is the `Float64` nearest to 0.273233 and is shown as `0.273233`, never as `0.27323300000000004`. A conversion of a number that you give (`"122.3 mW/m/K"`, a limit with a unit, a percentage of a value) is made on its decimal value and rounded once, so `122.3` mW/m/K is `0.1223` W/m/K and not a neighbour of it. In a table, the columns that come from a multiplication (`unc` and `unc_k2` after `units = :si`, a pressure in Pa, a composition in another scale) are cleaned of the noise that binary arithmetic leaves in the 16th and 17th digits: a result is rounded to 15 significant digits, the digits that every decimal number keeps in a `Float64`. Nothing is added to what the source gave, and a column that is not converted is not touched. Numbers with more than 15 real digits (a ratio such as 1/3) lose only the digits that were never significant.

## Another unit for a property

`unit` gives the value and its uncertainties in a unit of your choice, as long as it measures the same quantity and the selection has a single unit:

```julia
v = points(ds; property = "Thermal conductivity", component = "methane")
t = table(v; unit = "mW/m/K")
t = table(v; unit = "Btu/hr/ft/degF")      # engineering units
t = table(v; unit = u"mW/m/K")             # a unit object of Unitful: the columns are quantities
```

As text, the unit is read by the exact parser of the package. It understands the SI prefixes (`mbar`, `kJ/mol`, `cP`, `mmol/L`), products and quotients, integer powers (`m2`, `ft2`) and the symbols `Pa`, `bar`, `atm`, `torr`, `mmHg`, `psi`, `inch`/`in`, `ft`, `yd`, `lb`, `lbf`, `min`, `h`/`hr`, `day`, `L`, `gal`, `P`, `St`, `cal` (thermochemical, 4.184 J), `cal_IT` (4.1868 J) and `Btu` (International Table Btu, 1055.05585262 J; `Btu_th` is the thermochemical one). The dimensions are compared first, so `"kPa"` for a conductivity is an error, and a string with the wrong dimension is reported with both units.

Inside a compound unit, `degC`, `degF`, `degR` and `Ra` are temperature intervals (1 K, 5/9 K), because a conductivity per degree has no offset. As the unit of a property in kelvin, `degC` and `degF` are refused: their offset belongs to temperatures, not to properties.

A unit object is converted by its package, which returns the factor once (Unitful gives an exact rational when it can); the conversion of the column is then the same single pass.

## Temperature and pressure in other units

`temperature_unit` and `pressure_unit` do the same for the columns `temperature` and `pressure`:

```julia
table(v; temperature_unit = "degC", pressure_unit = "bar")
table(v; temperature_unit = u"°F", pressure_unit = u"psi")     # Unitful quantities
```

A temperature scale with an offset is converted as ``y = a x + b`` with exact constants (``-273.15`` for degC, ``5/9`` and ``45967/180`` for degF), and every other temperature or pressure unit, however prefixed or composed (`"mK"`, `"mbar"`, `"N/m2"`, `"lbf/in2"`), is a change of scale. `pressure_unit` cannot be combined with `units = :si`.

The state columns of `states = true` (`mass_density`, `molar_volume`, ...) take other units the same way, by name, with `state_units`; with `quantities` they are quantities in their unit, and [`column_unit`](@ref) gives the unit of any column of the table as text:

```julia
t = table(v; states = true, quantities = Unitful,
          state_units = (; mass_density = "g/cm3", molar_volume = u"cm^3/mol"))
column_unit(t, :mass_density)   # "g/cm3"
```

## Who converts: this package or yours

When you give a unit object of Unitful (or another package), the package asks it for its text, for example `"mW m^-1 K^-1"`, and reads it with the exact parser. If every symbol is known, the conversion is done here with rational arithmetic, in one pass over the column, and your package only receives the converted numbers with the unit attached. If a symbol is not known (`erg`, `dyn`, ...), your package computes the factor or converts the numbers itself, and the result is as exact as that package is. DynamicQuantities and FlexUnits store quantities in SI and do not keep the written unit, so they always take the second path.

## What you give is converted the same way

A limit of `points`, a value or an uncertainty with a unit, and the units of `reference_summary` follow the same rule as the tables. The package asks the quantity for its unit as text and, if every symbol is known, converts the number here: the number is taken as the exact rational that the float is, the conversion is exact, and the result is rounded once. Only a unit with a symbol that is not known is converted by your package. So `77.0u"°F"` is 298.15 K and `1.0u"psi"` is exactly the correctly rounded kilopascal, not the value of Unitful's own approximation.

The names of a scale are aliases: `°C`, `degC` and `℃` are the same definition, as are `°F`, `degF` and `℉`, and `°R`, `degR`, `Ra`. A property that is a temperature (a critical temperature in kelvin, for example) can be asked in `degC` or `degF` with `unit`: the value gets the offset and the uncertainty only the scale, since an uncertainty of 0.01 °C is 0.01 K.

A quantity of the wrong dimension, such as `1u"m"` for a temperature, is an `ArgumentError` for every package of units.

## Other unit packages

`quantities` chooses the package that builds the columns, and the package must be loaded (the extension is activated by loading it):

```julia
using ThermophysicalDB, DynamicQuantities
t = table(v; quantities = DynamicQuantities)
```

| Package | Value of `quantities` | Notes |
|---|---|---|
| [Unitful.jl](https://github.com/JuliaPhysics/Unitful.jl) | `Unitful` | the unit is part of the type, so a column is as compact as a `Vector{Float64}` |
| [DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl) | `DynamicQuantities` | the unit is a value, and the quantities are converted to SI when they are built |
| [FlexUnits.jl](https://github.com/Deduction42/FlexUnits.jl) | `FlexUnits` | experimental; the quantities are converted to SI when they are built |

The data are stored as `Float64` in the units of the archive (K, kPa and the unit of each property); quantities exist only at the boundary of the package, when you give a limit and when you ask for a table. The limits of `points` and the units of `reference_summary` accept the quantities of any loaded package.

An uncertainty is an interval, not a point of a scale: ``0.01\,^\circ\mathrm{C}`` is ``0.01\,\mathrm{K}``. DynamicQuantities has no affine units, and FlexUnits applies the offset when the quantity is built, so write a temperature difference in K with these two.

## Another scale for the composition

The sources give the amount of each component in the scale they chose: mole fraction, mass fraction, molality, molarity and others. `x1..x3` of the table are as the source gave them and `xkind` says which scale. `composition = :mass_fraction` (any of [`COMPOSITION_SCALES`](@ref)) converts all the points to one scale, whatever scale each source used:

```julia
v = points(db; component = ["sodium chloride", "water"], exact = true)
t = table(v; composition = :mass_fraction, solvent = "water", compounds = cdb)
```

The conversion needs only what physics requires, and it never guesses:

- **Molar masses.** Mole fractions and mass fractions differ by the molar masses. They come from `molar_mass`, a dictionary such as `Dict("water" => 18.01528)` (yours wins), then from the compound database `compounds` (which includes what was fetched from PubChem), and with `fetch_molar_mass = true` a compound that the database does not know is asked from PubChem by its InChIKey. The network is not used otherwise.
- **Solvent.** The molality and the ratios are per amount of solvent, so the solvent has to be told (`solvent = "water"`); a source in molality does not state the amount of its solvent, and it is what is left. Only the components of the system are converted: a salt is one component, not its ions.
- **Density.** The molarity is moles per volume of *solution*. The volume depends on the density of the solution, which depends on the temperature, the pressure and the composition itself, so it has to be given (`density = 1070.0` kg/m3, or a vector with one value for each point). A density as a function of the state is prepared for and not accepted yet.

Mole fraction, mass fraction, molality and the ratios do not depend on temperature or pressure. A point that cannot be converted keeps `NaN`, a warning counts the points and says why, and `details = true` adds `composition_status` with the reason of each point (`:missing_molar_mass`, `:solvent_not_given`, `:missing_density`, `:no_composition`, ...). With `strict = true` the first problem is an `ArgumentError`. [`convert_composition`](@ref) also takes a vector with the amounts of one mixture, and `export_points` takes the same keywords; the ThermoML formats keep the composition as the source gave it.

## What the source says about the data

`table(v; details = true)` adds to every point what the article states about it, with the same convention for what it does not state (`NaN`, `""` or `-1`):

| Column | Content |
|---|---|
| `purity1`, `purity2`, `purity3` | final purity of the sample of each component, as a fraction |
| `purity_kind1`, ... | the basis of that purity: `mass`, `mole`, `volume` or `unspecified` |
| `purity_basis1`, ... | `supplier`, `measured` or `estimated` |
| `purpose` | purpose of the experiment, as the article declares it |
| `unc_method` | how the uncertainty was evaluated |
| `digits`, `temperature_digits`, `pressure_digits` | significant digits the article gave (`-1` when not given) |

The samples themselves, one row each, and their purification steps are available as tables with [`sample_table`](@ref) and [`purity_step_table`](@ref); both accept a dataset or a selection.

## Indexing a table

A [`PointTable`](@ref) is indexed like a data frame, and iterating it goes row by row. A column is the vector the table holds (not a copy); asking for rows copies them.

```@example tab
t = table(v)
t[:temperature]                  # the column, the same as t.temperature
```

```@example tab
t[3]                             # the third row, with every column
```

```@example tab
t[3, :temperature], t[:temperature, 3]   # one value: (row, column) or (column, row)
```

```@example tab
t[3, 5]                          # row 3, the fifth column (by position)
```

```@example tab
t[1:2, :temperature]             # the temperatures of the first two points
```

```@example tab
t[1:2]                           # a PointTable with the first two points
```

```@example tab
t[1:2, [:temperature, :value]]   # rows and columns at once
```

A `Bool` vector chooses rows (`t[t.temperature .> 300]`), `t[:, :value]` is a copy of a column, and `t[:temperature, end]` is the last temperature. `size(t)` is `(points, columns)`, `length(t)` the number of points and `keys(t)` the names of the columns. A row is a `NamedTuple`, so

```@example tab
for row in t[1:2]
    println(row.temperature, " K  ", row.value, " ", row.unit)
end
```

Showing the table prints a summary computed at that moment from its columns: the number of points, references and years, the systems, the range of each condition and, for every property and unit, how many points there are and their range.

```@example tab
t
```

## Sorting the points

`sortby` puts the points of a table in order, and `rev = true` reverses the direction. A key is a column name, a pair with a direction (`:desc` or `:asc`) or a list of them, the first being the most important:

```@example tab
table(v; sortby = :temperature, rev = true)
```

```@example tab
table(v; sortby = [:property, :temperature => :desc, :unc_k2])
```

The sort is stable (equal keys keep the order they had) and the points without a value for a key (`NaN`, empty text, an unknown year) always go last, in both directions, so asking for the smallest uncertainty never starts with a point that has none. `:relative_unc`, `unc_k2 / abs(value)`, is a key that is not a column: it has no unit, so it compares the uncertainty of points of different properties. Sorting by `:value`, `:unc` or `:unc_k2` points that have different units (a density and a pressure) compares unlike numbers and gives a warning; put `:property` first, or use `:relative_unc`.

There are two ways, with the same result:

| Where | How | Cost |
| :-- | :-- | :-- |
| Before the table is built | `table(v; sortby = ...)`, when every key is one of `year`, `doi`, `source`, `property`, `method`, `phase`, `temperature`, `pressure`, `value`, `unc`, `unc_k`, `unc_level`, `unc_k2` and `relative_unc` | only the key columns are computed and the table is built once, in its final order |
| In a table that exists | `sort(t; by = ...)` or `sort!(t; by = ...)`, or `table(v; sortby = ...)` with any other key (`components`, `x1`, `database`, the columns of `details = true`, ...) and for a selection of several databases | the table is copied once more, a column at a time |

```@example tab
t = table(v)
sort(t; by = [:property, :temperature])[1:3]
```

`sortperm(t; by)` gives only the order, to sort several tables the same way or to look at the first points (`t[sortperm(t; by = :relative_unc)[1:10]]`). `sort!(t; by)` sorts the table in place: it needs the order (8 bytes a point) and one spare column at a time instead of a copy of the table, which matters for a selection of millions of points. It changes the columns that `t.temperature` returns, so a column taken from the table, or another table that shares it (`t[[:temperature, :value]]`), is sorted too; the database is never touched, because `table` copies the data into columns of its own. The selection `v` is not reordered either; its order is the one that `union`, `intersect` and `setdiff` need.

## Missing values when a table is shown

The summary of a table ends with a line `missing` that counts the entries that the source does not give (`NaN` or empty text) in `temperature`, `pressure`, `value`, `unc`, `unc_k2`, `method` and `phase`, with their share of the points, or says `none`. The points that are listed after the summary mark such an entry with a blank cell and say so below the list. The compositions are not counted, because an empty `x2` is what a pure compound has.

```@example tab
t
```

## Tables.jl

A `DataView` is itself a [Tables.jl](https://tables.juliadata.org) source, and `table` returns a Tables.jl column table, so anything in the ecosystem accepts them directly:

```@example tab
df = DataFrame(v)
first(df[:, [:components, :property, :temperature, :value, :unit]], 4)
```

```julia
using CSV
CSV.write("water_vapor_pressure.csv", v)          # a selection is a table
CSV.write("water_si.csv", table(v; units = :si))  # so is the table
```

## Sources of the data

```@raw html
<details class="details custom-block"><summary>The articles behind the data of this page</summary>
```

```@example tab
Main.DocsCredits.credits(v, mixed)
```

The articles of the whole documentation, with a download of the BibTeX file, are in [Data credits](@ref data_credits).

```@raw html
</details>
```
