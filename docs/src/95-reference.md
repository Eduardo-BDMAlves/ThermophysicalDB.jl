```@meta
CurrentModule = ThermophysicalDB
```

# [API reference](@id reference)

Everything exported by ThermophysicalDB.jl, grouped by purpose. The functions of the last section are not exported and are subject to change; they are documented for contributors.

## Getting the database

```@docs
ThermophysicalDB
```

```@docs
database
check_update
update_database!
ensure_archive
install_archive!
```

## Where the data are stored

```@docs
database_dir
set_database_dir!
reset_database_dir!
```

## Selecting and extracting points

```@docs
points
mixture
pure_component
Overlap
overlap
Base.union(::ThermophysicalDB.Selection, ::ThermophysicalDB.Selection)
Base.intersect(::ThermophysicalDB.Selection, ::ThermophysicalDB.Selection)
Base.setdiff(::ThermophysicalDB.Selection, ::ThermophysicalDB.Selection)
find_compounds
ThermophysicalDB.CompoundMatches
phases
measurement_methods
measured_properties
DataView
table
PointTable
column_unit
Base.sort(::ThermophysicalDB.PointTable)
Base.sort!(::ThermophysicalDB.PointTable)
Base.sortperm(::ThermophysicalDB.PointTable)
sample_table
purity_step_table
condition_table
state_table
state_column
has_state
state_of
compound_kind_table
cas_text
equations
```

## Composition scales

```@docs
convert_composition
COMPOSITION_SCALES
CompositionConversion
```

## Several databases

```@docs
Database
Member
members
add_member!
remove_member!
member_dataset
DatabaseView
parts
add_database!
add_reference!
add_experiment!
add_measurement!
add_reference_data!
update_points!
remove_points!
remove_reference!
export_template
import_template
add_template_experiments!
TemplateData
TemplateExperiment
save_database
export_database
import_database!
remove_database!
clear_database!
created_at
modified_at
set_priority!
Publication
set_publication!
add_publication!
add_to_publication!
remove_from_publication!
remove_publication!
publications
add_name!
modify_name!
remove_name!
experiment_names
move_reference!
move_experiments!
publish!
publication
databases_dir
resolve_compound
ReferenceRef
ExperimentRef
duplicates
conflicts
DuplicateRules
data_corrections
DataCorrection
DuplicateReport
ThermophysicalDB.Registry
ThermophysicalDB.Catalog
ThermophysicalDB.loaded_tables
ThermophysicalDB.LAZY_FIELDS
```

## Compounds and their identifiers

```@docs
compound_database
lookup_compounds
compound_record
molar_mass
link_compounds!
link_compounds
link_table
forget_choices!
register_compound!
save_compounds
fetch_pubchem!
prefetch_compounds!
pubchem_rate!
ThermophysicalDB.PubChemError
ThermophysicalDB.CompoundRecords
ThermophysicalDB.CompoundLinks
CompoundDB
```

## Uncertainty terms of your data

```@docs
set_uncertainty!
UncertaintyTerm
UncertaintyRecord
uncertainty_table
expanded_uncertainty
```

## Audit log

```@docs
audit_log
verify_audit_log
audit_checkpoint
```

## ThermoML files

```@docs
read_thermoml
add_thermoml!
check_thermoml
thermoml_files
ThermoMLCheck
ThermoMLIssue
```

## Exporting points

```@docs
export_points
thermoml_phases
thermoml_phase
ThermophysicalDB.ExportReport
```

## References of a selection

```@docs
bibtex
write_bibtex
reference_summary
latex_table
markdown_table
csv_table
write_references
ThermophysicalDB.ReferenceSummary
ThermophysicalDB.BibtexReport
```

## Figures

```@docs
plotdata
model_label
reference_label_texts
plot_comparison
plot_isotherms
plot_isobars
plot_parity
plot_residuals
plot_xpt
plot_facets
plot_by_reference
plot_pxy
plot_txy
plot_xy
plot_saturation
plot_deviation_map
ModelComparison
model_scores
plot_scorecard
plot_deviation_cdf
plot_deviation_trend
plot_reference_scores
plot_subset_scores
plot_excess
plot_ternary
ternary_phases
plot_history
plot_years
EquilibriumPoints
equilibrium
plot_comparison!
plot_isotherms!
plot_isobars!
plot_parity!
plot_residuals!
plot_xpt!
plot_facets!
plot_by_reference!
plot_pxy!
plot_txy!
plot_xy!
plot_saturation!
plot_deviation_map!
plot_excess!
plot_ternary!
plot_years!
render
PlotData
FigureSpec
plot_defaults
reset_plot_defaults!
work_defaults
reset_work_defaults!
plot_style
PlotStyle
axis_label
register_symbol!
deviation
DeviationSpec
PropertyDeviations
```

## Models

```@docs
AbstractModel
FunctionModel
evaluate
evaluate!
model_args
supports_property
takes_states
state_pressure
state_molar_mass
model_components
mixture_property
with_vle
MultifluidSpec
MultifluidPure
MultifluidPair
MultifluidDeparture
multifluid_pairs
with_fitted_pairs
with_estimated_pairs
save_multifluid
load_multifluid
departure_problem
fit_departure
DepartureFit
fit_multifluid
MultifluidFit
```

### Data and loss of a fit

```@docs
fit_data
FitData
FitGroup
split_by_reference
tie_lines
TieLines
points(::TieLines)
tie_line_property
AbstractLoss
SquaredLoss
HuberLoss
fit_loss
fit_residuals
```

### Parameters and problem of a fit

```@docs
ParameterSpace
free_names
free_initial
free_lower
free_upper
parameter_values
FitProblem
build_model
objective
subset_losses
```

### Equations of state as models

```@docs
ClapeyronModel
component_molar_mass
component_inchikey
ElectrolyteModel
ClapeyronRecipe
PairParameter
OwnParameter
FitConstraint
AugmentedLagrangian
constraint_report
pair_parameter
PropertySpec
register_property!
register_derived!
registered_properties
property_spec
```

## Detecting outliers

```@docs
find_outliers
reasons
diagnostics
esd
ThermophysicalDB.esd_critical_values
ThermophysicalDB.OutlierResult
```

## The dataset

```@docs
Dataset
```

## Internals

These docstrings document the implementation. They are not part of the public interface and may change in any release.

```@autodocs
Modules = [ThermophysicalDB]
Public = false
Filter = x -> !any(y -> x === y, (ThermophysicalDB.Dataset, ThermophysicalDB.TemplateData, ThermophysicalDB.TemplateExperiment, ThermophysicalDB.CompoundMatches, ThermophysicalDB.CompoundLinks, ThermophysicalDB.CompoundRecords, ThermophysicalDB.PubChemError, ThermophysicalDB.ExportReport, ThermophysicalDB.ReferenceSummary, ThermophysicalDB.BibtexReport, ThermophysicalDB.OutlierResult, ThermophysicalDB.Registry, ThermophysicalDB.Catalog, ThermophysicalDB.loaded_tables, ThermophysicalDB.LAZY_FIELDS, Base.union, Base.intersect, Base.setdiff, Base.sort, Base.sort!, Base.sortperm))
```

### Running a fit

```@docs
FitResult
fit_parameters
fit_pairs
search_problem
RobustSolution
SolverChain
FitPlan
HelmholtzPlan
MultifluidPlan
fit_plan
edit_plan
ThermophysicalDB.PROPERTY_WEIGHTS
fit_problem
fit_model
FitLog
ChainStage
LevenbergMarquardtStage
TensorGaussNewtonStage
NewtonStage
ChebyshevStage
SolverStage
InterpolatedGaussNewtonStage
fit_backend
group_report
fit_report
FitReport
property_function
FittedFunction
table_string
bound_report
balance_report
group_scales
with_balance
FitHistory
point_loss
critical_constants
CriticalConstants
CriticalValue
weighted_mean
default_parameters
parameter_catalogue
ParameterCatalogue
CatalogueEntry
fit_families
compare_fits
FitComparison
fitted_models
fitted_names
```

### Empirical Helmholtz equations

```@docs
HelmholtzTerms
term_counts
with_coefficients
unit_derivatives
unit_third_derivative
LinearConstraints
critical_point_constraints
constraint_violation
stability_constraints
heat_capacity_constraints
maxwell_row!
solve_helmholtz_qp
helmholtz_ideal_row!
residual_derivatives
helmholtz_fluid
helmholtz_template
unit_matrix!
helmholtz_row!
helmholtz_step
HelmholtzStep
fit_helmholtz
refine_helmholtz
helmholtz_optimality
HelmholtzFit
conditioning
helmholtz_covariance
fit_uncertainty
FitUncertainty
```

### Equations of a fit in ThermoML

```@docs
EquationSpec
add_equation!(::ThermophysicalDB.Dataset, ::Integer, ::ThermophysicalDB.EquationSpec)
add_equation!(::ThermophysicalDB.EquationTable)
equation_spec
```

### Options and statistics of a fit

```@docs
AbstractFitOptions
DataOptions
ParametersOptions
HelmholtzOptions
SolverOptions
RobustOptions
SaturationOptions
IdealOptions
ConstraintOptions
SelectionOptions
BalanceOptions
GlobalizationOptions
RefinementOptions
update_options
to_dict
from_dict
write_options
read_options
CriticalRegion
ReportOptions
FitStatistics
fit_statistics
auto_deviation
positive_property
region_context
HelmholtzReport
```
