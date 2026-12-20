```@meta
CurrentModule = ThermophysicalDB
```

# [An empirical Helmholtz equation for water](@id tutorial_helmholtz_fit)

**Goal**: We want an *empirical Helmholtz equation of state* of a pure fluid, estimated from the points of the archive, that returns every thermodynamic property from a single function and that we can use in Clapeyron.jl as any other fluid. We build it for water and compare it, point by point, with IAPWS-95 [Wagner2002](@cite), the equation that the international standard uses for water.

**Why water?** The standard reference of carbon dioxide, the equation of Span and Wagner [Span1996](@cite), is the other natural target, but the archive cannot support a fit of it. The next cell counts, for both fluids, the points of the properties that the fit uses.

```@setup helmholtz
Main.DocsSetup.activate!()
using ThermophysicalDB, CairoMakie, Unitful, DataFrames
plot_defaults(backend = :makie, style = :neon)
```

```@example helmholtz
db = database(progress = false)
properties = [
    "Mass density", "Specific volume", "Molar heat capacity at constant pressure",
    "Speed of sound", "Vapor or sublimation pressure",
]
count_points(name) = [length(points(db; component = name, pure = true, property = p)) for p in properties]
DataFrame(property = properties, water = count_points("water"), carbon_dioxide = count_points("carbon dioxide"))
```

For carbon dioxide there is no heat capacity at all, and the speed of sound, from two references, stops at 3 MPa. A Helmholtz equation has dozens of coefficients and, without caloric data and without the high-pressure and high-temperature states, almost all of them would be decided by the density alone. Water has the four properties with many references each, so it is the fluid of this page. The same commands apply to any other fluid whose points cover the properties and the states that the equation has to describe.

**What this page is not.** The equation that we estimate is not a new reference equation for water: its *structure* (which terms exist) is borrowed from IAPWS-95, and the data are largely the experiments that IAPWS-95 itself was fitted to. What we can test is whether the estimation (weights, robust losses, constraints) recovers an equation as good as the standard one from the archive, and where the data are not enough. The last sections say what we found.

**Plan.**

1. The physics that the method needs: the Helmholtz energy, the reduced variables and how properties come from derivatives.
2. The data: which points of the archive, in which region.
3. The algorithm, step by step, with flowcharts of what each function does.
4. Two fits: the critical point free (fit A) and imposed with stability constraints (fit B).
5. How to read the report of a fit.
6. Comparison with IAPWS-95, and a technical analysis.
7. Going further, and using the result.

!!! note "The fits are shown, not run"
    Each fit takes minutes after compiling Clapeyron.jl and the solver, so the cells that fit (the plain code blocks) are not executed when the documentation is built. As in the other pages of the equations of state, a hidden cell after them puts their results in the page from a cache (`docs/cache/fits.jld2`) that is made again when the code of the page, the data, Clapeyron.jl or the points change, and the figures are drawn from those results. The summaries of the fits and the tables of numbers printed in the text are those of one run of the script `dev/helmholtz_tutorial.jl`, which does everything that this page does from the archive of 2020-09-30; they are copied, not live.

## 1. The physics: one potential, all properties

### 1.1 The Helmholtz energy as a thermodynamic potential

A *thermodynamic potential* is a function of the state variables whose derivatives give all the other properties. For a pure fluid the Helmholtz energy ``a(T, v)`` per unit mass, with ``T`` the temperature and ``v = 1/\rho`` the specific volume, is one of them. Its differential is

```math
\mathrm{d}a = -s\,\mathrm{d}T - p\,\mathrm{d}v ,
```

so the entropy is ``s = -(\partial a/\partial T)_v`` and the pressure is ``p = -(\partial a/\partial v)_T``. Further derivatives give the heat capacity at constant volume, ``c_v = -T (\partial^2 a/\partial T^2)_v``, the compressibility, and, combining them, the speed of sound and ``c_p`` [Callen1985](@cite). The consequence is the reason for this whole page: *if ``a(T, v)`` is one function, every property that we calculate from it is automatically consistent with the others* (the thermodynamic relations between density, heat capacity and speed of sound hold exactly), which is not the case for separate correlations fitted to each property.

### 1.2 Reduced variables and the dimensionless form

The equation is written in a dimensionless form, which keeps the numbers of the order of one and lets one structure serve many fluids. With the *reducing* temperature and density ``T_r`` and ``\rho_r`` (for water, the critical ones, ``T_c = 647.096`` K and ``\rho_c = 322`` kg/m³ of IAPWS-95), and the gas constant ``R`` per unit mass, define

```math
\tau = \frac{T_r}{T}, \qquad \delta = \frac{\rho}{\rho_r}, \qquad \alpha(\delta, \tau) = \frac{a}{R\,T} = \alpha^{\circ}(\delta, \tau) + \alpha^{r}(\delta, \tau) .
```

The *ideal part* ``\alpha^\circ`` is the Helmholtz energy of the fluid as an ideal gas (no molecular interaction): it is known from the ideal-gas heat capacity and it is not fitted on this page. The *residual part* ``\alpha^r`` is everything that the interactions between molecules add, and it is what we estimate. Subscripts denote derivatives: ``\alpha^r_\delta = \partial\alpha^r/\partial\delta`` at constant ``\tau``, ``\alpha^r_{\tau\tau}`` the second derivative with respect to ``\tau``, and so on. Then, for example,

```math
\frac{p}{\rho R T} = 1 + \delta\,\alpha^r_\delta , \qquad
\frac{c_v}{R} = -\tau^2\left(\alpha^\circ_{\tau\tau} + \alpha^r_{\tau\tau}\right) ,
```

```math
\frac{c_p}{R} = \frac{c_v}{R} + \frac{\left(1 + \delta\alpha^r_\delta - \delta\tau\alpha^r_{\delta\tau}\right)^2}{1 + 2\delta\alpha^r_\delta + \delta^2\alpha^r_{\delta\delta}} , \qquad
\frac{w^2}{R T} = 1 + 2\delta\alpha^r_\delta + \delta^2\alpha^r_{\delta\delta} - \frac{\left(1 + \delta\alpha^r_\delta - \delta\tau\alpha^r_{\delta\tau}\right)^2}{\tau^2\left(\alpha^\circ_{\tau\tau} + \alpha^r_{\tau\tau}\right)} ,
```

with ``w`` the speed of sound. These are the standard relations of the Helmholtz formulations [Wagner2002](@cite). Note that the pressure comes from ``\alpha^r`` only (the ideal gas has ``p = \rho R T``), whereas ``c_v``, ``c_p`` and ``w`` also need the ideal part. Since we keep the ideal part of IAPWS-95, the comparison of the heat capacities below includes that borrowed piece.

### 1.3 The functional form of the residual part

Empirical equations write ``\alpha^r`` as a sum of terms, each one a product of a *coefficient* ``n_i`` and a fixed function of ``\delta`` and ``\tau``,

```math
\alpha^r(\delta, \tau) = \sum_{i=1}^{N} n_i\, u_i(\delta, \tau) .
```

The four families of terms of IAPWS-95 are the ones that this package supports ([`HelmholtzTerms`](@ref)):

| family | ``u_i(\delta, \tau)`` | what it is for |
| :-- | :-- | :-- |
| polynomial | ``\delta^{d_i}\tau^{t_i}`` | the low-density limit (virial behavior) and the bulk of the gas phase |
| exponential | ``\delta^{d_i}\tau^{t_i}e^{-\delta^{l_i}}`` | the liquid and the dense fluid: the factor makes the term vanish as ``\delta`` grows, so each term acts in a limited range of density |
| Gaussian | ``\delta^{d_i}\tau^{t_i}e^{-\eta_i(\delta-\varepsilon_i)^2-\beta_i(\tau-\gamma_i)^2}`` | a bump around the critical point |
| non-analytic | ``\delta\,\Delta^{b_i}e^{-C_i(\delta-1)^2-D_i(\tau-1)^2}`` | the singular behavior of the heat capacity and of the speed of sound at the critical point |

The exponents (``d_i, t_i, l_i, \ldots``) are fixed numbers. IAPWS-95 has 56 residual terms: 7 polynomial, 44 exponential, 3 Gaussian and 2 non-analytic. We use exactly that structure, with all the coefficients ``n_i`` starting from zero, so what the data decide are the 56 coefficients and nothing else.

### 1.4 Why the fit is mostly a linear problem, and why it is still hard

Because ``\alpha^r`` is a sum of coefficients times fixed functions, *every derivative of it is also linear in the ``n_i``*, and so is every property that is a linear combination of such derivatives. The first of them is the pressure at a known density and temperature,

```math
p(\rho, T) = \rho R T\left(1 + \sum_i n_i\,\delta\,\partial_\delta u_i(\delta, \tau)\right) ,
```

linear in ``n``: given the measured ``(\rho, T)`` of a point, the calculated pressure is a row of a matrix times the vector ``n``. A fit of density data is then a *linear least-squares* problem. The properties ``c_p`` and ``w`` are given as functions of ``(p, T)``, and to evaluate them the equation needs the density that it gives for that pressure, which depends on ``n`` itself: they are nonlinear in ``n``, and the algorithm linearizes them at the current equation and iterates (Gauss–Newton, Section 3).

The difficulty is the conditioning. The 56 functions are strongly correlated: neighboring terms of the same family look alike over the range of the data, so very different sets of coefficients describe the data almost equally well, and the matrix of the problem is nearly singular (the condition number of our fits is of the order of ``10^{10}``). Two consequences run through this page: the coefficients individually mean little and only the *equation* is the result; and where there are no data nothing keeps the equation physical, which is why Section 3 adds constraints.

### 1.5 The saturation line and the critical point

Between the liquid and the vapor at the same ``T``, the equilibrium requires equal pressure and equal Gibbs energy (the *Maxwell criterion*): the saturation pressure ``p_s(T)`` is where the equation gives two densities, ``\rho_l`` and ``\rho_v``, with ``p(\rho_l, T) = p(\rho_v, T)`` and ``g(\rho_l, T) = g(\rho_v, T)``. It is the shape of the equation, not an input, so the vapor-pressure points of the archive are data about the equation as a whole. At the *critical point* the two phases become identical, and the isotherm has an inflection with zero slope there,

```math
\left(\frac{\partial p}{\partial \rho}\right)_{T_c} = 0, \qquad \left(\frac{\partial^2 p}{\partial \rho^2}\right)_{T_c} = 0 .
```

An equation that is not told about it will have a critical point of its own, wherever its coefficients put it. The inequality ``(\partial p/\partial\rho)_T > 0`` for supercritical states is *mechanical stability* (a fluid whose pressure falls as it is compressed would collapse), and ``c_v > 0`` is *thermal stability*; an equation that violates them is not a fluid.

## 2. The data

The selection is the water points of the four properties that the equation gives, in the liquid and the compressed region up to 573 K and 100 MPa, plus the vapor pressures of the same range of temperature. The lower limit is the triple point, 273.16 K. The vapor pressure has no pressure to filter on (it is a function of the temperature only), so it is selected apart and joined with `∪`.

```@example helmholtz
window = (temperature = (273.16u"K", 573.0u"K"), pressure = (0.0001u"MPa", 100.0u"MPa"))
single = points(db; component = "water", pure = true, property = properties[1:4], window...)
saturation = points(
    db; component = "water", pure = true, property = "Vapor or sublimation pressure", temperature = window.temperature,
)
view = single ∪ saturation
length(view)
```

[`plot_xpt`](@ref) draws where these points are in the plane of temperature and pressure; the colour counts the points of each cell, and the empty cells are the conditions that nobody measured.

```@example helmholtz
plot_xpt(plotdata(single; temperature_unit = "K", pressure_unit = "MPa"); color = :count, yscale = :log10, marker_by = nothing)
```

Two facts of the figure decide the rest of the page. First, the data stop at 573 K: the critical point (647 K) and everything above it, and all the gas below the saturation line, are *outside the data*, except a handful of single-phase gas points. Second, the saturation line enters only through the vapor pressures, with no saturated densities at all: the equation knows the pressure at which the liquid and vapor coexist, but nothing about how dense the vapor is.

The conditions and the values of the points go to the cache as the *inputs* of the fits (a new archive refreshes them), and the points of each property are prepared once for the figures, with the units that the axes show.

```@example helmholtz
table_si = table(view; units = :si)
T_data, p_data, value_data = table_si.temperature, table_si.pressure, table_si.value
plot_units = (temperature_unit = "K", pressure_unit = "MPa")
d_rho = plotdata(single; property = "Mass density", plot_units...)
d_w = plotdata(single; property = "Speed of sound", plot_units...)
d_cp = plotdata(single; property = "Molar heat capacity at constant pressure", plot_units...)
(density = length(d_rho), speed_of_sound = length(d_w), heat_capacity = length(d_cp))
```

## 3. The algorithm: what each function does

The function is [`fit_helmholtz`](@ref). Its input is a view of the database and a Clapeyron fluid that gives the structure (the terms) and the ideal part; its output is a [`HelmholtzFit`](@ref) with the coefficients, the equation as a Clapeyron `SingleFluid` in `fit.fluid`, and the statistics of the fit. The next chart is the whole path; each box is explained below the charts.

```@example helmholtz
Main.FlowDiagrams.helmholtz_overview() # hide
```

**The points and their weights (`fit_data`).** The points are grouped by property and phase, and each point gets a *weight* ``w = 1/\sigma``, where ``\sigma`` is its standard uncertainty (half of the expanded uncertainty ``U`` of the archive when it is given, a relative default otherwise). A point that is measured with ten times the precision pulls the equation ten times harder. The groups are split in *train*, *validation* and *test* points: the fit adjusts the coefficients to the training points, the validation points choose between iterations and between structures, and the test points are used only at the end to say how good the equation is (a point that was never used for a decision cannot flatter the result).

**The residuals of each property.** A density row at the measured density ``\rho`` is *the pressure that the equation gives at ``(\rho, T)``*, compared with the measured pressure; its uncertainty is converted by ``\sigma_p = (\partial p/\partial\rho)\,\sigma_\rho``, which is the usual way to turn an error of the density into the error of the pressure that the linear rows use. A row for ``c_p`` or ``w`` is evaluated at the density that the current equation gives for the measured ``(p, T)`` (the volume root). A vapor-pressure row is evaluated at the saturation state of the equation (Section 1.5) and compares ``\ln p_s``.

**The critical constants.** The next chart is the rule that decides what to do with ``T_c``, ``p_c`` and ``\rho_c``.

```@example helmholtz
Main.FlowDiagrams.helmholtz_critical_rule() # hide
```

A value that the user gives is adopted and not fitted. A value that the user omits is taken from the critical points of the view, if the references agree: the *Birge ratio* is the root of the reduced chi-square of the weighted mean (``\sqrt{\chi^2/(n-1)}``), near 1 when the scatter of the references is explained by their stated uncertainties, and we accept the mean when it is at most 3. Otherwise the constant is left free. Only when the three are fixed the equation is forced to have *exactly* that critical point (Section 1.5). In our view there are no critical points, so without a `critical` argument the answer is "fitted": the reducing parameters stay with the values of the template, and the equation has a critical point of its own, wherever the coefficients put it (fit A). Giving `critical = (T = 647.096, p = 22.064e6, rho_mass = 322.0)` fixes the three and imposes the point (fit B).

**The three phases of the solver.** The saturation rows are very nonlinear in the coefficients, and an equation that is not yet good has an arbitrary saturation line (it may have none), so the solver introduces them gradually.

```@example helmholtz
Main.FlowDiagrams.helmholtz_phases() # hide
```

**One iteration.** Each phase repeats the same iteration. Starting from coefficients ``n``, the method builds the equation, evaluates the rows, and looks for a correction ``\Delta n``.

```@example helmholtz
Main.FlowDiagrams.helmholtz_iteration() # hide
```

The elements of the iteration, one by one:

- *The Jacobian ``J`` and the residuals ``r``.* ``J`` is the matrix of the derivatives of each calculated property with respect to each coefficient, ``r`` the vector of the differences between the measurements and the equation. For the linear rows ``J`` is exact; for the others it is the linearization at the current equation.
- *Robust weights.* Experimental databases contain gross errors (misprinted digits, wrong units). A least-squares fit follows them, because the cost grows with the square of the residual. After each iteration every point gets an extra factor ``\omega_i`` from *Tukey's biweight* [BeatonTukey1974](@cite): ``\omega = (1-(z/c)^2)^2`` for ``|z| < c`` and ``0`` otherwise, with ``z`` the *studentized* residual (the residual divided by its uncertainty and by ``\sqrt{1-h_{ii}}``, where ``h_{ii}`` is the leverage of the point, how much the point itself moves the fit [Cook1977](@cite), [Belsley2005](@cite)) and ``c = 4.685``. A point more than ``c`` standard deviations from the equation has no weight at all. The first four iterations keep only the 80 % of the rows of each group with the smallest residuals, so that the first equation does not come from the gross errors either.
- *The step with damping.* The correction minimizes ``\lVert W(r - J\Delta n)\rVert^2 + \lambda\lVert\Delta n\rVert^2``, with ``W`` the weights. The second term is the *Levenberg–Marquardt* damping [Levenberg1944](@cite), [Marquardt1963](@cite): with ``\lambda`` large the step is short and safe, with ``\lambda \to 0`` it is the Gauss–Newton step. It is the answer to the near singularity of Section 1.4: among the many corrections that fit the data equally, it chooses the smallest.
- *Constraints.* Conditions that are linear in ``n`` (and the critical point conditions, the stability and ``c_v > 0`` on a grid of states, are all of that kind) are imposed on the step. The equalities are satisfied exactly by searching ``\Delta n`` in the null space of the constraints (an SVD), and the inequalities by an interior-point quadratic program ([`solve_helmholtz_qp`](@ref)). Because the constraints are linear in ``n`` and the step respects them, a start that satisfies them keeps satisfying them; a start that does not (the coefficients of fit A, for the conditions of fit B) is first moved to the feasible set by a *restoration* step.
- *Line search.* The step ``\Delta n`` was computed from a linearization that is not exact, so the iteration tries ``n + \alpha\Delta n`` with ``\alpha = 1, 1/2, 1/4, \ldots`` (nine trials) and accepts the first that lowers the *true* cost. If none does, ``\lambda`` is raised and the step is recomputed; if one does, ``\lambda`` decreases.
- *Validation and stop.* After each accepted step the cost of the validation points is recorded, and, with `keep_best = :validation`, the equation returned is the iterate with the lowest validation cost, not the last one. The iteration stops on a small change of the cost, a small step, no improvement of the validation for several iterations (patience) or the iteration budget.

**Covariance and optimality of the result.** At the end the covariance of the coefficients is estimated as ``\mathrm{Cov}(n) = s^2 (J^\top W J)^{-1}``, with ``s^2`` the residual variance, and the *optimality* of the point is reported: the norm of the gradient of the cost projected on the feasible directions (it should be near zero at a minimum) and the Lagrange multipliers of the constraints (their sign says whether an inequality pushes the solution). [`fit_uncertainty`](@ref) turns the covariance into an uncertainty of any property of the equation.

## 4. The two fits

### Fit A: the critical point free

```julia
using Clapeyron

water = SingleFluid("water")          # IAPWS-95 in Clapeyron: its terms are the structure of the fit
options = (; data = DataOptions(seed = 4), iterations = 150)
fit_a = fit_helmholtz(view, water; options...)
```

Every row is divided by the uncertainty of its point (the weight ``1/\sigma`` of Section 3) without asking for it. `seed` chooses the split into training, validation and test points, and here it matters: with four seeds (1 to 4), this fit converged with two of them (3 and 4), and with the others it stopped, with a warning, at an equation that has no saturation line at almost every temperature of the vapor pressures. Always read `stop` and the number of rows before anything else in the report. The result (the head of the report; the whole table of statistics comes in Section 5):

```text
HelmholtzFit(56 terms, 2244 rows, converged in 96 iterations, rank 56, cond 3.84e10, gradient 0.0095)
  Speed of sound [Liquid]                         n =   376   rms =     2.131   bias =   -0.0305   down-weighted = 25
  Mass density [Liquid]                           n =  1017   rms =     3.989   bias =   -0.4595   down-weighted = 83
  Vapor or sublimation pressure [Liquid]          n =   543   rms =     1.896   bias =  -0.07972   down-weighted = 76
  Molar heat capacity at constant pressure [Liquid] n =   183   rms =     0.893   bias =  0.008553   down-weighted = 4
  ...
stop: converged   critical constants: (T = :fitted, p = :fitted, rho = :fitted)
optimality: gradient 0.00948   KKT 0.135   multipliers Float64[]
```

### Fit B: the critical point imposed, stability constrained

```julia
critical = (T = 647.096, p = 22.064e6, rho_mass = 322.0)
fit_b = fit_helmholtz(
    view, water; options..., terms = fit_a.fit.terms, critical, stability = true, heat_capacity = true,
)
```

The fit starts from the coefficients of fit A (`terms = fit_a.fit.terms`): that is the *warm start* that the next section explains. `stability = true` imposes ``(\partial p/\partial\rho)_T \ge 0`` on a grid of supercritical states and `heat_capacity = true` imposes ``c_v \ge 0``.

```text
HelmholtzFit(56 terms, 2244 rows, converged in 31 iterations, rank 56, cond 2.12e10, gradient 0.0005)
  ...
stop: converged   critical constants: (T = :given, p = :given, rho = :given)
optimality: gradient 0.000497   KKT 0.00656   multipliers [-0.000629, 5.48e-5, 0.00296]
```

The three multipliers belong to the three equalities of the critical point (``p = p_c`` and the two derivatives); the report lists no multiplier for the inequalities (stability, ``c_v``). The gradient projected on the feasible directions is 5.0e-4 against 9.5e-3 of fit A: B is closer to a constrained optimum than A is to a free one.

### The values of the figures

The equations and IAPWS-95 are evaluated at the points of each property (the values that the figures compare with the measurements), so that the cheap part, the figures, stays in the page.

```julia
models = (
    A = ThermophysicalDB.helmholtz_model(fit_a.fit),
    B = ThermophysicalDB.helmholtz_model(fit_b.fit),
    IAPWS95 = ClapeyronModel(water; molar_mass = :clapeyron),
)
values_of(d, model) = ThermophysicalDB.model_values(d, model)
calc = (
    density = map(model -> values_of(d_rho, model), models),
    sound = map(model -> values_of(d_w, model), models),
    heat_capacity = map(model -> values_of(d_cp, model), models),
)
```

```@setup helmholtz
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/94-helmholtz-fit.md";
    key = "helmholtz-water", block = 3, needle = "models = (",
    packages = ("Clapeyron",),
    inputs = (:T_data, :p_data, :value_data),
    results = (calc = 1,),
)
```

## 5. How to read the report

The `rms` and `bias` of the first block (the summary printed with the fit) are the root-mean-square and the mean of the residuals *in units of the standard uncertainty* of each property. A fit that describes the data within their stated uncertainty has ``\mathrm{rms} \approx 1`` and ``\mathrm{bias} \approx 0``. Here the densities have ``\mathrm{rms} \approx 4.0``: the equation misses the density points by 4 times their stated uncertainty, which for water is small (the uncertainties of the best density measurements are of a few parts in ``10^{6}`` or smaller), so this is a statement about the *sharpness of the archive's uncertainties* and the limit of 56 terms, not an error of 4 %. Next to it, `down-weighted` is the number of rows that the robust loss reduced below half weight (83 of 1017 liquid densities).

The statistics of a subset are then given in the unit of the property, here the *log deviation in percent*, ``100\ln(y_\mathrm{calc}/y_\mathrm{exp})``, for each property, phase and *region* of the state plane (compressed liquid, vapor, near critical, gas, saturation). The columns are the average absolute deviation (AAD), the bias, the root mean square (RMS), the median of the absolute deviations, a *tail* quantile and the maximum. They answer different questions: the median is the typical point, the tail and the maximum the points that disagree most, and a large distance between the median and the RMS says that a few points dominate.

```julia
fit_report(fit_a.fit, fit_a.data; options = ReportOptions(subsets = [:validation, :test]))
```

The test points of fit A (the points that played no role in any decision), for the liquid:

```text
subset: test (deviation: log in %)
 property                        phase                  region               n     AAD     bias     RMS   median    tail     max
 Speed of sound                  Liquid                 compressed_liquid   61  0.0404 -0.00314  0.0752   0.0192   0.109   0.388
 Mass density                    Liquid                 compressed_liquid  158  0.0327 -0.00138   0.122  0.00295   0.137   0.828
 Vapor or sublimation pressure   Liquid                 saturation         112   0.805    0.297     1.8    0.368    2.58    11.1
 ...
```

Read the table in order. The *densities*: median 0.0030 %, AAD 0.033 %: the typical point is described to three parts in ``10^5`` and the RMS (0.12 %) is dominated by a few points up to 0.83 %. The *speed of sound*: median 0.019 %. The *vapor pressure* is the weakest: median 0.37 % but RMS 1.8 % and a worst point at 11 %, which one expects to be the points near the triple point, where ``p_s`` is of the order of 600 Pa and a relative deviation is the most sensitive, and at the highest temperatures (the table does not break the vapor pressure by temperature, so this is a reading, not a result). The next step is to ask whether these numbers are good or not for water, and the only meaningful yardstick is the standard.

## 6. Comparison with IAPWS-95

### 6.1 On the same test points

[`fit_statistics`](@ref) accepts any model, so the standard is evaluated *on the same points and with the same definition of deviation* by giving it IAPWS-95 as a `ClapeyronModel`. The RMS of the log deviation (%) of the test points is:

```text
property (phase)                       fit A    fit B    IAPWS-95
Speed of sound (fluid)                0.0426   0.0175    0.0539
Speed of sound (liquid)               0.0752   0.0757    0.0752
Mass density (fluid)                  0.0602   0.0380    0.0109
Mass density (liquid)                 0.1225   0.1216    0.1197
Vapor or sublimation pressure         1.803    1.582     1.608
Molar heat capacity (liquid)          0.691    0.887     0.649
Specific volume (liquid)              0.0315   0.0312    0.0337
```

On the points that the data cover, the equations estimated from the archive are close to *indistinguishable from IAPWS-95*: the liquid density and speed of sound agree within 3 % of their RMS, and the vapor pressure within 12 %. This is expected, and it must be read correctly: IAPWS-95 was itself fitted to most of these experiments, so the test points are not independent of it, and the common floor (0.12 % for the liquid density, 1.6 % for the vapor pressure) is the *scatter of the experimental data* and not the error of any equation. The heat capacity is worse in the fits (0.69 % and 0.89 % against 0.65 %): that property depends also on the ideal part, which we borrowed, and on second derivatives of ``\alpha^r``, which the density data constrain the least. The densities of the fluid are worse too, but the test set has only eight of them.

The same comparison as figures, for the density of all the points (training, validation and test). [`plot_parity`](@ref) puts the density of each equation against the measured one, with bands of deviation; the three equations fall on the same line within the bands (the points of the three overlap, and only the last one drawn is seen), which is the result of the table.

```@example helmholtz
plot_parity(plotdata(d_rho; calc = calc.density); bands = [0.01, 0.1, 1], marker_by = nothing)
```

[`plot_deviation_map`](@ref) says *where* in the plane of temperature and pressure an equation deviates from the points, with a colour map centred on zero: here fit B, the one that has the critical point of IAPWS-95 imposed.

```@example helmholtz
plot_deviation_map(plotdata(d_rho; calc = calc.density.B); marker_by = nothing)
```

### 6.2 Over the whole (T, p) plane

The test points say how the equations behave where the data are. The next figure compares each fit with IAPWS-95 over a grid of 1763 states (43 temperatures, 41 pressures between 0.01 and 100 MPa, both equations in the same phase, that of IAPWS-95), as the absolute relative difference of the density, ``c_p`` and ``w``. The dashed box is the region of the data.

```julia
M = Clapeyron.molecular_weight(water)
Tgrid = collect(range(280.0, 700.0; length = 43))
pgrid = 10 .^ range(4, 8; length = 41)                   # Pa
phase_of(T, p) = T >= critical.T ? :stable : (p > Clapeyron.saturation_pressure(water, T)[1] ? :liquid : :vapour)

function state_values(fluid, p, T)
    phase = phase_of(T, p)                                # the phase of IAPWS-95 for both equations
    v = try Clapeyron.volume(fluid, p, T; phase) catch; NaN end
    isfinite(v) || return (NaN, NaN, NaN)
    cp = try Clapeyron.isobaric_heat_capacity(fluid, p, T; phase) catch; NaN end
    w = try Clapeyron.speed_of_sound(fluid, p, T; phase) catch; NaN end
    return (M / v, cp, w)
end

reference = [state_values(water, p, T) for T in Tgrid, p in pgrid]
function percent_difference(fluid, k)
    a = [state_values(fluid, p, T)[k] for T in Tgrid, p in pgrid]
    return [collect(col) for col in eachcol(100 .* (a .- getindex.(reference, k)) ./ getindex.(reference, k))]
end
grid = map(fit -> ntuple(k -> percent_difference(fit.fit.fluid, k), 3), (A = fit_a, B = fit_b))

Tsat = collect(range(275.0, 646.0; length = 75))
function saturation_line(fluid)
    s = [try Clapeyron.saturation_pressure(fluid, T) catch; (NaN, NaN, NaN) end for T in Tsat]
    return (p = [x[1] for x in s], rho_liquid = [M / x[2] for x in s], rho_vapor = [M / x[3] for x in s])
end
saturation_lines = (IAPWS95 = saturation_line(water), A = saturation_line(fit_a.fit.fluid), B = saturation_line(fit_b.fit.fluid))
```

```@setup helmholtz
Main.DocsEosCache.provide_fit!(
    @__MODULE__, "20-tutorials/94-helmholtz-fit.md";
    key = "helmholtz-water-grid", block = 5, needle = "Tgrid = collect",
    packages = ("Clapeyron",),
    inputs = (:T_data, :p_data, :value_data),
    results = (Tgrid = 1, pgrid = 1, grid = 1, Tsat = 1, saturation_lines = 1),
)
```

The cell returns the difference of each equation to IAPWS-95, in percent, at each state of the grid; the figure draws it with the colour map of the package, centred on zero (white: no difference), on a symmetric logarithmic scale, so that 0.01 % and 100 % can be told apart. The dashed box is the region of the data, and the dark cells are the states where one of the equations has no density root.

```@example helmholtz
function grid_figure(grid, Tgrid, pgrid, window)
    names = ("density", "heat capacity", "speed of sound")
    fig = Figure(size = (760, 860))
    heat = nothing
    for (col, key) in enumerate((:A, :B)), k = 1:3
        ax = Axis(
            fig[k, col];
            xlabel = k == 3 ? "temperature, K" : "", ylabel = col == 1 ? "$(names[k])\npressure, MPa" : "",
            yscale = log10, title = k == 1 ? "fit $key" : "", limits = ((280, 700), (0.01, 100)),
        )
        z = reduce(hcat, grid[key][k])
        heat = heatmap!(
            ax, Tgrid, pgrid ./ 1e6, z;
            colorscale = Makie.Symlog10(0.1), colorrange = (-100, 100), nan_color = :transparent,
        )
        t0, t1 = ustrip.(u"K", window.temperature)
        p0, p1 = ustrip.(u"MPa", window.pressure)
        lines!(ax, [t0, t1, t1, t0, t0], [p0, p0, p1, p1, p0]; color = Main.DocsSetup.COLORS.krypton, linestyle = :dash)
    end
    Colorbar(fig[1:3, 3], heat; label = "difference to IAPWS-95, %")
    return fig
end
grid_figure(grid, Tgrid, pgrid, window)
```

The medians and the 90th percentiles of the absolute difference of the grid, by region, are:

```text
fit A     region            density             c_p                 speed of sound
          liquid, in data   0.0056 %  (0.093)   0.24 %  (1.41)      0.033 %  (1.44)
          liquid, outside   1.2 %     (5.4)     12 %    (28)        3.7 %    (19)
          vapor             0.13 %    (1.6)     3.0 %   (17)        0.10 %   (1.0)
          supercritical     0.36 %    (14)      0.95 %  (30)        0.15 %   (22)
fit B     liquid, in data   0.0051 %  (0.098)   0.24 %  (1.01)      0.031 %  (1.44)
          liquid, outside   0.56 %    (1.9)     3.8 %   (9.1)       7.2 %    (19)
          vapor             1.1 %     (6.9)     8.1 %   (70)        1.4 %    (9.4)
          supercritical     1.6 %     (19)      1.0 %   (70)        1.4 %    (15)
```

The first line of each fit is the result of the page: *inside the region of the data the estimated equations reproduce IAPWS-95 to 0.006 % in median density*, and the 90th percentile stays near 0.1 %. The heat capacity differs more (0.24 % median) for the reason above. Outside the data the picture changes by orders of magnitude, with median differences up to 12 % and tails of tens of percent. *This is what an equation does where there are no data*: the coefficients are decided by the points, and where there are none, by the damping of the step (the smallest coefficients that are compatible with the rest).

Inside the data the two fits are the same. Outside, the constraints of fit B (the critical point of IAPWS-95 imposed, the stability) do not make it better everywhere: the density and ``c_p`` of the liquid outside the data improve by a factor of two to three, and the vapor is worse by almost ten in density. At 11 states of the liquid between 573 K and 647 K, and 11 supercritical ones, the equation of fit B has no density root at all. A physical constraint does not add information about the places without data; it only changes how the equation extrapolates.

### 6.3 The saturation line and the critical point

```@example helmholtz
function saturation_figure(saturation_lines, Tsat)
    fig = Figure(size = (820, 300))
    panels = ((:p, "vapor pressure"), (:rho_liquid, "saturated liquid density"), (:rho_vapor, "saturated vapor density"))
    for (i, (key, title)) in enumerate(panels)
        ax = Axis(
            fig[1, i]; title, xlabel = "temperature, K", ylabel = i == 1 ? "difference to IAPWS-95, %" : "",
            limits = (nothing, (-30, 30)),
        )
        vlines!(ax, ustrip(u"K", window.temperature[2]); color = Main.DocsSetup.NEUTRAL, linestyle = :dash)
        for fit in (:A, :B)
            lines!(ax, Tsat, 100 .* (getfield(saturation_lines[fit], key) ./ getfield(saturation_lines.IAPWS95, key) .- 1); label = "fit $fit")
        end
        i == 1 && axislegend(ax; position = :lt)
    end
    return fig
end
saturation_figure(saturation_lines, Tsat)
```

The vapor pressure agrees with IAPWS-95 within 0.4 % up to 450 K for both fits, and the saturated liquid density within 0.04 %. At 550 K, close to the end of the data (548 K for the vapor pressure), fit A has ``p_s`` 7.5 % below the standard and fit B 0.9 % above; at 600 K, beyond the data, fit A is 15 % below and fit B has no saturation state. The *saturated vapor density* is the weak point: fit A is within 1.5 % up to 450 K and 16 % off at 550 K, and fit B is 9 to 11 % off up to 450 K. The explanation is in the data of Section 2: the view has the vapor pressure, but not one saturated vapor density. The equation reproduces the pressure at which the phases coexist, but not how dense the vapor is at that pressure, a quantity that depends on the *derivative* of the pressure of the gas (its second virial coefficient), about which the data of the view have almost nothing.

The critical point makes the same point:

```text
              T_c (K)    p_c (MPa)   rho_c (kg/m3)
IAPWS-95      647.096     22.0640     322.00
fit A         842.528     59.2634     293.85
fit B         647.096     22.0640     322.00
```

Fit A, left free, places the critical point almost 200 K above the true one, at 2.7 times the critical pressure: the data end 75 K before it, and nothing determines where the equation puts it. Fit B has the critical point of IAPWS-95 *because we imposed it* (the ``T_c``, ``p_c`` and ``\rho_c`` are inputs, not results). It would be wrong to conclude that the archive determines the critical point of water; what is correct is that *if the critical constants are known from other sources*, the method can impose them.

### 6.4 A technical summary

- *What the method achieves.* In the region of the data it recovers IAPWS-95 to the level of the experimental scatter, from 56 coefficients estimated starting from zero, with a robust loss that gives less than half weight to about 8 % of the points.
- *What it cannot do.* It cannot create information. The vapor, the critical region and the supercritical fluid have no data in this view, and the equation there is an extrapolation (A) or a constrained extrapolation (B) whose errors are of tens of percent in the density and of the order of 100 % in ``c_p``. A better extrapolation needs more data (saturated vapor densities, second virial coefficients, supercritical isotherms: the archive has some of them, and your own measurements can be added to the view) or a better structure, not a better solver.
- *The structure is borrowed.* The terms (the exponents) are those of IAPWS-95, selected by its authors with the methods of Setzmann and Wagner [Setzmann1989](@cite) and Span and Wagner [Span2003](@cite) for *this* fluid and *these* data. Starting from a different structure (the exponents of a generic form for another fluid) and selecting the terms from the data is possible with the options of selection of the package (`SelectionOptions`), and is a harder problem than the one shown here.
- *Order matters.* The constrained fit B only works from the coefficients of fit A. Started from zero with the critical point imposed, the problem is too ill-conditioned (the condition number reaches ``4\times10^{16}``, the limit of double precision) and the fit does not converge; started from A with only the critical point imposed (no stability) it stalls after the restoration step. The two-stage recipe of this page (a free fit, then a constrained one from it) is the one that worked, and a single-call strategy for it is future work.

## 7. Going further

The options that this page left at their default are all in [`HelmholtzOptions`](@ref):

- *Balance* (`balance = :auto`, [`BalanceOptions`](@ref)) lowers the weight of the properties that the equation misses by more than their uncertainty, in rounds of fits. For fit A the vapor pressure ends with a weight of 0.70 and the specific volume with 0.34, the others above 0.84; the RMS of the test vapor pressures goes from 1.80 % to 1.64 %, and that of the heat capacity from 0.69 % to 0.85 %.
- *Patience, stagnation and restarts* (`SelectionOptions`) stop the iteration when the validation cost has not improved or the cost has stopped falling, and restart a fit that is stuck; *perturbations* (`GlobalizationOptions`) fit again from perturbed coefficients. Useful when the data are noisy and the fit stops in a poor local minimum.
- *Selection of the structure* (`SelectionOptions`): backward elimination removes the term whose removal costs the least validation error, one at a time, and returns the sequence, so the number of terms is chosen by the validation points and not by hand.
- *Nonlinear refinement* (`RefinementOptions`, [`refine_helmholtz`](@ref)): the exponents are fixed numbers in the linear fit. The refinement draws terms from a *bank* of exponents commonly used in the literature, re-estimates the coefficients and then polishes the exponents with a derivative-free method (Nelder–Mead [NelderMead1965](@cite), see also the review of direct search methods [Kolda2003](@cite)). Each evaluation is a complete fit, so it is expensive, and it is worth running only after the linear fit.
- *Optimality* (`fit.optimality`): the gradient projected on the feasible directions and the Lagrange multipliers (Section 4), which are the check that a constrained fit is at a minimum and not merely stopped.

## 8. Using the result

The equation is a Clapeyron fluid, so everything that Clapeyron calculates is available, and all the properties are consistent:

```julia
fluid = fit_b.fit.fluid
Clapeyron.pressure(fluid, Clapeyron.molecular_weight(fluid) / 997.0, 298.15)
Clapeyron.saturation_pressure(fluid, 400.0)
Clapeyron.speed_of_sound(fluid, 1.0e5, 300.0)
```

`ClapeyronModel(fluid)` plugs it into [`fit_statistics`](@ref) and the plots of the package as any other model, and [`fit_uncertainty`](@ref) gives the uncertainty of a property that follows from the covariance of the coefficients. Inside the temperature and pressure range of the data of Section 2 the equation can be used where an accuracy of the order of 0.1 % in density and 0.5 % in ``c_p`` is enough. Outside, use the reference equation, and use this page as the way to *test* a new equation against it before it is trusted.

## References and sources

The data are those of the ThermoML Archive, version 2020-09-30; the credits are on the page of the data. IAPWS-95 is that of Wagner and Pruss [Wagner2002](@cite), as implemented in Clapeyron.jl. The script that produces every number and figure of this page is `dev/helmholtz_tutorial.jl`.
