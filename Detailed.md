# Detailed methodology and findings

## Scope and hypotheses

This analysis uses historical daily rainfall in Mangaluru to investigate two
questions:

- **H1 — ENSO and rainfall extremes:** Does the distribution of heavy JJAS
  rainfall vary with the El Niño–Southern Oscillation (ENSO), potentially
  increasing surface runoff?
- **H2 — Seasonal rainfall regimes:** Do the June–September southwest monsoon
  and transition-month rainfall represent different processes that should not
  be pooled when fitting an extreme-value model?

These are observational analyses, not evidence that ENSO causes a particular
rainfall event.

## Data and exploratory analysis

Primary daily rainfall comes from the India Meteorological Department's
0.25° gridded rainfall product; the selected cell is 13.00°N, 74.75°E, about
15 km from the project coordinates. It is a grid-cell estimate, not a local
gauge record. Reference evapotranspiration (ET0) remains from the Open-Meteo
historical archive (ERA5 reanalysis), and NOAA ONI and IOD values are used as
climate covariates. The original Open-Meteo/ERA5 rainfall series is retained
at `Data/Archive/MlrRaindata.csv` as a source-sensitivity comparison; IMD is
the primary rainfall source. `Fetch.py` pins future Open-Meteo requests to
ERA5, but the archived file predates that explicit model selection.

The comparison uses the common 1980–2024 period: 16,437 daily values for
each source, with no missing IMD values at the selected cell. Across paired
days, rainfall correlation is 0.647; among days when both products exceed
2.5 mm it is 0.463, and wet/dry classification agrees on 85.5% of days.
Across the common period, IMD's mean JJAS rainfall is 3,153 mm/year versus
1,992 mm/year for the archived series; their daily 99th percentiles are
112.2 and 61.5 mm, respectively. There are 708 and 157 JJAS days above
60 mm/day. A descriptive period split shows the archive's mean annual total
rising from 2,380 mm in 1980–2016 to 3,391 mm in 2017–2024, while IMD
changes from 3,619 to 3,901 mm. This flags a source-series change for
investigation; it does not establish its cause. Pairing IMD day $d+1$ with
archive day $d$ does not materially improve correlation (0.644 versus 0.647
at zero offset).

At the common 60 mm/day threshold, the fitted POT ONI scale coefficient is
0.015 ($p=0.825$) for IMD and 0.464 ($p=0.0036$) for the archive. Because
60 mm/day represents different exceedance rates in the two products, a
quantile-matched comparison uses each source's 97.14th percentile: 110.8
mm/day for IMD and 60.0 mm/day for the archive, with 157 exceedances each.
The IMD coefficient is −0.058 ($p=0.723$), compared with 0.464 ($p=0.0036$)
for the archive. These are source-sensitive estimates, not validation of
either product. IMD is primary because its observation-based Indian rainfall
grid better matches the historical-rainfall question; local gauge data
would be needed to claim site-level accuracy. See
[CSVs/rainfall_source_comparison.csv](./CSVs/rainfall_source_comparison.csv),
[CSVs/rainfall_source_paired.csv](./CSVs/rainfall_source_paired.csv),
[CSVs/rainfall_source_pot.csv](./CSVs/rainfall_source_pot.csv),
[CSVs/rainfall_source_periods.csv](./CSVs/rainfall_source_periods.csv),
[CSVs/rainfall_source_lags.csv](./CSVs/rainfall_source_lags.csv),
[CSVs/rainfall_source_quantile_pot.csv](./CSVs/rainfall_source_quantile_pot.csv), and
[Plots/RainfallSourceComparison.png](./Plots/RainfallSourceComparison.png).

The EDA groups days into La Niña, Neutral, and El Niño phases, then compares
wet-day frequency, wet-day intensity, monthly rainfall, and annual rainfall
concentration.

The phase rule is daily ONI for EDA and a seasonal mean for Monte Carlo.
EDA assigns each calendar day the NOAA ONI value keyed to its center month;
ONI ≥ 0.5 is El Niño, ONI ≤ −0.5 is La Niña, and values between those
thresholds are Neutral. Its wet-day statistics aggregate by daily labels;
the annual top-five-day share uses the most common JJAS daily label for each
year. Monte Carlo averages its interpolated daily ONI values over all 122
JJAS days, then applies the same inclusive thresholds to that seasonal mean.
A year can therefore be assigned differently by the two analyses; their
phase-specific summaries are not directly interchangeable. Missing or
non-finite ONI values are not silently classified.

The table below records the current output of `EDA.py`; results may change if
the source data or phase definitions change.

| ENSO phase | JJAS wet days (>2.5 mm) | Wet-day frequency | Mean wet rain (mm) | 95th percentile (mm) | 99th percentile (mm) | P(R > 80 mm \| wet day) | Top-5 annual rain share |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| La Niña | 762 | 80.8% | 33.97 | 101.69 | 149.29 | 9.45% | 15.75% |
| Neutral | 2,695 | 80.2% | 32.79 | 95.72 | 149.34 | 8.53% | 18.12% |
| El Niño | 829 | 69.8% | 32.41 | 107.38 | 154.38 | 9.53% | 18.46% |

The combined EDA figure is [Plots/EDAplots.png](./Plots/EDAplots.png). It
contains the conditional-tail survival curves, phase-specific wet-day
frequency and 99th-percentile intensity, monthly totals and daily peaks, and
the annual rainfall share from the five wettest days.

### What the EDA figure is meant to establish

- The conditional survival curves ask whether the far tail behaves differently
  by ENSO phase, rather than relying only on average rainfall.
- Wet-day frequency and the wet-day 99th percentile separate how often rain
  occurs from how intense the heaviest wet days are.
- Monthly totals beside daily maxima distinguish sustained monsoon volume
  from isolated transition-month spikes. This motivates fitting the JJAS
  monsoon separately from May and October.
- The top-five-day share checks whether annual rainfall is concentrated in a
  few storms, which matters when considering runoff and water availability.

These are descriptive comparisons. They motivate the models but do not by
themselves establish a causal ENSO effect.

## Peaks-over-threshold model

The rainfall analysis isolates JJAS (June–September, 122 days per season) and
fits a generalized Pareto distribution (GPD) to exceedances over
$u=60\text{ mm/day}$. NOAA's three-month ONI values are anchored to their
window end month and interpolated to daily values.

For exceedance $y=R-u$, the GPD density is

```math
f(y\mid\sigma,\xi)=\frac{1}{\sigma}
\left(1+\xi\frac{y}{\sigma}\right)^{-1/\xi-1},
\qquad 1+\xi y/\sigma>0.
```

The model uses a log-linear scale,
$\sigma(E)=\exp(\beta_0+\beta_1E)$, where $E$ is ONI. This ensures a
positive scale; the shape parameter $\xi$ is held constant. The threshold
produces 708 exceedances out of 5,490 JJAS days, so the estimated exceedance
rate is $\zeta_u=0.1290$.

The likelihood-ratio statistic compares the ONI-dependent model with a
stationary-scale model:

```math
D=2(\mathrm{NLL}_0-\mathrm{NLL}_1)\sim\chi^2_1.
```

Numerical Hessians estimate parameter covariance; the return-level intervals
use the delta method. The $T$-year return level is computed as

```math
x_T=u+\frac{\sigma}{\xi}
\left[(T n_y \zeta_u)^\xi-1\right],
```

where $n_y=122$ JJAS days per year. As $\xi\to0$, the expression tends to
$u+\sigma\log(Tn_y\zeta_u)$.

### Core model results

| Quantity | Current estimate |
| :--- | :--- |
| Likelihood-ratio test | $D=0.0490,\ p=0.8248$ |
| ONI scale coefficient $\beta_1$ | $0.0154$, SE $0.0700$ |
| GPD shape $\xi$ | $0.0246$, SE $0.0386$ |
| Scale at ONI = 0 | 32.31 mm |
| Scale at ONI = +1.5 | 33.07 mm |
| 100-year return level, ONI = 0 | 320.8 mm/day |
| 100-year return level, ONI = +1.5 | 326.9 mm/day |

The 1,000 year-block bootstrap resamples give a 95% percentile interval of
**[−0.118, 0.142]** for $\beta_1$. In 423 resamples $\beta_1 \leq 0$,
which gives a two-sided bootstrap sign-tail estimate of **p ≈ 0.846**.
This agrees with the likelihood-ratio test ($p=0.8248$): the selected IMD
series shows no evidence of an ONI effect on the POT scale at this
threshold. All 1,000 fits converged. The bootstrap 95% interval for the
100-year return level at ONI = +1.5 is **259–410 mm/day**, so the return
level remains highly uncertain. The observed JJAS-mean ONI range is
**−1.10 to +1.24**, making +1.5 a modest extrapolation beyond the data.

The combined rainfall figure
[Plots/GPDplots.png](./Plots/GPDplots.png) shows the fitted tail, return
levels, the ONI relationship, monthly rainfall patterns, the assumed
infiltration-cap comparison, and the mean-residual-life diagnostic used when
choosing the threshold.

### Implications of the six GPD figure panels

1. **Tail survival:** The empirical exceedance tail is compared with fitted
   neutral and El Niño GPD curves. At 100 mm/day, the fitted conditional
   survival above the threshold is about **29.5%** at ONI = 0 and **30.4%** at
   ONI = +1.5. These are conditional tail probabilities, not the chance of
   100 mm of rain on an arbitrary day.
2. **Return levels:** This compares the GPD return levels with a normal-model
   reference. At 100 years, the normal reference is about **147.2 mm/day**,
   versus **320.8 mm/day** for the neutral GPD and **326.9 mm/day** for the
   ONI = +1.5 GPD. This is a model comparison, not a validated design
   estimate.
3. **Return level versus ONI:** The curves show how the fitted GPD scale
   changes across ONI values, with delta-method 95% intervals. This
   translates the estimated scale effect into design-level rainfall
   quantities while showing parameter uncertainty.
4. **Monthly volume and peaks:** Monthly totals and daily maxima are shown
   together to motivate separating the high-volume JJAS monsoon from isolated
   May/October daily peaks.
5. **Infiltration-cap illustration:** A 50 mm/day fixed cap partitions
   rainfall into infiltration and runoff by ENSO phase. It is a simple
   diagnostic, not the state-dependent bucket used in the water-balance
   simulations.
6. **Mean residual life:** Mean excess rainfall is plotted against candidate
   thresholds. Approximate linearity supports a GPD tail approximation; the
   choice of 60 mm/day is a practical modeling decision, not a uniquely
   proven cutoff.

## Additional rainfall analyses

The extended analyses compare the peaks-over-threshold GPD with annual JJAS
block maxima fitted by a generalized extreme-value (GEV) model. At a 100-year
return period, the GEV estimates are 321.2 mm/day at ONI = 0 and 311.0 mm/day
at ONI = +1.5; the POT estimates are 320.8 and 326.9 mm/day, respectively.
The ONI location effect in the GEV fit is not statistically significant in
this sample ($p=0.5166$).

Other implemented checks include:

- Adding IOD to the GPD log-scale and comparing ONI-only, IOD-only, and
  combined models. IOD-only has the lowest AIC; adding ONI to it is not
  significant ($p=0.6850$), and adding IOD to ONI gives $p=0.0815$.
- Checking ONI-IOD Pearson and Spearman correlations, then comparing
  ONI-only and ONI+IOD held-out likelihood in expanding, year-blocked
  validation. It begins with the earliest training years and evaluates five
  chronological test blocks. The exceedance-day correlations are Pearson
  **0.31** and Spearman **0.33**. Held-out negative log-likelihood is
  **4.520** per exceedance for ONI-only and **4.522** for ONI+IOD, across
  **448** held-out exceedances, so IOD adds negligible predictive
  improvement in this split.
- Modeling the exceedance rate $\zeta_u$ with logistic regression on ONI
  and IOD.
- Comparing clustered and declustered threshold exceedances using several
  runs-method gap lengths.
- Bootstrap, threshold, and infiltration-cap sensitivity analyses.

The un-declustered 100-year POT estimates at neutral ONI / ONI = +1.5 are
**320.8 / 326.9 mm/day**. The high-ONI estimate falls to **301.6 mm/day**
with a two-day declustering gap and **284.9 mm/day** with a three-day gap
(the neutral estimates are 308.5 and 301.9 mm/day). This sensitivity
reinforces that storm dependence and event definition materially affect
extrapolated levels.

The extended output is
[Plots/Extended.png](./Plots/Extended.png); robustness results are in
[Plots/Robustness.png](./Plots/Robustness.png) and the corresponding tables
are in `CSVs/`. The held-out comparison is also plotted in
[Plots/IODBlockedCV.png](./Plots/IODBlockedCV.png).
Fold-level scores and the model summary are saved in
`CSVs/iod_blocked_cv.csv` and `CSVs/iod_blocked_cv_summary.csv`.

### Why use both GPD and GEV?

They are complementary extreme-value approaches with different data
requirements:

- **POT/GPD** uses every JJAS day above the chosen threshold. Here that gives
  708 exceedances, allowing the tail scale to vary with ONI. Its costs are
  threshold selection and the need to consider dependence between nearby
  exceedances.
- **Block-maxima/GEV** uses one maximum per JJAS season, giving 45 annual
  observations. It avoids choosing an exceedance threshold, but discards
  information about other large storms and has less data for estimating
  covariate effects.

The neutral 100-year estimates are close (POT **320.8**, GEV **321.2**
mm/day), as are the ONI = +1.5 estimates (POT **326.9**, GEV **311.0**
mm/day). Neither the POT ONI scale effect ($p=0.8248$) nor the GEV location
effect ($p=0.5166$) is significant. Paired year-block bootstrap bands at
ONI = +1.5 give **[259, 410] mm/day** for the 100-year POT level and
**[241, 414] mm/day** for GEV. These broad intervals show that close point
estimates do not make high-period return levels precise. The bands are plotted in
[Plots/Extended.png](./Plots/Extended.png) and tabulated in
`CSVs/gev_vs_pot_uncertainty.csv`.

### Implications of the extended and robustness figures

The panels in [Plots/Extended.png](./Plots/Extended.png) answer follow-up
questions:

- **GEV versus POT return levels** compares two sampling strategies; their
  broad, overlapping uncertainty bands warn against treating either
  extrapolation as precise.
- **Annual maxima versus ONI** shows the fitted GEV location trend alongside
  the 45 annual maxima. Its weak evidence for an ONI effect is a useful
  contrast with the POT fit.
- **IOD model AIC** asks whether adding IOD improves the scale model. The
  IOD-only model has the lowest AIC, while the combined model does not
  improve held-out prediction over ONI-only.
- **Exceedance-rate logistic model** separates changes in exceedance
  frequency from changes in exceedance size. Its fitted trend is uncertain
  here, so the constant-rate assumption in the core return-level calculation
  remains an important simplification.
- **Declustering sensitivity** shows how estimated tail parameters and the
  ONI test change when nearby exceedances are treated as one storm cluster.
- **Constant versus ONI-dependent exceedance rate** shows how return levels
  can change when both tail size and exceedance frequency are allowed to vary.

The panels in [Plots/Robustness.png](./Plots/Robustness.png) check whether the
main conclusions depend on a particular fit or assumption:

- Bootstrap histograms show uncertainty in the ONI coefficient, shape
  parameter, and return levels across resampled seasons.
- The residual Q-Q plot checks whether transformed exceedances resemble the
  exponential distribution implied by a fitted GPD.
- Threshold sensitivity shows how estimates and uncertainty change as the
  cutoff moves; ONI intervals include zero across the tested thresholds.
- Infiltration-cap sensitivity shows whether the runoff-loss comparison
  depends on the assumed daily cap.

## Monte Carlo water-balance model

The simulation samples two historical JJAS seasons independently within
each ENSO regime. One supplies background rainfall, ET0, and the daily
ONI/IOD path; the second supplies the count, dates, and clustering of
threshold exceedances ($R>u$). GPD amounts are drawn separately for those
event dates using the climate path of the first season and one of the
**300 converged bootstrap tail-parameter sets**. Before inserting those
amounts, background values above the threshold that are not selected as
events are replaced with empirical non-exceedance rainfall from the same
JJAS month and ENSO regime. The simulated number of strict threshold
exceedances therefore matches the occurrence template, rather than
accidentally retaining extra background exceedances at exactly the
threshold. This empirical two-template design decouples heavy-day
occurrence/timing from tail magnitude without fitting a new parametric
storm-arrival process.

For each day, the bucket uses antecedent root-zone saturation
$m_t=\mathrm{clip}(S_{t-1}/S_{\max},0,1)$ to adjust infiltration capacity:

```math
\begin{gathered}
 c_t = c\left[1+(M_d-1)(1-m_t)\right],\\
I_t = \min(R_t,c_t),\\
S_{t}^{*} = S_{t-1}+I_t,\\
\mathrm{stress}_t = \min\left(1,\frac{S_{t}^{*}}{\theta S_{\max}}\right),\\
\mathrm{AET}_t = \min(S_{t}^{*},K_c\,\mathrm{ET0}_t\,\mathrm{stress}_t),\\
Q_t = \max(S_{t}^{*}-\mathrm{AET}_t-S_{\max},0).
\end{gathered}
```

Here $I_t$ is infiltration, $S_t^*$ is storage after infiltration,
$\mathrm{AET}_t$ is actual evapotranspiration, and $Q_t$ is water draining
below the modeled root zone. The model calls $Q_t$ **potential recharge**;
it is an upper bound, not a measured aquifer recharge rate. Runoff is
$R_t-I_t$. The wet-state capacity $c$ is **50 mm/day** in the reference
case; $M_d=1.5$ allows capacity to rise to **75 mm/day** in the driest
modeled root-zone state. The sensitivity run tests $M_d=1.0,1.5,2.0$.
Storage capacity, vegetation response, and the moisture multiplier remain
unmeasured scenario parameters.

This Monte Carlo model produces seasonal distributions and regime-level
summaries; it does **not** forecast rainfall on an exact future calendar date.
The event-count template is sampled independently of the climate/soil
template but remains an empirical draw from the 45-year record. See
[Plots/MonteCarlo.png](./Plots/MonteCarlo.png),
[Plots/Sensitivity.png](./Plots/Sensitivity.png), and `CSVs/` for outputs.

Run `python MonteCarlo.py --benchmark` to compare plain sampling, balanced
sampling, antithetic draws, and the combined design. The benchmark repeats
each strategy 20 times with 2,000 simulated seasons and reports the
repeat-to-repeat standard-deviation ratio for mean runoff, potential
recharge, and runoff share (values above 1 mean lower variability than plain
sampling). In the current benchmark, the combined design lowers runoff,
potential-recharge, and runoff-share variability by factors of about
**2.29**, **2.38**, and **2.29**. Antithetic-only sampling increased
variability for all three metrics. Results depend on this benchmark's
settings. No control-variate estimator is implemented.

Because $c_t$ varies with antecedent storage, a heavy-day tail draw can affect
both runoff and potential recharge when the soil is dry; under wetter states,
capacity approaches the 50 mm/day wet-state value. This is a model
consequence, not field evidence. Daily rainfall still cannot distinguish
within-day storm intensity or duration.

In [Plots/MonteCarlo.png](./Plots/MonteCarlo.png), the first two panels show
seasonal runoff and potential-recharge distributions, while the third
compares the observed-rainfall, fitted-tail, and alternate-tail scenarios.
Across 20,000 simulated seasons per regime, mean runoff is **791.3 mm** for
El Niño templates and **659.7 mm** for Neutral templates. Mean potential
recharge is similar (**2,136.7** and **2,138.5 mm**, respectively). The
simulation reports seasonal quartiles and Monte Carlo standard errors; for
example, the El Niño runoff interquartile range is **605.7–1,006.5 mm** and
its Monte Carlo standard error is **2.93 mm**. These are outputs of the
empirical scenario, not forecasts or evidence that ENSO causes the
difference.

[Plots/Sensitivity.png](./Plots/Sensitivity.png) compares one-at-a-time
parameter extremes and global rank correlations. In the current run,
wet-state capacity changes potential recharge by **51.3%** across its tested
range and runoff share by **−34.1 percentage points**; vegetation factor
changes recharge by **−8.9%**, while the dry-state multiplier changes it by
**0.8%**. The observed-rainfall alternative changes recharge by only
**+0.22%** versus the reference. Signed effects are retained; rankings and
magnitudes depend on the chosen parameter ranges and bucket equations and
are not calibrated importance estimates.

## Exploratory reservoir and groundwater balance

The standalone `python Groundwater.py` simulation is separate from the JJAS
Monte Carlo. It replays the historical IMD daily rainfall and matching ERA5
ET0 series over 1980–2024; it does not generate a stochastic future sequence.
The root-zone
bucket uses the same state-dependent infiltration rule as the JJAS model,
with wet-state capacities **30, 50, and 100 mm/day** and a dry-state
multiplier of **1.5**. It starts with $0.3S_{\max}$ on the first day and
carries soil storage through the full weather record. Its daily runoff and
potential recharge are then routed through an illustrative reservoir and
aquifer accounting model. The capacity values are scenario bounds, not
calibrated Surathkal thresholds.

For runoff $Q_t^{\mathrm{runoff}}$ in mm/day and a hypothetical catchment
area $A_c$ in hectares, assumed captured reservoir inflow is

```math
I_t^{\mathrm{res}} =
0.01\,A_c\,f_c\,Q_t^{\mathrm{runoff}}\quad\text{ML/day},
```

where $f_c$ is the capture fraction. Reservoir storage is capped at
$C=30$ ML. The scenario serves assumed demand $D\in\{0.3,1.0,1.5\}$ ML/day from
available reservoir water first; the remainder is treated as groundwater
pumping. These are project scenarios: 0.3 MLD is an illustrative vacation
case, 1.0 MLD is the baseline, and 1.5 MLD is the high case. They are not
metered demand values:

```math
\begin{gathered}
O_t = \max(S_{t-1}^{\mathrm{res}}+I_t^{\mathrm{res}}-C,0),\\
S_{t}^{*} = \min(C,S_{t-1}^{\mathrm{res}}+I_t^{\mathrm{res}}),\\
W_t^{\mathrm{res}} = \min(D,S_{t}^{*}),\\
S_t^{\mathrm{res}} = S_{t}^{*}-W_t^{\mathrm{res}},\\
W_t^{\mathrm{gw}} = D-W_t^{\mathrm{res}}.
\end{gathered}
```

For assumed aquifer response area $A_a$ in hectares and fraction $f_r$ of
potential recharge that reaches the aquifer, effective recharge is

```math
R_t^{\mathrm{gw}} =
0.01\,A_a\,f_r\,Q_t^{\mathrm{potential}}\quad\text{ML/day}.
```

The annual or January–May net groundwater volume is converted to a
head-equivalent balance using specific yield $S_y$:

```math
\Delta h =
\frac{1000\left(\sum R_t^{\mathrm{gw}}-\sum W_t^{\mathrm{gw}}\right)}
{10{,}000\,A_a\,S_y}\quad\text{m}.
```

Positive values indicate a rise-equivalent; negative values indicate a
drawdown-equivalent. These are balance equivalents, not modeled absolute
water levels. No initial water-table depth is assumed.
They are calculated separately for each year and do not update a persistent
aquifer state; summing them across years is not a forecast of cumulative
water-table change.

The sensitivity grid uses wet-state infiltration capacities **30, 50, and
100 mm/day**,
catchment areas **5, 25, and 100 ha**, capture fractions **0.2, 0.5, and
0.8**, aquifer areas **10, 50, and 120 ha**, recharge fractions **0.1, 0.3,
and 0.5**, specific yields **0.10, 0.25, and 0.35**, and demand levels
**0.3, 1.0, and 1.5 ML/day**. The value
$S_y=0.25$ is an analyst-selected scenario reference, not a local
measurement or calibrated parameter; the remaining bounds are scenario
choices as well.
The diagnostic
[CSVs/Groundwater_infiltration_state.csv](./CSVs/Groundwater_infiltration_state.csv)
groups daily runoff by rainfall below/above 60 mm/day and by antecedent
storage below/above 50% of root-zone capacity. Its companion figure is
[Plots/GroundwaterAntecedentState.png](./Plots/GroundwaterAntecedentState.png).
For the 50 mm/day wet-state case, **21** of the **776** days at or above
60 mm/day occurred in the dry-storage group; the CSV records these counts,
and this small sample must not be interpreted as a stable dry-storm estimate.
The reservoir start state is estimated by repeating the first weather year
until its end-of-year storage converges, then carrying storage through the
record. This spin-up reduces dependence on an arbitrary initial storage but
does not represent actual pre-1980 reservoir operations. For accounting,
the reservoir catchment and aquifer response area are treated as separate
footprints; their real overlap and runoff routing are unknown. The model
does not route drainage that fails to become effective aquifer recharge into
the reservoir; that water is unallocated in this simplified balance, not
evidence of physical disappearance. The model also omits natural groundwater
discharge, other lateral flows, aquifer boundaries, treatment losses, and
operational restrictions.
The project owner cites a NITK student sample titled *NITK Mission Water:
Addressing Water Crisis* (Scribd; author, date, and exact URL not verified)
for source figures of **0.6 MLD from Bangalore**, **2.0 MLD from campus bore
wells**, and additional shallow open-well supply. These figures are
contextual and are not subtracted from scenario demand because source
definitions, availability, and allocation have not been reconciled. The
**1 MLD** NITKere filtration plant capacity is not actual demand; the
**1.26 MLD** STP capacity is potential recycled water, not fresh demand.
Neither capacity is used as a demand observation.
The six three-value parameter ranges and three demand levels form 2,187
parameter combinations for each of the 45 weather years, giving 98,415
annual rows in the results CSV.
Most figures use the reference case: 50 mm/day wet-state infiltration
capacity, 25 ha catchment,
50% runoff capture, 50 ha aquifer area, 30% recharge fraction, and
$S_y=0.25$. The head-equivalent comparison varies aquifer area and specific
yield; the reservoir comparison also includes a 100 ha catchment with 80%
capture.

CGWB/NWDP's quarterly manual groundwater-level resource does contain a
station named **Surathkal** at **12.99444° N, 74.80000° E**. The Karnataka
1991–2020 resource has **90** station records dated 1996–2020; the 2021–2025
resource has **12** records, with the latest dated January 2024. The irregular
sampling and missing later observations make these data useful as local
context, but not as a daily calibration series. `Fetch.py` filters each
download to Surathkal and keeps only its station, district, coordinates,
observation time, and groundwater-level columns. It writes the resulting
files to
[Data/CGWB_Surathkal_Quarterly_Groundwater_1991_2020.csv](./Data/CGWB_Surathkal_Quarterly_Groundwater_1991_2020.csv)
and `Data/CGWB_Surathkal_Quarterly_Groundwater_2021_2025.csv` when its
source download succeeds.
`Groundwater.py` reads these local CSVs when present to make a descriptive
comparison; the records are not used to fit or calibrate model parameters.
See the [CGWB/NWDP dataset](https://nwdp.nwic.gov.in/dataset/gwl-manual-quarterly-central-ground-water-board-department),
[1991–2020 Karnataka file](https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/resource/3dacbc24-b45c-4ffe-8099-f69728ca711b/download/gwl_manual_quarterly_cgwb_ka_1991_2020.csv),
and [2021–2025 Karnataka file](https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/resource/7b76b032-99a5-4725-8a5b-125346e7aebf/download/gwl_manual_quarterly_cgwb_ka_2021_2025.csv).
With the available 90-reading file, the descriptive linear trend in reported
levels is **−0.045 m/year**. The script pairs the last reading through May
with the first reading from October onward in the same year; 21 such pairs
overlap the weather record. Their observed pre-to-post level change has
Pearson correlation **r = 0.310** with the reference case's simulated JJAS
potential recharge. This sparse comparison is not a calibration or
validation result, and no significance test is implied.

The NITKere reservoir is recent, so replaying 1980–2024 weather through this
reservoir model is a **counterfactual scenario**, not observed reservoir
performance. Run `python Groundwater.py` for the reservoir-groundwater
scenario, or `python MonteCarlo.py` for the independent JJAS Monte Carlo.
Both use shared weather inputs but do not depend on each other's outputs.

The groundwater outputs are
[CSVs/Groundwater_scenarios.csv](./CSVs/Groundwater_scenarios.csv) and the
combined [Plots/GroundwaterDashboard.png](./Plots/GroundwaterDashboard.png).
The script also writes `CSVs/Groundwater_demand_summary.csv`,
`CSVs/Groundwater_enso_summary.csv`, `CSVs/Groundwater_sensitivity.csv`,
`CSVs/Groundwater_infiltration_state.csv`, and, when CGWB data are
available, `CSVs/Groundwater_CGWB_comparison.csv`.
The demand plot is
[Plots/GroundwaterDemandSensitivity.png](./Plots/GroundwaterDemandSensitivity.png).
The soil-state diagnostic is
[Plots/GroundwaterAntecedentState.png](./Plots/GroundwaterAntecedentState.png).
The dashboard panels should be read as follows:

1. **January–May head-equivalent sensitivity:** Boxplots vary aquifer area
   and specific yield while holding other reference assumptions fixed. The
   wide shift across groups illustrates how strongly the head conversion
   depends on those uncalibrated values.
2. **Annual supply split:** Reservoir water is used first; groundwater fills
   the modeled shortfall. In the 1 MLD case, median reservoir supply is
   **81.7 ML/year** against median groundwater pumping of **283.3 ML/year**.
   The plot depicts this assumed source priority, not metered campus supply.
3. **Recharge and pumping:** Annual effective recharge and pumping are
   compared as separate balance terms. Their year-to-year crossings do not
   update an aquifer state or represent observed water levels.
4. **Annual head-equivalent balance:** The reference-case median is
   **+0.65 m/year**, with 80% of modeled years positive. January–May
   balances are negative in this run because the seasonal accounting window
   has less modeled recharge. Each bar is a one-year volume-to-head
   equivalent; the bars should not be accumulated as a forecast of water-table
   change.
5. **Wet-state infiltration capacity:** The 30, 50, and 100 mm/day cases
   trade off effective recharge and pumping. Median recharge increases from
   about **257** to **352** and **466 ML/year**, while median pumping
   increases from about **248** to **283** and **346 ML/year**. Median annual
   head equivalents are **+0.06**, **+0.65**, and **+0.90 m/year** in this
   scenario grid.
6. **Upper-capture reservoir scenario:** Inflow, overflow, and maximum daily
   storage are shown for an assumed 100 ha catchment and 80% capture. Storage
   frequently reaches capacity in this scenario, but the catchment and
   operating assumptions are hypothetical.

The [demand plot](./Plots/GroundwaterDemandSensitivity.png) isolates the
assumed demand effect: increasing demand raises groundwater pumping and
changes the median annual head-equivalent from **+2.41 m/year** at 0.3 MLD
to **−0.72 m/year** at 1.5 MLD. The
[antecedent-state plot](./Plots/GroundwaterAntecedentState.png) separates
runoff below/above 60 mm/day by dry/wet root-zone storage. At the 50 mm/day
wet-state capacity, mean runoff on heavy-rain days is about **20.3 mm/day**
for dry storage and **42.9 mm/day** for wet storage, but the dry group contains
only **21** days versus **755** wet-storage days. That contrast is too sparse
to support a stable dry-versus-wet conclusion; the complete counts are in
[CSVs/Groundwater_infiltration_state.csv](./CSVs/Groundwater_infiltration_state.csv).

The wet-state capacity sensitivity changes the scenario components as well
as the net balance. Median effective recharge rises from about **257 ML/year**
at 30 mm/day to **352 ML/year** at 50 and **466 ML/year** at 100. Median
groundwater pumping rises from about **248** to **283** and **346 ML/year**.
The corresponding median annual head-equivalents are **+0.06**, **+0.65**,
and **+0.90 m/year**. These are one-year accounting results under the
reference parameter combination, not cumulative water-table predictions.

Demand sensitivity shows that the assumed demand materially controls the
balance. In the reference parameter case, median groundwater pumping is
**52.9**, **283.3**, and **456.3 ML/year** at 0.3, 1.0, and 1.5 MLD,
respectively, while median reservoir supply is **56.6**, **81.7**, and
**91.2 ML/year**. The corresponding median annual head-equivalents are
**+2.41**, **+0.65**, and **−0.72 m/year**. The sensitivity ranking
attributes about **92.2%** of between-scenario variance in groundwater
pumping to demand; aquifer area ranks first for annual head-equivalent
balance with about **39.3%**, followed by demand at **15.0%**. These are descriptive
main-effect variance shares across this grid, not Sobol indices or causal
effects.

The reference-case ENSO summary groups years by their mean JJAS interpolated
ONI: 7 La Niña, 28 Neutral, and 10 El Niño seasons. Median JJAS potential
recharge is **2,108 mm** in La Niña years, **2,196 mm** in Neutral years,
and **2,223 mm** in El Niño years. Median annual head-equivalents are
similar across phases (**+0.60**, **+0.66**, and **+0.65 m/year**). This is
a descriptive model split, not a
test of H1 or evidence of statistical significance.

These are diagnostics of the assumptions and accounting rules, not
observations or forecasts; they do not validate H1 or establish a
site-specific depletion rate.

## Limitations and remaining work

The results depend on the chosen threshold, the historical sample, and
placeholder bucket-model parameters. Daily rainfall cannot resolve
within-day storm intensity or infiltration. Independent validation against
gauge data and calibrated local soil parameters would be needed before using
the results for operational water planning.

## Groundwater context and next steps

The model has no site-calibrated infiltration or runoff threshold for
Surathkal. A daily rainfall total cannot distinguish 50 mm falling in one
hour from the same amount spread over ten hours, even though the resulting
runoff may differ. Local subdaily rainfall and rainfall-runoff observations
would be needed to calibrate a site-specific rule.

In the separate fixed-cap illustration, the 50 mm/day rule makes runoff
begin above 50 mm/day by definition. Its modeled runoff/recharge crossover
near 100 mm/day also follows from that diagnostic and its assumptions.
Neither is an independently observed field threshold; the water-balance
bucket instead varies infiltration capacity with antecedent soil state.

The daily bucket carries root-zone storage between days and adjusts
infiltration capacity with that state. It does not separately calculate the
preceding five-day rainfall total or represent within-day intensity. A useful
next test is to compare hourly intensity and storm duration for a small
number of heavy events, then compare storms with similar intensity after
different five-day rainfall totals.

The bucket's drainage below the root zone is **potential recharge**, not
water confirmed to have reached an aquifer. The exploratory balance applies
an assumed fraction of it but does not route the remainder to the reservoir,
or model natural groundwater discharge. The public Surathkal CGWB record is
compared descriptively as described above; it is not used for calibration.
Stronger groundwater estimates would require well levels overlapping with
the daily weather period, actual pumping records, and estimates of natural
discharge.

The specific-yield value of **0.25** is an analyst-selected scenario
reference, not a local measurement or calibrated parameter. The sensitivity
ranking shows how this assumption affects the head-equivalent balance; no
additional aquifer-flow parameters are used.

## Related work

Hill, S. A., Meyers, D. Z., Sobel, A. H., Biasutti, M., Cane, M. A.,
Tippett, M. K., & Ahmed, F. (2025). “More extreme Indian monsoon rainfall in
El Niño summers.” *Science*, 389(6766), 1220–1224.
[https://doi.org/10.1126/science.adg5577](https://doi.org/10.1126/science.adg5577).
The paper reports that El Niño can suppress seasonal-mean Indian summer
monsoon rainfall while intensifying daily extremes. It provides broader
context for separating seasonal rainfall from extreme-event behavior; it
does not validate the local Surathkal estimates in this repository.

The project also references a NITK student sample titled *NITK Mission
Water: Addressing Water Crisis* (Scribd; author, date, and exact URL not
verified). The project owner reports source figures of 0.6 MLD from
Bangalore, 2.0 MLD from campus bore wells, and additional shallow open-well
supply. These are context, not a verified total demand or calibrated input;
the groundwater scenario does not yet allocate them among its modeled
sources.


