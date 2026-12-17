# Mangaluru
Sits at the confluence of the Sahyadri, the Arabian Sea, and the delta plains of the Netravati and surrounding rivers. It naturally receives plenty of rain from the SW monsoon, but still faces a water crisis, sometimes extreme in non-monsoon months. This is primarily because of its laterite soil, and the same is expected to increase severalfold because of the El Niño this year.

1.I attempt to use past daily rainfall from the IMD 0.25° grid and reference evapotranspiration (ET0) from the Open-Meteo Historical Weather Archive (ERA5 reanalysis) for Mangaluru and surrounding areas to model extreme rainfall behavior and predict rain risk.

2.I also take NOAA data to incorporate the El Niño and the sharp rise in it to model a non-stationary extreme rainfall system and compare it with the historical rainfall modeling, while analyzing why these systems are very inefficient or inaccurate for the coastal Karnataka region, especially because of the laterite soil.

3.Then I also run a Monte Carlo simulation with variance reduction to assess water depletion risk for the Surathkal region broadly and also for my own college, NITK Surathkal, under the modeled rainfall system.

Analysis of Raw data gives rise to a couple of hypothesis:

**H1 — ENSO-Driven Tail Amplification & Compound Depletion Risk**
>Hypothesis: El Nino shifts coastal rainfall from frequent moderate showers toward fewer, heavy-tailed cloudbursts, causing extreme surface runoff. Thus, making it a dual menance for the water table in Surathkal.

>Exploratory Evidence : Across `JJAS`, rainy-day frequency (`> 2.5 mm`) drops from **87.9%** in La Niña to **83.2%** in El Niño, while conditional 99th-percentile intensity rises from **67.64 mm** to **84.30 mm** (`Plots 1 & 2`). The semi-log survival curve confirms heavy upper-tail decay past **60–80 mm/day**, with El Niño exceeding **80 mm/day** on **1.35%** of wet days (>5× La Niña's **0.26%**), and concentrating **14.99%** of annual rainfall into the top 5 storm days versus **13.89%** in Neutral years (`Plot 4`).

**H2 — Seasonal Regime Separation**
>Hypothesis: Coastal Karnataka mixes two physically distinct precipitation processes 1. SW monsoon supported orographic monsoon rainfall (`JJAS`) and 2. Isolated cyclonic transition spikes (`May` and `October`).

>Exploratory Proof: `JJAS` dominates cumulative volume (peaking at **668.4 mm/mo** in July) with daily maxima bounded at **127.6 mm**, whereas May (**258.4 mm/day**) and October (**231.4 mm/day**) produce single-day spikes more than double any `JJAS` peak despite low monthly averages (`Plot 3`).


| ENSO Regime | JJAS Wet Days (>2.5 mm) | Rainy-Day Freq (%) | Mean Wet Rain (mm) | 95th Pct Wet (mm) | 99th Pct Wet (mm) | P(R > 80 mm \| Wet) | Top-5 Days Share (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **La Niña** | 779 | 87.9% | 18.43 | 52.73 | 67.64 | 0.26% | 14.56% |
| **Neutral** | 3,086 | 84.4% | 19.26 | 54.90 | 81.61 | 1.07% | 13.89% |
| **El Niño** | 889 | 83.2% | 19.87 | 57.56 | 84.30 | 1.35% | 14.99% |

**The introduction above is restored from the earlier README, with item 1's
data-source wording updated to match the current pipeline. Its exploratory
figures describe the earlier ERA5 analysis; the updated IMD-primary analysis
and current results follow below.**

## Rainfall sources

The main rainfall analyses use the IMD 0.25° grid at 13.00°N, 74.75°E,
about 15 km from the project point; it is not a campus gauge. The ERA5-labelled
Open-Meteo rainfall series is archived at
[`Data/Archive/MlrRaindata.csv`](./Data/Archive/MlrRaindata.csv) and retained
for source comparison. ET0 remains from Open-Meteo. The saved comparison
series was fetched before the API model was pinned; `Fetch.py` now explicitly
requests ERA5 for any future download.

Across 1980–2024, IMD and the archived series have daily correlation **0.647**
(**0.463** on days both exceed 2.5 mm). IMD has mean JJAS rainfall of
**3,153 mm/year**, versus **1,992 mm/year** for the archive series, and
**708** versus **157** JJAS days above 60 mm/day. A descriptive split shows
the archive series' mean annual total rising from **2,380 mm** in 1980–2016
to **3,391 mm** in 2017–2024; IMD changes from **3,619** to **3,901 mm**.
This does not establish a product discontinuity or a climate cause. A
one-day shift does not improve the paired correlation materially
(**0.647** at zero offset; **0.644** when pairing ERA5 day *d* with IMD day
*d*+1).

At a quantile-matched 97.14th percentile, the fitted thresholds are **60.0**
mm/day for the archive and **110.8 mm/day** for IMD. The IMD ONI scale
coefficient remains near zero ($\beta_1=-0.058$, $p=0.723$); the
ERA5-labelled series gives $\beta_1=0.464$ ($p=0.0036$). The discrepancy is
source sensitivity, not evidence that either product is more accurate at
the project site. See [the comparison figure](./Plots/RainfallSourceComparison.png)
and the `CSVs/rainfall_source_*.csv` tables.

## Current research hypotheses and results

**H1 — ENSO and rainfall extremes**

> Does the distribution of heavy JJAS rainfall vary across ENSO phases, and
> how would any differences affect runoff in the simplified bucket model?

The exploratory analysis separates rainy-day frequency from wet-day
intensity and measures how much annual rainfall comes from the five wettest
days. In JJAS, wet-day frequency is **80.8%** in La Niña years and **69.8%**
in El Niño years. The conditional wet-day 99th percentiles are **149.29 mm**
and **154.38 mm**, respectively; the Neutral estimate is **149.34 mm**.
This descriptive contrast is not evidence of a causal ENSO response. EDA
labels each day using its calendar-month ONI; Monte Carlo labels each season
using its mean interpolated JJAS ONI. Both use inclusive ±0.5 thresholds.
Full phase statistics are in [Detailed.md](./Detailed.md).

**H2 — Seasonal Regime Separation**

> Do June–September monsoon rainfall and May/October rainfall have different
> statistical regimes that should be analyzed separately?

The monthly and daily contrasts support treating monsoon rainfall separately
from transition-month extremes: mean monthly rainfall peaks at **1,067.9 mm**
in July, while May and October average **164.3 mm** and **206.7 mm**. The
largest observed JJAS daily total is **294.3 mm**, compared with **277.7 mm**
in May and **173.4 mm** in October. These statistics motivate the seasonal
split; rainfall totals alone do not establish that the transition-month
storms are caused by any particular process.

## Climate covariates and extreme-rainfall models

### ENSO and the Indian Ocean Dipole

ENSO is the primary climate signal tested in the rainfall-tail model. IOD is
included as a second, physically relevant Indian Ocean covariate to test
whether an ENSO-only model misses associated variability. The extended
analysis compares models with no covariate, ONI only, IOD only, and both
indices, and separately examines the rate at which threshold exceedances
occur.

In the current exceedance sample, ONI and IOD are correlated (Pearson
**0.31**, Spearman **0.33**). IOD-only has the lowest AIC; adding IOD to ONI
gives a likelihood-ratio $p$-value of **0.0815**, and adding ONI to IOD gives
$p=0.6850$. An expanding, year-blocked comparison gives held-out GPD
negative log-likelihoods of **4.520** per exceedance for ONI-only and
**4.522** for ONI+IOD across **448** held-out exceedances. IOD adds negligible
predictive improvement in this split; the results do not establish a causal
or independent contribution.

### POT/GPD and block-maxima/GEV

The peaks-over-threshold (POT) model fits a generalized Pareto distribution
(GPD) to **708** JJAS rainfall amounts above **60 mm/day** (**12.9%** of
5,490 JJAS days, about the 87th percentile). It retains more large events
than an annual-maxima method and allows the tail scale to vary with ONI. Its
estimates depend on threshold selection and treatment of clustered storms.
The 1,000 year-block bootstrap interval for the ONI scale coefficient is
**[−0.118, 0.142]** (two-sided sign-tail estimate **p ≈ 0.846**); the
ONI-dependent POT fit gives $p=0.8248$. At ONI = +1.5, the 100-year POT
return-level interval is **259–410 mm/day**. The observed JJAS-mean ONI
range is **−1.10 to +1.24**, so +1.5 is a modest extrapolation.

As a complementary check, the generalized extreme-value (GEV) model uses
one JJAS maximum from each of **45** years. It avoids choosing a threshold,
but discards other large storms and has fewer observations for estimating
climate effects. Neutral 100-year estimates are similar (**320.8 mm/day**
for POT; **321.2 mm/day** for GEV). At ONI = +1.5 they are **326.9** and
**311.0 mm/day**, respectively; neither the POT ONI effect ($p=0.8248$) nor
the GEV location effect ($p=0.5166$) is significant. The high-ONI 100-year
intervals are **259–410 mm/day** for POT and **241–414 mm/day** for GEV.
After declustering, the 100-year high-ONI POT estimates are **301.6 mm/day**
at gap $r=2$ and **284.9 mm/day** at $r=3$ (versus **326.9 mm/day** with no
declustering). These wide, model-dependent estimates are not certain future
rainfall amounts.

## Seasonal water-balance simulation

The Monte Carlo model resamples historical JJAS seasons as templates.
One supplies background rainfall, daily ET0, and climate-index paths; an
independently sampled season in the same ENSO regime supplies the count and
dates of days above the GPD threshold. Background exceedances not used as
events are replaced by non-exceedance rainfall matched to month and regime
before event amounts are redrawn from the fitted tail using **300 converged
bootstrap parameter sets**. This prevents background and synthetic tails from being
counted together. The daily bucket accounts for infiltration, root-zone
storage, evapotranspiration, runoff, and drainage below the modeled root
zone. That drainage is reported as **potential recharge**—an upper bound,
not measured groundwater recharge.

Balanced sampling of seasons and parameter sets and antithetic random draws
reduce repeat-to-repeat variability. In the 20-repeat benchmark, the
combined design reduced variability by factors of **2.29** for runoff,
**2.38** for recharge, and **2.29** for runoff share; antithetic sampling
alone increased it. No control-variate estimator is implemented. The
simulation also reports Monte Carlo standard errors and seasonal
interquartile ranges. These are seasonal scenario distributions, not
forecasts for a particular future date.

The wet-state infiltration capacity is **50 mm/day** and increases by a
factor of up to **1.5** when the root zone is dry. Thus, resampled heavy-day
amounts can affect both runoff and potential recharge, depending on the
carried soil state. These capacities are scenario assumptions, not local
laterite measurements. In the corrected reference run, mean El Niño runoff
is **791 mm/season** versus **660 mm/season** for Neutral templates, while
mean potential recharge is similar (**2,137** versus **2,138 mm/season**).
The runoff contrast is a model outcome tied to occurrence and wetness
templates, not evidence that the near-zero fitted ONI tail-scale coefficient
causes the difference.

## Exploratory reservoir and groundwater scenario

`python Groundwater.py` runs a separate full-year scenario using
the 1980–2024 IMD rainfall series and matching ERA5 ET0. It tests how a
**30 ML** reservoir might offset assumed demands of **0.3, 1.0, and 1.5 MLD**,
with any remaining demand assigned to groundwater. These demand levels are
scenario assumptions; a public report's 1 MLD figure is the NITKere
filtration plant's capacity, not verified campus demand
([The Hindu](https://www.thehindu.com/news/cities/Mangalore/nitk-surathkal-starts-using-water-stocked-at-nitkere/article71560951.ece)).
At the 1 MLD reference case, median annual groundwater pumping is **283 ML**
and reservoir supply is **82 ML**; the median annual head-equivalent balance
is **+0.65 m/year**. The reservoir start state uses a repeated-first-year
spin-up, not observed operating history.

The output is a sensitivity scenario, not a groundwater-level forecast. Its
assumptions, equations, local well-data context, and dashboard explanations
are in [Detailed.md](./Detailed.md). Results are saved in
[CSVs/Groundwater_scenarios.csv](./CSVs/Groundwater_scenarios.csv) and the
combined [Plots/GroundwaterDashboard.png](./Plots/GroundwaterDashboard.png).

The two simulations can run independently: `python MonteCarlo.py` runs the
JJAS Monte Carlo, while `python Groundwater.py` runs the
reservoir-groundwater scenario. They share inputs but neither needs the
other's outputs.

## Laterite assumptions and model scope

The analysis has no site-calibrated infiltration threshold for Surathkal.
The water-balance bucket uses a state-dependent capacity:

- Reference wet-state capacity: **50 mm/day**, with a dry-state multiplier
  of **1.5**.
- Water-balance sensitivity: **30, 50, and 100 mm/day**.
- Separate fixed-cap diagnostic: **25, 30, 40, 50, 60, 75, and 100 mm/day**.

For daily rainfall $R$, wet-state capacity $c$, and antecedent root-zone
saturation $m$, the bucket sets capacity to
$c[1+0.5(1-m)]$. Dry soil therefore permits more infiltration than wet soil.
The separate fixed-cap diagnostic partitions rainfall by an assumed cap;
neither approach provides an observed field threshold.

The daily data cannot distinguish **50 mm in one hour** from the same amount
spread over ten hours, although their runoff may differ. The bucket carries
soil storage from day to day, but its infiltration cap does not respond to
an explicit five-day antecedent-rainfall measure.

The runoff and recharge implications are exploratory. The JJAS Monte Carlo
does not estimate groundwater levels; the separate full-year scenario only
translates assumed recharge and pumping into a relative head-equivalent
balance. Potential recharge is not water confirmed to have reached an
aquifer, and the Surathkal well records are context rather than model inputs.

## Limitations and next steps

The analyses are designed to expose uncertainty rather than imply field
calibration. Resolving the limitations would require local measurements or a
longer record.

| Limitation | Current handling and why | What would address it |
| :--- | :--- | :--- |
| **Rainfall is gridded, not a campus gauge record.** The IMD cell is about 15 km away; daily data hide storm intensity within the day. The archived Open-Meteo series also changes sharply after 2017, and its original model selection was not pinned. | IMD is primary; the archived series is retained for comparison. A one-day offset check and a descriptive 2017 split are reported, but neither validates the products or explains the archive-series change. | Compare with quality-controlled gauges; investigate the archive-series discontinuity and accumulation window; use hourly rainfall for heavy-storm and runoff analysis. |
| **The extreme-value sample is short.** There are 45 JJAS seasons and 708 observations above the 60 mm/day POT threshold; return levels extrapolate beyond the record. | POT and GEV are compared; year-block intervals are wide, threshold checks extend through 120 mm/day, and declustered levels are reported separately. | Extend the record with verified station data, assess threshold stability and fit, and retain model-form and clustering uncertainty. |
| **Heavy-rain occurrence and timing are not forecast.** Monte Carlo resamples event counts and dates from historical seasons and models their amounts separately. | Same-regime occurrence templates retain observed timing; background exceedances are replaced before simulated tail amounts are inserted. | With longer observations, fit and validate an occurrence model that preserves storm clustering. |
| **ENSO and IOD do not provide independent, causal explanations.** ONI and IOD are correlated in the exceedance sample (Pearson 0.31, Spearman 0.33); high ONI +1.5 is slightly above the observed JJAS-mean maximum (+1.24). | Covariate combinations and chronological held-out prediction are compared without causal claims. | Test these relationships on longer, independent records and examine lagged/asymmetric effects with physical justification. |
| **Laterite runoff has no measured fixed daily cutoff for Surathkal.** A daily cap cannot distinguish a short intense storm from the same total spread over hours, and real infiltration changes with wetness. | The 50 mm/day cap is an explicit placeholder, not a field threshold. Robustness and scenario runs vary it (including 30, 50, and 100 mm/day); potential recharge is labelled an upper-bound bucket output. | Obtain hourly rainfall, antecedent soil-moisture/rainfall, and local infiltration or runoff observations; calibrate a wetness-dependent rule against events. |
| **Root-zone and recharge parameters are placeholders.** Storage capacity, vegetation response, and initial soil moisture are not calibrated; drainage below the bucket is not confirmed aquifer recharge. | Parameter sensitivity ranks the assumptions, and the output is called *potential recharge* rather than measured recharge. | Measure or source local soil-water retention and vegetation inputs, validate ET0, and compare modeled recharge timing with nearby well-level rises. |
| **Local groundwater observations are sparse.** The Surathkal CGWB record is intermittent, not a daily NITK campus series. | It is cited as context, not used for calibration. | Obtain a regularly monitored, geolocated well record and align it with rainfall and pumping data. |
| **Reservoir and demand inputs are incomplete.** The scenario assumes 30 ML capacity; catchment, operations, losses, and campus pumping share are not established, and 1 MLD is an assumed demand, not a measured value. | The scenario sends unmet assumed demand to groundwater and varies catchment and capture assumptions; it is not an operating model. | Use demand meters, reservoir inflow/storage records, source-specific pumping data, and a mapped catchment. |
| **Head-equivalent changes are not water-table predictions.** Aquifer area and recharge fraction are unknown; the 0.25 specific-yield reference is not calibrated locally, and groundwater flows are simplified. | Results are relative balances across sensitivity ranges, not absolute depths; reservoir and aquifer footprints are kept separate for accounting. | Establish aquifer boundaries, baseline well levels, local specific yield, recharge, and natural-discharge estimates. |
| **The reservoir replay is counterfactual.** NITKere did not operate over the 1980–2024 IMD rainfall period. | The groundwater mode is a scenario; reservoir storage is initialized by repeated-first-year spin-up, not operating history. | Validate with reservoir operation records and use realistic future weather and operating conditions. |

These are not all solved by adding more parameters. The highest-value next
steps are local hourly rainfall and runoff observations, regularly measured
groundwater levels, metered campus demand/pumping, and NITKere inflow and
storage records. Until then, the scenario ranges are for sensitivity and
research scoping—not operational water-supply decisions.

## Figures and interpretation

- [Plots/EDAplots.png](./Plots/EDAplots.png) compares ENSO-phase tail
  survival, wet-day frequency and intensity, monthly totals versus daily
  peaks, and annual rainfall concentration. It motivates the hypotheses and
  the separation of monsoon volume from transition-month extremes.
- [Plots/GPDplots.png](./Plots/GPDplots.png) checks the fitted tail, compares
  return levels, shows how the fitted level changes with ONI, and includes
  the threshold and infiltration-cap diagnostics.
- [Plots/RainfallSourceComparison.png](./Plots/RainfallSourceComparison.png)
  compares the IMD grid with the archived Open-Meteo rainfall series.
- [Plots/Extended.png](./Plots/Extended.png) compares GEV and POT, tests IOD,
  separates exceedance frequency from size, and checks declustering.
- [Plots/Robustness.png](./Plots/Robustness.png) shows bootstrap uncertainty
  and whether tail estimates change with threshold or runoff-cap assumptions.
- [Plots/MonteCarlo.png](./Plots/MonteCarlo.png) compares seasonal runoff and
  potential recharge across template regimes and shows how the modeled tail
  changes runoff. The figure uses corrected event sampling; outputs include
  seasonal IQRs and Monte Carlo standard errors.
- [Plots/Sensitivity.png](./Plots/Sensitivity.png) ranks the placeholder
  hydrology assumptions by their influence on recharge and runoff share.
- [Plots/GroundwaterDashboard.png](./Plots/GroundwaterDashboard.png) combines
  the groundwater scenario's supply, recharge/pumping, head-equivalent,
  runoff-cap, and reservoir diagnostics. Detailed explanations are in
  [Detailed.md](./Detailed.md).
- [Plots/GroundwaterDemandSensitivity.png](./Plots/GroundwaterDemandSensitivity.png)
  shows how assumed demand shifts the modeled supply split and annual
  head-equivalent balance.
- [Plots/GroundwaterAntecedentState.png](./Plots/GroundwaterAntecedentState.png)
  shows daily runoff by rainfall and antecedent-soil classes, with sample
  sizes annotated on the points.

## Run the full workflow

Run commands from the repository root, in this order:

1. `python Fetch.py` — downloads the Open-Meteo rainfall series, ONI, IOD,
   ET0, and quarterly CGWB groundwater reference data into `Data/`.
   Groundwater observations are contextual only; the scenario model does
   not read them.
2. `python Fetch.py --imd-only` — downloads the full annual IMD grids for
   1980–2024 and retains the nearest Mangaluru cell. The first download
   transfers about 1.15 GB.
3. `python CompareRainfall.py` — regenerates the source, period, lag, and
   quantile-matched POT comparisons.
4. `python EDA.py` — creates the combined exploratory figure.
5. `python Pareto.py` — runs the core POT/GPD analysis.
6. `python Extended.py` — runs the GEV, IOD, exceedance-rate, and
   declustering checks.
7. `python Robustness.py` — runs bootstrap, threshold, and cap checks.
8. `python MonteCarlo.py` — runs the water-balance simulation; add
   `--benchmark` to compare sampling variability.
9. `python Sensitivity.py` — separately compares outputs across the selected
   hydrology ranges and tail-model alternatives; it is not a MonteCarlo option.
10. `python Groundwater.py` — independently runs the exploratory
   reservoir and groundwater scenario.

Input data is stored in `Data/`, figures in `Plots/`, and result tables in
`CSVs/`. See [Detailed.md](./Detailed.md) for the equations, full results,
assumptions, and limitations.

## Related work

- Hill et al. (2025), “More extreme Indian monsoon rainfall in El Niño
  summers,” *Science*. [doi:10.1126/science.adg5577](https://doi.org/10.1126/science.adg5577).
  This study motivates the ENSO/extreme-rainfall question; it does not
  validate this local grid-cell analysis.
- *NITK Mission Water: Addressing Water Crisis*, a student thesis/sample
  cited for campus water-source context. Its author, date, and source URL
  have not been independently verified, so its supply figures are not used
  as measured model inputs.

## Acknowledgements

I am grateful to Dr. Bera of the Department of Mathematical and Computational
Sciences (MACS), and Dr. Chandan Pradhan and Dr. Jacklin of the Department of
Water Resources and Ocean Engineering (WROE), NITK, for their specific
guidance. Dr. Bera's input helped shape the statistical framing; Dr. Pradhan's
and Dr. Jacklin's guidance informed the rainfall-runoff and laterite
infiltration assumptions, groundwater context, and the limits placed on the
hydrological interpretation.
