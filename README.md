# Mangaluru Rainfall and Water-Balance Analysis

Mangaluru lies between the Sahyadri, the Arabian Sea, and the Netravati river
delta. Although the southwest monsoon brings substantial rainfall, water
scarcity can become severe outside the monsoon months. This project examines
rainfall extremes and seasonal water-balance scenarios for Mangaluru and
Surathkal, with particular attention to ENSO, the Indian Ocean Dipole (IOD),
and the uncertain infiltration behavior of laterite soils.

The analysis combines daily rainfall and reference evapotranspiration (ET0)
from the Open-Meteo Historical Weather Archive (ERA5 reanalysis) with NOAA
ONI and IOD indices. It fits extreme-rainfall models and uses historical
monsoon seasons as templates for a Monte Carlo water-balance simulation.
These are exploratory, data-based estimates—not exact-date weather forecasts
or a validated model of groundwater-level change.

## Research hypotheses

**H1 — ENSO-Driven Tail Amplification & Compound Depletion Risk**

> Hypothesis: El Nino shifts coastal rainfall from frequent moderate showers
> toward fewer, heavy-tailed cloudbursts, causing extreme surface runoff.
> Thus, making it a dual menance for the water table in Surathkal.

The exploratory analysis separates rainy-day frequency from wet-day
intensity and measures how much annual rainfall comes from the five wettest
days. In JJAS, wet-day frequency is **87.4%** in La Niña years and **76.4%**
in El Niño years. The conditional 99th-percentile rainfall is **69.06 mm**
and **77.70 mm**, respectively, while Neutral years have the highest value
at **82.60 mm**. The contrast is therefore not a simple, monotonic ENSO
response. Full phase statistics are in [Detailed.md](./Detailed.md).

**H2 — Seasonal Regime Separation**

> Hypothesis: Coastal Karnataka mixes two physically distinct precipitation
> processes 1. SW monsoon supported orographic monsoon rainfall (`JJAS`) and
> 2. Isolated cyclonic transition spikes (`May` and `October`).

The monthly and daily contrasts support treating monsoon rainfall separately
from transition-month extremes: mean monthly rainfall peaks at **668.4 mm**
in July, while May and October average **200.1 mm** and **215.4 mm**. The
largest observed JJAS daily total is **127.6 mm**, compared with **258.4 mm**
in May and **231.4 mm** in October. These statistics motivate the seasonal
split; rainfall totals alone do not establish that the transition-month
storms are cyclonic.

## Climate covariates and extreme-rainfall models

### ENSO and the Indian Ocean Dipole

ENSO is the primary climate signal tested in the rainfall-tail model. IOD is
included as a second, physically relevant Indian Ocean covariate to test
whether an ENSO-only model misses associated variability. The extended
analysis compares models with no covariate, ONI only, IOD only, and both
indices, and separately examines the rate at which threshold exceedances
occur.

In the current exceedance sample, ONI and IOD are correlated (**0.46**).
Adding IOD to the ONI model gives a likelihood-ratio \(p\)-value of **0.0467**,
but the ONI+IOD and IOD-only models have nearly identical AIC values
(difference **0.06**); adding ONI to IOD is not significant
(\(p=0.1514\)). The results make IOD worth testing, but do not establish a
clear, independent contribution from both indices.

### POT/GPD and block-maxima/GEV

The peaks-over-threshold (POT) model fits a generalized Pareto distribution
(GPD) to **165** JJAS rainfall amounts above **60 mm/day**. It retains more
large events than an annual-maxima method and allows the tail scale to vary
with ONI. Its estimates depend on threshold selection and treatment of
clustered storms.

As a complementary check, the generalized extreme-value (GEV) model uses
one JJAS maximum from each of **46** years. It avoids choosing a threshold,
but discards other large storms and has fewer observations for estimating
climate effects. The neutral 100-year estimates are similar (**130.9 mm/day**
for POT; **131.7 mm/day** for GEV), while the estimates at ONI = +1.5 diverge
(**200.0 mm/day** and **140.7 mm/day**, respectively). The POT ONI-scale
effect is significant in this sample (\(p=0.0045\)); the GEV ONI-location
effect is not (\(p=0.2841\)). This divergence makes high-ONI extrapolation
model-dependent; neither fit establishes causation or a certain future
rainfall amount.

## Seasonal water-balance simulation

The Monte Carlo model resamples whole historical JJAS seasons as templates.
Each template preserves the observed sequence of wet and dry days, daily
ET0, and climate-index paths. Rainfall amounts on days above the GPD
threshold are redrawn from the fitted tail using **300 bootstrap parameter
sets**; other daily rainfall amounts remain unchanged. The daily bucket
accounts for infiltration, root-zone storage, evapotranspiration, runoff,
and drainage below the modeled root zone. That drainage is reported as
**potential recharge**—an upper bound, not measured groundwater recharge.

Balanced sampling of seasons and parameter sets, antithetic random draws,
and a control variate reduce simulation noise. The outputs are seasonal
scenario distributions, not forecasts for a particular future date. Heavy
day counts and timing come from the historical templates; only their sizes
are modeled.

The base infiltration cap is **50 mm/day**, below the **60 mm/day** GPD
threshold. Consequently, resampling heavy-day amounts changes modeled
runoff but not infiltration or recharge from those heavy days under the base
setting. Varying the cap above the threshold can affect recharge; this is a
property of the bucket rule, not evidence about actual laterite behavior.

## Exploratory reservoir and groundwater scenario

`python Groundwater.py` runs a separate full-year scenario using
the 1980–2025 weather series. It tests how a **30 ML** reservoir might offset
an assumed **1 MLD** campus demand, with any remaining demand assigned to
groundwater. That demand is a project assumption; a public report's 1 MLD
figure is the NITKere filtration plant's capacity, not verified campus demand
([The Hindu](https://www.thehindu.com/news/cities/Mangalore/nitk-surathkal-starts-using-water-stocked-at-nitkere/article71560951.ece)).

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

The analysis has no site-calibrated daily runoff threshold for Surathkal.
Instead, it treats the infiltration cap as an uncertain scenario parameter:

- Base cap: **50 mm/day**.
- Robustness checks for runoff loss: **25, 30, 40, 50, 60, 75, and 100 mm/day**.
- Monte Carlo water-balance sensitivity: **30–100 mm/day**.

For daily rainfall \(R\) and cap \(c\), the model assigns infiltration
\(\min(R,c)\) and runoff \(R-\min(R,c)\). Thus, runoff begins above the
assumed cap by construction. The reported crossover between modeled runoff
and potential recharge (around **100 mm/day** under the current assumptions)
also follows from the model rule; neither value is an observed field
threshold.

The daily data cannot distinguish **50 mm in one hour** from the same amount
spread over ten hours, although their runoff may differ. The cited
**6–30 mm/hour** infiltration rates for lateritic soils in Dakshina Kannada
are regional, hourly context—not a calibrated daily value for this site.
The bucket carries soil storage from day to day, but its infiltration cap
does not respond to an explicit five-day antecedent-rainfall measure.

“Depletion risk” is part of the H1 hypothesis. The JJAS Monte Carlo still
does not estimate groundwater levels; the separate full-year scenario only
translates assumed recharge and pumping into a relative head-equivalent
balance. Potential recharge is not water confirmed to have reached an
aquifer, and the Surathkal well records are context rather than model inputs.

## Limitations, workarounds, and next steps

The analyses are designed to expose uncertainty rather than imply field
calibration. The workarounds below keep the results interpretable for now;
resolving the limitations would require local measurements or a longer
record.

| Limitation | Current handling and why | What would address it |
| :--- | :--- | :--- |
| **Weather is gridded reanalysis, not a campus rain-gauge record.** Coastal and orographic rainfall can vary over short distances; daily data also hide storm intensity within the day. | The same 1980–2025 daily rainfall and ET0 series is used consistently across the analyses. Results are described as exploratory, not as measured campus rainfall or exact-date forecasts. | Compare with quality-controlled NITK/IMD gauges; use hourly rainfall for heavy-storm and runoff analysis; compare ET0 with a local or independent reference. |
| **The extreme-value sample is short.** There are 46 JJAS seasons and 165 observations above the 60 mm/day POT threshold; return levels extrapolate beyond the observed record. POT and GEV estimates also diverge at high ONI. | POT uses multiple exceedances while GEV provides a separate annual-maxima check. Year-block bootstrap and threshold/robustness checks show uncertainty; the disagreement is reported rather than averaged away. | Extend the record with verified station data, assess threshold stability and model fit, and retain model-form uncertainty in any return-level interpretation. |
| **Heavy-rain occurrence and timing are not forecast.** The Monte Carlo borrows the number and timing of heavy days from historical JJAS seasons and models only their amounts. | Whole-season templates preserve real wet/dry sequences instead of inventing an occurrence process unsupported by 46 years of data. | With longer observations, model exceedance frequency, storm clustering, and timing separately, then validate on withheld years. |
| **ENSO and IOD do not provide independent, causal explanations.** ONI and IOD are correlated in the exceedance sample (about 0.46), and statistical association alone does not establish a physical cause. | Several covariate combinations are compared; the README reports their uncertainty and avoids claiming that either index causes an event. | Test the relationships on longer, independent records and examine lagged/asymmetric effects with physical and statistical justification. |
| **Laterite runoff has no measured fixed daily cutoff for Surathkal.** A daily cap cannot distinguish a short intense storm from the same total spread over hours, and real infiltration changes with wetness. | The 50 mm/day cap is an explicit placeholder, not a field threshold. Robustness and scenario runs vary it (including 30, 50, and 100 mm/day); potential recharge is labelled an upper-bound bucket output. | Obtain hourly rainfall, antecedent soil-moisture/rainfall, and local infiltration or runoff observations; calibrate a wetness-dependent rule against events. |
| **Root-zone and recharge parameters are placeholders.** Storage capacity, vegetation response, and initial soil moisture are not calibrated; drainage below the bucket is not confirmed aquifer recharge. | Parameter sensitivity ranks the assumptions, and the output is called *potential recharge* rather than measured recharge. | Measure or source local soil-water retention and vegetation inputs, validate ET0, and compare modeled recharge timing with nearby well-level rises. |
| **Local groundwater observations are sparse.** The Surathkal CGWB record is intermittent, not a daily NITK campus series. | It is cited as context, not used for calibration. | Obtain a regularly monitored, geolocated well record and align it with rainfall and pumping data. |
| **Reservoir and demand inputs are incomplete.** The capacity is known, but catchment, operations, losses, and campus pumping share are not; 1 MLD is an assumed demand, not a measured value. | The scenario sends unmet assumed demand to groundwater and varies catchment and capture assumptions; it is not an operating model. | Use demand meters, reservoir inflow/storage records, source-specific pumping data, and a mapped catchment. |
| **Head-equivalent changes are not water-table predictions.** Aquifer area and recharge fraction are unknown; specific yield 0.25 is literature-based, and groundwater flows are simplified. | Results are relative balances across sensitivity ranges, not absolute depths; reservoir and aquifer footprints are kept separate for accounting. | Establish aquifer boundaries, baseline well levels, local specific yield, recharge, and natural-discharge estimates. |
| **The reservoir replay is counterfactual.** NITKere did not operate over the 1980–2025 weather period. | The groundwater mode is separate and labelled a scenario, with storage initialized empty. | Validate with reservoir operation records and use realistic future weather and operating conditions. |
| **Some aquifer values are not used.** I came across depth, porosity, and conductivity estimates, but they do not establish local geometry or flow behavior. | Specific yield 0.25 is only a sensitivity reference; the other values are not inserted without a justified model. | Verify the estimates locally before adding depth-dependent storage or groundwater-flow processes. |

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
- [Plots/Extended.png](./Plots/Extended.png) compares GEV and POT, tests IOD,
  separates exceedance frequency from size, and checks declustering.
- [Plots/Robustness.png](./Plots/Robustness.png) shows bootstrap uncertainty
  and whether tail estimates change with threshold or runoff-cap assumptions.
- [Plots/MonteCarlo.png](./Plots/MonteCarlo.png) compares seasonal runoff and
  potential recharge across template regimes and shows how the modeled tail
  changes runoff.
- [Plots/Sensitivity.png](./Plots/Sensitivity.png) ranks the placeholder
  hydrology assumptions by their influence on recharge and runoff share.
- [Plots/GroundwaterDashboard.png](./Plots/GroundwaterDashboard.png) combines
  the groundwater scenario's supply, recharge/pumping, head-equivalent,
  runoff-cap, and reservoir diagnostics. Detailed explanations are in
  [Detailed.md](./Detailed.md).

## Run the full workflow

Run commands from the repository root, in this order:

1. `python Fetch.py` — downloads rainfall, ONI, IOD, ET0, and quarterly
   CGWB groundwater reference data into `Data/`. Groundwater observations are
   contextual only; the scenario model does not read them.
2. `python EDA.py` — creates the combined exploratory figure.
3. `python Pareto.py` — runs the core POT/GPD analysis.
4. `python Extended.py` — runs the GEV, IOD, exceedance-rate, and
   declustering checks.
5. `python Robustness.py` — runs bootstrap, threshold, and cap checks.
6. `python MonteCarlo.py` — runs the water-balance simulation.
7. `python Sensitivity.py` — separately compares outputs across the selected
   hydrology ranges and tail-model alternatives; it is not a MonteCarlo option.
8. `python Groundwater.py` — independently runs the exploratory
   reservoir and groundwater scenario.

Input data is stored in `Data/`, figures in `Plots/`, and result tables in
`CSVs/`. See [Detailed.md](./Detailed.md) for the equations, full results,
assumptions, and limitations.

## Acknowledgements

I am grateful to Dr. Bera of the Department of Mathematical and Computational
Sciences (MACS), and Dr. Chandan Pradhan and Dr. Jacklin of the Department of
Water Resources and Ocean Engineering (WROE), NITK, for their specific
guidance. Dr. Bera's input helped shape the statistical framing; Dr. Pradhan's
and Dr. Jacklin's guidance informed the rainfall-runoff and laterite
infiltration assumptions, groundwater context, and the limits placed on the
hydrological interpretation.
