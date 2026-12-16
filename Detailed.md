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

Daily rainfall and reference evapotranspiration (ET0) come from the Open-Meteo
historical archive at the project location. NOAA ONI and IOD values are used as
climate covariates. The EDA groups days into La Niña, Neutral, and El Niño
phases, then compares wet-day frequency, wet-day intensity, monthly rainfall,
and annual rainfall concentration.

The table below records the current output of `EDA.py`; results may change if
the source data or phase definitions change.

| ENSO phase | JJAS wet days (>2.5 mm) | Wet-day frequency | Mean wet rain (mm) | 95th percentile (mm) | 99th percentile (mm) | P(R > 80 mm \| wet day) | Top-5 annual rain share |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| La Niña | 797 | 87.4% | 19.23 | 55.12 | 69.06 | 0.38% | 13.33% |
| Neutral | 3,074 | 86.7% | 19.87 | 55.57 | 82.60 | 1.17% | 14.09% |
| El Niño | 883 | 76.4% | 17.03 | 49.91 | 77.70 | 0.91% | 15.42% |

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
\(u=60\text{ mm/day}\). NOAA's three-month ONI values are anchored to their
window end month and interpolated to daily values.

For exceedance \(y=R-u\), the GPD density is

\[
f(y\mid\sigma,\xi)=\frac{1}{\sigma}
\left(1+\xi\frac{y}{\sigma}\right)^{-1/\xi-1},
\qquad 1+\xi y/\sigma>0.
\]

The model uses a log-linear scale,
\(\sigma(E)=\exp(\beta_0+\beta_1E)\), where \(E\) is ONI. This ensures a
positive scale; the shape parameter \(\xi\) is held constant. The threshold
produces 165 exceedances out of 5,612 JJAS days, so the estimated exceedance
rate is \(\zeta_u=0.0294\).

The likelihood-ratio statistic compares the ONI-dependent model with a
stationary-scale model:

\[
D=2(\mathrm{NLL}_0-\mathrm{NLL}_1)\sim\chi^2_1.
\]

Numerical Hessians estimate parameter covariance; the return-level intervals
use the delta method. The \(T\)-year return level is computed as

\[
x_T=u+\frac{\sigma}{\xi}
\left[(T n_y \zeta_u)^\xi-1\right],
\]

where \(n_y=122\) JJAS days per year. As \(\xi\to0\), the expression tends to
\(u+\sigma\log(Tn_y\zeta_u)\).

### Core model results

| Quantity | Current estimate |
| :--- | :--- |
| Likelihood-ratio test | \(D=8.0827,\ p=0.0045\) |
| ONI scale coefficient \(\beta_1\) | \(0.4533\), SE \(0.1577\) |
| GPD shape \(\xi\) | \(-0.1122\), SE \(0.0900\) |
| Scale at ONI = 0 | 16.47 mm |
| Scale at ONI = +1.5 | 32.51 mm |
| 100-year return level, ONI = 0 | 130.9 mm/day |
| 100-year return level, ONI = +1.5 | 200.0 mm/day |

The combined rainfall figure
[Plots/GPDplots.png](./Plots/GPDplots.png) shows the fitted tail, return
levels, the ONI relationship, monthly rainfall patterns, the assumed
infiltration-cap comparison, and the mean-residual-life diagnostic used when
choosing the threshold.

### Implications of the six GPD figure panels

1. **Tail survival:** The empirical exceedance tail is compared with fitted
   neutral and El Niño GPD curves. At 100 mm/day, the fitted conditional
   survival above the threshold is about **5.9%** at ONI = 0 and **26.6%** at
   ONI = +1.5. These are conditional tail probabilities, not the chance of
   100 mm of rain on an arbitrary day.
2. **Return levels:** This compares the GPD return levels with a normal-model
   reference. At 100 years, the normal reference is about **79.9 mm/day**,
   versus **130.9 mm/day** for the neutral GPD and **200.0 mm/day** for the
   ONI = +1.5 GPD. It illustrates how a thin-tailed normal model can
   understate modeled extremes.
3. **Return level versus ONI:** The curves show how the fitted GPD scale
   changes across ONI values, with delta-method 95% intervals. This
   translates the estimated scale effect into design-level rainfall
   quantities while showing parameter uncertainty.
4. **Monthly volume and peaks:** Monthly totals and daily maxima are shown
   together to motivate separating the high-volume JJAS monsoon from isolated
   May/October daily peaks.
5. **Infiltration-cap illustration:** A 50 mm/day cap partitions modeled
   rainfall into infiltration and runoff by ENSO phase. It demonstrates how
   an assumed soil limit could translate heavier rain into more runoff; the
   cap is a placeholder, not a measured laterite infiltration rate.
6. **Mean residual life:** Mean excess rainfall is plotted against candidate
   thresholds. Approximate linearity supports a GPD tail approximation; the
   choice of 60 mm/day is a practical modeling decision, not a uniquely
   proven cutoff.

## Additional rainfall analyses

The extended analyses compare the peaks-over-threshold GPD with annual JJAS
block maxima fitted by a generalized extreme-value (GEV) model. At a 100-year
return period, the GEV estimates are 131.7 mm/day at ONI = 0 and 140.7 mm/day
at ONI = +1.5; the POT estimates are 130.9 and 200.0 mm/day, respectively.
The ONI location effect in the GEV fit is not statistically significant in
this sample (\(p=0.2841\)).

Other implemented checks include:

- Adding IOD to the GPD log-scale and comparing ONI-only, IOD-only, and
  combined models. The combined and IOD-only models have nearly identical
  AIC values (difference 0.06).
- Modeling the exceedance rate \(\zeta_u\) with logistic regression on ONI
  and IOD.
- Comparing clustered and declustered threshold exceedances using several
  runs-method gap lengths.
- Bootstrap, threshold, and infiltration-cap sensitivity analyses.

The extended output is
[Plots/Extended.png](./Plots/Extended.png); robustness results are in
[Plots/Robustness.png](./Plots/Robustness.png) and the corresponding tables
are in `CSVs/`.

### Why use both GPD and GEV?

They are complementary extreme-value approaches with different data
requirements:

- **POT/GPD** uses every JJAS day above the chosen threshold. Here that gives
  165 exceedances, allowing the tail scale to vary with ONI. Its costs are
  threshold selection and the need to consider dependence between nearby
  exceedances.
- **Block-maxima/GEV** uses one maximum per JJAS season, giving 46 annual
  observations. It avoids choosing an exceedance threshold, but discards
  information about other large storms and has less data for estimating
  covariate effects.

The neutral 100-year estimates are close (POT **130.9**, GEV **131.7**
mm/day), while the ONI = +1.5 estimates differ substantially (POT **200.0**,
GEV **140.7** mm/day). That divergence is important: it shows that the
high-ONI extrapolation depends on the modeling approach and covariate
assumptions. In this sample, the ONI effect is significant in the POT
scale model (\(p=0.0045\)) but not in the GEV location model (\(p=0.2841\)).
The GEV fit is therefore a cross-check, not confirmation of the POT effect;
neither result alone proves causation.

### Implications of the extended and robustness figures

The panels in [Plots/Extended.png](./Plots/Extended.png) answer follow-up
questions:

- **GEV versus POT return levels** compares two sampling strategies; their
  divergence at high ONI warns against treating one extrapolation as certain.
- **Annual maxima versus ONI** shows the fitted GEV location trend alongside
  the 46 annual maxima. Its weak evidence for an ONI effect is a useful
  contrast with the POT fit.
- **IOD model AIC** asks whether adding IOD improves the scale model. The
  combined ONI+IOD and IOD-only models have nearly tied AIC, so the extra
  covariate does not give a decisive model-selection result.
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
- Threshold sensitivity checks whether the ONI and shape estimates remain
  similar as the cutoff moves.
- Infiltration-cap sensitivity shows whether the runoff-loss comparison
  depends on the assumed daily cap.

## Monte Carlo water-balance model

The simulation samples historical JJAS seasons as templates. It retains each
template's daily rainfall pattern and ET0, then replaces the amounts on
historically heavy days (\(R>u\)) with GPD draws. It resamples bootstrap tail
parameters and simulates many seasons by ENSO phase.

For each day, the bucket model computes

\[
\begin{aligned}
I_t &= \min(R_t,\mathrm{cap}),\\
S_t^* &= S_{t-1}+I_t,\\
\mathrm{stress}_t &= \min\left(1,\frac{S_t^*}{\theta S_{\max}}\right),\\
\mathrm{AET}_t &= \min(S_t^*,K_c\,\mathrm{ET0}_t\,\mathrm{stress}_t),\\
Q_t &= \max(S_t^*-\mathrm{AET}_t-S_{\max},0).
\end{aligned}
\]

Here \(I_t\) is infiltration, \(S_t^*\) is storage after infiltration,
\(\mathrm{AET}_t\) is actual evapotranspiration, and \(Q_t\) is water draining
below the modeled root zone. The model calls \(Q_t\) **potential recharge**;
it is an upper bound, not a measured aquifer recharge rate. Runoff is
\(R_t-I_t\). Hydrology parameters such as the daily infiltration cap,
storage capacity, and vegetation coefficient are placeholders explored in
the sensitivity analysis.

This Monte Carlo model produces seasonal distributions and regime-level
summaries; it does **not** forecast rainfall on an exact future calendar date.
The number and timing of heavy days are inherited from historical seasons;
their amounts are modeled. See
[Plots/MonteCarlo.png](./Plots/MonteCarlo.png),
[Plots/Sensitivity.png](./Plots/Sensitivity.png), and `CSVs/` for outputs.

There is an important consequence of the base settings: the infiltration cap
is **50 mm/day**, below the GPD threshold of **60 mm/day**. Every simulated
heavy day therefore contributes the same 50 mm of infiltration regardless
of its resampled rainfall amount. Under this daily rule, changing the heavy
tail changes modeled runoff, but not the heavy-day infiltration or recharge.
The cap can affect recharge when it is varied above the threshold in the
sensitivity analysis. This is a property of the simplified bucket rule, not
evidence that real laterite soils behave this way.

The Monte Carlo figure compares seasonal runoff and potential recharge among
template regimes and shows the modeled tail's effect on runoff. The separate
`python Sensitivity.py` analysis compares selected hydrology ranges and
alternative tail assumptions. The simulation still uses balanced sampling and
antithetic draws; it no longer runs a separate variance-reduction benchmark on
every execution. These outputs connect the rainfall-tail analysis to a
simplified water balance; they do not establish measured groundwater recharge
or predict individual future seasons.

## Exploratory reservoir and groundwater balance

The standalone `python Groundwater.py` simulation is separate from the JJAS
Monte Carlo. It replays the historical daily rainfall and ET0 series over
1980–2025; it does not generate a stochastic future sequence. The root-zone
bucket uses the same base parameters as the JJAS model, except that it tests
three infiltration caps (**30, 50, and 100 mm/day**). It starts with
\(0.3S_{\max}\) on the first day and carries soil storage through the full
weather record. Its daily runoff and potential recharge are then routed
through an illustrative reservoir and aquifer accounting model. The cap is
varied because no fixed runoff threshold has been calibrated for Surathkal.

For runoff \(Q_t^{\mathrm{runoff}}\) in mm/day and a hypothetical catchment
area \(A_c\) in hectares, assumed captured reservoir inflow is

\[
I_t^{\mathrm{res}} =
0.01\,A_c\,f_c\,Q_t^{\mathrm{runoff}}\quad\text{ML/day},
\]

where \(f_c\) is the capture fraction. Reservoir storage is capped at
\(C=30\) ML. The scenario serves the assumed demand \(D=1\) ML/day from
available reservoir water first; the remainder is treated as groundwater
pumping:

\[
\begin{aligned}
O_t &= \max(S_{t-1}^{\mathrm{res}}+I_t^{\mathrm{res}}-C,0),\\
S_t^* &= \min(C,S_{t-1}^{\mathrm{res}}+I_t^{\mathrm{res}}),\\
W_t^{\mathrm{res}} &= \min(D,S_t^*),\\
S_t^{\mathrm{res}} &= S_t^*-W_t^{\mathrm{res}},\\
W_t^{\mathrm{gw}} &= D-W_t^{\mathrm{res}}.
\end{aligned}
\]

For assumed aquifer response area \(A_a\) in hectares and fraction \(f_r\) of
potential recharge that reaches the aquifer, effective recharge is
\[
R_t^{\mathrm{gw}} =
0.01\,A_a\,f_r\,Q_t^{\mathrm{potential}}\quad\text{ML/day}.
\]
The annual or January–May net groundwater volume is converted to a
head-equivalent balance using specific yield \(S_y\):
\[
\Delta h =
\frac{1000\left(\sum R_t^{\mathrm{gw}}-\sum W_t^{\mathrm{gw}}\right)}
{10{,}000\,A_a\,S_y}\quad\text{m}.
\]
Positive values indicate a rise-equivalent; negative values indicate a
drawdown-equivalent. These are balance equivalents, not modeled absolute
water levels. No initial water-table depth is assumed.

The sensitivity grid uses infiltration caps **30, 50, and 100 mm/day**,
catchment areas **5, 25, and 100 ha**, capture fractions **0.2, 0.5, and
0.8**, aquifer areas **10, 50, and 120 ha**, recharge fractions **0.1, 0.3,
and 0.5**, and specific yields **0.10, 0.25, and 0.35**. The value
\(S_y=0.25\) is the literature-based reference; the remaining bounds are
analyst-selected scenarios, not local measurements.
The reservoir starts empty at the beginning of 1980 and carries storage
between years. For accounting, the reservoir catchment and aquifer response
area are treated as separate footprints; their real overlap and runoff
routing are unknown. The model omits natural groundwater discharge, lateral
flow, aquifer boundaries, treatment losses, and any operational restrictions.
The **1 MLD** demand is the project assumption, not a confirmed campus-demand
record. A public report's **1 MLD** figure is the NITKere filtration plant's
capacity, which is not evidence that actual demand equals that capacity.
The six three-value ranges form 729 parameter combinations for each of the
46 weather years, giving 33,534 annual rows in the results CSV.
Most figures use the reference case: 50 mm/day cap, 25 ha catchment,
50% runoff capture, 50 ha aquifer area, 30% recharge fraction, and
\(S_y=0.25\). The head-equivalent comparison varies aquifer area and specific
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
They are not currently read by either simulation. See the [CGWB/NWDP dataset](https://nwdp.nwic.gov.in/dataset/gwl-manual-quarterly-central-ground-water-board-department),
[1991–2020 Karnataka file](https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/resource/3dacbc24-b45c-4ffe-8099-f69728ca711b/download/gwl_manual_quarterly_cgwb_ka_1991_2020.csv),
and [2021–2025 Karnataka file](https://nwdp.nwic.gov.in/dataset/956add67-cba9-41a5-9d5c-96d73db44aef/resource/7b76b032-99a5-4725-8a5b-125346e7aebf/download/gwl_manual_quarterly_cgwb_ka_2021_2025.csv).

The NITKere reservoir is recent, so replaying 1980–2025 weather through this
reservoir model is a **counterfactual scenario**, not observed reservoir
performance. Run `python Groundwater.py` for the reservoir-groundwater
scenario, or `python MonteCarlo.py` for the independent JJAS Monte Carlo.
Both use shared weather inputs but do not depend on each other's outputs.

The groundwater outputs are
[CSVs/Groundwater_scenarios.csv](./CSVs/Groundwater_scenarios.csv) and the
combined [Plots/GroundwaterDashboard.png](./Plots/GroundwaterDashboard.png).
The six panels show January–May head-equivalent sensitivity to aquifer area
and specific yield; annual reservoir/groundwater supply split; annual
effective recharge and groundwater pumping; annual head-equivalent balance;
runoff-cap sensitivity; and reservoir inflow, overflow, and maximum storage
for an upper-capture case. The first panel shows how uncertain aquifer area
and specific yield affect the volume-to-head conversion. The supply and
balance panels show modeled source substitution and net balance, not actual
NITK pumping or measured groundwater levels.

The annual head-equivalent results for the three runoff caps are close in the
reference catchment scenario, but the components are not unchanged. Across
weather years, median effective recharge rises from about **218 ML/year**
at a 30 mm/day cap to **252 ML/year** at 50 and **273 ML/year** at 100.
Median groundwater pumping also rises, from about **318** to **351** and
**365 ML/year**, because less runoff is available to refill the reservoir.
Those opposing changes partly offset in the net balance: median annual
head-equivalents are approximately **−0.75**, **−0.71**, and **−0.69 m/year**.
The cap panel therefore shows recharge and pumping alongside the net
head-equivalent median and interquartile range. The similarity is a result of
this scenario's accounting and assumptions, not evidence that the actual
runoff cap has little effect.

These are diagnostics of the assumptions and accounting rules, not
observations or forecasts; they do not validate H1 or establish a
site-specific depletion rate.

## Limitations and remaining work

The results depend on the chosen threshold, the historical sample, and
placeholder bucket-model parameters. Daily rainfall cannot resolve
within-day storm intensity or infiltration. The extended scripts compare
clustered and declustered fits, but an expectation-maximization model for
storm occurrence is not implemented. Independent validation against gauge
data and calibrated local soil parameters would be needed before using the
results for operational water planning.

## Groundwater context and next steps

While reading about local laterite hydrology, I came across a Karnataka
groundwater assessment reporting infiltration rates of **6–30 mm/hour** for
lateritic soils in Dakshina Kannada. This is a regional, hourly reference,
not a Surathkal measurement, and it cannot be substituted directly for the
model's daily cap. The current model uses daily rainfall, so it cannot
distinguish 50 mm falling in one hour from the same amount spread over ten
hours, even though the runoff may differ. Local rainfall-runoff observations
would be needed to calibrate a site-specific value.

The model's 50 mm/day rule makes runoff begin above 50 mm/day by definition.
The modeled runoff/recharge crossover near 100 mm/day also follows from the
current rule and assumptions; neither number is an independently observed
field threshold.

The daily bucket does carry root-zone storage between days, so it represents
some antecedent wetness. However, the infiltration cap stays fixed and the
analysis does not explicitly calculate the preceding five-day rainfall total
or compare runoff after dry and wet spells. A useful next test is to compare
hourly intensity and storm duration for a small number of heavy events, then
compare storms with similar intensity after different five-day rainfall
totals.

The bucket's drainage below the root zone is **potential recharge**, not
water confirmed to have reached an aquifer. The exploratory balance applies
an assumed fraction of it but does not model lateral drainage or natural
groundwater discharge. The public Surathkal CGWB record is described above;
it is not currently ingested. NITK campus-gauge rainfall and the Surathkal
observation-well study by Raghavendra and Deka (2015) are potential local
references. Stronger depletion estimates would require well levels
overlapping with the daily weather period, actual pumping records, and
estimates of natural discharge.

While looking into local groundwater modelling, I also came across the
following literature-based values listed as preliminary aquifer-model inputs:

| Parameter | Value found | Cited source |
| :--- | :--- | :--- |
| Approximate aquifer depth | 15–25 m below ground level | CGWB |
| Specific yield | 0.25 | Mahesha (2012) |
| Effective porosity | 0.30 | Mahesha (2012) |
| Hydraulic conductivity, upper layer | 20 m/day | Priyanka & Mohan Kumar (2019) |
| Hydraulic conductivity, basal layer | 7 m/day | Priyanka & Mohan Kumar (2019) |

These are not direct field measurements representative of the whole
Surathkal aquifer. I use the specific-yield estimate of **0.25** only as the
reference point in the exploratory scenario, with a sensitivity range; it
is not a site-calibrated value. The approximate depth, effective porosity,
and hydraulic conductivity values remain unused. I have kept the main
analysis to stochastic rainfall and a simple root-zone bucket rather than
adding aquifer processes that I cannot yet justify or calibrate. The
exploratory balance makes its extra assumptions explicit, but it does not
turn them into field evidence.


