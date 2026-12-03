# Mangaluru
Sits at the confluence of the Sahyadri, the Arabian Sea, and the delta plains of the Netravati and surrounding rivers. It naturally receives plenty of rain from the SW monsoon, but still faces a water crisis, sometimes extreme in non-monsoon months. This is primarily because of its laterite soil, and the same is expected to increase severalfold because of the El Niño this year.

1.I attempt to use past data from the Open-Meteo Historical Weather Archive (ERA5 reanalysis) for Mangaluru and surrounding areas to model extreme rainfall behavior and predict rain risk. 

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


Now, For the actual modelling part:

## Modeling Methodology

1. **Causal End-of-Window ONI Interpolation:** Anchors 3-month ONI windows to their end date (`+ MonthEnd(2)`) and linearly interpolates daily values, eliminating overnight month-boundary step jumps and future look-ahead leakage.
2. **Quasi-Newton BFGS & Numerical Hessian:** Fits the GPD via Maximum Likelihood using BFGS (`12` iterations) with a `1e12` support barrier, then inverts a finite-difference Hessian ($\Sigma = H^{-1}$) for parameter SEs and Delta-method 95% CIs.
3. **Seasonal Regime Separation (`JJAS`, $n_y = 122$):** Isolates June–September orographic monsoon rainfall from May/October cyclonic outliers so the Peaks-Over-Threshold tail is not distorted by mixed weather regimes.
4. **Threshold Selection ($u = 60\text{ mm/day}$):** Selected where the Mean Residual Life plot enters a linear regime, balancing asymptotic GPD validity against variance (`165` exceedances, $\zeta_u = 2.94\%$).
5. **Log-Linear Scale Parameterization ($\sigma(E) = e^{\beta_0 + \beta_1 E}$):** Guarantees strictly positive scale across all ONI values while holding shape $\xi$ constant to avoid small-sample tail instability.
6. **Likelihood Ratio Test ($\chi^2_1$) & Upper-Tail Functions:** Tests ENSO significance via deviance $D = 2(\text{NLL}_0 - \text{NLL}_1) = 8.0827$ ($p = 0.0045$) and evaluates extreme probabilities with `.sf()` / `.isf()` to avoid floating-point tail precision loss.


## Outcomes:

## Key Statistical Findings (JJAS Monsoon, 1980–2025)

| Metric / Outcome | Value | Key Takeaway |
| :--- | :--- | :--- |
| **Likelihood Ratio Test ($\chi^2_1$)** | **`8.0827` ($p = 0.0045$)** | Statistically rejects a stationary tail; ENSO significantly amplifies extreme JJAS rainfall. |
| **ENSO Scale Sensitivity ($\hat{\beta}_1$)** | **`0.4533 ± 0.1577`** | Tail scale $\sigma$ doubles from `16.47 mm` (`ONI = 0`) to `32.51 mm` (`ONI = +1.5`). |
| **GPD Shape Parameter ($\hat{\xi}$)** | **`-0.1122 ± 0.0900`** | Light/bounded upper tail for orographic JJAS rain once May/Oct cyclones are separated. |
| **10-Year Return Level** | **`155.8 mm` vs. `108.6 mm`** | `+43.6%` surge in El Niño (`ONI = +1.5`) over Neutral (`69.5 mm` under Naive Normal). |
| **50-Year Return Level** | **`187.9 mm` vs. `124.8 mm`** | `+50.6%` surge in El Niño over Neutral (`76.9 mm` under Naive Normal). |
| **100-Year Return Level** | **`200.0 mm` vs. `130.9 mm`** | `+52.7%` surge in El Niño over Neutral (`79.9 mm` under Naive Normal). |
| **Laterite Flash Runoff Loss** | **`6.7%` vs. `3.3%`** | Seasonal runoff lost above a `50 mm/day` infiltration cap doubles from La Niña to El Niño. |

---

## Graph Interpretations (`GPDplots.png`)

1. **Graph 1 — Tail Survival $P(R > x \mid R > u)$:** Compares the empirical exceedance distribution above $u = 60\text{ mm/day}$ against fitted GPD survival curves. Under El Niño (`ONI = +1.5`), upper-tail decay flattens markedly—raising the conditional probability of exceeding `100 mm/day` from `5.9%` (Neutral) to `26.6%` (`4.5×` higher).
2. **Graph 2 — Return Level Comparison:** Demonstrates why standard Gaussian modeling fails for coastal hydrological design. A Naive Normal curve plateaus near `79.9 mm/day` at the 100-year horizon, severely underestimating extreme storm risk compared to `130.9 mm/day` (Neutral GPD) and `200.0 mm/day` (El Niño GPD).
3. **Graph 3 — `[H1]` Continuous Return Levels vs. ONI ($\pm 95\%$ CI):** Confirms monotonic escalation of 10-, 50-, and 100-year extreme rainfall across $\text{ONI} \in [-1.5, +2.0]$. The widening delta-method confidence band at high ONI values reflects greater parameter uncertainty due to fewer historical super-El Niño days.
4. **Graph 4 — `[H2]` Orographic Volume vs. Cyclonic Spikes:** Validates separating seasons before EVT modeling. Core JJAS months drive cumulative monsoon volume (peaking at `668.4 mm/mo` in July) with moderate daily maxima (`≤ 127.6 mm`), whereas transition months (May and October) produce isolated cyclonic outliers (`258.4 mm` and `231.4 mm`) that artificially inflate the shape parameter $\xi$ if pooled together.
5. **Graph 5 — `[H1 + Laterite]` Recharge vs. Flash Runoff Loss:** Connects extreme rainfall concentration to Surathkal's shallow laterite hydrogeology. Capping daily percolation at `50 mm/day` shows that although total JJAS rainfall stays comparable across ENSO phases (`~1,970–2,020 mm`), El Niño concentrates rain into intense cloudbursts—doubling flash runoff losses to the Arabian Sea (`3.3%` in La Niña $\rightarrow$ `6.7%` in El Niño) and reducing net groundwater recharge.
6. **Graph 6 — `[EVT]` Mean Residual Life Plot:** Justifies selecting $u = 60\text{ mm/day}$ as the Peaks-Over-Threshold cutoff. Above `60 mm/day`, the mean excess $\mathbb{E}[R - u \mid R > u]$ behaves linearly within its 95% confidence band before sample sparsity widens variance past `80 mm/day`.

