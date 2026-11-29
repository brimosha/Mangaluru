# Mangaluru
Sits at the confluence of the Sahyadri, the Arabian Sea, and the delta plains of the Netravati and surrounding rivers. It naturally receives plenty of rain from the SW monsoon, but still faces a water crisis, sometimes extreme in non-monsoon months. This is primarily because of its laterite soil, and the same is expected to increase severalfold because of the El Niño this year.

1.I attempt to use past data from the Open-Meteo Historical Weather Archive (ERA5 reanalysis) for Mangaluru and surrounding areas to model extreme rainfall behavior and predict rain risk. 

2.I also take NOAA data to incorporate the El Niño and the sharp rise in it to model a non-stationary extreme rainfall system and compare it with the historical rainfall modeling, while analyzing why these systems are very inefficient or inaccurate for the coastal Karnataka region, especially because of the laterite soil.

3.Then I also run a Monte Carlo simulation with variance reduction to assess water depletion risk for the Surathkal region broadly and also for my own college, NITK Surathkal, under the modeled rainfall system.

Analysis of Raw data gives rise to a couple of hypothesis:

**H1 — ENSO-Driven Tail Amplification & Compound Depletion Risk**
>Hypothesis:*Warm ENSO phases (El Nino) shift coastal rainfall from frequent moderate showers toward fewer, heavy-tailed cloudbursts that scale non-stationarily with lagged ONI. Because finite soil infiltration caps convert intense downpours into lost surface runoff, stationary models systematically underprice extreme storm return levels and understate pre-summer "Day Zero" reservoir depletion risk in Surathkal.

>Exploratory Evidence : Across `JJAS` (1980–2025, `+2`-month ONI lag), rainy-day frequency (`> 2.5 mm`) drops from **87.9%** in La Niña to **83.2%** in El Niño, while conditional 99th-percentile intensity rises from **67.64 mm** to **84.30 mm** (`Plots 1 & 2`). The semi-log survival curve confirms heavy upper-tail decay past **60–80 mm/day**, with El Niño exceeding **80 mm/day** on **1.35%** of wet days (>5× La Niña's **0.26%**), and concentrating **14.99%** of annual rainfall into the top 5 storm days versus **13.89%** in Neutral years (`Plot 4`).

**H2 — Seasonal Regime Separation** 
>Hypothesis: Coastal Karnataka mixes two physically distinct precipitation processes—sustained orographic monsoon rainfall (`JJAS`) and isolated cyclonic transition spikes (`May` and `October`)—that violate identical-distribution assumptions if pooled into a single tail model.

>Exploratory Proof: `JJAS` dominates cumulative volume (peaking at **668.4 mm/mo** in July) with daily maxima bounded at **127.6 mm**, whereas May (**258.4 mm/day**) and October (**231.4 mm/day**) produce single-day spikes more than double any `JJAS` peak despite low monthly averages (`Plot 3`).


| ENSO Regime | JJAS Wet Days (>2.5 mm) | Rainy-Day Freq (%) | Mean Wet Rain (mm) | 95th Pct Wet (mm) | 99th Pct Wet (mm) | P(R > 80 mm \| Wet) | Top-5 Days Share (%) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **La Niña** | 779 | 87.9% | 18.43 | 52.73 | 67.64 | 0.26% | 14.56% |
| **Neutral** | 3,086 | 84.4% | 19.26 | 54.90 | 81.61 | 1.07% | 13.89% |
| **El Niño** | 889 | 83.2% | 19.87 | 57.56 | 84.30 | 1.35% | 14.99% |


