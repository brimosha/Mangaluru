import os
from itertools import product

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from RainfallSource import RAINFALL_CSV, classify_oni

CAPACITY_ML = 30.0
DEMANDS_ML_DAY = (0.3, 1.0, 1.5)
CAPS = (30.0, 50.0, 100.0)
CATCHMENTS_HA = (5.0, 25.0, 100.0)
CAPTURE = (0.2, 0.5, 0.8)
AQUIFERS_HA = (10.0, 50.0, 120.0)
RECHARGE_FRACTION = (0.1, 0.3, 0.5)
SPECIFIC_YIELD = (0.1, 0.25, 0.35)
S_MAX, K_C, THETA, INITIAL_SOIL_FRACTION = 100.0, 0.8, 0.5, 0.3
DRY_CAPACITY_MULTIPLIER = 1.5
HEAVY_RAIN_THRESHOLD_MM_DAY = 60.0
REFERENCE_CASE = {
    "infiltration_cap_mm_day": 50.0,
    "catchment_area_ha": 25.0,
    "runoff_capture_fraction": 0.5,
    "aquifer_area_ha": 50.0,
    "recharge_fraction": 0.3,
    "specific_yield": 0.25,
    "demand_ML_day": 1.0,
}


def daily_bucket(rain, et0, cap):
    soil = INITIAL_SOIL_FRACTION * S_MAX
    runoff = np.zeros(len(rain))
    recharge = np.zeros(len(rain))
    antecedent_saturation = np.zeros(len(rain))
    infiltration = np.zeros(len(rain))
    for day in range(len(rain)):
        antecedent_saturation[day] = np.clip(soil / S_MAX, 0.0, 1.0)
        capacity = cap * (
            1.0 + (DRY_CAPACITY_MULTIPLIER - 1.0)
            * (1.0 - antecedent_saturation[day])
        )
        infiltration[day] = min(rain[day], capacity)
        runoff[day] = rain[day] - infiltration[day]
        soil += infiltration[day]
        stress = min(1.0, soil / (THETA * S_MAX))
        soil -= min(soil, K_C * et0[day] * stress)
        recharge[day] = max(soil - S_MAX, 0.0)
        soil -= recharge[day]
    return runoff, recharge, antecedent_saturation, infiltration


def select_scenarios(results, **conditions):
    mask = pd.Series(True, index=results.index)
    for column, value in conditions.items():
        mask &= results[column].eq(value)
    return results.loc[mask]


def infiltration_state_summary(rain, buckets):
    rows = []
    for cap, (runoff, _, saturation, infiltration) in buckets.items():
        for rain_class, rain_mask in (
            ("below 60 mm/day", rain < HEAVY_RAIN_THRESHOLD_MM_DAY),
            ("at least 60 mm/day", rain >= HEAVY_RAIN_THRESHOLD_MM_DAY),
        ):
            for soil_state, soil_mask in (
                ("dry (<50% storage)", saturation < 0.5),
                ("wet (>=50% storage)", saturation >= 0.5),
            ):
                mask = rain_mask & soil_mask
                if not mask.any():
                    continue
                rows.append({
                    "wet_state_capacity_mm_day": cap,
                    "rain_class": rain_class,
                    "antecedent_soil_state": soil_state,
                    "days": int(mask.sum()),
                    "mean_antecedent_saturation": saturation[mask].mean(),
                    "mean_infiltration_mm_day": infiltration[mask].mean(),
                    "mean_runoff_mm_day": runoff[mask].mean(),
                })
    return pd.DataFrame(rows)


def spin_up_reservoir(runoff, start, end, catchment, capture, demand):
    storage = 0.0
    for _ in range(50):
        previous_storage = storage
        for day in range(start, end):
            inflow = runoff[day] * catchment * 0.01 * capture
            storage = min(CAPACITY_ML, storage + inflow)
            storage -= min(demand, storage)
        if abs(storage - previous_storage) < 1e-8:
            return storage
    raise RuntimeError("Reservoir storage did not converge during spin-up.")


def write_sensitivity_ranks(results):
    parameters = [
        "infiltration_cap_mm_day",
        "catchment_area_ha",
        "runoff_capture_fraction",
        "aquifer_area_ha",
        "recharge_fraction",
        "specific_yield",
        "demand_ML_day",
    ]
    metrics = [
        "annual_head_equivalent_m",
        "groundwater_pumping_ML",
        "reservoir_supply_ML",
        "effective_recharge_ML",
    ]
    scenario_means = results.groupby(parameters, as_index=False)[metrics].mean()
    rows = []
    for metric in metrics:
        total_variance = scenario_means[metric].var(ddof=0)
        if total_variance <= 0:
            raise ValueError(f"No scenario variance for sensitivity metric {metric}.")
        for parameter in parameters:
            explained_variance = (
                scenario_means.groupby(parameter)[metric].mean().var(ddof=0)
            )
            rows.append({
                "metric": metric,
                "assumption": parameter,
                "main_effect_variance_share": explained_variance / total_variance,
            })
    ranks = pd.DataFrame(rows)
    ranks["rank"] = ranks.groupby("metric")[
        "main_effect_variance_share"
    ].rank(ascending=False, method="min").astype(int)
    ranks = ranks.sort_values(["metric", "rank", "assumption"])
    ranks.to_csv("CSVs/Groundwater_sensitivity.csv", index=False)
    return ranks


def write_enso_summary(reference):
    summary = reference.groupby("enso_phase").agg(
        years=("year", "nunique"),
        median_potential_recharge_mm=("jjas_potential_recharge_mm", "median"),
        median_groundwater_pumping_ML=("groundwater_pumping_ML", "median"),
        median_reservoir_supply_ML=("reservoir_supply_ML", "median"),
        median_effective_recharge_ML=("effective_recharge_ML", "median"),
        median_head_equivalent_m=("annual_head_equivalent_m", "median"),
    ).reindex(["La Niña", "Neutral", "El Niño"])
    summary.to_csv("CSVs/Groundwater_enso_summary.csv")
    return summary


def compare_cgwb(results):
    paths = [
        "Data/CGWB_Surathkal_Quarterly_Groundwater_1991_2020.csv",
        "Data/CGWB_Surathkal_Quarterly_Groundwater_2021_2025.csv",
    ]
    existing_paths = [path for path in paths if os.path.exists(path)]
    if not existing_paths:
        print("CGWB comparison skipped: run Fetch.py to download station records.")
        return

    level_column = "Groundwater Level Quarterly Manual (meter)"
    records = pd.concat(
        [pd.read_csv(path) for path in existing_paths],
        ignore_index=True,
    )
    required = {"Data Acquisition Time", level_column}
    missing = required - set(records.columns)
    if missing:
        raise ValueError(f"CGWB file is missing required columns: {sorted(missing)}")
    records["date"] = pd.to_datetime(
        records["Data Acquisition Time"],
        format="%d-%m-%Y %H:%M",
        errors="coerce",
    )
    records["level_m"] = pd.to_numeric(records[level_column], errors="coerce")
    if records[["date", "level_m"]].isna().any().any():
        raise ValueError("CGWB records contain invalid dates or groundwater levels.")
    records = records.sort_values("date").reset_index(drop=True)
    if len(records) < 2:
        raise ValueError("At least two valid CGWB observations are required.")

    elapsed_years = (
        (records["date"] - records["date"].min()).dt.total_seconds()
        / (365.2425 * 24 * 60 * 60)
    )
    trend_m_per_year = np.polyfit(elapsed_years, records["level_m"], 1)[0]

    paired = []
    for year, group in records.groupby(records["date"].dt.year):
        pre = group[group["date"].dt.month <= 5]
        post = group[group["date"].dt.month >= 10]
        if pre.empty or post.empty:
            continue
        pre = pre.sort_values("date").iloc[-1]
        post = post.sort_values("date").iloc[0]
        paired.append({
            "year": year,
            "pre_monsoon_date": pre["date"],
            "pre_monsoon_level_m": pre["level_m"],
            "post_monsoon_date": post["date"],
            "post_monsoon_level_m": post["level_m"],
            "observed_pre_to_post_rise_m": pre["level_m"] - post["level_m"],
        })

    reference = select_scenarios(results, **REFERENCE_CASE)[
        ["year", "jjas_potential_recharge_mm"]
    ]
    comparison = pd.DataFrame(paired).merge(reference, on="year", how="inner")
    if len(comparison) < 2:
        raise ValueError(
            "At least two same-year CGWB seasonal pairs are required for comparison."
        )
    if (comparison["observed_pre_to_post_rise_m"].nunique() < 2 or
            comparison["jjas_potential_recharge_mm"].nunique() < 2):
        raise ValueError(
            "CGWB seasonal rise and simulated recharge must both vary "
            "to calculate their correlation."
        )
    correlation = comparison["observed_pre_to_post_rise_m"].corr(
        comparison["jjas_potential_recharge_mm"]
    )
    comparison.to_csv("CSVs/Groundwater_CGWB_comparison.csv", index=False)
    print(
        f"CGWB reported-level linear trend: {trend_m_per_year:+.3f} m/year "
        f"across {len(records)} readings."
    )
    print(
        f"Pre-/post-monsoon pairs: {len(comparison)}; Pearson correlation "
        f"with reference JJAS potential recharge: {correlation:.3f}."
    )


rain = pd.read_csv(RAINFALL_CSV, parse_dates=["date"])[["date", "precip_mm"]]
et0 = pd.read_csv("Data/MlrET0.csv", parse_dates=["date"])[["date", "et0_mm"]]
weather = rain.merge(et0, on="date", how="inner", validate="one_to_one")
if (len(weather) != len(rain) or
        weather[["precip_mm", "et0_mm"]].isna().any().any()):
    raise ValueError("Rainfall and ET0 must have matching, non-missing dates.")
weather = weather.sort_values("date").reset_index(drop=True)

oni = pd.read_csv("Data/NoaaOniData.csv")
oni_dates = (
    pd.to_datetime(dict(year=oni["year"], month=oni["center_month"], day=1))
    + pd.offsets.MonthEnd(2)
)
weather["oni"] = np.interp(
    weather["date"].astype("datetime64[ns]").astype("int64"),
    oni_dates.astype("datetime64[ns]").astype("int64"),
    oni["oni"],
)

months = weather["date"].dt.month.to_numpy()
rain = weather["precip_mm"].to_numpy(dtype=float)
et0 = weather["et0_mm"].to_numpy(dtype=float)
oni = weather["oni"].to_numpy(dtype=float)
buckets = {cap: daily_bucket(rain, et0, cap) for cap in CAPS}
year_blocks = [
    (int(year), int(group.index[0]), int(group.index[-1]) + 1)
    for year, group in weather.groupby(weather["date"].dt.year)
]
seasonal_oni = {}
for year, start, end in year_blocks:
    jjas_oni = oni[start:end][np.isin(months[start:end], (6, 7, 8, 9))]
    mean_oni = float(jjas_oni.mean())
    seasonal_oni[year] = classify_oni([mean_oni])[0]
rows = []

for (cap, catchment, capture, aquifer, recharge_fraction, specific_yield,
     demand) in product(
        CAPS, CATCHMENTS_HA, CAPTURE, AQUIFERS_HA, RECHARGE_FRACTION,
        SPECIFIC_YIELD, DEMANDS_ML_DAY):
    runoff, potential_recharge, _, _ = buckets[cap]
    first_year_start, first_year_end = year_blocks[0][1:]
    storage = spin_up_reservoir(
        runoff, first_year_start, first_year_end, catchment, capture, demand
    )
    for year, start, end in year_blocks:
        initial_storage = storage
        inflow = overflow = reservoir_supply = groundwater_pumping = 0.0
        effective_recharge = jan_may_recharge = jan_may_pumping = 0.0
        max_storage = 0.0
        potential_recharge_mm = 0.0
        jjas_potential_recharge_mm = 0.0
        fully_supplied_days = groundwater_supply_days = 0

        for day in range(start, end):
            reservoir_inflow = runoff[day] * catchment * 0.01 * capture
            available = storage + reservoir_inflow
            daily_overflow = max(available - CAPACITY_ML, 0.0)
            storage = min(available, CAPACITY_ML)
            max_storage = max(max_storage, storage)
            reservoir_draw = min(demand, storage)
            storage -= reservoir_draw
            groundwater_draw = demand - reservoir_draw
            recharge_ml = potential_recharge[day] * aquifer * 0.01 * recharge_fraction

            inflow += reservoir_inflow
            overflow += daily_overflow
            reservoir_supply += reservoir_draw
            groundwater_pumping += groundwater_draw
            effective_recharge += recharge_ml
            potential_recharge_mm += potential_recharge[day]
            if months[day] in (6, 7, 8, 9):
                jjas_potential_recharge_mm += potential_recharge[day]
            if groundwater_draw > 0:
                groundwater_supply_days += 1
            else:
                fully_supplied_days += 1
            if months[day] <= 5:
                jan_may_pumping += groundwater_draw
                jan_may_recharge += recharge_ml

        balance_error = initial_storage + inflow - overflow - reservoir_supply - storage
        if abs(balance_error) > 1e-8:
            raise RuntimeError(f"Reservoir balance did not close in {year}: {balance_error:.3g} ML")

        area_m2 = aquifer * 10000.0
        net_volume = effective_recharge - groundwater_pumping
        jan_may_net = jan_may_recharge - jan_may_pumping
        rows.append({
            "year": year,
            "infiltration_cap_mm_day": cap,
            "dry_capacity_multiplier": DRY_CAPACITY_MULTIPLIER,
            "catchment_area_ha": catchment,
            "runoff_capture_fraction": capture,
            "aquifer_area_ha": aquifer,
            "recharge_fraction": recharge_fraction,
            "specific_yield": specific_yield,
            "demand_ML_day": demand,
            "enso_phase": seasonal_oni[year],
            "potential_recharge_mm": potential_recharge_mm,
            "jjas_potential_recharge_mm": jjas_potential_recharge_mm,
            "reservoir_inflow_ML": inflow,
            "reservoir_overflow_ML": overflow,
            "reservoir_supply_ML": reservoir_supply,
            "groundwater_pumping_ML": groundwater_pumping,
            "effective_recharge_ML": effective_recharge,
            "net_aquifer_volume_ML": net_volume,
            "annual_head_equivalent_m": 1000.0 * net_volume / (specific_yield * area_m2),
            "jan_may_groundwater_pumping_ML": jan_may_pumping,
            "jan_may_effective_recharge_ML": jan_may_recharge,
            "jan_may_head_equivalent_m": 1000.0 * jan_may_net / (specific_yield * area_m2),
            "reservoir_days_fully_supplied": fully_supplied_days,
            "days_requiring_groundwater": groundwater_supply_days,
            "initial_reservoir_storage_ML": initial_storage,
            "reservoir_max_daily_storage_ML": max_storage,
            "reservoir_end_storage_ML": storage,
        })
results = pd.DataFrame(rows)

os.makedirs("CSVs", exist_ok=True)
os.makedirs("Plots", exist_ok=True)
results.to_csv("CSVs/Groundwater_scenarios.csv", index=False)
infiltration_summary = infiltration_state_summary(rain, buckets)
infiltration_summary.to_csv("CSVs/Groundwater_infiltration_state.csv", index=False)
reference = select_scenarios(results, **REFERENCE_CASE).sort_values("year")
enso_summary = write_enso_summary(reference)
sensitivity_ranks = write_sensitivity_ranks(results)
compare_cgwb(results)
years = reference["year"].to_numpy()
ticks = years[::10]
fig, axes = plt.subplots(3, 2, figsize=(16, 13))

ax = axes[0, 0]
head_values, labels = [], []
for area, specific_yield in product(AQUIFERS_HA, SPECIFIC_YIELD):
    sample = select_scenarios(
        results, **{
            **REFERENCE_CASE,
            "aquifer_area_ha": area,
            "specific_yield": specific_yield,
        }
    )
    head_values.append(sample["jan_may_head_equivalent_m"].to_numpy())
    labels.append(f"{area:g} ha\nSy={specific_yield:g}")
ax.boxplot(head_values, showfliers=False)
ax.set_xticks(range(1, len(labels) + 1))
ax.set_xticklabels(labels, fontsize=7)
ax.axhline(0.0, color="black", linewidth=0.8)
ax.set(title="Jan-May head-equivalent sensitivity", ylabel="m (rise-equivalent is positive)")

ax = axes[0, 1]
ax.bar(years, reference["reservoir_supply_ML"], label="Reservoir")
ax.bar(years, reference["groundwater_pumping_ML"],
       bottom=reference["reservoir_supply_ML"], label="Groundwater")
demand = reference["reservoir_supply_ML"] + reference["groundwater_pumping_ML"]
ax.plot(years, demand, "k--", linewidth=0.8, label="Assumed demand")
ax.set_xticks(ticks)
ax.set(title="Annual supply split (reference case)", ylabel="ML/year")
ax.legend(fontsize=8)

ax = axes[1, 0]
ax.plot(years, reference["effective_recharge_ML"], label="Assumed effective recharge")
ax.plot(years, reference["groundwater_pumping_ML"], label="Groundwater pumping")
ax.set_xticks(ticks)
ax.set(title="Annual aquifer balance components", ylabel="ML/year")
ax.legend(fontsize=8)

ax = axes[1, 1]
ax.bar(years, reference["annual_head_equivalent_m"], color="#6baed6")
ax.axhline(0.0, color="black", linewidth=0.8)
ax.set_xticks(ticks)
ax.set(title="Annual head-equivalent balance (reference case)",
       ylabel="m/year (not measured water levels)")

cap_data = select_scenarios(
    results,
    **{
        key: value for key, value in REFERENCE_CASE.items()
        if key != "infiltration_cap_mm_day"
    },
)
cap_summary = cap_data.groupby("infiltration_cap_mm_day").agg(
    recharge=("effective_recharge_ML", "median"),
    pumping=("groundwater_pumping_ML", "median"),
    head=("annual_head_equivalent_m", "median"),
)
head_quantiles = cap_data.groupby("infiltration_cap_mm_day")[
    "annual_head_equivalent_m"
].quantile([0.25, 0.75]).unstack()
cap_summary["head_low"] = head_quantiles[0.25]
cap_summary["head_high"] = head_quantiles[0.75]
ax = axes[2, 0]
positions = np.arange(len(CAPS))
width = 0.32
ax.bar(positions - width / 2, cap_summary["recharge"], width, label="Recharge")
ax.bar(positions + width / 2, cap_summary["pumping"], width, label="Pumping")
head_ax = ax.twinx()
head_errors = np.vstack([
    cap_summary["head"] - cap_summary["head_low"],
    cap_summary["head_high"] - cap_summary["head"],
])
head_ax.errorbar(positions, cap_summary["head"], yerr=head_errors,
                 color="black", marker="o", capsize=3, label="Head-equivalent median/IQR")
for position, head in zip(positions, cap_summary["head"]):
    head_ax.annotate(f"{head:.2f}", (position, head), xytext=(0, 7),
                     textcoords="offset points", ha="center", fontsize=8)
ax.set_xticks(positions)
ax.set_xticklabels([f"{cap:g}" for cap in CAPS])
ax.set(title="Wet-state infiltration capacity: recharge and pumping",
       xlabel="Wet-state infiltration capacity (mm/day)", ylabel="Median volume (ML/year)")
head_ax.set_ylabel("Median head-equivalent (m/year)")
left_lines, left_labels = ax.get_legend_handles_labels()
right_lines, right_labels = head_ax.get_legend_handles_labels()
ax.legend(left_lines + right_lines, left_labels + right_labels, fontsize=7)

upper = select_scenarios(
    results,
    **{
        **REFERENCE_CASE,
        "catchment_area_ha": 100.0,
        "runoff_capture_fraction": 0.8,
    },
).sort_values("year")
ax = axes[2, 1]
width = 0.38
ax.bar(years - width / 2, upper["reservoir_inflow_ML"], width, label="Inflow")
ax.bar(years + width / 2, upper["reservoir_overflow_ML"], width, label="Overflow")
storage_ax = ax.twinx()
storage_ax.plot(years, upper["reservoir_max_daily_storage_ML"],
                color="#d62728", marker=".", markersize=3, label="Max daily storage")
storage_ax.set_ylim(0, CAPACITY_ML * 1.05)
storage_ax.set_ylabel("Storage (ML)")
ax.set_xticks(ticks)
ax.set(title="Reservoir behavior (100 ha, 80% capture)", ylabel="ML/year")
left_lines, left_labels = ax.get_legend_handles_labels()
right_lines, right_labels = storage_ax.get_legend_handles_labels()
ax.legend(left_lines + right_lines, left_labels + right_labels, fontsize=7)

fig.suptitle(
    f"Exploratory reservoir-groundwater scenario, {years[0]}-{years[-1]}"
)
fig.text(0.5, 0.01, "Historical-weather replay; assumption-based diagnostics, not observed water levels.",
         ha="center", fontsize=9)
fig.tight_layout(rect=(0, 0.035, 1, 0.96))
fig.savefig("Plots/GroundwaterDashboard.png", dpi=150, bbox_inches="tight")
plt.close(fig)

fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
for ax, rain_class in zip(
        axes, ("below 60 mm/day", "at least 60 mm/day")):
    sample = infiltration_summary[infiltration_summary["rain_class"] == rain_class]
    for soil_state, group in sample.groupby("antecedent_soil_state"):
        group = group.sort_values("wet_state_capacity_mm_day")
        ax.plot(
            group["wet_state_capacity_mm_day"],
            group["mean_runoff_mm_day"],
            marker="o",
            label=soil_state,
        )
        for _, row in group.iterrows():
            offset = 7 if soil_state.startswith("dry") else -13
            ax.annotate(
                f"n={int(row['days'])}",
                (row["wet_state_capacity_mm_day"], row["mean_runoff_mm_day"]),
                xytext=(0, offset),
                textcoords="offset points",
                ha="center",
                fontsize=7,
            )
    ax.set(
        title=rain_class,
        xlabel="Wet-state infiltration capacity (mm/day)",
        ylabel="Mean runoff (mm/day)",
    )
    ax.legend(fontsize=8)
fig.suptitle("Runoff by antecedent soil state")
fig.tight_layout()
fig.savefig("Plots/GroundwaterAntecedentState.png", dpi=150, bbox_inches="tight")
plt.close(fig)

demand_reference = select_scenarios(
    results,
    **{
        key: value for key, value in REFERENCE_CASE.items()
        if key != "demand_ML_day"
    },
)
demand_summary = demand_reference.groupby("demand_ML_day").agg(
    median_groundwater_pumping_ML=("groundwater_pumping_ML", "median"),
    pumping_low_ML=("groundwater_pumping_ML", lambda values: values.quantile(0.25)),
    pumping_high_ML=("groundwater_pumping_ML", lambda values: values.quantile(0.75)),
    median_reservoir_supply_ML=("reservoir_supply_ML", "median"),
    median_annual_head_equivalent_m=("annual_head_equivalent_m", "median"),
    head_low_m=("annual_head_equivalent_m", lambda values: values.quantile(0.25)),
    head_high_m=("annual_head_equivalent_m", lambda values: values.quantile(0.75)),
).reset_index()
demand_summary.to_csv("CSVs/Groundwater_demand_summary.csv", index=False)

fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
ax = axes[0]
ax.plot(
    demand_summary["demand_ML_day"],
    demand_summary["median_groundwater_pumping_ML"],
    marker="o",
    label="Groundwater pumping",
)
ax.plot(
    demand_summary["demand_ML_day"],
    demand_summary["median_reservoir_supply_ML"],
    marker="o",
    label="Reservoir supply",
)
ax.plot(
    demand_summary["demand_ML_day"],
    demand_summary["demand_ML_day"] * 365.25,
    linestyle="--",
    color="black",
    label="Assumed annual demand",
)
ax.set(
    title="Median annual supply by assumed demand",
    xlabel="Assumed demand (ML/day)",
    ylabel="ML/year",
)
ax.legend(fontsize=8)

ax = axes[1]
head_error = np.vstack([
    demand_summary["median_annual_head_equivalent_m"] - demand_summary["head_low_m"],
    demand_summary["head_high_m"] - demand_summary["median_annual_head_equivalent_m"],
])
ax.errorbar(
    demand_summary["demand_ML_day"],
    demand_summary["median_annual_head_equivalent_m"],
    yerr=head_error,
    marker="o",
    capsize=3,
)
ax.axhline(0.0, color="black", linewidth=0.8)
ax.set(
    title="Annual head-equivalent sensitivity",
    xlabel="Assumed demand (ML/day)",
    ylabel="Median m/year (IQR)",
)

fig.suptitle("Demand sensitivity, reference parameter case")
fig.tight_layout()
fig.savefig("Plots/GroundwaterDemandSensitivity.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print(
    f"Saved {len(results):,} scenario-year rows, "
    "Plots/GroundwaterDashboard.png, Plots/GroundwaterDemandSensitivity.png, "
    "and Plots/GroundwaterAntecedentState.png"
)
