import os
from itertools import product

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CAPACITY_ML, DEMAND_ML_DAY = 30.0, 1.0
CAPS = (30.0, 50.0, 100.0)
CATCHMENTS_HA = (5.0, 25.0, 100.0)
CAPTURE = (0.2, 0.5, 0.8)
AQUIFERS_HA = (10.0, 50.0, 120.0)
RECHARGE_FRACTION = (0.1, 0.3, 0.5)
SPECIFIC_YIELD = (0.1, 0.25, 0.35)
S_MAX, K_C, THETA, INITIAL_SOIL_FRACTION = 100.0, 0.8, 0.5, 0.3


def daily_bucket(rain, et0, cap):
    soil = INITIAL_SOIL_FRACTION * S_MAX
    runoff = np.zeros(len(rain))
    recharge = np.zeros(len(rain))
    for day in range(len(rain)):
        infiltration = min(rain[day], cap)
        runoff[day] = rain[day] - infiltration
        soil += infiltration
        stress = min(1.0, soil / (THETA * S_MAX))
        soil -= min(soil, K_C * et0[day] * stress)
        recharge[day] = max(soil - S_MAX, 0.0)
        soil -= recharge[day]
    return runoff, recharge


rain = pd.read_csv("Data/MlrRaindata.csv", parse_dates=["date"])[["date", "precip_mm"]]
et0 = pd.read_csv("Data/MlrET0.csv", parse_dates=["date"])[["date", "et0_mm"]]
weather = rain.merge(et0, on="date", how="inner", validate="one_to_one")
if (len(weather) != len(rain) or len(weather) != len(et0) or
        weather[["precip_mm", "et0_mm"]].isna().any().any()):
    raise ValueError("Rainfall and ET0 must have matching, non-missing dates.")
weather = weather.sort_values("date").reset_index(drop=True)

years = weather["date"].dt.year.to_numpy()
months = weather["date"].dt.month.to_numpy()
rain = weather["precip_mm"].to_numpy(dtype=float)
et0 = weather["et0_mm"].to_numpy(dtype=float)
buckets = {cap: daily_bucket(rain, et0, cap) for cap in CAPS}
year_blocks = [
    (int(year), int(group.index[0]), int(group.index[-1]) + 1)
    for year, group in weather.groupby(weather["date"].dt.year)
]
rows = []

for cap, catchment, capture, aquifer, recharge_fraction, specific_yield in product(
        CAPS, CATCHMENTS_HA, CAPTURE, AQUIFERS_HA, RECHARGE_FRACTION, SPECIFIC_YIELD):
    runoff, potential_recharge = buckets[cap]
    storage = 0.0
    for year, start, end in year_blocks:
        initial_storage = storage
        inflow = overflow = reservoir_supply = groundwater_pumping = 0.0
        effective_recharge = jan_may_recharge = jan_may_pumping = 0.0
        max_storage = 0.0
        potential_recharge_mm = 0.0
        fully_supplied_days = groundwater_supply_days = 0

        for day in range(start, end):
            reservoir_inflow = runoff[day] * catchment * 0.01 * capture
            available = storage + reservoir_inflow
            daily_overflow = max(available - CAPACITY_ML, 0.0)
            storage = min(available, CAPACITY_ML)
            max_storage = max(max_storage, storage)
            reservoir_draw = min(DEMAND_ML_DAY, storage)
            storage -= reservoir_draw
            groundwater_draw = DEMAND_ML_DAY - reservoir_draw
            recharge_ml = potential_recharge[day] * aquifer * 0.01 * recharge_fraction

            inflow += reservoir_inflow
            overflow += daily_overflow
            reservoir_supply += reservoir_draw
            groundwater_pumping += groundwater_draw
            effective_recharge += recharge_ml
            potential_recharge_mm += potential_recharge[day]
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
            "catchment_area_ha": catchment,
            "runoff_capture_fraction": capture,
            "aquifer_area_ha": aquifer,
            "recharge_fraction": recharge_fraction,
            "specific_yield": specific_yield,
            "potential_recharge_mm": potential_recharge_mm,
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
            "reservoir_max_daily_storage_ML": max_storage,
            "reservoir_end_storage_ML": storage,
        })
results = pd.DataFrame(rows)

os.makedirs("CSVs", exist_ok=True)
os.makedirs("Plots", exist_ok=True)
results.to_csv("CSVs/Groundwater_scenarios.csv", index=False)
reference = results[
    (results["infiltration_cap_mm_day"] == 50.0) &
    (results["catchment_area_ha"] == 25.0) &
    (results["runoff_capture_fraction"] == 0.5) &
    (results["aquifer_area_ha"] == 50.0) &
    (results["recharge_fraction"] == 0.3) &
    (results["specific_yield"] == 0.25)
].sort_values("year")
years = reference["year"].to_numpy()
ticks = years[::10]
fig, axes = plt.subplots(3, 2, figsize=(16, 13))

ax = axes[0, 0]
head_values, labels = [], []
for area, specific_yield in product(AQUIFERS_HA, SPECIFIC_YIELD):
    sample = results[
        (results["infiltration_cap_mm_day"] == 50.0) &
        (results["catchment_area_ha"] == 25.0) &
        (results["runoff_capture_fraction"] == 0.5) &
        (results["aquifer_area_ha"] == area) &
        (results["recharge_fraction"] == 0.3) &
        (results["specific_yield"] == specific_yield)
    ]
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

cap_data = results[
    (results["catchment_area_ha"] == 25.0) &
    (results["runoff_capture_fraction"] == 0.5) &
    (results["aquifer_area_ha"] == 50.0) &
    (results["recharge_fraction"] == 0.3) &
    (results["specific_yield"] == 0.25)
]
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
ax.set(title="Runoff-cap sensitivity: recharge and pumping offset",
       xlabel="Infiltration cap (mm/day)", ylabel="Median volume (ML/year)")
head_ax.set_ylabel("Median head-equivalent (m/year)")
left_lines, left_labels = ax.get_legend_handles_labels()
right_lines, right_labels = head_ax.get_legend_handles_labels()
ax.legend(left_lines + right_lines, left_labels + right_labels, fontsize=7)

upper = results[
    (results["infiltration_cap_mm_day"] == 50.0) &
    (results["catchment_area_ha"] == 100.0) &
    (results["runoff_capture_fraction"] == 0.8) &
    (results["aquifer_area_ha"] == 50.0) &
    (results["recharge_fraction"] == 0.3) &
    (results["specific_yield"] == 0.25)
].sort_values("year")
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

fig.suptitle("Exploratory reservoir-groundwater scenario, 1980-2025")
fig.text(0.5, 0.01, "Historical-weather replay; assumption-based diagnostics, not observed water levels.",
         ha="center", fontsize=9)
fig.tight_layout(rect=(0, 0.035, 1, 0.96))
fig.savefig("Plots/GroundwaterDashboard.png", dpi=150, bbox_inches="tight")
plt.close(fig)
print(f"Saved {len(results):,} scenario-year rows and Plots/GroundwaterDashboard.png")
