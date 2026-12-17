import os
import sys

sys.dont_write_bytecode = True

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import MonteCarlo as MC

N_OAT, N_GLOBAL, N_SEASONS = 8000, 300, 1500
RANGES = (
    ("Wet-state infiltration capacity (mm/day)", "cap", (30.0, 50.0, 100.0)),
    ("Root storage (mm)", "Smax", (60.0, 100.0, 150.0)),
    ("Vegetation factor Kc", "Kc", (0.5, 0.8, 1.1)),
    ("Soil stress threshold", "theta", (0.3, 0.5, 0.7)),
    ("Initial soil moisture fraction", "S0frac", (0.0, 0.3, 0.6)),
    ("ET0 multiplier", "et_scale", (0.8, 1.0, 1.2)),
    ("Dry-state infiltration multiplier", "dry_capacity_multiplier", (1.0, 1.5, 2.0)),
)


def run(hp=None, tail="model", use_iod=None, count=N_OAT):
    model = MC.get_model(use_iod)
    return MC.simulate(count, MC.POOLS["All"], model["boot"], model["use_iod"],
                       hp, tail, seed=MC.SEED)


def metrics(output, low_recharge_threshold):
    summary = MC.summarise(output, low_recharge_threshold)
    return {
        "recharge": summary["recharge"],
        "runoff_share": summary["runoff_share"],
        "low_recharge_percent": 100 * summary["p_low_recharge"],
    }


os.makedirs("CSVs", exist_ok=True)
os.makedirs("Plots", exist_ok=True)
base_output = run()
low_recharge_threshold = np.percentile(base_output["recharge"], 10)
base = metrics(base_output, low_recharge_threshold)
print(f"Base potential recharge: {base['recharge']:.0f} mm; "
      f"runoff share: {base['runoff_share']:.2f}%")

rows = []
for label, parameter, (low, _, high) in RANGES:
    results = {}
    for level, value in (("low", low), ("high", high)):
        results[level] = metrics(run({parameter: value}), low_recharge_threshold)
    rows.append({
        "item": label,
        "kind": "parameter",
        "low": low,
        "high": high,
        "recharge_low": results["low"]["recharge"],
        "recharge_high": results["high"]["recharge"],
        "share_low": results["low"]["runoff_share"],
        "share_high": results["high"]["runoff_share"],
        "recharge_change_percent": 100 * (
            results["high"]["recharge"] - results["low"]["recharge"]
        ) / base["recharge"],
        "runoff_share_change_points": (
            results["high"]["runoff_share"] - results["low"]["runoff_share"]
        ),
        "low_recharge_low": results["low"]["low_recharge_percent"],
        "low_recharge_high": results["high"]["low_recharge_percent"],
    })

variants = [("Observed rainfall", {"tail": "observed"}),
            ("Heavy-day tail removed", {"tail": "none"})]
if MC.HAS_IOD:
    variants.insert(0, ("ONI-only tail model", {"use_iod": False}))
for name, options in variants:
    result = metrics(run(**options), low_recharge_threshold)
    rows.append({
        "item": name,
        "kind": "tail variant",
        "low": np.nan,
        "high": np.nan,
        "recharge_low": base["recharge"],
        "recharge_high": result["recharge"],
        "share_low": base["runoff_share"],
        "share_high": result["runoff_share"],
        "recharge_change_percent": 100 * (
            result["recharge"] - base["recharge"]
        ) / base["recharge"],
        "runoff_share_change_points": (
            result["runoff_share"] - base["runoff_share"]
        ),
        "low_recharge_low": base["low_recharge_percent"],
        "low_recharge_high": result["low_recharge_percent"],
    })
one_at_a_time = pd.DataFrame(rows)

rng = np.random.default_rng(1)
sampled = {
    parameter: rng.uniform(values[0], values[2], N_GLOBAL)
    for _, parameter, values in RANGES
}
global_results = []
for index in range(N_GLOBAL):
    settings = {parameter: values[index] for parameter, values in sampled.items()}
    output = run(settings, count=N_SEASONS)
    global_results.append(metrics(output, low_recharge_threshold))
global_results = pd.DataFrame(global_results)
global_sensitivity = pd.DataFrame([
    {
        "item": label,
        "rho_recharge": spearmanr(sampled[parameter], global_results["recharge"])[0],
        "rho_runoff_share": spearmanr(
            sampled[parameter], global_results["runoff_share"]
        )[0],
    }
    for label, parameter, _ in RANGES
])
one_at_a_time = one_at_a_time.merge(global_sensitivity, on="item", how="left")
one_at_a_time.to_csv("CSVs/sensitivity_oat.csv", index=False)
global_sensitivity.to_csv("CSVs/sensitivity_global.csv", index=False)

print("\nOne-at-a-time changes and global rank correlations:")
columns = [
    "item", "recharge_change_percent", "runoff_share_change_points",
    "rho_recharge", "rho_runoff_share",
]
print(one_at_a_time[columns].sort_values(
    "recharge_change_percent", ascending=False
).round(2).to_string(index=False))

ordered = one_at_a_time.iloc[
    np.argsort(np.abs(one_at_a_time["recharge_change_percent"].to_numpy()))
]
fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
axes[0].barh(ordered["item"], ordered["recharge_change_percent"], color="#6baed6")
axes[0].axvline(0, color="black", linewidth=0.8)
axes[0].set(
    title="Potential-recharge change",
    xlabel="% of base (signed high-low / variant-base)",
)
axes[1].barh(ordered["item"], ordered["runoff_share_change_points"], color="#6baed6")
axes[1].axvline(0, color="black", linewidth=0.8)
axes[1].set(
    title="Runoff-share change",
    xlabel="percentage points (signed high-low / variant-base)",
)
fig.tight_layout()
fig.savefig("Plots/Sensitivity.png", dpi=130, bbox_inches="tight")
print("\nSaved sensitivity CSVs and Plots/Sensitivity.png")
