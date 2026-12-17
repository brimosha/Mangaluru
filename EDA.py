import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from RainfallSource import RAINFALL_CSV, classify_oni

os.makedirs("Plots", exist_ok=True)

PALETTE = {"La Nina": "#49a1db", "Neutral": "#D1D9E3", "El Nino": "#fa7611"}
PHASES = ["La Nina", "Neutral", "El Nino"]
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

df = pd.read_csv(RAINFALL_CSV)
oni = pd.read_csv("Data/NoaaOniData.csv")

df["date"] = pd.to_datetime(df["date"])
df["year"] = df["date"].dt.year
df["month"] = df["date"].dt.month

oni_map = oni.set_index(["year", "center_month"])["oni"]
df["oni"] = df.set_index(["year", "month"]).index.map(oni_map)
df["phase"] = classify_oni(df["oni"])
df["phase"] = df["phase"].replace({"El Niño": "El Nino", "La Niña": "La Nina"})
df["is_wet"] = df["precip_mm"] > 2.5

jjas = df[df["month"].isin([6, 7, 8, 9])]
wet_jjas = jjas[jjas["is_wet"]]

freq = (
    jjas.groupby("phase")["is_wet"]
    .mean()
    .reindex(PHASES)
    .mul(100)
    .rename("wet_pct")
    .reset_index()
)
intens = (
    wet_jjas.groupby("phase")["precip_mm"]
    .quantile(0.99)
    .reindex(PHASES)
    .rename("precip_mm")
    .reset_index()
)

monthly_totals = (
    df.groupby(["year", "month"])["precip_mm"]
    .sum()
    .groupby("month")
    .mean()
)
monthly_peaks = df.groupby("month")["precip_mm"].max()
monthly = pd.DataFrame({
    "month": monthly_totals.index,
    "total": monthly_totals.values,
    "peak": monthly_peaks.reindex(monthly_totals.index).values,
})
monthly["label"] = [MONTHS[month - 1] for month in monthly["month"]]

top5 = (
    df.sort_values("precip_mm", ascending=False)
    .groupby("year", as_index=False)
    .head(5)
    .groupby("year", as_index=False)["precip_mm"]
    .sum()
    .rename(columns={"precip_mm": "top5"})
)
totals = (
    df.groupby("year", as_index=False)["precip_mm"]
    .sum()
    .rename(columns={"precip_mm": "total"})
)
phase_by_year = []
for year, group in jjas.groupby("year"):
    phase_by_year.append({"year": year, "phase": group["phase"].mode().iloc[0]})
burst = totals.merge(top5, on="year").merge(pd.DataFrame(phase_by_year), on="year")
burst["top5_pct"] = burst["top5"] / burst["total"] * 100

fig = plt.figure(figsize=(18, 10))
grid = fig.add_gridspec(2, 6)

tail_ax = fig.add_subplot(grid[0, 0:2])
sns.ecdfplot(
    data=wet_jjas,
    x="precip_mm",
    hue="phase",
    hue_order=PHASES,
    palette=PALETTE,
    complementary=True,
    ax=tail_ax,
)
tail_ax.set_yscale("log")
tail_ax.set(
    xlabel="Daily Rainfall Threshold x (mm)",
    ylabel="P(R > x | Wet Day)",
    title="JJAS Conditional Storm Tail Survival",
)

frequency_ax = fig.add_subplot(grid[0, 2:4])
frequency_ax.bar(
    freq["phase"],
    freq["wet_pct"],
    color=[PALETTE[phase] for phase in freq["phase"]],
)
frequency_ax.set(
    title="JJAS Rainy-Day Frequency (> 2.5 mm)",
    ylabel="Rainy Days (%)",
)

intensity_ax = fig.add_subplot(grid[0, 4:6])
intensity_ax.bar(
    intens["phase"],
    intens["precip_mm"],
    color=[PALETTE[phase] for phase in intens["phase"]],
)
intensity_ax.set(
    title="99th Percentile Downpour (Wet Days)",
    ylabel="Conditional Daily Rain (mm)",
)

monthly_ax = fig.add_subplot(grid[1, 0:3])
monthly_ax.bar(
    monthly["label"],
    monthly["total"],
    color="#cbd5e1",
    label="Mean Monthly Total (mm)",
)
monthly_ax.set_ylabel("Mean Monthly Total Rain (mm)")
peak_ax = monthly_ax.twinx()
peak_ax.plot(
    monthly["label"],
    monthly["peak"],
    marker="o",
    color="#d95f02",
    label="Single-Day Max (mm)",
)
peak_ax.set_ylabel("Single-Day Max (mm)")
handles1, labels1 = monthly_ax.get_legend_handles_labels()
handles2, labels2 = peak_ax.get_legend_handles_labels()
monthly_ax.legend(handles1 + handles2, labels1 + labels2)
monthly_ax.set_title("Monthly Rainfall Totals and Daily Peaks")

burst_ax = fig.add_subplot(grid[1, 3:6])
sns.boxplot(
    data=burst,
    x="phase",
    y="top5_pct",
    order=PHASES,
    hue="phase",
    hue_order=PHASES,
    palette=PALETTE,
    dodge=False,
    legend=False,
    ax=burst_ax,
)
sns.stripplot(
    data=burst,
    x="phase",
    y="top5_pct",
    order=PHASES,
    color="#1e293b",
    ax=burst_ax,
)
burst_ax.set(
    xlabel="Dominant JJAS ENSO Phase",
    ylabel="Annual Rain from Top 5 Days (%)",
    title="Rainfall Concentration in Top-5 Extreme Days",
)
fig.tight_layout()
fig.savefig("Plots/EDAplots.png", dpi=150, bbox_inches="tight")
plt.close(fig)

wet_stats = wet_jjas.groupby("phase").agg(
    wet_days=("precip_mm", "size"),
    mean=("precip_mm", "mean"),
    p95=("precip_mm", lambda values: values.quantile(0.95)),
    p99=("precip_mm", lambda values: values.quantile(0.99)),
    above_80=("precip_mm", lambda values: values.gt(80).mean() * 100),
)
summary = pd.DataFrame({
    "ENSO Regime": PHASES,
    "JJAS Wet Days (>2.5 mm)": wet_stats["wet_days"].reindex(PHASES).to_numpy(),
    "Rainy-Day Freq (%)": (
        jjas.groupby("phase")["is_wet"].mean().reindex(PHASES).mul(100).round(1).to_numpy()
    ),
    "Mean Wet Rain (mm)": wet_stats["mean"].reindex(PHASES).round(2).to_numpy(),
    "95th Pct Wet (mm)": wet_stats["p95"].reindex(PHASES).round(2).to_numpy(),
    "99th Pct Wet (mm)": wet_stats["p99"].reindex(PHASES).round(2).to_numpy(),
    "P(R > 80 mm | Wet) (%)": wet_stats["above_80"].reindex(PHASES).round(2).to_numpy(),
    "Top-5 Days Share (%)": (
        burst.groupby("phase")["top5_pct"].mean().reindex(PHASES).round(2).to_numpy()
    ),
})

print(summary.to_string(index=False))
