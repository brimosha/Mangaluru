import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

os.makedirs("EDAplots", exist_ok=True)

PALETTE = {"La Nina": "#49a1db", "Neutral": "#D1D9E3", "El Nino": "#fa7611"}
PHASES = ["La Nina", "Neutral", "El Nino"]
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]

df = pd.read_csv("Data/MlrRaindata.csv")
oni = pd.read_csv("Data/NoaaOniData.csv")

df["date"] = pd.to_datetime(df["date"])
df["year"] = df["date"].dt.year
df["month"] = df["date"].dt.month
df["month_name"] = df["date"].dt.strftime("%b")

oni_map = oni.set_index(["year", "center_month"])["oni"]
df["oni"] = df.set_index(["year", "month"]).index.map(oni_map)
df["phase"] = ["El Nino" if x > 0.5 else "La Nina" if x < -0.5 else "Neutral" for x in df["oni"]]

df["is_wet"] = df["precip_mm"] > 2.5
jjas = df[df["month"].isin([6, 7, 8, 9])]
wet_jjas = jjas[jjas["is_wet"]]

#Conditional tail survival P(R > x | R > 2.5 mm) by ENSO phase
plt.figure()
sns.ecdfplot(data=wet_jjas, x="precip_mm", hue="phase", hue_order=PHASES, palette=PALETTE, complementary=True)
plt.yscale("log")
plt.xlabel("Daily Rainfall Threshold x (mm)")
plt.ylabel("P(R > x | Wet Day)")
plt.title("JJAS Conditional Storm Tail Survival by ENSO Phase")
plt.tight_layout()
plt.savefig("EDAplots/01_conditional_tail_survival.png")
plt.close()

#Rainy-day frequency vs. 99th percentile downpour intensity
freq = jjas.groupby("phase", as_index=False)["is_wet"].mean()
freq["wet_pct"] = freq["is_wet"] * 100
intens = wet_jjas.groupby("phase", as_index=False)["precip_mm"].quantile(0.99)

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
sns.barplot(data=freq, x="phase", y="wet_pct", hue='phase', order=PHASES, palette=PALETTE, ax=ax1)
ax1.set_title("JJAS Rainy-Day Frequency (> 2.5 mm)")
ax1.set_xlabel("")
ax1.set_ylabel("Rainy Days (%)")

sns.barplot(data=intens, x="phase", y="precip_mm", hue='phase', order=PHASES, palette=PALETTE, ax=ax2)
ax2.set_title("99th Percentile Downpour (Wet Days)")
ax2.set_xlabel("")
ax2.set_ylabel("Conditional Daily Rain (mm)")

plt.tight_layout()
plt.savefig("EDAplots/02_frequency_vs_intensity.png")
plt.close()

#Monthly total volume (JJAS) vs. single-day extreme peaks (May & October)(Proving H2)
m_vol = df.groupby(["year", "month"], as_index=False)["precip_mm"].sum().groupby("month", as_index=False)["precip_mm"].mean()
m_peak = df.groupby("month", as_index=False)["precip_mm"].max().rename(columns={"precip_mm": "max_day"})
m_df = m_vol.merge(m_peak, on="month")
m_df["label"] = [MONTHS[m - 1] for m in m_df["month"]]

fig, ax1 = plt.subplots(figsize=(9, 4))
ax1.bar(m_df["label"], m_df["precip_mm"], color="#cbd5e1", label="Mean Monthly Total (mm)")
ax1.set_ylabel("Mean Monthly Total Rain (mm)")

ax2 = ax1.twinx()
ax2.plot(m_df["label"], m_df["max_day"], marker="o", color="#d95f02", label="Single-Day Max (mm)")
ax2.set_ylabel("Single-Day Max (mm)")

l1, lb1 = ax1.get_legend_handles_labels()
l2, lb2 = ax2.get_legend_handles_labels()
ax1.legend(l1 + l2, lb1 + lb2)
plt.title("Monthly Total Volume vs. Single-Day Extreme Spikes")
plt.tight_layout()
plt.savefig("EDAplots/03_monthly_volume_vs_peaks.png")
plt.close()

#Share of annual rainfall delivered by top 5 wettest days(Evidence for H1)
top5 = df.sort_values("precip_mm", ascending=False).groupby("year", as_index=False).head(5).groupby("year", as_index=False)["precip_mm"].sum().rename(columns={"precip_mm": "top5"})
tot = df.groupby("year", as_index=False)["precip_mm"].sum().rename(columns={"precip_mm": "total"})
yr_phase = jjas.groupby("year", as_index=False)["phase"].agg(lambda s: s.mode().iloc[0])

burst = tot.merge(top5, on="year").merge(yr_phase, on="year")
burst["top5_pct"] = (burst["top5"] / burst["total"]) * 100

plt.figure()
sns.boxplot(data=burst, x="phase", y="top5_pct", order=PHASES, palette=PALETTE)
sns.stripplot(data=burst, x="phase", y="top5_pct", order=PHASES, color="#1e293b")
plt.xlabel("Dominant JJAS ENSO Phase")
plt.ylabel("Annual Rain from Top 5 Days (%)")
plt.title("Rainfall Concentration in Top-5 Extreme Days")
plt.tight_layout()
plt.savefig("EDAplots/04_storm_burstiness.png")
plt.close()

summary = pd.DataFrame({
    "ENSO Regime": PHASES,
    "JJAS Wet Days (>2.5 mm)": [len(wet_jjas[wet_jjas["phase"] == p]) for p in PHASES],
    "Rainy-Day Freq (%)": [round(jjas[jjas["phase"] == p]["is_wet"].mean() * 100, 1) for p in PHASES],
    "Mean Wet Rain (mm)": [round(wet_jjas[wet_jjas["phase"] == p]["precip_mm"].mean(), 2) for p in PHASES],
    "95th Pct Wet (mm)": [round(np.quantile(wet_jjas[wet_jjas["phase"] == p]["precip_mm"], 0.95), 2) for p in PHASES],
    "99th Pct Wet (mm)": [round(np.quantile(wet_jjas[wet_jjas["phase"] == p]["precip_mm"], 0.99), 2) for p in PHASES],
    "P(R > 80 mm | Wet) (%)": [round((wet_jjas[wet_jjas["phase"] == p]["precip_mm"] > 80).mean() * 100, 2) for p in PHASES],
    "Top-5 Days Share (%)": [round(burst[burst["phase"] == p]["top5_pct"].mean(), 2) for p in PHASES],
})

print(summary.to_string(index=False))