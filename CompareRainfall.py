import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import Robustness as RB
from RainfallSource import ERA5_RAINFALL_CSV, classify_oni

os.makedirs("CSVs", exist_ok=True)
os.makedirs("Plots", exist_ok=True)

RAIN_FILES = {
    "ERA5": ERA5_RAINFALL_CSV,
    "IMD 0.25-degree": "Data/IMD_Mangaluru_0.25deg.csv",
}
ONI_PATH = "Data/NoaaOniData.csv"
THRESHOLD = 60.0
START, END = "1980-01-01", "2024-12-31"


def load_rainfall(path):
    rainfall = pd.read_csv(path, parse_dates=["date"])
    rainfall = rainfall.loc[rainfall["date"].between(START, END)].copy()
    if rainfall.empty:
        raise ValueError(f"No rainfall data in the comparison period: {path}")
    rainfall["precip_mm"] = pd.to_numeric(rainfall["precip_mm"], errors="raise")
    return rainfall


def add_daily_oni(rainfall, oni):
    oni_end = pd.to_datetime(
        dict(year=oni["year"], month=oni["center_month"], day=1)
    ) + pd.offsets.MonthEnd(2)
    rainfall["oni"] = np.interp(
        rainfall["date"].astype("datetime64[ns]").astype("int64"),
        oni_end.astype("datetime64[ns]").astype("int64"),
        oni["oni"],
    )
    rainfall["month"] = rainfall["date"].dt.month
    rainfall["year"] = rainfall["date"].dt.year
    monthly_oni = oni.set_index(["year", "center_month"])["oni"]
    rainfall["oni_month"] = rainfall.set_index(["year", "month"]).index.map(monthly_oni)
    rainfall["phase"] = classify_oni(rainfall["oni_month"])
    rainfall["phase"] = rainfall["phase"].replace(
        {"El Niño": "El Nino", "La Niña": "La Nina"}
    )
    return rainfall


def source_summary(label, rainfall):
    complete = rainfall.dropna(subset=["precip_mm"])
    jjas = complete.loc[complete["month"].isin([6, 7, 8, 9])]
    annual_jjas = jjas.groupby("year")["precip_mm"].sum()
    annual_max = jjas.groupby("year")["precip_mm"].max()
    return {
        "source": label,
        "start": complete["date"].min().date(),
        "end": complete["date"].max().date(),
        "days": len(rainfall),
        "missing_days": int(rainfall["precip_mm"].isna().sum()),
        "mean_daily_mm": complete["precip_mm"].mean(),
        "rainy_day_frequency_pct": 100 * complete["precip_mm"].gt(2.5).mean(),
        "daily_p99_mm": complete["precip_mm"].quantile(0.99),
        "jjas_days_over_60": int(jjas["precip_mm"].gt(THRESHOLD).sum()),
        "mean_annual_jjas_mm": annual_jjas.mean(),
        "median_annual_jjas_max_mm": annual_max.median(),
        "fixed_50mm_runoff_share_pct": (
            100
            * np.maximum(jjas["precip_mm"] - 50.0, 0).sum()
            / jjas["precip_mm"].sum()
        ),
    }


def enso_summary(label, rainfall):
    jjas = rainfall.loc[rainfall["month"].isin([6, 7, 8, 9])]
    wet = jjas.loc[jjas["precip_mm"] > 2.5]
    return (
        wet.groupby("phase")["precip_mm"]
        .agg(wet_days="size", p99_wet_mm=lambda values: values.quantile(0.99),
             max_wet_mm="max")
        .join(jjas.groupby("phase")["precip_mm"].agg(total_days="size"))
        .assign(
            source=label,
            wet_day_frequency_pct=lambda frame: (
                100 * frame["wet_days"] / frame["total_days"]
            ),
        )
        .reset_index()
    )


def period_summary(label, rainfall):
    complete = rainfall.dropna(subset=["precip_mm"]).copy()
    complete["year"] = complete["date"].dt.year
    complete["month"] = complete["date"].dt.month
    annual_total = complete.groupby("year")["precip_mm"].sum()
    jjas = complete.loc[complete["month"].isin([6, 7, 8, 9])]
    jjas_total = jjas.groupby("year")["precip_mm"].sum()
    jjas_heavy_days = jjas["precip_mm"].gt(THRESHOLD).groupby(jjas["year"]).sum()
    rows = []
    for period, first, last in (
        ("1980-2016", 1980, 2016),
        ("2017-2024", 2017, 2024),
    ):
        rows.append({
            "source": label,
            "period": period,
            "years": int(annual_total.loc[first:last].index.nunique()),
            "mean_annual_total_mm": annual_total.loc[first:last].mean(),
            "mean_annual_jjas_mm": jjas_total.loc[first:last].mean(),
            "mean_jjas_days_over_60": jjas_heavy_days.loc[first:last].mean(),
        })
    return rows


def lag_summary(sources):
    era5 = sources["ERA5"].set_index("date")["precip_mm"]
    imd = sources["IMD 0.25-degree"].set_index("date")["precip_mm"]
    rows = []
    for lag in (-1, 0, 1):
        imd_dates = era5.index + pd.Timedelta(days=lag)
        aligned = pd.DataFrame({
            "era5": era5.to_numpy(),
            "imd": imd.reindex(imd_dates).to_numpy(),
        }).dropna()
        common_wet = (aligned["era5"] > 2.5) & (aligned["imd"] > 2.5)
        rows.append({
            "imd_day_offset": lag,
            "paired_days": len(aligned),
            "pearson_r": aligned["era5"].corr(aligned["imd"]),
            "common_wet_days": int(common_wet.sum()),
            "common_wet_pearson_r": (
                aligned.loc[common_wet, "era5"].corr(aligned.loc[common_wet, "imd"])
                if common_wet.any() else np.nan
            ),
        })
    return pd.DataFrame(rows)


def main():
    oni = pd.read_csv(ONI_PATH)
    sources = {
        label: add_daily_oni(load_rainfall(path), oni)
        for label, path in RAIN_FILES.items()
    }
    summary = pd.DataFrame(
        [source_summary(label, rainfall) for label, rainfall in sources.items()]
    )
    summary.to_csv("CSVs/rainfall_source_comparison.csv", index=False)
    enso = pd.concat(
        [enso_summary(label, rainfall) for label, rainfall in sources.items()],
        ignore_index=True,
    )
    enso.to_csv("CSVs/rainfall_source_enso.csv", index=False)
    source_periods = pd.DataFrame([
        row
        for label, rainfall in sources.items()
        for row in period_summary(label, rainfall)
    ])
    source_periods.to_csv("CSVs/rainfall_source_periods.csv", index=False)
    lags = lag_summary(sources)
    lags.to_csv("CSVs/rainfall_source_lags.csv", index=False)

    paired = sources["ERA5"][["date", "precip_mm"]].merge(
        sources["IMD 0.25-degree"][["date", "precip_mm"]],
        on="date",
        suffixes=("_era5", "_imd"),
    ).dropna()
    era5_values = paired["precip_mm_era5"].to_numpy()
    imd_values = paired["precip_mm_imd"].to_numpy()
    common_wet = (era5_values > 2.5) & (imd_values > 2.5)
    if not common_wet.any():
        raise ValueError("No paired wet days found for the rainfall comparison")
    paired_summary = pd.DataFrame([{
        "start": paired["date"].min().date(),
        "end": paired["date"].max().date(),
        "paired_days": len(paired),
        "pearson_r": np.corrcoef(era5_values, imd_values)[0, 1],
        "common_wet_days": int(common_wet.sum()),
        "common_wet_pearson_r": np.corrcoef(
            era5_values[common_wet], imd_values[common_wet]
        )[0, 1],
        "common_wet_bias_imd_minus_era5_mm": np.mean(
            imd_values[common_wet] - era5_values[common_wet]
        ),
        "mean_bias_imd_minus_era5_mm": np.mean(imd_values - era5_values),
        "mae_mm": np.mean(np.abs(imd_values - era5_values)),
        "rmse_mm": np.sqrt(np.mean((imd_values - era5_values) ** 2)),
        "wet_day_agreement_pct": 100
        * np.mean((era5_values > 2.5) == (imd_values > 2.5)),
    }])
    paired_summary.to_csv("CSVs/rainfall_source_paired.csv", index=False)

    pot_rows = []
    threshold_rows = []
    annual_jjas = {}
    return_curves = {}
    for label, rainfall in sources.items():
        jjas = rainfall.loc[rainfall["month"].isin([6, 7, 8, 9])].dropna(
            subset=["precip_mm", "oni"]
        )
        rain_values = jjas["precip_mm"].to_numpy()
        oni_values = jjas["oni"].to_numpy()
        result = RB.fit_summary(rain_values, oni_values, THRESHOLD, full=True)
        result["source"] = label
        pot_rows.append(result)
        return_curves[label] = result
        annual_jjas[label] = jjas.groupby("year")["precip_mm"].sum()

        for threshold in range(45, 125, 5):
            fit = RB.fit_summary(
                rain_values, oni_values, threshold, full=False
            )
            fit["source"] = label
            threshold_rows.append(fit)

    pd.DataFrame(pot_rows).to_csv("CSVs/rainfall_source_pot.csv", index=False)
    pd.DataFrame(threshold_rows).to_csv(
        "CSVs/rainfall_source_thresholds.csv", index=False
    )
    era5_jjas = sources["ERA5"].loc[
        sources["ERA5"]["month"].isin([6, 7, 8, 9]), "precip_mm"
    ].dropna().to_numpy()
    target_exceedance_rate = np.mean(era5_jjas > THRESHOLD)
    quantile_pot_rows = []
    for label, rainfall in sources.items():
        jjas = rainfall.loc[rainfall["month"].isin([6, 7, 8, 9])].dropna(
            subset=["precip_mm", "oni"]
        )
        values = jjas["precip_mm"].to_numpy()
        threshold = float(np.quantile(values, 1.0 - target_exceedance_rate))
        fit = RB.fit_summary(
            values, jjas["oni"].to_numpy(), threshold, full=True
        )
        quantile_pot_rows.append({
            "source": label,
            "target_exceedance_rate": target_exceedance_rate,
            "target_quantile_pct": 100 * (1.0 - target_exceedance_rate),
            **fit,
        })
    pd.DataFrame(quantile_pot_rows).to_csv(
        "CSVs/rainfall_source_quantile_pot.csv", index=False
    )

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    for label, totals in annual_jjas.items():
        axes[0, 0].plot(totals.index, totals.values, marker=".", label=label)
    axes[0, 0].axvline(2016.5, color="black", linestyle="--", linewidth=1)
    axes[0, 0].set(
        title="Annual JJAS rainfall",
        xlabel="Year",
        ylabel="Rainfall (mm)",
    )
    axes[0, 0].legend()

    for label, rainfall in sources.items():
        values = rainfall.loc[
            rainfall["month"].isin([6, 7, 8, 9]), "precip_mm"
        ].dropna().to_numpy()
        values = np.sort(values[values > 2.5])
        survival = np.arange(len(values), 0, -1) / len(values)
        axes[0, 1].semilogy(values, survival, label=label)
    axes[0, 1].set(
        title="JJAS wet-day exceedance",
        xlabel="Rainfall (mm/day)",
        ylabel="P(rainfall ≥ x)",
    )
    axes[0, 1].legend()

    paired_wet = paired.loc[(era5_values > 2.5) | (imd_values > 2.5)]
    axes[1, 0].scatter(
        paired_wet["precip_mm_era5"],
        paired_wet["precip_mm_imd"],
        s=8,
        alpha=0.25,
    )
    upper = max(
        paired_wet["precip_mm_era5"].max(),
        paired_wet["precip_mm_imd"].max(),
    )
    axes[1, 0].plot([0, upper], [0, upper], "k--", linewidth=1)
    axes[1, 0].set(
        title=f"Paired wet-day rainfall (all-day r={paired_summary.iloc[0]['pearson_r']:.2f})",
        xlabel="ERA5 (mm/day)",
        ylabel="IMD (mm/day)",
        xlim=(0, upper),
        ylim=(0, upper),
    )

    return_periods = np.geomspace(2, 100, 80)
    for label, result in return_curves.items():
        scale = np.exp(result["b0"] + result["b1"] * 1.5)
        levels = RB.return_level(
            return_periods,
            scale,
            result["xi"],
            THRESHOLD,
            result["zeta"],
        )
        axes[1, 1].plot(return_periods, levels, label=label)
    axes[1, 1].set(
        title="POT return levels at ONI = +1.5",
        xlabel="Return period (years)",
        ylabel="Rainfall (mm/day)",
        xscale="log",
    )
    axes[1, 1].legend()

    fig.suptitle("IMD and ERA5 rainfall comparison, 1980–2024")
    fig.tight_layout()
    fig.savefig("Plots/RainfallSourceComparison.png", dpi=150, bbox_inches="tight")

    print("\n=== SOURCE SUMMARY ===")
    print(summary.round(3).to_string(index=False))
    print("\n=== PAIRED DAILY COMPARISON ===")
    print(paired_summary.round(3).to_string(index=False))
    print("\n=== JJAS DAILY-ONI PHASE COMPARISON ===")
    print(enso.round(3).to_string(index=False))
    print("\n=== DESCRIPTIVE SOURCE-PERIOD COMPARISON ===")
    print(source_periods.round(3).to_string(index=False))
    print("\n=== DAILY ALIGNMENT SENSITIVITY ===")
    print(lags.round(3).to_string(index=False))
    print("\n=== POT MODEL AT 60 MM/DAY ===")
    print(
        pd.DataFrame(pot_rows)[
            ["source", "n_exc", "b1", "p_lrt", "rl100_neutral", "rl100_elnino", "converged"]
        ].round(3).to_string(index=False)
    )
    print("\n=== QUANTILE-MATCHED POT COMPARISON ===")
    print(pd.DataFrame(quantile_pot_rows)[
        ["source", "u", "n_exc", "zeta", "b1", "p_lrt", "rl100_neutral", "rl100_elnino"]
    ].round(3).to_string(index=False))
    print("\nSaved comparison tables in CSVs/ and Plots/RainfallSourceComparison.png")


if __name__ == "__main__":
    main()
