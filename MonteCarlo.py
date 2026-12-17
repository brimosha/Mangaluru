import os, sys
sys.dont_write_bytecode = True
import argparse
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import Robustness as RB
from RainfallSource import RAINFALL_CSV, classify_oni

U_THR, N_Y, SEED, N_BOOT = RB.U0, RB.N_Y, 0, 300
ET_FILE, IOD_FILE = "Data/MlrET0.csv", "Data/IodDmiData.csv"

HP0 = dict(
    cap=50.0, Smax=100.0, Kc=0.8, theta=0.5, S0frac=0.3,
    et_scale=1.0, dry_capacity_multiplier=1.5,
)

if not os.path.exists(ET_FILE):
    sys.exit(f"{ET_FILE} not found. Run  python Fetch.py  first (it downloads evapotranspiration).")
_et = pd.read_csv(ET_FILE, parse_dates=["date"])[["date", "et0_mm"]]
_df = RB.jjas.merge(_et, on="date", how="left").sort_values("date").reset_index(drop=True)
HAS_IOD = os.path.exists(IOD_FILE)
if HAS_IOD:
    _d = pd.read_csv(IOD_FILE)
    _t = pd.to_datetime(dict(year=_d["year"], month=_d["month"], day=15))
    _df["iod"] = np.interp(
        _df["date"].astype("datetime64[ns]").astype("int64"),
        _t.astype("datetime64[ns]").astype("int64"),
        _d["dmi"],
    )
else:
    _df["iod"] = 0.0

YEARS, _r, _e, _i, _x = [], [], [], [], []
for _yr, _g in _df.groupby("year"):
    if len(_g) == N_Y and _g["et0_mm"].notna().all():
        YEARS.append(_yr)
        _r.append(_g["precip_mm"].to_numpy()); _x.append(_g["et0_mm"].to_numpy())
        _e.append(_g["oni"].to_numpy());       _i.append(_g["iod"].to_numpy())
R_MAT, ET_MAT, E_MAT, I_MAT = map(np.vstack, (_r, _x, _e, _i))
JJAS_MONTHS = pd.date_range("2001-06-01", "2001-09-30").month.to_numpy()
SEAS_ONI = E_MAT.mean(axis=1)
SEAS_PHASES = classify_oni(SEAS_ONI)
POOLS = {
    "All": np.arange(len(YEARS)),
    "La Niña": np.where(SEAS_PHASES == "La Niña")[0],
    "Neutral": np.where(SEAS_PHASES == "Neutral")[0],
    "El Niño": np.where(SEAS_PHASES == "El Niño")[0],
}


def _fit_on(R, E, I, use_iod):
    exceedances = R > U_THR
    y = R[exceedances] - U_THR
    columns = [np.ones_like(y), E[exceedances]]
    if use_iod:
        columns.append(I[exceedances])
    X = np.column_stack(columns)
    return RB.fit_design(y, X)


_MODEL_CACHE = {}


def get_model(use_iod=None):
    use_iod = HAS_IOD if use_iod is None else (use_iod and HAS_IOD)
    if use_iod in _MODEL_CACHE:
        return _MODEL_CACHE[use_iod]
    point_fit = _fit_on(R_MAT, E_MAT, I_MAT, use_iod)
    if not point_fit.success or not np.isfinite(point_fit.x).all():
        raise RuntimeError("The full-record tail model did not converge.")
    pt = point_fit.x
    source = os.path.splitext(os.path.basename(RAINFALL_CSV))[0]
    f = f"Data/boot_{'M3' if use_iod else 'M1'}_{N_BOOT}_{source}.npy"
    success_file = f.replace(".npy", "_success.npy")
    if os.path.exists(f) and os.path.exists(success_file):
        boot = np.load(f)
        successful = np.load(success_file)
        if successful.shape != (len(boot),):
            raise ValueError(f"Bootstrap success metadata has the wrong shape: {success_file}")
        boot = boot[successful & np.isfinite(boot).all(axis=1)]
    else:
        boot = np.empty((0, len(pt)))
    if len(boot) < N_BOOT:
        print(
            f"fitting {N_BOOT - len(boot)} converged bootstrap parameter sets "
            f"({'ONI+IOD' if use_iod else 'ONI only'}) ... (cached in {f})"
        )
        rng = np.random.default_rng(SEED)
        collected = list(boot)
        attempts = 0
        max_attempts = N_BOOT * 3
        while len(collected) < N_BOOT and attempts < max_attempts:
            attempts += 1
            pick = rng.integers(len(YEARS), size=len(YEARS))
            fitted = _fit_on(R_MAT[pick], E_MAT[pick], I_MAT[pick], use_iod)
            if fitted.success and np.isfinite(fitted.x).all():
                collected.append(fitted.x)
        if len(collected) < N_BOOT:
            raise RuntimeError(
                f"Only {len(collected)} of {N_BOOT} bootstrap fits converged "
                f"after {attempts} attempts."
            )
        boot = np.asarray(collected[:N_BOOT])
        np.save(f, boot)
        np.save(success_file, np.ones(len(boot), dtype=bool))
    _MODEL_CACHE[use_iod] = dict(pt=pt, boot=boot, use_iod=use_iod)
    return _MODEL_CACHE[use_iod]


def bucket(R, ET, cap, Smax, Kc, theta, S0frac, dry_capacity_multiplier=1.5):
    N, T = R.shape
    S0 = S0frac * Smax
    S = np.full(N, S0)
    runoff, aet, rech = np.zeros(N), np.zeros(N), np.zeros(N)
    for t in range(T):
        saturation = np.clip(S / Smax, 0.0, 1.0)
        infiltration_capacity = cap * (
            1.0 + (dry_capacity_multiplier - 1.0) * (1.0 - saturation)
        )
        inf = np.minimum(R[:, t], infiltration_capacity)
        runoff += R[:, t] - inf
        S = S + inf
        stress = np.minimum(1.0, S / (theta * Smax))
        a = np.minimum(S, Kc * ET[:, t] * stress)
        S = S - a
        aet += a
        d = np.maximum(S - Smax, 0.0)
        S = S - d
        rech += d
    return runoff, aet, rech, S - S0


def _replace_background_exceedances(background, occurrence_days, pool, rng):
    cleaned = background.copy()
    replaced = (background > U_THR) & ~occurrence_days
    phase_rain = R_MAT[pool]
    for month in np.unique(JJAS_MONTHS):
        days = np.flatnonzero(JJAS_MONTHS == month)
        candidates = phase_rain[:, days]
        candidates = candidates[candidates <= U_THR]
        if candidates.size == 0:
            raise RuntimeError(
                f"No non-exceedance rainfall candidates for JJAS month {month}."
            )
        rows, local_days = np.nonzero(replaced[:, days])
        if rows.size:
            cleaned[rows, days[local_days]] = candidates[
                rng.integers(candidates.size, size=rows.size)
            ]
    return cleaned, replaced.sum(axis=1)


def simulate(N, pool, prow, use_iod, hp=None, tail="model", seed=SEED, antithetic=True, balanced=True):
    hp = {**HP0, **(hp or {})}
    assert N % 2 == 0
    rng = np.random.default_rng(seed)
    n = N // 2 if antithetic else N
    if balanced:
        idx = rng.permutation(np.resize(pool, n))
        occurrence_idx = rng.permutation(np.resize(pool, n))
        b = rng.permutation(np.resize(np.arange(len(prow)), n))
    else:
        idx = rng.choice(pool, n)
        occurrence_idx = rng.choice(pool, n)
        b = rng.integers(len(prow), size=n)
    Ud = rng.random((n, N_Y))
    if antithetic:
        idx, occurrence_idx, b, Ud = (
            np.r_[idx, idx],
            np.r_[occurrence_idx, occurrence_idx],
            np.r_[b, b],
            np.vstack([Ud, 1.0 - Ud]),
        )
    Ud = np.clip(Ud, 1e-12, 1.0)
    Ro, ET, E, I = R_MAT[idx], ET_MAT[idx] * hp["et_scale"], E_MAT[idx], I_MAT[idx]
    occurrence_days = R_MAT[occurrence_idx] > U_THR
    occurrence_counts = occurrence_days.sum(axis=1)
    if tail == "observed":
        Rs = Ro
        background_replacements = np.zeros(N, dtype=int)
    else:
        base_Ro = Ro[:n] if antithetic else Ro
        base_occurrences = occurrence_days[:n] if antithetic else occurrence_days
        clean_base, replacements = _replace_background_exceedances(
            base_Ro, base_occurrences, pool, rng
        )
        if antithetic:
            Rs = np.vstack((clean_base, clean_base))
            background_replacements = np.r_[replacements, replacements]
        else:
            Rs = clean_base
            background_replacements = replacements
    beta = prow[b]
    xi = beta[:, -1:]
    if tail == "neutral":
        eta = beta[:, :1] + 0.0 * Ro
    else:
        eta = beta[:, :1] + beta[:, 1:2] * E + (beta[:, 2:3] * I if use_iod else 0.0)
    sig = np.exp(eta)
    with np.errstate(all="ignore"):
        exc = np.where(np.abs(xi) < 1e-8, -sig * np.log(Ud), sig / xi * (Ud ** (-xi) - 1.0))
    if tail in ("model", "neutral"):
        Rs = np.where(occurrence_days, U_THR + exc, Rs)
    elif tail == "none":
        Rs = np.where(occurrence_days, U_THR, Rs)
    elif tail != "observed":
        raise ValueError(f"Unknown tail scenario: {tail}")
    runoff, aet, rech, dS = bucket(
        Rs, ET, hp["cap"], hp["Smax"], hp["Kc"], hp["theta"],
        hp["S0frac"], hp["dry_capacity_multiplier"],
    )
    rain = Rs.sum(axis=1)
    realized_counts = (Rs > U_THR).sum(axis=1)
    if tail in ("model", "neutral") and not np.array_equal(
        realized_counts, occurrence_counts
    ):
        raise RuntimeError("Simulated exceedance counts do not match the occurrence templates.")
    out = dict(rain=rain, runoff=runoff, aet=aet, recharge=rech, dS=dS,
               occurrence_counts=occurrence_counts,
               realized_occurrence_counts=realized_counts,
               background_exceedances_removed=background_replacements,
               closure=np.abs(rain - runoff - aet - rech - dS).max(), antithetic=antithetic)
    return out


def mean_se(x, antithetic):
    if antithetic:
        h = len(x) // 2
        p = (x[:h] + x[h:]) / 2
        return p.mean(), p.std(ddof=1) / np.sqrt(h)
    return x.mean(), x.std(ddof=1) / np.sqrt(len(x))


def summarise(out, q10=None):
    a = out["antithetic"]
    d = {}
    for k in ("rain", "runoff", "aet", "recharge"):
        d[k], d[k + "_se"] = mean_se(out[k], a)
        d[k + "_q25"], d[k + "_q75"] = np.percentile(out[k], [25, 75])
    d["runoff_share"], d["runoff_share_se"] = mean_se(100 * out["runoff"] / out["rain"], a)
    d["runoff_share_q25"], d["runoff_share_q75"] = np.percentile(
        100 * out["runoff"] / out["rain"], [25, 75]
    )
    if q10 is not None:
        d["p_low_recharge"], d["p_low_recharge_se"] = mean_se((out["recharge"] < q10).astype(float), a)
    return d


def benchmark_variance(pool, prow, use_iod, N=2000, repetitions=20):
    methods = {
        "plain": (False, False),
        "balanced": (False, True),
        "antithetic": (True, False),
        "balanced+antithetic": (True, True),
    }
    metrics = ("runoff", "recharge", "runoff_share")
    estimates = {
        method: {metric: [] for metric in metrics}
        for method in methods
    }

    for repetition in range(repetitions):
        for method, (antithetic, balanced) in methods.items():
            out = simulate(
                N,
                pool,
                prow,
                use_iod,
                seed=SEED + repetition,
                antithetic=antithetic,
                balanced=balanced,
            )
            estimates[method]["runoff"].append(out["runoff"].mean())
            estimates[method]["recharge"].append(out["recharge"].mean())
            estimates[method]["runoff_share"].append(
                (100 * out["runoff"] / out["rain"]).mean()
            )

    rows = []
    for metric in metrics:
        reference_sd = np.std(estimates["plain"][metric], ddof=1)
        for method in methods:
            replicate_sd = np.std(estimates[method][metric], ddof=1)
            variability_floor = 1e-12 * max(
                1.0, abs(np.mean(estimates[method][metric]))
            )
            if replicate_sd <= variability_floor:
                sd_reduction_factor = (
                    np.inf if reference_sd > variability_floor else np.nan
                )
            else:
                sd_reduction_factor = reference_sd / replicate_sd
            rows.append({
                "metric": metric,
                "method": method,
                "replicate_sd": replicate_sd,
                "sd_reduction_factor": sd_reduction_factor,
            })

    print(
        f"\nVARIANCE-REDUCTION BENCHMARK "
        f"(N={N}, repetitions={repetitions}; All seasons)"
    )
    print(
        "Factors above 1 indicate lower repeat-to-repeat variability than "
        "plain sampling."
    )
    print(pd.DataFrame(rows).round(3).to_string(index=False))


def main(benchmark_only=False):
    os.makedirs("CSVs", exist_ok=True)
    os.makedirs("Plots", exist_ok=True)
    n_drop = _df["year"].nunique() - len(YEARS)
    print(f"seasons used: {len(YEARS)} ({YEARS[0]}-{YEARS[-1]})" + (f"; dropped {n_drop} incomplete" if n_drop else ""))
    print(f"mean JJAS rain {R_MAT.sum(1).mean():.0f} mm, mean JJAS ET0 {ET_MAT.sum(1).mean():.0f} mm; "
          f"seasons by regime: " + ", ".join(f"{k} {len(v)}" for k, v in POOLS.items() if k != "All"))
    mdl = get_model()
    pt, boot, use_iod = mdl["pt"], mdl["boot"], mdl["use_iod"]
    names = ["b0", "b_ONI"] + (["b_IOD"] if use_iod else []) + ["xi"]
    print("\ntail model:", "ONI + IOD" if use_iod else "ONI only")
    print(pd.DataFrame({"point": pt, "boot_mean": boot.mean(0), "boot_lo": np.percentile(boot, 2.5, 0),
                        "boot_hi": np.percentile(boot, 97.5, 0)}, index=names).round(3).to_string())

    if benchmark_only:
        benchmark_variance(POOLS["All"], boot, use_iod)
        return

    ro, ae, rc, ds = bucket(
        R_MAT, ET_MAT,
        **{k: HP0[k] for k in (
            "cap", "Smax", "Kc", "theta", "S0frac",
            "dry_capacity_multiplier",
        )},
    )
    rain_obs = R_MAT.sum(1)
    print(f"\nHISTORICAL CHECK (bucket on the {len(YEARS)} observed seasons): rain {rain_obs.mean():.0f}, runoff {ro.mean():.0f} "
          f"({100 * ro.sum() / rain_obs.sum():.1f}%), AET {ae.mean():.0f}, potential recharge {rc.mean():.0f} mm")

    N = 20000
    base = simulate(N, POOLS["All"], boot, use_iod)
    q10 = np.percentile(base["recharge"], 10)
    print(f"water-balance closure error (max over seasons): {base['closure']:.2e} mm   (should be ~0)")
    rows, store = [], {}
    for reg, pool in POOLS.items():
        out = simulate(N, pool, boot, use_iod)
        store[reg] = out
        s = summarise(out, q10)
        rows.append(dict(regime=reg, mean_heavy_days=out["occurrence_counts"].mean(),
                         background_exceedances_removed=out["background_exceedances_removed"].mean(),
                         rain=s["rain"], runoff=s["runoff"], runoff_share=s["runoff_share"],
                         rain_mc_se=s["rain_se"], rain_q25=s["rain_q25"], rain_q75=s["rain_q75"],
                         runoff_mc_se=s["runoff_se"], runoff_q25=s["runoff_q25"], runoff_q75=s["runoff_q75"],
                         runoff_share_mc_se=s["runoff_share_se"],
                         runoff_share_q25=s["runoff_share_q25"], runoff_share_q75=s["runoff_share_q75"],
                         aet=s["aet"], aet_mc_se=s["aet_se"], aet_q25=s["aet_q25"], aet_q75=s["aet_q75"],
                         recharge=s["recharge"], recharge_mc_se=s["recharge_se"],
                         recharge_q25=s["recharge_q25"], recharge_q75=s["recharge_q75"],
                         p_low_recharge=100 * s["p_low_recharge"]))
    res = pd.DataFrame(rows)
    res.to_csv("CSVs/MC_results.csv", index=False)
    print(f"\nSIMULATED SEASONS by template regime (N={N}, antithetic; 'low recharge' = below the {q10:.0f} mm "
          f"10th percentile of all seasons)")
    print(res.round(2).to_string(index=False))
    print("\nNOTE: 'recharge' = water draining below the root zone = an UPPER BOUND on aquifer recharge "
          "(no lateral/interflow loss, no pumping). Quote differences between regimes, not absolute values.")
    print("NOTE: heavy-day counts and dates are sampled from an independent historical season "
          "within each ENSO regime; exceedance amounts are drawn separately from the GPD.")

    print("\nTAIL ATTRIBUTION (same random numbers in every row)")
    ab = []
    for reg, pool in POOLS.items():
        o = {m: simulate(N, pool, boot, use_iod, tail=m) for m in ("model", "none", "neutral")}
        ab.append(dict(regime=reg,
                       runoff_model=o["model"]["runoff"].mean(),
                       runoff_tail_removed=o["none"]["runoff"].mean(),
                       runoff_tail_at_neutral=o["neutral"]["runoff"].mean(),
                       recharge_model=o["model"]["recharge"].mean(),
                       recharge_tail_removed=o["none"]["recharge"].mean()))
    ab = pd.DataFrame(ab)
    ab["tail_adds_runoff"] = ab["runoff_model"] - ab["runoff_tail_removed"]
    ab["ENSO_IOD_effect_on_tail"] = ab["runoff_model"] - ab["runoff_tail_at_neutral"]
    print(ab.round(1).to_string(index=False))
    print(
        "NOTE: infiltration capacity varies with antecedent root-zone storage; "
        "the dry-state multiplier is a scenario assumption, not a local calibration."
    )
    print("tail_adds_runoff = runoff caused by heavy-day amounts above u; ENSO_IOD_effect_on_tail = extra runoff "
          "because the tail is wetter than it would be at ONI=IOD=0.")

    fig, ax = plt.subplots(1, 3, figsize=(15, 5))
    regs = list(POOLS)
    ax[0].boxplot([store[r]["runoff"] for r in regs], showfliers=False)
    ax[0].set_xticklabels(regs)
    ax[0].set(title="Seasonal runoff by template regime", ylabel="mm per JJAS season")
    ax[1].boxplot([store[r]["recharge"] for r in regs], showfliers=False)
    ax[1].set_xticklabels(regs)
    ax[1].set(title="Seasonal potential recharge (upper bound)", ylabel="mm per JJAS season")
    width, positions = 0.27, np.arange(len(regs))
    ax[2].bar(positions - width, ab["runoff_tail_removed"], width, label="Tail removed")
    ax[2].bar(positions, ab["runoff_tail_at_neutral"], width, label="Tail at neutral ONI/IOD")
    ax[2].bar(positions + width, ab["runoff_model"], width, label="Full model")
    ax[2].set_xticks(positions)
    ax[2].set_xticklabels(regs)
    ax[2].set(title="Tail effect on mean runoff", ylabel="mm per season")
    ax[2].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("Plots/MonteCarlo.png", dpi=130, bbox_inches="tight")
    print("\nSaved Plots/MonteCarlo.png and CSVs/MC_results.csv")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="compare run-to-run estimator variability for sampling strategies",
    )
    args = parser.parse_args()
    main(benchmark_only=args.benchmark)
