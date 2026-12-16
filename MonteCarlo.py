import os, sys
sys.dont_write_bytecode = True
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import Robustness as RB

U_THR, N_Y, SEED, N_BOOT = RB.U0, RB.N_Y, 0, 300
ET_FILE, IOD_FILE = "Data/MlrET0.csv", "Data/IodDmiData.csv"

HP0 = dict(cap=50.0, Smax=100.0, Kc=0.8, theta=0.5, S0frac=0.3, et_scale=1.0)

if not os.path.exists(ET_FILE):
    sys.exit(f"{ET_FILE} not found. Run  python Fetch.py  first (it downloads evapotranspiration).")
_et = pd.read_csv(ET_FILE, parse_dates=["date"])[["date", "et0_mm"]]
_df = RB.jjas.merge(_et, on="date", how="left").sort_values("date").reset_index(drop=True)
HAS_IOD = os.path.exists(IOD_FILE)
if HAS_IOD:
    _d = pd.read_csv(IOD_FILE)
    _t = pd.to_datetime(dict(year=_d["year"], month=_d["month"], day=15))
    _df["iod"] = np.interp(_df["date"].astype("int64"), _t.astype("int64"), _d["dmi"])
else:
    _df["iod"] = 0.0

YEARS, _r, _e, _i, _x = [], [], [], [], []
for _yr, _g in _df.groupby("year"):
    if len(_g) == N_Y and _g["et0_mm"].notna().all():
        YEARS.append(_yr)
        _r.append(_g["precip_mm"].to_numpy()); _x.append(_g["et0_mm"].to_numpy())
        _e.append(_g["oni"].to_numpy());       _i.append(_g["iod"].to_numpy())
R_MAT, ET_MAT, E_MAT, I_MAT = map(np.vstack, (_r, _x, _e, _i))
SEAS_ONI = E_MAT.mean(axis=1)
POOLS = {"All": np.arange(len(YEARS)),
         "La Niña": np.where(SEAS_ONI <= -0.5)[0],
         "Neutral": np.where(np.abs(SEAS_ONI) < 0.5)[0],
         "El Niño": np.where(SEAS_ONI >= 0.5)[0]}


def _fit_on(R, E, I, use_iod):
    exceedances = R > U_THR
    y = R[exceedances] - U_THR
    columns = [np.ones_like(y), E[exceedances]]
    if use_iod:
        columns.append(I[exceedances])
    X = np.column_stack(columns)
    return RB.fit_design(y, X).x


_MODEL_CACHE = {}


def get_model(use_iod=None):
    use_iod = HAS_IOD if use_iod is None else (use_iod and HAS_IOD)
    if use_iod in _MODEL_CACHE:
        return _MODEL_CACHE[use_iod]
    pt = _fit_on(R_MAT, E_MAT, I_MAT, use_iod)
    f = f"Data/boot_{'M3' if use_iod else 'M1'}_{N_BOOT}.npy"
    if os.path.exists(f):
        boot = np.load(f)
    else:
        print(f"fitting {N_BOOT} bootstrap parameter sets ({'ONI+IOD' if use_iod else 'ONI only'}) ... (cached in {f})")
        rng = np.random.default_rng(SEED)
        boot = []
        for _ in range(N_BOOT):
            pick = rng.integers(len(YEARS), size=len(YEARS))
            boot.append(_fit_on(R_MAT[pick], E_MAT[pick], I_MAT[pick], use_iod))
        boot = np.array(boot)
        np.save(f, boot)
    _MODEL_CACHE[use_iod] = dict(pt=pt, boot=boot, use_iod=use_iod)
    return _MODEL_CACHE[use_iod]


def bucket(R, ET, cap, Smax, Kc, theta, S0frac):
    N, T = R.shape
    S0 = S0frac * Smax
    S = np.full(N, S0)
    runoff, aet, rech = np.zeros(N), np.zeros(N), np.zeros(N)
    for t in range(T):
        inf = np.minimum(R[:, t], cap)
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


def simulate(N, pool, prow, use_iod, hp=None, tail="model", seed=SEED, antithetic=True, balanced=True):
    hp = {**HP0, **(hp or {})}
    assert N % 2 == 0
    rng = np.random.default_rng(seed)
    n = N // 2 if antithetic else N
    if balanced:   # stratified: every template season / parameter set is used (almost) equally often
        idx = rng.permutation(np.resize(pool, n))
        b = rng.permutation(np.resize(np.arange(len(prow)), n))
    else:
        idx = rng.choice(pool, n)
        b = rng.integers(len(prow), size=n)
    Ud = rng.random((n, N_Y))
    if antithetic:
        idx, b, Ud = np.r_[idx, idx], np.r_[b, b], np.vstack([Ud, 1.0 - Ud])
    Ud = np.clip(Ud, 1e-12, 1.0)
    Ro, ET, E, I = R_MAT[idx], ET_MAT[idx] * hp["et_scale"], E_MAT[idx], I_MAT[idx]
    beta = prow[b]
    xi = beta[:, -1:]
    if tail == "neutral":
        eta = beta[:, :1] + 0.0 * Ro
    else:
        eta = beta[:, :1] + beta[:, 1:2] * E + (beta[:, 2:3] * I if use_iod else 0.0)
    sig = np.exp(eta)
    with np.errstate(all="ignore"):
        exc = np.where(np.abs(xi) < 1e-8, -sig * np.log(Ud), sig / xi * (Ud ** (-xi) - 1.0))
    heavy = Ro > U_THR
    if tail in ("model", "neutral"):
        Rs = np.where(heavy, U_THR + exc, Ro)
    elif tail == "none":
        Rs = np.where(heavy, U_THR, Ro)
    else:
        Rs = Ro
    runoff, aet, rech, dS = bucket(Rs, ET, hp["cap"], hp["Smax"], hp["Kc"], hp["theta"], hp["S0frac"])
    rain = Rs.sum(axis=1)
    out = dict(rain=rain, runoff=runoff, aet=aet, recharge=rech, dS=dS,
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
    d["runoff_share"], d["runoff_share_se"] = mean_se(100 * out["runoff"] / out["rain"], a)
    if q10 is not None:
        d["p_low_recharge"], d["p_low_recharge_se"] = mean_se((out["recharge"] < q10).astype(float), a)
    return d


def main():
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

    ro, ae, rc, ds = bucket(R_MAT, ET_MAT, **{k: HP0[k] for k in ("cap", "Smax", "Kc", "theta", "S0frac")})
    rain_obs = R_MAT.sum(1)
    print(f"\nHISTORICAL CHECK (bucket on the 46 observed seasons): rain {rain_obs.mean():.0f}, runoff {ro.mean():.0f} "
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
        rows.append(dict(regime=reg, rain=s["rain"], runoff=s["runoff"], runoff_share=s["runoff_share"],
                         aet=s["aet"], recharge=s["recharge"], recharge_se=s["recharge_se"],
                         p_low_recharge=100 * s["p_low_recharge"]))
    res = pd.DataFrame(rows)
    res.to_csv("CSVs/MC_results.csv", index=False)
    print(f"\nSIMULATED SEASONS by template regime (N={N}, antithetic; 'low recharge' = below the {q10:.0f} mm "
          f"10th percentile of all seasons)")
    print(res.round(2).to_string(index=False))
    print("\nNOTE: 'recharge' = water draining below the root zone = an UPPER BOUND on aquifer recharge "
          "(no lateral/interflow loss, no pumping). Quote differences between regimes, not absolute values.")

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
    if HP0["cap"] <= U_THR:
        print(f"NOTE: recharge is identical with and without the tail because the infiltration cap ({HP0['cap']:.0f} mm/day) "
              f"is below u = {U_THR:.0f} mm: every heavy day infiltrates exactly the cap, whatever its size. In this "
              f"Tier-1 model the tail can change RUNOFF but not RECHARGE (unless cap > u, or with an hourly capacity).")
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
    if len(sys.argv) > 1:
        sys.exit("Run the separate parameter analysis with: python Sensitivity.py")
    main()
