import sys
sys.dont_write_bytecode = True
import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from functools import partial
from scipy.optimize import minimize
from scipy.stats import chi2, spearmanr
from scipy.special import expit
import Robustness as RB
os.makedirs("CSVs", exist_ok=True)
os.makedirs("Plots", exist_ok=True)

U, N_Y, SEED, B_LOGIT, B_RETURN = RB.U0, RB.N_Y, 0, 300, 1000
jj = RB.jjas.sort_values("date").reset_index(drop=True)
R, E, Y = jj["precip_mm"].to_numpy(), jj["oni"].to_numpy(), jj["year"].to_numpy()
years = np.unique(Y)

# ---------- IOD (optional) ----------
IOD = None
if os.path.exists("Data/IodDmiData.csv"):
    d = pd.read_csv("Data/IodDmiData.csv")
    t = pd.to_datetime(dict(year=d["year"], month=d["month"], day=15))      # monthly value placed mid-month
    IOD = np.interp(
        jj["date"].astype("datetime64[ns]").astype("int64"),
        t.astype("datetime64[ns]").astype("int64"),
        d["dmi"],
    )
else:
    print("NOTE: Data/IodDmiData.csv not found -> IOD parts skipped (columns needed: year, month, dmi)")


# =====================================================================
# A.  Block maxima + GEV  (one number per year: the wettest JJAS day)
# =====================================================================
def gev_nll(p, x, e, use_cov):
    if use_cov:
        m0, m1, ls, xi = p
    else:
        m0, ls, xi = p
        m1 = 0.0
    s = np.exp(ls)
    z = (x - (m0 + m1 * e)) / s
    if abs(xi) < 1e-8:
        return np.sum(ls + z + np.exp(-z))
    t = 1 + xi * z
    if np.any(t <= 0):
        return 1e12
    return np.sum(ls + (1 + 1 / xi) * np.log(t) + t ** (-1 / xi))


def gev_fit(x, e, use_cov):
    s0 = x.std() * np.sqrt(6) / np.pi
    m0 = x.mean() - 0.5772 * s0
    x0 = [m0, 0.0, np.log(s0), 0.05] if use_cov else [m0, np.log(s0), 0.05]
    first = minimize(
        gev_nll,
        x0,
        args=(x, e, use_cov),
        method="Nelder-Mead",
        options=dict(maxiter=20000, xatol=1e-8, fatol=1e-10),
    )
    candidates = [first]
    if np.isfinite(first.x).all():
        candidates.append(
            minimize(gev_nll, first.x, args=(x, e, use_cov), method="BFGS")
        )
    successful = [
        result for result in candidates
        if result.success and np.isfinite(result.fun) and np.isfinite(result.x).all()
    ]
    finite = [
        result for result in candidates
        if np.isfinite(result.fun) and np.isfinite(result.x).all()
    ]
    if successful or finite:
        return min(successful or finite, key=lambda result: result.fun)
    raise RuntimeError("Both GEV optimizer attempts returned non-finite results.")


def gev_rl(T, mu, s, xi):
    yT = -np.log(1 - 1 / np.asarray(T, float))
    return mu - s * np.log(yT) if abs(xi) < 1e-8 else mu + s / xi * (yT ** (-xi) - 1)


ann = jj.groupby("year").agg(mx=("precip_mm", "max"), oni=("oni", "mean"))
xm, em = ann["mx"].to_numpy(), ann["oni"].to_numpy()
g0, g1 = gev_fit(xm, em, False), gev_fit(xm, em, True)
if any(
    not result.success or not np.isfinite(result.x).all()
    for result in (g0, g1)
):
    raise RuntimeError("A full-record GEV fit did not converge.")
D_gev = 2 * (g0.fun - g1.fun)
print("\n=== A. BLOCK MAXIMA / GEV  (n = %d annual maxima) ===" % len(xm))
print(
    "Observed JJAS-mean ONI range: "
    f"{ann['oni'].min():.2f} to {ann['oni'].max():.2f}"
)
print(f"stationary GEV : mu={g0.x[0]:.1f}  sigma={np.exp(g0.x[1]):.1f}  xi={g0.x[2]:.3f}   NLL={g0.fun:.2f}")
print(f"mu = m0 + m1*ONI: m0={g1.x[0]:.1f}  m1={g1.x[1]:.2f}  sigma={np.exp(g1.x[2]):.1f}  xi={g1.x[3]:.3f}   NLL={g1.fun:.2f}")
print(f"LRT for the ONI effect on the GEV location: D={D_gev:.2f}, p={chi2.sf(D_gev, 1):.4f}   (only {len(xm)} points!)")

# POT (the existing model) fitted here so both can be compared on one plot
mask = R > U
y_exc, E_exc, zeta = R[mask] - U, E[mask], mask.mean()
pot = RB.fit(y_exc, E_exc, True)
if not pot.success or not np.isfinite(pot.x).all():
    raise RuntimeError("The full-record POT fit in Extended.py did not converge.")
b0, b1, xi_pot = pot.x
Ts = np.geomspace(2, 100, 60)
rows = []
for e0 in (0.0, 1.5):
    gev_curve = gev_rl(Ts, g1.x[0] + g1.x[1] * e0, np.exp(g1.x[2]), g1.x[3])
    pot_curve = RB.return_level(Ts, np.exp(b0 + b1 * e0), xi_pot, U, zeta)
    for T, a, b in zip(Ts, gev_curve, pot_curve):
        rows.append(dict(ONI=e0, T=T, GEV=a, POT=b))
cmp_df = pd.DataFrame(rows)
cmp_df.to_csv("CSVs/gev_vs_pot.csv", index=False)
for e0 in (0.0, 1.5):
    r100 = cmp_df[(cmp_df.ONI == e0)].iloc[(cmp_df[cmp_df.ONI == e0]["T"] - 100).abs().argmin()]
    print(f"100-year level at ONI={e0:+.1f}:  GEV {r100.GEV:6.1f} mm   POT {r100.POT:6.1f} mm")

daily_by_year = {
    int(year): group for year, group in jj.groupby("year", sort=True)
}
rng_return = np.random.default_rng(SEED)
pot_boot_curves, gev_boot_curves = [], []
for _ in range(B_RETURN):
    sampled_years = rng_return.choice(years, size=len(years), replace=True)
    sample = pd.concat(
        [daily_by_year[int(year)] for year in sampled_years],
        ignore_index=True,
    )
    sample_rain = sample["precip_mm"].to_numpy()
    sample_oni = sample["oni"].to_numpy()
    sample_exceedances = sample_rain > U
    if sample_exceedances.sum() < 5:
        continue

    sample_pot = RB.fit(
        sample_rain[sample_exceedances] - U,
        sample_oni[sample_exceedances],
        True,
    )
    sample_ann = np.array([
        [ann.loc[year, "mx"], ann.loc[year, "oni"]]
        for year in sampled_years
    ])
    sample_gev = gev_fit(sample_ann[:, 0], sample_ann[:, 1], True)
    if (
        not sample_pot.success
        or not sample_gev.success
        or not np.isfinite(sample_pot.x).all()
        or not np.isfinite(sample_gev.x).all()
    ):
        continue

    pot_params = sample_pot.x
    gev_params = sample_gev.x
    pot_curve = RB.return_level(
        Ts,
        np.exp(pot_params[0] + 1.5 * pot_params[1]),
        pot_params[2],
        U,
        sample_exceedances.mean(),
    )
    gev_curve = gev_rl(
        Ts,
        gev_params[0] + 1.5 * gev_params[1],
        np.exp(gev_params[2]),
        gev_params[3],
    )
    if np.isfinite(pot_curve).all() and np.isfinite(gev_curve).all():
        pot_boot_curves.append(pot_curve)
        gev_boot_curves.append(gev_curve)

if len(pot_boot_curves) < 800:
    raise RuntimeError(
        f"Only {len(pot_boot_curves)} of {B_RETURN} return-level bootstrap fits were valid."
    )
pot_boot_curves = np.asarray(pot_boot_curves)
gev_boot_curves = np.asarray(gev_boot_curves)
print(
    f"Valid converged paired return-level bootstrap fits: "
    f"{len(pot_boot_curves)} of {B_RETURN}"
)
high_oni = cmp_df[cmp_df["ONI"] == 1.5].sort_values("T")
uncertainty = pd.DataFrame({
    "ONI": 1.5,
    "valid_bootstrap_fits": len(pot_boot_curves),
    "return_period_years": Ts,
    "POT_mm_day": high_oni["POT"].to_numpy(),
    "POT_low_95_mm_day": np.percentile(pot_boot_curves, 2.5, axis=0),
    "POT_high_95_mm_day": np.percentile(pot_boot_curves, 97.5, axis=0),
    "GEV_mm_day": high_oni["GEV"].to_numpy(),
    "GEV_low_95_mm_day": np.percentile(gev_boot_curves, 2.5, axis=0),
    "GEV_high_95_mm_day": np.percentile(gev_boot_curves, 97.5, axis=0),
})
uncertainty.to_csv("CSVs/gev_vs_pot_uncertainty.csv", index=False)
r100_uncertainty = uncertainty.iloc[
    np.abs(uncertainty["return_period_years"] - 100.0).argmin()
]
print(
    f"At ONI=+1.5, 100-year year-bootstrap intervals: "
    f"POT [{r100_uncertainty.POT_low_95_mm_day:.1f}, "
    f"{r100_uncertainty.POT_high_95_mm_day:.1f}] mm/day; "
    f"GEV [{r100_uncertainty.GEV_low_95_mm_day:.1f}, "
    f"{r100_uncertainty.GEV_high_95_mm_day:.1f}] mm/day "
    f"({len(pot_boot_curves)} valid resamples)."
)


iod_tab = None
if IOD is not None:
    I_exc = IOD[mask]
    one = np.ones_like(y_exc)
    designs = {"M0: none": np.c_[one], "M1: ONI": np.c_[one, E_exc],
               "M2: IOD": np.c_[one, I_exc], "M3: ONI + IOD": np.c_[one, E_exc, I_exc]}
    fits, rws = {}, []
    for name, X in designs.items():
        r = RB.fit_design(y_exc, X)
        k = X.shape[1] + 1
        H = RB.hessian(partial(RB.nll_design, y=y_exc, X=X), r.x, eps=1e-4)
        try:
            se = np.sqrt(np.diag(np.linalg.inv(H)))
        except np.linalg.LinAlgError:
            se = np.full(len(r.x), np.nan)
        fits[name] = r
        rws.append(dict(model=name, k=k, NLL=r.fun, AIC=2 * k + 2 * r.fun, BIC=k * np.log(len(y_exc)) + 2 * r.fun,
                        coef=np.round(r.x, 3).tolist(), se=np.round(se, 3).tolist()))
    iod_tab = pd.DataFrame(rws)
    iod_tab["dAIC"] = iod_tab["AIC"] - iod_tab["AIC"].min()
    iod_tab.to_csv("CSVs/iod_models.csv", index=False)
    print("\n=== B. IOD IN THE GPD SCALE  (coef order: b0, [b_ONI], [b_IOD], xi) ===")
    print(iod_tab[["model", "k", "NLL", "AIC", "dAIC", "BIC", "coef", "se"]].round(2).to_string(index=False))
    for a, b, lab in [("M1: ONI", "M3: ONI + IOD", "does IOD add to ONI?"),
                      ("M2: IOD", "M3: ONI + IOD", "does ONI add to IOD?")]:
        D = 2 * (fits[a].fun - fits[b].fun)
        print(f"LRT {lab:22s} D={D:6.2f}  p={chi2.sf(D, 1):.4f}")
    pearson_exceedance = np.corrcoef(E_exc, I_exc)[0, 1]
    spearman_exceedance = spearmanr(E_exc, I_exc).statistic
    print(
        f"ONI-IOD correlation on exceedance days: Pearson r={pearson_exceedance:.2f}, "
        f"Spearman rho={spearman_exceedance:.2f}"
    )
    correlations = pd.DataFrame([
        {
            "sample": "all JJAS days",
            "pearson_r": np.corrcoef(E, IOD)[0, 1],
            "spearman_rho": spearmanr(E, IOD).statistic,
        },
        {
            "sample": "POT exceedance days",
            "pearson_r": pearson_exceedance,
            "spearman_rho": spearman_exceedance,
        },
    ])
    correlations.to_csv("CSVs/oni_iod_correlation.csv", index=False)

    def blocked_cv_scores():
        exceedance_years = Y[mask]
        unique_years = np.sort(np.unique(Y))
        first_test_year_index = max(10, len(unique_years) // 3)
        test_blocks = np.array_split(unique_years[first_test_year_index:], 5)
        designs = {
            "ONI": np.c_[np.ones_like(E_exc), E_exc],
            "ONI + IOD": np.c_[np.ones_like(E_exc), E_exc, I_exc],
        }
        rows = []
        for fold, test_years in enumerate(test_blocks, start=1):
            if len(test_years) == 0:
                continue
            test = np.isin(exceedance_years, test_years)
            train = exceedance_years < test_years[0]
            if train.sum() <= 4 or test.sum() == 0:
                raise ValueError(
                    f"Insufficient exceedances for blocked CV fold {fold}."
                )
            for name, design in designs.items():
                fitted = RB.fit_design(y_exc[train], design[train])
                if not fitted.success or not np.isfinite(fitted.x).all():
                    raise RuntimeError(
                        f"Non-converged {name} fit in blocked CV fold {fold}."
                    )
                test_nll = RB.nll_design(
                    fitted.x, y_exc[test], design[test]
                )
                if not np.isfinite(test_nll):
                    raise RuntimeError(
                        f"Non-finite held-out likelihood for {name}, fold {fold}."
                    )
                rows.append({
                    "fold": fold,
                    "model": name,
                    "train_years": int(np.count_nonzero(
                        unique_years < test_years[0]
                    )),
                    "train_exceedances": int(train.sum()),
                    "test_year_start": int(test_years[0]),
                    "test_year_end": int(test_years[-1]),
                    "test_exceedances": int(test.sum()),
                    "mean_test_nll_per_exceedance": test_nll / test.sum(),
                })
        return pd.DataFrame(rows)

    cv_scores = blocked_cv_scores()
    cv_scores.to_csv("CSVs/iod_blocked_cv.csv", index=False)
    cv_summary = pd.DataFrame([
        {
            "model": model,
            "test_exceedances": int(group["test_exceedances"].sum()),
            "weighted_test_nll_per_exceedance": np.average(
                group["mean_test_nll_per_exceedance"],
                weights=group["test_exceedances"],
            ),
        }
        for model, group in cv_scores.groupby("model")
    ])
    cv_summary.to_csv("CSVs/iod_blocked_cv_summary.csv", index=False)
    print("\nChronological blocked-CV held-out NLL per exceedance (lower is better):")
    print(cv_summary.round(3).to_string(index=False))
    fig, ax = plt.subplots(figsize=(7, 4))
    for model, group in cv_scores.groupby("model"):
        ax.plot(
            group["fold"],
            group["mean_test_nll_per_exceedance"],
            marker="o",
            label=model,
        )
    ax.set(
        title="Expanding year-block CV for GPD covariates",
        xlabel="Chronological test fold",
        ylabel="Held-out NLL per exceedance (lower is better)",
    )
    ax.legend()
    fig.tight_layout()
    fig.savefig("Plots/IODBlockedCV.png", dpi=130, bbox_inches="tight")
    plt.close(fig)


# =====================================================================
# C.  Logistic regression for the exceedance rate:  logit P(R>u) = a0 + a1*ONI (+ a2*IOD)
# =====================================================================
def logit_nll(a, X, d):
    eta = X @ a
    return np.sum(np.logaddexp(0, eta) - d * eta)


def logit_fit(X, d):
    a0 = np.r_[np.log(d.mean() / (1 - d.mean())), np.zeros(X.shape[1] - 1)]
    return minimize(logit_nll, a0, args=(X, d), method="BFGS")


d_all = (R > U).astype(float)
Xl = np.c_[np.ones_like(E), E] if IOD is None else np.c_[np.ones_like(E), E, IOD]
names = ["a0", "a_ONI"] + ([] if IOD is None else ["a_IOD"])
lg = logit_fit(Xl, d_all)
lg_null = logit_fit(Xl[:, :1], d_all)
D_lg = 2 * (lg_null.fun - lg.fun)

rng = np.random.default_rng(SEED)
idx_by_year = {yr: np.where(Y == yr)[0] for yr in years}
boot_a = []
for _ in range(B_LOGIT):
    pick = rng.choice(years, size=len(years), replace=True)
    ii = np.concatenate([idx_by_year[yr] for yr in pick])
    boot_a.append(logit_fit(Xl[ii], d_all[ii]).x)
boot_a = np.array(boot_a)
print("\n=== C. LOGISTIC MODEL FOR THE EXCEEDANCE RATE ===")
print("daily data; the 'naive' LRT assumes independent days, the bootstrap resamples whole years")
tab = pd.DataFrame(dict(param=names, estimate=lg.x, boot_se=boot_a.std(axis=0),
                        boot_lo=np.percentile(boot_a, 2.5, axis=0), boot_hi=np.percentile(boot_a, 97.5, axis=0)))
tab["boot_z"] = tab["estimate"] / tab["boot_se"]
tab.to_csv("CSVs/zeta_logistic.csv", index=False)
print(tab.round(3).to_string(index=False))
print(f"naive LRT (all coefficients vs intercept only): D={D_lg:.2f}, df={Xl.shape[1] - 1}, p={chi2.sf(D_lg, Xl.shape[1] - 1):.4f}")
for e0 in (-1.0, 0.0, 1.5):
    pe = expit(lg.x[0] + lg.x[1] * e0 + (0 if IOD is None else lg.x[2] * IOD.mean()))
    print(f"expected exceedance days per JJAS season at ONI={e0:+.1f}: {N_Y * pe:5.2f}   (pooled value: {N_Y * zeta:.2f})")


# =====================================================================
# D.  Declustering (runs method): exceedances separated by fewer than r days below u share a cluster
# =====================================================================
def decluster(R, Y, u, r):
    keep, best, gap, prev = [], None, r, None
    for i in range(len(R)):
        if Y[i] != prev:                               # new season closes any open cluster
            if best is not None:
                keep.append(best)
            best, gap, prev = None, r, Y[i]
        if R[i] > u:
            if best is None or gap >= r:
                if best is not None:
                    keep.append(best)
                best = i
            elif R[i] > R[best]:
                best = i
            gap = 0
        else:
            gap += 1
    if best is not None:
        keep.append(best)
    return np.array(keep)


rows = []
n_all = int(mask.sum())
for r_ in (0, 1, 2, 3, 5):
    ii = decluster(R, Y, U, r_)
    yy, ee = R[ii] - U, E[ii]
    X = np.c_[np.ones_like(yy), ee]
    f1 = RB.fit_design(yy, X)
    f0 = RB.fit_design(yy, X[:, :1])
    if (
        not f1.success
        or not f0.success
        or not np.isfinite(f1.x).all()
        or not np.isfinite(f0.x).all()
    ):
        raise RuntimeError(f"Non-converged declustered POT fit for r={r_}.")
    cluster_rate = len(ii) / len(R)
    H = RB.hessian(partial(RB.nll_design, y=yy, X=X), f1.x, eps=1e-4)
    try:
        se = np.sqrt(np.diag(np.linalg.inv(H)))
    except np.linalg.LinAlgError:
        se = np.full(3, np.nan)
    D = 2 * (f0.fun - f1.fun)
    rows.append(dict(
        r=r_,
        n_clusters=len(ii),
        theta=len(ii) / n_all,
        cluster_rate=cluster_rate,
        b1=f1.x[1],
        se_b1=se[1],
        xi=f1.x[2],
        se_xi=se[2],
        p_lrt=chi2.sf(D, 1),
        rl100_neutral=RB.return_level(
            100, np.exp(f1.x[0]), f1.x[2], U, cluster_rate
        ),
        rl100_elnino=RB.return_level(
            100, np.exp(f1.x[0] + 1.5 * f1.x[1]), f1.x[2], U, cluster_rate
        ),
    ))
dc = pd.DataFrame(rows)
dc.to_csv("CSVs/decluster_sensitivity.csv", index=False)
print("\n=== D. DECLUSTERING SENSITIVITY  (r = 0 means no declustering) ===")
print("theta = clusters / exceedances (1 = independent days; smaller = more clustering)")
print(dc.round(3).to_string(index=False))


# =====================================================================
# Plots
# =====================================================================
fig, ax = plt.subplots(3, 2, figsize=(12, 13))

a = ax[0, 0]
for e0, col in [(0.0, "C0"), (1.5, "C1")]:
    s = cmp_df[cmp_df.ONI == e0]
    a.plot(s["T"], s["GEV"], "-", color=col, label=f"GEV (block maxima), ONI={e0:+.1f}")
    a.plot(s["T"], s["POT"], "--", color=col, label=f"POT / GPD, ONI={e0:+.1f}")
    if e0 == 1.5:
        a.fill_between(
            uncertainty["return_period_years"],
            uncertainty["GEV_low_95_mm_day"],
            uncertainty["GEV_high_95_mm_day"],
            color="C1",
            alpha=0.12,
            label="GEV 95% year-bootstrap band, ONI=+1.5",
        )
        a.fill_between(
            uncertainty["return_period_years"],
            uncertainty["POT_low_95_mm_day"],
            uncertainty["POT_high_95_mm_day"],
            color="C3",
            alpha=0.12,
            label="POT 95% year-bootstrap band, ONI=+1.5",
        )
srt = np.sort(xm)[::-1]
a.plot((len(srt) + 1) / np.arange(1, len(srt) + 1), srt, "k.", label="annual maxima (pooled)")
a.set(xscale="log", title="A. Return levels: block maxima vs peaks over threshold",
      xlabel="return period (years)", ylabel="mm/day")
a.legend(fontsize=7)

a = ax[0, 1]
a.scatter(em, xm, c="k", s=14)
eg = np.linspace(em.min(), em.max(), 50)
a.plot(eg, g1.x[0] + g1.x[1] * eg, "r-", label="fitted GEV location mu(ONI)")
a.axhline(g0.x[0], color="grey", ls="--", label="stationary location")
a.set(title="A2. Annual maximum vs JJAS-mean ONI", xlabel="JJAS-mean ONI", ylabel="annual max (mm/day)")
a.legend(fontsize=8)

a = ax[1, 0]
if iod_tab is not None:
    a.bar(iod_tab["model"], iod_tab["dAIC"], color="#6baed6")
    a.set(title="B. GPD scale models: AIC above the best (lower = better)", ylabel="delta AIC")
    a.tick_params(axis="x", labelsize=8)
else:
    a.text(0.5, 0.5, "IOD file not found", ha="center"); a.set_axis_off()

a = ax[1, 1]
Eg = np.linspace(E.min(), E.max(), 60)
iod_mean = 0 if IOD is None else IOD.mean()
def curve(av):
    return N_Y * expit(av[0] + av[1] * Eg + (0 if IOD is None else av[2] * iod_mean))
bc = np.array([curve(av) for av in boot_a])
a.fill_between(Eg, np.percentile(bc, 2.5, axis=0), np.percentile(bc, 97.5, axis=0), alpha=0.3, label="95% band (year bootstrap)")
a.plot(Eg, curve(lg.x), "b-", label="logistic fit")
cnt = jj.assign(x=d_all).groupby("year").agg(n=("x", "sum"), oni=("oni", "mean"))
a.scatter(cnt["oni"], cnt["n"], c="k", s=14, label="observed seasons")
a.axhline(N_Y * zeta, color="grey", ls="--", label="pooled rate")
a.set(title="C. Expected exceedance days per season vs ONI", xlabel="ONI", ylabel="days above threshold")
a.legend(fontsize=8)

a = ax[2, 0]
a.errorbar(dc["r"] - 0.08, dc["b1"], yerr=1.96 * dc["se_b1"], fmt="o-", capsize=3, label="b1 (ONI)")
a.errorbar(dc["r"] + 0.08, dc["xi"], yerr=1.96 * dc["se_xi"], fmt="s-", capsize=3, label="xi")
a.axhline(0, color="k", lw=0.8)
a.set(title="D. Effect of declustering (r = 0: none)", xlabel="declustering gap r (days)")
a.legend()

a = ax[2, 1]
Eg2 = np.linspace(-1.5, 2.0, 40)
rl_const = [RB.return_level(100, np.exp(b0 + b1 * e), xi_pot, U, zeta) for e in Eg2]
rl_var = [RB.return_level(100, np.exp(b0 + b1 * e), xi_pot, U,
                          expit(lg.x[0] + lg.x[1] * e + (0 if IOD is None else lg.x[2] * iod_mean))) for e in Eg2]
a.plot(Eg2, rl_const, label="constant zeta (current model)")
a.plot(Eg2, rl_var, label="zeta depends on ONI (logistic)")
a.set(title="100-year level (POT): constant vs ONI-dependent zeta", xlabel="ONI", ylabel="mm/day")
a.legend()

plt.tight_layout()
plt.savefig("Plots/Extended.png", dpi=130, bbox_inches="tight")
print("\nSaved Plots/Extended.png and CSV results in CSVs/")