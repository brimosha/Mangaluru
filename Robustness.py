import os
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.stats import chi2
from RainfallSource import RAINFALL_CSV, classify_oni

B = 1000            # number of bootstrap resamples
U0, N_Y = 60, 122   # baseline threshold (mm) and JJAS days per year
SEED = 0

rain = pd.read_csv(RAINFALL_CSV, parse_dates=["date"])
oni = pd.read_csv("Data/NoaaOniData.csv")
oni_end = pd.to_datetime(dict(year=oni["year"], month=oni["center_month"], day=1)) + pd.offsets.MonthEnd(2)
rain["oni"] = np.interp(
    rain["date"].astype("datetime64[ns]").astype("int64"),
    oni_end.astype("datetime64[ns]").astype("int64"),
    oni["oni"],
)
rain["month"], rain["year"] = rain["date"].dt.month, rain["date"].dt.year
jjas = rain[rain["month"].isin([6, 7, 8, 9])].copy()
R_all, E_all, Y_all = jjas["precip_mm"].to_numpy(), jjas["oni"].to_numpy(), jjas["year"].to_numpy()



def nll_design(parameters, y, X):
    beta, xi = parameters[:-1], parameters[-1]
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        scale = np.exp(X @ beta)
    if not np.isfinite(scale).all() or np.any(scale <= 0):
        return 1e12
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        support = xi * y / scale
    if not np.isfinite(support).all():
        return 1e12
    if np.any(1 + support <= 0):
        return 1e12
    if abs(xi) < 1e-8:
        return np.sum(np.log(scale) + y / scale)
    return np.sum(np.log(scale) + (1 / xi + 1) * np.log1p(support))


def nll(parameters, y, E, with_oni=True):
    design = np.column_stack((np.ones_like(E), E)) if with_oni else np.ones((len(E), 1))
    return nll_design(parameters, y, design)


def fit(y, E, with_oni=True):
    x0 = [np.log(y.mean()), 0.0, 0.1] if with_oni else [np.log(y.mean()), 0.1]
    first = minimize(nll, x0, args=(y, E, with_oni), method="L-BFGS-B")
    candidates = [first]
    start = first.x if np.isfinite(first.x).all() else x0
    fallback = minimize(
        nll,
        start,
        args=(y, E, with_oni),
        method="Nelder-Mead",
        options=dict(maxiter=20000, xatol=1e-8, fatol=1e-10),
    )
    candidates.append(fallback)
    successful = [
        result for result in candidates
        if result.success and np.isfinite(result.fun) and np.isfinite(result.x).all()
    ]
    finite = [
        result for result in candidates
        if np.isfinite(result.fun) and np.isfinite(result.x).all()
    ]
    if not successful and not finite:
        raise RuntimeError("Both POT optimizer attempts returned non-finite results.")
    return min(successful or finite, key=lambda result: result.fun)


def fit_design(y, X):
    initial = np.r_[np.log(y.mean()), np.zeros(X.shape[1] - 1), 0.1]
    first = minimize(nll_design, initial, args=(y, X), method="Nelder-Mead",
                     options=dict(maxiter=20000, xatol=1e-8, fatol=1e-10))
    candidates = [first]
    if np.isfinite(first.x).all():
        candidates.append(minimize(nll_design, first.x, args=(y, X), method="BFGS"))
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
    return first


def return_level(T, sig, xi, u, zeta, n_y=N_Y):
    lam = zeta * n_y
    if abs(xi) < 1e-8:
        return u + sig * np.log(lam * T)
    return u + sig / xi * ((lam * T) ** xi - 1)


def hessian(f, x, eps=1e-4):
    k, I = len(x), np.eye(len(x))
    H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            H[i, j] = (f(x + eps * I[i] + eps * I[j]) - f(x + eps * I[i] - eps * I[j])
                       - f(x - eps * I[i] + eps * I[j]) + f(x - eps * I[i] - eps * I[j])) / (4 * eps ** 2)
    return H


def fit_summary(R, E, u, full=True):
    m = R > u
    y, Ee, zeta = R[m] - u, E[m], m.mean()
    r1 = fit(y, Ee, True)
    b0, b1, xi = r1.x
    out = dict(u=u, n_exc=int(m.sum()), zeta=zeta, b0=b0, b1=b1, xi=xi, converged=bool(r1.success),
               rl100_neutral=return_level(100, np.exp(b0), xi, u, zeta),
               rl100_elnino=return_level(100, np.exp(b0 + 1.5 * b1), xi, u, zeta))
    if full:
        r0 = fit(y, Ee, False)
        out["converged"] = out["converged"] and bool(r0.success)
        D = 2 * (r0.fun - r1.fun)
        def objective(parameters):
            return nll(parameters, y, Ee, True)

        H = hessian(objective, r1.x)
        try:
            se = np.sqrt(np.diag(np.linalg.inv(H)))
        except np.linalg.LinAlgError:
            se = [np.nan] * 3
        out.update(D=D, p_lrt=chi2.sf(D, 1), se_b1=se[1], se_xi=se[2])
    return out


def interval(s):
    lo, hi = np.percentile(s, [2.5, 97.5])
    return f"mean {s.mean():8.3f} | 95% interval [{lo:8.3f}, {hi:8.3f}]"


# ------------------------------------------------------------------
if __name__ == "__main__":
    os.makedirs("CSVs", exist_ok=True)
    os.makedirs("Plots", exist_ok=True)
    pd.set_option("display.width", 200)

    # ---- baseline ----
    base = fit_summary(R_all, E_all, U0, full=True)
    print(f"\n=== BASELINE (u = {U0} mm) ===")
    print(pd.Series(base).round(4).to_string())

    print(f"\n=== A. YEAR-BLOCK BOOTSTRAP ({B} resamples of whole seasons) ===")
    rng = np.random.default_rng(SEED)
    years = np.unique(Y_all)
    by_year = {yr: (R_all[Y_all == yr], E_all[Y_all == yr]) for yr in years}
    bootstrap_rows = []
    for _ in range(B):
        selected_years = rng.choice(years, size=len(years), replace=True)
        R = np.concatenate([by_year[year][0] for year in selected_years])
        E = np.concatenate([by_year[year][1] for year in selected_years])
        bootstrap_rows.append(fit_summary(R, E, U0, full=False))
    bs_all = pd.DataFrame(bootstrap_rows)
    bs_all.to_csv("CSVs/bootstrap.csv", index=False)
    bs = bs_all.loc[
        bs_all["converged"]
        & np.isfinite(bs_all[["b1", "xi", "rl100_neutral", "rl100_elnino"]]).all(axis=1)
    ].copy()
    if bs.empty:
        raise RuntimeError("No converged bootstrap fits are available.")
    if len(bs) < len(bs_all):
        print(
            f"Warning: excluded {len(bs_all) - len(bs)} non-converged or "
            "non-finite bootstrap fits from interval calculations."
        )
    for col in ["b1", "xi", "rl100_neutral", "rl100_elnino"]:
        print(f"{col:>14} (point estimate {base[col]:8.3f}): {interval(bs[col])}")
    print(f"\nbootstrap SD of b1 = {bs['b1'].std():.4f}   vs   Hessian (Wald) SE of b1 = {base['se_b1']:.4f}")
    print(f"share of resamples with b1 <= 0 : {100 * (bs['b1'] <= 0).mean():.1f}%")
    print(f"share of resamples with xi >= 0 : {100 * (bs['xi'] >= 0).mean():.1f}%")
    print(
        f"converged bootstrap fits        : {len(bs)} of {len(bs_all)} "
        f"attempted"
    )

    print("\n=== B. THRESHOLD SENSITIVITY ===")
    ts = pd.DataFrame([fit_summary(R_all, E_all, threshold, full=True)
                       for threshold in range(45, 125, 5)])
    ts.to_csv("CSVs/threshold_sensitivity.csv", index=False)
    failed_thresholds = ts.loc[
        ~ts["converged"]
        | ~np.isfinite(ts[["se_b1", "se_xi"]]).all(axis=1),
        "u",
    ].tolist()
    if failed_thresholds:
        print(
            "Warning: threshold fits failed convergence or uncertainty "
            f"estimation at {failed_thresholds} mm."
        )
    print(ts[["u", "n_exc", "b1", "se_b1", "xi", "se_xi", "p_lrt", "rl100_neutral", "rl100_elnino"]]
          .round(3).to_string(index=False))

    print("\n=== C. LATERITE CAP SENSITIVITY (runoff loss, % of JJAS rain) ===")
    mean_oni = jjas.groupby("year")["oni"].mean()
    regime = pd.Series(classify_oni(mean_oni), index=mean_oni.index)
    cap_rows = []
    for cap in (25, 30, 40, 50, 60, 75, 100):
        daily = jjas.assign(
            inf=np.minimum(jjas["precip_mm"], cap),
            run=np.maximum(jjas["precip_mm"] - cap, 0),
        )
        annual = daily.groupby("year")[["inf", "run"]].sum()
        annual["regime"] = regime
        balance = annual.groupby("regime")[["inf", "run"]].mean().reindex(
            ["La Niña", "Neutral", "El Niño"]
        )
        loss = 100 * balance["run"] / (balance["inf"] + balance["run"])
        cap_rows.append({
            "cap_mm": cap,
            "loss_LaNina": loss["La Niña"],
            "loss_Neutral": loss["Neutral"],
            "loss_ElNino": loss["El Niño"],
            "ElNino_minus_LaNina": loss["El Niño"] - loss["La Niña"],
        })
    cs = pd.DataFrame(cap_rows)
    cs.to_csv("CSVs/cap_sensitivity.csv", index=False)
    print(cs.round(2).to_string(index=False))

    # ---- plots ----
    fig, ax = plt.subplots(3, 2, figsize=(12, 13))

    ax[0, 0].hist(bs["b1"], bins=40, color="#6baed6")
    ax[0, 0].axvline(0, color="k", ls="--", label="b1 = 0 (no ENSO effect)")
    ax[0, 0].axvline(base["b1"], color="C3", label="original estimate")
    ax[0, 0].set(title="A1. Bootstrap distribution of b1", xlabel="b1"); ax[0, 0].legend()

    ax[0, 1].hist(bs["xi"], bins=40, color="#fd8d3c")
    ax[0, 1].axvline(0, color="k", ls="--", label="xi = 0 (exponential tail)")
    ax[0, 1].axvline(base["xi"], color="C3", label="original estimate")
    ax[0, 1].set(title="A2. Bootstrap distribution of xi", xlabel="xi"); ax[0, 1].legend()

    lo, hi = np.percentile(np.r_[bs["rl100_neutral"], bs["rl100_elnino"]], [1, 99])
    bins = np.linspace(lo, hi, 50)
    ax[1, 0].hist(bs["rl100_neutral"], bins=bins, alpha=0.6, label="Neutral (ONI=0)")
    ax[1, 0].hist(bs["rl100_elnino"], bins=bins, alpha=0.6, label="El Niño (ONI=+1.5)")
    ax[1, 0].set(title="A3. Bootstrap: 100-year return level", xlabel="mm/day"); ax[1, 0].legend()

    # residual QQ plot: Z_i = (1/xi) ln(1 + xi*y_i/sigma_i) should look Exponential(1)
    m = R_all > U0
    y, Ee = R_all[m] - U0, E_all[m]
    sig = np.exp(base["b0"] + base["b1"] * Ee)
    Z = np.sort(np.log1p(base["xi"] * y / sig) / base["xi"])
    n = len(Z)
    theo = -np.log(1 - (np.arange(1, n + 1) - 0.5) / n)
    ax[1, 1].plot(theo, Z, "k.")
    ax[1, 1].plot([0, theo.max()], [0, theo.max()], "r--", label="perfect fit")
    ax[1, 1].set(title="Model check: residual QQ plot vs Exponential(1)",
                 xlabel="theoretical quantile", ylabel="observed quantile"); ax[1, 1].legend()

    ax[2, 0].errorbar(ts["u"] - 0.4, ts["b1"], yerr=1.96 * ts["se_b1"], fmt="o-", capsize=3, label="b1 (ENSO effect)")
    ax[2, 0].errorbar(ts["u"] + 0.4, ts["xi"], yerr=1.96 * ts["se_xi"], fmt="s-", capsize=3, label="xi (shape)")
    ax[2, 0].axhline(0, color="k", lw=0.8)
    ax[2, 0].set(title="B. Threshold stability (estimate ± 1.96 SE)", xlabel="threshold u (mm/day)"); ax[2, 0].legend()

    for col, lab in [("loss_LaNina", "La Niña"), ("loss_Neutral", "Neutral"), ("loss_ElNino", "El Niño")]:
        ax[2, 1].plot(cs["cap_mm"], cs[col], "o-", label=lab)
    ax[2, 1].set(title="C. Runoff loss vs assumed infiltration cap", xlabel="cap (mm/day)", ylabel="% of JJAS rain lost")
    ax[2, 1].legend()

    plt.tight_layout()
    plt.savefig("Plots/Robustness.png", dpi=130, bbox_inches="tight")
    print("\nSaved Plots/Robustness.png and CSV results in CSVs/")