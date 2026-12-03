import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.stats import genpareto, norm, chi2

rain = pd.read_csv("Data/MlrRaindata.csv", parse_dates=["date"])
oni = pd.read_csv("Data/NoaaOniData.csv")
oni_end = pd.to_datetime(dict(year=oni["year"], month=oni["center_month"], day=1)) + pd.offsets.MonthEnd(2)
rain["oni"] = np.interp(rain["date"].astype("int64"), oni_end.astype("int64"), oni["oni"])
rain["month"], rain["year"] = rain["date"].dt.month, rain["date"].dt.year

jjas = rain[rain["month"].isin([6, 7, 8, 9])].copy()
R, E = jjas["precip_mm"].to_numpy(), jjas["oni"].to_numpy()
u, n_y = 60, 122
y, E_exc = R[R > u] - u, E[R > u]
zeta_u = len(y) / len(R)

nll1 = lambda p: -np.sum(lp) if np.all(np.isfinite(lp := genpareto.logpdf(y, p[2], scale=np.exp(p[0] + p[1] * E_exc)))) else 1e12
nll0 = lambda p: -np.sum(lp) if np.all(np.isfinite(lp := genpareto.logpdf(y, p[1], scale=np.exp(p[0])))) else 1e12
res1 = minimize(nll1, [np.log(y.mean()), 0, 0.1])
b0, b1, xi = res1.x
D = 2 * (minimize(nll0, [np.log(y.mean()), 0.1]).fun - res1.fun)

eps, I3 = 1e-5, np.eye(3)
H = [[(nll1(res1.x + I3[i]*eps + I3[j]*eps) - nll1(res1.x + I3[i]*eps - I3[j]*eps)
       - nll1(res1.x - I3[i]*eps + I3[j]*eps) + nll1(res1.x - I3[i]*eps - I3[j]*eps)) / (4 * eps**2)
      for j in range(3)] for i in range(3)]
cov = np.linalg.inv(H)

fig, ax = plt.subplots(3, 2, figsize=(13, 13))

#1. Tail Survival (.sf) plot
x = np.linspace(u, R.max())
ax[0, 0].semilogy(np.sort(y) + u, 1 - np.arange(1, len(y) + 1) / (len(y) + 1), "k.", label="Empirical")
ax[0, 0].semilogy(x, genpareto.sf(x, xi, u, np.exp(b0)), label="GPD Neutral (ONI=0)")
ax[0, 0].semilogy(x, genpareto.sf(x, xi, u, np.exp(b0 + b1 * 1.5)), label="GPD El Niño (ONI=+1.5)")
ax[0, 0].set(title="1. Tail Survival P(R > x | R > u)", xlabel="Daily Rain (mm)", ylabel="Survival Prob"); ax[0, 0].legend()

#2. Return Level Comparison (.isf) plot
T = np.geomspace(2, 100)
p_exc = 1 / (T * n_y)
ax[0, 1].semilogx(T, genpareto.isf(p_exc / zeta_u, xi, u, np.exp(b0 + b1 * 1.5)), label="GPD El Niño (ONI=+1.5)")
ax[0, 1].semilogx(T, genpareto.isf(p_exc / zeta_u, xi, u, np.exp(b0)), label="GPD Neutral (ONI=0)")
ax[0, 1].semilogx(T, norm.isf(p_exc, R.mean(), R.std()), "--", label="Naive Normal")
ax[0, 1].set(title="2. Return Level Comparison", xlabel="Return Period (Years)", ylabel="Return Level (mm/day)"); ax[0, 1].legend()

#3. [H1] Continuous Return Levels vs ONI (±95% CI)
oni_g = np.linspace(-1.5, 2)
for yr, col in [(10, "C0"), (50, "C1"), (100, "C3")]:
    q = 1 / (yr * n_y * zeta_u)
    rl_fn = lambda p: genpareto.isf(q, p[2], u, np.exp(p[0] + p[1] * oni_g))
    rl = rl_fn(res1.x)
    g = np.column_stack([(rl_fn(res1.x + I3[k]*1e-6) - rl_fn(res1.x - I3[k]*1e-6)) / 2e-6 for k in range(3)])
    se = np.sqrt(np.einsum("ni,ij,nj->n", g, cov, g))
    ax[1, 0].plot(oni_g, rl, color=col, label=f"{yr}-yr Return Level")
    ax[1, 0].fill_between(oni_g, rl - 1.96 * se, rl + 1.96 * se, color=col, alpha=0.15)
ax[1, 0].set(title="3. [H1] GPD Return Levels vs ONI (±95% CI)", xlabel="NOAA ONI (°C)", ylabel="Extreme Rain (mm/day)"); ax[1, 0].legend()

#4. [H2]Seasonal Regime Separation
ms = rain.groupby("month")["precip_mm"].agg(vol=lambda s: s.sum() / rain["year"].nunique(), dmax="max", p99=lambda s: np.percentile(s, 99))
m = np.arange(1, 13)
ax[1, 1].bar(m, ms["vol"], color=["#c6dbef"]*4 + ["#e6550d"] + ["#3182bd"]*4 + ["#e6550d"] + ["#c6dbef"]*2, label="Monthly Vol (mm)")
ax[1, 1].set(title="4. [H2] Orographic Volume vs Cyclonic Spikes", xlabel="Month", ylabel="Mean Monthly Rain (mm)", xticks=m)
ax2 = ax[1, 1].twinx()
ax2.plot(m, ms["dmax"], "ko-", label="Daily Max (mm)")
ax2.plot(m, ms["p99"], "s--", color="purple", label="99th Pct (mm)")
ax2.set_ylabel("Daily Intensity (mm/day)")
h1, l1 = ax[1, 1].get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
ax[1, 1].legend(h1 + h2, l1 + l2, loc="upper left", fontsize=8)

# 5. [H1 + Laterite Soil] Infiltration vs Flash Runoff Loss
jjas["inf"], jjas["run"] = np.minimum(R, 50), np.maximum(R - 50, 0)
sy = jjas.groupby("year").agg(oni=("oni", "mean"), inf=("inf", "sum"), run=("run", "sum"))
sy["reg"] = np.where(sy["oni"] >= 0.5, "El Niño", np.where(sy["oni"] <= -0.5, "La Niña", "Neutral"))
bal = sy.groupby("reg")[["inf", "run"]].mean().reindex(["La Niña", "Neutral", "El Niño"])
ax[2, 0].bar(bal.index, bal["inf"], color="#2ca25f", label="Infiltration (≤50 mm/day)")
ax[2, 0].bar(bal.index, bal["run"], bottom=bal["inf"], color="#de2d26", label="Flash Runoff (>50 mm/day)")
for i, (inf, run) in enumerate(bal.to_numpy()):
    ax[2, 0].text(i, inf + run + 35, f"{100 * run / (inf + run):.1f}% loss", ha="center", fontweight="bold")
ax[2, 0].set(title="5. [H1 + Laterite] Recharge vs Runoff Loss", ylabel="Mean JJAS Rain (mm)", ylim=(0, 2650)); ax[2, 0].legend()

# 6. [EVT Diagnostic] Mean Residual Life Plot
th = np.linspace(30, 95)
mrl = np.array([(exc.mean(), exc.std(ddof=1) / np.sqrt(len(exc))) for t in th for exc in [R[R > t] - t]])
ax[2, 1].plot(th, mrl[:, 0], "k", label="Mean Excess E[R-u | R>u]")
ax[2, 1].fill_between(th, mrl[:, 0] - 1.96 * mrl[:, 1], mrl[:, 0] + 1.96 * mrl[:, 1], color="gray", alpha=0.25, label="95% CI")
ax[2, 1].axvline(u, color="C1", ls="--", label="Threshold u=60 mm")
ax[2, 1].set(title="6. [EVT] Mean Residual Life Plot", xlabel="Threshold u (mm/day)", ylabel="Mean Excess (mm)"); ax[2, 1].legend()

plt.tight_layout(); plt.savefig("GPDplots.png")

print("LRT chi2(1):", D, "p:", chi2.sf(D, 1), "Exceedances:", len(y), "/", len(R), "zeta_u:", zeta_u)
print("Params (b0, b1, xi):", res1.x, "SE:", np.sqrt(np.diag(cov)))
print("Scale sigma (-1.5, 0, +1.5):", np.exp(b0 - 1.5 * b1), np.exp(b0), np.exp(b0 + 1.5 * b1))

for yr in [2, 5, 10, 20, 50, 100]:
    pe = 1 / (yr * n_y)
    q = pe / zeta_u
    rn = genpareto.isf(q, xi, u, np.exp(b0))
    re = genpareto.isf(q, xi, u, np.exp(b0 + 1.5 * b1))
    gn = np.array([(genpareto.isf(q, (res1.x + I3[k]*1e-6)[2], u, np.exp((res1.x + I3[k]*1e-6)[0]))
                    - genpareto.isf(q, (res1.x - I3[k]*1e-6)[2], u, np.exp((res1.x - I3[k]*1e-6)[0]))) / 2e-6 for k in range(3)])
    ge = np.array([(genpareto.isf(q, (res1.x + I3[k]*1e-6)[2], u, np.exp((res1.x + I3[k]*1e-6)[0] + (res1.x + I3[k]*1e-6)[1]*1.5))
                    - genpareto.isf(q, (res1.x - I3[k]*1e-6)[2], u, np.exp((res1.x - I3[k]*1e-6)[0] + (res1.x - I3[k]*1e-6)[1]*1.5))) / 2e-6 for k in range(3)])
    print(yr, genpareto.isf(q, xi, u, np.exp(b0 - 1.5 * b1)), rn, 1.96 * np.sqrt(gn @ cov @ gn),
          re, 1.96 * np.sqrt(ge @ cov @ ge), 100 * (re - rn) / rn, norm.isf(pe, R.mean(), R.std()))

for xv in [80, 100, 120, 150]:
    sn, se = genpareto.sf(xv, xi, u, np.exp(b0)), genpareto.sf(xv, xi, u, np.exp(b0 + 1.5 * b1))
    print(xv, sn * 100, se * 100, se / sn)