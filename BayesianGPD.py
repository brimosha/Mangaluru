import os

import matplotlib.pyplot as plt
import numpy as np

import Robustness as RB


U = 60.0
N_Y = 122
CHAINS = 4
WARMUP = 2000
DRAWS = 4000
SEED = 42
LOG_SIGMA_BOUNDS = np.log([1.0, 500.0])
XI_BOUNDS = (-0.8, 0.8)


def inside_prior(theta, xi_bounds=XI_BOUNDS, log_sigma_bounds=LOG_SIGMA_BOUNDS):
    return (
        log_sigma_bounds[0] < theta[0] < log_sigma_bounds[1]
        and xi_bounds[0] < theta[1] < xi_bounds[1]
    )


def log_posterior(theta, y, oni, xi_bounds=XI_BOUNDS,
                  log_sigma_bounds=LOG_SIGMA_BOUNDS):
    if not inside_prior(theta, xi_bounds, log_sigma_bounds):
        return -np.inf
    if np.any(1 + theta[1] * y / np.exp(theta[0]) <= 0):
        return -np.inf
    return -RB.nll(theta, y, oni, with_oni=False)


def metropolis_chains(y, oni, start, proposal_cov, rng):
    chains = np.empty((CHAINS, DRAWS, 2))
    acceptance = np.zeros(CHAINS)
    for chain in range(CHAINS):
        current = start + rng.multivariate_normal(np.zeros(2), proposal_cov * 0.08)
        if not inside_prior(current):
            current = start.copy()
        current_logp = log_posterior(current, y, oni)
        accepted = 0
        for iteration in range(WARMUP + DRAWS):
            candidate = current + rng.multivariate_normal(np.zeros(2), proposal_cov)
            candidate_logp = log_posterior(candidate, y, oni)
            if np.log(rng.uniform()) < candidate_logp - current_logp:
                current, current_logp = candidate, candidate_logp
                accepted += 1
            if iteration >= WARMUP:
                chains[chain, iteration - WARMUP] = current
        acceptance[chain] = accepted / (WARMUP + DRAWS)
    return chains, acceptance


def convergence_diagnostics(chains):
    half = chains.shape[1] // 2
    split = np.concatenate((chains[:, :half], chains[:, -half:]), axis=0)
    n = split.shape[1]
    between = n * split.mean(axis=1).var(axis=0, ddof=1)
    within = split.var(axis=1, ddof=1).mean(axis=0)
    var_hat = (n - 1) / n * within + between / n
    rhat = np.sqrt(var_hat / within)

    centered = chains - chains.mean(axis=1, keepdims=True)
    n = chains.shape[1]
    fft = np.fft.rfft(centered, n=2 * n, axis=1)
    autocov = np.fft.irfft(fft * fft.conjugate(), n=2 * n, axis=1)[:, :n]
    autocov /= np.arange(n, 0, -1)[None, :, None]
    acf = autocov / autocov[:, :1, :]
    rho = acf.mean(axis=0)
    positive_sum = np.zeros(chains.shape[2])
    for lag in range(1, n - 1, 2):
        pair = rho[lag] + rho[lag + 1]
        if np.all(pair <= 0):
            break
        positive_sum += np.maximum(pair, 0)
    ess = chains.shape[0] * n / (1 + 2 * positive_sum)
    return rhat, ess


def gpd_return_level(theta, years, zeta):
    log_sigma, xi = theta
    sigma = np.exp(log_sigma)
    rate = years * N_Y * zeta
    if abs(xi) < 1e-8:
        return U + sigma * np.log(rate)
    return U + sigma / xi * (rate**xi - 1)


def return_level_draws(samples, years, zeta):
    sigma = np.exp(samples[:, 0])
    xi = samples[:, 1]
    rate = years * N_Y * zeta
    result = np.empty(len(samples))
    near_zero = np.abs(xi) < 1e-8
    result[near_zero] = U + sigma[near_zero] * np.log(rate)
    result[~near_zero] = (
        U + sigma[~near_zero] / xi[~near_zero]
        * (rate**xi[~near_zero] - 1)
    )
    return result


def gpd_survival(excess, samples):
    sigma = np.exp(samples[:, 0, None])
    xi = samples[:, 1, None]
    support = 1 + xi * excess[None, :] / sigma
    survival = np.zeros_like(support)
    valid = support > 0
    near_zero = np.abs(xi[:, 0]) < 1e-8
    survival[near_zero] = np.exp(-excess[None, :] / sigma[near_zero])
    regular = ~near_zero
    with np.errstate(over="ignore", invalid="ignore"):
        survival[regular] = np.where(
            valid[regular],
            support[regular] ** (-1 / xi[regular]),
            0.0,
        )
    return survival


def predictive_excesses(samples, count, rng):
    uniforms = rng.uniform(size=(len(samples), count))
    sigma = np.exp(samples[:, 0, None])
    xi = samples[:, 1, None]
    values = np.empty_like(uniforms)
    near_zero = np.abs(xi[:, 0]) < 1e-8
    values[near_zero] = -sigma[near_zero] * np.log1p(-uniforms[near_zero])
    regular = ~near_zero
    values[regular] = (
        sigma[regular] / xi[regular]
        * ((1 - uniforms[regular]) ** (-xi[regular]) - 1)
    )
    return values


def summarize(values):
    return np.median(values), np.percentile(values, [2.5, 97.5])


def main():
    os.makedirs("Plots", exist_ok=True)
    rain = RB.R_all
    oni = RB.E_all
    exceed = rain > U
    y = rain[exceed] - U
    oni_exc = oni[exceed]
    zeta = len(y) / len(rain)

    mle = RB.fit(y, oni_exc, with_oni=False)
    if not mle.success:
        raise RuntimeError("Stationary conventional GPD fit did not converge.")
    hessian = RB.hessian(
        lambda theta: RB.nll(theta, y, oni_exc, with_oni=False),
        mle.x,
        eps=1e-5,
    )
    eigenvalues, eigenvectors = np.linalg.eigh(hessian)
    if not np.isfinite(eigenvalues).all() or np.any(eigenvalues <= 0):
        raise RuntimeError("The stationary GPD likelihood Hessian is not positive definite.")
    covariance = eigenvectors @ np.diag(1 / eigenvalues) @ eigenvectors.T
    proposal_cov = covariance * (2.38**2 / 2)

    rng = np.random.default_rng(SEED)
    chains, acceptance = metropolis_chains(y, oni_exc, mle.x, proposal_cov, rng)
    rhat, ess = convergence_diagnostics(chains)
    samples = chains.reshape(-1, 2)
    if np.any(rhat > 1.05) or np.any(ess < 200):
        raise RuntimeError(
            f"MCMC convergence check failed (R-hat={rhat}, ESS={ess}); "
            "increase sampling or retune the proposal."
        )

    # Proper bounded priors keep the posterior proper; xi > -1 also avoids
    # an unbounded GPD density at its finite upper support endpoint.
    print(f"Exceedances: {len(y)} / {len(rain)}; threshold={U:g} mm; rate={zeta:.4f}")
    print("Proper priors: log(sigma) uniform [log(1), log(500)], xi uniform (-0.8, 0.8).")
    print("Prior rationale: a broad positive scale range and shape values spanning light to heavy tails.")
    print("Posterior propriety: compact parameter support and xi > -1 bound the likelihood.")
    print(f"Acceptance by chain: {np.round(acceptance, 3)}")
    print(f"Split R-hat (log sigma, xi): {np.round(rhat, 3)}")
    print(f"Effective sample size: {np.round(ess).astype(int)}")

    theta_se = np.sqrt(np.diag(covariance))
    mle_sigma = np.exp(mle.x[0])
    sigma_ci = np.exp(mle.x[0] + np.array([-1, 1]) * 1.96 * theta_se[0])
    xi_ci = mle.x[1] + np.array([-1, 1]) * 1.96 * theta_se[1]
    sigma_post, sigma_post_ci = summarize(np.exp(samples[:, 0]))
    xi_post, xi_post_ci = summarize(samples[:, 1])
    print("\nParameter comparison (MLE 95% Wald CI; Bayesian 95% credible interval):")
    print(f"sigma  MLE {mle_sigma:.3f} [{sigma_ci[0]:.3f}, {sigma_ci[1]:.3f}]"
          f" | Bayes {sigma_post:.3f} [{sigma_post_ci[0]:.3f}, {sigma_post_ci[1]:.3f}]")
    print(f"xi     MLE {mle.x[1]:.4f} [{xi_ci[0]:.4f}, {xi_ci[1]:.4f}]"
          f" | Bayes {xi_post:.4f} [{xi_post_ci[0]:.4f}, {xi_post_ci[1]:.4f}]")

    years = np.geomspace(2, 100, 50)
    bayes_levels = np.array([return_level_draws(samples, t, zeta) for t in years])
    bayes_median = np.median(bayes_levels, axis=1)
    bayes_interval = np.percentile(bayes_levels, [2.5, 97.5], axis=1)
    mle_levels = np.array([gpd_return_level(mle.x, t, zeta) for t in years])
    mle_level_100 = gpd_return_level(mle.x, 100, zeta)
    grad = np.array([
        (gpd_return_level(mle.x + np.eye(2)[i] * 1e-5, 100, zeta)
         - gpd_return_level(mle.x - np.eye(2)[i] * 1e-5, 100, zeta)) / 2e-5
        for i in range(2)
    ])
    mle_rl_se = np.sqrt(grad @ covariance @ grad)
    bayes_100, bayes_100_ci = summarize(return_level_draws(samples, 100, zeta))
    print("\n100-year return level (mm/day):")
    print(f"MLE {mle_level_100:.1f} [{mle_level_100 - 1.96*mle_rl_se:.1f}, "
          f"{mle_level_100 + 1.96*mle_rl_se:.1f}]"
          f" | Bayes {bayes_100:.1f} [{bayes_100_ci[0]:.1f}, {bayes_100_ci[1]:.1f}]")

    print("\nPrior sensitivity (posterior reweighted to narrower proper uniform priors):")
    for label, keep in [
        ("xi in (-0.25, 0.25)", np.abs(samples[:, 1]) < 0.25),
        ("log(sigma) in [log(10), log(100)], xi in (-0.25, 0.25)",
         (samples[:, 0] > np.log(10)) & (samples[:, 0] < np.log(100))
         & (np.abs(samples[:, 1]) < 0.25)),
    ]:
        restricted = samples[keep]
        if len(restricted) < 200:
            raise RuntimeError(f"Too few posterior draws support prior sensitivity case: {label}.")
        center, interval = summarize(return_level_draws(restricted, 100, zeta))
        print(f"{label}: 100-year level {center:.1f} "
              f"[{interval[0]:.1f}, {interval[1]:.1f}], "
              f"importance ESS={len(restricted)}")

    ppc_samples = samples[rng.choice(len(samples), size=500, replace=False)]
    replicated = predictive_excesses(ppc_samples, len(y), rng)
    probabilities = np.array([0.5, 0.9, 0.95, 0.99])
    observed_quantiles = np.quantile(y, probabilities)
    predictive_quantiles = np.quantile(replicated, probabilities, axis=1)
    predictive_median = np.median(predictive_quantiles, axis=1)
    predictive_interval = np.percentile(predictive_quantiles, [2.5, 97.5], axis=1)
    print("\nPosterior predictive quantiles (excess mm; observed vs replicated 95% interval):")
    for p, observed, interval in zip(probabilities, observed_quantiles, predictive_interval.T):
        print(f"{p:.2f}: {observed:.1f} vs [{interval[0]:.1f}, {interval[1]:.1f}]")

    grid = np.linspace(0, y.max(), 160)
    survival_draws = gpd_survival(grid, ppc_samples)
    survival_mle = gpd_survival(grid, mle.x[None, :])[0]
    empirical_survival = np.arange(len(y), 0, -1) / (len(y) + 1)

    fig, axes = plt.subplots(1, 3, figsize=(11, 3.5))
    axes[0].semilogy(np.sort(y), empirical_survival, "k.", ms=2, label="Observed")
    axes[0].semilogy(grid, survival_mle, "--", label="Conventional GPD MLE")
    axes[0].semilogy(grid, np.median(survival_draws, axis=0), label="Bayesian median")
    axes[0].fill_between(
        grid, np.percentile(survival_draws, 2.5, axis=0),
        np.percentile(survival_draws, 97.5, axis=0), alpha=0.2,
        label="Bayesian 95% CrI",
    )
    axes[0].set(title="Exceedance survival", xlabel="Excess over 60 mm (mm)",
                ylabel="Conditional survival", ylim=(1e-3, 1))
    axes[0].legend(fontsize=7)

    axes[1].plot(years, mle_levels, "--", label="Conventional GPD MLE")
    axes[1].plot(years, bayes_median, label="Bayesian median")
    axes[1].fill_between(years, bayes_interval[0], bayes_interval[1],
                         alpha=0.2, label="Bayesian 95% CrI")
    axes[1].set_xscale("log")
    axes[1].set(title="Return levels", xlabel="Return period (years)",
                ylabel="Rainfall (mm/day)")
    axes[1].legend(fontsize=7)

    xerr = np.vstack((predictive_median - predictive_interval[0],
                      predictive_interval[1] - predictive_median))
    axes[2].errorbar(probabilities, predictive_median, yerr=xerr, fmt="o",
                     capsize=3, label="Posterior predictive 95% interval")
    axes[2].plot(probabilities, observed_quantiles, "ks", label="Observed")
    axes[2].set(title="Predictive quantile check", xlabel="Exceedance quantile",
                ylabel="Excess (mm)")
    axes[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig("Plots/BayesianGPD.png", dpi=160, bbox_inches="tight")
    print("\nSaved Plots/BayesianGPD.png")


if __name__ == "__main__":
    main()
