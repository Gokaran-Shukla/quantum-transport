---
title: "Monte Carlo Foundations: Sampling, Markov Chains and Error Analysis"
part: Part VI · Quantum Monte Carlo
focus: ★★★ Essential
time: 7 h
summary: The statistical machinery behind every quantum Monte Carlo method. Monte Carlo integration and the 1/√N law; importance sampling and zero-variance estimators; Markov chains, detailed balance and the Metropolis–Hastings algorithm; equilibration, autocorrelation times and blocking (binning) analysis; jackknife and bootstrap for derived quantities; critical slowing down and cluster algorithms (Swendsen–Wang, Wolff); finite-size scaling and the Binder cumulant; reweighting. Project - the 2D Ising model at its critical point: Metropolis versus Wolff autocorrelation times and the Binder-cumulant crossing that locates Tc.
---

Parts II–V computed quantum transport by diagonalisation, Green's functions and tensor networks. Part VI turns to stochastic methods, which handle large systems, finite temperatures and continuous spaces where deterministic methods cannot. Every quantum Monte Carlo method of Modules 38–41 rests on the same foundations: sample configurations with the right probability, measure, and estimate statistical errors honestly despite correlations between samples. This module builds those tools and tests them on the classical Ising model, the standard laboratory of Monte Carlo.

## 37.1 Monte Carlo integration and importance sampling

To estimate $I = \int f(x)p(x)\,dx$ with $p$ a probability density, draw $x_i\sim p$ and average: $\bar f = \frac1N\sum f(x_i)$, with standard error $\sigma_f/\sqrt N$ **independent of the dimension**. That is why Monte Carlo is the method for the high-dimensional integrals of many-body physics. If samples come from another density $q$, $I = \mathbb E_q[f\,p/q]$; the variance is minimised when $q\propto|f|p$, and vanishes if $fp\ge0$ and $q = fp/I$ exactly. **Importance sampling** is the art of approximating that ideal: in variational Monte Carlo (Module 38), sampling $|\Psi_T|^2$ makes the local-energy estimator zero-variance as $\Psi_T$ approaches an eigenstate.

:::exercise Importance sampling
Estimate $I = \int_0^\infty x^3e^{-x}\,dx = 6$ in two ways with $N$ samples: (a) by sampling $x$ uniformly on $[0, 40]$ and averaging $40\,x^3e^{-x}$; (b) by sampling from the gamma density $q(x) = x^2e^{-x}/2$ (draw it as the sum of three exponential variates) and averaging $x^3e^{-x}/q(x) = 2x$. Write `estimates(N, seed=0)` returning `(I_a, err_a, I_b, err_b)` with standard errors $\sigma/\sqrt N$.

```python starter
import numpy as np

def estimates(N, seed=0):
    return 0.0, 0.0, 0.0, 0.0
```

```python solution
import numpy as np

def estimates(N, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.uniform(0, 40, N)
    fa = 40 * x ** 3 * np.exp(-x)
    y = rng.exponential(1.0, (N, 3)).sum(axis=1)        # Gamma(3, 1): density y^2 e^{-y} / 2
    fb = 2 * y
    return fa.mean(), fa.std(ddof=1) / np.sqrt(N), fb.mean(), fb.std(ddof=1) / np.sqrt(N)
```

```python tests
import numpy as np
Ia, ea, Ib, eb = estimates(100000)
check(abs(Ia - 6) < 5 * ea and abs(Ib - 6) < 5 * eb, f"both estimators are unbiased: {Ia:.3f} +- {ea:.3f}, {Ib:.3f} +- {eb:.3f}")
check(ea / eb > 2, f"importance sampling reduces the error by a factor {ea / eb:.1f} for the same N")
check(abs(eb * np.sqrt(100000) - 2 * np.sqrt(3)) < 0.05, "the remaining spread is that of 2x under Gamma(3): 2 sqrt(3)")
```

**Line by line.** Uniform sampling wastes most points where the integrand is negligible and occasionally hits its peak near $x = 3$, giving a large variance. Sampling from $q\propto x^2e^{-x}$, which has most of the shape of the integrand, leaves only the slowly varying ratio $2x$ to average. Had we sampled $q\propto x^3e^{-x}$ itself, the ratio would be the constant 6 and the variance zero: the principle behind zero-variance properties of good trial wavefunctions.
:::

## 37.2 Markov chains and the Metropolis algorithm

For complicated distributions (Boltzmann weights $e^{-\beta E(C)}$ of $2^N$ configurations, $|\Psi(R)|^2$ in $3N$ dimensions), direct sampling is impossible. A **Markov chain** with transition probabilities $W(C\to C')$ converges to a stationary distribution $\pi$ if it is ergodic and satisfies **detailed balance**, $\pi(C)W(C\to C') = \pi(C')W(C'\to C)$ (sufficient, not necessary). **Metropolis–Hastings** (1953, 1970) proposes $C'$ from $T(C\to C')$ and accepts with probability

$$A = \min\Big[1, \frac{\pi(C')T(C'\to C)}{\pi(C)T(C\to C')}\Big].$$

Only ratios of $\pi$ are needed, so the normalisation (the partition function) never appears. Other choices: heat-bath (Gibbs) sampling, Langevin and Hamiltonian Monte Carlo (gradient-based proposals), and event-chain methods that break detailed balance while keeping global balance.

## 37.3 Correlated samples: autocorrelation and blocking

Successive Markov-chain samples are correlated. For an observable $A$ with normalised autocorrelation function $\rho(t)$, the variance of the mean is

$$\sigma_{\bar A}^2 = \frac{\sigma_A^2}{N}2\tau_{int},\qquad\tau_{int} = \frac12 + \sum_{t\ge1}\rho(t),$$

so the effective number of independent samples is $N/2\tau_{int}$. Ignoring correlations underestimates errors, sometimes by orders of magnitude. Two standard estimates: sum $\rho(t)$ with an automatic window (Sokal; `qt.autocorrelation_time`), or **blocking** (Flyvbjerg and Petersen, 1989; `qt.blocking`): average the data in blocks of size $2^k$; the naive error of the block averages rises with $k$ and plateaus at the true error once blocks are longer than the correlation time. For nonlinear functions of averages (susceptibilities, Binder cumulants, ratios), use the **jackknife** or **bootstrap**. Always discard an initial **equilibration** segment, and check it by plotting the time series.

:::exercise Errors of correlated data
An AR(1) process $x_{t+1} = \rho x_t + \sqrt{1 - \rho^2}\,\xi_t$ with Gaussian $\xi$ has unit variance and $\tau_{int} = \frac{1 + \rho}{2(1 - \rho)}$. Write `ar1(n, rho, seed=0)` generating it from $x_0\sim\mathcal N(0, 1)$, and `error_estimates(x)` returning `(naive, blocked, from_tau)`: the naive error $\sigma/\sqrt N$, the plateau of `qt.blocking` (take the largest block-size estimate), and $\sigma\sqrt{2\tau_{int}/N}$ with `qt.autocorrelation_time`.

```python starter
import numpy as np
import qt

def ar1(n, rho, seed=0):
    return np.zeros(n)

def error_estimates(x):
    return 0.0, 0.0, 0.0
```

```python solution
import numpy as np
import qt

def ar1(n, rho, seed=0):
    rng = np.random.default_rng(seed)
    x = np.empty(n); x[0] = rng.standard_normal()
    xi = rng.standard_normal(n)
    a = np.sqrt(1 - rho ** 2)
    for t in range(1, n):
        x[t] = rho * x[t - 1] + a * xi[t]
    return x

def error_estimates(x):
    n = len(x)
    naive = np.std(x, ddof=1) / np.sqrt(n)
    blocked = qt.blocking(x)[-1][1]
    tau = qt.autocorrelation_time(x)
    return naive, blocked, np.std(x, ddof=1) * np.sqrt(2 * tau / n)
```

```python tests
import numpy as np
import qt
rho = 0.9
x = ar1(2 ** 18, rho)
naive, blocked, from_tau = error_estimates(x)
true = np.sqrt(2 * (1 + rho) / (2 * (1 - rho)) / len(x))
check(abs(from_tau / true - 1) < 0.15 and abs(blocked / true - 1) < 0.35, f"blocking ({blocked:.2e}) and tau ({from_tau:.2e}) recover the true error {true:.2e}")
check(naive < 0.4 * true, f"the naive error {naive:.2e} underestimates by a factor {true / naive:.1f} = sqrt(2 tau) = {np.sqrt((1 + rho) / (1 - rho)):.1f}")
check(abs(qt.autocorrelation_time(x) - (1 + rho) / (2 * (1 - rho))) < 1.5, "tau_int = (1 + rho) / (2 (1 - rho)) = 9.5")
```

**Line by line.** The AR(1) process has $\rho(t) = \rho^t$, so $\tau_{int} = \frac12 + \frac{\rho}{1 - \rho} = \frac{1 + \rho}{2(1 - \rho)}$: 9.5 for $\rho = 0.9$, and the naive error is too small by $\sqrt{19}\approx4.4$. Blocking averages away the correlations: once blocks are much longer than $\tau$, block means are independent and their scatter gives the true error; the last levels have few blocks and are noisy, hence the looser tolerance. In practice one looks for the plateau in a plot of error versus block size.
:::

## 37.4 Critical slowing down and cluster algorithms

Near a continuous phase transition the correlation length $\xi$ diverges and local updates decorrelate slowly: $\tau\propto\xi^z$, or $\tau\propto L^z$ at $T_c$ in a finite system, with $z\approx2.17$ for Metropolis on the 2D Ising model. **Cluster algorithms** flip correlated regions at once. Swendsen and Wang (1987) and Wolff (1989) build clusters by adding aligned neighbours with probability $p = 1 - e^{-2\beta J}$ (the Fortuin–Kasteleyn representation), which satisfies detailed balance with acceptance one; at $T_c$ the clusters are fractal and $z$ drops to about 0.25 or less. Analogous loop and worm algorithms in quantum Monte Carlo (Evertz; Prokof'ev, Svistunov and Tupitsyn; Sandvik's stochastic series expansion with directed loops) make QMC of spin and boson systems efficient near transitions.


:::widget isinglive
:::

## 37.5 Finite-size scaling and reweighting

Simulations use finite systems; phase transitions are located by how observables scale with $L$. The **Binder cumulant** $U_4 = 1 - \frac{\langle m^4\rangle}{3\langle m^2\rangle^2}$ goes from 2/3 in the ordered phase to 0 in the disordered phase and takes a universal value at $T_c$ ($U^*\approx0.611$ for the 2D Ising universality class with periodic boundaries), so curves for different $L$ cross at $T_c$. Critical exponents follow from the scaling forms $\chi\propto L^{\gamma/\nu}$, $m\propto L^{-\beta/\nu}$. **Histogram reweighting** (Ferrenberg and Swendsen, 1988) uses samples at one temperature to estimate observables at nearby temperatures. The same tools locate quantum critical points in QMC (Module 39) and Mott transitions.

:::quiz multi
Which statements are correct?
- [x] Detailed balance with ergodicity guarantees convergence to the target distribution
- [x] The naive standard error underestimates the true error of correlated samples by about $\sqrt{2\tau_{int}}$
- [ ] Cluster algorithms violate detailed balance to achieve their speed
- [x] The Binder cumulant curves for different system sizes cross near the critical temperature
> Swendsen–Wang and Wolff satisfy detailed balance exactly; their efficiency comes from proposing large, physically relevant moves that are always accepted.
:::

## Challenge questions

1. **Why does Monte Carlo beat quadrature in high dimensions?** Compare errors for a $d$-dimensional integral with $N$ function evaluations.

:::answer Answer
A product-grid quadrature rule of order $k$ uses $N^{1/d}$ points per dimension and has error $\propto N^{-k/d}$, which degrades exponentially with $d$ (the curse of dimensionality). Monte Carlo's error is $\sigma/\sqrt N$ for any $d$. For $d > 2k$, Monte Carlo wins; for a 100-electron wavefunction ($d = 300$) no quadrature is possible at all. The price is the $1/\sqrt N$ convergence: halving the error costs four times the computer time.
:::

2. **Why $p = 1 - e^{-2\beta J}$?** Show that Wolff's bond probability gives acceptance one.

:::answer Answer
Consider flipping a cluster $C$. The bonds on its boundary connect aligned spins (inside and outside) that were not added: each such bond was refused with probability $1 - p$. In the forward move, $n_{\parallel}$ aligned boundary bonds were refused, contributing $(1 - p)^{n_\parallel}$; in the reverse move (flipping back), the $n_{\not\parallel}$ boundary bonds that were anti-aligned become aligned and must be refused: $(1 - p)^{n_{\not\parallel}}$. Detailed balance requires $\frac{(1 - p)^{n_\parallel}}{(1 - p)^{n_{\not\parallel}}} = \frac{\pi(C')}{\pi(C)} = e^{-2\beta J(n_\parallel - n_{\not\parallel})}$, satisfied for all $n$ if $1 - p = e^{-2\beta J}$. Then the acceptance ratio is one.
:::

3. **Equilibration diagnostics.** A run of 10⁵ sweeps of a glassy system shows a slowly drifting energy. Is it safe to discard the first 10 % and average the rest?

:::answer Answer
No. A drifting time series means the chain has not reached equilibrium: any average depends on the run length, and blocking errors are meaningless because the process is not stationary. Remedies: run much longer and check that independent runs from different initial states (hot and cold) agree; use better moves (parallel tempering, cluster or worm updates); and monitor autocorrelation of the slowest observables (overlap, energy), not just the fast ones.
:::

## Plan your project: the 2D Ising model at its critical point

You will simulate the 2D Ising model ($J = 1$, periodic $L\times L$) at $T_c = 2/\ln(1 + \sqrt2)\approx2.269$ with a vectorised checkerboard Metropolis algorithm and with the Wolff cluster algorithm, compare the autocorrelation times of $|m|$ for $L = 8$, 16, 32, and locate $T_c$ from the crossing of Binder cumulants.

**What to build.**

1. Checkerboard Metropolis: update all sites of one sublattice at once (they do not interact with each other), measure $E$ and $m$ after each sweep.
2. Wolff: grow a cluster from a random seed with a stack, adding aligned neighbours with probability $1 - e^{-2/T}$; measure after each cluster flip and convert times to sweeps with the mean cluster size.
3. $\tau_{int}(|m|)$ with `qt.autocorrelation_time` and the dynamic exponent from a fit $\tau\propto L^z$.
4. $U_4$ at $T = 2.2$, 2.269, 2.34 for $L = 8$, 16, 32 (Wolff).

**Plan before you code.** Why is the checkerboard update legitimate? Why measure cluster times in sweeps? What should $U_4$ do above and below $T_c$ as $L$ grows?

**Milestones.** (1) Equilibrium energies away from $T_c$. (2) Autocorrelation times. (3) Dynamic exponents. (4) Binder crossing.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def metropolis_checker(L, T, nsweep, seed=0, therm=500):
    rng = np.random.default_rng(seed); s = rng.choice([-1, 1], size=(L, L)); b = 1 / T
    mask = np.add.outer(np.arange(L), np.arange(L)) % 2 == 0
    M = []
    for sw in range(nsweep + therm):
        for m in (mask, ~mask):                      # sites of one colour have no common bonds
            nb = np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)
            flip = m & (rng.random((L, L)) < np.exp(-b * 2 * s * nb))
            s = np.where(flip, -s, s)
        if sw >= therm:
            M.append(s.sum() / L ** 2)
    return np.array(M)

def wolff(L, T, nclusters, seed=0, therm=200):
    rng = np.random.default_rng(seed); s = rng.choice([-1, 1], size=(L, L)); p = 1 - np.exp(-2 / T)
    M, sizes = [], []
    for c in range(nclusters + therm):
        i, j = rng.integers(L), rng.integers(L); sp = s[i, j]; s[i, j] = -sp
        stack, n = [(i, j)], 1
        while stack:
            a, b = stack.pop()
            for x, y in (((a + 1) % L, b), ((a - 1) % L, b), (a, (b + 1) % L), (a, (b - 1) % L)):
                if s[x, y] == sp and rng.random() < p:
                    s[x, y] = -sp; stack.append((x, y)); n += 1
        if c >= therm:
            sizes.append(n); M.append(s.sum() / L ** 2)
    return np.array(M), np.mean(sizes)

Tc = 2 / np.log(1 + np.sqrt(2))
Ls, tm, tw = (8, 16, 32), [], []
for L in Ls:
    tm.append(qt.autocorrelation_time(np.abs(metropolis_checker(L, Tc, 10000))))
    M, cs = wolff(L, Tc, 6000)
    tw.append(qt.autocorrelation_time(np.abs(M)) * cs / L ** 2)     # clusters -> sweeps
    print(f"L = {L:2d}: tau(|m|) Metropolis {tm[-1]:5.1f} sweeps, Wolff {tw[-1]:5.2f} sweeps (mean cluster {cs:.0f} spins)")
print(f"dynamic exponents from these sizes: z(Metropolis) = {np.polyfit(np.log(Ls), np.log(tm), 1)[0]:.2f},"
      f" z(Wolff) = {np.polyfit(np.log(Ls), np.log(tw), 1)[0]:.2f}")

print("Binder cumulant U4 at T = 2.20, 2.269, 2.34")
for L in Ls:
    row = []
    for T in (2.2, 2.269, 2.34):
        M, _ = wolff(L, T, 4000, seed=1)
        row.append(1 - np.mean(M ** 4) / (3 * np.mean(M ** 2) ** 2))
    print(f"  L = {L:2d}: " + "  ".join(f"{u:.3f}" for u in row))
```

**Checkerboard Metropolis.** Spins on the same colour of a checkerboard have no bonds between them, so they can be updated simultaneously with the Metropolis rule; the result is a valid (sequential-in-colour) Markov chain and runs at NumPy speed.

**Wolff.** The cluster grows from a random seed through aligned neighbours with the Fortuin–Kasteleyn probability and is flipped as it grows. Because each flip touches only a cluster, times are converted to sweeps by multiplying by the mean cluster size over $L^2$.

**Critical slowing down.** At $T_c$ the Metropolis autocorrelation time of $|m|$ grows from about 3 sweeps at $L = 8$ to about 25 at $L = 32$; a fit over these small sizes gives $z\approx1.5$, approaching the asymptotic 2.17 for larger $L$. Wolff's time stays near one sweep ($z\approx0.1$ here): about 20 times more efficient at $L = 32$, and the advantage grows with size.

**Binder crossing.** At $T = 2.20$ (ordered) $U_4$ grows with $L$ towards 2/3; at $T = 2.34$ it falls with $L$ towards 0; at $T = 2.269$ it stays near 0.61–0.62 for all sizes, the universal crossing value 0.611. With three sizes and three temperatures the critical temperature is bracketed to about 1 %; finer temperature grids and reweighting would locate it to $10^{-4}$.
:::

## The research frontier

- **Beyond detailed balance**: event-chain Monte Carlo and lifted Markov chains that reduce $z$ for particle systems and spin models (Michel, Kapfer and Krauth).
- **Machine-learned samplers**: normalising flows and autoregressive networks as proposals for lattice field theories and spin glasses, with exact Metropolis correction; their scaling near criticality.
- **Error analysis at scale**: automatic differentiation of Monte Carlo estimators, Γ-method error propagation (Wolff 2004) in lattice QCD-style analyses, and reproducible statistical pipelines.
- **Quantum-inspired classical algorithms**: tensor-network samplers and tempering strategies for frustrated and glassy systems relevant to optimisation.

**Read next.** Newman and Barkema, *Monte Carlo Methods in Statistical Physics* (OUP, 1999). Krauth, *Statistical Mechanics: Algorithms and Computations* (OUP, 2006). Landau and Binder, *A Guide to Monte Carlo Simulations in Statistical Physics* (CUP, 5th ed. 2021). Flyvbjerg and Petersen, *J. Chem. Phys.* 91, 461 (1989).
