---
title: "Continuous-Time Quantum Monte Carlo and Analytic Continuation"
part: Part VI · Quantum Monte Carlo
focus: ★★ Important
time: 8 h
summary: Numerically exact impurity solvers and the road back to real frequencies. Diagrammatic Monte Carlo of the partition function; interaction-expansion (CT-INT) and auxiliary-field (CT-AUX) solvers; hybridisation expansion (CT-HYB) in the segment and matrix formulations; updates, determinant ratios and fast updates; measuring G(τ), Legendre representations and improved estimators; two-particle quantities and worm sampling; the sign problem in impurity solvers; analytic continuation as an ill-posed inverse problem: the kernel and its singular values, Padé, the maximum-entropy method, stochastic and Nevanlinna methods; conductivities from imaginary-time current correlations. Project - a maximum-entropy code (Bryan's algorithm) that recovers a three-peak correlated spectral function from noisy imaginary-time data, and why Padé fails on the same data.
---

The DMFT of Module 32 needs an impurity solver. IPT is approximate, ED discretises the bath, NRG struggles with several orbitals. **Continuous-time quantum Monte Carlo** (CT-QMC; Rubtsov 2005, Werner 2006, Gull 2008) solves the Anderson impurity problem numerically exactly, with no Trotter error and no bath discretisation, for multi-orbital problems with the full Coulomb vertex. It is the engine of most DFT+DMFT calculations. Like all imaginary-time methods it produces $G(\tau)$, and turning that into a spectral function, a density of states or a conductivity requires **analytic continuation**, an ill-posed inverse problem that is as important as the solver itself.

## 40.1 Expanding the partition function

Split $\hat H = \hat H_a + \hat H_b$ and expand in the interaction picture:

$$Z = \mathrm{Tr}\,e^{-\beta\hat H} = \sum_{k = 0}^\infty(-1)^k\int_0^\beta d\tau_1\int_{\tau_1}^\beta d\tau_2\cdots\int_{\tau_{k-1}}^\beta d\tau_k\,\mathrm{Tr}\big[e^{-\beta\hat H_a}\hat H_b(\tau_k)\cdots\hat H_b(\tau_1)\big].$$

Each term is a configuration (an order $k$ and $k$ times) with a weight; Monte Carlo samples configurations of all orders, with moves that insert or remove vertices. The average expansion order is finite ($\langle k\rangle\propto\beta\times$ the relevant energy), so no truncation is needed.

- **CT-INT** (Rubtsov, Savkin and Lichtenstein, PRB 2005) expands in the interaction $\hat H_b = U(n_\uparrow - \alpha_\uparrow)(n_\downarrow - \alpha_\downarrow)$; Wick's theorem makes the weight a determinant of non-interacting Green's functions. Efficient at weak coupling and for clusters.
- **CT-AUX** (Gull, Werner, Parcollet and Troyer, EPL 2008) adds a Hubbard–Stratonovich field to the interaction expansion: a continuous-time DQMC (Module 39), the standard cluster-DMFT solver.
- **CT-HYB** (Werner, Comanac, de' Medici, Troyer and Millis, PRL 2006) expands in the **hybridisation** with the bath and treats the local Hamiltonian, including any interaction, exactly. Configurations are sequences of creation and annihilation operators on the impurity; the bath is integrated out into a determinant of hybridisation functions $\Delta(\tau_i^e - \tau_j^s)$, and the impurity contributes a local trace. Its expansion order is small at strong coupling, which makes it ideal for Mott and Hund's physics.

**The segment picture.** With density–density interactions, each orbital's operators alternate (create, annihilate, ...), so a configuration is a set of **segments** on the imaginary-time circle where the orbital is occupied. The local trace is simply

$$\mathrm{Tr}_{loc} = \exp\Big[\mu\sum_\sigma L_\sigma - U\,O_{\uparrow\downarrow}\Big],$$

with $L_\sigma$ the total segment length and $O$ the overlap between up and down segments. Densities, double occupancies and local moments are read directly from segment lengths and overlaps. For general interactions (spin flip, pair hopping, spin–orbit), the **matrix formulation** evaluates traces of products of local-Hamiltonian evolution operators, using conserved quantum numbers, Krylov methods or tree algorithms.

:::exercise The hybridisation function of a semicircular bath
For DMFT on the Bethe lattice at $U = 0$, the bath hybridisation is $\Delta(i\omega_n) = t^2G(i\omega_n)$ with the semicircular $G$ (half-bandwidth $D = 2t$). Write `delta_tau(beta, tau, t=0.5, nw=4000)` computing $\Delta(\tau) = \frac1\beta\sum_n e^{-i\omega_n\tau}\Delta(i\omega_n)$ for $0 < \tau < \beta$, subtracting the tail $t^2/i\omega_n$ and adding its transform $-t^2/2$ analytically. Check that $\Delta(\tau)$ is negative, symmetric about $\beta/2$ at half filling, and that $\Delta(0^+) + \Delta(\beta^-) = -t^2$.

```python starter
import numpy as np

def delta_tau(beta, tau, t=0.5, nw=4000):
    return np.zeros_like(np.asarray(tau, dtype=float))
```

```python solution
import numpy as np

def delta_tau(beta, tau, t=0.5, nw=4000):
    wn = (2 * np.arange(nw) + 1) * np.pi / beta
    D = 2 * t
    G = 2 * (1j * wn - 1j * np.sqrt(wn ** 2 + D ** 2)) / D ** 2      # semicircular G(i w_n)
    Dw = t ** 2 * G - t ** 2 / (1j * wn)                              # remove the 1/(i w) tail
    tau = np.asarray(tau, dtype=float)
    return (2 / beta) * np.real(np.exp(-1j * np.outer(tau, wn)) @ Dw) - t ** 2 / 2
```

```python tests
import numpy as np
beta = 20.0
tau = np.linspace(1e-6, beta - 1e-6, 201)
d = delta_tau(beta, tau)
check(np.all(d < 0), "Delta(tau) < 0 for a hybridisation function")
check(np.allclose(d, d[::-1], atol=1e-6), "particle-hole symmetry: Delta(tau) = Delta(beta - tau)")
check(abs(d[0] + d[-1] + 0.25) < 1e-3, f"Delta(0+) + Delta(beta-) = -t^2 = -0.25 (got {d[0] + d[-1]:.4f})")
check(d[100] > d[0], "|Delta| is smallest at beta / 2: the bath correlations decay in imaginary time")
```

**Line by line.** The Matsubara sum converges slowly because of the $1/i\omega_n$ tail of the hybridisation (its coefficient $t^2$ is the total hybridisation weight); subtracting it and adding its exact transform $-t^2/2$ (for $0 < \tau < \beta$) makes the remaining sum converge fast. The jump $\Delta(0^+) + \Delta(\beta^-) = -t^2$ is that coefficient again. In CT-HYB, every configuration's weight is a determinant built from $\Delta(\tau)$ at the differences of segment ends and starts, so an accurate, finely tabulated $\Delta(\tau)$ is the first ingredient of any solver.
:::

## 40.2 Updates and measurements

Insertion and removal of a segment (or of an operator pair) are accepted with Metropolis ratios including the proposal probabilities: for inserting a segment of maximal length $l_{max}$ into a configuration with $k$ segments, $R = \frac{\beta\,l_{max}}{k + 1}\frac{\det F'}{\det F}\frac{\mathrm{Tr}'}{\mathrm{Tr}}$. Determinant ratios and inverse-matrix updates cost $O(k^2)$ with the formulas of Module 39. Additional moves (shifts, spin flips, global swaps) ensure ergodicity, especially in ordered phases.

The Green's function is measured from the inverse hybridisation matrix $M = F^{-1}$:

$$G(\tau) = -\frac1\beta\Big\langle\sum_{ij}M_{ji}\,\tilde\delta(\tau, \tau_i^e - \tau_j^s)\Big\rangle,$$

binned on a grid or, better, projected onto **Legendre polynomials** (Boehnke et al., PRB 2011), which filters noise and gives smooth Matsubara data. **Improved estimators** for the self-energy (Hafermann, Patton and Werner, PRB 2012) reduce high-frequency noise. Two-particle Green's functions, needed for susceptibilities, vertex corrections to conductivities and diagrammatic extensions of DMFT, are measured with **worm sampling** (Gunacker et al., PRB 2015), which samples the extended configuration space of $G^{(2)}$ directly.

**Sign problems** in impurity solvers are usually mild: absent for density–density interactions, moderate for off-diagonal hybridisations (spin–orbit coupling, low-symmetry crystal fields), and reduced by basis rotations. Codes: TRIQS/CTHYB, w2dynamics, ALPS/CT-HYB, iQIST, ComCTQMC.

## 40.3 Analytic continuation: an ill-posed problem

Imaginary-time data are related to the spectral function by a Laplace-type transform,

$$G(\tau) = -\int d\omega\,K(\tau, \omega)A(\omega),\qquad K(\tau, \omega) = \frac{e^{-\tau\omega}}{1 + e^{-\beta\omega}}.$$

The kernel smooths: its singular values decay exponentially, so only a handful of combinations of $A(\omega)$ are determined by data with noise $\sigma$, and arbitrarily different spectra fit the data within errors. Continuation therefore needs **prior information**: positivity, normalisation, smoothness, and a default model.

- **Padé approximants** (Vidberg and Serene, 1977): rational interpolation of $G(i\omega_n)$. Excellent for noise-free data (Module 32's IPT), unstable for QMC noise.
- **Maximum entropy** (Jarrell and Gubernatis, *Phys. Rep.* 1996): maximise $Q = \alpha S - \chi^2/2$ with the entropy $S = -\int A\ln(A/m)$ relative to a default model $m(\omega)$; $\alpha$ is chosen by the "historic" criterion ($\chi^2 = N$), the "classic" Bayesian criterion, or by averaging over $\alpha$ (Bryan's method, 1990). Robust and the community standard, but it can over-smooth sharp features.
- **Stochastic methods**: averaging over many spectra that fit the data (Sandvik 1998; Mishchenko et al. 2000), better at sharp edges and peaks.
- **Nevanlinna** analytic continuation (Fei, Yeh and Gull, PRL 2021): enforces causality exactly, accurate for precise data.
- **Machine-learning continuation** (Fournier et al., PRL 2020): networks trained on synthetic spectra.

:::exercise How much information is in G(τ)?
Write `n_informative(beta, sigma, ntau=101)` returning the number of singular values $s_k$ of the discretised kernel $K_{ij} = K(\tau_i, \omega_j)\Delta\omega$ (with $\tau$ on a uniform grid of `ntau` points in $[0, \beta]$ and $\omega$ on 401 points in $[-6, 6]$) that exceed `sigma` times $\sqrt{n_\tau}$: a measure of how many independent features of $A(\omega)$ the data can resolve. Use the overflow-safe form of the kernel for negative $\omega$.

```python starter
import numpy as np

def n_informative(beta, sigma, ntau=101):
    return 0
```

```python solution
import numpy as np

def n_informative(beta, sigma, ntau=101):
    tau = np.linspace(0, beta, ntau); w = np.linspace(-6, 6, 401); dw = w[1] - w[0]
    T, W = np.meshgrid(tau, w, indexing="ij")
    K = np.where(W >= 0, np.exp(-T * W) / (1 + np.exp(-beta * W)), np.exp((beta - T) * W) / (np.exp(beta * W) + 1)) * dw
    s = np.linalg.svd(K, compute_uv=False)
    return int(np.sum(s > sigma * np.sqrt(ntau)))
```

```python tests
import numpy as np
n3, n4, n5 = (n_informative(20.0, s) for s in (1e-3, 1e-4, 1e-5))
check(n3 < n4 < n5, f"less noise -> more resolved features: {n3}, {n4}, {n5}")
check(n5 - n3 < 12, "but only logarithmically: a hundredfold noise reduction adds only a few features")
check(n_informative(5.0, 1e-4) <= n_informative(40.0, 1e-4), "lower temperature (longer tau range) resolves more")
check(n_informative(20.0, 1e-4) < 25, "a 101-point G(tau) carries only a couple of dozen independent numbers about A(w)")
```

**Line by line.** The two forms of the kernel avoid $e^{-\tau\omega}$ overflowing for negative $\omega$. Its singular values fall roughly exponentially, so the number above any noise floor grows only like $\ln(1/\sigma)$: QMC data with relative errors of $10^{-4}$ determine perhaps 15–20 numbers about $A(\omega)$, whatever the grid. Everything else in a continued spectrum comes from the prior (default model and entropy). This is why continued spectra must be read with care: peak positions and weights at low energy are reliable, fine structure at high energy usually is not.
:::

## 40.4 Conductivity from imaginary time

The optical conductivity follows from the current–current correlation function $\Lambda(\tau) = \langle\hat J(\tau)\hat J(0)\rangle$ by the same kind of continuation with the bosonic kernel, $\Lambda(\tau) = \int\frac{d\omega}{\pi}\frac{\omega e^{-\tau\omega}}{1 - e^{-\beta\omega}}\sigma(\omega)$. A robust shortcut for the dc conductivity, used in DQMC studies of Hubbard-model transport, is $\sigma_{dc}\approx\frac{\beta^2}{\pi}\Lambda(\tau = \beta/2)$ when $\sigma(\omega)$ is smooth on the scale $k_BT$ (Trivedi and Randeria, PRL 1995). Similarly, $-\beta G(\beta/2)/\pi$ approximates the spectral weight at the Fermi level averaged over $\sim k_BT$, a quick diagnostic of metallic versus insulating behaviour that needs no continuation. In DMFT the vertex corrections vanish (Module 32) and $\sigma$ is computed from the continued self-energy; in clusters and DQMC the full current correlation is needed.

:::quiz multi
Which statements are correct?
- [x] CT-HYB is efficient at strong coupling because the expansion order in the hybridisation stays small
- [x] Analytic continuation of noisy imaginary-time data is ill posed and needs prior information
- [ ] Padé continuation is the most reliable choice for noisy QMC data
- [x] $-\beta G(\beta/2)/\pi$ estimates the low-energy spectral weight without analytic continuation
> Padé interpolates the data exactly, noise included, and amplifies it; it is excellent for exact or nearly exact data and unstable otherwise. Maximum entropy or stochastic methods regularise the problem with a prior.
:::

## Challenge questions

1. **Average expansion order.** Why does the mean order of the CT-INT expansion grow with $U$ and $\beta$, while that of CT-HYB decreases with $U$?

:::answer Answer
In CT-INT, $\langle k\rangle = -\beta\langle\hat H_U\rangle$ (minus the interaction energy measured in the expansion), which grows with $U$ and with $\beta$; each order adds a vertex of the interaction. In CT-HYB, $\langle k\rangle = -\beta\langle\hat H_{hyb}\rangle$, the hybridisation (kinetic) energy, which shrinks at large $U$ because charge fluctuations onto and off the impurity are suppressed. Thus CT-HYB matrices stay small in Mott and Hund's regimes, while CT-INT/CT-AUX are favoured at weak coupling and for large clusters.
:::

2. **Default-model dependence.** A MaxEnt spectrum with a flat default model shows a small peak at $\omega = 5$ that disappears with a Gaussian default model of width 3. Should you trust it?

:::answer Answer
No. A feature that changes with the default model is not determined by the data; it reflects the prior. At $\omega = 5$, the kernel $e^{-\tau\omega}$ makes the data almost insensitive to spectral weight except through the normalisation and the first moments. Trust features that are stable under changes of the default model, the noise level, and the continuation method; check sum rules (moments) independently.
:::

3. **Why Legendre polynomials?** Explain why expanding $G(\tau)$ in a few dozen Legendre polynomials reduces noise without losing information.

:::answer Answer
$G(\tau)$ is smooth on $[0, \beta]$ with exponentially decaying Legendre coefficients (its non-smooth features are at the ends and are controlled by known high-frequency moments). The physical information sits in the first few tens of coefficients, while Monte Carlo noise spreads evenly over all coefficients. Truncating the expansion discards mostly noise. It is the same logic as the singular-value analysis of the kernel: only a limited number of components carry information.
:::

## Plan your project: maximum-entropy analytic continuation

You will continue synthetic imaginary-time data for a correlated-metal spectral function, a quasiparticle peak at $\omega = 0$ (weight 0.3, width 0.3) plus Hubbard bands at $\pm2.5$ (weights 0.35, width 0.6), at $\beta = 20$, with Gaussian noise of $10^{-3}$, $10^{-4}$ and $10^{-5}$, using Bryan's maximum-entropy algorithm, and compare with Padé on the same noisy data.

**What to build.**

1. The kernel on 101 τ points and 401 ω points in $[-6, 6]$; $D(\tau) = -G(\tau) = \int KA$.
2. Bryan's algorithm: SVD of the kernel restricted to non-negligible singular values; parametrise $A = m\,e^{Vu}$ in the singular space; for each $\alpha$ solve $\alpha u + S U^T(KA - D)/\sigma^2 = 0$ by Newton iterations with a Levenberg–Marquardt step limit.
3. A sweep of $\alpha$ from $10^3$ down to $10^{-3}$; the "historic" choice $\chi^2 = N_\tau$.
4. Errors against the true spectrum; a Padé continuation from Matsubara data computed from the same noisy $G(\tau)$ for comparison.

**Plan before you code.** Why parametrise in the singular space? What happens as $\alpha\to0$? What is the role of the default model?

**Milestones.** (1) Kernel and synthetic data. (2) MaxEnt at fixed α. (3) α selection. (4) Comparison with the truth and with Padé.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

beta, ntau = 20.0, 101
tau = np.linspace(0, beta, ntau); w = np.linspace(-6, 6, 401); dw = w[1] - w[0]
T, W = np.meshgrid(tau, w, indexing="ij")
K = np.where(W >= 0, np.exp(-T * W) / (1 + np.exp(-beta * W)), np.exp((beta - T) * W) / (np.exp(beta * W) + 1)) * dw

gauss = lambda c, s: np.exp(-(w - c) ** 2 / (2 * s * s)) / (np.sqrt(2 * np.pi) * s)
A_true = 0.3 * gauss(0, 0.3) + 0.35 * gauss(-2.5, 0.6) + 0.35 * gauss(2.5, 0.6)
D_exact = K @ A_true                                     # D = -G(tau)

def maxent(D, sig, m, alphas):
    U, S, Vt = np.linalg.svd(K, full_matrices=False)
    s = int(np.sum(S > 1e-10 * S[0])); U, S, V = U[:, :s], S[:s], Vt[:s].T
    u = np.zeros(s); results = []
    for a in alphas:                                     # from large alpha (near the default) to small
        for it in range(500):
            A = m * np.exp(V @ u)
            g = S * (U.T @ (K @ A - D)) / sig ** 2       # gradient of chi^2/2 in singular space
            M = np.diag(S ** 2 / sig ** 2); Tm = V.T @ (A[:, None] * V)
            lm = 0.0
            while True:                                  # Levenberg-Marquardt: limit the step size
                du = np.linalg.solve((a + lm) * np.eye(s) + M @ Tm, -a * u - g)
                if du @ Tm @ du <= 0.2 * m.sum() or lm > 1e8:
                    break
                lm = a if lm == 0 else 10 * lm
            u += du
            if np.max(abs(du)) < 1e-9:
                break
        A = m * np.exp(V @ u)
        results.append((a, np.sum((K @ A - D) ** 2) / sig ** 2, A.copy()))
    return results

def pade_from_tau(D):                                    # G(i w_n) by trapezoidal Fourier transform, then Pade
    wn = (2 * np.arange(40) + 1) * np.pi / beta; z = 1j * wn
    Giw = np.trapezoid(-D[None, :] * np.exp(1j * np.outer(wn, tau)), tau, axis=1)
    n = len(z); g = np.zeros((n, n), dtype=complex); g[0] = Giw
    for p in range(1, n):
        g[p, p:] = (g[p - 1, p - 1] - g[p - 1, p:]) / ((z[p:] - z[p - 1]) * g[p - 1, p:])
    a = np.diag(g); x = w + 0.05j
    A0, A1, B0, B1 = 0, a[0], 1, 1
    for i in range(1, n):
        A0, A1 = A1, A1 + (x - z[i - 1]) * a[i] * A0
        B0, B1 = B1, B1 + (x - z[i - 1]) * a[i] * B0
    return -np.imag(A1 / B1) / np.pi

i0, i1 = np.argmin(abs(w)), np.argmin(abs(w - 2.5))
m = np.full(len(w), 1 / 12)                              # flat default model on [-6, 6]
for sig in (1e-3, 1e-4, 1e-5):
    D = D_exact + sig * np.random.default_rng(0).standard_normal(ntau)
    res = maxent(D, sig, m, 10 ** np.linspace(3, -3, 30))
    a, chi2, A = min(res, key=lambda r: abs(r[1] - ntau))          # historic criterion
    Ap = pade_from_tau(D)
    print(f"sigma = {sig:.0e}: alpha = {a:.2e}, chi2/N = {chi2 / ntau:.2f}; MaxEnt A(0) = {A[i0]:.3f}, A(2.5) = {A[i1]:.3f}"
          f" (true {A_true[i0]:.3f}, {A_true[i1]:.3f}); L1 error MaxEnt {np.sum(abs(A - A_true)) * dw:.3f},"
          f" Pade {np.sum(abs(Ap - A_true)) * dw:.2f}")
```

**Data.** The kernel uses the overflow-safe form; the synthetic spectrum is normalised to one, and the data $D = -G(\tau)$ get independent Gaussian noise of known size.

**Bryan's algorithm.** The maximum of $\alpha S - \chi^2/2$ satisfies $\alpha\ln(A/m) = -K^T\partial(\chi^2/2)/\partial(KA)$, so $\ln(A/m)$ lies in the range of $K^T$: the space of right singular vectors. Writing $A = m\,e^{Vu}$ reduces the problem to $s$ unknowns (here about 30) and keeps $A$ positive automatically. Newton's equation in this space is $(\alpha + \mathcal M\mathcal T)\delta u = -\alpha u - g$; the Levenberg–Marquardt parameter limits steps that would change $A$ too much. Starting at large $\alpha$ (where $A\approx m$) and decreasing $\alpha$ gradually gives good initial guesses.

**α selection.** The historic criterion picks the $\alpha$ for which $\chi^2$ equals the number of data points: fit to the noise level, no better.

**Results.** With noise $10^{-3}$ MaxEnt gets the three-peak structure qualitatively, but underestimates the quasiparticle peak (0.33 against 0.40) and the Hubbard-band maxima (0.14 against 0.23), smearing weight between them; L1 error about 0.42. At $10^{-4}$ it is close (0.39 and 0.22; error 0.08); at $10^{-5}$ better still (error 0.05). Padé from the same data has L1 errors of 0.88, 0.48 and 0.34, four to seven times worse than MaxEnt at each noise level: it interpolates the noise (and the errors of transforming a 101-point $G(\tau)$ to Matsubara frequencies), producing spurious structure. Gains come slowly with lower noise, as the singular-value count of Exercise 40.3 predicted. QMC practitioners therefore spend computer time on reducing noise and check continued spectra against sum rules and alternative methods.
:::

## The research frontier

- **Real-frequency solvers**: inchworm and real-time diagrammatic QMC, tensor-network and quantics-tensor-train solvers that avoid analytic continuation (Module 41).
- **Compact representations**: intermediate representation (IR basis) and discrete Lehmann representation of Green's functions, which compress imaginary-time data and make continuation and diagrammatics more robust (Shinaoka et al. 2017; Kaye, Chen and Parcollet 2022).
- **Better continuation**: Nevanlinna–Carathéodory methods for matrix-valued and bosonic functions, Bayesian and ML-based approaches with uncertainty quantification.
- **Multi-orbital solvers for materials**: CT-HYB with spin–orbit coupling and full Coulomb interaction for 4d/5d and f-electron materials; sign-problem mitigation by basis optimisation.

**Read next.** Gull, Millis, Lichtenstein, Rubtsov, Troyer and Werner, "Continuous-time Monte Carlo methods for quantum impurity models", *Rev. Mod. Phys.* 83, 349 (2011). Jarrell and Gubernatis, "Bayesian inference and the analytic continuation of imaginary-time quantum Monte Carlo data", *Phys. Rep.* 269, 133 (1996). Bryan, *Eur. Biophys. J.* 18, 165 (1990).
