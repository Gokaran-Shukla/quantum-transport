---
title: "Machine Learning for Electronic Structure and Quantum Transport"
part: Part VII · Practice
focus: ★★ Important
time: 7 h
summary: Where data-driven methods help, and where they mislead. Descriptors and representations of atomic structure; machine-learned interatomic potentials and their use in transport geometries and electron–phonon calculations; machine-learned Hamiltonians and Green's functions (DeepH, equivariant networks) for large-scale NEGF; learning density functionals; Gaussian-process surrogates, uncertainty, active learning and Bayesian optimisation for device and materials design; neural-network quantum states; machine learning for analytic continuation and impurity solvers; validation, extrapolation and physical constraints. Project - Bayesian optimisation of a resonant-tunnelling structure with a Gaussian-process surrogate written from scratch, compared with grid and random search.
---

Every method in this course is expensive somewhere: DFT for large interfaces, NEGF for long devices, GW and DMFT for correlated materials, QMC for anything fermionic. Machine learning (ML) is now used at each step to replace expensive evaluations by fast surrogates trained on accurate data. Used well, it extends first-principles transport to length and time scales that were out of reach; used badly, it extrapolates confidently into nonsense. This module surveys the main uses and builds two core tools from scratch: Gaussian-process regression with uncertainty and Bayesian optimisation.

## 42.1 Representations and machine-learned potentials

ML models of atomic systems need **representations** that respect the symmetries of physics: invariance to translation, rotation, permutation of identical atoms, and locality. Hand-crafted descriptors (Behler–Parrinello symmetry functions, SOAP, ACE) and **equivariant message-passing networks** (NequIP, MACE, Allegro) build energies as sums of atomic contributions from local environments. Trained on DFT (or CCSD(T)) energies and forces, **machine-learned interatomic potentials** (MLIPs) reach near-DFT accuracy at a cost close to classical force fields. For transport they provide: relaxed geometries of large contacts and interfaces, finite-temperature structural disorder for transport averages, molecular dynamics of junctions under bias and heating, phonons and anharmonic thermal conductivity, and **universal potentials** (MACE-MP-0, CHGNet, GNoME/M3GNet-type models) for high-throughput screening. Active learning, adding configurations where the model is uncertain, is essential for robustness.

## 42.2 Machine-learned Hamiltonians and electronic responses

Learning the electronic **Hamiltonian** rather than the energy gives access to bands, Green's functions and transport. Because the DFT Hamiltonian in a localised basis (or Wannier functions, Module 21) is nearsighted, its matrix blocks depend only on local environments; equivariant networks predict them (**DeepH**: Li et al., *Nature Comput. Sci.* 2022; DeepH-E3; MACE-H; SchNOrb), enabling NEGF on systems with 10⁴–10⁵ atoms (twisted multilayers, amorphous interfaces, large devices) at near-DFT accuracy. Related targets: electron–phonon matrix elements, Born charges, polarisabilities, and spin–orbit Hamiltonians for Berry-curvature and orbital responses. **Learned functionals**: DM21 (Kirkpatrick et al., Science 2021) learned fractional-charge and fractional-spin constraints and reduced delocalisation error, a direct improvement for level alignment in junctions (Modules 22–23); learned kinetic-energy functionals target orbital-free DFT. Constraints such as exact conditions, size consistency and symmetry are what make these models transferable.

:::exercise Learning hoppings from bands
A one-band crystal (lattice constant 1) has $\varepsilon(k) = \varepsilon_0 - 2\sum_{R = 1}^{R_{max}}t_R\cos(kR)$. Given noisy band energies on random $k$ points, write `fit_hoppings(k, E, Rmax)` returning $(\varepsilon_0, t_1, \ldots, t_{R_{max}})$ by linear least squares with the features $\{1, -2\cos(kR)\}$, and `predict(params, k)`. This is the simplest "machine-learned Hamiltonian": a linear model whose features encode the symmetry (inversion and lattice periodicity).

```python starter
import numpy as np

def fit_hoppings(k, E, Rmax):
    return np.zeros(Rmax + 1)

def predict(params, k):
    return np.zeros_like(np.asarray(k, dtype=float))
```

```python solution
import numpy as np

def features(k, Rmax):
    k = np.asarray(k, dtype=float)
    return np.column_stack([np.ones_like(k)] + [-2 * np.cos(k * R) for R in range(1, Rmax + 1)])

def fit_hoppings(k, E, Rmax):
    return np.linalg.lstsq(features(k, Rmax), np.asarray(E, dtype=float), rcond=None)[0]

def predict(params, k):
    return features(k, len(params) - 1) @ params
```

```python tests
import numpy as np
rng = np.random.default_rng(0)
true = np.array([0.3, 1.0, -0.15, 0.04])
k = rng.uniform(-np.pi, np.pi, 60)
E = predict(true, k) + 0.002 * rng.standard_normal(60)
p = fit_hoppings(k, E, 3)
check(np.allclose(p, true, atol=3e-3), f"recovered (e0, t1, t2, t3) = {np.round(p, 4)}")
kk = np.linspace(-np.pi, np.pi, 200)
check(np.max(abs(predict(p, kk) - predict(true, kk))) < 0.01, "the fitted band interpolates everywhere")
p8 = fit_hoppings(k[:12], E[:12], 8)
check(np.max(abs(predict(p8, kk) - predict(true, kk))) > 0.01, "too many parameters for the data: overfitting appears between the training points")
```

**Line by line.** The features are exactly the Fourier components allowed by inversion symmetry, so the model is linear in the hoppings and least squares is the optimal fit for Gaussian noise. With 60 points and 4 parameters the hoppings are recovered to the noise level and the band is correct everywhere. With 12 points and 9 parameters the model fits the noise and oscillates between data points: the bias–variance trade-off that every ML model must manage, here visible in a model with physical parameters. Regularisation (ridge regression) or a prior on the decay of $t_R$ (Module 21's exponential localisation) would fix it.
:::

## 42.3 Surrogates with uncertainty: Gaussian processes

For expensive scalar functions of a few parameters (a conductance as a function of gate voltages and geometry, a band gap versus composition, an SOT efficiency versus layer thicknesses), **Gaussian-process regression** gives a surrogate with calibrated uncertainty. A GP prior with covariance $k(\mathbf x, \mathbf x') = \sigma_f^2\exp(-|\mathbf x - \mathbf x'|^2/2\ell^2)$ conditioned on data $(X, \mathbf y)$ gives the posterior mean and variance at new points:

$$\mu(\mathbf x_*) = \mathbf k_*^T(K + \sigma_n^2I)^{-1}\mathbf y,\qquad\sigma^2(\mathbf x_*) = k(\mathbf x_*, \mathbf x_*) - \mathbf k_*^T(K + \sigma_n^2I)^{-1}\mathbf k_*.$$

The variance is what makes GPs useful for **active learning** (evaluate where the model is unsure) and **Bayesian optimisation** (balance exploiting good regions with exploring uncertain ones through an acquisition function such as expected improvement). The same idea underlies uncertainty-aware MLIPs and on-the-fly learning during molecular dynamics.

:::exercise Gaussian-process regression from scratch
Write `gp_predict(X, y, Xs, ell, sf=1.0, sn=1e-6)` returning the posterior mean and standard deviation at `Xs` for a zero-mean GP with the squared-exponential kernel (arrays of shape `(n, d)`), using a Cholesky factorisation. Test it on $\sin x$ sampled at 8 points in $[0, 2\pi]$.

```python starter
import numpy as np

def gp_predict(X, y, Xs, ell, sf=1.0, sn=1e-6):
    return np.zeros(len(Xs)), np.ones(len(Xs))
```

```python solution
import numpy as np

def kern(A, B, ell, sf):
    d2 = (((A[:, None, :] - B[None, :, :]) / ell) ** 2).sum(-1)
    return sf ** 2 * np.exp(-0.5 * d2)

def gp_predict(X, y, Xs, ell, sf=1.0, sn=1e-6):
    K = kern(X, X, ell, sf) + sn ** 2 * np.eye(len(X))
    L = np.linalg.cholesky(K)
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, y))
    Ks = kern(Xs, X, ell, sf)
    mu = Ks @ alpha
    v = np.linalg.solve(L, Ks.T)
    var = sf ** 2 - np.sum(v * v, axis=0)
    return mu, np.sqrt(np.clip(var, 0, None))
```

```python tests
import numpy as np
X = np.linspace(0, 2 * np.pi, 8)[:, None]; y = np.sin(X[:, 0])
Xs = np.linspace(0, 2 * np.pi, 101)[:, None]
mu, sd = gp_predict(X, y, Xs, ell=1.2)
check(np.max(abs(mu - np.sin(Xs[:, 0]))) < 0.02, "8 samples are enough to learn sin x to 2 %")
mu_t, sd_t = gp_predict(X, y, X, ell=1.2)
check(np.max(sd_t) < 1e-3 and np.max(abs(mu_t - y)) < 1e-6, "the posterior passes through the data with ~zero uncertainty there")
far, sdf = gp_predict(X, y, np.array([[12.0]]), ell=1.2)
check(sdf[0] > 0.99 and abs(far[0]) < 0.05, "far from the data the GP reverts to the prior: mean 0, full uncertainty")
```

**Line by line.** The Cholesky factor gives the weights $\alpha = (K + \sigma_n^2I)^{-1}\mathbf y$ stably; the posterior mean is a kernel-weighted combination of the training targets, and the variance subtracts the information the data carry about each new point. The last test is the most important property: away from the data the GP says "I don't know" (prior mean, prior variance) instead of extrapolating confidently, which neural networks typically do not.
:::

## 42.4 Neural networks for many-body physics

- **Neural-network quantum states** (Carleo and Troyer, Science 2017): restricted Boltzmann machines, autoregressive and transformer networks as variational wavefunctions for spin and fermion lattice models, optimised by stochastic reconfiguration (Module 38); FermiNet and PauliNet for molecules; studies of frustrated magnets and the Hubbard model.
- **Analytic continuation and solvers**: networks mapping $G(\tau)$ to $A(\omega)$ (Module 40), surrogate impurity solvers for DMFT, and learning self-energies or $U$ values across materials (Module 23).
- **Inverse design**: generative models (diffusion models for crystals, MatterGen) proposing materials with target properties such as band gaps, magnetic order or large anomalous and orbital Hall responses, validated by DFT.
- **Data**: the Materials Project, OQMD, AFLOW, JARVIS, C2DB and NOMAD provide DFT data; transport-specific data (conductivities, mobilities, Hall responses) remain scarcer, and dataset biases (functional, convergence settings) propagate into models.

**Pitfalls.** Interpolation inside the training distribution is easy; extrapolation (new chemistries, larger strains, interfaces absent from training) is where ML fails silently. Physical constraints (symmetry, sum rules, causality, size extensivity), uncertainty estimates, out-of-distribution tests and validation against first-principles calculations for every claimed discovery are non-negotiable.

:::quiz multi
Which statements are correct?
- [x] Equivariant networks build rotational symmetry into predictions of vectors, tensors and Hamiltonian blocks
- [x] A Gaussian process reverts to its prior far from the training data, signalling its uncertainty
- [ ] A machine-learned potential trained on bulk crystals is reliable for the interface of two materials it has never seen
- [x] ML Hamiltonians allow NEGF calculations on systems too large for direct DFT
> Transferability to unseen environments (interfaces, defects, new compositions) must be tested, not assumed; active learning adds such configurations to the training set when the model is uncertain.
:::

## Challenge questions

1. **Why nearsightedness matters.** Why can a network predict Hamiltonian matrix blocks from local environments but not, in general, total band gaps?

:::answer Answer
Kohn's nearsightedness principle says the one-particle density matrix and the Hamiltonian in a localised basis depend on the local environment, decaying exponentially (insulators) or algebraically (metals) with distance. A model that sees a sphere of a few ångströms around each pair of atoms can therefore predict each block. A band gap is a global property: the eigenvalue of the whole Hamiltonian, sensitive to long-range order, defects and quantum confinement. Predicting the local blocks and diagonalising gives the gap correctly; predicting the gap directly from local descriptors must learn the global diagonalisation implicitly and transfers poorly.
:::

2. **Expected improvement.** Why does the expected-improvement acquisition function balance exploration and exploitation?

:::answer Answer
$\mathrm{EI}(\mathbf x) = \mathbb E[\max(0, f(\mathbf x) - f_{best})] = (\mu - f_{best})\Phi(z) + \sigma\phi(z)$ with $z = (\mu - f_{best})/\sigma$. The first term is large where the predicted mean beats the current best (exploitation); the second is large where the uncertainty is large (exploration), since a broad posterior has a chance of exceeding the best even with a mediocre mean. As points are sampled, uncertainty falls there and EI moves on, which drives the search to the global optimum with few evaluations.
:::

3. **Data bias.** A model trained on PBE band gaps predicts gaps for new materials. What systematic error do you expect, and how would you correct it?

:::answer Answer
PBE underestimates gaps (Module 17), typically by 30–50 % for semiconductors, more for oxides. The model learns PBE, not experiment, so its predictions inherit this bias. Corrections: train on a smaller set of hybrid-functional or GW gaps, or learn the difference between PBE and the better method ("Δ-learning") on a small accurate dataset and apply it on top of cheap PBE data; validate against experiment where available.
:::

## Plan your project: Bayesian optimisation of a resonant-tunnelling structure

You will optimise a double-barrier tight-binding structure (3 barrier sites of height $V_b$, an 8-site well of depth $V_w$, 3 barrier sites, ideal 1D leads with hopping 1) to maximise the average transmission in a window $E\in[-1.23, -1.17]$, treating each transmission calculation as an expensive black box. You will compare Bayesian optimisation with 30 evaluations to random search with 30 and to a 41 × 41 grid.

**What to build.**

1. The objective $f(V_b, V_w)$ with `qt.transmission_1d` on 13 energies in the window; parameters scaled to the unit square ($V_b\in[0.2, 1.5]$, $V_w\in[0, 1.5]$).
2. A GP surrogate (Exercise 42.3, length scale 0.15, centred targets) and the expected-improvement acquisition, maximised over a dense candidate grid.
3. The loop: 5 random initial points, then 25 acquisition-driven evaluations; track the best value.
4. Baselines: 30 random evaluations and the full grid.

**Plan before you code.** Why average over a window rather than evaluate at one energy? What does the length scale encode? Why might EI need a small exploration bonus?

**Milestones.** (1) Objective and grid map. (2) GP fit. (3) Acquisition loop. (4) Comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt
from math import erf

E0 = -1.2; Es = np.linspace(E0 - 0.03, E0 + 0.03, 13)
lo, hi = np.array([0.2, 0.0]), np.array([1.5, 1.5])

def objective(u):                                    # u in the unit square
    Vb, Vw = lo + (hi - lo) * u
    eps = np.r_[np.full(3, Vb), np.full(8, -Vw), np.full(3, Vb)]
    return float(np.mean([qt.transmission_1d(E, eps) for E in Es]))

def kern(A, B, ell):
    return np.exp(-0.5 * (((A[:, None, :] - B[None, :, :]) / ell) ** 2).sum(-1))

def gp(X, y, Xs, ell=0.15, sn=1e-3):
    ym = y.mean(); L = np.linalg.cholesky(kern(X, X, ell) + sn ** 2 * np.eye(len(X)))
    a = np.linalg.solve(L.T, np.linalg.solve(L, y - ym)); Ks = kern(Xs, X, ell)
    v = np.linalg.solve(L, Ks.T)
    return Ks @ a + ym, np.sqrt(np.clip(1 - np.sum(v * v, 0), 1e-12, None))

def expected_improvement(mu, sd, best, xi=0.01):
    z = (mu - best - xi) / sd
    Phi = 0.5 * (1 + np.vectorize(erf)(z / np.sqrt(2))); phi = np.exp(-z * z / 2) / np.sqrt(2 * np.pi)
    return (mu - best - xi) * Phi + sd * phi

cand = np.stack(np.meshgrid(np.linspace(0, 1, 41), np.linspace(0, 1, 41)), -1).reshape(-1, 2)
grid_vals = np.array([objective(u) for u in cand])
print(f"grid search: 1681 evaluations, best {grid_vals.max():.4f} at (Vb, Vw) = {np.round(lo + (hi - lo) * cand[np.argmax(grid_vals)], 3)}")

rng = np.random.default_rng(0)
X = rng.random((5, 2)); y = np.array([objective(u) for u in X])
for it in range(25):
    mu, sd = gp(X, y, cand)
    xn = cand[np.argmax(expected_improvement(mu, sd, y.max()))]
    X = np.vstack([X, xn]); y = np.r_[y, objective(xn)]
    if (it + 6) % 5 == 0:
        print(f"Bayesian optimisation: {it + 6:2d} evaluations, best so far {y.max():.4f}")
best = lo + (hi - lo) * X[np.argmax(y)]
print(f"BO optimum (Vb, Vw) = {np.round(best, 3)}")
rand = np.array([objective(u) for u in rng.random((30, 2))])
print(f"random search: 30 evaluations, best {rand.max():.4f}")
```

**Objective.** A single energy would reward infinitely narrow resonances that no real device can use and makes the landscape spiky; averaging over a 60 meV window rewards resonances that are well aligned and not too narrow, and makes the function smooth enough to learn.

**Surrogate.** The GP is fitted to centred values; the length scale 0.15 (in unit-square coordinates) says that the transmission changes appreciably over about 15 % of each parameter range, which matches the widths of resonance ridges in the grid map.

**Acquisition.** Expected improvement with a small margin $\xi$ favours points likely to beat the best value by at least 0.01 and, through the $\sigma\phi(z)$ term, points where the surrogate is unsure.

**Results.** The grid search needs 1681 evaluations to find a maximum of 0.998: there are resonance ridges where the well state aligns with the window. Bayesian optimisation reaches 0.98 after 10 evaluations and 0.994 after 30. Random search with the same 30 evaluations reaches about 0.94, because the high-transmission region is a narrow ridge in parameter space. For a real first-principles objective (a DFT+NEGF calculation costing hours), saving a factor of 50 in evaluations is the difference between feasible and infeasible design.
:::

## The research frontier

- **Foundation models for materials**: universal MLIPs and Hamiltonian models trained on millions of DFT calculations, fine-tuned for interfaces, defects and devices; their uncertainty quantification and failure modes.
- **End-to-end differentiable transport**: automatic differentiation through tight-binding/NEGF pipelines to optimise device geometries and materials parameters by gradient descent, combined with ML Hamiltonians.
- **ML for correlated materials**: learning DMFT self-energies, cRPA interactions and Hubbard parameters across materials families (kagome metals, nickelates) for high-throughput correlated-materials screening.
- **Autonomous laboratories**: closed-loop Bayesian optimisation coupling first-principles predictions with automated synthesis and transport measurement.

**Read next.** Rasmussen and Williams, *Gaussian Processes for Machine Learning* (MIT Press, 2006; free online). Behler, "Four generations of high-dimensional neural network potentials", *Chem. Rev.* 121, 10037 (2021). Li et al., "Deep-learning density functional theory Hamiltonian for efficient ab initio electronic-structure calculation", *Nature Comput. Sci.* 2, 367 (2022). Carleo et al., "Machine learning and the physical sciences", *Rev. Mod. Phys.* 91, 045002 (2019).
