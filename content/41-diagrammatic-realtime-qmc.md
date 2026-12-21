---
title: "Diagrammatic and Real-Time Quantum Monte Carlo"
part: Part VI · Quantum Monte Carlo
focus: ★ Advanced
time: 7 h
summary: Sampling Feynman diagrams themselves, and the hardest frontier: real time out of equilibrium. Diagrammatic Monte Carlo (Prokof'ev–Svistunov): configuration spaces of diagrams of all orders, updates that change topology and order, normalisation, the Fröhlich polaron; bold-line and skeleton diagrammatics, connected-determinant DiagMC for the Hubbard model and resummation of divergent series; the dynamical sign problem of real-time path integrals; Keldysh-contour QMC for nonequilibrium transport through impurities; the inchworm algorithm and its sign-problem reduction; influence functionals and tensor-network alternatives; what these methods have revealed about nonequilibrium Kondo physics. Project - diagrammatic Monte Carlo for a polaron on a single site, sampling diagrams of all orders and reproducing the exact Green's function and polaron energy.
---

The QMC methods so far sample configurations of particles or auxiliary fields. **Diagrammatic Monte Carlo** (DiagMC) goes one level more abstract: it samples the terms of a perturbation series, Feynman diagrams of all orders and topologies, as configurations of a Markov chain. It works directly in the thermodynamic limit and for continuous variables, and it can access regimes where series must be resummed. The same idea on the Keldysh contour gives **real-time QMC** for quantum transport out of equilibrium, where the oscillating phases of $e^{-iHt}$ produce a *dynamical* sign problem; the inchworm algorithm and related methods tame it for impurity problems.

## 41.1 Sampling diagrams

Consider a quantity defined by a series of multidimensional integrals of different orders,

$$Q(y) = \sum_{n = 0}^\infty\sum_{\xi_n}\int dx_1\cdots dx_n\,D_n(\xi_n, y, x_1, \ldots, x_n),$$

with $\xi_n$ labelling diagram topologies at order $n$. DiagMC (Prokof'ev and Svistunov, PRL 1998) treats $(n, \xi_n, y, \{x\})$ as one configuration with weight $|D|$ and builds a Markov chain with **updates that change the order** (add or remove a line together with its integration variables), updates that change topology, and updates of the external variable $y$. Detailed balance requires including the proposal densities for the new variables, exactly as in the segment insertions of CT-HYB (Module 40, which is itself a diagrammatic method for the partition function). **Normalisation** uses a sector with a known value (usually the zeroth-order diagram): $Q(y)$ follows from the ratio of histograms. The method shines for the **Fröhlich polaron** (Prokof'ev and Svistunov 1998; Mishchenko et al., PRB 2000), where it gave numerically exact polaron energies, effective masses and spectral functions at all couplings, and for the **unitary Fermi gas** (Van Houcke et al., *Nature Phys.* 2012), via bold diagrammatics.

**Bold-line and skeleton diagrams** use fully dressed propagators $G$ and $W$ in the diagrams, sampled self-consistently, which drastically reduces the number of diagrams but raises questions of convergence to the wrong solution (Kozik, Ferrero and Georges, PRL 2015). **Connected-determinant DiagMC** (CDet; Rossi, PRL 2017) sums all connected diagrams of order $n$ at once with determinants, at cost $3^n$ instead of $n!$, and has produced controlled results for the 2D Hubbard model at weak to moderate coupling, including signatures of the pseudogap in the thermodynamic limit. Since series in $U$ have finite radii of convergence, conformal maps and other resummations extend them.

:::exercise The single-arch integral
For a single site with electron propagator $G_0(\tau) = e^{-\varepsilon\tau}$ and phonon propagator $D(\tau) = e^{-\omega\tau}$ (zero temperature, coupling $g$), every diagram of order $n$ is a set of $n$ phonon arches $(t_1 < t_2)$ inside $[0, \tau]$, and because the site has no dispersion the diagrams factorise: $G(\tau) = G_0(\tau)\exp[g^2I(\tau)]$ with

$$I(\tau) = \int_0^\tau dt_1\int_{t_1}^\tau dt_2\,e^{-\omega(t_2 - t_1)} = \frac\tau\omega - \frac{1 - e^{-\omega\tau}}{\omega^2}.$$

Write `arch_integral(tau, w, n=2000)` evaluating $I$ by a double midpoint sum and `G_exact(tau, eps, g, w)`. Check that the long-time decay rate of $G$ is the polaron energy $E_p = \varepsilon - g^2/\omega$.

```python starter
import numpy as np

def arch_integral(tau, w, n=2000):
    return 0.0

def G_exact(tau, eps, g, w):
    return np.exp(-eps * np.asarray(tau))
```

```python solution
import numpy as np

def arch_integral(tau, w, n=2000):
    h = tau / n
    t = (np.arange(n) + 0.5) * h
    T1, T2 = np.meshgrid(t, t, indexing="ij")
    return float(np.sum(np.where(T2 > T1, np.exp(-w * (T2 - T1)), np.where(T2 == T1, 0.5, 0.0))) * h * h)

def G_exact(tau, eps, g, w):
    tau = np.asarray(tau, dtype=float)
    return np.exp(-eps * tau + g * g * (tau / w - (1 - np.exp(-w * tau)) / w ** 2))
```

```python tests
import numpy as np
for tau, w in ((1.0, 1.0), (3.0, 0.5), (5.0, 2.0)):
    exact = tau / w - (1 - np.exp(-w * tau)) / w ** 2
    check(abs(arch_integral(tau, w) - exact) < 2e-3 * max(1, exact), f"I({tau}, {w}) = {exact:.4f}")
t = np.array([20.0, 30.0])
rate = -np.diff(np.log(G_exact(t, 0.5, 0.6, 1.0)))[0] / 10
check(abs(rate - (0.5 - 0.36)) < 1e-9, "the long-time decay rate is the polaron energy eps - g^2 / w")
check(abs(G_exact(0.0, 0.5, 0.6, 1.0) - 1) < 1e-15, "G(0) = 1")
```

**Line by line.** On the diagonal of the double midpoint grid ($t_1 = t_2$) the cell is cut in half by the ordering constraint, so it gets weight one half; without that the sum would carry an $O(h)$ error. The exponential form is the sum over all sets of arches: $n$ arches give $(g^2I)^n/n!$ because the arches are indistinguishable once their endpoints are integrated. At long times $g^2I\approx g^2\tau/\omega$, so the energy shifts by $-g^2/\omega$ (the polaron binding energy) and a quasiparticle weight $Z = e^{-g^2/\omega^2}$ appears as the prefactor. The project samples exactly these diagrams stochastically, which then generalises to dispersive lattices where no closed form exists.
:::

## 41.2 Real time and the dynamical sign problem

Transport out of equilibrium needs real-time evolution on the **Keldysh contour** (Module 09): a forward branch $e^{-i\hat Ht}$ and a backward branch $e^{+i\hat Ht}$, and possibly an imaginary-time branch for the initial state. A diagrammatic or path-integral expansion along the contour produces weights with **phases** $e^{i\phi}$ rather than signs; averaging them gives an exponentially small result with exponentially large relative noise, growing with both the simulated time and the expansion order: the **dynamical sign problem**.

Strategies:

- **Real-time CT-QMC** (Mühlbacher and Rabani, PRL 2008; Werner, Oka and Millis, PRB 2009) for the nonequilibrium Anderson model: feasible up to times of order a few $\hbar/\Gamma$, enough to reach steady states at moderate interactions.
- **The inchworm algorithm** (Cohen, Cohen, Gull, Reichman and Millis, PRL 2015) builds the propagator for longer times from previously computed shorter-time propagators, re-summing large classes of diagrams; the sign problem then grows polynomially rather than exponentially in time, opening the Kondo regime out of equilibrium (Antipov et al. 2017; Erpenbeck et al. 2023).
- **Diagrammatic QMC directly in the steady state** (Profumo, Groth, Messio, Parcollet and Waintal, PRB 2015): sample the series for the current in powers of $U$ with Keldysh determinants, with series resummation, giving nonequilibrium Kondo current–voltage curves of quantum dots (Bertrand et al., PRX 2019).
- **Alternatives**: influence-functional tensor networks (Thoenniss, Lerose and Abanin 2023), hierarchical equations of motion, and time-dependent NRG and DMRG (Modules 31, 36).

:::exercise A toy dynamical sign problem
The real-time Gaussian integral $\langle e^{itx^2/2}\rangle_{x\sim\mathcal N(0, 1)} = (1 - it)^{-1/2}$ has magnitude $(1 + t^2)^{-1/4}$, and for $N$ independent such variables the average phase factorises, $(1 - it)^{-N/2}$. Write `phase_average(t, N, samples=200000, seed=0)` estimating $\langle\prod_{k = 1}^Ne^{itx_k^2/2}\rangle$ by direct sampling, returning `(estimate, standard_error)` (complex estimate, real error from the scatter of the complex samples). Show that the relative error grows exponentially with $N$ at fixed $t$.

```python starter
import numpy as np

def phase_average(t, N, samples=200000, seed=0):
    return 0j, 0.0
```

```python solution
import numpy as np

def phase_average(t, N, samples=200000, seed=0):
    rng = np.random.default_rng(seed)
    x = rng.standard_normal((samples, N))
    ph = np.exp(1j * t * np.sum(x * x, axis=1) / 2)
    return ph.mean(), float(np.std(ph) / np.sqrt(samples))
```

```python tests
import numpy as np
t = 1.0
est, err = phase_average(t, 2)
check(abs(est - (1 - 1j * t) ** -1.0) < 5 * err, f"N = 2: {est:.4f} vs exact {(1 - 1j * t) ** -1.0:.4f}")
rel = []
for N in (2, 8, 16):
    est, err = phase_average(t, N)
    rel.append(err / abs((1 - 1j * t) ** (-N / 2)))
check(rel[0] < rel[1] < rel[2], f"relative errors {np.round(rel, 4)} grow with N")
check(rel[2] / rel[1] > 3, "and they grow exponentially: like (1 + t^2)^(N/4)")
```

**Line by line.** Each sample has modulus one, so the standard deviation of the estimator stays near $1/\sqrt{M}$, while the exact average shrinks as $(1 + t^2)^{-N/4}$. The relative error therefore grows as $(1 + t^2)^{N/4}/\sqrt M$: doubling the "size" $N$ (the number of time slices or diagram vertices) squares the number of samples needed. A real-time path integral of a many-body system has $N\propto t\times$ (system size), the same structure as the fermion sign problem of Module 39 but with continuous phases, which is why deterministic resummations (inchworm, tensor-network influence functionals) are essential.
:::

:::quiz multi
Which statements are correct?
- [x] Diagrammatic Monte Carlo samples diagram order and topology as Markov-chain variables
- [x] Normalisation in DiagMC typically uses a sector with known weight, such as the zeroth-order diagram
- [ ] Real-time QMC on the Keldysh contour is free of sign problems because the weights are positive
- [x] The inchworm algorithm reduces the growth of the dynamical sign problem from exponential to polynomial in time for impurity models
> Keldysh weights carry phases from $e^{\mp i\hat Ht}$; their average decays exponentially with time and order. Inchworm re-uses shorter-time results to resum diagrams and avoid sampling the exponentially cancelling ones directly.
:::

## Challenge questions

1. **Order-changing updates.** In the project, adding an arch draws $t_1$ uniformly in $[0, \tau]$ and the length from $\omega e^{-\omega\Delta}$; removal picks one of $n + 1$ arches. Derive the acceptance ratio.

:::answer Answer
Detailed balance: $W_{n+1}P_{rem} = W_nP_{add}A$. The weight ratio is $W_{n+1}/W_n = g^2e^{-\omega\Delta}$; $P_{add} = \frac1\tau\,\omega e^{-\omega\Delta}$ (density of the new variables); $P_{rem} = \frac{1}{n + 1}$. So $A_{add} = \frac{g^2e^{-\omega\Delta}}{n + 1}\cdot\frac{\tau}{\omega e^{-\omega\Delta}} = \frac{g^2\tau}{(n + 1)\omega}$, independent of the arch: sampling the length from the phonon propagator cancels it exactly. The removal acceptance is the inverse, $\frac{(n + 1)\omega}{g^2\tau}$ evaluated for the configuration before removal (with $n + 1$ arches).
:::

2. **Why bold diagrams can converge to the wrong answer.** Explain the Kozik–Ferrero–Georges observation in a sentence or two.

:::answer Answer
Skeleton (bold) series express the self-energy as a functional $\Sigma[G]$ of the dressed propagator. This functional can be multivalued: at strong coupling the physical $G$ is not on the branch connected to weak coupling, and the self-consistent skeleton series can converge to an unphysical solution that satisfies the equations perfectly. Checking against bare-series results or independent methods is necessary at strong coupling.
:::

3. **Steady state in finite time.** A real-time QMC simulation of a quantum dot reaches $t = 5\hbar/\Gamma$. Is that enough for the Kondo regime with $T_K\ll\Gamma$?

:::answer Answer
No. The time to build the Kondo resonance is $\hbar/k_BT_K$, which in the Kondo regime is exponentially longer than $\hbar/\Gamma$ (Module 31). At $t = 5\hbar/\Gamma$ the current has relaxed on the scale of the bare level width but not on the Kondo scale. Reaching the Kondo steady state requires methods whose cost grows slowly with time (inchworm, steady-state DiagMC, tensor networks) or equilibrium methods plus linear response for small bias.
:::

## Plan your project: diagrammatic Monte Carlo for a single-site polaron

You will sample all diagrams of the electron Green's function of a single site coupled to an Einstein phonon ($\omega = 1$) at couplings $g = 0.6$ and 1.0, reconstruct $G(\tau)$ for $0 < \tau < 8$, compare with the exact result of Exercise 41.1, and extract the polaron energy and the distribution of diagram orders.

**What to build.**

1. A configuration: the external time $\tau\in(0, \tau_{max}]$ and a list of arches $(t_1, t_2)$ with $0 < t_1 < t_2 < \tau$. Weight $e^{-\varepsilon\tau}\prod g^2e^{-\omega(t_2 - t_1)}$; choose $\varepsilon = g^2/\omega + 0.15$ so that $G$ decays with rate 0.15.
2. Three updates with equal probability: change $\tau$ (uniform in $[t_{last}, \tau_{max}]$, Metropolis ratio $e^{-\varepsilon\Delta\tau}$), add an arch, remove an arch (Challenge question 1).
3. A histogram of $\tau$ over all orders and the count of zeroth-order configurations; normalise using $\int_0^{\tau_{max}}e^{-\varepsilon\tau}d\tau$.
4. The exact $G(\tau)$, the decay rate from a fit at large $\tau$, and the mean diagram order.

**Plan before you code.** Why does sampling the arch length from the phonon propagator simplify the acceptance? How does the mean order scale with $g$? Why must $\tau$ updates respect the last arch?

**Milestones.** (1) Zeroth order only ($g = 0$). (2) Add/remove updates. (3) Normalised $G(\tau)$. (4) Polaron energy at two couplings.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def diagmc(eps, g, w, tmax, nsteps, seed=0, nb=60):
    rng = np.random.default_rng(seed)
    tau, arches = 0.5 * tmax, []
    hist = np.zeros(nb); n0 = 0; order_sum = 0
    for _ in range(nsteps):
        r = rng.random()
        if r < 1 / 3:                                            # move the end of the diagram
            tl = max((a[1] for a in arches), default=0.0)
            tn = rng.uniform(tl, tmax)
            if rng.random() < np.exp(-eps * (tn - tau)):
                tau = tn
        elif r < 2 / 3:                                          # add a phonon arch
            t1 = rng.uniform(0, tau); t2 = t1 + rng.exponential(1 / w)
            if t2 < tau and rng.random() < g * g * tau / ((len(arches) + 1) * w):
                arches.append((t1, t2))
        elif arches:                                             # remove a phonon arch
            if rng.random() < len(arches) * w / (g * g * tau):
                arches.pop(rng.integers(len(arches)))
        hist[min(int(tau / tmax * nb), nb - 1)] += 1
        n0 += (not arches); order_sum += len(arches)
    dt = tmax / nb; tc = (np.arange(nb) + 0.5) * dt
    G = hist / n0 * (1 - np.exp(-eps * tmax)) / eps / dt        # normalise with the zeroth order
    return tc, G, order_sum / nsteps

w, tmax = 1.0, 8.0
for g in (0.6, 1.0):
    eps = g * g / w + 0.15
    tc, G, kmean = diagmc(eps, g, w, tmax, 2_000_000)
    exact = np.exp(-eps * tc + g * g * (tc / w - (1 - np.exp(-w * tc)) / w ** 2))
    rate = -np.polyfit(tc[30:], np.log(G[30:]), 1)[0]
    print(f"g = {g}: mean diagram order {kmean:.2f}; max relative deviation from exact {np.max(abs(G / exact - 1)):.3f};"
          f" decay rate {rate:.3f} (exact polaron energy {eps - g * g / w:.3f}); Z = e^(-g^2/w^2) = {np.exp(-g * g / w ** 2):.3f},"
          f" fitted prefactor {np.exp(np.polyfit(tc[30:], np.log(G[30:]), 1)[1]):.3f}")
```

**Configuration space.** One Markov chain explores diagrams of all orders and all external times at once; the histogram of $\tau$ is proportional to $G(\tau)$ because every configuration with a given $\tau$ contributes its weight.

**Updates.** Moving the end time must keep all arches inside the diagram, hence the lower bound $t_{last}$. The add and remove acceptances are those derived in Challenge question 1; drawing the arch length from the phonon propagator makes them independent of the arch geometry.

**Normalisation.** The zeroth-order sector (no arches) has known total weight $\int_0^{\tau_{max}}e^{-\varepsilon\tau}d\tau$; dividing the histogram by the number of zeroth-order visits and multiplying by that integral gives absolute values.

**Results.** For $g = 0.6$ the mean order is 0.8, and $G(\tau)$ agrees with the exact result within the statistical noise of the histogram bins (at most 5 %); the long-time decay rate is 0.157 against the polaron energy 0.150, and the extrapolated prefactor 0.72 is close to the quasiparticle weight $Z = e^{-0.36} = 0.70$. For $g = 1$ the mean order rises to 2.0, the deviations stay within noise (at most 9 % in the sparsest bins), the decay rate is 0.143 and the prefactor 0.366 against $Z = e^{-1} = 0.368$. The same algorithm with momentum-dependent propagators and phonon dispersion becomes the Fröhlich-polaron DiagMC of Prokof'ev and Svistunov, where no exact solution exists.
:::

## The research frontier

- **Controlled Hubbard-model results from diagrams**: CDet and related methods mapping the pseudogap, Fermi-surface reconstruction and spin correlations of the 2D Hubbard model at moderate $U$ in the thermodynamic limit, compared with cold-atom quantum simulators.
- **Nonequilibrium impurity transport**: inchworm and steady-state DiagMC for Kondo dots at finite bias, thermoelectric and spin transport through correlated molecules, and comparisons with experiments on quantum dots.
- **Polarons in real materials**: ab initio diagrammatic Monte Carlo combining DFPT couplings (Module 24) with DiagMC for polaron masses and mobilities in oxides and halide perovskites.
- **Compressed diagrammatics**: quantics tensor trains and tensor cross interpolation to evaluate high-order Feynman diagrams deterministically (Núñez Fernández et al., PRX 2022).

**Read next.** Prokof'ev and Svistunov, "Polaron problem by diagrammatic quantum Monte Carlo", *PRL* 81, 2514 (1998). Van Houcke, Kozik, Prokof'ev and Svistunov, "Diagrammatic Monte Carlo", *Physics Procedia* 6, 95 (2010). Cohen, Cohen, Gull, Reichman and Millis, "Taming the dynamical sign problem in real-time evolution of quantum many-body problems", *PRL* 115, 266802 (2015). Profumo, Groth, Messio, Parcollet and Waintal, *PRB* 91, 245154 (2015).
