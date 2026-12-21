---
title: "Variational and Diffusion Monte Carlo"
part: Part VI · Quantum Monte Carlo
focus: ★★ Important
time: 8 h
summary: Continuum quantum Monte Carlo for electrons in molecules and solids. Variational Monte Carlo: trial wavefunctions, the local energy and the zero-variance principle; Slater–Jastrow and backflow forms, cusp conditions; wavefunction optimisation (variance minimisation, the linear method, stochastic reconfiguration) and neural-network wavefunctions; diffusion Monte Carlo: imaginary-time projection as a branching random walk, importance sampling with drift, the fixed-node approximation and the fermion sign problem, time-step and population-control biases, mixed and pure estimators; what QMC delivers for materials and transport (the electron-gas correlation energy behind LDA, cohesive and binding energies, band gaps). Project - the helium atom: from the screened-hydrogen guess through an optimised Slater–Jastrow wavefunction to the exact energy by diffusion Monte Carlo.
---

The Monte Carlo machinery of Module 37 samples probability distributions. Quantum Monte Carlo uses it to solve the Schrödinger equation: **variational Monte Carlo** (VMC) evaluates the energy of a trial wavefunction by sampling $|\Psi_T|^2$; **diffusion Monte Carlo** (DMC) projects the trial wavefunction onto the ground state by simulating imaginary-time evolution with random walkers. Together they give the most accurate total energies available for systems of hundreds to thousands of electrons, and they produced the correlation energy of the electron gas on which the local density approximation rests (Ceperley and Alder, 1980; Module 18).

## 38.1 Variational Monte Carlo

For a trial wavefunction $\Psi_T(\mathbf R)$ of all electron coordinates $\mathbf R = (\mathbf r_1, \ldots, \mathbf r_N)$,

$$E_V = \frac{\langle\Psi_T|\hat H|\Psi_T\rangle}{\langle\Psi_T|\Psi_T\rangle} = \int\underbrace{\frac{|\Psi_T(\mathbf R)|^2}{\int|\Psi_T|^2}}_{\text{sampled by Metropolis}}\underbrace{\frac{\hat H\Psi_T(\mathbf R)}{\Psi_T(\mathbf R)}}_{E_L(\mathbf R)}d\mathbf R.$$

The **local energy** $E_L$ is constant and equal to the eigenvalue if $\Psi_T$ is an eigenstate: the **zero-variance principle**. The better the wavefunction, the smaller both the energy error (second order in the wavefunction error) and the statistical error, since $\sigma^2(E_L)\to0$. Divergences of $E_L$ where particles meet are removed by the **Kato cusp conditions**: $\partial\ln\Psi/\partial r = -Z$ at a nucleus and $+\frac12$ ($+\frac14$ for parallel spins) at electron–electron coalescence.

**Trial wavefunctions.** The standard **Slater–Jastrow** form is $\Psi_T = e^{J(\mathbf R)}D_\uparrow D_\downarrow$: Slater determinants (from DFT or HF, Modules 17 and 26) for antisymmetry and nodal structure, times a symmetric Jastrow factor of electron–electron, electron–nucleus and three-body terms that builds in correlation and the cusps. **Backflow** moves the electron coordinates in the determinants ($\mathbf r_i\to\mathbf r_i + \sum_j\eta(r_{ij})\mathbf r_{ij}$) to improve the nodes; multideterminant expansions do the same for molecules. **Neural-network wavefunctions** (FermiNet, PauliNet, Psiformer; Pfau et al., PRR 2020; Hermann et al., Nature Chem. 2020) reach near-exact energies for molecules with dozens of electrons.

**Optimisation.** Parameters are optimised by minimising the energy or its variance with gradients estimated from the same samples: the **linear method** (Umrigar et al., PRL 2007), **stochastic reconfiguration** (Sorella; natural-gradient descent in Hilbert space) and Adam-type optimisers for neural networks.

:::exercise VMC for the hydrogen atom
With $\Psi_\alpha = e^{-\alpha r}$, the local energy is $E_L = -\frac{\alpha^2}{2} + \frac{\alpha - 1}{r}$ and $E_V(\alpha) = \frac{\alpha^2}{2} - \alpha$. Write `vmc_hydrogen(alpha, n=40000, step=1.0, seed=0)` that samples $|\Psi_\alpha|^2$ in 3D with random-walk Metropolis (a vector of positions, one trial move per step), discards the first 10 % and returns `(E, err)` with the error from `qt.blocking` (largest block size).

```python starter
import numpy as np
import qt

def vmc_hydrogen(alpha, n=40000, step=1.0, seed=0):
    return 0.0, 0.0
```

```python solution
import numpy as np
import qt

def vmc_hydrogen(alpha, n=40000, step=1.0, seed=0):
    rng = np.random.default_rng(seed)
    r = np.array([0.5, 0.0, 0.0]); rn = np.linalg.norm(r)
    EL = np.empty(n)
    for i in range(n):
        t = r + step * rng.standard_normal(3); tn = np.linalg.norm(t)
        if np.log(rng.random()) < -2 * alpha * (tn - rn):      # |psi(t)|^2 / |psi(r)|^2
            r, rn = t, tn
        EL[i] = -alpha ** 2 / 2 + (alpha - 1) / rn
    EL = EL[n // 10:]
    return float(EL.mean()), float(qt.blocking(EL)[-1][1])
```

```python tests
import numpy as np
E, err = vmc_hydrogen(1.0)
check(abs(E + 0.5) < 1e-12 and err < 1e-12, "alpha = 1 is the exact ground state: E = -1/2 with zero variance")
E, err = vmc_hydrogen(0.8)
check(abs(E - (0.32 - 0.8)) < 4 * err + 1e-3, f"alpha = 0.8: E = {E:.4f} +- {err:.4f}, exact variational value -0.48")
E2, err2 = vmc_hydrogen(1.3)
check(E2 > -0.5 and err2 > err * 0.5, "any alpha != 1 lies above -1/2 (variational principle)")
```

**Line by line.** The Metropolis ratio needs only $|\Psi(\mathbf r')/\Psi(\mathbf r)|^2 = e^{-2\alpha(r' - r)}$; the normalisation of $\Psi$ is never computed. For $\alpha = 1$ every sample gives exactly $-1/2$: the zero-variance principle in action. For other $\alpha$ the average is the variational energy, always above the exact value, and the error bars grow with the distance from the exact wavefunction. Blocking accounts for the correlation between successive Metropolis samples.
:::

## 38.2 Diffusion Monte Carlo

Write the Schrödinger equation in imaginary time $\tau = it$: $-\partial_\tau\Psi = (\hat H - E_T)\Psi$. Any initial state decays onto the ground state, $\Psi(\tau)\to c_0e^{-(E_0 - E_T)\tau}\Phi_0$. With $\hat H = -\frac12\nabla^2 + V$ this is a diffusion equation with a source term: walkers diffuse with step $\sqrt{d\tau}$ and are replicated or killed with weight $e^{-(V - E_T)d\tau}$ (branching). **Importance sampling** (Kalos; Reynolds, Ceperley, Alder and Lester, 1982) evolves $f = \Psi_T\Psi$ instead: walkers drift along $\nabla\ln|\Psi_T|^2/2$ (the quantum force) and branch on the local energy $E_L$, which is smooth, so the population fluctuations and variance fall dramatically. A Metropolis accept/reject step on each drift–diffusion move reduces the time-step error. The **mixed estimator** $\langle E_L\rangle_f = \langle\Psi_T|\hat H|\Phi_0\rangle/\langle\Psi_T|\Phi_0\rangle$ equals $E_0$ exactly; other observables need extrapolation or forward walking.

Systematic errors to control: the **time-step error** (extrapolate $d\tau\to0$), the **population-control bias** (use large populations), and, for fermions, the **fixed-node error**.

**The fermion sign problem.** A fermion wavefunction changes sign; it cannot be a probability density. DMC imposes the nodes of $\Psi_T$ (walkers that cross a node are killed): the **fixed-node approximation**, variational with respect to the nodal surface, and exact if the nodes are exact. With single-determinant nodes, fixed-node DMC recovers 90–95 % of the correlation energy; backflow and multideterminants improve it. The helium ground state is nodeless (its spatial wavefunction is symmetric), so DMC is exact there.

:::exercise Importance sampling in DMC
`qt.dmc_harmonic(n_walkers, dt, n_steps, seed, alpha)` runs DMC for the harmonic oscillator, either plain (`alpha=None`) or importance-sampled with $\Psi_T = e^{-\alpha x^2}$, returning the trial-energy history, the per-step mixed energies and the final walkers. Write `dmc_stats(dt, alpha=None, n_steps=4000)` returning the mean of the mixed energies after the first 1000 steps and their standard deviation (the per-step spread). Compare plain DMC with importance sampling at $\alpha = 0.4$ and with the exact trial function $\alpha = 0.5$.

```python starter
import numpy as np
import qt

def dmc_stats(dt, alpha=None, n_steps=4000):
    return 0.0, 0.0
```

```python solution
import numpy as np
import qt

def dmc_stats(dt, alpha=None, n_steps=4000):
    _, mixed, _ = qt.dmc_harmonic(n_walkers=500, dt=dt, n_steps=n_steps, seed=0, alpha=alpha)
    m = mixed[1000:]
    return float(m.mean()), float(m.std())
```

```python tests
import numpy as np
E0, s0 = dmc_stats(0.01)
E1, s1 = dmc_stats(0.01, alpha=0.4)
E2, s2 = dmc_stats(0.01, alpha=0.5)
check(abs(E1 - 0.5) < 0.01, f"importance-sampled DMC with an imperfect trial function: E = {E1:.4f} (exact 0.5)")
check(s1 < 0.5 * s0, f"importance sampling cuts the per-step fluctuations: {s0:.3f} -> {s1:.3f}")
check(abs(E2 - 0.5) < 1e-12 and s2 < 1e-12, "with the exact trial function every walker has E_L = 1/2: zero variance")
```

**Line by line.** In plain DMC the branching weight depends on the potential $V = x^2/2$, which varies strongly between walkers, so the population and the energy estimate fluctuate. Importance sampling replaces $V$ by the local energy $E_L = \alpha + x^2(\frac12 - 2\alpha^2)$, which varies little when $\alpha$ is close to $\frac12$, and the drift keeps walkers where $\Psi_T$ is large. Even with $\alpha = 0.4$ the projection still converges to the exact ground state (the trial function only guides the walk): DMC fixes what VMC cannot, as long as the nodes are right.
:::

## 38.3 What QMC gives for materials and transport

- **Benchmarks for functionals.** The DMC energies of the homogeneous electron gas parametrised as LDA; QMC data for the 2D electron gas, for jellium surfaces and for spin-polarised gases underpin functionals used in every transport calculation (Module 18).
- **Cohesive, binding and defect energies** of solids within 0.1 eV per atom; interlayer binding in 2D materials (graphite, h-BN, MoS₂) where van der Waals functionals disagree; adsorption energies of molecules on surfaces, relevant to molecular junction geometries.
- **Quasiparticle gaps** from DMC energies of $N\pm1$ electrons (with finite-size corrections), and **optical gaps**, as benchmarks for GW (Module 23).
- **Magnetic exchange** and spin-state energetics in transition-metal oxides where DFT+U is ambiguous.
- Codes: QMCPACK, CASINO, CHAMP, TurboRVB, QWalk; neural-network VMC with DeepQMC, FermiNet, NetKet.

:::quiz multi
Which statements are correct?
- [x] The VMC energy is an upper bound to the ground-state energy for any trial wavefunction
- [x] Fixed-node DMC is exact if the nodes of the trial wavefunction are exact
- [ ] Importance sampling changes the ground-state energy that DMC converges to
- [x] The local-energy variance vanishes for an exact eigenstate
> Importance sampling changes only the efficiency and the walker distribution (from $\Phi_0$ to $\Psi_T\Phi_0$); the mixed estimator of the energy still converges to $E_0$ (or the fixed-node energy for fermions).
:::

## Challenge questions

1. **Electron–nucleus cusp.** Show that $\Psi\propto e^{-Zr}$ near a nucleus of charge $Z$ makes the local energy finite as $r\to0$.

:::answer Answer
For $\Psi = e^{-Zr}$, $\nabla^2\Psi/\Psi = Z^2 - 2Z/r$, so $-\frac12\nabla^2\Psi/\Psi = -\frac{Z^2}{2} + \frac Zr$. Adding the potential $-Z/r$ cancels the $1/r$ singularity exactly: $E_L = -Z^2/2$, finite. Any other exponent leaves a term $(\alpha - Z)/r$ that diverges, inflating the variance. Gaussian basis sets violate the cusp, which is why QMC adds cusp corrections to orbitals from quantum-chemistry codes.
:::

2. **Why is fixed-node DMC variational?** Sketch the argument.

:::answer Answer
Fixed-node DMC finds the lowest-energy state of $\hat H$ in each nodal pocket with the boundary condition $\Psi = 0$ on the trial nodes. That is the exact ground state of a modified problem (infinite potential walls on the nodes). Its energy is the minimum of $\langle\Psi|\hat H|\Psi\rangle$ over antisymmetric wavefunctions with those nodes, a constrained minimisation whose result is above the unconstrained fermionic ground state. Equality holds only if the trial nodes are the exact nodes.
:::

3. **Scaling of QMC.** Why does DMC cost scale as about $N^3$–$N^4$ for $N$ electrons, and how does that compare with CCSD(T)?

:::answer Answer
Each move requires updating a determinant (Sherman–Morrison, $O(N^2)$ per electron move, $O(N^3)$ per sweep) and evaluating orbitals and Jastrow terms ($O(N^2)$–$O(N^3)$). The variance of the total energy grows roughly as $N$, so for fixed error per electron the cost grows as about $N^3$–$N^4$. CCSD(T) scales as $N^7$ (Module 27), so for large systems QMC becomes cheaper, and it parallelises almost perfectly over walkers, although its prefactor is large and the fixed-node error remains.
:::

## Plan your project: the helium atom from VMC to exact DMC

You will compute the ground-state energy of helium ($E_{exact} = -2.90372$ Ha) step by step: VMC with the screened-hydrogen product wavefunction (analytic optimum $Z_{eff} = 27/16$), VMC with a Slater–Jastrow wavefunction $\Psi = e^{-Z(r_1 + r_2)}\exp\big[\frac{r_{12}}{2(1 + br_{12})}\big]$ optimised over $(Z, b)$, and importance-sampled DMC with that trial wavefunction at two time steps.

**What to build.**

1. $\ln\Psi$ and the local energy by finite differences of $\ln\Psi$ (gradient and Laplacian in six dimensions): $E_L = -\frac12(\nabla^2\ln\Psi + |\nabla\ln\Psi|^2) + V$.
2. Vectorised VMC with 2000 walkers moving simultaneously.
3. A small grid search over $(Z, b)$.
4. DMC with drift, diffusion, a Metropolis acceptance step, branching on the average local energy of the move, and population control.

**Plan before you code.** Why must the Jastrow factor start as $r_{12}/2$? Why is DMC exact here? How will you remove the time-step error?

**Milestones.** (1) Product wavefunction. (2) Jastrow and optimisation. (3) DMC. (4) Time-step extrapolation.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def logpsi(R, Z, b, jastrow=True):
    r1 = np.linalg.norm(R[:, :3], axis=1); r2 = np.linalg.norm(R[:, 3:], axis=1)
    r12 = np.linalg.norm(R[:, :3] - R[:, 3:], axis=1)
    return -Z * (r1 + r2) + (r12 / (2 * (1 + b * r12)) if jastrow else 0.0)

def local_energy(R, Z, b, jastrow=True, h=1e-3):
    lp = logpsi(R, Z, b, jastrow); g = np.zeros_like(R); lap = np.zeros(len(R))
    for k in range(6):                                  # finite-difference gradient and Laplacian of ln psi
        e = np.zeros(6); e[k] = h
        lpp, lpm = logpsi(R + e, Z, b, jastrow), logpsi(R - e, Z, b, jastrow)
        g[:, k] = (lpp - lpm) / (2 * h); lap += (lpp - 2 * lp + lpm) / h ** 2
    r1 = np.linalg.norm(R[:, :3], axis=1); r2 = np.linalg.norm(R[:, 3:], axis=1)
    r12 = np.linalg.norm(R[:, :3] - R[:, 3:], axis=1)
    return -0.5 * (lap + np.sum(g * g, axis=1)) - 2 / r1 - 2 / r2 + 1 / r12, g

def vmc(Z, b, jastrow=True, nw=2000, nsteps=600, step=0.5, seed=0):
    rng = np.random.default_rng(seed); R = 0.7 * rng.standard_normal((nw, 6)); lp = logpsi(R, Z, b, jastrow); E = []
    for s in range(nsteps):
        Rn = R + step * rng.standard_normal(R.shape); lpn = logpsi(Rn, Z, b, jastrow)
        acc = np.log(rng.random(nw)) < 2 * (lpn - lp); R[acc] = Rn[acc]; lp[acc] = lpn[acc]
        if s >= 100:
            E.append(local_energy(R, Z, b, jastrow)[0].mean())
    E = np.array(E)
    return E.mean(), E.std() / np.sqrt(len(E) / 10), R      # walker averages are correlated over ~10 steps

def dmc(Z, b, R, dt, nsteps=3000, seed=1):
    rng = np.random.default_rng(seed); nw0 = len(R)
    EL, g = local_energy(R, Z, b); ET = EL.mean(); hist = []
    for s in range(nsteps):
        Rn = R + dt * g + np.sqrt(dt) * rng.standard_normal(R.shape)        # drift + diffusion
        ELn, gn = local_energy(Rn, Z, b)
        log_acc = (2 * (logpsi(Rn, Z, b) - logpsi(R, Z, b))
                   - np.sum((R - Rn - dt * gn) ** 2, axis=1) / (2 * dt) + np.sum((Rn - R - dt * g) ** 2, axis=1) / (2 * dt))
        acc = np.log(rng.random(len(R))) < log_acc
        R = np.where(acc[:, None], Rn, R); ELnew = np.where(acc, ELn, EL); g = np.where(acc[:, None], gn, g)
        w = np.exp(-dt * (0.5 * (EL + ELnew) - ET)); EL = ELnew
        m = (w + rng.random(len(R))).astype(int)                             # branching
        R, EL, g = np.repeat(R, m, axis=0), np.repeat(EL, m), np.repeat(g, m, axis=0)
        ET = 0.9 * ET + 0.1 * (EL.mean() - 0.1 / dt * np.log(len(R) / nw0))  # population control
        if s >= 500:
            hist.append(EL.mean())
    h = np.array(hist)
    return h.mean(), h.std() / np.sqrt(len(h) / 50)

E, e, _ = vmc(27 / 16, 0.0, jastrow=False, nsteps=2000, seed=1)     # long run: heavy-tailed E_L without the cusp
print(f"VMC, product wavefunction Z = 27/16: {E:.4f} +- {e:.4f}   (analytic -(27/16)^2 = {-(27 / 16) ** 2:.4f})")
best = None
for Z in (1.8, 1.85, 1.9):
    for b in (0.25, 0.35, 0.45):
        E, e, R = vmc(Z, b, nsteps=300)
        if best is None or E < best[0]:
            best = (E, e, Z, b, R)
E, e, Z, b, R = best
E, e, R = vmc(Z, b)
print(f"VMC, Slater-Jastrow (Z = {Z}, b = {b}): {E:.4f} +- {e:.4f}")
res = {dt: dmc(Z, b, R[:1000], dt) for dt in (0.02, 0.01)}
for dt, (Ed, ed) in res.items():
    print(f"DMC dt = {dt}: {Ed:.4f} +- {ed:.4f}")
E0 = 2 * res[0.01][0] - res[0.02][0]
print(f"linear extrapolation to dt -> 0: {E0:.4f}   exact -2.90372")
```

**Wavefunctions.** Without the Jastrow factor the optimal product wavefunction has $Z_{eff} = 27/16$: each electron screens the nucleus from the other, and the VMC energy is $-(27/16)^2 = -2.8477$, missing 1.5 eV. This run needs many more steps than the Jastrow runs: without the electron–electron cusp the local energy contains the bare $1/r_{12}$, whose heavy-tailed distribution makes averages converge slowly (a short run lands near $-2.83$ with an underestimated error). The Padé–Jastrow factor starts as $r_{12}/2$, satisfying the electron–electron cusp, and saturates at large $r_{12}$ so it does not change the long-range decay.

**Optimisation.** A grid over $(Z, b)$ is enough for two parameters; VMC with the best pair gives $-2.888$, within 0.016 Ha of the exact value, with a much smaller variance than the product form.

**DMC.** Walkers drift along $\nabla\ln\Psi_T$, diffuse, and are accepted or rejected with the drift–diffusion Green's-function ratio, which makes the walk exact in the $d\tau\to0$ limit and reduces the time-step error. Branching on the average local energy of the move and a gentle population control keep the walker number near 1000. Because the helium ground state has no nodes, the result is the exact energy apart from the time step: $-2.9057\pm0.0021$ at $d\tau = 0.02$ and $-2.9045\pm0.0019$ at 0.01, and the linear extrapolation gives $-2.9033$, all within error of the exact $-2.90372$. The extrapolation is noisier than the individual values; production calculations use several smaller time steps and longer runs.
:::

## The research frontier

- **Neural-network wavefunctions for solids and transport-relevant systems**: periodic FermiNet/DeepSolid for the electron gas, Wigner crystals and moiré systems (Pescia et al.; Li et al., Nature Commun. 2022); neural backflow for lattice models.
- **Beyond fixed nodes**: nodal-surface optimisation, released-node and transient-estimator methods, and auxiliary-field QMC with better constraints (Module 39) for the fermion sign problem in real materials.
- **QMC for excited states and gaps**: variance-matched excited-state VMC, DMC gaps of semiconductors and 2D materials, and finite-size corrections for charged excitations.
- **Forces and dynamics**: QMC forces for geometry optimisation and molecular dynamics, and QMC-trained machine-learning potentials.

**Read next.** Foulkes, Mitas, Needs and Rajagopal, "Quantum Monte Carlo simulations of solids", *Rev. Mod. Phys.* 73, 33 (2001). Becca and Sorella, *Quantum Monte Carlo Approaches for Correlated Systems* (CUP, 2017). Umrigar, Nightingale and Runge, *J. Chem. Phys.* 99, 2865 (1993). Hermann et al., "Ab initio quantum chemistry with neural-network wavefunctions", *Nat. Rev. Chem.* 7, 692 (2023).
