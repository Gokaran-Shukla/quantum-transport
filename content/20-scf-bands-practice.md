---
title: "Self-Consistency, Metals and Band Structures in Practice"
part: Part III · Density Functional Theory
focus: ★★ Important
time: 7 h
summary: Making DFT calculations converge and mean something. The self-consistent field as a fixed-point problem; linear mixing, charge sloshing and the dielectric picture; Pulay (DIIS) and Broyden mixing and Kerker preconditioning; occupations in metals and smearing schemes (Fermi–Dirac, Gaussian, Methfessel–Paxton, cold smearing) with their energy corrections; band structures along high-symmetry paths, densities of states and Fermi surfaces; forces, stress and relaxations; spin polarisation; and a convergence-testing workflow for production calculations. Project - charge sloshing in a 1D metal: why linear mixing fails as the system grows and how Pulay mixing fixes it.
---

A DFT calculation is a nonlinear fixed-point problem: the density determines the potential, which determines the density. For small molecules almost any iteration converges. For large metallic systems, slabs and interfaces, which are the systems that transport calculations need, naive iteration diverges or crawls. This module explains why and covers the practical techniques: density mixing, smearing, Brillouin-zone sampling for metals, band structures and densities of states, and a checklist for converged results.

## 20.1 The SCF as a fixed-point problem

Write one Kohn–Sham step as a map from an input density to an output density, $n_{out} = F[n_{in}]$. The self-consistent solution satisfies $R[n] = F[n] - n = 0$. **Linear mixing** iterates $n_{i+1} = n_i + \alpha R[n_i]$. Near the solution, the error evolves with the Jacobian $J = \partial F/\partial n = \chi_0v_{Hxc}$ (the non-interacting response times the Hartree-xc kernel), so

$$\delta n_{i+1} = \big[1 - \alpha(1 - J)\big]\delta n_i = \big[1 - \alpha\,\epsilon\big]\delta n_i,$$

where $\epsilon = 1 - \chi_0v$ is the **dielectric operator**. Convergence needs $|1 - \alpha\epsilon_k| < 1$ for every eigenvalue $\epsilon_k$, i.e. $\alpha < 2/\epsilon_{max}$, and the number of iterations grows like $\epsilon_{max}/\epsilon_{min}$.

**Charge sloshing.** In a metal, the long-wavelength dielectric function behaves like Thomas–Fermi screening, $\epsilon(q)\approx1 + q_{TF}^2/q^2$. The smallest $q$ in a cell of length $L$ is $2\pi/L$, so $\epsilon_{max}\propto L^2$: doubling the cell length quarters the stable mixing parameter. Long-wavelength charge oscillates back and forth across the cell ("sloshes") instead of converging. Large metallic supercells, slabs and electrode–device–electrode systems suffer most.

**Kerker preconditioning** (1981) multiplies the residual by $q^2/(q^2 + q_0^2)$, an approximate inverse of the metallic dielectric function, which damps long-wavelength components and makes the iteration count independent of size. **Pulay mixing** (DIIS; Pulay, 1980) and **Broyden** methods go further: they build an approximate inverse Jacobian from the history of the last few iterations. Pulay finds the combination $\bar n = \sum_ic_in_i$ with $\sum_ic_i = 1$ that minimises the norm of the extrapolated residual $\bar R = \sum_ic_iR_i$, then steps $n_{new} = \bar n + \alpha\bar R$. Every production DFT code uses Pulay or Broyden mixing, usually with Kerker preconditioning.

:::exercise Pulay (DIIS) mixing on a nonlinear fixed point
For the vector fixed-point problem $x = F(x)$ with $F(x) = A\tanh(x) + b$ (with $A$ a symmetric matrix whose eigenvalues reach $\pm0.99$, which makes linear mixing slow), write `solve(F, x0, method, alpha=0.5, tol=1e-10, maxit=2000, hist=6)` returning the number of iterations needed for $\|F(x) - x\| < $ `tol`, with `method` either `"linear"` or `"pulay"`.

Implement Pulay mixing in its numerically stable **difference form** (also called Anderson mixing): keep the last `hist` differences of inputs $\Delta x_i = x_{i+1} - x_i$ and residuals $\Delta R_i = R_{i+1} - R_i$ as columns of matrices $\Delta X$, $\Delta R$; solve the least-squares problem $\gamma = \arg\min\|R - \Delta R\,\gamma\|$ and step to $x + \alpha R - (\Delta X + \alpha\Delta R)\gamma$. (This is algebraically identical to the bordered-matrix form $\min\|\sum c_iR_i\|$ with $\sum c_i = 1$, but the bordered matrix of residual dot products becomes badly conditioned near convergence.)

```python starter
import numpy as np

def solve(F, x0, method, alpha=0.5, tol=1e-10, maxit=2000, hist=6):
    return maxit
```

```python solution
import numpy as np

def solve(F, x0, method, alpha=0.5, tol=1e-10, maxit=2000, hist=6):
    x = np.array(x0, dtype=float)
    xs, rs = [], []
    for it in range(maxit):
        r = F(x) - x
        if np.linalg.norm(r) < tol:
            return it
        if method == "linear":
            x = x + alpha * r
            continue
        xs.append(x.copy()); rs.append(r.copy())
        xs, rs = xs[-(hist + 1):], rs[-(hist + 1):]
        if len(xs) == 1:                       # no history yet: a linear step
            x = x + alpha * r
            continue
        DX = np.array([xs[i + 1] - xs[i] for i in range(len(xs) - 1)]).T
        DR = np.array([rs[i + 1] - rs[i] for i in range(len(rs) - 1)]).T
        g = np.linalg.lstsq(DR, r, rcond=None)[0]
        x = x + alpha * r - (DX + alpha * DR) @ g
    return maxit
```

```python tests
import numpy as np
rng = np.random.default_rng(0)
Q, _ = np.linalg.qr(rng.standard_normal((30, 30)))
A = Q @ np.diag(np.linspace(-0.99, 0.99, 30)) @ Q.T
b = 0.3 * rng.standard_normal(30)
F = lambda x: A @ np.tanh(x) + b
nl, npul = solve(F, np.zeros(30), "linear"), solve(F, np.zeros(30), "pulay")
check(npul < nl / 3, f"Pulay ({npul} iterations) is several times faster than linear mixing ({nl})")
check(npul < 80, "Pulay converges in a few dozen iterations")
x = np.zeros(30)
for _ in range(5000):
    x = x + 0.5 * (F(x) - x)
check(np.linalg.norm(F(x) - x) < 1e-8, "the problem does have a fixed point (linear mixing eventually reaches it)")
```

**Line by line.** Linear mixing contracts each error component by $|1 - \alpha(1 - \lambda)|$ with $\lambda$ the Jacobian's eigenvalues; the components with $\lambda\approx0.99$ contract by only 0.5 % per step, so about 300 iterations are needed. Pulay uses the stored differences to build a secant model of the inverse Jacobian: $\Delta R\,\gamma$ is the part of the current residual explained by past steps, and $\Delta X\gamma$ the input change that produced it, so subtracting $(\Delta X + \alpha\Delta R)\gamma$ removes the slow components. For a linear problem this is equivalent to GMRES; here it converges in about 50 iterations. Broyden's second method uses the same history with a different weighting; both are what DFT codes call "Pulay" or "Broyden" mixing.
:::

## 20.2 Occupations in metals: smearing

In a metal the occupations jump from 1 to 0 at the Fermi surface. With a finite $\mathbf k$-grid, a band crossing $E_F$ between grid points makes the energy and density jump as the self-consistent potential shifts, preventing convergence, and the integrals converge slowly. **Smearing** replaces the step by a smooth function of width $\sigma$:

| Scheme | Occupation $f(x)$, $x = (\varepsilon - \mu)/\sigma$ | Energy error |
|---|---|---|
| Fermi–Dirac | $1/(e^x + 1)$ | $O(\sigma^2)$, physical electronic temperature |
| Gaussian | $\frac12\mathrm{erfc}(x)$ | $O(\sigma^2)$ |
| Methfessel–Paxton (order 1) | Gaussian plus Hermite correction | $O(\sigma^4)$; occupations can be negative |
| Marzari–Vanderbilt (cold) | Gaussian shifted by $1/\sqrt2$ plus a correction (asymmetric) | $O(\sigma^3)$; occupations never negative |

With smearing, the variational quantity is the free energy $F = E - \sigma S$ (with a generalised entropy $S$), and the zero-smearing energy is estimated as $E_0\approx\frac12(E + F)$ for Gaussian and Fermi–Dirac smearing. Forces are consistent with $F$. Typical values: $\sigma = 0.1$–0.2 eV with cold or MP smearing for structural calculations of metals; real electronic temperatures with Fermi–Dirac for finite-temperature properties and for transport, where the leads' Fermi functions are physical.

:::widget smearing
:::

:::quiz multi
Which statements about smearing are correct?
- [x] It improves SCF convergence and Brillouin-zone integration in metals
- [x] The free energy $F = E - \sigma S$ is the variational quantity
- [ ] Methfessel–Paxton occupations always lie between 0 and 1
- [x] A larger $\sigma$ allows a coarser $\mathbf k$-grid but adds a smearing error
> Smearing trades a sampling error for a smearing error; the optimum balances both. Methfessel–Paxton occupations can be negative or exceed 1, which is harmless for energies of metals but wrong for insulators and for magnetic moments; cold smearing avoids this.
:::

## 20.3 Band structures, DOS and Fermi surfaces

After self-consistency, the band structure is obtained **non-self-consistently**: the converged potential is fixed and the Kohn–Sham equations are solved at $\mathbf k$-points along lines between high-symmetry points ($\Gamma$–X–W–K–$\Gamma$–L for fcc, following Setyawan–Curtarolo or seek-path conventions). The **density of states** needs a dense uniform grid and either broadening or the **tetrahedron method** (linear interpolation of bands inside tetrahedra, with Blöchl's correction), which resolves van Hove singularities and band edges. The **Fermi surface** is the set of $\mathbf k$ with $\varepsilon_n(\mathbf k) = E_F$, computed on a dense grid (often by Wannier interpolation, Module 21) and compared with quantum oscillation measurements. For transport, the quantities that matter are the Fermi velocities, the density of states and the number of channels at $E_F$ (Module 04), and the band alignment of different materials at an interface.

## 20.4 Forces, relaxation and spin

The **Hellmann–Feynman theorem** gives forces on nuclei, $\mathbf F_I = -\partial E/\partial\mathbf R_I = -\int n(\mathbf r)\nabla_Iv_{ext}(\mathbf r)d\mathbf r - \nabla_IE_{NN}$, valid at self-consistency for a complete basis; atom-centred bases need **Pulay forces** from the basis moving with the atoms. Forces and the stress tensor drive geometry optimisation (BFGS, FIRE) and molecular dynamics. For transport, the geometry of contacts, the molecule–electrode distance and the interface relaxation often matter more than the functional: a 0.1 Å change in a tunnelling distance changes the conductance by tens of per cent.

**Spin polarisation** doubles the problem ($n_\uparrow$, $n_\downarrow$). Magnetic solutions must usually be seeded with an initial moment; several magnetic configurations (ferromagnetic, various antiferromagnetic orders) should be compared, because the SCF converges to the nearest local minimum, not necessarily the ground state. Noncollinear calculations with spin–orbit coupling give magnetic anisotropy and the spin-split bands that underlie spin–orbit torques and the anomalous Hall effect.

## 20.5 A convergence workflow

1. **Pseudopotentials** from a tested library; check semicore states for transition metals.
2. **Cutoff** ($E_{cut}$ or basis size): converge energy differences and forces, not total energies (1 meV/atom, 0.01 eV/Å).
3. **k-points** (and smearing for metals): converge with the cutoff fixed; for interfaces, converge the in-plane grid separately.
4. **Supercell size**: vacuum for slabs and molecules (dipole corrections for asymmetric slabs), electrode length for transport (the potential must be bulk-like at the cell boundaries, Module 22).
5. **Functional and +U**: test sensitivity of the key quantity (band alignment, magnetic moment) to the choice.
6. **Record** everything: inputs, versions, pseudopotentials. Workflow managers (AiiDA, atomate2) make this reproducible.

## Challenge questions

1. **Kerker preconditioner.** Show that preconditioning the residual with $P(q) = q^2/(q^2 + q_0^2)$ makes the effective dielectric eigenvalues $P(q)\epsilon(q)$ bounded for $\epsilon(q) = 1 + q_{TF}^2/q^2$ when $q_0 = q_{TF}$.

:::answer Answer
$P(q)\epsilon(q) = \frac{q^2}{q^2 + q_0^2}\cdot\frac{q^2 + q_{TF}^2}{q^2}$. With $q_0 = q_{TF}$ this equals 1 for every $q$: the preconditioned operator is the identity, and linear mixing with $\alpha = 1$ converges in one step for an ideal Thomas–Fermi metal. In real systems $\epsilon(q)$ deviates from this form at short wavelengths and in insulating regions, so $q_0$ is tuned (typically 1.5 Å⁻¹) and Kerker is combined with Pulay or Broyden.
:::

2. **Why $E_0\approx\frac12(E + F)$?** For Fermi–Dirac or Gaussian smearing both $E(\sigma)$ and $F(\sigma)$ have the form $E_0 + c\sigma^2$, with coefficients related by $c_E = -c_F$. Derive the extrapolation.

:::answer Answer
To second order, $F(\sigma) = E_0 - \frac12a\sigma^2$ and $E(\sigma) = F + \sigma S = E_0 + \frac12a\sigma^2$ (the entropy is linear in $\sigma$, $S = a\sigma$, and $F$ is the Legendre transform). Averaging cancels the $\sigma^2$ terms: $\frac12(E + F) = E_0 + O(\sigma^3)$. This is the "energy extrapolated to zero smearing" printed by codes.
:::

3. **Metastable magnetism.** A NiO calculation started from a ferromagnetic guess converges to a ferromagnetic state with a small gap. What should you do?

:::answer Answer
NiO is an antiferromagnet of type II (ferromagnetic (111) planes alternating in sign). Build a supercell that allows this order, start with opposite moments on alternating planes, and compare the total energies. Also check the functional: plain GGA gives a small gap even in the correct AFM order; DFT+U (Module 18) or hybrids open it to about 4 eV. SCF finds local minima, so every magnetic calculation needs a scan of plausible orders.
:::

## Plan your project: charge sloshing in a 1D metal

You will build a 1D Kohn–Sham "metal": a periodic chain of $N$ soft-Coulomb atoms with one electron each (a half-filled band), solved with Fermi–Dirac occupations, and compare the number of SCF iterations needed by linear mixing and by Pulay mixing as $N$ grows.

**What to build.**

1. A periodic grid (12 points per atom, lattice constant 4 bohr), a periodic kinetic matrix, the periodic soft-Coulomb Hartree kernel (minimum-image distance) and the local exchange of `qt`.
2. Occupations from a Fermi–Dirac distribution with $k_BT = 0.01$ Ha, with $\mu$ found by bisection to hold $N$ electrons.
3. Linear mixing with $\alpha = 0.3$ and Pulay mixing (6-step history) on the density.
4. Iteration counts for $N = 4, 8, 16, 24$ with a cap of 400 iterations.

**Plan before you code.** Why does the largest dielectric eigenvalue grow with the cell length? Why does Pulay remove the size dependence? What does the density look like during sloshing?

**Milestones.** (1) One SCF cycle. (2) Linear mixing converges for small $N$. (3) Pulay. (4) The size dependence.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def setup(Nat, a=4.0, pts=12):
    L = Nat * a; M = Nat * pts
    x = np.arange(M) * L / M; dx = L / M
    T = np.diag(np.full(M, 1 / dx ** 2)) - 0.5 / dx ** 2 * (np.eye(M, k=1) + np.eye(M, k=-1))
    T[0, -1] = T[-1, 0] = -0.5 / dx ** 2                         # periodic boundary
    d = (x[:, None] - x[None, :] + L / 2) % L - L / 2              # minimum-image distance
    K = 1 / np.sqrt(d ** 2 + 1)                                    # soft-Coulomb Hartree kernel
    vext = sum(-1.0 / np.sqrt(((x - R * a + L / 2) % L - L / 2) ** 2 + 1) for R in range(Nat))
    return x, dx, T, K, vext

def occupations(eps, Nel, kT):
    lo, hi = eps.min() - 1, eps.max() + 1
    for _ in range(100):                                           # bisection for mu
        mu = 0.5 * (lo + hi)
        n = 2 * np.sum(1 / (np.exp(np.clip((eps - mu) / kT, -700, 700)) + 1))
        lo, hi = (mu, hi) if n < Nel else (lo, mu)
    return 2 / (np.exp(np.clip((eps - mu) / kT, -700, 700)) + 1)

def scf(Nat, method, alpha=0.3, kT=0.01, maxit=400, tol=1e-6, hist=6):
    x, dx, T, K, vext = setup(Nat)
    n = np.full(len(x), Nat / (len(x) * dx))
    xs, rs = [], []
    for it in range(maxit):
        vH = K @ n * dx
        eps, U = np.linalg.eigh(T + np.diag(vext + vH - n))       # local exchange v_x = -n (qt's functional)
        nout = (U ** 2 * occupations(eps, Nat, kT)).sum(axis=1) / dx
        r = nout - n
        if np.sqrt(np.sum(r ** 2) * dx) < tol:
            return it
        if method == "linear":
            n = n + alpha * r
        else:
            xs.append(n.copy()); rs.append(r.copy()); xs, rs = xs[-hist:], rs[-hist:]
            m = len(rs)
            B = np.zeros((m + 1, m + 1)); B[m, :m] = B[:m, m] = 1
            for i in range(m):
                for j in range(m):
                    B[i, j] = np.dot(rs[i], rs[j])
            rhs = np.zeros(m + 1); rhs[m] = 1
            c = np.linalg.lstsq(B, rhs, rcond=None)[0][:m]
            n = sum(ci * ni for ci, ni in zip(c, xs)) + alpha * sum(ci * ri for ci, ri in zip(c, rs))
        n = np.clip(n, 1e-10, None)
    return maxit

for Nat in (4, 8, 16, 24):
    lin, pul = scf(Nat, "linear"), scf(Nat, "pulay")
    print(f"N = {Nat:2d} atoms: linear mixing {lin if lin < 400 else 'not converged in 400'} iterations, Pulay {pul}")
```

**Setup.** A periodic chain is a ring: the kinetic matrix couples the last and first grid points, and the Hartree kernel uses the minimum-image distance so every point sees the same environment. The nuclei are soft-Coulomb wells. One electron per atom half-fills the lowest band: a 1D metal.

**Occupations.** With Fermi–Dirac smearing at $k_BT = 0.01$ Ha, the chemical potential is found by bisection so that the occupations sum to $N$; states near $\mu$ are fractionally occupied, which smooths the density's dependence on the potential.

**Mixing.** Linear mixing adds a fraction of the residual. Pulay stores up to six input densities and residuals and extrapolates to the combination with the smallest residual before stepping.

**Results.** Linear mixing converges in about 50 iterations for 4 and 8 atoms but fails to converge within 400 for 16 atoms and beyond: the longest-wavelength density mode, whose dielectric eigenvalue grows as $L^2$, oscillates from one end of the cell to the other. Pulay converges in about 9 iterations at every size, because its history captures and cancels that mode. Production calculations on metallic interfaces and electrode–molecule–electrode cells with hundreds of atoms are only practical with such methods, usually with Kerker preconditioning on top.
:::

## The research frontier

- **Robust SCF for complex systems**: adaptive damping, preconditioners for inhomogeneous metal–insulator systems (LDOS-based, Herbst and Levitt, *J. Comput. Phys.* 2022) and convergence guarantees from numerical analysis (the DFTK project).
- **Automated high-throughput DFT**: workflows that converge thousands of calculations without human intervention (Materials Project, AiiDA's common workflows) and the error estimates needed to trust them.
- **Large-scale spin-orbit and noncollinear DFT**: efficient noncollinear magnetism with constraints for spin textures and magnetic anisotropy in interfaces relevant to spin–orbit torques.

**Read next.** Kresse and Furthmüller, "Efficient iterative schemes for ab initio total-energy calculations using a plane-wave basis set", *PRB* 54, 11169 (1996). Marzari, Vanderbilt, De Vita and Payne, "Thermal contraction and disordering of the Al(110) surface" (cold smearing), *PRL* 82, 3296 (1999). Methfessel and Paxton, *PRB* 40, 3616 (1989). Pulay, *Chem. Phys. Lett.* 73, 393 (1980).
