---
title: "Hohenberg–Kohn and Kohn–Sham"
part: Part III · Density Functional Theory
focus: ★★★ Core
time: 8 h
summary: The theory that made first-principles materials science possible. The Hohenberg–Kohn theorems and the Levy constrained search; the Kohn–Sham construction of a fictitious non-interacting system with the exact density; the exchange-correlation energy and potential; the adiabatic connection and the exchange-correlation hole; the meaning of Kohn–Sham eigenvalues, the ionisation-potential theorem and Janak's theorem; the derivative discontinuity and the band-gap problem; spin and finite-temperature DFT; and the self-consistent loop. Project - the exact Kohn–Sham potential of a model atom, obtained by inverting its exact density, compared with approximate functionals.
---

Density functional theory replaces the many-electron wavefunction by the electron density. It rests on two theorems (Hohenberg and Kohn, 1964) and one construction (Kohn and Sham, 1965), and it earned Walter Kohn the 1998 Nobel Prize in Chemistry. This module states the theory exactly, so that the approximations in Module 18 can be understood as approximations to one well-defined unknown: the exchange-correlation functional.

## 17.1 The Hohenberg–Kohn theorems

Consider $N$ electrons in an external potential $v(\mathbf r)$, $\hat H = \hat T + \hat V_{ee} + \sum_iv(\mathbf r_i)$, with a nondegenerate ground state.

**Theorem 1.** The ground-state density $n(\mathbf r)$ determines the external potential up to a constant. *Proof by contradiction:* suppose two potentials $v\neq v' + $ const give ground states $\Psi\neq\Psi'$ with the same density $n$. By the variational principle, $E < \langle\Psi'|\hat H|\Psi'\rangle = E' + \int(v - v')n$, and symmetrically $E' < E + \int(v' - v)n$. Adding gives $E + E' < E + E'$, a contradiction. Since $v$ determines $\hat H$ and hence everything, **every ground-state property is a functional of the density**.

**Theorem 2.** There is a universal functional $F[n]$, independent of $v$, such that

$$E_v[n] = F[n] + \int v(\mathbf r)n(\mathbf r)\,d\mathbf r$$

is minimised by the true ground-state density, with minimum the true ground-state energy. Levy (1979) gave a constructive definition that avoids $v$-representability questions:

$$F[n] = \min_{\Psi\to n}\langle\Psi|\hat T + \hat V_{ee}|\Psi\rangle,$$

the lowest value of kinetic plus interaction energy among all antisymmetric wavefunctions that yield the density $n$. $F[n]$ is the same for an atom, a molecule or a solid: it knows nothing about the nuclei.

:::quiz multi
Which statements follow from the Hohenberg–Kohn theorems?
- [x] Two different external potentials (beyond a constant) cannot have the same ground-state density
- [x] The ground-state energy can be found by minimising a functional of the density alone
- [ ] The theorems give an explicit formula for $F[n]$
- [ ] They guarantee that excited-state energies are functionals of the ground-state density in a simple, known way
> The theorems are existence proofs: they establish that $F[n]$ exists and is universal but say nothing about its form. Excited states are in principle functionals of the ground-state density too (since $v$ is), but in no useful explicit form; time-dependent DFT (Module 25) is the practical route.
:::

## 17.2 The Kohn–Sham construction

The kinetic energy is the hardest part of $F[n]$ to approximate (Thomas–Fermi theory fails at chemical bonding because of it). Kohn and Sham introduced an auxiliary system of **non-interacting** electrons in an effective potential $v_s(\mathbf r)$ chosen so that their ground-state density equals the interacting one:

$$\Big[-\frac12\nabla^2 + v_s(\mathbf r)\Big]\phi_i(\mathbf r) = \varepsilon_i\phi_i(\mathbf r),\qquad n(\mathbf r) = \sum_{i\,\text{occ}}|\phi_i(\mathbf r)|^2.$$

Split the universal functional as

$$F[n] = T_s[n] + E_H[n] + E_{xc}[n],$$

where $T_s = \sum_i\langle\phi_i|-\frac12\nabla^2|\phi_i\rangle$ is the kinetic energy of the non-interacting system (computed exactly from the orbitals), $E_H = \frac12\int\!\!\int\frac{n(\mathbf r)n(\mathbf r')}{|\mathbf r - \mathbf r'|}$ the Hartree energy, and the **exchange-correlation energy** $E_{xc}$ is *defined* as everything else: the exchange energy, the correlation energy, and the difference $T - T_s$. Minimising $E_v[n]$ with respect to $n$ gives the effective potential

$$v_s(\mathbf r) = v(\mathbf r) + v_H(\mathbf r) + v_{xc}(\mathbf r),\qquad v_{xc}(\mathbf r) = \frac{\delta E_{xc}}{\delta n(\mathbf r)}.$$

Since $v_s$ depends on $n$, which depends on the orbitals, the **Kohn–Sham equations** are solved self-consistently (Section 17.5). The total energy is

$$E = \sum_{i\,\text{occ}}\varepsilon_i - E_H[n] + E_{xc}[n] - \int v_{xc}(\mathbf r)n(\mathbf r)d\mathbf r,$$

where the last three terms correct the "double counting" contained in the sum of eigenvalues. If $E_{xc}$ were known exactly, Kohn–Sham DFT would give the exact ground-state energy and density with the cost of a mean-field calculation.

:::exercise Total energy from Kohn–Sham eigenvalues
Run `qt.ks1d` for the 1D model atom of Module 16 ($v = -2/\sqrt{x^2 + 1}$, two electrons, grid $[-10, 10]$ with 201 points) and write `double_counting_energy(result, x, vext)` that recomputes the total energy from the eigenvalue sum: $E = 2\varepsilon_1 - E_H - \int v_xn + E_x$, with $E_H = \frac12\int v_Hn$, using `qt.hartree_1d` and `qt.lda_exchange_1d` for $v_H$, $e_x$ and $v_x$ (here $E_x = \int e_xn$). Check that it agrees with `result["E"]`.

```python starter
import numpy as np
from qt import ks1d, hartree_1d, lda_exchange_1d

def double_counting_energy(result, x, vext):
    return 0.0
```

```python solution
import numpy as np
from qt import ks1d, hartree_1d, lda_exchange_1d

def double_counting_energy(result, x, vext):
    n, eps = result["n"], result["eps"]
    dx = x[1] - x[0]
    vH = hartree_1d(n, x)
    ex, vx = lda_exchange_1d(n)
    EH = 0.5 * np.sum(vH * n) * dx
    Ex = np.sum(ex * n) * dx
    return float(2 * eps[0] - EH - np.sum(vx * n) * dx + Ex)
```

```python tests
import numpy as np
from qt import ks1d
x = np.linspace(-10, 10, 201)
v = -2 / np.sqrt(x ** 2 + 1)
r = ks1d(v, x, 2, tol=1e-10)
check_close(double_counting_energy(r, x, v), r["E"], "eigenvalue sum with double-counting corrections equals the direct energy", tol=1e-6)
check(r["E"] > -2.2388, "an approximate functional; here above the exact energy -2.2388 Ha")
check(r["eps"][0] < 0, "bound orbital")
```

**Line by line.** The sum of occupied eigenvalues (twice the lowest, for two electrons of opposite spin) counts the Hartree energy twice and the exchange-correlation potential energy instead of the exchange-correlation energy. Subtracting $E_H$ and $\int v_{xc}n$ and adding $E_{xc}$ gives the total energy; it must equal the energy computed directly as $T_s + \int vn + E_H + E_{xc}$. This identity is used in every DFT code; a mismatch reveals an inconsistent potential or an unconverged density.
:::

## 17.3 Exchange and correlation as a hole

The **adiabatic connection** gives $E_{xc}$ a physical meaning. Scale the interaction by $\lambda\in[0, 1]$ while adjusting the external potential to keep the density fixed. At $\lambda = 0$ we have the Kohn–Sham system, at $\lambda = 1$ the real one. Integrating the Hellmann–Feynman theorem over $\lambda$,

$$E_{xc} = \frac12\int\!\!\int\frac{n(\mathbf r)\,\bar h_{xc}(\mathbf r, \mathbf r')}{|\mathbf r - \mathbf r'|}d\mathbf r\,d\mathbf r',\qquad \int\bar h_{xc}(\mathbf r, \mathbf r')d\mathbf r' = -1,$$

where $\bar h_{xc}$ is the coupling-constant-averaged **exchange-correlation hole**: the depletion of the density of other electrons around an electron at $\mathbf r$. The energy is the electrostatic interaction of each electron with its own hole. Because the hole always contains exactly one electron and only its spherical average matters for the energy, even crude local models of the hole give reasonable energies. This is the deep reason why the local density approximation works far better than its derivation suggests.

## 17.4 What Kohn–Sham eigenvalues mean

The Kohn–Sham orbitals and eigenvalues are auxiliary quantities, but two of them have exact meaning:

- **Ionisation-potential theorem**: for the exact functional, the highest occupied eigenvalue equals minus the ionisation energy, $\varepsilon_{HOMO} = -I$. It follows from the asymptotic decay of the density, $n(\mathbf r)\sim e^{-2\sqrt{2I}r}$, which the KS orbitals must reproduce. Correspondingly, the exact $v_{xc}$ decays as $-1/r$ far from a neutral system, cancelling the self-interaction in $v_H$.
- **Janak's theorem**: $\varepsilon_i = \partial E/\partial n_i$ for fractional occupation of orbital $i$.

Other eigenvalues have no rigorous meaning, but in practice KS band structures resemble quasiparticle band structures closely for occupied states and for the shape of unoccupied ones, which is why they are used as input to transport calculations. The systematic exception is the **band gap**.

**The band-gap problem.** The fundamental gap is $E_g = I - A$ (ionisation energy minus electron affinity). The KS gap $\varepsilon_{LUMO} - \varepsilon_{HOMO}$ differs from it by the **derivative discontinuity** $\Delta_{xc}$:

$$E_g = \varepsilon_{LUMO} - \varepsilon_{HOMO} + \Delta_{xc},$$

where $\Delta_{xc}$ is the jump of $v_{xc}$ (by a constant everywhere) when the electron number crosses an integer (Perdew, Parr, Levy and Balduz, 1982; Sham and Schlüter, 1983). Local and semilocal functionals have $\Delta_{xc} = 0$ and smooth energies $E(N)$ between integers, so they underestimate gaps by 30–50 % (Si: 0.6 eV versus 1.17 eV; ZnO: 0.8 versus 3.4 eV). For transport this is not cosmetic: the misplaced molecular levels and band edges of DFT give conductances of molecular junctions that are too large by orders of magnitude. Module 23 treats the fixes (GW, DFT+Σ, hybrids).

:::quiz single
For the exact functional, which Kohn–Sham quantity is exactly physical?
- [ ] The LUMO energy (it equals minus the electron affinity)
- [x] The HOMO energy (it equals minus the first ionisation energy)
- [ ] The KS band gap (it equals the fundamental gap)
- [ ] The KS kinetic energy (it equals the true kinetic energy)
> Only the HOMO is pinned by the asymptotic density. The LUMO and the gap miss the derivative discontinuity, and $T_s < T$ by the kinetic part of correlation, which is absorbed into $E_{xc}$.
:::

## 17.5 The self-consistent loop

1. Start from a guess density (superposition of atomic densities).
2. Build $v_s = v + v_H[n] + v_{xc}[n]$ (Poisson equation for $v_H$; the functional for $v_{xc}$).
3. Solve the KS equations: diagonalise (small systems) or iterative eigensolvers (Davidson, LOBPCG) for the occupied states.
4. Build the new density from the occupied orbitals (with smearing for metals, Module 20).
5. Mix old and new densities (Pulay/Broyden), and repeat until the density and energy stop changing.

Variations: **spin DFT** uses $n_\uparrow$ and $n_\downarrow$ (or a $2\times2$ density matrix for noncollinear magnetism), with $E_{xc}[n_\uparrow, n_\downarrow]$, and gives magnetic moments and exchange splittings (the input to Modules 14 and 22); **finite-temperature DFT** (Mermin, 1965) minimises a free-energy functional with Fermi occupations; **current DFT** adds the paramagnetic current density in magnetic fields.

:::widget kssolver
:::

## Challenge questions

1. **Kinetic correlation.** Show that $T_s\le T$ for the same density.

:::answer Answer
$T_s[n] = \min_{\Phi\to n}\langle\Phi|\hat T|\Phi\rangle$ over Slater determinants (Levy for non-interacting electrons), while the true ground state $\Psi$ yields the same $n$ but is not the minimiser of $\hat T$ alone. Since $\Psi$ is in the set of wavefunctions giving $n$ (Levy's search for non-interacting systems extends to all wavefunctions, and its minimum is achieved by a determinant for non-degenerate cases), $T_s[n]\le\langle\Psi|\hat T|\Psi\rangle = T$. The difference $T - T_s > 0$ is the kinetic part of the correlation energy, which is why $E_c$ in DFT differs slightly from the quantum-chemistry definition $E - E_{HF}$.
:::

2. **The $-1/r$ tail.** Why must $v_{xc}$ of a neutral atom decay as $-1/r$, and what happens to the HOMO energy of a functional whose $v_{xc}$ decays exponentially (as in the LDA)?

:::answer Answer
Far from the atom, an electron sees the nucleus ($-Z/r$) and the other $N-1$ electrons ($+(N-1)/r$): a net $-1/r$. The Hartree potential gives $+N/r$, counting the electron itself; $v_{xc}$ must supply $-1/r$ to remove this self-interaction. With an exponentially decaying $v_{xc}$ the potential is too shallow far out, the HOMO is too weakly bound by several eV (LDA HOMO of neon: $-13.5$ eV versus $I = 21.6$ eV), and anions are often unbound. In molecular junctions this misplaces the HOMO relative to the electrode Fermi level.
:::

3. **Why not just use Hartree–Fock?** List two reasons DFT with a semilocal functional beats HF for metals and two where HF-like exchange helps.

:::answer Answer
For metals, semilocal DFT includes screening and correlation implicitly, giving correct band widths and a finite density of states at $E_F$, whereas HF gives a vanishing DOS at $E_F$ and overestimated band widths; semilocal DFT also scales as $N^3$ with small prefactors versus HF's costly non-local exchange. HF-like exact exchange helps by removing self-interaction (better localised $d$ and $f$ states, molecular levels and band gaps) and by giving the correct $-1/r$ tail. Hybrid functionals (Module 18) mix the two for this reason.
:::

## Plan your project: the exact Kohn–Sham potential of a model atom

For a two-electron system, the Kohn–Sham problem can be inverted exactly: both electrons occupy one orbital $\phi = \sqrt{n/2}$, so $v_s$ follows from the density. You will compute the exact density of the 1D model atom of Module 16, construct the exact $v_s$ and $v_{xc}$, verify the ionisation-potential theorem, and compare with approximate functionals.

**What to build.**

1. The exact two-electron ground state on a grid (Module 16) and its density $n(x) = 2\int|\Psi(x, x')|^2dx'$.
2. The exact KS orbital $\phi = \sqrt{n/2}$ and potential $v_s(x) = \varepsilon + \frac12\phi''/\phi$ with $\varepsilon = -I$, where $I = E(\mathrm{He}^+) - E(\mathrm{He})$ from separate exact calculations.
3. The exact $v_{xc} = v_s - v - v_H$ and its asymptotic form compared with $-1/\sqrt{x^2 + 1}$.
4. Total energies: Hartree only, the course's local functional (`qt.ks1d`), exact exchange (EXX = HF for two electrons) and exact.

**Plan before you code.** Why is the inversion unique up to a constant for two electrons? Where is the inversion numerically unstable, and how do you avoid it? What sets the constant?

**Milestones.** (1) Exact density. (2) Exact $v_s$, with the constant fixed by the IP theorem. (3) Exact $v_{xc}$ and its tail. (4) Energy comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from scipy.sparse import diags, kron, identity
from scipy.sparse.linalg import eigsh
from qt import ks1d

L, M = 10.0, 151
x = np.linspace(-L, L, M); dx = x[1] - x[0]
v = -2 / np.sqrt(x ** 2 + 1)
T = diags([np.full(M, 1 / dx ** 2), np.full(M - 1, -0.5 / dx ** 2), np.full(M - 1, -0.5 / dx ** 2)], [0, 1, -1])
h = T + diags(v)
W = 1 / np.sqrt((x[:, None] - x[None, :]) ** 2 + 1)

H2 = kron(h, identity(M)) + kron(identity(M), h) + diags(W.ravel())
E2, vec = eigsh(H2, k=1, which="SA")
psi = vec[:, 0].reshape(M, M) / dx                       # normalised so that sum |psi|^2 dx dx = 1
n = 2 * np.sum(psi ** 2, axis=1) * dx
E1 = np.linalg.eigvalsh(h.toarray())[0]                  # He+ (one electron)
I = E1 - E2[0]
print(f"exact E = {E2[0]:.5f} Ha, ionisation energy I = {I:.5f} Ha, density integrates to {np.sum(n) * dx:.6f}")

phi = np.sqrt(n / 2)
lap = (np.roll(phi, -1) - 2 * phi + np.roll(phi, 1)) / dx ** 2
vs = -I + 0.5 * lap / phi                                # exact KS potential (IP theorem fixes the constant)
vH = W @ n * dx
vxc = vs - v - vH
inner = np.abs(x) < 7                                    # avoid the far tail where phi is tiny and the ratio is noisy
for xi in (0.0, 1.0, 3.0, 5.0, 6.5):
    i = np.argmin(np.abs(x - xi))
    print(f"x = {xi:4.1f}: v_s = {vs[i]:8.4f}  v_xc = {vxc[i]:8.4f}  -1/sqrt(x^2+1) = {-1 / np.sqrt(xi ** 2 + 1):8.4f}")

# check: the KS equation with the exact v_s reproduces the density and the IP theorem
Hs = T.toarray() + np.diag(np.where(inner, vs, vs[inner].max()))
eps, U = np.linalg.eigh(Hs)
n_ks = 2 * U[:, 0] ** 2 / dx
print(f"KS check: eps_HOMO = {eps[0]:.5f} vs -I = {-I:.5f}; max density error {np.max(np.abs(n_ks - n)):.1e}")

rH = ks1d(v, x, 2, xc=False)
rL = ks1d(v, x, 2)
print(f"energies (Ha): Hartree only {rH['E']:.4f}   local functional {rL['E']:.4f}   exact {E2[0]:.4f}")
```

**Exact density.** The ground state on the product grid gives $|\Psi(x, x')|^2$; integrating out one coordinate and multiplying by 2 gives $n(x)$.

**Inversion.** With both electrons in the same KS orbital, $n = 2|\phi|^2$, so $\phi = \sqrt{n/2}$ (nodeless and real). The KS equation $-\frac12\phi'' + v_s\phi = \varepsilon\phi$ then gives $v_s = \varepsilon + \frac12\phi''/\phi$, unique up to the constant $\varepsilon$, which the ionisation-potential theorem fixes as $-I$. Far out, $\phi$ becomes tiny and $\phi''/\phi$ is numerically noisy; restricting to $|x| < 7$ (and freezing the potential beyond) avoids dividing noise by noise.

**Exact $v_{xc}$.** Subtracting the external and Hartree potentials leaves $v_{xc}$. Its tail follows $-1/\sqrt{x^2+1}$ (within 3 % at $x = 5$–6.5): exactly the self-interaction correction that removes one electron's worth of the Hartree potential. Near the nucleus it is shallower than this form ($-0.79$ versus $-1.0$ at $x = 0$) and at intermediate distances slightly deeper ($-0.37$ versus $-0.32$ at $x = 3$): correlation reshapes the potential in a structured way that no simple local formula reproduces. For two electrons, exact exchange is $-v_H/2$, and the difference $v_{xc} + v_H/2$ is the exact correlation potential, small and structured.

**Checks and energies.** Solving the KS equation with the reconstructed potential returns $\varepsilon_{HOMO} = -I$ and the exact density to high accuracy: the inversion is consistent. Hartree-only DFT (no $E_{xc}$) is badly wrong ($-1.53$ Ha) because each electron repels itself; the course's simple local functional recovers most of the energy ($-2.19$ Ha) but misses about 50 mHa and gives a HOMO that is too shallow, because its $v_{xc}$ decays too fast; exact exchange (here HF, $-2.2247$ Ha) removes the self-interaction exactly and misses only the correlation energy of 14 mHa. Real functional development (Module 18) is about recovering these pieces for every system with a single, transferable approximation.
:::

## The research frontier

- **Exact constraints and machine-learned functionals**: neural-network functionals trained on fractional-charge and fractional-spin constraints (DM21, Kirkpatrick et al., *Science* 2021) fix delocalisation errors that plague semilocal DFT.
- **Density-driven errors**: separating functional errors from errors in the self-consistent density (density-corrected DFT, Burke and co-workers) explains many DFT failures for reaction barriers and anions.
- **Inverse problems in DFT**: accurate inversion of correlated densities to exact KS potentials in 3D molecules gives benchmarks for $v_{xc}$ and the derivative discontinuity.

**Read next.** Parr and Yang, *Density-Functional Theory of Atoms and Molecules* (Oxford, 1989). Burke, "Perspective on density functional theory", *J. Chem. Phys.* 136, 150901 (2012). Kohn, "Nobel Lecture: Electronic structure of matter", *Rev. Mod. Phys.* 71, 1253 (1999). Perdew, Parr, Levy and Balduz, *PRL* 49, 1691 (1982).
