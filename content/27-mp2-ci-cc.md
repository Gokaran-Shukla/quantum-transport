---
title: "Electron Correlation: Perturbation Theory, Configuration Interaction and Coupled Cluster"
part: Part IV · Quantum Chemistry
focus: ★★★ Essential
time: 9 h
summary: The single-reference correlation hierarchy that defines chemical accuracy. Dynamic and static correlation; Møller–Plesset perturbation theory (MP2, spin-component scaling, divergence of the series); configuration interaction (CISD, full CI) and the failure of size consistency; coupled-cluster theory, the exponential ansatz, the CCSD amplitude equations and CCSD(T), "the gold standard"; local correlation (DLPNO) and costs; equation-of-motion CC for ionisation potentials, affinities and excited states; when single-reference methods break down. Project - spin-orbital CCSD for a Hubbard ring compared with MP2 and the exact answer, from weak to strong coupling.
---

Hartree–Fock misses the correlation energy: about 1 % of the total energy, but comparable to bond energies, reaction barriers and the energies that set molecular levels in junctions. This module builds the systematic methods that recover it. The ladder MP2 → CCSD → CCSD(T) → full CI reaches "chemical accuracy" (1 kcal/mol, 43 meV) for most molecules, and its failures at strong correlation motivate Module 28 and Part V.

## 27.1 Dynamic and static correlation

**Dynamic correlation** is the short-range avoidance of electrons (the Coulomb hole and cusp): many small contributions from many excited determinants. **Static (nondynamic) correlation** arises when a few determinants are nearly degenerate with the reference: stretched bonds (Module 26's H₂), diradicals, transition-metal complexes, Mott insulators. Single-reference methods (MP, CC) handle dynamic correlation efficiently; static correlation needs multireference methods. A useful diagnostic is the weight of the reference determinant in the full-CI wavefunction, or CC diagnostics such as $T_1$ and the largest $T_2$ amplitudes.

## 27.2 Møller–Plesset perturbation theory

Partitioning $\hat H = \hat F + (\hat H - \hat F)$ with the Fock operator as the unperturbed Hamiltonian gives Møller–Plesset theory. First order recovers $E_{HF}$; the first correction is second order:

$$E^{(2)} = \frac14\sum_{ij}^{occ}\sum_{ab}^{vir}\frac{|\langle ij||ab\rangle|^2}{\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b},$$

in spin orbitals with antisymmetrised integrals $\langle pq||rs\rangle = \langle pq|rs\rangle - \langle pq|sr\rangle$. MP2 costs $O(N^5)$ (with density fitting, effectively $O(N^4)$ prefactors), recovers 80–95 % of the correlation energy near equilibrium and is the correlation part of **double-hybrid** functionals. **Spin-component-scaled** MP2 (SCS-MP2; Grimme 2003) weights opposite- and same-spin pairs differently (1.2 and 1/3) and improves energetics. MP2 fails for small gaps (the denominators vanish): it diverges for metals and for stretched bonds, and the MPn series itself can oscillate or diverge (Olsen et al., 1996).

:::exercise MP2 in spin orbitals
Write `mp2_so(h, g, nocc)` returning the MP2 correlation energy from spin-orbital one-electron integrals `h` and antisymmetrised integrals `g[p,q,r,s]` $= \langle pq||rs\rangle$, with the reference occupying spin orbitals `0 .. nocc-1`. The orbital energies are the diagonal of the Fock matrix $f_{pq} = h_{pq} + \sum_m^{occ}\langle pm||qm\rangle$. Also write `e_hf_so(h, g, nocc)` returning $\sum_ih_{ii} + \frac12\sum_{ij}\langle ij||ij\rangle$.

```python starter
import numpy as np

def e_hf_so(h, g, nocc):
    return 0.0

def mp2_so(h, g, nocc):
    return 0.0
```

```python solution
import numpy as np

def e_hf_so(h, g, nocc):
    o = slice(0, nocc)
    return np.trace(h[o, o]) + 0.5 * np.einsum("ijij", g[o, o, o, o])

def mp2_so(h, g, nocc):
    o, v = slice(0, nocc), slice(nocc, len(h))
    f = h + np.einsum("pmqm->pq", g[:, o, :, o])
    e = np.diag(f)
    D = e[o, None, None, None] + e[None, o, None, None] - e[None, None, v, None] - e[None, None, None, v]
    return 0.25 * np.sum(g[o, o, v, v] ** 2 / D)
```

```python tests
import numpy as np
import qt
h, g, C = qt.hubbard_spinorbital(6, 1.0)
check(abs(mp2_so(h, g, 6) - (-0.100694)) < 1e-5, f"6-site Hubbard ring, U/t = 1: E(MP2) = -0.10069 (got {mp2_so(h, g, 6):.5f})")
hs = np.zeros((6, 6))
for i in range(6):
    hs[i, (i + 1) % 6] = hs[(i + 1) % 6, i] = -1
Eexact = qt.ed_sector(hs, 1.0, 3, 3)[0]
Ec = Eexact - e_hf_so(h, g, 6)
check(abs(e_hf_so(h, g, 6) - (-8 + 1.5)) < 1e-10, "E(HF) = E(tight binding) + U L / 4 at half filling")
check(0.95 < mp2_so(h, g, 6) / Ec < 1.0, f"MP2 recovers {100 * mp2_so(h, g, 6) / Ec:.1f}% of the exact correlation energy at weak coupling")
```

**Line by line.** The Fock matrix in spin orbitals adds to $h$ the interaction with every occupied spin orbital (Coulomb minus exchange, both in $\langle pm||qm\rangle$). The double sum over pairs of occupied and pairs of virtual spin orbitals counts each distinct double excitation four times, hence the $\frac14$. For the Hubbard model at half filling the HF energy is the tight-binding energy ($-8t$ for six sites) plus the mean-field interaction $UN_\uparrow N_\downarrow/L = UL/4$. At $U/t = 1$ MP2 gets 99.5 % of the correlation energy; it will degrade as $U$ grows (the project).
:::

## 27.3 Configuration interaction and size consistency

**Configuration interaction** expands the wavefunction in determinants, $\Psi = c_0\Phi_0 + \sum c_i^a\Phi_i^a + \sum c_{ij}^{ab}\Phi_{ij}^{ab} + \ldots$, and diagonalises $\hat H$ in that space. Including all excitations gives **full CI**, exact in the basis but with a cost that grows combinatorially ($\binom{n}{N_\alpha}\binom{n}{N_\beta}$ determinants: 10⁹ already for 16 electrons in 32 orbitals); selected CI (CIPSI, heat-bath CI) and FCI-QMC (Module 39) push this boundary. Truncated CI (CISD) is variational but **not size consistent**: the energy of two non-interacting molecules is not twice the energy of one, because the product of two doubly excited monomer wavefunctions is a quadruple excitation, excluded from CISD. The error grows like $\sqrt N$ for $N$ fragments, so the correlation energy per fragment goes to zero for a large system.

:::widget sizeconsistency
:::

:::exercise The size-consistency failure of CID
Model $N$ non-interacting two-electron fragments, each with a reference and one doubly excited determinant coupled by $K$ and lying $2\Delta$ higher. Full CI on one fragment gives $E_1 = \Delta - \sqrt{\Delta^2 + K^2}$, so the exact energy of $N$ fragments is $NE_1$. CID includes the reference and the $N$ single-fragment double excitations (each coupled to the reference by $K$, not to each other). Write `cid_energy(N, K, Delta)` by building and diagonalising the $(N + 1)\times(N + 1)$ CID matrix, and verify that $E_{CID}(N) = \Delta - \sqrt{\Delta^2 + NK^2}$.

```python starter
import numpy as np

def cid_energy(N, K, Delta):
    return 0.0
```

```python solution
import numpy as np

def cid_energy(N, K, Delta):
    M = np.zeros((N + 1, N + 1))
    M[0, 1:] = M[1:, 0] = K            # reference couples to each fragment's double excitation
    M[np.arange(1, N + 1), np.arange(1, N + 1)] = 2 * Delta
    return np.linalg.eigvalsh(M)[0]
```

```python tests
import numpy as np
K, D = 0.2, 1.0
E1 = D - np.sqrt(D ** 2 + K ** 2)
check(abs(cid_energy(1, K, D) - E1) < 1e-12, "for one fragment CID is full CI")
for N in (2, 10, 100):
    check(abs(cid_energy(N, K, D) - (D - np.sqrt(D ** 2 + N * K ** 2))) < 1e-10, f"closed form holds for N = {N}")
r = cid_energy(100, K, D) / (100 * E1)
check(r < 0.7, f"for 100 fragments CID recovers only {100 * r:.0f}% of the correlation energy")
```

**Line by line.** The CID matrix is an arrowhead: the reference couples to every fragment's double excitation, and the excitations do not couple to each other (they are on different fragments, and coupling them would require a quadruple excitation). Its lowest eigenvalue solves $E = NK^2/(E - 2\Delta)$, giving $\Delta - \sqrt{\Delta^2 + NK^2}$. For small $N$ this is close to $NE_1$; for large $N$ it grows only as $\sqrt N$, so CID recovers a vanishing fraction of the correlation energy per fragment. Coupled cluster fixes this exactly: its exponential ansatz contains the product of fragment doubles automatically.
:::

## 27.4 Coupled-cluster theory

The **exponential ansatz** $|\Psi_{CC}\rangle = e^{\hat T}|\Phi_0\rangle$, with $\hat T = \hat T_1 + \hat T_2 + \ldots$, $\hat T_2 = \frac14\sum t_{ij}^{ab}a_a^\dagger a_b^\dagger a_ja_i$, contains products ($\frac12\hat T_2^2$ are disconnected quadruples) that make truncated CC **size extensive**: for non-interacting fragments $e^{\hat T_A + \hat T_B} = e^{\hat T_A}e^{\hat T_B}$. The equations are obtained by projection onto the excited determinants with the similarity-transformed Hamiltonian $\bar H = e^{-\hat T}\hat He^{\hat T}$, whose Baker–Campbell–Hausdorff expansion terminates after four commutators:

$$E_{CC} = \langle\Phi_0|\bar H|\Phi_0\rangle,\qquad0 = \langle\Phi_i^a|\bar H|\Phi_0\rangle,\qquad0 = \langle\Phi_{ij}^{ab}|\bar H|\Phi_0\rangle.$$

CC is not variational, but it is size extensive and very accurate. **CCSD** costs $O(N^6)$; **CCSD(T)** adds triples perturbatively at $O(N^7)$ and reaches about 1 kcal/mol for most closed-shell molecules near equilibrium: the "gold standard" of quantum chemistry. Local correlation methods (**DLPNO-CCSD(T)**, PNO-LCCSD(T)-F12) exploit the short range of dynamic correlation to reach near-linear scaling for systems with hundreds of atoms.

**Equation-of-motion CC** (EOM-CC) obtains ionised (IP-EOM), electron-attached (EA-EOM) and excited (EE-EOM) states as eigenstates of $\bar H$ in the space of excitations on top of $\Psi_{CC}$. EOM-CCSD IPs and EAs are accurate to about 0.1–0.2 eV and are used to benchmark GW for molecules and as the gas-phase reference in DFT+Σ (Module 23). EOM-CC for solids (Berkelbach, McClain) gives band gaps comparable to the best GW.

:::quiz multi
Which statements are correct?
- [x] CCSD is size extensive but not variational
- [x] CISD is variational but not size consistent
- [ ] MP2 converges for metals because the correlation energy of the electron gas is finite
- [x] CCSD(T) treats triple excitations perturbatively
> The MP2 correlation energy of the homogeneous electron gas diverges logarithmically because the energy denominators vanish at the Fermi surface; resummations (RPA, CC) are needed for metals. CI's variational property comes from diagonalisation; CC's projective equations sacrifice it for size extensivity.
:::

## 27.5 When single-reference methods fail

At strong correlation, the HF reference is qualitatively wrong. CCSD can then **overcorrelate** (fall below the exact energy) or fail to converge, and (T) diverges, as in bond breaking of N₂ and in Hubbard models at large $U$ (the project). Remedies: multireference CC and perturbation theory (Module 28), pair-CC and seniority-based methods for strongly correlated pairs, and distinguishable-cluster or tailored CC for the Hubbard regime. In solids, CCSD on periodic systems (Gruneis, Berkelbach) gives cohesive energies and gaps of semiconductors, but metals and Mott insulators remain challenging.

## Challenge questions

1. **Why are CC equations polynomial?** Explain why the BCH expansion of $e^{-\hat T}\hat He^{\hat T}$ stops after the fourfold commutator.

:::answer Answer
$\hat T$ is a sum of excitation operators, which all commute with each other. Each commutator with $\hat H$ must contract at least one index of $\hat T$ with $\hat H$ (otherwise the operators commute and the commutator vanishes). $\hat H$ contains at most two-body operators, with four creation/annihilation indices, so it can be connected to at most four $\hat T$ operators. Therefore $[\ldots[[\hat H, \hat T], \hat T]\ldots]$ vanishes after four $\hat T$'s, and the amplitude equations are at most quartic polynomials in $t$.
:::

2. **Size extensivity of CCD for the fragment model.** For the $N$-fragment model of the exercise, show that CCD gives exactly $NE_1$.

:::answer Answer
With $\hat T_2 = \sum_At_A\hat D_A$ ($\hat D_A$ the double excitation on fragment $A$), $e^{\hat T_2} = \prod_A(1 + t_A\hat D_A)$ (since $\hat D_A^2 = 0$), a product of exact single-fragment wavefunctions with $t_A = t$. The projection onto $\Phi_A^D$ gives the single-fragment equation $K + 2\Delta t - Kt^2 = 0$ (the other fragments factor out), whose physical root is $t = (\Delta - \sqrt{\Delta^2 + K^2})/K = E_1/K$, the single-fragment FCI amplitude. The energy is $\sum_AKt_A = NE_1$: exact and extensive.
:::

3. **Gold standard at what cost?** Estimate the ratio of CCSD(T) cost for benzene (C₆H₆, cc-pVTZ, 264 basis functions, 21 occupied orbitals) to that for water (cc-pVTZ, 58 basis functions, 5 occupied orbitals).

:::answer Answer
The (T) step scales as $o^3v^4$. Benzene: $21^3\times243^4\approx9.3\times10^3\times3.5\times10^9\approx3.2\times10^{13}$. Water: $5^3\times53^4\approx125\times7.9\times10^6\approx9.9\times10^8$. Ratio $\approx3\times10^4$: if water takes a second, benzene takes about nine hours. This steep scaling is why local approximations (DLPNO) are indispensable for molecules in junctions.
:::

## Plan your project: coupled cluster for the Hubbard ring

You will implement spin-orbital CCSD (Stanton–Gauss intermediates) for the 6-site Hubbard ring at half filling, using `qt.hubbard_spinorbital`, and compare the correlation energies of MP2 and CCSD with exact diagonalisation for $U/t = 1, 2, 3, 4, 5$.

**What to build.**

1. Integrals and the Fock matrix; MP2 (exercise) as the initial $T_2$.
2. The CCSD amplitude equations with the intermediates $\mathcal F_{ae}$, $\mathcal F_{mi}$, $\mathcal F_{me}$, $\mathcal W_{mnij}$, $\mathcal W_{abef}$, $\mathcal W_{mbej}$ (Crawford's tutorial), iterated with denominator updates; stop on energy convergence or report divergence.
3. The exact energy from `qt.ed_sector` in the $(3, 3)$ sector.
4. A table of correlation energies and the CCSD error.

**Plan before you code.** Which amplitudes are zero by spin symmetry? Why should CCSD beat MP2 at small $U$? What happens to the amplitude equations when correlation becomes strong?

**Milestones.** (1) MP2. (2) CCD (drop $T_1$) converges. (3) Full CCSD. (4) The strong-coupling breakdown.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def ccsd(h, g, nocc, maxit=300, tol=1e-10):
    n = len(h); o, v = slice(0, nocc), slice(nocc, n)
    F = h + np.einsum("pmqm->pq", g[:, o, :, o]); e = np.diag(F)
    Dia = e[o, None] - e[None, v]
    Dijab = e[o, None, None, None] + e[None, o, None, None] - e[None, None, v, None] - e[None, None, None, v]
    t1 = np.zeros((nocc, n - nocc)); t2 = g[o, o, v, v] / Dijab
    Emp2 = 0.25 * np.sum(g[o, o, v, v] * t2)
    E_old = Emp2
    for it in range(maxit):
        tt = np.einsum("ia,jb->ijab", t1, t1) - np.einsum("ib,ja->ijab", t1, t1)
        tau_t, tau = t2 + 0.5 * tt, t2 + tt
        Fae = (-0.5 * np.einsum("me,ma->ae", F[o, v], t1) + np.einsum("mf,mafe->ae", t1, g[o, v, v, v])
               - 0.5 * np.einsum("mnaf,mnef->ae", tau_t, g[o, o, v, v]))
        Fmi = (0.5 * np.einsum("ie,me->mi", t1, F[o, v]) + np.einsum("ne,mnie->mi", t1, g[o, o, o, v])
               + 0.5 * np.einsum("inef,mnef->mi", tau_t, g[o, o, v, v]))
        Fme = F[o, v] + np.einsum("nf,mnef->me", t1, g[o, o, v, v])
        Wmnij = (g[o, o, o, o] + np.einsum("je,mnie->mnij", t1, g[o, o, o, v]) - np.einsum("ie,mnje->mnij", t1, g[o, o, o, v])
                 + 0.25 * np.einsum("ijef,mnef->mnij", tau, g[o, o, v, v]))
        Wabef = (g[v, v, v, v] - np.einsum("mb,amef->abef", t1, g[v, o, v, v]) + np.einsum("ma,bmef->abef", t1, g[v, o, v, v])
                 + 0.25 * np.einsum("mnab,mnef->abef", tau, g[o, o, v, v]))
        Wmbej = (g[o, v, v, o] + np.einsum("jf,mbef->mbej", t1, g[o, v, v, v]) - np.einsum("nb,mnej->mbej", t1, g[o, o, v, o])
                 - np.einsum("jnfb,mnef->mbej", 0.5 * t2 + np.einsum("jf,nb->jnfb", t1, t1), g[o, o, v, v]))
        r1 = (F[o, v] + np.einsum("ie,ae->ia", t1, Fae) - np.einsum("ma,mi->ia", t1, Fmi) + np.einsum("imae,me->ia", t2, Fme)
              - np.einsum("nf,naif->ia", t1, g[o, v, o, v]) - 0.5 * np.einsum("imef,maef->ia", t2, g[o, v, v, v])
              - 0.5 * np.einsum("mnae,nmei->ia", t2, g[o, o, v, o]))
        P1 = np.einsum("ijae,be->ijab", t2, Fae - 0.5 * np.einsum("mb,me->be", t1, Fme))
        P2 = np.einsum("imab,mj->ijab", t2, Fmi + 0.5 * np.einsum("je,me->mj", t1, Fme))
        r2 = g[o, o, v, v] + P1 - P1.transpose(0, 1, 3, 2) - P2 + P2.transpose(1, 0, 2, 3)
        r2 += 0.5 * np.einsum("mnab,mnij->ijab", tau, Wmnij) + 0.5 * np.einsum("ijef,abef->ijab", tau, Wabef)
        X = np.einsum("imae,mbej->ijab", t2, Wmbej) - np.einsum("ie,ma,mbej->ijab", t1, t1, g[o, v, v, o])
        r2 += X - X.transpose(0, 1, 3, 2) - X.transpose(1, 0, 2, 3) + X.transpose(1, 0, 3, 2)
        Y = np.einsum("ie,abej->ijab", t1, g[v, v, v, o]); r2 += Y - Y.transpose(1, 0, 2, 3)
        Z = np.einsum("ma,mbij->ijab", t1, g[o, v, o, o]); r2 -= Z - Z.transpose(0, 1, 3, 2)
        t1, t2 = r1 / Dia, r2 / Dijab
        E = (np.einsum("ia,ia", F[o, v], t1) + 0.25 * np.sum(g[o, o, v, v] * t2)
             + 0.5 * np.einsum("ijab,ia,jb", g[o, o, v, v], t1, t1))
        if not np.isfinite(E) or abs(E) > 1e3:
            return Emp2, None, it
        if abs(E - E_old) < tol:
            return Emp2, E, it
        E_old = E
    return Emp2, None, maxit

L = 6
hs = np.zeros((L, L))
for i in range(L):
    hs[i, (i + 1) % L] = hs[(i + 1) % L, i] = -1.0
print(" U/t   exact E_c    MP2 (%)          CCSD (%)        iterations")
for U in (1.0, 2.0, 3.0, 4.0, 5.0):
    h, g, C = qt.hubbard_spinorbital(L, U)
    Ehf = np.trace(h[:L, :L]) + 0.5 * np.einsum("ijij", g[:L, :L, :L, :L])
    Ec = qt.ed_sector(hs, U, 3, 3)[0] - Ehf
    Emp2, Ecc, it = ccsd(h, g, L)
    cc = f"{Ecc:9.5f} ({100 * Ecc / Ec:5.1f}%)" if Ecc is not None else "  diverged       "
    print(f" {U:3.0f}   {Ec:9.5f}   {Emp2:9.5f} ({100 * Emp2 / Ec:5.1f}%)   {cc}   {it}")
```

**Integrals.** `qt.hubbard_spinorbital` returns the one-electron integrals and $\langle pq||rs\rangle$ in the basis of the HF (tight-binding) spin orbitals. For the Hubbard model at half filling these are already the HF orbitals, so the Fock matrix is diagonal and $T_1$ stays small.

**Amplitude equations.** These are the spin-orbital CCSD equations of Stanton, Gauss, Watts and Bartlett (1991) in Crawford's notation: the intermediates collect the dressed Fock matrix and the dressed two-electron vertices; the permutation operators $P(ij)$ and $P(ab)$ are written out as transposes. Each iteration divides the residual by the orbital-energy denominators (Jacobi update); no DIIS is used, to show the bare behaviour.

**Results.** At $U/t = 1$ MP2 recovers 99.5 % and CCSD 99.9 % of the exact correlation energy; at $U/t = 2$, 98.4 % and 99.9 %. At $U/t = 3$–4 CCSD begins to **overcorrelate** (more than 100 %), because the HF reference no longer dominates the wavefunction and the projective equations are not bounded from below; by $U/t = 5$ the Jacobi iterations diverge. MP2, being a single formula, always gives a number: for this small ring it stays near 97 %, helped by the large finite-size gap of six sites, but it offers no way to improve systematically. This is the single-reference wall: beyond it, the physics is that of local moments and the Mott gap (Modules 28 and 32), and methods built on a better reference, or on the local physics, are needed.
:::

## The research frontier

- **Coupled cluster for solids and surfaces**: periodic CCSD(T) for adsorption and cohesive energies, finite-size corrections, and EOM-CC band structures (Berkelbach, Grüneis, Booth).
- **Beyond the gold standard**: CCSDT(Q) and composite schemes (HEAT, W4) for sub-kJ/mol thermochemistry; explicitly correlated and local variants for large systems.
- **Coupled cluster for strong correlation**: tailored CC, pair CC (pCCD) and its extensions, distinguishable-cluster theory, and quantum-computer-assisted (unitary CC, VQE) approaches.
- **Machine learning from CC data**: Δ-learning to CCSD(T) accuracy (ANI-1ccx, MACE trained on CC) and transferable models for molecular electronics.

**Read next.** Shavitt and Bartlett, *Many-Body Methods in Chemistry and Physics: MBPT and Coupled-Cluster Theory* (CUP, 2009). Crawford and Schaefer, "An introduction to coupled cluster theory for computational chemists", *Rev. Comput. Chem.* 14, 33 (2000). Bartlett and Musiał, "Coupled-cluster theory in quantum chemistry", *Rev. Mod. Phys.* 79, 291 (2007).
