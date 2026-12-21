---
title: "Hartree–Fock Theory and Gaussian Basis Sets"
part: Part IV · Quantum Chemistry
focus: ★★★ Essential
time: 8 h
summary: The foundation of wavefunction quantum chemistry. The Born–Oppenheimer approximation; Slater determinants and second quantisation revisited; the Hartree–Fock equations from the variational principle; Roothaan–Hall in a finite basis; Gaussian basis sets (STO-nG, split-valence, polarisation, diffuse, correlation-consistent) and why Gaussians; integrals and the Boys function; SCF convergence (DIIS, level shifting); restricted, unrestricted and restricted open-shell HF; spin contamination and symmetry breaking; Koopmans' theorem; basis-set superposition error and complete-basis-set extrapolation. Project - dissociating H2: RHF fails, UHF breaks spin symmetry at the Coulson–Fischer point, and full CI shows what both miss.
---

Part III approached the many-electron problem through the density. Quantum chemistry approaches it through the **wavefunction**, with a hierarchy of methods that converges systematically to the exact answer: Hartree–Fock, then perturbation theory, configuration interaction and coupled cluster (Module 27), then multireference methods for strong correlation (Module 28). For transport, these methods give accurate molecular levels for junctions (ionisation potentials, affinities), benchmark data for functionals, and the correlated "impurity" problems that appear in DMFT and Kondo physics. Every method starts from Hartree–Fock.

## 26.1 The electronic problem and Slater determinants

In the **Born–Oppenheimer approximation** the nuclei are fixed (their mass is 1836 times larger per nucleon) and the electronic Hamiltonian in atomic units is

$$\hat H = -\sum_i\frac{\nabla_i^2}{2} - \sum_{i,A}\frac{Z_A}{|\mathbf r_i - \mathbf R_A|} + \sum_{i<j}\frac{1}{|\mathbf r_i - \mathbf r_j|} + \sum_{A<B}\frac{Z_AZ_B}{R_{AB}}.$$

The simplest antisymmetric wavefunction is a **Slater determinant** of $N$ orthonormal spin orbitals $\chi_i(\mathbf x) = \phi_i(\mathbf r)\sigma_i(s)$, $\Phi = \frac{1}{\sqrt{N!}}\det[\chi_i(\mathbf x_j)]$, or $|\Phi\rangle = c_1^\dagger\cdots c_N^\dagger|0\rangle$ in second quantisation (Module 03). Its energy is

$$E_{HF} = \sum_ih_{ii} + \frac12\sum_{ij}\big[(ii|jj) - (ij|ji)\big],\qquad(pq|rs) = \int\!\!\int\frac{\chi_p^*(\mathbf x_1)\chi_q(\mathbf x_1)\chi_r^*(\mathbf x_2)\chi_s(\mathbf x_2)}{r_{12}},$$

with the **Coulomb** integrals $J_{ij} = (ii|jj)$ and **exchange** integrals $K_{ij} = (ij|ji)$ (nonzero only for parallel spins). Exchange cancels each electron's interaction with itself exactly: HF has no self-interaction error, unlike semilocal DFT.

## 26.2 The Hartree–Fock equations and Roothaan–Hall

Minimising $E_{HF}$ over orthonormal orbitals gives the **Hartree–Fock equations** $\hat f\chi_i = \varepsilon_i\chi_i$ with the Fock operator $\hat f = \hat h + \sum_j(\hat J_j - \hat K_j)$, where $\hat K_j$ is non-local. Expanding spatial orbitals in a finite basis $\{\varphi_\mu\}$, $\phi_i = \sum_\mu C_{\mu i}\varphi_\mu$, turns them into the **Roothaan–Hall** generalised eigenproblem (closed shell):

$$\mathbf F\mathbf C = \mathbf S\mathbf C\boldsymbol\varepsilon,\qquad F_{\mu\nu} = h_{\mu\nu} + \sum_{\lambda\sigma}P_{\lambda\sigma}\Big[(\mu\nu|\lambda\sigma) - \frac12(\mu\lambda|\nu\sigma)\Big],\qquad P_{\lambda\sigma} = 2\sum_i^{occ}C_{\lambda i}C_{\sigma i}.$$

The energy is $E = \frac12\sum_{\mu\nu}P_{\mu\nu}(h_{\mu\nu} + F_{\mu\nu}) + E_{nuc}$. Because $F$ depends on $C$, the equations are solved iteratively (self-consistent field), with the same convergence machinery as DFT (Module 20): **DIIS** on the commutator $\mathbf{FPS} - \mathbf{SPF}$ (zero at convergence), damping, level shifting, and second-order orbital optimisation for difficult cases. The Hartree–Fock limit is the result in a complete basis; the difference from the exact non-relativistic energy is the **correlation energy**, $E_c = E_{exact} - E_{HF}$, about $-0.04$ Ha per electron pair.

**Koopmans' theorem.** Within frozen orbitals, $-\varepsilon_{HOMO}$ is the ionisation potential and $-\varepsilon_{LUMO}$ the electron affinity. Orbital relaxation and correlation partially cancel for IPs (Koopmans IPs are often good to 0.5 eV), but not for affinities, which are too negative: the HF gap is too large, the opposite of semilocal DFT (Module 23).

## 26.3 Gaussian basis sets

Slater-type orbitals $e^{-\zeta r}$ have the right cusp and tail, but their multi-centre integrals are expensive. **Gaussians** $e^{-\alpha r^2}$ have the wrong cusp and decay too fast, but the product of two Gaussians on different centres is a Gaussian on a third (the **Gaussian product theorem**), so all integrals reduce to closed forms and one special function, the **Boys function** $F_0(t) = \int_0^1e^{-tu^2}du$. Contractions of several primitives imitate a Slater function: **STO-3G** fits each Slater orbital with three Gaussians.

| Family | Examples | Purpose |
|---|---|---|
| Minimal | STO-3G | one function per occupied atomic orbital; qualitative only |
| Split-valence (Pople) | 3-21G, 6-31G, 6-311G | two or three functions per valence orbital to let orbitals change size |
| Polarisation | 6-31G(d,p), def2-SVP | higher-$l$ functions ($d$ on C, $p$ on H) to let orbitals change shape |
| Diffuse | 6-31+G, aug-cc-pVDZ | small exponents for anions, Rydberg states, polarisabilities |
| Correlation-consistent | cc-pVXZ (X = D, T, Q, 5) | built so the correlation energy converges systematically with X |
| Ahlrichs | def2-SVP, def2-TZVP | balanced, with effective core potentials for heavy elements |

Correlation energies converge slowly with basis size, as $X^{-3}$ (from the electron–electron cusp), so results in two basis sets are extrapolated to the **complete-basis-set (CBS) limit**: $E_X = E_{CBS} + AX^{-3}$. Explicitly correlated **F12** methods put $r_{12}$ into the wavefunction and converge much faster. **Basis-set superposition error** (BSSE): in a dimer, each monomer borrows its partner's basis functions, overestimating binding; the Boys–Bernardi counterpoise correction computes monomers in the full dimer basis.

:::exercise Overlap of contracted Gaussians
Two normalised $s$-type primitives $g_a(\mathbf r) = (2a/\pi)^{3/4}e^{-ar^2}$ and $g_b$ centred a distance $R$ apart have overlap

$$\langle g_a|g_b\rangle = \Big(\frac{4ab}{\pi^2}\Big)^{3/4}\Big(\frac{\pi}{a + b}\Big)^{3/2}\exp\Big(-\frac{ab}{a + b}R^2\Big).$$

Write `prim_overlap(a, b, R)` and `sto3g_overlap(R, zeta=1.24)` returning the overlap of two hydrogen STO-3G functions with exponents $\alpha_k = \zeta^2\times(0.109818, 0.405771, 2.227660)$ and contraction coefficients $d_k = (0.444635, 0.535328, 0.154329)$ (for normalised primitives).

```python starter
import numpy as np

def prim_overlap(a, b, R):
    return 0.0

def sto3g_overlap(R, zeta=1.24):
    return 0.0
```

```python solution
import numpy as np

A0 = np.array([0.109818, 0.405771, 2.227660])
D0 = np.array([0.444635, 0.535328, 0.154329])

def prim_overlap(a, b, R):
    return (4 * a * b / np.pi ** 2) ** 0.75 * (np.pi / (a + b)) ** 1.5 * np.exp(-a * b / (a + b) * R ** 2)

def sto3g_overlap(R, zeta=1.24):
    al = A0 * zeta ** 2
    return sum(D0[i] * D0[j] * prim_overlap(al[i], al[j], R) for i in range(3) for j in range(3))
```

```python tests
import numpy as np
import qt
check(abs(prim_overlap(0.7, 0.7, 0.0) - 1) < 1e-12, "a normalised primitive has unit self-overlap")
check(abs(sto3g_overlap(0.0) - 1) < 1e-4, "the STO-3G contraction is normalised (to the precision of its tabulated coefficients)")
check(abs(sto3g_overlap(1.4) - qt.sto3g_integrals(1.4)[0][0, 1]) < 1e-10, f"S(1.4 bohr) = {sto3g_overlap(1.4):.4f}, as in the course library")
check(abs(sto3g_overlap(1.4) - 0.6593) < 1e-3, "matches the textbook value 0.6593 (Szabo and Ostlund)")
```

**Line by line.** The product of two Gaussians centred at $\mathbf A$ and $\mathbf B$ is a Gaussian centred at $\mathbf P = (a\mathbf A + b\mathbf B)/(a + b)$ with exponent $a + b$, times the constant $\exp[-abR^2/(a + b)]$; integrating gives $(\pi/(a + b))^{3/2}$. The prefactor normalises the primitives. A contracted function is a fixed linear combination, so its overlap is the double sum over primitives. The same theorem, with the Boys function for the Coulomb operator, gives every integral in the Hamiltonian; production codes use recurrence relations (Obara–Saika, Head-Gordon–Pople, Rys quadrature) for higher angular momentum, and density fitting (RI) to factorise $(\mu\nu|\lambda\sigma)$.
:::

## 26.4 Restricted, unrestricted and broken symmetry

**RHF** forces $\alpha$ and $\beta$ electrons into the same spatial orbitals: correct for closed-shell molecules near equilibrium. **UHF** allows different spatial orbitals for each spin: lower energy for open shells and for stretched bonds, but the determinant is no longer an eigenfunction of $\hat S^2$ (**spin contamination**):

$$\langle\hat S^2\rangle_{UHF} = S_z(S_z + 1) + N_\beta - \sum_{i\in\alpha}\sum_{j\in\beta}|\langle\phi_i^\alpha|\phi_j^\beta\rangle|^2.$$

**ROHF** keeps spin purity for high-spin open shells. The RHF→UHF instability (a negative eigenvalue of the orbital Hessian) signals strong (static) correlation. For H₂, the instability sets in at the **Coulson–Fischer point**; beyond it UHF dissociates correctly into two H atoms, while RHF dissociates into a mixture of covalent and ionic ($\mathrm H^+ + \mathrm H^-$) configurations with far too high an energy. The same symmetry breaking appears in solids: UHF and DFT predict antiferromagnetism in Mott insulators because a single determinant can only describe local moments by ordering them. This is a recurring theme in Part V.

:::exercise Unrestricted Hartree–Fock for stretched H₂
Write `uhf(S, H, eri, na, nb, theta=0.25, maxit=500)` returning `(E_el, s2)`: the UHF electronic energy and $\langle S^2\rangle$, using separate Fock matrices $F^\sigma = h + J[P^\alpha + P^\beta] - K[P^\sigma]$ with $J_{pq} = \sum_{rs}(pq|rs)P_{rs}$, $K_{pq} = \sum_{rs}(pr|qs)P_{rs}$, symmetric orthogonalisation, and an initial guess that rotates the core-Hamiltonian HOMO and LUMO by $+\theta\pi/4$ for $\alpha$ and $-\theta\pi/4$ for $\beta$ to allow symmetry breaking. Here $P^\sigma = \sum_{i\le n_\sigma}C_i^\sigma C_i^{\sigma T}$ (no factor 2) and $E = \frac12\sum[(P^\alpha + P^\beta)h + P^\alpha F^\alpha + P^\beta F^\beta]$.

```python starter
import numpy as np

def uhf(S, H, eri, na, nb, theta=0.25, maxit=500):
    return 0.0, 0.0
```

```python solution
import numpy as np

def uhf(S, H, eri, na, nb, theta=0.25, maxit=500):
    s, U = np.linalg.eigh(S)
    X = U @ np.diag(s ** -0.5) @ U.T
    _, Cp = np.linalg.eigh(X.T @ H @ X)
    C0 = X @ Cp
    def rotate(C, t):
        C = C.copy(); h, l = C[:, 0].copy(), C[:, 1].copy()
        C[:, 0] = np.cos(t) * h + np.sin(t) * l
        C[:, 1] = -np.sin(t) * h + np.cos(t) * l
        return C
    Ca, Cb = rotate(C0, theta * np.pi / 4), rotate(C0, -theta * np.pi / 4)
    Pa, Pb = Ca[:, :na] @ Ca[:, :na].T, Cb[:, :nb] @ Cb[:, :nb].T
    E_old = 0.0
    for it in range(maxit):
        J = np.einsum("pqrs,rs->pq", eri, Pa + Pb)
        Fa = H + J - np.einsum("prqs,rs->pq", eri, Pa)
        Fb = H + J - np.einsum("prqs,rs->pq", eri, Pb)
        E = 0.5 * np.sum((Pa + Pb) * H + Pa * Fa + Pb * Fb)
        Ca = X @ np.linalg.eigh(X.T @ Fa @ X)[1]
        Cb = X @ np.linalg.eigh(X.T @ Fb @ X)[1]
        Pa, Pb = Ca[:, :na] @ Ca[:, :na].T, Cb[:, :nb] @ Cb[:, :nb].T
        if abs(E - E_old) < 1e-12:
            break
        E_old = E
    Sab = Ca[:, :na].T @ S @ Cb[:, :nb]
    s2 = ((na - nb) / 2) ** 2 + (na + nb) / 2 - np.sum(Sab ** 2)
    return float(E), float(s2)
```

```python tests
import numpy as np
import qt
S, H, eri, En = qt.sto3g_integrals(1.4)
E, s2 = uhf(S, H, eri, 1, 1)
check(abs(E + En - (qt.rhf(S, H, eri, 2)["E_el"] + En)) < 1e-8 and s2 < 1e-6, "near equilibrium UHF collapses to RHF (no symmetry breaking)")
S, H, eri, En = qt.sto3g_integrals(6.0)
E, s2 = uhf(S, H, eri, 1, 1)
check(abs(E + En - (-0.9332)) < 2e-3, f"at R = 6 bohr UHF gives two H atoms (-0.9332 Ha with STO-3G): got {E + En:.4f}")
check(abs(s2 - 1) < 0.01, "but <S^2> -> 1: an equal mixture of singlet and triplet")
check(E + En < qt.rhf(S, H, eri, 2)["E_el"] + En - 0.25, "RHF is far above (ionic contamination)")
```

**Line by line.** Each spin has its own density and Fock matrix; the Coulomb term uses the total density, exchange only the same-spin density. Starting from the RHF-like core guess, $\alpha$ and $\beta$ would remain identical forever; the opposite rotations put the $\alpha$ electron slightly more on one atom and the $\beta$ on the other, so the SCF can find the broken-symmetry solution where it is lower. At $R = 6$ bohr the $\alpha$ electron sits on atom A and the $\beta$ on atom B: the correct energy of two atoms, but a determinant that is half singlet, half triplet, so $\langle S^2\rangle = 1$. Spin-projected and multireference methods (Module 28) restore both the energy and the symmetry.
:::

:::quiz multi
Which statements about Hartree–Fock are correct?
- [x] It is free of self-interaction error, because exchange cancels the self-Coulomb term exactly
- [x] Its Koopmans gap is typically too large, the opposite of semilocal DFT
- [ ] RHF dissociates H₂ correctly into two hydrogen atoms
- [x] Gaussian basis functions are used because their products are Gaussians, making all integrals analytic
> RHF puts both electrons in the same bonding orbital at all distances, which at dissociation contains 50 % ionic H⁺H⁻ character; the energy goes far above two atoms. UHF fixes the energy by breaking spin symmetry; only correlated methods fix both.
:::

## Challenge questions

1. **Why does exchange appear only for parallel spins?** Derive $(ij|ji) = 0$ when $\chi_i$ and $\chi_j$ have opposite spin.

:::answer Answer
$(ij|ji) = \int\!\!\int\chi_i^*(\mathbf x_1)\chi_j(\mathbf x_1)\frac1{r_{12}}\chi_j^*(\mathbf x_2)\chi_i(\mathbf x_2)$. Each $\mathbf x$ integral includes a spin sum: for electron 1 the spin factor is $\sum_{s_1}\sigma_i^*(s_1)\sigma_j(s_1) = \delta_{\sigma_i\sigma_j}$. So the integral vanishes unless the spins are equal. Physically, the antisymmetry of the wavefunction keeps same-spin electrons apart (the Fermi hole), lowering their Coulomb repulsion; opposite-spin electrons are uncorrelated in HF, which is why the correlation energy is mostly an opposite-spin effect.
:::

2. **Basis-set convergence.** HF energies converge exponentially with basis size, correlation energies only as $X^{-3}$. Why?

:::answer Answer
HF orbitals are smooth one-electron functions with a nuclear cusp; adding angular momenta converges them exponentially. The correlated wavefunction has the electron–electron cusp, $\partial\Psi/\partial r_{12} = \frac12\Psi$ at $r_{12} = 0$: a kink in a two-electron coordinate that products of smooth one-electron functions represent poorly. The contribution of angular momentum $l$ to the correlation energy of a pair falls as $(l + \frac12)^{-4}$ (Schwartz, Hill), and summing up to $l = X$ gives a residual $\propto X^{-3}$. Hence CBS extrapolation and the F12 methods that build $r_{12}$ in explicitly.
:::

3. **Mott physics in UHF.** For a half-filled Hubbard ring, UHF gives an antiferromagnetic insulator for any $U > 0$ (with nesting). What does it get right and wrong?

:::answer Answer
Right: an insulating gap that grows with $U$ and local moments at large $U$, and the correct order of magnitude of the gap ($\sim U$) at strong coupling. Wrong: it requires long-range magnetic order to open the gap, while a real Mott insulator is insulating above its Néel temperature (paramagnetic Mott insulators, e.g. V₂O₃) and in 1D has no order at all; it overestimates moments and gaps at weak coupling; and it breaks spin symmetry. Methods that produce a gap from local correlations without order (DMFT, Gutzwiller, slave bosons; Modules 32–34) fix this.
:::

## Plan your project: dissociating H₂

You will compute the potential-energy curve of H₂ in the STO-3G basis with RHF, UHF and full CI, locate the Coulson–Fischer point, follow the spin contamination, and extract the equilibrium bond length and the harmonic vibrational frequency.

**What to build.**

1. A grid of bond lengths from 0.8 to 6 bohr; integrals from `qt.sto3g_integrals`.
2. RHF (`qt.rhf`), UHF (your exercise), and FCI (`qt.fci_h2` after transforming to the RHF MO basis with `qt.mo_eri`).
3. The Coulson–Fischer point: the shortest $R$ at which UHF lies below RHF by more than $10^{-6}$ Ha.
4. The FCI minimum (fit a quadratic around the minimum) and the harmonic frequency $\omega = \sqrt{k/\mu}$ with $\mu = m_p/2$, converted to cm⁻¹.

**Plan before you code.** What should each curve approach at large $R$? Why is FCI exact here? How many grid points around the minimum do you need for the fit?

**Milestones.** (1) RHF curve. (2) UHF and the Coulson–Fischer point. (3) FCI. (4) Spectroscopic constants.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def uhf(S, H, eri, na, nb, theta=0.25, maxit=500):          # from the exercise
    s, U = np.linalg.eigh(S); X = U @ np.diag(s ** -0.5) @ U.T
    C0 = X @ np.linalg.eigh(X.T @ H @ X)[1]
    def rot(C, t):
        C = C.copy(); h, l = C[:, 0].copy(), C[:, 1].copy()
        C[:, 0] = np.cos(t) * h + np.sin(t) * l; C[:, 1] = -np.sin(t) * h + np.cos(t) * l; return C
    Ca, Cb = rot(C0, theta * np.pi / 4), rot(C0, -theta * np.pi / 4)
    Pa, Pb = Ca[:, :na] @ Ca[:, :na].T, Cb[:, :nb] @ Cb[:, :nb].T; Eo = 0.0
    for _ in range(maxit):
        J = np.einsum("pqrs,rs->pq", eri, Pa + Pb)
        Fa = H + J - np.einsum("prqs,rs->pq", eri, Pa); Fb = H + J - np.einsum("prqs,rs->pq", eri, Pb)
        E = 0.5 * np.sum((Pa + Pb) * H + Pa * Fa + Pb * Fb)
        Ca = X @ np.linalg.eigh(X.T @ Fa @ X)[1]; Cb = X @ np.linalg.eigh(X.T @ Fb @ X)[1]
        Pa, Pb = Ca[:, :na] @ Ca[:, :na].T, Cb[:, :nb] @ Cb[:, :nb].T
        if abs(E - Eo) < 1e-12: break
        Eo = E
    Sab = Ca[:, :na].T @ S @ Cb[:, :nb]
    return E, ((na - nb) / 2) ** 2 + (na + nb) / 2 - np.sum(Sab ** 2)

Rs = np.round(np.arange(0.8, 6.01, 0.05), 3)
rows = []
for R in Rs:
    S, H, eri, En = qt.sto3g_integrals(R)
    r = qt.rhf(S, H, eri, 2)
    Eu, s2 = uhf(S, H, eri, 1, 1)
    C = r["C"]
    Efci = qt.fci_h2(C.T @ H @ C, qt.mo_eri(eri, C))
    rows.append((R, r["E_el"] + En, Eu + En, s2, Efci + En))
rows = np.array(rows)

cf = rows[np.argmax(rows[:, 2] < rows[:, 1] - 1e-6), 0]
print(f"Coulson-Fischer point: R = {cf:.2f} bohr")
for R in (1.4, 2.5, 4.0, 6.0):
    R_, Er, Eu, s2, Ef = rows[np.argmin(abs(rows[:, 0] - R))]
    print(f"R = {R_:.2f}: RHF {Er:.5f}  UHF {Eu:.5f} (<S^2> = {s2:.3f})  FCI {Ef:.5f}  E_corr(FCI - RHF) = {Ef - Er:+.5f}")

i = np.argmin(rows[:, 4])
x, y = rows[i - 3:i + 4, 0], rows[i - 3:i + 4, 4]
c2, c1, c0 = np.polyfit(x, y, 2)
Re = -c1 / (2 * c2); k = 2 * c2                             # Ha / bohr^2
mu = 1836.15267 / 2                                         # reduced mass of H2 in electron masses
omega = np.sqrt(k / mu) * 219474.63                         # Ha -> cm^-1
print(f"FCI/STO-3G: R_e = {Re:.3f} bohr (experiment 1.401), omega_e = {omega:.0f} cm^-1 (experiment 4401)")
```

**Curves.** For each $R$ the integrals are recomputed, RHF and UHF are solved, and FCI diagonalises the Hamiltonian in all three singlet configurations built from the two RHF orbitals, which is exact within the basis.

**Coulson–Fischer point.** UHF equals RHF up to about 2.2 bohr and drops below it beyond; at the onset the spin contamination grows continuously from zero.

**Dissociation.** At $R = 6$ bohr, RHF is 0.29 Ha (7.8 eV) too high, UHF and FCI both reach $2E_H = -0.9332$ Ha (STO-3G), but UHF has $\langle S^2\rangle\approx1$. Near equilibrium the correlation energy is $-0.021$ Ha; at 4 bohr it is $-0.18$ Ha and at 6 bohr $-0.29$ Ha: static correlation from the near-degeneracy of bonding and antibonding orbitals grows as the bond breaks.

**Spectroscopic constants.** FCI/STO-3G gives $R_e = 1.398$ bohr, close to the experimental 1.401 bohr partly by error cancellation, and $\omega_e\approx4960$ cm⁻¹ against 4401 cm⁻¹: the minimal basis makes the bond too stiff. Larger correlation-consistent basis sets with FCI (which, for two electrons, equals CCSD) converge to the experimental values to within 1 cm⁻¹ once non-adiabatic corrections are added.
:::

## The research frontier

- **Fast exact exchange and large-scale HF**: linear-scaling and GPU-accelerated Fock builds (occupied-orbital RI-K, seminumerical exchange, ACE), essential for hybrid DFT on device-sized systems.
- **Symmetry breaking and restoration**: projected Hartree–Fock and spin-projected methods (Scuseria, Jiménez-Hoyos), and their use as cheap references for strong correlation.
- **Basis sets for response and transport**: basis sets for magnetic and NMR properties, and basis sets that represent metallic electrodes consistently in molecular-junction calculations; the move to explicitly correlated methods for CBS-quality numbers.

**Read next.** Szabo and Ostlund, *Modern Quantum Chemistry* (Dover, 1996), Chapters 2–3. Helgaker, Jørgensen and Olsen, *Molecular Electronic-Structure Theory* (Wiley, 2000). Jensen, *Introduction to Computational Chemistry* (Wiley, 3rd ed. 2017).
