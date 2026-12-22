---
title: "Excited States: CIS, TDHF, EOM-CC, ADC and Conical Intersections"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★★ Essential
time: 9 h
summary: How quantum chemistry computes what light does to molecules. Excited states as eigenstates and as poles of response functions; configuration interaction singles and its spin adaptation; time-dependent Hartree–Fock (RPA), its relation to CIS, the Tamm–Dancoff approximation and Thouless stability; oscillator strengths, selection rules and the Thomas–Reiche–Kuhn sum rule; the hierarchy CIS(D), ADC(2), CC2, EOM-CCSD, CC3 and their accuracies; spin-flip methods for diradicals; double excitations and where single-reference methods fail; natural transition orbitals; charge-transfer states; potential energy surfaces of excited states, avoided crossings and conical intersections, and why excited states matter for photo-switches and optoelectronic junctions. Project - singlet and triplet excitations of a stretched hydrogen chain with CIS, TDHF and full CI, oscillator strengths, and the triplet instability.
---

Module 25 treated excitations in the language of density functional theory. Wavefunction methods offer a systematic hierarchy for the same quantities, with known error bars and no functional to choose. They are the reference for photochemistry, for the optical gaps of molecules in junctions, for light-driven molecular switches (Module 29), and for benchmarking TDDFT. This module builds the hierarchy from its simplest member, configuration interaction singles, to equation-of-motion coupled cluster, and ends with the geometric object that controls almost all photochemistry: the conical intersection.

## 44.1 Two views of an excited state

An excitation energy can be computed as a **difference of eigenvalues** of $\hat H$ (state-specific methods: ΔSCF, MRCI, CASSCF for each state) or as a **pole of a response function**: the frequency at which the linear response of the molecule to a weak oscillating field diverges (linear-response methods: TDHF, TDDFT, CC2, EOM-CC, ADC). For exact theories both give the same answer; approximate theories differ. Response methods give all states of a symmetry at once and include transition moments for free.

## 44.2 Configuration interaction singles

Take the Hartree–Fock determinant $\Phi_0$ and all singly excited determinants $\Phi_i^a$ (an electron moved from occupied $i$ to virtual $a$). By **Brillouin's theorem**, $\langle\Phi_0|\hat H|\Phi_i^a\rangle = 0$ for canonical HF orbitals, so the ground state does not mix with singles, and the excited states are the eigenvectors of the singles block alone. For a closed-shell reference, spin adaptation splits it into singlets and triplets:

$$A^{S}_{ia,jb} = (\varepsilon_a - \varepsilon_i)\delta_{ij}\delta_{ab} + 2(ia|jb) - (ij|ab),\qquad A^{T}_{ia,jb} = (\varepsilon_a - \varepsilon_i)\delta_{ij}\delta_{ab} - (ij|ab).$$

The **exchange integral** $2(ia|jb)$ pushes singlets above triplets: Hund's rule for molecules. CIS is variational, size consistent, and cheap ($O(N^4)$ per state with direct methods), but it lacks correlation: excitation energies are typically 0.5–1.5 eV too high, and states of double-excitation character are missing entirely.

:::exercise Spin-adapted CIS
Write `cis(eps, g, nocc)` that builds $A^S$ and $A^T$ from orbital energies `eps` and the molecular-orbital integrals `g[p,q,r,s]` $= (pq|rs)$ (chemists' notation) and returns the sorted singlet and triplet excitation energies. For H₂ in a minimal basis, CIS is exact: the single excited configuration $\sigma_g\to\sigma_u$ cannot mix with the ground state (by symmetry) or with the double excitation (by spin and symmetry), so the CIS excited-state energies $E_{HF} + \omega$ coincide with full-CI eigenvalues (the excitation energies differ from full CI only because full CI also correlates the ground state).

```python starter
import numpy as np

def cis(eps, g, nocc):
    return np.array([]), np.array([])
```

```python solution
import numpy as np

def cis(eps, g, nocc):
    n = len(eps)
    P = [(i, a) for i in range(nocc) for a in range(nocc, n)]
    D = np.diag([eps[a] - eps[i] for i, a in P])
    J = np.array([[g[i, a, j, b] for j, b in P] for i, a in P])        # (ia|jb): exchange-type coupling
    K = np.array([[g[i, j, a, b] for j, b in P] for i, a in P])        # (ij|ab): direct (electron-hole attraction)
    return np.linalg.eigvalsh(D + 2 * J - K), np.linalg.eigvalsh(D - K)
```

```python tests
import numpy as np
import qt
m = qt.sto3g_molecule([[0, 0, 0], [1.4, 0, 0]], [1, 1])
r = qt.rhf(m["S"], m["H"], m["eri"], 2); C = r["C"]
h, g = C.T @ m["H"] @ C, qt.mo_eri(m["eri"], C)
S, T = cis(r["eps"], g, 1)
E00 = qt.fci(h, g, 1, 1, nroots=4)[0]
Et = qt.fci(h, g, 2, 0)[0][0]
Ehf = r["E_el"]
check(abs(Ehf + T[0] - Et) < 1e-8, f"CIS triplet energy E_HF + omega_T is the exact triplet: omega_T = {T[0] * 27.2114:.3f} eV")
check(np.min(abs(E00 - (Ehf + S[0]))) < 1e-8, f"CIS singlet energy E_HF + omega_S is an exact eigenvalue: omega_S = {S[0] * 27.2114:.3f} eV")
check(S[0] > T[0], "the singlet lies above the triplet by twice the exchange integral")
```

**Line by line.** Each excitation pair $(i, a)$ is a basis function. The diagonal holds the orbital-energy difference; the $-(ij|ab)$ term is the Coulomb attraction between the excited electron and the hole it left behind (the excitonic binding); $2(ia|jb)$ is the exchange interaction, present only for singlets. For H₂ the 1×1 matrices give the exact answers in this basis: the singlet $\Sigma_u$ state and the triplet $\Sigma_u$ state, split by $2(gu|gu)$.
:::

## 44.3 TDHF, the Tamm–Dancoff approximation and stability

Linear-response Hartree–Fock (TDHF, also called RPA with exchange) adds de-excitations, giving the non-Hermitian eigenproblem

$$\begin{pmatrix}A & B\\ B & A\end{pmatrix}\begin{pmatrix}X\\ Y\end{pmatrix} = \omega\begin{pmatrix}1 & 0\\ 0 & -1\end{pmatrix}\begin{pmatrix}X\\ Y\end{pmatrix},\qquad B^S_{ia,jb} = 2(ia|jb) - (ib|ja),\quad B^T_{ia,jb} = -(ib|ja),$$

equivalent for real orbitals to $(A - B)^{1/2}(A + B)(A - B)^{1/2}Z = \omega^2Z$. Setting $B = 0$ gives back CIS: the **Tamm–Dancoff approximation** (TDA). TDHF satisfies the Thomas–Reiche–Kuhn sum rule $\sum_nf_n = N_{el}$ in a complete basis, while CIS does not. **Thouless' theorem**: the matrix $A + B$ (for real perturbations) is the Hessian of the HF energy with respect to orbital rotations, so a negative $\omega^2$ (an imaginary TDHF frequency) means the HF solution is not a minimum. A triplet instability signals that UHF is lower in energy (Module 26's Coulson–Fischer point, seen from the excited state side). Near such instabilities TDHF triplets collapse towards zero and become meaningless, while TDA/CIS stays finite; this is one reason TDA is preferred for triplets in TDDFT too.

:::exercise TDHF frequencies and instabilities
Write `tdhf(A, B)` returning the TDHF excitation energies from $\omega^2 = \mathrm{eig}[(A - B)^{1/2}(A + B)(A - B)^{1/2}]$ (with $A - B$ positive definite), returning negative values $-\sqrt{|\omega^2|}$ to flag imaginary frequencies (instabilities). Check that with $B = 0$ it reproduces the eigenvalues of $A$.

```python starter
import numpy as np

def tdhf(A, B):
    return np.linalg.eigvalsh(A)
```

```python solution
import numpy as np

def tdhf(A, B):
    e, U = np.linalg.eigh(A - B)
    R = U @ np.diag(np.sqrt(e)) @ U.T                     # (A - B)^(1/2)
    w2 = np.linalg.eigvalsh(R @ (A + B) @ R)
    return np.sign(w2) * np.sqrt(np.abs(w2))             # negative entries mark imaginary frequencies
```

```python tests
import numpy as np
rng = np.random.default_rng(0)
M = rng.standard_normal((5, 5)); A = M @ M.T + 5 * np.eye(5)
check(np.allclose(tdhf(A, np.zeros((5, 5))), np.linalg.eigvalsh(A)), "B = 0: TDHF reduces to the Tamm-Dancoff (CIS) eigenvalues")
B = 0.3 * (M + M.T) / 2
check(np.all(tdhf(A, B) > 0), "a weak B gives real frequencies")
check(tdhf(np.diag([1.0, 2.0]), np.diag([-1.5, 0.0]))[0] < 0, "when A + B has a negative eigenvalue, omega^2 < 0: an instability")
```

**Line by line.** For real orbitals, $A - B$ and $A + B$ are symmetric and $A - B$ is positive definite near a stable HF solution, so the symmetric square root exists and the product is a symmetric matrix whose eigenvalues are $\omega^2$. When $A + B$ has a negative eigenvalue (the orbital Hessian is not positive), some $\omega^2 < 0$: the HF state can lower its energy by mixing in that excitation. Returning a negative number keeps the flag visible in tables.
:::

## 44.4 Transition properties

The **transition dipole** from the ground state to a CIS singlet with amplitudes $X_{ia}$ is $\boldsymbol\mu_{0n} = \sqrt2\sum_{ia}X_{ia}\langle i|\hat{\mathbf r}|a\rangle$ (for TDHF, use $X + Y$), and the **oscillator strength** is $f_n = \frac23\omega_n|\boldsymbol\mu_{0n}|^2$ (atomic units). Selection rules follow from symmetry (Module 50): in a centrosymmetric molecule only $g\leftrightarrow u$ transitions are dipole allowed (Laporte). Triplet states have $f = 0$ without spin–orbit coupling (Module 47). **Natural transition orbitals** (Martin 2003), the singular vectors of the transition density matrix $X_{ia}$, compress an excitation into one or a few hole–particle pairs and reveal its character: local, charge transfer, Rydberg.

## 44.5 The correlated hierarchy

| Method | Cost | Typical error (valence singlets) | Notes |
|---|---|---|---|
| CIS / TDHF | $N^4$ | +0.5–1.5 eV | no correlation; qualitative only |
| TDDFT (hybrids) | $N^4$ | ±0.3 eV | fails for charge transfer (semilocal), doubles |
| CIS(D) | $N^5$ | ±0.3 eV | perturbative doubles correction |
| ADC(2) | $N^5$ | ±0.2–0.3 eV | Hermitian, gives transition moments; algebraic diagrammatic construction (Schirmer) |
| CC2 | $N^5$ | ±0.2 eV | approximate doubles coupled cluster; widely used for large molecules |
| EOM-CCSD | $N^6$ | ±0.1–0.2 eV | the standard; poor for states with strong double character |
| CC3, EOM-CCSDT | $N^7$–$N^8$ | ±0.03–0.05 eV | benchmarks (Thiel set, QUEST database of Loos and Jacquemin) |
| CASPT2 / NEVPT2 | exponential active space | ±0.1–0.2 eV | multireference states, doubles, conical intersections |

**EOM-CCSD** diagonalises the similarity-transformed Hamiltonian $\bar H = e^{-\hat T}\hat He^{\hat T}$ (Module 27) in the space of singles and doubles: excitation energies for EE-EOM, ionisation potentials for IP-EOM and electron affinities for EA-EOM. Because $\bar H$ is not Hermitian, left and right eigenvectors differ, and transition moments need both.

**Double excitations** (the dark $2A_g$ state of polyenes, the lowest singlet of butadiene's twisted geometries) are absent from CIS and adiabatic TDDFT and badly described by EOM-CCSD; multireference methods or CC3 are needed. **Spin-flip** methods (Krylov 2001) start from a high-spin triplet reference and flip one spin, reaching both closed-shell and open-shell singlets of diradicals in one balanced calculation.

## 44.6 Excited-state surfaces and conical intersections

Each excited state has its own potential energy surface. When two surfaces of the same symmetry approach, they generally **avoid crossing** in one dimension (von Neumann–Wigner), but in a molecule with $N_{int}$ internal coordinates they can touch on a seam of dimension $N_{int} - 2$: a **conical intersection** (CI). Around it the two surfaces form a double cone in the "branching plane" spanned by the gradient-difference and derivative-coupling vectors. Conical intersections are the funnels through which excited molecules return to the ground state in femtoseconds: the photoisomerisation of retinal in vision, the photostability of DNA bases, and the switching of azobenzene and diarylethene molecular switches, including in junctions. Describing them needs methods that treat the two states on an equal footing (state-averaged CASSCF, XMS-CASPT2, spin-flip TDDFT, MRCI): single-reference linear-response methods have the wrong dimensionality of the intersection with the ground state. Module 51 shows what happens dynamically when nuclei move through such regions.

:::quiz multi
Which statements are correct?
- [x] For canonical Hartree–Fock orbitals, singly excited determinants do not mix with the ground determinant (Brillouin)
- [x] An imaginary TDHF frequency signals that the Hartree–Fock solution is unstable
- [ ] CIS describes states dominated by double excitations accurately
- [x] Triplet states have zero oscillator strength from a singlet ground state in the absence of spin–orbit coupling
> CIS contains only single excitations, so states of double-excitation character are missing; EOM-CCSD captures them poorly, and CC3 or multireference methods are needed.
:::

## Challenge questions

1. **Why are CIS excitation energies too high?** Explain in terms of correlation in the ground and excited states.

:::answer Answer
CIS uses the uncorrelated HF ground state and an excited state that is a linear combination of singles relaxed only within that space. The ground state is not correlated at all (so its energy is too high by the correlation energy, which would lower the excitation if included consistently), but the excited state lacks even more: the response of the other electrons to the excitation (orbital relaxation and differential correlation, described by doubles). The net effect is that the excited state is relatively less well described, so CIS excitations are too high; CIS(D), ADC(2) and CC2 add the doubles' screening and typically lower them by 0.5–1 eV.
:::

2. **Charge-transfer excitations in CIS.** Why does CIS (unlike semilocal TDDFT) give the right $-1/R$ dependence of a donor–acceptor charge-transfer excitation?

:::answer Answer
For a CT excitation from orbital $i$ on the donor to $a$ on the acceptor, the CIS diagonal element is $\varepsilon_a - \varepsilon_i - (ii|aa)$. The term $-(ii|aa)$ is the Coulomb attraction between the hole and the electron, which behaves as $-1/R$. The exchange term $2(ia|ia)$ vanishes with the overlap. HF orbital energies are also Koopmans-like (IP and EA), so CIS gives $IP - EA - 1/R$ qualitatively correctly (though without correlation); semilocal TDDFT has no long-range exchange kernel and loses the $-1/R$.
:::

3. **Dimension of the intersection.** Why is the intersection seam of two electronic states of the same symmetry of dimension $N_{int} - 2$?

:::answer Answer
In the two-state subspace the Hamiltonian is $\begin{pmatrix}H_{11} & H_{12}\\ H_{12} & H_{22}\end{pmatrix}$ (real for real wavefunctions), with eigenvalue difference $\sqrt{(H_{11} - H_{22})^2 + 4H_{12}^2}$. Degeneracy needs two independent conditions, $H_{11} = H_{22}$ and $H_{12} = 0$, each removing one degree of freedom from the $N_{int}$ nuclear coordinates. The seam therefore has dimension $N_{int} - 2$; for a diatomic ($N_{int} = 1$) it cannot occur (non-crossing rule), while every polyatomic molecule has such seams. With spin–orbit coupling (complex Hamiltonian) three conditions are needed.
:::

## Plan your project: excitations of a stretched hydrogen chain

You will compute the lowest singlet and triplet excitations of a linear H₆ chain at bond lengths 1.4, 1.8 and 2.4 bohr (STO-3G) with CIS and TDHF, compare with full CI (identifying singlets and triplets by comparing the $S_z = 0$ and $S_z = 1$ sectors), compute CIS oscillator strengths, and watch the triplet instability develop as the chain stretches.

**What to build.**

1. RHF orbitals and integrals with `qt.sto3g_molecule` and `qt.rhf`; MO integrals with `qt.mo_eri`.
2. Singlet and triplet $A$ and $B$ matrices; CIS (exercise 44.2) and TDHF (exercise 44.3).
3. Full CI with `qt.fci` in the $(3, 3)$ and $(4, 2)$ sectors: states present in both are triplets (or higher), the rest of the $S_z = 0$ states are singlets.
4. Transition dipoles along the chain with the dipole integrals, $f = \frac23\omega|\mu|^2$, and the sum of oscillator strengths over all CIS states.

**Plan before you code.** What happens to the HOMO–LUMO gap as the chain stretches? Why should the triplet go unstable first? Which states should be bright?

**Milestones.** (1) CIS and TDHF energies. (2) FCI reference with spin identification. (3) Oscillator strengths. (4) The stretched chain.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def setup(R):
    X = np.c_[np.arange(6) * R, np.zeros(6), np.zeros(6)]
    m = qt.sto3g_molecule(X, [1] * 6)
    r = qt.rhf(m["S"], m["H"], m["eri"], 6); C = r["C"]
    return m, r, C, C.T @ m["H"] @ C, qt.mo_eri(m["eri"], C)

def matrices(eps, g, no):
    n = len(eps); P = [(i, a) for i in range(no) for a in range(no, n)]
    D = np.diag([eps[a] - eps[i] for i, a in P])
    J = np.array([[g[i, a, j, b] for j, b in P] for i, a in P])
    K = np.array([[g[i, j, a, b] for j, b in P] for i, a in P])
    Kx = np.array([[g[i, b, j, a] for j, b in P] for i, a in P])
    return P, D + 2 * J - K, 2 * J - Kx, D - K, -Kx            # P, A_S, B_S, A_T, B_T

def tdhf(A, B):
    e, U = np.linalg.eigh(A - B); Rm = U @ np.diag(np.sqrt(e)) @ U.T
    w2 = np.linalg.eigvalsh(Rm @ (A + B) @ Rm)
    return np.sign(w2) * np.sqrt(abs(w2))

eV = 27.2114
print("  R    FCI S1  T1  |  CIS S1  T1  |  TDHF S1  T1   (eV; negative TDHF = imaginary)")
for R in (1.4, 1.8, 2.4):
    m, r, C, h, g = setup(R)
    E0 = qt.fci(h, g, 3, 3, nroots=8)[0]; E1 = qt.fci(h, g, 4, 2, nroots=4)[0]
    trip = set(np.round(E1, 6))
    S1 = next(e for e in E0[1:] if round(e, 6) not in trip)
    P, AS, BS, AT, BT = matrices(r["eps"], g, 3)
    cS, cT = np.linalg.eigvalsh(AS)[0], np.linalg.eigvalsh(AT)[0]
    tS, tT = tdhf(AS, BS)[0], tdhf(AT, BT)[0]
    print(f" {R:3.1f}   {(S1 - E0[0]) * eV:6.2f} {(E1[0] - E0[0]) * eV:5.2f} | {cS * eV:6.2f} {cT * eV:5.2f} | {tS * eV:6.2f} {tT * eV:6.2f}")

m, r, C, h, g = setup(1.8)
P, AS, BS, AT, BT = matrices(r["eps"], g, 3)
w, V = np.linalg.eigh(AS)
dx = C.T @ m["dip"][0] @ C                                     # dipole along the chain, MO basis
mu = np.array([np.sqrt(2) * sum(V[k, s] * dx[i, a] for k, (i, a) in enumerate(P)) for s in range(len(P))])
f = 2 / 3 * w * mu ** 2
print("CIS singlets at R = 1.8 (eV):", np.round(w * eV, 2))
print("oscillator strengths       :", np.round(f, 3), " sum =", round(f.sum(), 2))
```

**Integrals.** The chain is built from the course's STO-3G code for H atoms; RHF gives canonical orbitals, so Brillouin's theorem holds and CIS needs only the singles block.

**Spin identification.** The $S_z = 0$ sector contains singlets, triplets and quintets; the $S_z = 1$ sector has no singlets. Energies present in both are therefore not singlets, and the lowest remaining $S_z = 0$ state is $S_1$.

**Results.** At 1.4 bohr CIS is within 0.5 eV of full CI for both states (14.86 against 15.37 eV for the singlet, 8.12 against 8.52 eV for the triplet; in this minimal basis the errors are small and can have either sign), and TDHF lowers both, the triplet notably (6.87 eV). At 1.8 bohr the TDHF triplet has dropped to 0.56 eV against the exact 5.24 eV: the RHF solution is close to its triplet instability. At 2.4 bohr the TDHF triplet frequency is imaginary (shown as a negative number), while CIS still gives a finite but poor 1.2 eV against the exact 2.56 eV, and the CIS singlet (8.46 eV) is far above the exact 6.12 eV: as the chain stretches, static correlation makes the RHF reference, and every method built on it, inadequate (Module 28).

**Oscillator strengths.** Only excitations that change the parity along the chain are bright; the lowest singlet carries almost all the intensity ($f\approx3.2$), the states of the other parity have exactly zero. The sum over all CIS states is about 3.3 rather than the 6 electrons of the Thomas–Reiche–Kuhn rule, because CIS violates it and the minimal basis truncates the spectrum.
:::

## The research frontier

- **Reliable benchmarks**: the QUEST database of highly accurate excitation energies (Loos, Jacquemin et al.) and its use to rank methods, including for doubly excited and charge-transfer states.
- **Excited states of large systems**: local and pair-natural-orbital EOM-CC and ADC, and Bethe–Salpeter (GW-BSE) for molecules and materials; machine learning of excited-state surfaces.
- **Conical intersections in condensed phases and junctions**: photoswitches anchored between electrodes, how metal coupling broadens and quenches excited states, and how this changes switching yields.
- **Strong light–matter coupling**: polaritonic chemistry, where molecular excitations hybridise with cavity photons, treated with QED-CC and QED-TDDFT.

**Read next.** Dreuw and Head-Gordon, "Single-reference ab initio methods for the calculation of excited states of large molecules", *Chem. Rev.* 105, 4009 (2005). Krylov, "Equation-of-motion coupled-cluster methods for open-shell and electronically excited species", *Annu. Rev. Phys. Chem.* 59, 433 (2008). Loos, Scemama and Jacquemin, "The quest for highly accurate excitation energies", *J. Phys. Chem. Lett.* 11, 2374 (2020). Domcke, Yarkony and Köppel (eds.), *Conical Intersections* (World Scientific, 2004).
