---
title: "Strong Correlation in Molecules: CASSCF, Multireference Theory and DMRG"
part: Part IV · Quantum Chemistry
focus: ★★ Important
time: 8 h
summary: Methods for wavefunctions that no single determinant can describe. Signatures of static correlation (natural-orbital occupations, diradical character); the complete active space (CASCI and CASSCF) and the choice of active orbitals; dynamic correlation on top: CASPT2, NEVPT2 and MRCI; large active spaces with DMRG, selected CI and FCIQMC; spin states, magnetic couplings and the Heisenberg picture of molecules; why this matters for molecular magnets, spin-crossover junctions and the Anderson impurity problems of Part V. Project - the symmetric dissociation of an H6 chain with RHF, CASCI of increasing size and full CI, read through natural occupations.
---

Module 27 ended where single-reference methods stop working. In molecules this happens when bonds break, in diradicals and polyradicals, in transition-metal and lanthanide complexes, and in molecular magnets: exactly the molecules of interest for spintronic junctions and single-molecule magnets. The tool of choice is the **complete active space** (CAS): solve a small strongly correlated subproblem exactly and treat the rest with mean field and perturbation theory. This is the molecular version of what DMFT does for solids (Module 32).

## 28.1 Diagnosing static correlation

The one-particle density matrix $\gamma_{pq} = \langle\Psi|\sum_\sigma a_{p\sigma}^\dagger a_{q\sigma}|\Psi\rangle$ has eigenvectors called **natural orbitals** and eigenvalues called **natural occupation numbers** (NOONs), between 0 and 2. For a single determinant the NOONs are exactly 2 or 0. Dynamic correlation shifts them by a few hundredths. Static correlation produces NOONs far from 0 and 2: a stretched single bond has a bonding/antibonding pair near (1, 1); a singlet diradical has NOONs near 1. Orbitals with NOONs between about 0.02 and 1.98 form the natural **active space**. Other diagnostics: the weight of the leading determinant, the $T_1$/$D_1$ diagnostics of CC, fractional-occupation densities (Grimme), and the spin contamination of broken-symmetry UHF or DFT.

:::exercise The Hubbard dimer: exact two-configuration ground state
Two sites with hopping $t$ and on-site repulsion $U$ at half filling (two electrons, singlet) are the minimal model of a chemical bond (H₂ in a minimal basis, Module 26). In the basis of the bonding and antibonding orbitals, the singlet ground state is $\Psi = c_g|g\bar g| - c_u|u\bar u|$ and its energy is $E_0 = \frac U2 - \sqrt{\frac{U^2}{4} + 4t^2}$. Write `dimer(U, t=1.0)` that builds the $2\times2$ CI matrix in the basis $\{|g\bar g|, |u\bar u|\}$ (diagonal $-2t + U/2$ and $2t + U/2$, off-diagonal $U/2$) and returns `(E0, noons)`, the ground energy and the natural occupations $(2c_g^2, 2c_u^2)$.

```python starter
import numpy as np

def dimer(U, t=1.0):
    return 0.0, (2.0, 0.0)
```

```python solution
import numpy as np

def dimer(U, t=1.0):
    M = np.array([[-2 * t + U / 2, U / 2], [U / 2, 2 * t + U / 2]])
    w, V = np.linalg.eigh(M)
    cg, cu = V[0, 0], V[1, 0]
    return w[0], (2 * cg ** 2, 2 * cu ** 2)
```

```python tests
import numpy as np
for U in (0.5, 4.0, 20.0):
    E, n = dimer(U)
    check(abs(E - (U / 2 - np.sqrt(U ** 2 / 4 + 4))) < 1e-12, f"exact energy at U = {U}")
E, n = dimer(0.0)
check(abs(n[0] - 2) < 1e-12, "U = 0: a single determinant (occupations 2, 0)")
E, n = dimer(100.0)
check(abs(n[0] - 1) < 0.05 and abs(n[1] - 1) < 0.05, "U >> t: occupations approach 1, 1 (two localised spins, a perfect diradical)")
check(abs(sum(dimer(3.0)[1]) - 2) < 1e-12, "occupations sum to the number of electrons")
```

**Line by line.** In the delocalised orbitals $g, u = (\phi_1\pm\phi_2)/\sqrt2$, the one-electron part gives $\mp2t$ for a doubly occupied orbital. The on-site $U$ gives $U/2$ for each closed-shell configuration (half the time both electrons are on the same site) and couples $|g\bar g|$ to $|u\bar u|$ with the exchange integral $(gu|gu) = U/2$. Without $U$ the ground state is the RHF determinant; as $U/t$ grows the two configurations mix until, at $U\gg t$, they have equal weight: the wavefunction becomes the Heitler–London covalent state, one electron per site, and the NOONs approach 1. This two-orbital, two-electron problem is CAS(2,2), the smallest active space and the exact solution here.
:::

## 28.2 CASCI and CASSCF

Partition the orbitals into **inactive** (doubly occupied), **active** and **virtual** (empty). CAS($n$, $m$) distributes $n$ electrons over $m$ active orbitals in all possible ways and diagonalises the Hamiltonian in that space, with the inactive electrons as a frozen core:

$$E_{core} = \sum_{i\in core}\big[2h_{ii}\big] + \sum_{ij\in core}\big[2(ii|jj) - (ij|ji)\big],\qquad\tilde h_{tu} = h_{tu} + \sum_{i\in core}\big[2(tu|ii) - (ti|iu)\big].$$

With fixed orbitals (from HF) this is **CASCI**. **CASSCF** also optimises the orbitals, by minimising the energy with respect to rotations between the three spaces (two-step or quasi-Newton second-order algorithms), so that the active orbitals adapt to the correlated problem. CASSCF captures static correlation and gives qualitatively correct potential surfaces, spin states and conical intersections. Its limits: the active space grows combinatorially (about 18 electrons in 18 orbitals with conventional CI), and choosing it is a skill: full-valence spaces for small molecules, metal $d$ plus ligand orbitals for complexes, $\pi$ systems for conjugated molecules, with automated aids (AVAS, natural orbitals of cheaper methods, entanglement measures from DMRG).

:::exercise Complete-active-space CI
Write `casci(h, eri, ncore, ncas, nelecas)` returning the CASCI energy (electronic, without nuclear repulsion) from molecular-orbital integrals `h` and `eri` (chemists' notation), using the frozen-core formulas above and `qt.fci` for the active space (with `nelecas // 2` electrons of each spin; closed shell). The active orbitals are `ncore .. ncore + ncas - 1`.

```python starter
import numpy as np
import qt

def casci(h, eri, ncore, ncas, nelecas):
    return 0.0
```

```python solution
import numpy as np
import qt

def casci(h, eri, ncore, ncas, nelecas):
    c = slice(0, ncore); a = slice(ncore, ncore + ncas)
    Ecore = 2 * np.trace(h[c, c]) + 2 * np.einsum("iijj", eri[c, c, c, c]) - np.einsum("ijji", eri[c, c, c, c])
    heff = h[a, a] + 2 * np.einsum("tuii->tu", eri[a, a, c, c]) - np.einsum("tiiu->tu", eri[a, c, c, a])
    E, _, _ = qt.fci(heff, eri[a, a, a, a], nelecas // 2, nelecas // 2)
    return Ecore + E[0]
```

```python tests
import numpy as np
import qt
S, H, eri, En = qt.sto3g_hydrogens(np.arange(4) * 2.0)
r = qt.rhf(S, H, eri, 4); C = r["C"]
h, g = C.T @ H @ C, qt.mo_eri(eri, C)
Efci = qt.fci(h, g, 2, 2)[0][0]
check(abs(casci(h, g, 0, 4, 4) - Efci) < 1e-10, "CAS(4,4) over all orbitals is full CI")
check(abs(casci(h, g, 2, 0, 0) - r["E_el"]) < 1e-10, "an empty active space with all electrons in the core is RHF")
E22 = casci(h, g, 1, 2, 2)
check(Efci < E22 < r["E_el"], f"CAS(2,2) lies between FCI and RHF: {Efci + En:.5f} < {E22 + En:.5f} < {r['E_el'] + En:.5f}")
```

**Line by line.** The inactive orbitals contribute their one-electron energies and the Coulomb and exchange interactions among themselves, a constant. Each active electron feels the inactive ones through the effective one-electron operator (Coulomb $2(tu|ii)$ minus exchange $(ti|iu)$). The active-space problem is then an ordinary full CI with $\tilde h$ and the active two-electron integrals. The two limiting tests check the bookkeeping: all orbitals active gives FCI, no active orbitals gives the HF energy.
:::

## 28.3 Adding dynamic correlation

CASSCF misses dynamic correlation, often an eV or more in relative energies. Multireference methods add it:

- **CASPT2** (Andersson, Roos): second-order perturbation theory with a generalised Fock operator as $H_0$ and the CASSCF state as reference; requires an "IPEA shift" and level shifts to fix intruder states; the workhorse for photochemistry and transition-metal spectroscopy.
- **NEVPT2** (Angeli, Malrieu): uses the Dyall Hamiltonian (two-electron interactions retained in the active space) as $H_0$; free of intruder states and size consistent.
- **MRCI** with singles and doubles from all reference configurations (plus Davidson correction): accurate, expensive, not size consistent.
- **Multireference CC** and **driven similarity renormalisation group** (DSRG; Evangelista): size-extensive, intruder-free alternatives.

## 28.4 Large active spaces: DMRG, selected CI and FCIQMC

Active spaces of 30–100 orbitals arise in multinuclear transition-metal clusters (the FeMo cofactor of nitrogenase, Mn₄CaO₅ of photosystem II), lanthanide magnets and conjugated polymers. Three families reach them:

- **DMRG** (White 1992; in chemistry: Chan, Reiher, Legeza) represents the active-space wavefunction as a matrix product state (Module 36), with bond dimensions of $10^3$–$10^4$; DMRG-SCF optimises orbitals, and DMRG-NEVPT2 or DMRG-CASPT2 add dynamic correlation.
- **Selected CI** (CIPSI, heat-bath CI, ASCI) keeps only the most important determinants, chosen by perturbative estimates, with a final second-order correction.
- **FCIQMC** (Booth, Thom and Alavi, 2009) samples the CI vector stochastically with walkers (Module 39).

Each costs much more than CASSCF but extends "exact" treatment to the scale of real correlated molecules.

## 28.5 Spin states and magnetic molecules

For weakly coupled magnetic centres the low-energy spectrum maps onto a **Heisenberg model**, $\hat H = J\,\hat{\mathbf S}_A\cdot\hat{\mathbf S}_B$, with $J$ obtained from the singlet–triplet splitting of multireference calculations, or approximately from broken-symmetry DFT with the Yamaguchi formula $J = (E_{BS} - E_{HS})/(\langle S^2\rangle_{HS} - \langle S^2\rangle_{BS})$ (in the convention $E_T - E_S = J$). For a two-site Hubbard model at large $U$, $J = 4t^2/U$ (superexchange). Spin-state energetics of iron complexes (spin crossover) are a notorious test: semilocal DFT favours low spin, HF high spin, and only CASPT2/NEVPT2, DMRG or CCSD(T) agree with experiment. In junctions, these spin states produce Kondo resonances, inelastic spin-flip steps and spin-filtering (Module 31).

:::quiz multi
Which statements are correct?
- [x] Natural occupation numbers near 1 signal static correlation
- [x] CASSCF optimises both the CI coefficients in the active space and the orbitals
- [ ] CASSCF captures dynamic correlation outside the active space
- [x] NEVPT2 avoids intruder states by keeping two-electron interactions inside the active space in its zeroth-order Hamiltonian
> CASSCF treats the active space exactly but everything outside at the mean-field level; dynamic correlation must be added with CASPT2, NEVPT2, MRCI or DSRG.
:::

## Challenge questions

1. **Superexchange from the dimer.** From $E_0 = \frac U2 - \sqrt{\frac{U^2}{4} + 4t^2}$ and the triplet energy $E_T = 0$, show that the singlet–triplet gap is $4t^2/U$ for $U\gg t$.

:::answer Answer
For $U\gg t$, $\sqrt{U^2/4 + 4t^2} = \frac U2\sqrt{1 + 16t^2/U^2}\approx\frac U2 + \frac{4t^2}{U}$. So $E_0\approx-4t^2/U$. The triplet has the two electrons on different sites with parallel spins; hopping is Pauli-blocked, so $E_T = 0$. The gap is $E_T - E_0 = 4t^2/U = J$: virtual hopping lowers only the singlet, which is antiferromagnetic superexchange.
:::

2. **Why active spaces must be balanced.** Comparing CAS(2,2) energies of a molecule at two geometries where different orbitals are strongly correlated can give nonsense. Why?

:::answer Answer
The correlation captured by a small active space depends on which orbitals it contains. If at geometry A the two active orbitals are the stretched bond's pair, but at geometry B a different pair (say a lone pair and a $\pi^*$) becomes important, CAS(2,2) recovers different amounts of correlation at A and B, and the energy difference contains an artefact. Active spaces must contain all orbitals that become strongly correlated anywhere along the path, or be compared at fixed orbital character; this is why full-valence spaces and automated selection with consistent criteria are used.
:::

3. **DMRG for chains, not blobs.** Why is DMRG very efficient for linear polyenes but less so for compact three-dimensional clusters?

:::answer Answer
DMRG's cost is set by the entanglement across cuts of an orbital ordering: the bond dimension needed grows as $e^{S}$, with $S$ the entanglement entropy of a cut. For a quasi-1D molecule ordered along its length, $S$ saturates (area law in 1D), so a modest bond dimension suffices whatever the length. For a compact 3D cluster any linear ordering cuts many strong correlations, $S$ grows with the cut size, and the required bond dimension grows exponentially. Orbital ordering by entanglement (Fiedler vectors, mutual information) and tree tensor networks help.
:::

## Plan your project: stretching an H6 chain

You will dissociate a linear chain of six hydrogen atoms with equal spacing $R$ (a 1D Hubbard-like system and a classic strong-correlation benchmark) in the STO-3G basis, and compare RHF, CASCI(2,2), CASCI(4,4) and FCI (= CAS(6,6)), reading the results through the FCI natural occupation numbers.

**What to build.**

1. Integrals with `qt.sto3g_hydrogens` for $R = 1.4$, 2.0, 2.8 and 4.0 bohr; RHF orbitals with `qt.rhf`.
2. CASCI (exercise) with active spaces (2,2) and (4,4) around the HOMO–LUMO gap.
3. FCI with `qt.fci` and its natural occupations from `qt.fci_rdm1`.
4. The energy per atom relative to the isolated atom ($-0.46658$ Ha) and the fraction of the correlation energy each method recovers.

**Plan before you code.** Which active orbitals are needed at large $R$? What NOONs do you expect at 4 bohr? Why can CAS(2,2) be poor even at moderate $R$?

**Milestones.** (1) RHF energies. (2) CASCI energies. (3) FCI and NOONs. (4) Interpretation.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def casci(h, eri, ncore, ncas, nelecas):
    c = slice(0, ncore); a = slice(ncore, ncore + ncas)
    Ecore = 2 * np.trace(h[c, c]) + 2 * np.einsum("iijj", eri[c, c, c, c]) - np.einsum("ijji", eri[c, c, c, c])
    heff = h[a, a] + 2 * np.einsum("tuii->tu", eri[a, a, c, c]) - np.einsum("tiiu->tu", eri[a, c, c, a])
    return Ecore + qt.fci(heff, eri[a, a, a, a], nelecas // 2, nelecas // 2)[0][0]

E_H = -0.46658
print("   R    method      E (Ha)     E/atom - E_H (eV)   % of E_corr")
for R in (1.4, 2.0, 2.8, 4.0):
    S, H, eri, En = qt.sto3g_hydrogens(np.arange(6) * R)
    r = qt.rhf(S, H, eri, 6); C = r["C"]
    h, g = C.T @ H @ C, qt.mo_eri(eri, C)
    Efci, vec, dets = qt.fci(h, g, 3, 3)
    E = {"RHF": r["E_el"], "CAS(2,2)": casci(h, g, 2, 2, 2), "CAS(4,4)": casci(h, g, 1, 4, 4), "FCI": Efci[0]}
    Ec = E["FCI"] - E["RHF"]
    for name, e in E.items():
        print(f" {R:4.1f}  {name:9s} {e + En:11.5f}   {((e + En) / 6 - E_H) * 27.2114:9.3f}"
              f"          {100 * (e - E['RHF']) / Ec:5.1f}")
    noons = np.sort(np.linalg.eigvalsh(qt.fci_rdm1(vec[:, 0], dets, 6)))[::-1]
    print("        FCI natural occupations:", np.round(noons, 3))
```

**Orbitals and spaces.** RHF orbitals of the chain are delocalised, ordered from the nodeless combination up. CAS(2,2) correlates the HOMO and LUMO; CAS(4,4) adds the next pair; CAS(6,6) is full CI in this basis.

**Near equilibrium** (1.4–2.0 bohr) the NOONs are close to 2 and 0 (1.99, 1.98, 1.95 at 1.4 bohr), correlation is mostly dynamic and spread over all orbitals, and the small active spaces recover only part of it: CAS(2,2) about 20 % of the correlation energy and CAS(4,4) 55–63 %.

**At large spacing** the six electrons localise one per atom. At 4 bohr RHF lies 2.3 eV per atom above the separated atoms (it keeps ionic configurations), the NOONs (1.45, 1.36, 1.22, 0.79, 0.64, 0.55) are heading towards 1, and every orbital pair is strongly correlated. CAS(2,2) then recovers only 9 % and CAS(4,4) 42 % of the correlation energy, and only the full valence space (6,6) gives the correct limit of six hydrogen atoms (energy per atom tending to $E_H$). The lesson generalises: in strongly correlated systems the active space must contain every orbital whose occupation deviates substantially from 0 or 2, and for extended systems that means all the valence orbitals: the motivation for DMRG in chains and for DMFT's local view in solids.
:::

## The research frontier

- **Automated multireference workflows**: black-box active-space selection (autoCAS from DMRG entanglement, AVAS, ASS1ST), and multistate methods (XMS-CASPT2, QD-NEVPT2) for excited-state dynamics.
- **Quantum computing for active spaces**: phase estimation and VQE for active spaces beyond classical reach, resource estimates for FeMoco and cytochrome P450 (Reiher et al. PNAS 2017; Lee et al. PRX Quantum 2021) and realistic assessments of quantum advantage.
- **Embedding**: density-matrix embedding theory (DMET), self-energy embedding and quantum-chemistry DMFT that place a multireference active space inside a periodic or molecular environment (Knizia and Chan; Zgid; Kotliar's quantum embedding).
- **Molecular spintronics**: multireference calculations of magnetic anisotropy and exchange in single-molecule magnets (Dy-based metallocenes with blocking temperatures above 77 K) and of spin-state switching in junctions.

**Read next.** Roos, Lindh, Malmqvist, Veryazov and Widmark, *Multiconfigurational Quantum Chemistry* (Wiley, 2016). Lischka et al., "Multireference approaches for excited states of molecules", *Chem. Rev.* 118, 7293 (2018). Chan and Sharma, "The density matrix renormalization group in quantum chemistry", *Annu. Rev. Phys. Chem.* 62, 465 (2011).
