---
title: "Relativistic Quantum Chemistry: Dirac, X2C, Effective Core Potentials and Spin–Orbit Coupling"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 8 h
summary: Why gold is yellow, mercury is liquid and heavy-metal interfaces produce spin–orbit torques. The Dirac equation and its one-electron spectrum; four-component methods and the negative-energy continuum; kinetic balance; the Pauli expansion (mass–velocity, Darwin, spin–orbit) and where it fails; scalar versus spin–orbit effects; direct and indirect relativistic effects (contraction of s and p, expansion of d and f); exact two-component (X2C), Douglas–Kroll–Hess and ZORA; effective core potentials and relativistic pseudopotentials; spin–orbit coupling in molecules, two-step and variational treatments; consequences for chemistry, magnetic anisotropy, phosphorescence and spin-dependent transport. Project - the one-electron Dirac equation in a Gaussian basis for hydrogen-like ions from Z = 1 to 80, its exact two-component decoupling, and relativistic orbital contraction.
---

Electrons near heavy nuclei move at a significant fraction of the speed of light: the 1s electron of gold has an average speed of about $Z/c = 79/137\approx0.58c$. Relativity changes the energies and sizes of orbitals and introduces spin–orbit coupling, which in turn produces the spin Hall effect, spin–orbit torques, magnetic anisotropy, Rashba splittings and topological band inversions that dominate modern spintronics (Modules 13–14). This module explains how quantum chemistry includes relativity, from the four-component Dirac equation to the two-component and pseudopotential methods used in practice.

## 47.1 The Dirac equation

For one electron in a potential $V$, the Dirac equation couples a large component $\psi^L$ and a small component $\psi^S$ (each a two-component spinor):

$$\begin{pmatrix}V & c\,\boldsymbol\sigma\cdot\mathbf p\\ c\,\boldsymbol\sigma\cdot\mathbf p & V - 2c^2\end{pmatrix}\begin{pmatrix}\psi^L\\ \psi^S\end{pmatrix} = E\begin{pmatrix}\psi^L\\ \psi^S\end{pmatrix},$$

with the rest energy subtracted, $c = 137.036$ in atomic units. Its spectrum has positive-energy (electronic) states and a negative-energy continuum below $-2c^2$ (positronic states). For a hydrogen-like ion with a point nucleus the levels are known exactly,

$$E_{n\kappa} = c^2\Big[\Big(1 + \frac{(Z/c)^2}{(n - |\kappa| + \gamma)^2}\Big)^{-1/2} - 1\Big],\qquad\gamma = \sqrt{\kappa^2 - (Z/c)^2},$$

with $\kappa = -(l + 1)$ for $j = l + \frac12$ and $\kappa = l$ for $j = l - \frac12$. Levels depend on $n$ and $j$ only: $2s_{1/2}$ and $2p_{1/2}$ are degenerate (lifted by QED: the Lamb shift), while $2p_{1/2}$ and $2p_{3/2}$ are split by **spin–orbit coupling** (the fine structure).

**Many-electron relativistic methods** use the Dirac–Coulomb (or Dirac–Coulomb–Breit) Hamiltonian with the no-pair projection (electrons only, no pair creation) and Dirac–Hartree–Fock, followed by relativistic MP2, CC or CI (codes DIRAC, ReSpect, BERTHA). Basis sets must satisfy **kinetic balance**: the small-component basis must contain $\boldsymbol\sigma\cdot\mathbf p$ applied to the large-component basis, or variational collapse into the negative continuum occurs.

:::exercise Dirac energy levels and fine structure
Write `dirac_level(n, kappa, Z)` returning the exact Dirac energy (Hartree, rest energy subtracted) of a hydrogen-like ion, and use it to compute (a) the $2p_{3/2} - 2p_{1/2}$ fine-structure splitting of hydrogen in cm⁻¹ (1 Ha = 219474.63 cm⁻¹) and (b) the relativistic stabilisation of the 1s level of a gold ion (Z = 79).

```python starter
import numpy as np

def dirac_level(n, kappa, Z, c=137.035999):
    return -Z ** 2 / (2 * n ** 2)
```

```python solution
import numpy as np

def dirac_level(n, kappa, Z, c=137.035999):
    a = Z / c
    gamma = np.sqrt(kappa ** 2 - a ** 2)
    return c ** 2 * ((1 + a ** 2 / (n - abs(kappa) + gamma) ** 2) ** -0.5 - 1)
```

```python tests
import numpy as np
check(abs(dirac_level(1, -1, 1) - (-0.5000066566)) < 1e-9, "hydrogen 1s: -0.5000067 Ha (slightly below -1/2)")
fs = (dirac_level(2, -2, 1) - dirac_level(2, 1, 1)) * 219474.63
check(abs(fs - 0.3652) < 1e-3, f"hydrogen 2p fine structure: {fs:.4f} cm^-1 (10.9 GHz)")
check(abs(dirac_level(2, -1, 1) - dirac_level(2, 1, 1)) < 1e-14, "2s1/2 and 2p1/2 are degenerate in the Dirac equation (Lamb shift needs QED)")
gold = dirac_level(1, -1, 79) - (-79 ** 2 / 2)
check(gold < -250, f"Au 1s is stabilised by {-gold:.0f} Ha relative to the Schrodinger value")
```

**Line by line.** The formula is Dirac's exact solution for a point Coulomb potential; for small $Z/c$ it reduces to $-Z^2/2n^2$ plus corrections of relative order $(Z/c)^2$. Hydrogen's fine structure of 0.365 cm⁻¹ is the textbook value. For gold's 1s, the correction is about 300 Ha (8 keV), roughly 10 % of the total, and the 1s orbital contracts by about 20 %; outer s orbitals, orthogonal to the core, contract too. That contraction of 6s (and expansion of 5d) explains gold's colour (a 5d→6s absorption in the blue) and the strong Au–S and Au–Au bonds used in molecular junctions.
:::

## 47.2 The Pauli expansion and its limits

Eliminating the small component to first order in $1/c^2$ gives the **Pauli Hamiltonian**:

$$\hat H_{Pauli} = \hat H_{NR} - \frac{p^4}{8c^2} + \frac{\nabla^2V}{8c^2} + \frac{1}{4c^2}\boldsymbol\sigma\cdot(\nabla V\times\mathbf p),$$

the **mass–velocity**, **Darwin** and **spin–orbit** terms (the last becomes $\frac{Z}{2c^2r^3}\mathbf L\cdot\mathbf S$ for a Coulomb potential, the Breit–Pauli spin–orbit operator in molecules with two-electron terms added). The first two are **scalar relativistic** effects; the third couples spin and orbit. Used variationally, the Pauli operator is unbounded below (the $p^4$ term), so it is only valid as a first-order perturbation, and it fails for heavy elements where $(Z/c)^2$ is not small.

## 47.3 Two-component methods and effective core potentials

Practical relativistic chemistry decouples the large and small components exactly or to high order, keeping a two-component (or one-component, scalar) Hamiltonian:

- **Douglas–Kroll–Hess** (DKH; Douglas and Kroll 1974, Hess 1986): a sequence of unitary transformations in powers of the external potential; DKH2 is the standard scalar-relativistic Hamiltonian in many codes.
- **Exact two-component** (X2C; Kutzelnigg, Liu, Saue, Iliaš): in a finite basis, diagonalise the one-electron Dirac matrix once, construct the decoupling operator $X = C^S(C^L)^{-1}$ from the electronic eigenvectors and the renormalisation $R$, and obtain a two-component one-electron Hamiltonian that reproduces the positive-energy spectrum **exactly**; two-electron "picture change" effects are approximated (atomic mean-field spin–orbit, AMFI). X2C is now the default for accurate heavy-element calculations.
- **ZORA** (zeroth-order regular approximation; van Lenthe, Baerends, Snijders): expands in $E/(2c^2 - V)$, regular near the nucleus; standard in ADF and ORCA for DFT.
- **Effective core potentials** (ECPs, relativistic pseudopotentials; Stuttgart/Cologne, LANL, CRENBL): replace core electrons by a potential fitted to all-electron relativistic atomic calculations, with scalar and spin–orbit parts. Plane-wave pseudopotentials in solid-state DFT codes (fully relativistic PAW and norm-conserving sets) do the same, which is how spin–orbit enters band structures for Hall and torque calculations.

## 47.4 Effects on chemistry and physics

- **Direct effects**: s and p₁/₂ orbitals contract and are stabilised (mass increase near the nucleus). **Indirect effects**: d and f orbitals, screened better by the contracted s and p shells, expand and are destabilised.
- **Chemistry**: the inert-pair effect in Tl, Pb, Bi; the liquidity of mercury; the high electron affinity, aurophilicity and colour of gold; the 6s stabilisation behind lead-acid battery voltages (Ahuja et al., PRL 2011).
- **Spin–orbit coupling**: splitting of p, d and f levels; mixing of singlets and triplets, which makes phosphorescence and intersystem crossing possible (Module 44 noted that triplets are dark without it); magnetic anisotropy and single-molecule magnets; zero-field splitting.
- **Solids and transport**: Rashba and Dresselhaus splittings at interfaces, spin Hall conductivities of Pt, W and Ta, band inversion in topological insulators (Bi₂Se₃, HgTe), large magnetic anisotropy in CoPt and FePt, and spin–orbit torques in heavy-metal/ferromagnet bilayers. In Wannier and tight-binding models (Module 21) spin–orbit appears as on-site $\lambda\mathbf L\cdot\mathbf S$ terms whose size follows the atomic values (≈ 0.05 eV for 3d, 0.3–0.6 eV for 5d).

:::quiz multi
Which statements are correct?
- [x] Relativistic effects contract s orbitals and expand d orbitals of heavy elements
- [x] X2C reproduces the positive-energy spectrum of the one-electron Dirac Hamiltonian exactly in a given basis
- [ ] The Pauli Hamiltonian can be used variationally for heavy elements
- [x] Spin–orbit coupling makes singlet–triplet transitions weakly allowed
> The Pauli mass–velocity term $-p^4/8c^2$ is unbounded below; variational use collapses. It is a first-order perturbation only, inadequate when $(Z/c)^2$ is not small.
:::

## Challenge questions

1. **Why is kinetic balance needed?** What goes wrong if the small-component basis is chosen independently?

:::answer Answer
In the non-relativistic limit the small component satisfies $\psi^S\approx\frac{\boldsymbol\sigma\cdot\mathbf p}{2c}\psi^L$. If the small-component basis cannot represent $\boldsymbol\sigma\cdot\mathbf p\,\chi^L$ for every large-component function $\chi^L$, the kinetic energy $c\,\boldsymbol\sigma\cdot\mathbf p$ coupling is misrepresented: the matrix eigenvalues no longer approach the Schrödinger limit as $c\to\infty$, and electronic energies can fall below the exact ones (variational collapse into the negative continuum). Kinetic balance builds the small basis as $\boldsymbol\sigma\cdot\mathbf p\chi^L$, which guarantees the correct non-relativistic limit; the "modified Dirac" formulation used in the project does exactly this.
:::

2. **The Pauli expansion's validity.** For which Z does the first-order Pauli correction to the 1s energy differ from the exact Dirac correction by more than 10 %?

:::answer Answer
The first-order correction is $-Z^4/(8c^2)$; the exact correction is $E_{1s} + Z^2/2$. Their ratio deviates from 1 at relative order $(Z/c)^2$: expanding the Dirac formula, $E_{1s} = -\frac{Z^2}{2} - \frac{Z^4}{8c^2} - \frac{Z^6}{16c^4} - \ldots$, so the second-order term is $\frac{Z^2}{2c^2}$ of the first. A 10 % deviation needs $Z^2/2c^2\approx0.1$, i.e. $Z\approx61$; in practice, perturbative Pauli corrections are inadequate beyond the 4d elements and all-order methods (X2C, DKH, ZORA) are needed.
:::

3. **Spin–orbit in a Wannier model.** A DFT calculation without spin–orbit coupling is Wannierised with $d$ orbitals; how do you add spin–orbit to compute a spin Hall conductivity, and what is lost?

:::answer Answer
Double the basis with spin and add an on-site term $\lambda\,\mathbf L\cdot\mathbf S$ in the $d$ subspace (with $\lambda$ from atomic calculations or fitted to a fully relativistic band structure). This captures the dominant atomic spin–orbit coupling and is common in tight-binding models of Pt or W. What is lost: spin–orbit effects on orbitals not in the Wannier set ($p$ states of heavy ligands), changes of hoppings and crystal fields caused by relativistic orbital contraction (scalar effects), and the exact form of interface spin–orbit (Rashba) fields; a fully relativistic DFT calculation Wannierised with spinor projections avoids these errors.
:::

## Plan your project: Dirac and X2C in a Gaussian basis

You will solve the one-electron Dirac equation for $s_{1/2}$ states of hydrogen-like ions in a basis of 45 even-tempered Gaussians with kinetic balance (the "modified Dirac" equation), compare with the exact formula for $Z = 1$–80, perform the exact two-component decoupling, and measure the relativistic contraction of the 1s orbital.

**What to build.**

1. Matrices for normalised $s$ Gaussians $e^{-ar^2}$: overlap $S$, kinetic $T$, nuclear attraction $V$, and $W = \langle\nabla\chi_i|V|\nabla\chi_j\rangle$ (which equals $\langle\boldsymbol\sigma\cdot\mathbf p\,\chi_i|V|\boldsymbol\sigma\cdot\mathbf p\,\chi_j\rangle$ for $s$ functions), and $\langle r\rangle$ matrices.
2. The modified Dirac equation $\begin{pmatrix}V & T\\ T & \frac{W}{4c^2} - T\end{pmatrix}\begin{pmatrix}A\\ B\end{pmatrix} = E\begin{pmatrix}S & 0\\ 0 & \frac{T}{2c^2}\end{pmatrix}\begin{pmatrix}A\\ B\end{pmatrix}$; the electronic solutions are the upper half of the spectrum.
3. X2C: $X = BA^{-1}$, $\tilde S = S + X^T\frac{T}{2c^2}X$, $R = S^{-1/2}(S^{-1/2}\tilde SS^{-1/2})^{-1/2}S^{1/2}$, $h^{X2C} = R^T[V + TX + X^TT + X^T(\frac{W}{4c^2} - T)X]R$.
4. The non-relativistic Schrödinger energy in the same basis; the first-order Pauli correction; $\langle r\rangle_{1s}$ (large component, normalised with both components) against the non-relativistic $3/2Z$.

**Plan before you code.** What should happen as $c\to\infty$? Why is the X2C eigenvalue exactly the Dirac one? How should the relativistic correction scale with Z?

**Milestones.** (1) Matrices. (2) Dirac energies vs exact. (3) X2C. (4) Contraction and Pauli comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

c = 137.035999

def matrices(Z, ex):
    a, b = ex[:, None], ex[None, :]; p = a + b
    N = (2 * a / np.pi) ** 0.75 * (2 * b / np.pi) ** 0.75
    S = N * (np.pi / p) ** 1.5
    T = 3 * a * b / p * S
    V = -Z * 2 * np.pi / p * N
    W = -8 * np.pi * a * b * Z / p ** 2 * N                # <grad chi_i | V | grad chi_j>
    Rm = N * 2 * np.pi / p ** 2                            # <chi_i | r | chi_j>
    return S, T, V, W, Rm

def msqrt(A, power):
    w, u = np.linalg.eigh(A); return u @ np.diag(w ** power) @ u.T

def solve(Z, ex):
    S, T, V, W, Rm = matrices(Z, ex); n = len(ex); O = np.zeros((n, n))
    H = np.block([[V, T], [T, W / (4 * c * c) - T]])
    M = np.block([[S, O], [O, T / (2 * c * c)]])
    Xh = msqrt(M, -0.5)
    e, Cp = np.linalg.eigh(Xh @ H @ Xh); C = Xh @ Cp
    eD, CD = e[n:], C[:, n:]                               # electronic (upper) half of the spectrum
    A, B = CD[:n], CD[n:]
    X = B @ np.linalg.inv(A)
    St = S + X.T @ (T / (2 * c * c)) @ X
    R = msqrt(S, -0.5) @ msqrt(msqrt(S, -0.5) @ St @ msqrt(S, -0.5), -0.5) @ msqrt(S, 0.5)
    hx = R.T @ (V + T @ X + X.T @ T + X.T @ (W / (4 * c * c) - T) @ X) @ R
    eX = np.linalg.eigvalsh(msqrt(S, -0.5) @ hx @ msqrt(S, -0.5))
    eNR, CNR = np.linalg.eigh(msqrt(S, -0.5) @ (T + V) @ msqrt(S, -0.5))
    a1, b1 = A[:, 0], B[:, 0]
    norm = a1 @ S @ a1 + b1 @ (T / (2 * c * c)) @ b1       # both components contribute to the norm
    r_rel = (a1 @ Rm @ a1) / norm                            # large-component estimate of <r>
    v = msqrt(S, -0.5) @ CNR[:, 0]
    r_nr = v @ Rm @ v
    return eD, eX, eNR, r_rel, r_nr

def exact(n, kappa, Z):
    a = Z / c; g = np.sqrt(kappa ** 2 - a ** 2)
    return c ** 2 * ((1 + a ** 2 / (n - abs(kappa) + g) ** 2) ** -0.5 - 1)

ex = np.geomspace(1e-2, 1e9, 45)
print("  Z   E1s Dirac (basis)   exact        X2C - Dirac   rel. corr.   Pauli 1st order   2s Dirac vs exact    <r>_rel/<r>_NR")
for Z in (1, 20, 50, 80):
    eD, eX, eNR, r_rel, r_nr = solve(Z, ex)
    corr = eD[0] - eNR[0]
    print(f" {Z:2d}  {eD[0]:14.6f}  {exact(1, -1, Z):14.6f}  {eX[0] - eD[0]:9.1e}  {corr:12.4f}  {-Z ** 4 / (8 * c * c):12.4f}"
          f"   {eD[1]:11.5f} / {exact(2, -1, Z):11.5f}   {r_rel / r_nr:.4f}")
```

**Matrices.** For normalised $s$ Gaussians every integral is analytic: kinetic $3ab/(a + b)$ times the overlap, Coulomb attraction $2\pi/(a + b)$ times the normalisation, and the $W$ matrix, $\int\nabla\chi_i\cdot\nabla\chi_j\,V$, which is the small-component potential energy of the kinetically balanced basis $\boldsymbol\sigma\cdot\mathbf p\chi$. The exponents span eleven decades because the Dirac 1s function of a point nucleus has a weak singularity ($r^{\gamma - 1}$) that needs very tight functions.

**Dirac.** The modified Dirac matrix has $2n$ eigenvalues: $n$ near $-2c^2$ (the negative continuum, discretised) and $n$ electronic ones. The 1s energies agree with the exact formula to $10^{-6}$ Ha at $Z = 1$ and to about 0.015 Ha (4 ppm) at $Z = 80$, where the singularity is strongest.

**X2C.** Building $X$ from the electronic eigenvectors and renormalising gives a one-component Hamiltonian whose lowest eigenvalue equals the Dirac one to $10^{-9}$ Ha or better: X2C is exact for one electron, which is why it reproduces four-component accuracy at two-component cost in molecules (where only the two-electron picture-change corrections are approximate).

**Scaling and Pauli.** The relativistic correction grows from $6.7\times10^{-6}$ Ha at $Z = 1$ to 332 Ha at $Z = 80$ (10 % of the total). The first-order Pauli value $-Z^4/8c^2$ agrees at small $Z$ but underestimates the correction at $Z = 80$ by about 20 %, as challenge question 2 predicted. The 2s₁/₂ level agrees with the exact formula too. The ratio of $\langle r\rangle$ shows the **relativistic contraction** of the 1s orbital: about 1 % at $Z = 20$, 8 % at $Z = 50$ and 21 % at $Z = 80$, the origin of the chemistry of the 6th row.
:::

## The research frontier

- **Relativistic correlated methods at scale**: X2C-based coupled cluster and DMRG for heavy-element and actinide chemistry; four-component methods for heavy-atom molecular magnets and qubits.
- **Spin–orbit physics in materials**: first-principles spin–orbit torques, orbital Hall effects and their interplay with relativistic band structures in light versus heavy metals; Wannier-based spin–orbit models with accurate interface fields.
- **QED effects in chemistry**: effective QED potentials (Lamb shift, vacuum polarisation) for heavy atoms and their measurable consequences in ionisation energies of superheavy elements.
- **Relativistic properties**: NMR and EPR of heavy-element compounds, parity-violation and electron-EDM searches in heavy polar molecules.

**Read next.** Dyall and Fægri, *Introduction to Relativistic Quantum Chemistry* (OUP, 2007). Reiher and Wolf, *Relativistic Quantum Chemistry* (Wiley-VCH, 2nd ed. 2015). Pyykkö, "Relativistic effects in chemistry: more common than you thought", *Annu. Rev. Phys. Chem.* 63, 45 (2012). Saue, "Relativistic Hamiltonians for chemistry: a primer", *ChemPhysChem* 12, 3077 (2011).
