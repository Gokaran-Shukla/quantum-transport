---
title: "Molecular Properties and Response Theory"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 8 h
summary: Everything a molecule does in a field is a derivative of its energy. Properties as energy derivatives; the dipole moment and its origin dependence for ions; finite-field methods; the 2n+1 rule and Wigner's theorem; coupled-perturbed Hartree–Fock (CPHF) and relaxed versus unrelaxed densities; static and frequency-dependent polarisabilities from linear response, sum-over-states, the Thomas–Reiche–Kuhn rule and dispersion (C6) coefficients; hyperpolarisabilities and nonlinear optics; infrared and Raman intensities; magnetic properties: NMR shielding, the gauge-origin problem and GIAOs, spin–spin coupling, EPR g-tensors and hyperfine couplings; and why polarisabilities matter for image charges and screening in junctions. Project - polarisability of a hydrogen chain by finite fields, CPHF, sum-over-states and full CI, and its frequency dependence up to the first resonance.
---

Energies and structures are not the only output of a quantum chemistry calculation. Experiments measure how molecules respond to electric and magnetic fields: dipole moments, polarisabilities, infrared and Raman intensities, NMR chemical shifts, EPR parameters. For transport these quantities are not side issues: a molecule's polarisability sets the image-charge and screening energies that move its levels in a junction (Module 23), the dispersion forces that hold it on an electrode, and its response to the gate field. This module builds the unified framework: properties are derivatives of the energy with respect to perturbations, computed either numerically or by **response theory**.

## 46.1 Properties as derivatives

In a static uniform electric field $\mathbf F$ the energy expands as

$$E(\mathbf F) = E_0 - \mu_iF_i - \frac12\alpha_{ij}F_iF_j - \frac16\beta_{ijk}F_iF_jF_k - \frac1{24}\gamma_{ijkl}F_iF_jF_kF_l - \cdots,$$

defining the permanent **dipole** $\boldsymbol\mu$, the **polarisability** $\alpha$ and the first and second **hyperpolarisabilities** $\beta$, $\gamma$. Magnetic fields give magnetisabilities, NMR shielding tensors (mixed derivatives with respect to the field and a nuclear magnetic moment), spin–spin couplings and EPR parameters; nuclear displacements give forces, force constants and, mixed with fields, IR and Raman intensities.

For an exact or fully variational wavefunction, the **Hellmann–Feynman theorem** gives first derivatives as expectation values, $\mu = -\partial E/\partial F = \langle\Psi|\hat\mu|\Psi\rangle$. **Wigner's 2n+1 rule**: the wavefunction to order $n$ determines the energy to order $2n + 1$; for example, the first-order wavefunction response gives $\alpha$ and $\beta$. Non-variational methods (MP2, CC) need the **relaxed density**, which includes orbital (and amplitude) response; the unrelaxed expectation value differs from the energy derivative.

**Origin dependence.** The dipole of a charged molecule depends on the origin: shifting it by $\mathbf d$ changes $\boldsymbol\mu$ by $q\mathbf d$, where $q$ is the net charge. Only for neutral molecules is the dipole an intrinsic property; for ions one quotes it relative to the centre of mass or of nuclear charge.

## 46.2 Finite fields

The simplest approach adds the field to the one-electron Hamiltonian, $h\to h + \mathbf F\cdot\mathbf r$ (electrons have charge $-1$), solves the SCF or correlated problem at a few field strengths, and differentiates numerically: $\mu\approx-[E(F) - E(-F)]/2F$, $\alpha\approx-[E(F) - 2E(0) + E(-F)]/F^2$. It works with any method that gives energies, including CCSD(T), at the price of several calculations per component and careful step sizes (too large: higher-order contamination; too small: numerical noise). Basis sets need diffuse and polarisation functions: a basis of only $s$ functions on a linear molecule gives zero polarisability perpendicular to the axis, whatever the method.

:::exercise Finite-field derivatives
Write `ff_props(E, h)` that returns `(mu, alpha)` from an energy function `E(F)` using central differences with step `h`, $\mu = -[E(h) - E(-h)]/2h$ and $\alpha = -[E(h) - 2E(0) + E(-h)]/h^2$. Test on the model $E = -1 - 0.3F - \frac12\,4F^2 - \frac16\,50F^3 - \frac1{24}\,2000F^4$ and show how the error depends on $h$.

```python starter
def ff_props(E, h):
    return 0.0, 0.0
```

```python solution
def ff_props(E, h):
    Ep, E0, Em = E(h), E(0.0), E(-h)
    return -(Ep - Em) / (2 * h), -(Ep - 2 * E0 + Em) / h ** 2
```

```python tests
import numpy as np
E = lambda F: -1 - 0.3 * F - 0.5 * 4 * F ** 2 - 50 / 6 * F ** 3 - 2000 / 24 * F ** 4
mu, a = ff_props(E, 1e-3)
check(abs(mu - 0.3) < 1e-4 and abs(a - 4) < 1e-3, f"small step: mu = {mu:.5f}, alpha = {a:.5f}")
mu2, a2 = ff_props(E, 0.05)
check(abs(a2 - 4) > 0.3, f"large step: alpha = {a2:.3f} is contaminated by the fourth-order term (gamma h^2 / 12)")
mu3, a3 = ff_props(lambda F: E(F) + 1e-12 * np.cos(1e7 * F), 1e-6)
check(abs(a3 - 4) > 1e-3, "tiny step: noise in the energy (1e-12 Ha) is amplified by 1/h^2")
```

**Line by line.** Central differences cancel the even (odd) terms for the first (second) derivative: the error in $\mu$ is $-\beta h^2/6$ and in $\alpha$ is $-\gamma h^2/12$. With $\gamma = 2000$ a step of 0.05 a.u. (a field of 26 V/nm) changes $\alpha$ by 0.4; with $10^{-6}$ a.u. an energy noise of $10^{-12}$ Ha becomes an error of order 1 in $\alpha$. Fields of $10^{-3}$–$10^{-4}$ a.u. with SCF energies converged to $10^{-11}$ Ha are the usual compromise, or Richardson extrapolation over several steps.
:::

## 46.3 Coupled-perturbed Hartree–Fock and linear response

Analytically, the first-order change of the HF orbitals in a field is found by solving the **CPHF** equations. For a real static perturbation $\hat V = \hat\mu_x$ (here $\hat\mu = -\hat x$ for electrons, but the sign cancels in $\alpha$) on a closed-shell molecule,

$$(A + B)\,\mathbf U = -\boldsymbol\mu_{ia},\qquad\alpha_{xx} = 4\,\boldsymbol\mu^T(A + B)^{-1}\boldsymbol\mu,$$

with the singlet $A$ and $B$ of Module 44 and $\mu_{ia} = \langle i|x|a\rangle$. The **uncoupled** approximation drops the two-electron terms, $\alpha\approx4\sum_{ia}\mu_{ia}^2/(\varepsilon_a - \varepsilon_i)$: it neglects the screening of the field by the other electrons. For a frequency $\omega$, the same linear-response theory gives

$$\alpha(\omega) = 4\,\boldsymbol\mu^T\big[(A + B) - \omega^2(A - B)^{-1}\big]^{-1}\boldsymbol\mu = \sum_n\frac{2\omega_n|\mu_{0n}|^2}{\omega_n^2 - \omega^2},$$

the **sum-over-states** form with TDHF excitation energies and transition moments: $\alpha(\omega)$ diverges at each dipole-allowed excitation, and below the first one it rises as $\alpha(0)(1 + S\omega^2 + \ldots)$ (the Cauchy dispersion of the refractive index). Integrating $\alpha(i\omega)$ over imaginary frequencies gives the **dispersion coefficient** $C_6 = \frac3\pi\int_0^\infty\alpha_A(i\omega)\alpha_B(i\omega)d\omega$ of the van der Waals interaction (Casimir–Polder), which DFT-D and many-body dispersion methods parametrise. Correlated response is available at the MP2, CC2, CCSD and CC3 levels (linear-response CC), and TDDFT gives polarisabilities of large systems.

:::exercise CPHF polarisability
Write `cphf_alpha(eps, g, nocc, mu_mo)` returning the static polarisability $\alpha = 4\boldsymbol\mu^T(A + B)^{-1}\boldsymbol\mu$ with $A_{ia,jb} = (\varepsilon_a - \varepsilon_i)\delta + 2(ia|jb) - (ij|ab)$, $B_{ia,jb} = 2(ia|jb) - (ib|ja)$, and `mu_mo` the dipole integrals in the MO basis. Check it against a finite-field RHF calculation for a four-atom hydrogen chain.

```python starter
import numpy as np

def cphf_alpha(eps, g, nocc, mu_mo):
    return 0.0
```

```python solution
import numpy as np

def cphf_alpha(eps, g, nocc, mu_mo):
    n = len(eps); P = [(i, a) for i in range(nocc) for a in range(nocc, n)]
    A = np.diag([eps[a] - eps[i] for i, a in P]) + np.array([[2 * g[i, a, j, b] - g[i, j, a, b] for j, b in P] for i, a in P])
    B = np.array([[2 * g[i, a, j, b] - g[i, b, j, a] for j, b in P] for i, a in P])
    mu = np.array([mu_mo[i, a] for i, a in P])
    return 4 * mu @ np.linalg.solve(A + B, mu)
```

```python tests
import numpy as np
import qt
X = np.c_[np.arange(4) * 1.8 - 2.7, np.zeros(4), np.zeros(4)]
m = qt.sto3g_molecule(X, [1] * 4); dx = m["dip"][0]
r = qt.rhf(m["S"], m["H"], m["eri"], 4); C = r["C"]
a = cphf_alpha(r["eps"], qt.mo_eri(m["eri"], C), 2, C.T @ dx @ C)
E = lambda F: qt.rhf(m["S"], m["H"] + F * dx, m["eri"], 4)["E_el"]
h = 1e-3
aff = -(E(h) - 2 * E(0) + E(-h)) / h ** 2
check(abs(a - aff) < 1e-3, f"CPHF {a:.4f} = finite-field RHF {aff:.4f} a.u.")
check(abs(cphf_alpha(r["eps"], 0 * qt.mo_eri(m["eri"], C), 2, C.T @ dx @ C) - 4 * sum((C.T @ dx @ C)[i, b] ** 2 / (r["eps"][b] - r["eps"][i]) for i in range(2) for b in range(2, 4))) < 1e-10, "with the two-electron terms removed, CPHF reduces to the uncoupled sum")
```

**Line by line.** The field mixes each occupied orbital with the virtual ones; the first-order mixing coefficients $\mathbf U$ solve a linear system whose matrix is the orbital Hessian $A + B$ (Module 44): the same matrix that decides HF stability. The two-electron terms describe how the induced density changes the Fock operator (local-field or screening effects). Because the RHF energy is variational, the analytic CPHF result and the numerical second derivative agree to the finite-difference accuracy.
:::

## 46.4 Vibrational spectroscopy intensities

IR intensities are proportional to $|\partial\boldsymbol\mu/\partial Q_k|^2$ for normal mode $Q_k$ (Module 45); Raman activities depend on $\partial\alpha/\partial Q_k$. Both are mixed second or third derivatives with respect to fields and nuclear positions, obtained analytically from CPHF/CPKS or by finite differences of dipoles and polarisabilities along the normal modes. **Atomic polar tensors** and **Born effective charges** are the same derivatives, central to phonon–polariton physics and to LO–TO splitting in polar crystals (Fröhlich coupling, Module 24).

## 46.5 Magnetic properties

A magnetic field enters through the vector potential $\mathbf A = \frac12\mathbf B\times(\mathbf r - \mathbf O)$, which depends on a **gauge origin** $\mathbf O$. Exact results do not depend on $\mathbf O$, but finite-basis calculations do. **Gauge-including atomic orbitals** (GIAOs, London orbitals; Ditchfield, Wolinski–Hinton–Pulay) attach a field-dependent phase to each basis function and remove the problem, making NMR **shielding tensors** $\sigma_{ij} = \partial^2E/\partial B_i\partial m_j$ reliable; chemical shifts relative to a reference (TMS) are then accurate to a few ppm for $^{13}$C with DFT and better with CCSD(T). **Spin–spin coupling constants** need Fermi-contact, spin-dipolar and orbital terms and good core basis functions. **EPR g-tensors** arise from spin–orbit coupling (Module 47) and **hyperfine couplings** from the spin density at the nuclei: sensitive tests of open-shell wavefunctions and spin contamination (Module 26), and directly relevant to spin qubits in molecules and defects.

:::quiz multi
Which statements are correct?
- [x] The dipole moment of a charged molecule depends on the choice of origin
- [x] The CPHF matrix for a static real perturbation is the same as the orbital Hessian that controls RHF stability
- [ ] The uncoupled sum over orbital pairs gives the exact Hartree–Fock polarisability
- [x] A basis of only s functions gives zero polarisability perpendicular to a linear chain of atoms
> The uncoupled sum neglects the change of the Fock operator caused by the induced density (screening). Without $p$ functions an atom-centred $s$ basis cannot polarise sideways, a classic basis-set artefact.
:::

## Challenge questions

1. **Hellmann–Feynman for MP2.** Why does the MP2 dipole computed as an expectation value with the MP2 wavefunction differ from $-\partial E_{MP2}/\partial F$?

:::answer Answer
The MP2 energy is not stationary with respect to the orbitals (they come from HF, not from minimising the MP2 energy) or with respect to the first-order amplitudes in the full sense. The energy derivative therefore contains terms from the orbital response $\partial C/\partial F$, which an expectation value with the unperturbed wavefunction misses. The "relaxed density" adds exactly these contributions (via the Z-vector equations); it gives the true derivative and agrees with finite-field MP2, while the unrelaxed density does not.
:::

2. **Why does $\alpha$ grow with chain length faster than linearly?** For conjugated chains $\alpha\propto N^a$ with $a > 1$ for short chains. Explain with the sum-over-states formula.

:::answer Answer
$\alpha\approx\sum_n2|\mu_{0n}|^2/\omega_n$. In a longer conjugated chain the lowest excitation energy $\omega_1$ decreases (the HOMO–LUMO gap closes) and the transition dipole $|\mu_{01}|$ grows roughly with the length of the delocalised orbital. Both effects increase $\alpha$, giving superlinear growth until the excitation becomes localised (the gap saturates for bond-alternating chains) and $\alpha$ per unit reaches a constant. Second hyperpolarisabilities grow even faster, which is why long conjugated molecules are studied for nonlinear optics.
:::

3. **Image charges and polarisability.** How does a molecule's polarisability enter the level alignment of Module 23?

:::answer Answer
The image-charge model treats the metal as a perfect conductor and the added charge as a point charge. A more complete picture includes the molecule's own polarisability, which screens the added charge internally (the gas-phase polarisation energy already contained in IP and EA), and the mutual polarisation of molecule and metal. For large polarisable molecules, the effective position of the added charge and the screening by the molecule itself change the renormalisation by tenths of an eV; GW captures both, and polarisable-continuum or microelectrostatic models of molecular films use the polarisability tensor directly.
:::

## Plan your project: polarisability of a hydrogen chain

You will compute the longitudinal polarisability of a linear H₄ chain (spacing 1.8 bohr, STO-3G) by finite-field RHF, CPHF, the uncoupled approximation and finite-field full CI, then the frequency-dependent TDHF polarisability up to the first resonance, and finally the origin dependence of the HeH⁺ dipole.

**What to build.**

1. Integrals with dipoles from `qt.sto3g_molecule`; the field term $h\to h + F x$.
2. RHF and full-CI energies at $F = 0, \pm10^{-3}$ a.u.; $\alpha$ by central differences.
3. CPHF (exercise 46.3) and the uncoupled sum.
4. $\alpha(\omega)$ from $4\boldsymbol\mu^T[(A + B) - \omega^2(A - B)^{-1}]^{-1}\boldsymbol\mu$ on a frequency grid below the first TDHF excitation, and its pole.
5. The HeH⁺ dipole (bond length 1.4632 bohr, Szabo–Ostlund's STO-3G example) with two different origins.

**Plan before you code.** Why should finite-field RHF equal CPHF? Why should correlation lower $\alpha$ here? Where is the first pole of $\alpha(\omega)$?

**Milestones.** (1) Finite-field values. (2) CPHF and uncoupled. (3) Dispersion curve. (4) Ion dipole.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

X = np.c_[np.arange(4) * 1.8 - 2.7, np.zeros(4), np.zeros(4)]
m = qt.sto3g_molecule(X, [1] * 4); dx = m["dip"][0]

def E_rhf(F):
    return qt.rhf(m["S"], m["H"] + F * dx, m["eri"], 4)["E_el"]

def E_fci(F):
    hF = m["H"] + F * dx
    C = qt.rhf(m["S"], hF, m["eri"], 4)["C"]
    return qt.fci(C.T @ hF @ C, qt.mo_eri(m["eri"], C), 2, 2)[0][0]

h = 1e-3
alpha_ff = {name: -(E(h) - 2 * E(0) + E(-h)) / h ** 2 for name, E in (("RHF", E_rhf), ("FCI", E_fci))}

r = qt.rhf(m["S"], m["H"], m["eri"], 4); C = r["C"]; eps = r["eps"]; g = qt.mo_eri(m["eri"], C)
P = [(i, a) for i in range(2) for a in range(2, 4)]
A = np.diag([eps[a] - eps[i] for i, a in P]) + np.array([[2 * g[i, a, j, b] - g[i, j, a, b] for j, b in P] for i, a in P])
B = np.array([[2 * g[i, a, j, b] - g[i, b, j, a] for j, b in P] for i, a in P])
mu = np.array([(C.T @ dx @ C)[i, a] for i, a in P])
alpha_cphf = 4 * mu @ np.linalg.solve(A + B, mu)
alpha_unc = 4 * np.sum(mu ** 2 / np.array([eps[a] - eps[i] for i, a in P]))
print(f"alpha (a.u.): finite-field RHF {alpha_ff['RHF']:.3f}, CPHF {alpha_cphf:.3f}, uncoupled {alpha_unc:.3f}, finite-field FCI {alpha_ff['FCI']:.3f}")

e, U = np.linalg.eigh(A - B); R = U @ np.diag(np.sqrt(e)) @ U.T
w_tdhf = np.sqrt(np.linalg.eigvalsh(R @ (A + B) @ R))
AmBinv = np.linalg.inv(A - B)
alpha_w = lambda w: 4 * mu @ np.linalg.solve((A + B) - w ** 2 * AmBinv, mu)
print("TDHF excitations (eV):", np.round(w_tdhf * 27.2114, 2))
for frac in (0.0, 0.3, 0.6, 0.9, 0.99):
    w = frac * w_tdhf[0]
    print(f"   omega = {w * 27.2114:5.2f} eV: alpha(omega) = {alpha_w(w):9.3f}")
S = (alpha_w(0.01) / alpha_w(0.0) - 1) / 0.01 ** 2
print(f"Cauchy coefficient: alpha(omega) ~ alpha(0) (1 + {S:.2f} omega^2)")

for shift in (0.0, 1.0):
    hm = qt.sto3g_molecule([[shift, 0, 0], [1.4632 + shift, 0, 0]], [2, 1])
    rr = qt.rhf(hm["S"], hm["H"], hm["eri"], 2)
    mu_x = -np.sum(rr["P"] * hm["dip"][0]) + 2 * shift + 1 * (1.4632 + shift)
    print(f"HeH+ (He at x = {shift}): E = {rr['E_el'] + hm['Enuc']:.6f} Ha, mu_x = {mu_x:.4f} a.u.")
```

**Finite fields.** Adding $Fx$ to the one-electron Hamiltonian and re-solving RHF at $\pm10^{-3}$ a.u. gives the static polarisability from the second difference. For full CI, the orbitals are re-optimised in the field before the FCI (the result does not depend on the orbitals, since FCI is invariant to them).

**CPHF and uncoupled.** CPHF reproduces the finite-field RHF value (18.57 a.u.) to all printed digits, confirming the analytic response. The uncoupled estimate (17.19 a.u.) differs by 8 %: the screening terms, small here because the minimal basis gives only four orbital pairs, matter much more in real basis sets. Full CI gives 14.67 a.u., about 20 % lower: correlation reduces the polarisability of this chain because HF overweights the ionic (charge-transfer) configurations, which are the ones that respond most strongly to the field; correlation suppresses them, as in the H₂ dissociation problem of Module 26.

**Dispersion.** The lowest TDHF excitation is the only bright one along the chain axis that matters; as $\omega$ approaches it, $\alpha(\omega)$ grows and diverges like $1/(\omega_1^2 - \omega^2)$. At low frequency it follows the Cauchy form with a positive coefficient, the origin of normal dispersion of the refractive index.

**Ion dipole.** HeH⁺ at the Szabo–Ostlund geometry has an RHF energy of $-2.86066$ Ha (the textbook value). Its dipole changes by exactly $+1$ a.u. when the origin moves by 1 bohr, as it must for a net charge of $+1$: for ions only origin-referenced dipoles are meaningful.
:::

## The research frontier

- **Accurate response properties at scale**: linear-response coupled cluster and its local variants for polarisabilities, optical rotation and NMR of large molecules; benchmark sets for magnetic properties.
- **Polarisability-based dispersion**: many-body dispersion (MBD) and machine-learned polarisabilities for molecular crystals, surfaces and molecule–metal interfaces in junctions.
- **Relativistic magnetic properties**: four-component and X2C NMR shieldings and EPR parameters for heavy-element compounds and spin qubits (Module 47).
- **Response in strong fields**: real-time methods for nonlinear optics, high-harmonic generation and attosecond spectroscopy of molecules (Module 25).

**Read next.** Helgaker, Coriani, Jørgensen, Kristensen, Olsen and Ruud, "Recent advances in wave function-based methods of molecular-property calculations", *Chem. Rev.* 112, 543 (2012). Norman, Ruud and Saue, *Principles and Practices of Molecular Properties* (Wiley, 2018). Kaupp, Bühl and Malkin (eds.), *Calculation of NMR and EPR Parameters* (Wiley-VCH, 2004).
