---
title: "Potential Energy Surfaces: Gradients, Geometry Optimisation, Frequencies, Transition States and Thermochemistry"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★★ Essential
time: 8 h
summary: From single-point energies to structures, spectra and reaction rates. The Born–Oppenheimer surface; analytic gradients, the Hellmann–Feynman theorem, Pulay forces and the Lagrangian technique for non-variational methods; geometry optimisation with quasi-Newton (BFGS) methods, line searches and internal coordinates; the Hessian, normal modes, harmonic frequencies, and projection of translations and rotations; anharmonicity; transition states, saddle-point searches (eigenvector following, nudged elastic band), intrinsic reaction coordinates; statistical thermodynamics (zero-point energy, enthalpy, entropy, free energy) and transition-state theory with tunnelling corrections; composite thermochemistry. Project - optimising H3+, computing its vibrational frequencies and zero-point energy, and locating the H + H2 exchange transition state with its imaginary frequency, barrier and rate.
---

Every number so far in Part IV was computed at a fixed geometry. Chemistry and junction physics need more: the equilibrium structure of a molecule bonded to electrodes (Module 29 showed that conductance depends sensitively on it), vibrational frequencies for IETS (Module 24) and spectroscopy, barriers for reactions and switching, and free energies at finite temperature. All of these come from the **potential energy surface** (PES), $E(\mathbf R)$, and its derivatives.

## 45.1 The Born–Oppenheimer surface and its gradient

In the Born–Oppenheimer approximation the electronic energy $E(\mathbf R)$ for fixed nuclear positions acts as a potential for the nuclei. Its gradient is the force. For an exact eigenstate, or any variational wavefunction that is stationary with respect to all its parameters in a basis independent of $\mathbf R$, the **Hellmann–Feynman theorem** gives

$$\frac{\partial E}{\partial R_A} = \Big\langle\Psi\Big|\frac{\partial\hat H}{\partial R_A}\Big|\Psi\Big\rangle.$$

Atom-centred basis functions move with the nuclei, adding **Pulay forces** (Pulay 1969) involving derivative integrals and the energy-weighted density matrix $W$: for HF, $\partial E/\partial R = \sum P\,\partial h + \frac12\sum PP\,\partial(\mu\nu|\lambda\sigma) - \sum W\,\partial S + \partial E_{nuc}$. Non-variational methods (MP2, CC, CIS, TDDFT) need the response of the orbitals or amplitudes; the **Lagrangian (Z-vector) technique** (Handy and Schaefer 1984) avoids solving a response equation per coordinate, so analytic gradients cost a small multiple of the energy. In this module gradients are taken by finite differences, which is simple and exact enough for small molecules.

## 45.2 Geometry optimisation

Minimise $E(\mathbf R)$ with gradients. Newton's method steps $\Delta\mathbf R = -\mathbf H^{-1}\mathbf g$ with the Hessian $\mathbf H$; **quasi-Newton** methods build an approximate inverse Hessian from gradient differences. BFGS updates

$$\mathbf B_{k+1} = (1 - \rho\mathbf s\mathbf y^T)\mathbf B_k(1 - \rho\mathbf y\mathbf s^T) + \rho\mathbf s\mathbf s^T,\qquad\mathbf s = \Delta\mathbf R,\ \mathbf y = \Delta\mathbf g,\ \rho = 1/\mathbf y^T\mathbf s,$$

with a line search or trust radius. Practical optimisers work in **internal coordinates** (bonds, angles, dihedrals; redundant or delocalised), where the Hessian is nearly diagonal and good initial guesses exist (Schlegel, Lindh models). Convergence criteria: maximum force below about $10^{-4}$–$10^{-5}$ Ha/bohr and small steps. For periodic systems the stress tensor is optimised too (Module 20).

## 45.3 Vibrations: the Hessian and normal modes

At a minimum, the **mass-weighted Hessian** $\tilde H_{ij} = H_{ij}/\sqrt{m_im_j}$ has eigenvalues $\omega_k^2$ and eigenvectors (normal modes). Six eigenvalues (five for linear molecules) correspond to translations and rotations and should vanish; numerical noise leaves small residues, so they are projected out (Eckart conditions). Harmonic frequencies in wavenumbers follow from $\tilde\nu = \omega/(2\pi c)$; in atomic units with masses in electron masses, $\tilde\nu[\mathrm{cm^{-1}}] = 219474.6\,\omega$. Computed harmonic frequencies exceed observed fundamentals because of **anharmonicity** (and method errors): empirical scaling factors (0.89 for HF/6-31G\*, 0.96–0.99 for good DFT) or vibrational perturbation theory (VPT2) and vibrational SCF/CI correct this. Infrared intensities need the dipole derivatives $\partial\boldsymbol\mu/\partial Q_k$, Raman activities the polarisability derivatives (Module 46).

:::exercise Harmonic frequencies from a Hessian
Write `frequencies(H, masses)` returning harmonic frequencies in cm⁻¹ from a Cartesian Hessian `H` (atomic units, shape $3N\times3N$) and atomic masses in electron masses, sorted, with imaginary frequencies returned as negative numbers. Test it on a diatomic with a harmonic bond, $E = \frac12k(|\mathbf r_1 - \mathbf r_2| - r_0)^2$, whose Hessian you build analytically; the stretching frequency must be $\omega = \sqrt{k/\mu}$.

```python starter
import numpy as np

def frequencies(H, masses):
    return np.zeros(len(H))
```

```python solution
import numpy as np

def frequencies(H, masses):
    m = np.repeat(np.asarray(masses, dtype=float), 3)
    w2 = np.linalg.eigvalsh(H / np.sqrt(np.outer(m, m)))
    return np.sign(w2) * np.sqrt(np.abs(w2)) * 219474.63
```

```python tests
import numpy as np
k, mH = 0.37, 1837.15
u = np.array([1.0, 0, 0])                                # bond along x
H = np.zeros((6, 6))
blk = k * np.outer(u, u)                                 # only the stretch has curvature at r = r0
H[:3, :3] = blk; H[3:, 3:] = blk; H[:3, 3:] = -blk; H[3:, :3] = -blk
f = frequencies(H, [mH, mH])
check(abs(f[-1] - np.sqrt(k / (mH / 2)) * 219474.63) < 1e-6, f"stretch at {f[-1]:.1f} cm^-1 = sqrt(k / mu)")
check(np.allclose(f[:-1], 0, atol=1e-6), "translations and rotations have zero frequency")
check(frequencies(-H, [mH, mH])[0] < 0, "a negative curvature (saddle point) gives an imaginary frequency, returned as negative")
```

**Line by line.** Dividing by $\sqrt{m_im_j}$ turns $M\ddot{\mathbf x} = -H\mathbf x$ into a symmetric eigenproblem, $\ddot{\mathbf q} = -\tilde H\mathbf q$ with $\mathbf q = M^{1/2}\mathbf x$. For a harmonic bond the only non-zero eigenvalue is $k(1/m_1 + 1/m_2) = k/\mu$; the other five eigenvalues are the three translations and two rotations of the linear molecule. With $k = 0.37$ Ha/bohr² (close to H₂) the result is about 4400 cm⁻¹.
:::

## 45.4 Transition states and reaction paths

A **transition state** (TS) is a first-order saddle point: zero gradient and exactly one negative Hessian eigenvalue, whose eigenvector is the reaction coordinate (an imaginary frequency). Search methods: **eigenvector following** / partitioned rational-function optimisation (Cerjan–Miller, Baker), which maximises along one mode and minimises along the others; **synchronous transit** (QST2/QST3); **nudged elastic band** (NEB, Jónsson; climbing-image NEB) and string methods for paths between known minima, standard in surface science and solids; dimer methods when the Hessian is expensive. The **intrinsic reaction coordinate** (IRC; Fukui) follows the steepest descent path in mass-weighted coordinates from the TS to the minima, confirming which minima it connects.

## 45.5 Thermochemistry and rates

Statistical mechanics turns the stationary points into thermodynamics. In the ideal-gas, rigid-rotor, harmonic-oscillator approximation, each vibration contributes the **zero-point energy** $\frac12\hbar\omega$, a thermal energy $\hbar\omega/(e^{\hbar\omega/k_BT} - 1)$, and an entropy $S_{vib} = k_B\big[\frac{x}{e^x - 1} - \ln(1 - e^{-x})\big]$, $x = \hbar\omega/k_BT$; translations and rotations add $\frac32k_BT$ and $k_BT$ (or $\frac32k_BT$) plus their entropies. Low-frequency modes are poorly described as harmonic and are treated as hindered rotors or with quasi-harmonic corrections. **Transition-state theory** (Eyring) gives the rate

$$k(T) = \kappa\frac{k_BT}{h}e^{-\Delta G^\ddagger/k_BT},$$

with a tunnelling correction $\kappa$ (Wigner: $\kappa\approx1 + \frac{1}{24}(\hbar|\omega^\ddagger|/k_BT)^2$; Eckart or small-curvature tunnelling for larger effects). Errors in barriers are amplified exponentially: 1 kcal/mol is a factor of 5 in the rate at room temperature. Hence **composite methods** (G4, CBS-QB3, W1–W4, HEAT) that extrapolate CCSD(T) to the basis-set limit and add core, relativistic and anharmonic corrections reach about 1 kcal/mol or better.

:::exercise Vibrational thermochemistry
Write `vib_thermo(freqs_cm, T)` returning `(zpe, Evib, Svib)` in Hartree (and Hartree/K for the entropy) for harmonic frequencies in cm⁻¹ at temperature `T` (kelvin): ZPE $= \sum\frac12\hbar\omega$, $E_{vib} = \sum\big[\frac12\hbar\omega + \frac{\hbar\omega}{e^{x} - 1}\big]$, $S_{vib} = k_B\sum\big[\frac{x}{e^x - 1} - \ln(1 - e^{-x})\big]$ with $x = \hbar\omega/k_BT$. Use $1\ \mathrm{cm^{-1}} = 4.556335\times10^{-6}$ Ha and $k_B = 3.166812\times10^{-6}$ Ha/K.

```python starter
import numpy as np

def vib_thermo(freqs_cm, T):
    return 0.0, 0.0, 0.0
```

```python solution
import numpy as np

def vib_thermo(freqs_cm, T):
    e = np.asarray(freqs_cm, dtype=float) * 4.556335e-6      # hbar*omega in Hartree
    kB = 3.166812e-6
    x = e / (kB * T)
    zpe = 0.5 * e.sum()
    Evib = zpe + np.sum(e / np.expm1(x))
    Svib = kB * np.sum(x / np.expm1(x) - np.log(-np.expm1(-x)))
    return zpe, Evib, Svib
```

```python tests
import numpy as np
zpe, E, S = vib_thermo([4401.2], 298.15)                       # H2 (experimental harmonic frequency)
check(abs(zpe * 627.509 - 6.29) < 0.01, f"ZPE of H2 = {zpe * 627.509:.2f} kcal/mol")
check(abs(E - zpe) < 1e-9 and S < 1e-10, "a stiff mode is frozen at room temperature: no thermal energy or entropy")
z, E, S = vib_thermo([50.0], 1000.0)
kB = 3.166812e-6
check(abs(E - kB * 1000.0) / (kB * 1000) < 0.01, "a soft mode at high T: total vibrational energy (zero point + thermal) approaches the classical k_B T")
```

**Line by line.** `expm1` keeps $e^x - 1$ accurate for small $x$ (soft modes) and the entropy formula stable. H₂'s 4401 cm⁻¹ mode has $x\approx21$ at room temperature: it contributes only its zero-point energy (6.3 kcal/mol), which nonetheless matters at the kcal/mol level for reaction energies involving hydrogen. A 50 cm⁻¹ mode at 1000 K is classical: thermal energy $k_BT$, plus large entropy, which is why soft modes dominate free-energy corrections and why their anharmonicity matters.
:::

:::quiz multi
Which statements are correct?
- [x] A transition state has exactly one imaginary vibrational frequency
- [x] Atom-centred basis sets give Pulay contributions to the forces
- [ ] Harmonic frequencies from accurate methods are usually lower than measured fundamentals
- [x] An error of 1 kcal/mol in a barrier changes a room-temperature rate by about a factor of five
> Harmonic frequencies exceed fundamentals because real potentials soften (anharmonicity), which is why scaling factors below one are used. $e^{1/0.593}\approx5.4$ at 298 K.
:::

## Challenge questions

1. **Why does BFGS converge faster than steepest descent?** Explain with the condition number of the Hessian.

:::answer Answer
Steepest descent moves along $-\mathbf g$; in a valley whose curvatures differ by a factor $\kappa$ (the condition number of the Hessian, large for molecules with stiff bonds and soft torsions), it zig-zags and needs $O(\kappa)$ iterations. BFGS builds an approximation to $\mathbf H^{-1}$ from successive gradient changes, effectively rescaling the coordinates so all curvatures look similar; near the minimum it converges superlinearly, typically in tens of steps for molecules regardless of $\kappa$. Good internal coordinates and an initial model Hessian make it faster still.
:::

2. **Six zero frequencies.** Why do translations and rotations give exactly zero frequencies only at a stationary point?

:::answer Answer
Translations leave the energy unchanged at any geometry, so their curvature is always zero. Rotations leave the energy unchanged too, but the Cartesian Hessian of a rotated geometry picks up terms proportional to the gradient (the energy is constant on a curved path, not a straight line in Cartesian space). Only when the gradient vanishes do the infinitesimal rotations become exact zero-curvature directions. Frequencies computed away from a stationary point therefore show spurious low frequencies, and must be projected.
:::

3. **Tunnelling for H transfer.** For the H + H₂ reaction with an imaginary frequency of about 1500 cm⁻¹, estimate the Wigner correction at 300 K and say whether it is reliable.

:::answer Answer
$\hbar|\omega|/k_BT = 1500\ \mathrm{cm^{-1}}/208.5\ \mathrm{cm^{-1}}\approx7.2$, so $\kappa\approx1 + 7.2^2/24\approx3.2$. The Wigner correction is the first term of an expansion in $(\hbar\omega/k_BT)^2$ and is only reliable when this is small (below about 1–2); here it signals strong tunnelling that it cannot quantify. Eckart barriers or small-curvature tunnelling give corrections of order 10 or more for H transfer at room temperature, consistent with experiment.
:::

## Plan your project: H₃⁺ and the H + H₂ reaction

You will use full CI in the STO-3G basis (exact in this basis), with finite-difference gradients, to optimise the structure of H₃⁺, compute its harmonic frequencies and zero-point energy, and locate the collinear transition state of H + H₂ → H₂ + H, with its imaginary frequency, barrier height and Eyring rate.

**What to build.**

1. An energy function for any set of H atoms and electron count: integrals from `qt.sto3g_molecule`, Löwdin-orthogonalised basis, `qt.fci` (two electrons for H₃⁺, three for H₃ with $S_z = 1/2$).
2. Central-difference gradients and a BFGS optimiser with a backtracking line search.
3. A Hessian by finite differences of gradients; frequencies (exercise 45.3); zero-point energy.
4. For H₃: the minimum of $E$ along the symmetric collinear stretch $R_1 = R_2$ (a saddle point in the $(R_1, R_2)$ plane), the H₂ equilibrium and the H atom energies, the barrier, the frequencies at the TS and the rate with the Wigner correction.

**Plan before you code.** Why is H₃⁺ equilateral? Why is the symmetric-stretch minimum of linear H₃ a saddle point of the full surface? How many zero and imaginary frequencies should each structure have?

**Milestones.** (1) Optimised H₃⁺. (2) Frequencies and ZPE. (3) The transition state. (4) Barrier and rate.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def energy(x, nup, ndn):
    X = np.asarray(x, dtype=float).reshape(-1, 3)
    m = qt.sto3g_molecule(X, [1] * len(X))
    s, U = np.linalg.eigh(m["S"]); Xo = U @ np.diag(s ** -0.5) @ U.T          # Lowdin orthogonalisation
    return qt.fci(Xo.T @ m["H"] @ Xo, qt.mo_eri(m["eri"], Xo), nup, ndn)[0][0] + m["Enuc"]

def grad(x, nup, ndn, d=1e-4):
    x = np.asarray(x, dtype=float); g = np.zeros_like(x)
    for i in range(x.size):
        e = np.zeros(x.size); e[i] = d
        g[i] = (energy(x + e, nup, ndn) - energy(x - e, nup, ndn)) / (2 * d)
    return g

def bfgs(x, nup, ndn, gtol=1e-5):
    n = x.size; B = np.eye(n); g = grad(x, nup, ndn)
    for it in range(100):
        p = -B @ g; a = 1.0; E0 = energy(x, nup, ndn)
        while energy(x + a * p, nup, ndn) > E0 + 1e-4 * a * (g @ p):   # backtracking line search
            a *= 0.5
        xn = x + a * p; gn = grad(xn, nup, ndn); s, y = xn - x, gn - g
        if s @ y > 1e-12:
            r = 1 / (s @ y); I = np.eye(n)
            B = (I - r * np.outer(s, y)) @ B @ (I - r * np.outer(y, s)) + r * np.outer(s, s)
        x, g = xn, gn
        if np.max(abs(g)) < gtol:
            return x, it
    return x, it

def hessian(x, nup, ndn, d=1e-3):
    n = x.size; H = np.zeros((n, n))
    for i in range(n):
        e = np.zeros(n); e[i] = d
        H[i] = (grad(x + e, nup, ndn) - grad(x - e, nup, ndn)) / (2 * d)
    return 0.5 * (H + H.T)

mH, cm, kcal = 1837.15, 219474.63, 627.509
freqs = lambda H: (lambda w2: np.sign(w2) * np.sqrt(abs(w2)) * cm)(np.linalg.eigvalsh(H / mH))

# --- H3+ ---
x, it = bfgs(np.array([0, 0, 0, 1.9, 0, 0, 0.7, 1.5, 0], dtype=float), 1, 1)
X = x.reshape(3, 3); bonds = [np.linalg.norm(X[i] - X[j]) for i, j in ((0, 1), (1, 2), (0, 2))]
f = freqs(hessian(x, 1, 1)); vib = f[np.abs(f) > 100]
print(f"H3+: {it} BFGS steps, E = {energy(x, 1, 1):.6f} Ha, bonds {np.round(bonds, 4)} bohr")
print(f"     vibrational frequencies {np.round(vib, 0)} cm^-1, ZPE = {0.5 * vib.sum() * 4.556335e-6 * kcal:.2f} kcal/mol")

# --- H + H2 ---
E3 = lambda R: energy(np.array([0, 0, 0, R, 0, 0, 2 * R, 0, 0], dtype=float), 2, 1)
Rs = np.linspace(1.6, 2.0, 21); Es = np.array([E3(R) for R in Rs]); i = int(np.argmin(Es))
c = np.polyfit(Rs[i - 2:i + 3], Es[i - 2:i + 3], 2); Rts = -c[1] / (2 * c[0]); Ets = E3(Rts)
Rh = np.linspace(1.3, 1.5, 21); c2 = np.polyfit(Rh, [energy(np.array([0, 0, 0, R, 0, 0.]), 1, 1) for R in Rh], 2)
R0 = -c2[1] / (2 * c2[0]); EH2 = energy(np.array([0, 0, 0, R0, 0, 0.]), 1, 1); EH = energy(np.zeros(3), 1, 0)
fts = freqs(hessian(np.array([0, 0, 0, Rts, 0, 0, 2 * Rts, 0, 0]), 2, 1))
barrier = Ets - EH2 - EH
print(f"H + H2: TS at R1 = R2 = {Rts:.3f} bohr (H2: {R0:.3f}); barrier {barrier * kcal:.1f} kcal/mol")
print(f"        TS frequencies {np.round(fts[[0, -3, -2, -1]], 0)} cm^-1 (one imaginary, shown negative)")
kB, T = 3.166812e-6, 300.0
x = abs(fts[0]) / cm / (kB * T)
kappa = 1 + x ** 2 / 24
rate = kappa * (kB * T / (2 * np.pi)) * np.exp(-barrier / (kB * T)) * 4.134137e16    # atomic time unit -> s^-1
print(f"        Wigner kappa = {kappa:.1f}; Eyring rate constant k = {rate:.2e} s^-1 (electronic barrier only: no ZPE or entropy)")
```

**Energies.** Löwdin orthogonalisation gives an orthonormal basis in which the full-CI routine works directly; with only one basis function per atom, full CI is cheap and exact within STO-3G, so the surface has no method error beyond the basis.

**Optimisation.** Starting from a distorted triangle, BFGS reaches the equilateral structure (all bonds 1.863 bohr) in about ten steps: the two electrons occupy the totally symmetric three-centre bonding orbital, so the symmetric structure is the minimum (H₃⁺ is the simplest three-centre two-electron bond).

**Frequencies.** Six frequencies are near zero (translations and rotations, with small finite-difference noise); the vibrations are the symmetric breathing mode at about 3450 cm⁻¹ and a degenerate pair at about 2120 cm⁻¹ (experiment: 3178 and 2521 cm⁻¹; the minimal basis overestimates the stiffness of the breathing mode and underestimates the asymmetric pair). The zero-point energy is about 11 kcal/mol.

**Transition state.** Along $R_1 = R_2$ the energy of linear H₃ has a minimum at 1.77 bohr: in the full $(R_1, R_2)$ surface this point is a maximum along the antisymmetric stretch, i.e. a saddle point. Its Hessian has one negative eigenvalue (about 2700i cm⁻¹, the motion of the central atom between the two partners), the symmetric stretch at about 2385 cm⁻¹, and a doubly degenerate bend at about 1280 cm⁻¹; the small residual frequencies of the two rotations are finite-difference noise. The barrier is about 21 kcal/mol, much higher than the exact 9.6 kcal/mol, because the minimal basis cannot describe the stretched bonds of the transition state well. The Wigner correction is large (about 8), a sign that tunnelling dominates this reaction at room temperature and that a better tunnelling model is needed.
:::

## The research frontier

- **Automated reaction discovery**: exploring PESs without guessing products (AFIR, growing string, nanoreactor ab initio MD, graph-based enumeration) combined with ML potentials for catalysis and degradation chemistry.
- **Accurate thermochemistry at scale**: DLPNO-CCSD(T)-based composite methods, anharmonic free energies of soft systems, and conformer sampling for flexible molecules (CREST).
- **Reaction rates beyond TST**: ring-polymer molecular dynamics and instanton theory for tunnelling; variational TST in condensed phases.
- **Structure of molecules at interfaces**: geometry and binding of molecules on metal electrodes and in junctions under bias, including current-induced forces (Module 24).

**Read next.** Schlegel, "Geometry optimization", *WIREs Comput. Mol. Sci.* 1, 790 (2011). Jensen, *Introduction to Computational Chemistry* (Wiley, 3rd ed. 2017), chapters 13–14. Henkelman, Uberuaga and Jónsson, "A climbing image nudged elastic band method", *J. Chem. Phys.* 113, 9901 (2000). Truhlar, Garrett and Klippenstein, "Current status of transition-state theory", *J. Phys. Chem.* 100, 12771 (1996).
