---
title: "Exchange-Correlation Functionals and DFT+U"
part: Part III · Density Functional Theory
focus: ★★★ Core
time: 8 h
summary: Choosing and understanding the approximation at the heart of DFT. Jacob's ladder; the local density approximation and its spin generalisation; gradient corrections, the reduced gradient and PBE; meta-GGAs such as SCAN; hybrid and range-separated hybrid functionals; dispersion corrections; DFT+U for localised d and f electrons and the meaning of U; the self-interaction and delocalisation errors and how they misplace levels in transport calculations; and a practical guide to functionals for transport. Project - functionals on the hydrogen atom: exchange and correlation energies of LDA and PBE on the exact density, the self-interaction error, and a radial Kohn–Sham calculation.
---

Kohn–Sham DFT is exact except for one term, $E_{xc}[n]$, which must be approximated. Hundreds of functionals exist. They are not equally good, and for transport they fail in characteristic ways that directly change computed conductances. This module explains the main families, what they get right and wrong, and how to choose among them.

## 18.1 Jacob's ladder

Perdew's metaphor orders functionals by the ingredients they use, each rung adding information and (ideally) accuracy:

| Rung | Ingredients | Examples |
|---|---|---|
| 1. LDA | $n(\mathbf r)$ | PW92, PZ81 |
| 2. GGA | $n$, $\nabla n$ | PBE, PBEsol, BLYP |
| 3. meta-GGA | $n$, $\nabla n$, $\tau = \frac12\sum|\nabla\phi_i|^2$ | SCAN, r²SCAN, TPSS |
| 4. hybrid | + exact (Fock) exchange | PBE0, B3LYP, HSE06 |
| 5. double hybrid / RPA | + unoccupied orbitals | B2PLYP, RPA@PBE |

Higher rungs cost more: hybrids require non-local exchange (10–100 times the cost of a GGA in plane waves), RPA requires response functions.

## 18.2 The local density approximation

Treat each point as a piece of homogeneous electron gas with the local density:

$$E_{xc}^{LDA}[n] = \int n(\mathbf r)\,\epsilon_{xc}^{HEG}\big(n(\mathbf r)\big)\,d\mathbf r,\qquad \epsilon_x^{HEG}(n) = -\frac34\Big(\frac3\pi\Big)^{1/3}n^{1/3},$$

with the correlation part from the QMC electron gas (Module 16). For spin-polarised systems (LSDA), exchange obeys the exact **spin-scaling relation** $E_x[n_\uparrow, n_\downarrow] = \frac12E_x[2n_\uparrow] + \frac12E_x[2n_\downarrow]$, and correlation is interpolated between the unpolarised and fully polarised gas.

LDA is exact for the uniform gas and surprisingly good for solids: lattice constants within 1–2 % (too small), bulk moduli within 10 %, phonons within a few per cent. It overbinds molecules (atomisation energies too large by about 1 eV per bond) and underestimates gaps. Its success comes from satisfying exact constraints on the exchange-correlation hole (Module 17), not from the density being slowly varying.

## 18.3 Generalised gradient approximations

GGAs write the exchange energy with an **enhancement factor** depending on the reduced density gradient:

$$E_x^{GGA}[n] = \int n\,\epsilon_x^{HEG}(n)\,F_x(s)\,d\mathbf r,\qquad s = \frac{|\nabla n|}{2k_Fn},\quad k_F = (3\pi^2n)^{1/3}.$$

For **PBE** (Perdew, Burke and Ernzerhof, 1996), $F_x(s) = 1 + \kappa - \kappa/(1 + \mu s^2/\kappa)$ with $\kappa = 0.804$ (set by the Lieb–Oxford bound) and $\mu = 0.2195$, and the correlation part is built to satisfy other exact constraints. PBE fixes most of LDA's overbinding of molecules and is the default for solids and interfaces; PBEsol restores the gradient expansion for slowly varying densities, improving lattice constants. Meta-GGAs (SCAN, r²SCAN) use the kinetic energy density to distinguish single-orbital regions (covalent bonds, $\tau = \tau_W$) from metallic ones, satisfying all 17 known constraints that a semilocal functional can, and improve energetics and polymorph ordering.

:::widget enhancement
:::

:::quiz single
Why does the PBE enhancement factor saturate at $F_x\to1 + \kappa = 1.804$ for large $s$?
- [ ] To reproduce the uniform electron gas
- [x] To satisfy the Lieb–Oxford bound on the exchange-correlation energy
- [ ] Because the density gradient is bounded
- [ ] It does not saturate; it grows as $s^2$
> The Lieb–Oxford bound $E_{xc}\ge-1.679\int n^{4/3}$ limits how negative the local exchange energy density can become; PBE enforces it with the saturating form. The $s^2$ coefficient $\mu$ is chosen to cancel the gradient correction to correlation, so PBE reduces to LDA for linear response of the uniform gas.
:::

## 18.4 Hybrid functionals and range separation

Mixing a fraction of exact (Hartree–Fock) exchange removes part of the self-interaction error:

$$E_{xc}^{PBE0} = \frac14E_x^{HF} + \frac34E_x^{PBE} + E_c^{PBE}.$$

**Range-separated** hybrids split the Coulomb interaction into short- and long-range parts with $\mathrm{erf}(\omega r)/r$:

- **HSE06** uses exact exchange only at short range ($\omega = 0.11$ bohr⁻¹), which makes it affordable and well behaved in metals and gives band gaps of semiconductors within about 10 % (Si 1.17 eV, GaAs 1.4 eV, ZnO 2.5 eV versus 3.4).
- **Long-range corrected** hybrids (ωB97X, CAM-B3LYP, LC-ωPBE) use full exact exchange at long range, restoring the $-1/r$ tail and giving good HOMO energies and charge-transfer excitations for molecules. Tuning $\omega$ per molecule so that $\varepsilon_{HOMO} = -I$ ("optimal tuning", Kronik and co-workers) yields fundamental gaps close to experiment.

The fraction of exact exchange is related to dielectric screening: in a material with dielectric constant $\epsilon_\infty$, the screened exchange that gives correct gaps has a fraction $\approx1/\epsilon_\infty$ ("dielectric-dependent hybrids").

## 18.5 Dispersion

Van der Waals (London) attraction between non-overlapping densities comes from correlated charge fluctuations, $E\sim-C_6/R^6$. Semilocal functionals cannot describe it: their energy depends only on the local density. Practical fixes add pairwise corrections ($-\sum_{AB}f_{damp}(R_{AB})C_6^{AB}/R_{AB}^6$, Grimme's D3/D4, Tkatchenko–Scheffler and its many-body MBD extension) or non-local correlation functionals (vdW-DF, rVV10). They are essential for molecules on surfaces, layered materials and van der Waals heterostructures, where they determine adsorption heights and interlayer spacings that in turn set tunnelling distances and conductances.

## 18.6 DFT+U

For localised $d$ and $f$ shells (transition-metal oxides, rare earths), semilocal functionals spread the electrons over too many orbitals and favour fractional occupations, because of self-interaction. **DFT+U** adds a Hubbard-like correction on a set of localised orbitals with occupation matrix $n^\sigma_{mm'}$. In the simplified rotationally invariant form (Dudarev et al., 1998),

$$E_{DFT+U} = E_{DFT} + \frac{U_{\text{eff}}}{2}\sum_\sigma\mathrm{Tr}\big[n^\sigma(1 - n^\sigma)\big],\qquad V^\sigma_{mm'} = U_{\text{eff}}\Big(\frac12\delta_{mm'} - n^\sigma_{mm'}\Big),$$

with $U_{\text{eff}} = U - J$. The correction vanishes for integer occupations (0 or 1) and penalises fractional ones: occupied orbitals are pushed down by $U/2$, empty ones up by $U/2$, opening gaps of order $U$ in Mott insulators such as NiO and MnO. $U$ can be computed from linear response (Cococcioni and de Gironcoli, 2005) or from constrained RPA (Module 23). DFT+U is a static mean-field treatment of the Hubbard interaction; DFT+DMFT (Module 32) adds its dynamics.

:::exercise The Dudarev DFT+U correction
Write `dftu_energy(occ, U)` returning $\frac U2\sum_\sigma\mathrm{Tr}[n^\sigma(1 - n^\sigma)]$ for a list of occupation matrices (one per spin), and `dftu_potential(occ, U)` returning the list of potential matrices $U(\frac12 - n^\sigma)$. Then write `gap_from_U(U)` returning the splitting between an occupied orbital ($n = 1$) and an empty one ($n = 0$) produced by the potential.

```python starter
import numpy as np

def dftu_energy(occ, U):
    return 0.0

def dftu_potential(occ, U):
    return [np.zeros_like(n) for n in occ]

def gap_from_U(U):
    return 0.0
```

```python solution
import numpy as np

def dftu_energy(occ, U):
    return float(0.5 * U * sum(np.trace(n @ (np.eye(len(n)) - n)) for n in occ))

def dftu_potential(occ, U):
    return [U * (0.5 * np.eye(len(n)) - n) for n in occ]

def gap_from_U(U):
    v_occ = U * (0.5 - 1.0)
    v_emp = U * (0.5 - 0.0)
    return v_emp - v_occ
```

```python tests
import numpy as np
integer = [np.diag([1, 1, 0, 0, 0.0]), np.diag([1, 0, 0, 0, 0.0])]
check_close(dftu_energy(integer, 5.0), 0.0, "integer occupations: no penalty")
half = [np.eye(5) * 0.5, np.eye(5) * 0.5]
check_close(dftu_energy(half, 4.0), 0.5 * 4.0 * 2 * 5 * 0.25, "fractional occupations are penalised")
V = dftu_potential(integer, 6.0)[0]
check_close(np.diag(V), [-3, -3, 3, 3, 3], "occupied orbitals shift down by U/2, empty ones up by U/2")
check_close(gap_from_U(6.0), 6.0, "the gap opened between occupied and empty orbitals is U")
```

**Line by line.** $\mathrm{Tr}[n(1 - n)]$ is zero when every eigenvalue of $n$ is 0 or 1 and positive otherwise, maximal for half occupation. The potential is the derivative of the energy with respect to $n$: $\frac{\partial}{\partial n}\frac U2(n - n^2) = U(\frac12 - n)$. An occupied orbital is lowered by $U/2$ and an empty one raised by $U/2$, separating them by $U$: the static Mott–Hubbard gap. The same potential acts on the transport levels of a molecule containing a transition-metal ion, which is why DFT+U can change computed conductances qualitatively.
:::

## 18.7 Self-interaction, delocalisation and transport

For a one-electron system the exact functional must give $E_H + E_{xc} = 0$. Semilocal functionals violate this (**self-interaction error**, SIE), which has three faces:

- **Too shallow occupied levels**: the HOMO of a molecule is several eV above $-I$ (Module 17).
- **Delocalisation error**: the energy $E(N)$ is convex between integers instead of piecewise linear, favouring fractional charges spread over many atoms: charge-transfer complexes, stretched radicals and polarons come out too delocalised (Mori-Sánchez, Cohen and Yang, 2008).
- **Missing derivative discontinuity**: gaps too small.

For transport, the consequence is that molecular levels sit too close to the electrode Fermi level, so DFT+NEGF overestimates the conductance of off-resonant molecular junctions, often by one to three orders of magnitude, and predicts wrong trends with chemistry and length. Remedies: DFT+Σ scissor corrections, self-interaction corrections, optimally tuned hybrids, or GW (Module 23). For metallic leads and good conductors (atomic gold chains, graphene, metallic interfaces), PBE is usually adequate.

:::quiz multi
Which choices are reasonable for a DFT+NEGF study of a benzene-dithiol molecule between gold electrodes?
- [x] PBE for the geometry, with dispersion corrections for the molecule–surface distance
- [x] A DFT+Σ correction of the HOMO and LUMO using the gas-phase IP and EA and image-charge renormalisation
- [ ] Plain LDA levels without correction, because the transmission at $E_F$ is insensitive to level positions
- [x] A test of how the conductance changes with the position of the HOMO
> Geometry is well described by GGA plus dispersion. The off-resonant conductance depends exponentially on how far the HOMO lies from $E_F$, so level corrections (DFT+Σ, Module 23) change it by an order of magnitude; reporting the sensitivity is good practice.
:::

## Challenge questions

1. **Spin scaling.** Prove that for exchange, $E_x[n_\uparrow, n_\downarrow] = \frac12(E_x[2n_\uparrow] + E_x[2n_\downarrow])$, and derive the fully polarised LDA exchange energy density $\epsilon_x^{pol}(n) = 2^{1/3}\epsilon_x^{unpol}(n)$.

:::answer Answer
Exchange acts only between same-spin electrons, so $E_x[n_\uparrow, n_\downarrow] = E_x^\uparrow[n_\uparrow] + E_x^\downarrow[n_\downarrow]$, each depending on one spin density. For an unpolarised system $n_\uparrow = n_\downarrow = n/2$, so $E_x[n] = 2E_x^\uparrow[n/2]$, i.e. $E_x^\uparrow[m] = \frac12E_x[2m]$. For full polarisation, $E_x = \frac12E_x^{unpol}[2n] = \frac12\int2n\,\epsilon_x(2n) = \int n\,\epsilon_x(2n)$, and since $\epsilon_x\propto n^{1/3}$, $\epsilon_x(2n) = 2^{1/3}\epsilon_x(n)$.
:::

2. **Piecewise linearity.** Sketch $E(N)$ between $N_0 - 1$ and $N_0 + 1$ for the exact functional, for a semilocal functional and for Hartree–Fock. Which errors appear as curvature?

:::answer Answer
The exact $E(N)$ is a series of straight lines with kinks at integers; the slopes are $-I$ and $-A$, and the kink is the fundamental gap. Semilocal functionals give convex curves (too low at fractional $N$): delocalisation error, too-shallow HOMOs and too-small gaps. Hartree–Fock gives concave curves (too high at fractional $N$): localisation error and too-large gaps. Hybrids interpolate, and optimally tuned range-separated hybrids are built to make $E(N)$ nearly linear.
:::

3. **Why does LDA give good lattice constants for metals but bad gaps for semiconductors?** Explain in one paragraph.

:::answer Answer
Lattice constants depend on the total energy, an integral of the exchange-correlation hole, which LDA describes reasonably because the hole's sum rule and system-averaged shape are right. Gaps depend on the derivative discontinuity and on the asymptotic potential, properties of $\delta E_{xc}/\delta n$ that LDA gets qualitatively wrong (it has no discontinuity and an exponentially decaying potential). Energies are variational and forgiving; potentials and eigenvalues are not.
:::

## Plan your project: functionals on the hydrogen atom

The hydrogen atom is the purest test of self-interaction: one electron, no correlation, exact exchange energy $-E_H = -\frac{5}{16}$ Ha, exact total energy $-\frac12$ Ha. You will evaluate LDA and PBE exchange and LSDA correlation on the exact density, and then solve the radial Kohn–Sham equation self-consistently with LSDA exchange to see how self-interaction distorts the orbital energy.

**What to build.**

1. A radial grid, the exact density $n = e^{-2r}/\pi$, and the spin-scaling rule for a fully polarised one-electron system.
2. $E_x^{LDA}$, $E_x^{PBE}$ and $E_c^{LSDA}$ (Perdew–Zunger polarised) on the exact density; the self-interaction error $E_H + E_{xc}$.
3. A radial Kohn–Sham solver for $u(r) = rR(r)$ with $v_s = -1/r + v_H + v_x^{LSDA}$, the Hartree potential from the radial Poisson equation, self-consistent.
4. The self-consistent total energy and the eigenvalue $\varepsilon_{1s}$, compared with $-\frac12$ Ha.

**Plan before you code.** Why does LSDA give a non-zero correlation energy for one electron? How does the eigenvalue relate to the ionisation energy here? What boundary conditions does $u(r)$ need?

**Milestones.** (1) Exact-density energies. (2) Radial Hartree potential. (3) Self-consistent LSDA-exchange atom. (4) Interpretation.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

r = np.linspace(1e-5, 30, 30001)
dr = r[1] - r[0]
w = 4 * np.pi * r ** 2

def ex_unpolarised(n, grad):
    """LDA and PBE exchange energy densities (per volume) of an unpolarised density."""
    kF = (3 * np.pi ** 2 * n) ** (1 / 3)
    e_lda = -3 / (4 * np.pi) * kF * n
    s = grad / (2 * kF * n)
    Fx = 1 + 0.804 - 0.804 / (1 + 0.21951 * s ** 2 / 0.804)
    return e_lda, e_lda * Fx

def ec_pz_polarised(n):
    rs = (3 / (4 * np.pi * n)) ** (1 / 3)
    big = -0.0843 / (1 + 1.3981 * np.sqrt(rs) + 0.2611 * rs)
    small = 0.01555 * np.log(rs) - 0.0269 + 0.0007 * rs * np.log(rs) - 0.0048 * rs
    return n * np.where(rs >= 1, big, small)

n = np.exp(-2 * r) / np.pi
grad = 2 * n
lda2, pbe2 = ex_unpolarised(2 * n, 2 * grad)           # spin scaling: E_x[n, 0] = E_x[2n] / 2
Ex_lda, Ex_pbe = 0.5 * np.trapezoid(lda2 * w, r), 0.5 * np.trapezoid(pbe2 * w, r)
Ec = np.trapezoid(ec_pz_polarised(n) * w, r)
EH = 5 / 16
print(f"exact density: E_x LDA {Ex_lda:.4f}  PBE {Ex_pbe:.4f}  exact {-EH:.4f}   E_c LSDA {Ec:.4f} (exact 0)")
print(f"self-interaction error E_H + E_xc: LSDA {EH + Ex_lda + Ec:.4f}  PBE-x only {EH + Ex_pbe:.4f} Ha")

def hartree_radial(n):
    """v_H(r) = (1/r) int_0^r n 4 pi r'^2 dr' + int_r^inf n 4 pi r' dr'."""
    q = np.cumsum(n * w) * dr
    outer = np.cumsum((n * 4 * np.pi * r)[::-1])[::-1] * dr
    return q / r + outer

def solve_radial(v):
    """Lowest s state of -1/2 u'' + v u = e u with u(0) = u(R) = 0 (finite differences)."""
    M = len(r)
    main = 1 / dr ** 2 + v
    off = -0.5 / dr ** 2 * np.ones(M - 1)
    from scipy.linalg import eigh_tridiagonal
    e, U = eigh_tridiagonal(main, off, select="i", select_range=(0, 0))
    u = U[:, 0] / np.sqrt(np.sum(U[:, 0] ** 2) * dr)
    return e[0], u

dens = np.exp(-2 * r) / np.pi
for it in range(100):
    vH = hartree_radial(dens)
    vx = -(6 * dens / np.pi) ** (1 / 3)                    # fully polarised LDA exchange potential: d(n eps_x(2n))/dn
    e, u = solve_radial(-1 / r + vH + vx)
    new = u ** 2 / (4 * np.pi * r ** 2)
    if np.max(np.abs(new - dens) * w) < 1e-9:
        break
    dens = 0.5 * dens + 0.5 * new
vH = hartree_radial(dens)
EH_sc = 0.5 * np.trapezoid(vH * dens * w, r)
ex_pol = -0.75 * (6 * dens / np.pi) ** (1 / 3) * dens
Exc_sc = np.trapezoid(ex_pol * w, r)
T = e - np.trapezoid((-1 / r + vH - (6 * dens / np.pi) ** (1 / 3)) * dens * w, r)
E_tot = T + np.trapezoid(-1 / r * dens * w, r) + EH_sc + Exc_sc
print(f"self-consistent LSDA-exchange H atom: E = {E_tot:.4f} Ha (exact -0.5), eps_1s = {e:.4f} Ha (exact -0.5)")
```

**Exact-density energies.** The density of the hydrogen ground state is $e^{-2r}/\pi$ with $|\nabla n| = 2n$. For one electron all density is spin up, and spin scaling gives $E_x[n, 0] = \frac12E_x^{unpol}[2n]$. LDA recovers 86 % of the exact exchange ($-0.268$ versus $-0.3125$ Ha), PBE 98 % ($-0.306$). LSDA correlation gives $-0.022$ Ha for a one-electron system, which has no correlation at all: a pure self-correlation error. The sum $E_H + E_{xc}$ should vanish; in LSDA it is $+0.022$ Ha, in PBE exchange alone $+0.007$ Ha.

**Radial Kohn–Sham.** With $u = rR$, the radial equation for an $s$ state is $-\frac12u'' + v_su = \varepsilon u$ with $u(0) = 0$. The Hartree potential of a spherical density follows from Gauss's law: charge inside $r$ acts as a point charge, charge outside contributes a constant. The fully polarised LDA exchange potential is $\frac{d}{dn}[n\epsilon_x(2n)] = -(6n/\pi)^{1/3}$. Simple 50 % mixing converges in a few dozen iterations; `eigh_tridiagonal` finds only the lowest eigenpair of the 30 000-point tridiagonal matrix.

**Results.** The self-consistent LSDA-exchange-only energy is $-0.459$ Ha, 41 mHa above the exact $-0.5$ Ha, while the eigenvalue is only $-0.248$ Ha, half of $-I = -0.5$ Ha. The total energy benefits from error cancellation inside the exchange-correlation hole; the eigenvalue suffers the full self-interaction, because the potential $v_H + v_x$ does not cancel for one electron and decays exponentially instead of as $-1/r$. This is the textbook illustration of why DFT total energies are often useful while DFT orbital energies, the inputs to transport calculations, must be corrected.
:::

## The research frontier

- **Machine-learned and physics-informed functionals**: DM21 (fractional charge and spin constraints), Skala and other deep functionals trained on large high-accuracy datasets, with the open question of transferability to solids and interfaces.
- **Koopmans-compliant functionals**: enforcing piecewise linearity orbital by orbital gives band gaps and molecular levels close to GW at DFT cost (Linscott et al., *JCTC* 2023), promising for transport level alignment.
- **Strong correlation in DFT**: DFT+U+V, DFT+DMFT and multiconfigurational pair-density functional theory aim to treat localised electrons without the static mean-field limitation.

**Read next.** Perdew, Burke and Ernzerhof, *PRL* 77, 3865 (1996). Sun, Ruzsinszky and Perdew, "Strongly constrained and appropriately normed semilocal density functional", *PRL* 115, 036402 (2015). Cohen, Mori-Sánchez and Yang, "Challenges for density functional theory", *Chem. Rev.* 112, 289 (2012). Himmetoglu et al., "Hubbard-corrected DFT energy functionals: the LDA+U description of correlated systems", *Int. J. Quantum Chem.* 114, 14 (2014).
