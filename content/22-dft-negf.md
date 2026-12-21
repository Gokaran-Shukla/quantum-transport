---
title: "DFT+NEGF: First-Principles Quantum Transport"
part: Part III · Density Functional Theory
focus: ★★★ Essential
time: 9 h
summary: Combining Kohn–Sham DFT with nonequilibrium Green's functions to compute currents through real atomic-scale devices. The two-probe geometry (electrodes, scattering region, screening buffers); the open-system density matrix; contour integration of the equilibrium part and real-axis integration of the bias window; electrostatics with bias boundary conditions; the self-consistent loop; currents, transmission eigenchannels, spin-polarised and spin–orbit transport; the main codes; and the known failures of DFT for transport (level alignment, missing Coulomb blockade, the derivative discontinuity) with their corrections (DFT+Σ, self-interaction corrections, GW). Project - a self-consistent NEGF junction with charging, which rectifies when its contacts are asymmetric.
---

Module 10 computed currents through model Hamiltonians. DFT+NEGF does the same with a Hamiltonian computed from first principles, self-consistently with the bias: the device's charge and electrostatic potential respond to the current flow. It is the standard method for molecular junctions, magnetic tunnel junctions, 2D-material contacts, atomic wires and nanoscale transistors, implemented in TranSIESTA, SMEAGOL, QuantumATK, NanoDCAL, OpenMX, GPAW and others.

## 22.1 The two-probe geometry

A device calculation divides space into three parts: a **left electrode** and a **right electrode**, each a semi-infinite periodic bulk crystal, and a **scattering region** (the central region) between them. The central region must contain a few layers of each electrode, the **screening buffers**, so that at its boundaries the density and potential are bulk-like. Then the electrodes enter only through their self-energies $\Sigma_{L,R}(E)$ (Module 10), computed once from separate bulk calculations by decimation (Module 08).

Requirements, checked in practice:

- The electrode calculation must use the same basis, functional, pseudopotentials and transverse $\mathbf k$-grid as the device.
- The Hamiltonian must be **short-ranged** in the transport direction (localised basis, LCAO; or Wannier functions, Module 21), so that only $H_{00}$ and $H_{01}$ of the electrode principal layer are needed.
- The buffers must be long enough that the potential at the central-region boundary matches the bulk electrode (Thomas–Fermi screening length: a few Å in metals, much longer in semiconductors, where depletion regions require very long cells).
- Transverse periodicity: the cross-section is periodic, and the transmission is averaged over transverse $\mathbf k_\parallel$: $T(E) = \frac1{N_{k_\parallel}}\sum_{\mathbf k_\parallel}T(E, \mathbf k_\parallel)$. Tunnel junctions (Fe/MgO/Fe) need hundreds or thousands of $\mathbf k_\parallel$ points because the transmission is sharply peaked near special $\mathbf k_\parallel$ (Module 14).

## 22.2 The density matrix of an open system

In a closed system, the density matrix is $\rho = \sum_nf(\varepsilon_n)|\psi_n\rangle\langle\psi_n|$. In an open system the spectrum is continuous and, out of equilibrium, states injected from the left and from the right are filled to different chemical potentials. From the lesser Green's function (Module 09),

$$\rho = \frac{1}{2\pi}\int dE\,\big[G\Gamma_LG^\dagger f_L(E) + G\Gamma_RG^\dagger f_R(E)\big]$$

(plus bound states below the electrode bands, which must be added separately). $G\Gamma_\alpha G^\dagger/2\pi$ is the **spectral function of states injected from lead $\alpha$**, $A_\alpha$, with $A_L + A_R = A = i(G - G^\dagger)$ (divided by $2\pi$).

Integrating this on the real axis is hopeless: $G$ has sharp resonances and bound states. The standard trick (Brandbyge et al., 2002) splits the density matrix as

$$\rho = \underbrace{-\frac1\pi\,\mathrm{Im}\!\int_{-\infty}^{\mu_R}G(E)\,dE}_{\rho_{eq}(\mu_R):\ \text{contour}} + \underbrace{\frac{1}{2\pi}\int_{\mu_R}^{\mu_L}G\Gamma_LG^\dagger\,dE}_{\text{bias window: real axis}}$$

(at zero temperature, for $\mu_L > \mu_R$; with $\rho = \frac{i}{2\pi}\int(G - G^\dagger)dE$ in the general complex case). The first term is an equilibrium integral of an analytic function, so it can be moved to a semicircle in the upper half plane where $G$ is smooth and 30–50 Gauss points suffice. Finite temperature adds Matsubara poles $z_n = \mu + i(2n + 1)\pi k_BT$ enclosed by the contour. Only the window term needs a real-axis grid, and only over the bias window.

:::exercise Equilibrium density matrix by contour integration
For a device Hamiltonian `H` (Hermitian, $N\times N$) and a function `sigma(z)` returning the total self-energy $\Sigma_L(z) + \Sigma_R(z)$ at complex energy $z$, write `rho_contour(H, sigma, mu, Emin, npts=48)` returning the equilibrium density matrix at zero temperature, $\rho = \frac{i}{2\pi}(I - I^\dagger)$ with $I = \int_{E_{min}}^{\mu}G(z)\,dz$ evaluated on the semicircle in the upper half plane from $E_{min}$ to $\mu$ (centre $(\mu + E_{min})/2$), using Gauss–Legendre quadrature in the angle. $G(z) = [z - H - \Sigma(z)]^{-1}$. (The density counts one spin.)

```python starter
import numpy as np

def rho_contour(H, sigma, mu, Emin, npts=48):
    return np.zeros(H.shape, dtype=complex)
```

```python solution
import numpy as np

def rho_contour(H, sigma, mu, Emin, npts=48):
    x, w = np.polynomial.legendre.leggauss(npts)
    c, r = (mu + Emin) / 2, (mu - Emin) / 2
    I = np.zeros(H.shape, dtype=complex)
    for xi, wi in zip(x, w):
        th = np.pi * (xi + 1) / 2                     # angle from 0 (at mu) to pi (at Emin)
        z = c + r * np.exp(1j * th)
        dz = 1j * r * np.exp(1j * th) * np.pi / 2     # dz/dx
        G = np.linalg.inv(z * np.eye(len(H)) - H - sigma(z))
        I -= G * dz * wi                              # minus: we integrate from Emin to mu
    return 1j / (2 * np.pi) * (I - I.conj().T)
```

```python tests
import numpy as np
import qt
H = qt.chain(4, eps=np.array([0.3, -0.2, 0.1, 0.4]), t=0.8)
sig = lambda z: qt.lead_self_energy_1d(z, 4, tc=0.6, side="left") + qt.lead_self_energy_1d(z, 4, tc=0.6, side="right")
R = rho_contour(H, sig, 0.0, -3.5)
Es = np.linspace(-3.5, 0, 40001)
d = np.array([np.diag(np.linalg.inv((e + 2e-4j) * np.eye(4) - H - sig(e + 2e-4j))).imag for e in Es])
ref = -np.trapezoid(d, Es, axis=0) / np.pi
check(np.allclose(np.diag(R).real, ref, atol=2e-3), f"occupations {np.round(np.diag(R).real, 4)} match a fine real-axis integral {np.round(ref, 4)}")
check(np.allclose(R, R.conj().T, atol=1e-12), "the density matrix is Hermitian")
R16 = rho_contour(H, sig, 0.0, -3.5, npts=16)
check(np.max(abs(R16 - R)) < 1e-6, "16 contour points already converge it: G is smooth away from the real axis")
```

**Line by line.** The retarded $G(z)$ is analytic in the upper half plane, so the integral from $E_{min}$ to $\mu$ just above the real axis equals the integral along the semicircle joining the same end points. On the semicircle the distance to the poles is large, $G$ is smooth, and a few Gauss points converge to $10^{-6}$; the real-axis integral with a small broadening needs 40 000 points and still carries an $O(\eta)$ error. The combination $\frac{i}{2\pi}(I - I^\dagger)$ is the matrix generalisation of $-\frac1\pi\mathrm{Im}\int G$; it is Hermitian by construction. $E_{min}$ must lie below every occupied state, including states bound below the lead band.
:::

## 22.3 Electrostatics and the self-consistent loop

The DFT+NEGF loop is:

1. Start from a guess for $\rho$ (often the equilibrium density of a periodic calculation).
2. Build $H_{KS}[\rho]$ in the central region; the Hartree potential solves Poisson's equation with **boundary conditions** set by the electrodes: the potential at the left and right boundaries equals the bulk electrode potentials shifted by $\mp eV/2$.
3. Compute $\Sigma_{L,R}(E)$ (the electrode Hamiltonians are rigidly shifted by $\mp eV/2$).
4. Compute $\rho$ from the contour plus window integrals.
5. Mix (Pulay, Module 20) and repeat until converged.
6. Compute $T(E, V)$ and the current $I = \frac{2e}{h}\int T(E, V)[f_L - f_R]dE$.

The bias does not drop linearly: in metallic junctions it drops at the narrowest constriction and at the tunnel barrier, screened within a few Å; in molecular junctions it drops at the weakest contact. Where the potential drops determines how molecular levels move with bias, which controls negative differential resistance, rectification and the shape of $I$–$V$ curves.

:::widget scflevel
:::

:::exercise Occupation of a level out of equilibrium
A single level $\varepsilon$ couples to two wide-band leads with broadenings $\Gamma_L$, $\Gamma_R$ ($\Gamma = \Gamma_L + \Gamma_R$); at zero temperature its occupation (one spin) is

$$n = \sum_{\alpha = L,R}\frac{\Gamma_\alpha}{\Gamma}\left[\frac12 + \frac1\pi\arctan\frac{2(\mu_\alpha - \varepsilon)}{\Gamma}\right].$$

Write `occupation(eps, gL, gR, muL, muR)` and `current(eps, gL, gR, muL, muR)`, the latter returning $\int_{\mu_R}^{\mu_L}T(E)\,dE$ (in units of $2e/h$ times energy) with the Breit–Wigner $T(E) = \Gamma_L\Gamma_R/[(E - \varepsilon)^2 + \Gamma^2/4]$, in closed form.

```python starter
import numpy as np

def occupation(eps, gL, gR, muL, muR):
    return 0.0

def current(eps, gL, gR, muL, muR):
    return 0.0
```

```python solution
import numpy as np

def occupation(eps, gL, gR, muL, muR):
    g = gL + gR
    nL = 0.5 + np.arctan(2 * (muL - eps) / g) / np.pi
    nR = 0.5 + np.arctan(2 * (muR - eps) / g) / np.pi
    return (gL * nL + gR * nR) / g

def current(eps, gL, gR, muL, muR):
    g = gL + gR
    return 2 * gL * gR / g * (np.arctan(2 * (muL - eps) / g) - np.arctan(2 * (muR - eps) / g))
```

```python tests
import numpy as np
check(abs(occupation(0.0, 0.01, 0.03, 1.0, -1.0) - 0.25) < 0.02, "level deep inside the window: n = Gamma_L / Gamma (filled from the left, emptied to the right)")
check(abs(occupation(-1.0, 0.05, 0.05, 0.1, 0.1) - 1) < 0.05 and occupation(1.0, 0.05, 0.05, 0.1, 0.1) < 0.05, "equilibrium: filled below mu, empty above")
I = current(0.0, 0.02, 0.02, 1.0, -1.0)
check(abs(I - 2 * np.pi * 0.02 * 0.02 / 0.04) < 2e-3, "wide window: I -> 2 pi Gamma_L Gamma_R / Gamma (in 2e/h x energy), i.e. (e/hbar) Gamma_L Gamma_R / Gamma per spin")
E = np.linspace(-1, 1, 200001); T = 0.02 * 0.05 / ((E - 0.1) ** 2 + 0.07 ** 2 / 4)
check(abs(current(0.1, 0.02, 0.05, 1.0, -1.0) - np.trapezoid(T, E)) < 1e-6, "closed form matches the numerical integral")
```

**Line by line.** The level's spectral function is a Lorentzian of width $\Gamma$; the part injected from lead $\alpha$ carries weight $\Gamma_\alpha/\Gamma$ and is filled up to $\mu_\alpha$, and the arctangent is the integrated Lorentzian. Deep in the window the level is filled from one side and emptied to the other, so its occupation is the ratio of the in-rate to the total rate: $\Gamma_L/\Gamma$. With asymmetric contacts, the charge on the level therefore depends on the **sign** of the bias, and if the level's energy depends on its charge (Coulomb interaction), $I$–$V$ becomes asymmetric. That is the project. The saturated current $2\pi\Gamma_L\Gamma_R/\Gamma$ in units of $2e/h$ is $\frac{2e}{\hbar}\frac{\Gamma_L\Gamma_R}{\Gamma}$ including spin: the sequential-tunnelling rate result (Module 30).
:::

## 22.4 What to compute and how to read it

- **Transmission spectrum** $T(E)$ at zero bias: peaks at molecular levels (broadened by $\Gamma$), plateaus from electrode channels, and the position of $E_F$ relative to the frontier orbitals (HOMO or LUMO conduction).
- **Projected density of states** on the molecule or the barrier: which orbitals carry the current.
- **Transmission eigenchannels** (Module 06): the eigenvectors of $t^\dagger t$, plotted in real space, show the orbital character and symmetry of the conducting channels (e.g. $\Delta_1$ in Fe/MgO/Fe).
- **$I$–$V$ curves and differential conductance**, self-consistent at each bias. Not $T(E, 0)$ integrated; the bias-dependence of $T$ is the physics.
- **Spin-resolved transmission** in collinear magnetic junctions (parallel and antiparallel), giving TMR $= (G_P - G_{AP})/G_{AP}$; noncollinear and spin–orbit transport for spin-transfer torques, anisotropic magnetoresistance and spin–orbit torques (with Keldysh linear response for torkance).
- **Local currents** (bond currents) for current pathways, loop currents and interference in molecules.
- **Inelastic contributions** (Module 24): IETS from the lowest-order expansion in electron–phonon coupling.

## 22.5 Where DFT fails for transport

DFT+NEGF often overestimates conductances of molecular junctions by one to two orders of magnitude. The reasons are fundamental, not numerical:

1. **Level alignment.** Kohn–Sham eigenvalues are not quasiparticle energies (Module 17). Semilocal functionals place the HOMO too high and the LUMO too low (self-interaction error), so the frontier levels sit too close to $E_F$ and the transmission at $E_F$ is too large.
2. **Missing image-charge renormalisation.** Near a metal surface, the addition and removal energies of a molecule are reduced by the image-charge interaction (by 0.5–1 eV); neither DFT nor the gas-phase gap includes it.
3. **The derivative discontinuity.** The exact xc potential jumps when the particle number crosses an integer. Without it, DFT cannot describe Coulomb blockade: a weakly coupled level that should be pinned to integer occupation is fractionally filled instead (Toher, Filippetti, Sanvito and Burke, PRL 2005).
4. **Steady-state DFT is itself an approximation.** The exact current needs dynamical xc corrections to the Landauer formula even for the exact density (Stefanucci and Kurth; Module 25).

Corrections in use: **DFT+Σ** (Quek, Neaton et al., 2007) shifts the occupied and unoccupied molecular levels to the gas-phase IP and EA corrected by the image charge; **self-interaction corrections** (ASIC, used in SMEAGOL); **hybrid and range-separated functionals**; **GW** for the device (Thygesen and Rubio, Strange et al.) and **DFT+DMFT/NEGF** or master equations (Modules 30–33) in the Coulomb-blockade regime. Benchmarks: benzenediamine–Au and bipyridine–Au, where DFT+Σ brings conductances within a factor of two of experiment.

:::quiz multi
Which statements about DFT+NEGF are correct?
- [x] The central region must include enough electrode layers for the potential at its boundary to be bulk-like
- [x] The equilibrium part of the density matrix is computed on a complex contour where $G$ is smooth
- [ ] The current at bias $V$ equals the zero-bias transmission integrated over the bias window, so no self-consistency at finite bias is needed
- [x] Semilocal DFT typically overestimates the conductance of weakly coupled molecular junctions
> At finite bias the potential profile and charge rearrange, so $T(E, V)\neq T(E, 0)$; using the zero-bias transmission misses rectification, negative differential resistance and level pinning. The overestimated conductance comes from frontier levels placed too close to $E_F$ by self-interaction error, plus the missing image-charge and derivative-discontinuity effects.
:::

## Challenge questions

1. **Bound states.** Why must states below the bottom of the electrode band be treated separately when integrating the density matrix on the real axis, but not on the contour?

:::answer Answer
A state below the lead band cannot decay into the leads, so it has zero broadening: $G$ has a true pole on the real axis there and $\Gamma_{L,R} = 0$, so $G\Gamma G^\dagger$ misses it completely. The real-axis integral $\int G\Gamma G^\dagger$ therefore drops the bound state. The contour integral of $G$ itself encloses the pole and counts it automatically, provided $E_{min}$ is below it. This is another reason codes use $\int G$ (equilibrium) rather than $\int G\Gamma G^\dagger$ for everything below $\mu_R$.
:::

2. **Rectification without asymmetry?** A molecule symmetric in its contacts and in its electrostatics is measured to rectify. Give two physical reasons.

:::answer Answer
(a) The real junction is not symmetric: different contact geometries (one tip, one flat), different binding sites or distances make $\Gamma_L\neq\Gamma_R$ and the bias drops more at the weaker contact, so the level is dragged along by the stronger contact's potential and enters the window at different $|V|$ for the two polarities. (b) Charging: with $\Gamma_L\neq\Gamma_R$ the level's occupation depends on the bias sign (exercise), and with a charging energy the level shifts differently. With perfectly symmetric contacts neither happens. Other sources: a molecular dipole (donor–acceptor molecules) and image-charge asymmetry.
:::

3. **Transverse k-points.** Estimate how many $\mathbf k_\parallel$ points are needed to converge the parallel-state conductance of Fe/MgO/Fe with 8 MgO layers.

:::answer Answer
The majority-spin transmission is dominated by the $\Delta_1$ state near $\mathbf k_\parallel = 0$, decaying as $e^{-2\kappa(\mathbf k_\parallel)d}$ with $\kappa(\mathbf k_\parallel)\approx\sqrt{\kappa_0^2 + k_\parallel^2}$, giving a peak of width $\Delta k\sim\sqrt{\kappa_0/d}$. For $d\approx1.7$ nm and $\kappa_0\approx2$ nm$^{-1}$, $\Delta k\approx1$ nm$^{-1}$ against a zone width $\sim20$ nm$^{-1}$, so tens of points per direction are needed for the peak. The minority and antiparallel channels have sharp interface-resonance hot spots that need $10^4$–$10^6$ points in total. Adaptive grids are standard.
:::

## Plan your project: a self-consistent NEGF junction that rectifies

You will build the smallest model that contains the full DFT+NEGF machinery: a two-site "molecule" (on-site $\varepsilon_0 = 0.6$, internal hopping 0.5) between two 1D electrodes (hopping 1, band $[-2, 2]$, $E_F = 0$), with a mean-field charging term $\varepsilon_i = \varepsilon_0 + U(n_i - n_i^{(0)})$ playing the role of the Hartree potential. The density matrix comes from the contour (equilibrium part up to the lower chemical potential) plus the bias window. You will compute the current at $\pm V$ for symmetric and asymmetric contacts, with and without charging.

**What to build.**

1. Lead self-energies from `qt.lead_self_energy_1d` with contact hoppings $t_L$, $t_R$; symmetric bias $\mu_{L,R} = \pm V/2$.
2. The contour integral of Exercise 22.2 for $\rho_{eq}(\min(\mu_L, \mu_R))$ and a Gauss–Legendre window integral of $G\Gamma_{src}G^\dagger/2\pi$, where "src" is the lead with the higher chemical potential; the current from the Caroli formula over the window.
3. A self-consistent loop on the site occupations (both spins), referenced to the zero-bias occupations $n^{(0)}$, with linear mixing.
4. The rectification ratio $|I(+V)/I(-V)|$ at $V = 2$ and the $I$–$V$ curve on both polarities.

**Plan before you code.** Which electrode fills the molecule at positive bias? What happens to the level's charge when the strongly coupled side is the source? When is the curve symmetric?

**Milestones.** (1) Equilibrium density. (2) Window and current. (3) Self-consistency. (4) Rectification.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def sigmas(E, N, tL, tR):
    return (qt.lead_self_energy_1d(E, N, tc=tL, side="left"),
            qt.lead_self_energy_1d(E, N, tc=tR, side="right"))

def rho_eq(H, tL, tR, mu, Emin=-4.0, n=40):
    x, w = np.polynomial.legendre.leggauss(n); c, r = (mu + Emin) / 2, (mu - Emin) / 2
    I = np.zeros(H.shape, dtype=complex)
    for xi, wi in zip(x, w):
        th = np.pi * (xi + 1) / 2; z = c + r * np.exp(1j * th); dz = 1j * r * np.exp(1j * th) * np.pi / 2
        sL, sR = sigmas(z, len(H), tL, tR)
        I -= np.linalg.inv(z * np.eye(len(H)) - H - sL - sR) * dz * wi
    return 1j / (2 * np.pi) * (I - I.conj().T)

def window(H, tL, tR, muL, muR, n=300):
    lo, hi = min(muL, muR), max(muL, muR)
    x, w = np.polynomial.legendre.leggauss(n); E = lo + (hi - lo) * (x + 1) / 2; w = w * (hi - lo) / 2
    rho = np.zeros(H.shape, dtype=complex); cur = 0.0
    for e, wi in zip(E, w):
        sL, sR = sigmas(e, len(H), tL, tR)
        G = np.linalg.inv((e + 1e-9j) * np.eye(len(H)) - H - sL - sR)
        gL, gR = qt.broadening(sL), qt.broadening(sR)
        src = gL if muL > muR else gR                       # the lead that fills the window
        rho += G @ src @ G.conj().T * wi / (2 * np.pi)
        cur += np.real(np.trace(gL @ G @ gR @ G.conj().T)) * wi
    return rho, (cur if muL > muR else -cur)

def solve(V, U, tL, tR, n0, eps0=0.6, tm=0.5, mix=0.3):
    muL, muR = V / 2, -V / 2
    occ = n0.copy()
    for it in range(300):
        H = qt.chain(2, eps=eps0 + U * (occ - n0), t=tm)        # mean-field "Hartree" shift
        Rw, I = window(H, tL, tR, muL, muR)
        new = 2 * np.real(np.diag(rho_eq(H, tL, tR, min(muL, muR)) + Rw))   # x2 for spin
        if np.max(abs(new - occ)) < 1e-6:
            break
        occ += mix * (new - occ)
    return 2 * I, occ                                           # x2 for spin: units of (e/h) x eV

for tL, tR in [(0.45, 0.45), (0.7, 0.25)]:
    n0 = 2 * np.real(np.diag(rho_eq(qt.chain(2, eps=0.6, t=0.5), tL, tR, 0.0)))
    for U in (0.0, 1.0):
        Ip, occp = solve(2.0, U, tL, tR, n0); Im, occm = solve(-2.0, U, tL, tR, n0)
        print(f"tL={tL}, tR={tR}, U={U}: I(+2V)={Ip:+.4f}, I(-2V)={Im:+.4f}, ratio {abs(Ip / Im):.3f};"
              f" molecule charge {occp.sum() - n0.sum():+.3f} (+V) / {occm.sum() - n0.sum():+.3f} (-V)")

print("I-V for the asymmetric junction with U = 1:")
tL, tR = 0.7, 0.25
n0 = 2 * np.real(np.diag(rho_eq(qt.chain(2, eps=0.6, t=0.5), tL, tR, 0.0)))
for V in (0.5, 1.0, 1.5, 2.0):
    print(f"  V = {V}: I(+V) = {solve(V, 1.0, tL, tR, n0)[0]:+.4f}, I(-V) = {solve(-V, 1.0, tL, tR, n0)[0]:+.4f}")
```

**Contour and window.** `rho_eq` is the exercise's contour integral; it gives the density of all states filled up to the lower chemical potential, including states bound below the lead band. `window` adds the states between the two chemical potentials, injected by the source lead only, and accumulates the Caroli transmission for the current. At zero temperature these two pieces are the whole nonequilibrium density matrix.

**Self-consistency.** The site energies depend on the site occupations relative to the neutral, zero-bias occupations $n^{(0)}$: extra charge raises the levels. This mean-field term is what DFT's Hartree potential does in a real junction. Linear mixing with 0.3 converges in a few dozen iterations.

**Results.** With symmetric contacts the current is exactly antisymmetric, $I(-V) = -I(V)$, with or without charging. With asymmetric contacts and $U = 0$ the transmission does not depend on bias and the curve is still antisymmetric (ratio 1). With $U = 1$ the curve rectifies: the current at $+2$ V is about 0.54 against 0.94 at $-2$ V (ratio about 0.57). At positive bias the strongly coupled left lead is the source and fills the molecule (it acquires charge), pushing its levels up and out of the window; at negative bias the weakly coupled right lead is the source, the molecule is mostly emptied, its levels drop into the window and more current flows. This charging mechanism, combined with an asymmetric potential drop, explains most rectification in molecular junctions, and only a self-consistent calculation captures it.
:::

## The research frontier

- **Accurate level alignment at scale**: GW and constrained-DFT corrections inside NEGF, optimally tuned range-separated hybrids, and their cost for large interfaces; machine-learned corrections.
- **Beyond steady-state DFT**: dynamical xc corrections to the Landauer formula and the Coulomb-blockade regime from DFT (Kurth and Stefanucci, *J. Phys.: Condens. Matter* 2017), and many-body NEGF for molecular junctions.
- **Spin–orbit and orbital transport at interfaces**: NEGF calculations of spin–orbit torques, orbital torques and orbital currents through ferromagnet/heavy-metal and light-metal interfaces, and unconventional torques in low-symmetry materials.
- **Devices at scale**: DFT+NEGF of 2D-material transistors with realistic contacts (metal–2D Schottky barriers, Fermi-level pinning), linear-scaling methods for 10⁴–10⁵ atoms, and tight-binding parametrisations from DFT for full device simulation (NEMO5, OMEN).

**Read next.** Brandbyge, Mozos, Ordejón, Taylor and Stokbro, "Density-functional method for nonequilibrium electron transport", *PRB* 65, 165401 (2002). Rocha, García-Suárez, Bailey, Lambert, Ferrer and Sanvito, "Spin and molecular electronics in atomically generated orbital landscapes" (SMEAGOL), *PRB* 73, 085414 (2006). Quek et al., *Nano Lett.* 7, 3477 (2007). Cuevas and Scheer, *Molecular Electronics: An Introduction to Theory and Experiment* (World Scientific, 2nd ed. 2017).
