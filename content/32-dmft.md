---
title: "Dynamical Mean-Field Theory and DFT+DMFT"
part: Part V · Strongly Correlated Transport
focus: ★★★ Essential
time: 10 h
summary: The standard framework for correlated materials. The limit of infinite dimensions and the local self-energy; mapping the lattice onto an Anderson impurity in a self-consistent bath; the Bethe-lattice self-consistency; impurity solvers (IPT, exact diagonalisation, CT-QMC, NRG) and their trade-offs; the Mott metal–insulator transition, quasiparticle weight, coexistence and the first-order line; analytic continuation; transport in DMFT (the Kubo bubble without vertex corrections, bad metals and resilient quasiparticles); DFT+DMFT with Wannier projections, double counting and charge self-consistency; cluster and diagrammatic extensions. Project - the Mott transition of the half-filled Hubbard model with your own IPT-DMFT code: hysteresis between metal and insulator, and the spectral function by Padé continuation.
---

The Kondo problem of Module 31 is a single magnetic impurity in a metal. In a correlated material every atom is such an impurity, and the "metal" around each one is made of the other correlated atoms. **Dynamical mean-field theory** (Metzner and Vollhardt, 1989; Georges and Kotliar, 1992) solves this self-consistently: each site is an Anderson impurity whose bath is determined by the rest of the lattice. It captures the Mott transition, heavy quasiparticles, Hubbard bands and bad-metal transport, and, combined with DFT, describes real transition-metal oxides, nickelates, iron pnictides, actinides and kagome metals.

## 32.1 The local self-energy and the impurity mapping

For the Hubbard model $\hat H = -t\sum_{\langle ij\rangle\sigma}c_{i\sigma}^\dagger c_{j\sigma} + U\sum_in_{i\uparrow}n_{i\downarrow}$, the lattice Green's function is

$$G(\mathbf k, i\omega_n) = \frac{1}{i\omega_n + \mu - \varepsilon_{\mathbf k} - \Sigma(\mathbf k, i\omega_n)}.$$

In infinite dimensions, with hopping scaled as $t\propto1/\sqrt d$, the self-energy becomes **local**, $\Sigma(\mathbf k, i\omega_n)\to\Sigma(i\omega_n)$ (Metzner and Vollhardt). A local self-energy is exactly the self-energy of an Anderson impurity model whose hybridisation $\Delta(i\omega_n)$ is chosen so that the impurity Green's function equals the local lattice Green's function:

$$G_{loc}(i\omega_n) = \sum_{\mathbf k}\frac{1}{i\omega_n + \mu - \varepsilon_{\mathbf k} - \Sigma(i\omega_n)} = \int\frac{\rho_0(\varepsilon)\,d\varepsilon}{i\omega_n + \mu - \varepsilon - \Sigma(i\omega_n)},\qquad\mathcal G_0^{-1} = G_{loc}^{-1} + \Sigma.$$

The **DMFT loop**: guess $\Sigma$; compute $G_{loc}$; get the Weiss field $\mathcal G_0$ (the impurity's non-interacting Green's function, equivalently $\Delta$); solve the impurity problem for $G_{imp}$ and $\Sigma = \mathcal G_0^{-1} - G_{imp}^{-1}$; repeat until $G_{imp} = G_{loc}$. In finite dimensions DMFT is an approximation that neglects the momentum dependence of $\Sigma$ but treats local temporal fluctuations exactly: the "mean field" is a function of frequency, not a number.

**The Bethe lattice.** For the semicircular density of states $\rho_0(\varepsilon) = \frac{2}{\pi D^2}\sqrt{D^2 - \varepsilon^2}$ (half-bandwidth $D = 2t$), the self-consistency is algebraic: $\mathcal G_0^{-1}(i\omega_n) = i\omega_n + \mu - t^2G(i\omega_n)$. It is the standard test bed.

:::exercise The semicircular Green's function
Write `bethe_G(z, D=1.0)` returning $G(z) = \int\frac{\rho_0(\varepsilon)}{z - \varepsilon}d\varepsilon = \frac{2}{D^2}\big(z - \sqrt{z^2 - D^2}\big)$ for complex $z$ in the upper or lower half plane, choosing the branch with $G(z)\sim1/z$ at large $|z|$ (so $\mathrm{Im}\,G < 0$ when $\mathrm{Im}\,z > 0$). Check it against direct numerical integration and verify the non-interacting self-consistency $G = 1/(z - t^2G)$ with $t = D/2$.

```python starter
import numpy as np

def bethe_G(z, D=1.0):
    return 0j
```

```python solution
import numpy as np

def bethe_G(z, D=1.0):
    z = np.asarray(z, dtype=complex)
    s = np.sqrt(z * z - D * D)
    s = np.where(np.imag(z) * np.imag(s) < 0, -s, s)   # sqrt branch with Im s of the same sign as Im z
    return 2 * (z - s) / D ** 2
```

```python tests
import numpy as np
import qt
z = np.array([0.3 + 0.1j, 1j * 0.5, -0.8 + 0.02j, 2.0 + 0.01j])
e = np.linspace(-1, 1, 200001)
num = np.array([np.trapezoid(qt.bethe_dos(e) / (zz - e), e) for zz in z])
check(np.allclose(bethe_G(z), num, atol=2e-4), "matches the integral over the semicircular DOS")
check(np.allclose(bethe_G(z), 1 / (z - 0.25 * bethe_G(z))), "solves the Bethe self-consistency G = 1/(z - t^2 G), t = D/2")
check(np.all(bethe_G(1j * np.array([0.1, 1, 10])).imag < 0), "retarded branch: Im G < 0 in the upper half plane")
check(abs(bethe_G(1000j) * 1000j - 1) < 1e-5, "G(z) ~ 1/z at large |z|")
```

**Line by line.** The square root has two branches; the physical one makes $G$ decay like $1/z$ and keeps $\mathrm{Im}\,G$ opposite in sign to $\mathrm{Im}\,z$ (causality). Requiring $\mathrm{Im}\sqrt{z^2 - D^2}$ to have the sign of $\mathrm{Im}\,z$ selects it everywhere off the real axis. The quadratic $t^2G^2 - zG + 1 = 0$ is the Bethe-lattice self-consistency in disguise: removing one site from a Bethe lattice leaves branches identical to the whole, so the cavity field is $t^2G$ itself. With interactions the cavity argument still holds for the local Green's function, giving $\mathcal G_0^{-1} = i\omega_n + \mu - t^2G$, which the project uses.
:::

## 32.2 Impurity solvers

| Solver | Strengths | Limitations |
|---|---|---|
| Iterated perturbation theory (IPT) | second order in $U$, interpolates to the atomic limit at half filling; instant | qualitative away from half filling and for multi-orbital problems |
| Exact diagonalisation (ED) | real and Matsubara axes, zero temperature, multi-orbital | bath discretised into a few sites; finite-size effects in spectra |
| CT-QMC (hybridisation expansion, CT-HYB) | numerically exact, full Coulomb vertex, multi-orbital | imaginary time only; sign problem with off-diagonal hybridisation; analytic continuation needed |
| CT-QMC (interaction expansion, CT-INT/CT-AUX) | efficient at weak coupling and for clusters | sign problem for some interactions |
| NRG | real frequencies at $T = 0$, exponentially fine resolution near $E_F$ | few orbitals (two or three), poor high-energy resolution |
| DMRG / tensor networks | real frequencies, many bath sites | cost grows with orbitals and entanglement |

Modules 40 and 41 develop the CT-QMC solvers in detail; this module uses IPT because it is simple and shows the physics.

## 32.3 The Mott transition

At half filling, DMFT on the Bethe lattice gives (Georges, Kotliar, Krauth and Rozenberg, RMP 1996):

- **A correlated metal** for $U < U_{c2}$: the spectral function has a **quasiparticle peak** at $E_F$ of width $\sim ZD$, pinned at its non-interacting height $A(0) = \rho_0(0)$ (Luttinger theorem in DMFT), and incoherent **Hubbard bands** at $\pm U/2$. The quasiparticle weight $Z = [1 - \partial\mathrm{Re}\Sigma/\partial\omega]^{-1}$ decreases continuously with $U$.
- **A Mott insulator** for $U > U_{c1}$: a gap of order $U - 2D$, local moments, $\Sigma(\omega)\approx\frac{U^2}{4\omega}$.
- **Coexistence** for $U_{c1} < U < U_{c2}$ at low temperature, ending at a critical point ($T_c\approx0.03D$), where the transition is first order. Above it there is a crossover; the critical point is in the Ising universality class, as seen in V₂O₃ (Limelette et al., Science 2003) and organic conductors (Kagawa et al., Nature 2005).

The metallic solution near $U_{c2}$ is a Fermi liquid only below a coherence temperature $T^*\sim ZD$, above which the quasiparticle peak melts and the system is a bad metal.

:::exercise Quasiparticle weight from the Matsubara self-energy
For a Fermi liquid at low temperature, $\mathrm{Im}\Sigma(i\omega_n)\approx-(Z^{-1} - 1)\omega_n$. Write `quasiparticle_weight(Sigma, wn)` estimating $Z$ from the slope through the origin using the first Matsubara point, $Z_1 = [1 - \mathrm{Im}\Sigma(i\omega_0)/\omega_0]^{-1}$, and from the slope between the first two points, $Z_2 = [1 - (\mathrm{Im}\Sigma_1 - \mathrm{Im}\Sigma_0)/(\omega_1 - \omega_0)]^{-1}$. Return `(Z1, Z2)` and compare them with `qt.ipt_bethe`.

```python starter
import numpy as np

def quasiparticle_weight(Sigma, wn):
    return 1.0, 1.0
```

```python solution
import numpy as np

def quasiparticle_weight(Sigma, wn):
    im = np.imag(Sigma)
    Z1 = 1 / (1 - im[0] / wn[0])
    Z2 = 1 / (1 - (im[1] - im[0]) / (wn[1] - wn[0]))
    return Z1, Z2
```

```python tests
import numpy as np
import qt
Zs = []
for U in (0.5, 1.5, 2.5):
    r = qt.ipt_bethe(U, beta=100.0, n_iw=400)
    Z1, Z2 = quasiparticle_weight(r["Sigma"], r["iw"])
    check(abs(Z1 - r["Z"]) < 1e-10, f"U = {U}: Z1 matches the library ({Z1:.4f})")
    check(abs(Z1 - Z2) < 0.12 * Z1, f"U = {U}: the two estimates agree to about 10 % at this temperature ({Z1:.4f} vs {Z2:.4f})")
    Zs.append(Z1)
check(Zs[0] > Zs[1] > Zs[2] > 0.1, f"Z decreases with U in the metal: {np.round(Zs, 3)}")
```

**Line by line.** In a Fermi liquid $\Sigma(\omega)\approx\Sigma(0) + (1 - Z^{-1})\omega$ near $\omega = 0$; on the imaginary axis this becomes $\mathrm{Im}\Sigma(i\omega_n)\approx(1 - Z^{-1})\omega_n$ (the real part vanishes at half filling). The first Matsubara frequency $\pi T$ is small at low temperature, so the slope through the origin is a good estimate; the two-point slope removes the leading curvature. Near the transition, or in a bad metal above $T^*$, the two estimates disagree: a quick diagnostic of whether the Fermi-liquid picture holds at the temperature studied.
:::

## 32.4 Analytic continuation

Matsubara data must be continued to real frequencies to obtain spectra, densities of states and conductivities. The problem $G(i\omega_n) = \int\frac{A(\omega)}{i\omega_n - \omega}d\omega$ is ill posed: small errors in $G(i\omega_n)$ allow very different $A(\omega)$. Methods: **Padé approximants** (Vidberg and Serene, 1977; good for very accurate data such as IPT or ED, unreliable for noisy QMC data), the **maximum-entropy method** (Jarrell and Gubernatis, 1996; the standard for QMC), stochastic analytic continuation, Nevanlinna interpolation (Fei, Yeh and Gull, PRL 2021; causal by construction), and machine-learned continuation. Real-frequency solvers (NRG, ED, DMRG, real-time QMC) avoid the problem.

## 32.5 Transport in DMFT

Because vertex corrections to the current–current correlation function vanish for a local self-energy (Khurana, 1990), the DMFT conductivity is the bubble with dressed Green's functions:

$$\sigma_{dc} = \frac{2\pi e^2\hbar}{V}\sum_{\mathbf k}v_{\mathbf k}^2\int d\omega\Big(-\frac{\partial f}{\partial\omega}\Big)A(\mathbf k, \omega)^2,\qquad A(\mathbf k, \omega) = -\frac1\pi\mathrm{Im}\frac{1}{\omega + \mu - \varepsilon_{\mathbf k} - \Sigma(\omega)}.$$

Results: a Fermi-liquid $\rho = AT^2$ below $T^*$; a **bad metal** above it, with resistivities far exceeding the Mott–Ioffe–Regel limit and no saturation (Deng et al., PRL 2013: "resilient quasiparticles" persisting above $T^*$); and insulating behaviour in the Mott state. Thermopower, Hall coefficient and optical conductivity follow similarly; the optical conductivity shows a Drude peak, a mid-infrared feature and the Hubbard-band transitions at $U$, as in V₂O₃ and the cuprates. For transport through **nanostructures** with correlated electrodes or molecules, DMFT self-energies enter the NEGF Green's function of Module 10 (DFT+DMFT+NEGF; Jacob, Haule and Kotliar for Ni nanocontacts, PRL 2009).

## 32.6 DFT+DMFT

For real materials (Anisimov et al. 1997; Lichtenstein and Katsnelson 1998; Kotliar et al., RMP 2006):

1. A DFT calculation gives the band structure; a **correlated subspace** of localised orbitals (Wannier functions or projectors on $d$/$f$ states; Module 21) is defined.
2. The lattice Green's function is $G(\mathbf k, i\omega_n) = [i\omega_n + \mu - H_{DFT}(\mathbf k) - P^\dagger(\Sigma - \Sigma_{dc})P]^{-1}$, with the impurity self-energy embedded through the projector $P$.
3. The local interaction is the Slater–Kanamori form with $U$ and $J$ from cRPA (Module 23).
4. The **double-counting** correction $\Sigma_{dc}$ removes the part of the interaction already contained in DFT (fully localised limit, around mean field, or "exact" double counting); it shifts the $d$ levels relative to the ligand states and is a key source of uncertainty in charge-transfer materials.
5. **Charge self-consistency** feeds the DMFT density back into DFT.

Hund's coupling $J$ produces **Hund's metals** (iron pnictides and chalcogenides, ruthenates; Haule and Kotliar 2009; de' Medici, Mravlje and Georges 2011): strongly correlated metals far from a Mott transition, with orbital-selective correlations and slow spin fluctuations. Codes: TRIQS/DFTTools, w2dynamics, EDMFTF, DCore, ComDMFT.

**Beyond single-site DMFT.** Cluster DMFT and the dynamical cluster approximation capture short-range momentum dependence (d-wave superconductivity and the pseudogap in the 2D Hubbard model); diagrammatic extensions (dual fermions, DΓA, TRILEX) add long-range fluctuations; GW+DMFT combines non-local screening with local correlations.

:::quiz multi
Which statements about DMFT are correct?
- [x] It treats local quantum fluctuations exactly while neglecting the momentum dependence of the self-energy
- [x] At half filling on the Bethe lattice, the metal and the insulator coexist between $U_{c1}$ and $U_{c2}$ at low temperature
- [ ] In the correlated metal the spectral function at $E_F$ is reduced by the factor $Z$
- [x] Vertex corrections to the conductivity vanish for a purely local self-energy
> The quasiparticle peak gets narrower ($\sim ZD$) but its height at $E_F$ stays at the non-interacting value: in DMFT the Fermi-level spectral weight is pinned (a Luttinger-theorem consequence), so the weight lost goes into the Hubbard bands at higher energy.
:::

## Challenge questions

1. **Why is $\Sigma$ local in infinite dimensions?** Sketch the counting argument.

:::answer Answer
With $t_{ij}\propto d^{-|i - j|/2}$ (so that the kinetic energy stays finite), the propagator between sites at distance $R$ scales as $G_{ij}\sim d^{-R/2}$. A non-local self-energy diagram between $i$ and $j$ contains at least three propagators between them (the skeleton of second order), scaling as $d^{-3R/2}$, while the number of sites at distance $R$ grows as $d^R$. The contribution to the lattice sums then vanishes as $d^{-R/2}$, so only $\Sigma_{ii}$ survives. The kinetic energy survives because it involves a single hopping between neighbours ($d\cdot d^{-1/2}\cdot d^{-1/2} = O(1)$).
:::

2. **Luttinger pinning.** Show that if $\Sigma(\omega = 0) = 0$ at half filling, then the local spectral function at $\omega = 0$ equals the non-interacting value.

:::answer Answer
At half filling $\mu = U/2$ cancels the Hartree term, and particle–hole symmetry plus the Fermi-liquid property make $\Sigma(0) = 0$ (with $\mathrm{Im}\Sigma(0) = 0$ at $T = 0$). Then $G_{loc}(0) = \int\frac{\rho_0(\varepsilon)d\varepsilon}{0^+ - \varepsilon - \Sigma(0)} = G_0(0)$, so $A(0) = \rho_0(0)$ exactly, independent of $U$, as long as the system is a Fermi liquid. The narrowing quasiparticle peak keeps the same height, with total weight $\approx Z$.
:::

3. **Double counting matters.** In a DFT+DMFT study of NiO, increasing the double-counting correction by 1 eV moves the Ni $d$ levels down relative to the O $p$ states. How does the gap's character change?

:::answer Answer
NiO is a charge-transfer insulator: the lowest excitation moves an electron from O $p$ to Ni $d$ (gap $\Delta_{CT}$), with the upper Hubbard $d$ band above. Lowering the $d$ levels relative to $p$ reduces $\Delta_{CT}$ and increases $p$–$d$ mixing at the valence-band top; if the shift is too large, the $d$ states move below the $p$ band and the gap acquires Mott–Hubbard ($d$–$d$) character, contradicting photoemission. The double counting thus controls the $p$–$d$ separation, which in turn sets the gap value and character; its choice must be checked against spectroscopy.
:::

## Plan your project: the Mott transition with IPT

You will write a Matsubara-axis IPT-DMFT code for the half-filled Hubbard model on the Bethe lattice ($D = 1$, $\beta = 100$, 400 Matsubara frequencies), sweep $U$ up from the metal and down from the insulator to map the coexistence region, and continue $G(i\omega_n)$ to real frequencies with Padé approximants to see the quasiparticle peak and the Mott gap.

**What to build.**

1. The loop: $\mathcal G_0 = [i\omega_n - t^2G]^{-1}$; $\mathcal G_0(\tau)$ by Matsubara sum with the $1/i\omega_n$ tail subtracted; $\Sigma(\tau) = U^2\mathcal G_0(\tau)^3$; $\Sigma(i\omega_n)$ by quadrature; $G = [\mathcal G_0^{-1} - \Sigma]^{-1}$; mixing.
2. Particle–hole symmetry imposed on $\Sigma$ and $G$ (purely imaginary on the Matsubara axis).
3. Sweeps: $U$ from 2.0 to 3.4 starting from the non-interacting $G$, each step starting from the previous solution; then from 3.4 down to 2.0.
4. Padé continuation (Vidberg–Serene continued fraction) of 64 Matsubara points of $G$ for a metal ($U = 2$) and an insulator ($U = 3$, insulating branch).

**Plan before you code.** Why must the previous solution be used as the starting point? Why would a small real part of $\Sigma$ be dangerous? What should $A(0)$ be in the metal?

**Milestones.** (1) $U = 0$ reproduces the semicircle. (2) $Z(U)$ in the metal. (3) Hysteresis. (4) Spectra.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

beta, N, D = 100.0, 400, 1.0
wn = (2 * np.arange(N) + 1) * np.pi / beta; iw = 1j * wn
tau = np.linspace(0, beta, 4 * N + 1)
E = np.exp(-1j * np.outer(tau, wn))

def dmft_ipt(U, G, mix=0.5, tol=1e-10, maxit=3000):
    for it in range(maxit):
        G0 = 1 / (iw - (D / 2) ** 2 * G)                                   # Bethe self-consistency
        g0t = (2 / beta) * np.real(E @ (G0 - 1 / iw)) - 0.5                # G0(tau), 1/iw tail done analytically
        Sig = np.trapezoid((U * U * g0t ** 3)[:, None] * np.conj(E), tau, axis=0)
        Sig = 1j * Sig.imag                                                 # particle-hole symmetry
        Gn = 1j * (1 / (1 / G0 - Sig)).imag
        err = np.max(abs(Gn - G)); G = mix * Gn + (1 - mix) * G
        if err < tol:
            break
    return G, Sig, 1 / (1 - Sig[0].imag / wn[0])

G_free = 2 * (iw - 1j * np.sqrt(wn ** 2 + D ** 2)) / D ** 2
Us = np.round(np.arange(2.0, 3.41, 0.1), 2)
G = G_free.copy(); up = {}
for U in Us:
    G, S, Z = dmft_ipt(U, G); up[U] = (Z, -G[0].imag)
down = {}
for U in Us[::-1]:
    G, S, Z = dmft_ipt(U, G); down[U] = (Z, -G[0].imag)
    if U == 3.0:
        G_ins = G.copy()
print("  U    Z (from metal)  -ImG(iw0)    Z (from insulator)  -ImG(iw0)")
for U in Us:
    print(f" {U:.1f}   {up[U][0]:8.4f}      {up[U][1]:6.3f}       {down[U][0]:8.4f}          {down[U][1]:6.3f}")

def pade(z, u, w):
    n = len(z); g = np.zeros((n, n), dtype=complex); g[0] = u
    for p in range(1, n):
        g[p, p:] = (g[p - 1, p - 1] - g[p - 1, p:]) / ((z[p:] - z[p - 1]) * g[p - 1, p:])
    a = np.diag(g)
    A0, A1, B0, B1 = 0, a[0], 1, 1
    for i in range(1, n):
        A0, A1 = A1, A1 + (w - z[i - 1]) * a[i] * A0
        B0, B1 = B1, B1 + (w - z[i - 1]) * a[i] * B0
    return A1 / B1

w = np.array([0.0, 0.25, 0.5, 1.0, 1.5, 2.0]) + 0.01j
Gmet, _, _ = dmft_ipt(2.0, G_free.copy())
for name, Gx in (("metal, U = 2", Gmet), ("insulator, U = 3", G_ins)):
    A = -pade(iw[:64], Gx[:64], w).imag / np.pi
    print(f"{name:17s} A(w) at w = {np.round(w.real, 2)}: {np.round(A, 3)}")
print("non-interacting A(0) = 2/(pi D) =", round(2 / np.pi, 3))
```

**The loop.** This is the IPT algorithm of Georges and Kotliar: second-order perturbation theory in $U$ around the Weiss field $\mathcal G_0$, which at half filling also becomes exact in the atomic limit, so it captures both the quasiparticle peak and the Hubbard bands. The Fourier transforms use the analytic $1/i\omega_n$ tail; $\Sigma(i\omega_n)$ is a direct quadrature on a $\tau$ grid four times denser than the Matsubara cutoff.

**Particle–hole symmetry.** The quadrature produces a small real part in $\Sigma(i\omega_n)$ of order the grid spacing. At half filling it should vanish exactly; left in, it acts as a spurious chemical potential, and near the transition the self-consistency amplifies it and pushes a metallic solution into the insulator. Imposing the symmetry removes this numerical instability: a general lesson about respecting exact constraints in self-consistent loops.

**Hysteresis.** Starting from the metal, $Z$ decreases smoothly (0.35 at $U = 2$, about 0.07 at 3.0 and 0.03 at 3.2) and the metal survives up to $U_{c2}\approx3.25$ at this temperature, after which the solution jumps to the insulator ($Z\to0$, $-\mathrm{Im}G(i\omega_0)$ from about 1.8 to about 0.02). Coming down from the insulator, the insulating solution survives down to $U = 2.6$ and jumps back to the metal at 2.5, so $U_{c1}\approx2.55$. Between them both solutions exist: the first-order Mott transition of DMFT, with the thermodynamically stable phase determined by comparing free energies.

**Spectra.** Padé continuation of the metallic solution, evaluated 0.01 above the real axis, gives $A(0)\approx0.62$, close to the non-interacting value $2/\pi D = 0.637$ (Luttinger pinning; the small difference is the 0.01 broadening), with a dip around $|\omega|\approx0.5$ between the narrow quasiparticle peak and the Hubbard bands near $\pm1$–1.5. The insulating solution gives $A(0)\approx0$ and spectral weight only in the Hubbard bands, which peak near $\pm1.5 = \pm U/2$. Padé works here because IPT data are accurate to $10^{-10}$; with QMC noise it would not.
:::

## The research frontier

- **Correlated transport from first principles**: DFT+DMFT resistivities, Hall and optical conductivities of Hund's metals, ruthenates and nickelates; quantitative comparison with ARPES and transport; vertex corrections from cluster methods.
- **Kagome and moiré correlated metals**: DFT+DMFT and cRPA studies of flat-band kagome metals (CoSn, FeGe, CsCr₃Sb₅) and twisted multilayers, orbital-selective correlations and charge order.
- **Nonequilibrium DMFT**: real-time DMFT for photo-excited Mott insulators, dielectric breakdown and field-driven transport (Aoki et al., RMP 2014), with GKBA and tensor-network solvers.
- **Beyond DMFT**: diagrammatic extensions and quantum embedding for the pseudogap and strange metal; machine-learned and quantum-computer impurity solvers.

**Read next.** Georges, Kotliar, Krauth and Rozenberg, "Dynamical mean-field theory of strongly correlated fermion systems and the limit of infinite dimensions", *Rev. Mod. Phys.* 68, 13 (1996). Kotliar et al., "Electronic structure calculations with dynamical mean-field theory", *Rev. Mod. Phys.* 78, 865 (2006). Pavarini, Koch, Vollhardt and Lichtenstein (eds.), *The LDA+DMFT approach to strongly correlated materials* (Jülich autumn school lecture notes, free online).
