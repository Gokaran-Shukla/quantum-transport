---
title: "Electron–Phonon Coupling and Inelastic Transport"
part: Part III · Density Functional Theory
focus: ★★★ Essential
time: 9 h
summary: How lattice vibrations scatter, dress and heat electrons. Phonons from density-functional perturbation theory; the electron–phonon matrix element g_mnν(k, q); Fröhlich, deformation-potential and Holstein couplings; self-energies, mass enhancement and the Eliashberg function; resistivity and the Bloch–Grüneisen law; the Boltzmann equation, relaxation-time approximations and ab initio mobilities (EPW, Perturbo); polarons; inelastic NEGF in the self-consistent Born approximation, inelastic electron tunnelling spectroscopy and its propensity rules, and Joule heating of nanoscale junctions. Project - a self-consistent Born NEGF calculation of a molecular level coupled to a vibration, reproducing the IETS conductance step and its sign change between off-resonant and resonant transport.
---

Electrons in real materials are never alone with the lattice frozen. At room temperature, phonons limit the mobility of every semiconductor and the conductivity of every clean metal; in molecular junctions, vibrations leave fingerprints in the current; in superconductors, they bind Cooper pairs. This module builds the electron–phonon problem from first principles and solves it in the two regimes that matter for transport: extended systems (Boltzmann) and nanoscale junctions (NEGF).

## 24.1 Phonons and the electron–phonon matrix element

Phonon frequencies $\omega_{\mathbf q\nu}$ and polarisation vectors $\mathbf e_{\mathbf q\nu}$ come from the dynamical matrix, the second derivative of the Born–Oppenheimer energy. **Density-functional perturbation theory** (DFPT; Baroni, de Gironcoli, Dal Corso and Giannozzi, RMP 2001) computes it for any $\mathbf q$ without supercells, by solving a Sternheimer equation for the linear response of the Kohn–Sham orbitals to an atomic displacement. As a by-product it gives the change in the self-consistent potential $\partial_{\mathbf q\nu}V$, and with it the **electron–phonon matrix element**

$$g_{mn\nu}(\mathbf k, \mathbf q) = \sqrt{\frac{\hbar}{2M\omega_{\mathbf q\nu}}}\,\langle\psi_{m\mathbf k+\mathbf q}|\partial_{\mathbf q\nu}V|\psi_{n\mathbf k}\rangle,$$

the amplitude for an electron in $n\mathbf k$ to scatter into $m\mathbf k+\mathbf q$ by absorbing or emitting phonon $\mathbf q\nu$. The coupling Hamiltonian is

$$H_{e\text{-}ph} = \frac{1}{\sqrt{N_q}}\sum_{\mathbf k\mathbf q mn\nu}g_{mn\nu}(\mathbf k, \mathbf q)\,c_{m\mathbf k+\mathbf q}^\dagger c_{n\mathbf k}\,(b_{\mathbf q\nu} + b_{-\mathbf q\nu}^\dagger).$$

Converged transport needs $g$ on very dense $\mathbf k$ and $\mathbf q$ grids (10⁶–10⁸ pairs). **Wannier–Fourier interpolation** (Giustino, Cohen and Louie, PRB 2007; Module 21) makes this possible: $g$ is computed on coarse grids, transformed to a localised Wannier and phonon-displacement basis where it decays rapidly, and interpolated. This is what EPW and Perturbo do. Polar materials need the long-range **Fröhlich** part treated analytically (Verdi and Giustino, PRL 2015), because the dipole coupling to longitudinal optical phonons diverges as $1/q$.

Model couplings used throughout theory:

| Model | Coupling | Where |
|---|---|---|
| Deformation potential | $g\propto D\sqrt{q}$ for acoustic phonons | non-polar semiconductors, metals |
| Fröhlich | $g\propto\frac1q\sqrt{\omega_{LO}(1/\epsilon_\infty - 1/\epsilon_0)}$ | polar materials (GaAs, oxides, halide perovskites) |
| Holstein | local: $g\,n_i(b_i + b_i^\dagger)$ | molecular crystals, molecular junctions |
| Su–Schrieffer–Heeger | modulates hopping | polymers, organic semiconductors |

## 24.2 Self-energy, mass enhancement and the Eliashberg function

To lowest order (Fan–Migdal), phonons give electrons the self-energy

$$\Sigma_{n\mathbf k}(\omega) = \sum_{m\nu}\int\frac{d\mathbf q}{\Omega_{BZ}}|g_{mn\nu}(\mathbf k, \mathbf q)|^2\left[\frac{N_{\mathbf q\nu} + 1 - f_{m\mathbf k+\mathbf q}}{\omega - \varepsilon_{m\mathbf k+\mathbf q} - \omega_{\mathbf q\nu} + i\eta} + \frac{N_{\mathbf q\nu} + f_{m\mathbf k+\mathbf q}}{\omega - \varepsilon_{m\mathbf k+\mathbf q} + \omega_{\mathbf q\nu} + i\eta}\right].$$

(Adding the Debye–Waller term gives the temperature dependence of band gaps, including the zero-point renormalisation, which is 0.1–0.6 eV in light-element materials such as diamond.) In metals, the real part near $E_F$ produces the **mass enhancement** $m^*/m = 1 + \lambda$, a kink in ARPES dispersions at the phonon energy, and the imaginary part a scattering rate. Averaging over the Fermi surface gives the **Eliashberg spectral function**

$$\alpha^2F(\omega) = \frac{1}{N(E_F)}\sum_{mn\nu}\int\!\!\int|g_{mn\nu}|^2\delta(\varepsilon_{n\mathbf k})\delta(\varepsilon_{m\mathbf k+\mathbf q})\delta(\omega - \omega_{\mathbf q\nu}),\qquad\lambda = 2\int\frac{\alpha^2F(\omega)}{\omega}d\omega,$$

which sets the superconducting $T_c$ (McMillan–Allen–Dynes, Migdal–Eliashberg) and, in its transport version $\alpha_{tr}^2F$ (weighted by $1 - \cos\theta$ of the scattering angle), the phonon-limited resistivity.

## 24.3 Resistivity of metals and the Bloch–Grüneisen law

The phonon-limited resistivity of a simple metal follows from the Boltzmann equation with $\alpha_{tr}^2F(\omega)\propto\omega^4$ at low frequency (Debye phonons, small-angle scattering) cut off at $\omega_D$:

$$\rho(T) = \rho_0 + A\left(\frac{T}{\Theta_D}\right)^5\int_0^{\Theta_D/T}\frac{x^5}{(e^x - 1)(1 - e^{-x})}dx.$$

At high temperature $\rho\propto T$ (the number of phonons grows linearly); at low temperature $\rho\propto T^5$ (fewer phonons, $T^3$, each scattering through a small angle that degrades the current by $T^2$). The residual $\rho_0$ comes from impurities (Matthiessen's rule: scattering rates add). Linear-in-$T$ resistivity persisting far below $\Theta_D$, as in cuprates and other strange metals, is therefore a sign of non-phonon physics (Module 33).

:::widget blochgruneisen
:::

:::exercise The Bloch–Grüneisen function
Write `bloch_gruneisen(T, theta, n=4000)` returning $F(T) = (T/\Theta)^5\int_0^{\Theta/T}\frac{x^5}{(e^x - 1)(1 - e^{-x})}dx$ (use the midpoint rule; avoid dividing by zero at $x = 0$). Show numerically that $F\to\frac{T}{4\Theta}$ at high $T$ and $F\to124.43\,(T/\Theta)^5$ at low $T$.

```python starter
import numpy as np

def bloch_gruneisen(T, theta, n=4000):
    return 0.0
```

```python solution
import numpy as np

def bloch_gruneisen(T, theta, n=4000):
    X = theta / T
    x = (np.arange(n) + 0.5) * X / n            # midpoints: never exactly 0
    integrand = x ** 5 / (np.expm1(x) * (-np.expm1(-x)))
    return (T / theta) ** 5 * np.sum(integrand) * X / n
```

```python tests
import numpy as np
check(abs(bloch_gruneisen(20.0, 1.0) / (20.0 / 4) - 1) < 1e-2, "high T: F -> T / (4 Theta), resistivity linear in T")
lo = bloch_gruneisen(0.02, 1.0)
check(abs(lo / 0.02 ** 5 - 124.43) < 0.1, f"low T: F -> 5! zeta(5) (T/Theta)^5 = 124.43 (T/Theta)^5 (got {lo / 0.02 ** 5:.2f})")
check(bloch_gruneisen(0.3, 1.0) < bloch_gruneisen(0.6, 1.0), "monotonic in T")
```

**Line by line.** At high $T$ the upper limit $\Theta/T$ is small and $x^5/[(e^x - 1)(1 - e^{-x})]\approx x^3$, so the integral is $\frac14(\Theta/T)^4$ and $F = T/4\Theta$. At low $T$ the upper limit is effectively infinite and the integral is $5!\,\zeta(5) = 124.43$. `expm1` keeps the denominator accurate for small $x$, and midpoints avoid $x = 0$. Fitting measured $\rho(T)$ with this function gives $\Theta_R$ (close to the Debye temperature) and the coupling strength $\lambda_{tr}$ from the high-temperature slope, $d\rho/dT = 2\pi\lambda_{tr}k_B/(\hbar\varepsilon_0\omega_p^2)$.
:::

## 24.4 The Boltzmann equation and ab initio mobilities

For band transport (long mean free paths), the linearised **Boltzmann transport equation** for the deviation $\partial_{\mathbf E}f_{n\mathbf k}$ of the occupation in a field $\mathbf E$ is

$$-e\mathbf v_{n\mathbf k}\cdot\mathbf E\,\frac{\partial f^0}{\partial\varepsilon} = \sum_{m\mathbf q}\big[W_{m\mathbf k+\mathbf q\to n\mathbf k}\,\delta f_{m\mathbf k+\mathbf q} - W_{n\mathbf k\to m\mathbf k+\mathbf q}\,\delta f_{n\mathbf k}\big],$$

with rates from Fermi's golden rule using $|g|^2$. The **self-energy relaxation-time approximation** (SERTA) keeps only the out-scattering term: $\delta f = -\tau_{n\mathbf k}e\mathbf v\cdot\mathbf E\,\partial f^0/\partial\varepsilon$ with $1/\tau = 2\,\mathrm{Im}\Sigma/\hbar$. The **iterative BTE** (IBTE) includes in-scattering; the difference matters (often 20–50 %) because SERTA ignores that forward scattering does not degrade the current. The conductivity is

$$\sigma_{\alpha\beta} = -\frac{2e^2}{V N_k}\sum_{n\mathbf k}v_{n\mathbf k}^\alpha\,\partial_{E_\beta}f_{n\mathbf k},\qquad\mu = \sigma/(ne).$$

Modern ab initio mobilities (Poncé, Margine and Giustino, *Rep. Prog. Phys.* 2020) reach 10–20 % accuracy for Si, GaAs and 2D materials when quadrupole corrections, spin–orbit coupling and GW-corrected effective masses are included. Below about 1 cm²/Vs, band transport fails: carriers form **polarons** and move by hopping (organic semiconductors; Module 30's master equations and Marcus theory).

:::exercise Boltzmann averages of a relaxation time
For a parabolic band in 3D with Maxwell–Boltzmann statistics, the mobility is $\mu = e\langle\langle\tau\rangle\rangle/m^*$ with the transport average

$$\langle\langle\tau\rangle\rangle = \frac{\int_0^\infty\tau(E)\,E^{3/2}e^{-E/k_BT}dE}{\int_0^\infty E^{3/2}e^{-E/k_BT}dE}.$$

Write `tau_average(tau, kT, n=200000)` that evaluates it numerically for a callable `tau(E)` (integrate on $[0, 40k_BT]$ with the midpoint rule). For acoustic deformation-potential scattering $\tau = \tau_0(E/k_BT)^{-1/2}$ the exact answer is $\frac{4}{3\sqrt\pi}\tau_0$; for ionised impurities (Brooks–Herring, without the logarithm) $\tau = \tau_0(E/k_BT)^{3/2}$ gives $\frac{\Gamma(4)}{\Gamma(5/2)}\tau_0 = \frac{8}{\sqrt\pi}\tau_0$.

```python starter
import numpy as np

def tau_average(tau, kT, n=200000):
    return 0.0
```

```python solution
import numpy as np

def tau_average(tau, kT, n=200000):
    Emax = 40 * kT
    E = (np.arange(n) + 0.5) * Emax / n
    w = E ** 1.5 * np.exp(-E / kT)
    return np.sum(tau(E) * w) / np.sum(w)
```

```python tests
import numpy as np
kT = 0.0259
ac = tau_average(lambda E: 1e-13 * (E / kT) ** -0.5, kT)
check(abs(ac / 1e-13 - 4 / (3 * np.sqrt(np.pi))) < 1e-3, f"acoustic phonons: <<tau>> = 0.752 tau0 (got {ac / 1e-13:.4f})")
ii = tau_average(lambda E: 1e-13 * (E / kT) ** 1.5, kT)
check(abs(ii / 1e-13 - 8 / np.sqrt(np.pi)) < 1e-3, f"ionised impurities: <<tau>> = 4.51 tau0 (got {ii / 1e-13:.4f})")
check(abs(tau_average(lambda E: 2e-14 + 0 * E, kT) - 2e-14) < 1e-20, "a constant tau averages to itself")
```

**Line by line.** The weight $E^{3/2}e^{-E/k_BT}$ combines the density of states ($\propto E^{1/2}$), the squared velocity ($\propto E$) and the derivative of the Maxwell–Boltzmann distribution. Scattering mechanisms differ in their energy dependence: phonon scattering grows with the density of final states ($\tau\propto E^{-1/2}$), while Coulomb scattering from ionised impurities weakens for fast electrons ($\tau\propto E^{3/2}$). This difference produces the characteristic $\mu\propto T^{-3/2}$ (phonons) and $\mu\propto T^{3/2}$ (impurities) of doped semiconductors. Combining rates with Matthiessen's rule must be done inside the average, $1/\tau = 1/\tau_{ph} + 1/\tau_{imp}$, not on the averaged mobilities.
:::

:::quiz multi
Which statements about electron–phonon transport are correct?
- [x] SERTA neglects in-scattering and therefore underestimates mobilities when forward scattering dominates
- [x] Polar materials need a separate treatment of the long-range Fröhlich coupling in Wannier interpolation
- [ ] The resistivity of a clean metal is linear in $T$ at all temperatures
- [x] Below about 1 cm²/Vs the band (Boltzmann) picture breaks down and polaron hopping takes over
> At $T\ll\Theta_D$ the phonon resistivity falls as $T^5$ (Bloch–Grüneisen), and only the residual impurity term remains at $T\to0$. The Ioffe–Regel criterion (mean free path ≥ lattice spacing) says Boltzmann transport needs mobilities above roughly 1 cm²/Vs at room temperature.
:::

## 24.5 Inelastic transport in junctions: NEGF with phonons

In a molecular junction an electron can emit a vibration while tunnelling. With a local (Holstein) coupling $M\,c^\dagger c(b + b^\dagger)$ of a level to a vibration of energy $\hbar\omega_0$, the lowest-order self-energies in the **self-consistent Born approximation** (SCBA) are

$$\Sigma_{ph}^<(E) = M^2\big[(N + 1)G^<(E + \hbar\omega_0) + NG^<(E - \hbar\omega_0)\big],\quad\Sigma_{ph}^>(E) = M^2\big[(N + 1)G^>(E - \hbar\omega_0) + NG^>(E + \hbar\omega_0)\big],$$

(the Hartree term, a static polaron shift, is absorbed into the level), with $N$ the vibration occupation. The retarded self-energy has $\mathrm{Im}\Sigma^r = -\frac12\big[i\Sigma^> + (-i\Sigma^<)\big]$ (both bracketed quantities are nonnegative rates) and $\mathrm{Re}\Sigma^r$ from a Kramers–Kronig (Hilbert) transform. The current through lead $L$ is the **Meir–Wingreen** expression (Module 09),

$$I_L = \frac{e}{h}\int dE\,\Gamma_L\big[f_L(E)A(E) - n(E)\big],\qquad n(E) = -iG^<(E) = |G^r|^2\big[\Gamma_Lf_L + \Gamma_Rf_R - i\Sigma_{ph}^<\big],$$

and SCBA conserves current, $I_L = -I_R$, because it is a conserving ($\Phi$-derivable) approximation.

**Inelastic electron tunnelling spectroscopy** (IETS; Stipe, Rezaei and Ho, *Science* 1998 for single molecules). When $e|V|$ exceeds $\hbar\omega_0$, a new inelastic channel opens: the conductance changes by a step, $d^2I/dV^2$ shows a peak (or dip) at $V = \hbar\omega_0/e$, and vibrational spectra of single molecules can be read off. The **sign** of the step depends on the transmission: for low transmission (off-resonant tunnelling) the inelastic channel adds current and the conductance rises; for transmission near 1 (resonant, or atomic chains such as Au), emission backscatters electrons and the conductance drops. The crossover is near $T = 1/2$ for a single level (Paulsson, Frederiksen and Brandbyge 2005; Egger and Gogolin 2008; Tal et al., PRL 2008). **Propensity rules** select which modes appear: modes that do not change the symmetry of the conducting channel dominate (Troisi and Ratner; Paulsson et al. 2008). Practical first-principles IETS uses the **lowest-order expansion** (LOE) around the elastic DFT+NEGF transmission (Inelastica).

**Heating.** Emitted vibrations accumulate if they cannot escape into the electrodes. The power dissipated in a junction is a fraction of $IV$, and the effective vibrational temperature can reach hundreds of kelvin at 1 V, limiting the stability of molecular and atomic-wire junctions; current-induced forces (non-conservative "waterwheel" forces; Dundas, McEniry and Todorov, 2009) can drive runaway modes. Thermal transport through junctions (Module 15) and the coupling of electron and phonon temperatures are active topics.

## Challenge questions

1. **Why $T^5$?** Give the counting argument for the low-temperature Bloch–Grüneisen law.

:::answer Answer
Start from $\rho\propto\int_0^\infty\frac{d\omega}{\omega}\,\alpha_{tr}^2F(\omega)\,\frac{\beta\hbar\omega}{4\sinh^2(\beta\hbar\omega/2)}$, whose thermal factor counts the phonons available to absorb or emit. Below the Debye frequency $\alpha_{tr}^2F\propto\omega^4$, with $\omega = c_sq$: one power from the phase space of momentum transfers connecting two points of the Fermi surface ($\propto q\,dq$), one from $|g|^2\propto q$ for acoustic phonons, and two from the small-angle factor $1 - \cos\theta\propto q^2$. Substituting $x = \beta\hbar\omega$ turns the integral into $T^5\int x^4\frac{x}{4\sinh^2(x/2)}\frac{dx}{x}$, a pure number times $T^5$ once the upper limit $\Theta_D/T\to\infty$. In words: few phonons ($\propto T^3$), weakly coupled, and each deflecting the electron by only a small angle, which degrades the current inefficiently ($\propto T^2$).
:::

2. **Zero-point renormalisation.** Diamond's band gap is reduced by about 0.33 eV by electron–phonon coupling even at $T = 0$. Why can't $T = 0$ make the coupling vanish?

:::answer Answer
The atoms are quantum particles with zero-point motion: $\langle u^2\rangle = \hbar/2M\omega\neq0$ even with no phonons excited. Electrons feel this motion through the $N + 1$ (spontaneous emission) term of the Fan–Migdal self-energy and through the Debye–Waller term, both nonzero at $N = 0$. Light atoms (C, N, O, H) have large zero-point amplitudes, so the renormalisation is large; heavy-atom materials have tens of meV. Calculations of band gaps that ignore it are therefore compared with experiment incorrectly at the 0.1–0.5 eV level for light-element materials.
:::

3. **Conserving approximations.** Why does dropping the real part of $\Sigma_{ph}^r$ in an SCBA calculation still conserve current, but dropping the self-consistency does not in general?

:::answer Answer
Current conservation $I_L + I_R = 0$ requires $\int dE\,[\Sigma_{ph}^<G^> - \Sigma_{ph}^>G^<] = 0$: the phonon self-energy must neither create nor destroy electrons. With $\Sigma^\lessgtr$ built from the *same* $G^\lessgtr$ that appears in the current, the integral vanishes by the symmetry of the emission and absorption terms (shift $E\to E + \hbar\omega_0$). That holds whether or not $\mathrm{Re}\Sigma^r$ is kept (it only shifts the spectral function consistently). If $\Sigma$ is built from the bare $G_0$ (first Born approximation) and the current from the dressed $G$, the two no longer match and current leaks; the error is of order $M^4$. The lowest-order expansion avoids this by expanding the current itself consistently to order $M^2$.
:::

## Plan your project: inelastic tunnelling spectroscopy from SCBA

You will compute the current through a single level coupled to two wide-band leads ($\Gamma_L = \Gamma_R = 0.1$ eV) and to one vibration ($\hbar\omega_0 = 0.1$ eV, $M = 0.08$ eV, $N = 0$), in the SCBA, and extract the change of the differential conductance at the vibration threshold for an off-resonant level ($\varepsilon_0 = 1$ eV) and a resonant one ($\varepsilon_0 = 0$).

**What to build.**

1. A uniform energy grid ($-3$ to 3 eV, 6000 points) so that $\hbar\omega_0$ is an integer number of steps; Fermi functions at $k_BT = 5$ meV with $\mu_{L,R} = \pm V/2$.
2. The SCBA loop for $-i\Sigma^<$ and $i\Sigma^>$ (nonnegative functions), the imaginary part of $\Sigma^r$, and the real part by a Hilbert transform (FFT on a doubled grid).
3. Current from Meir–Wingreen through each lead; check $I_L + I_R = 0$.
4. $dI/dV$ for biases 0–0.2 V with and without phonons, and the relative change $[G_{M} - G_0]/G_0$ below and above $eV = \hbar\omega_0$.

**Plan before you code.** Which shift of the grid implements $E + \hbar\omega_0$? Why must $\mathrm{Re}\Sigma^r$ be computed from $\mathrm{Im}\Sigma^r$? Which sign do you expect for each case?

**Milestones.** (1) Elastic current. (2) SCBA convergence and current conservation. (3) Conductance with and without phonons. (4) The two signs.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def hilbert_real(im, dE):
    """Real part of a retarded function from its imaginary part (Kramers-Kronig, via FFT on a doubled grid)."""
    n = len(im); F = np.fft.fft(np.concatenate([im, np.zeros(n)]))
    h = np.zeros(2 * n); h[0] = h[n] = 1; h[1:n] = 2
    return -np.fft.ifft(F * h).imag[:n]

def shift(x, d):                       # x(E - d dE), zero outside the grid
    y = np.zeros_like(x)
    if d > 0: y[d:] = x[:-d]
    elif d < 0: y[:d] = x[-d:]
    else: y = x.copy()
    return y

def scba_current(V, M, eps0, w0=0.1, gL=0.1, gR=0.1, kT=0.005, Nph=0.0, nE=6000, Emax=3.0):
    E = np.linspace(-Emax, Emax, nE); dE = E[1] - E[0]; s = int(round(w0 / dE))
    fL = 1 / (np.exp((E - V / 2) / kT) + 1); fR = 1 / (np.exp((E + V / 2) / kT) + 1)
    Sl = np.zeros(nE); Sg = np.zeros(nE); Sr = np.zeros(nE, dtype=complex)
    for it in range(300):
        Gr = 1 / (E - eps0 + 0.5j * (gL + gR) - Sr)
        A2 = abs(Gr) ** 2
        nl = A2 * (gL * fL + gR * fR + Sl)                     # -i G^<: electron occupation spectrum
        ng = A2 * (gL * (1 - fL) + gR * (1 - fR) + Sg)         # i G^>: hole spectrum
        Sl_new = M ** 2 * ((Nph + 1) * shift(nl, -s) + Nph * shift(nl, s))   # emission from E + w0, absorption from E - w0
        Sg_new = M ** 2 * ((Nph + 1) * shift(ng, s) + Nph * shift(ng, -s))
        im = -0.5 * (Sl_new + Sg_new)
        Sr_new = hilbert_real(im, dE) + 1j * im
        change = np.max(abs(Sr_new - Sr))
        Sr = 0.5 * (Sr + Sr_new); Sl = 0.5 * (Sl + Sl_new); Sg = 0.5 * (Sg + Sg_new)
        if change < 1e-9:
            break
    Gr = 1 / (E - eps0 + 0.5j * (gL + gR) - Sr)
    A = -2 * Gr.imag; nl = abs(Gr) ** 2 * (gL * fL + gR * fR + Sl)
    IL = np.sum(gL * (fL * A - nl)) * dE / (2 * np.pi)
    IR = np.sum(gR * (fR * A - nl)) * dE / (2 * np.pi)
    return IL, IR

print("current conservation at V = 0.2, eps0 = 0:", "I_L + I_R = %.1e" % sum(scba_current(0.2, 0.08, 0.0)))
Vs = np.arange(0, 0.2001, 0.0025)
for eps0, name in ((1.0, "off-resonant (eps0 = 1 eV)"), (0.0, "resonant (eps0 = 0)")):
    G = {}
    for M in (0.0, 0.08):
        I = np.array([scba_current(V, M, eps0)[0] for V in Vs])
        G[M] = np.gradient(I, Vs)
    d = (G[0.08] - G[0.0]) / G[0.0]
    j = lambda V: int(round(V / 0.0025))
    print(f"{name}: T(E_F) = {2 * np.pi * G[0.0][1]:.3f};"
          f" phonon-induced dG/G below threshold (0.05 V) {100 * d[j(0.05)]:+.2f}%, above (0.15 V) {100 * d[j(0.15)]:+.2f}%")
```

**Grid and shifts.** With 6000 points on $[-3, 3]$ eV the step is 1 meV, so $\hbar\omega_0$ is exactly 100 steps and $G^<(E + \hbar\omega_0)$ is an index shift. Energies outside the grid contribute nothing, which is safe because the spectral weight there is negligible.

**SCBA.** The lesser and greater self-energies are built from the current Green's functions: an electron at $E$ appears by emitting a phonon from $E + \hbar\omega_0$ ($N + 1$) or absorbing one from $E - \hbar\omega_0$ ($N$). The retarded self-energy's imaginary part is half the total rate, and its real part follows by Kramers–Kronig, computed with an FFT Hilbert transform on a zero-padded grid. Damped iteration converges in a few dozen cycles.

**Conservation.** $I_L + I_R$ vanishes to machine precision: SCBA is conserving. (Currents are in units of $e/\hbar$ times energy, so $2\pi\,dI/dV$ is the zero-bias transmission: about 0.01 off resonance and 0.99 on resonance.)

**IETS.** For the off-resonant level the vibration increases the conductance by about 1.1 % below threshold (elastic renormalisation of the level) and about 1.8 % above it: a step **up** of roughly 0.7 % at $eV = \hbar\omega_0$, the standard IETS signature of a molecule in the tunnelling regime. For the resonant level the conductance drops by about 4 % below and about 18 % above threshold: a step **down**, because once emission is allowed, electrons that would have been transmitted with near-unit probability lose energy and are partly backscattered. Measuring the sign of the IETS step therefore tells you whether a junction conducts off- or on-resonance.
:::

## The research frontier

- **Polarons from first principles**: ab initio polaron equations (Sio, Verdi, Poncé and Giustino, PRL 2019), cumulant expansions for satellites and strong coupling, and polaron mobilities in halide perovskites and oxides.
- **Beyond Boltzmann**: transport in the crossover between band and hopping regimes (transient localisation in organic semiconductors; Fratini and Ciuchi), and phonon-limited transport in strongly correlated metals.
- **Nonequilibrium phonons in devices**: hot phonons in transistors, current-induced forces and heating in atomic-scale junctions; coupled electron–phonon Boltzmann and NEGF (coupled e–ph NEGF solvers).
- **Phonon angular momentum and chiral phonons**: their coupling to spin and orbital angular momentum, the phonon Hall effect and phonon-mediated spin–orbit torques.

**Read next.** Giustino, "Electron–phonon interactions from first principles", *Rev. Mod. Phys.* 89, 015003 (2017). Poncé, Margine, Verdi and Giustino, "EPW", *Comput. Phys. Commun.* 209, 116 (2016). Frederiksen, Paulsson, Brandbyge and Jauho, "Inelastic transport theory from first principles", *PRB* 75, 205413 (2007). Galperin, Ratner and Nitzan, "Molecular transport junctions: vibrational effects", *J. Phys.: Condens. Matter* 19, 103201 (2007).
