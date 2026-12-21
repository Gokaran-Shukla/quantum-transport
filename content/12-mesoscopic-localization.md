---
title: "Interference, Weak Localisation and Anderson Localisation"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 9 h
summary: What phase coherence does to a disordered conductor. The Aharonov–Bohm effect and its h/e and h/2e oscillations; coherent backscattering and weak localisation, with the Hikami–Larkin–Nagaoka magnetoconductance and weak antilocalisation from spin–orbit coupling; universal conductance fluctuations; the Thouless energy and conductance; Anderson localisation in one, two and three dimensions; the scaling theory and the β function; the mobility edge and the metal–insulator transition; and a glimpse of many-body localisation. Project - an Aharonov–Bohm ring on a lattice, from sample-specific h/e oscillations to the ensemble-averaged h/2e Altshuler–Aronov–Spivak oscillations.
---

Disorder in a classical conductor only adds resistance. In a phase-coherent conductor it does more: the waves scattered along different paths interfere. Interference makes the conductance of each sample a unique "fingerprint" of its impurity configuration, gives a universal quantum correction to the average conductance, and, when strong enough, stops diffusion altogether. This module covers the mesoscopic physics of disordered conductors, from the Aharonov–Bohm effect to Anderson localisation.

## 12.1 The Aharonov–Bohm effect

An electron going around a ring that encloses a magnetic flux $\Phi$ picks up a phase $2\pi\Phi/\Phi_0$ ($\Phi_0 = h/e$) even if the field vanishes on its path (Aharonov and Bohm, 1959). In a two-arm ring, the amplitudes of the two arms interfere:

$$T\propto|t_1 + t_2e^{2\pi i\Phi/\Phi_0}|^2 = |t_1|^2 + |t_2|^2 + 2|t_1t_2|\cos\Big(2\pi\frac{\Phi}{\Phi_0} + \delta\Big),$$

so the conductance oscillates with period $h/e$ in flux. In a mesoscopic metal ring the phase $\delta$ depends on the disorder in the arms: each ring, and each energy, has its own $\delta$. Averaging over many rings (or over energies within $k_BT$) washes the $h/e$ oscillation out. A second contribution survives: pairs of **time-reversed paths** that go once around the ring in opposite directions and return to the starting point. Their phase difference is $2\times2\pi\Phi/\Phi_0$, independent of the disorder, so they give oscillations of period $h/2e$ that survive averaging (Altshuler, Aronov and Spivak, 1981; observed by Sharvin and Sharvin in Mg cylinders, 1981). Long Au rings showed both: $h/e$ in single rings (Webb et al., 1985) and $h/2e$ in arrays.

:::quiz single
Why does the $h/2e$ oscillation survive ensemble averaging while the $h/e$ oscillation does not?
- [ ] Because $h/2e$ involves Cooper pairs
- [x] Because it comes from a path and its time-reverse, whose disorder phases are identical and cancel
- [ ] Because it is a classical effect
- [ ] Because the $h/e$ oscillation is forbidden by symmetry
> A path and its time-reverse visit the same impurities in reverse order and accumulate the same scattering phase. Their interference therefore depends only on the flux (they enclose it with opposite orientation, giving a difference of $2\cdot2\pi\Phi/\Phi_0$), not on the configuration. In superconductors the $h/2e$ period (Little–Parks) has a different origin: the charge $2e$ of Cooper pairs.
:::

## 12.2 Weak localisation

The same time-reversed paths matter without a ring. The probability for a diffusing electron to return to its starting point is

$$P = \Big|\sum_pA_p\Big|^2 = \sum_p|A_p|^2 + \sum_{p\neq p'}A_pA_{p'}^*.$$

The cross terms average to zero for unrelated paths, but each closed loop $p$ has a time-reversed partner $\bar p$ with exactly the same amplitude, so the return probability is **doubled** relative to the classical value: **coherent backscattering**. Enhanced return means reduced transmission, and the conductivity acquires a negative correction, **weak localisation**. In 2D,

$$\delta\sigma = -\frac{e^2}{\pi h}\ln\frac{\ell_\varphi}{\ell}\quad(\text{spin degenerate, }\times2\text{ for spin}),$$

growing logarithmically as temperature falls and $\ell_\varphi$ grows. A magnetic field gives the two partners a relative phase $2\cdot2\pi BA/\Phi_0$ for a loop of area $A$, destroying the cancellation for loops larger than $\ell_B^2$: the resistance **decreases** in a field (negative magnetoresistance). The Hikami–Larkin–Nagaoka formula,

$$\Delta\sigma(B) = \frac{e^2}{\pi h}\Big[\psi\Big(\frac12 + \frac{B_\varphi}{B}\Big) - \ln\frac{B_\varphi}{B}\Big],\qquad B_\varphi = \frac{\hbar}{4e\ell_\varphi^2},$$

fits measured magnetoconductance and is the standard way to extract $\ell_\varphi$ and its temperature dependence ($\ell_\varphi\propto T^{-p/2}$, with $p = 1$ for electron–electron dephasing in 2D).

**Spin–orbit coupling** rotates the spin along a path; for a path and its time-reverse the rotations are inverse, and for strong spin–orbit coupling the backscattering interference becomes destructive (Berry phase $\pi$ for spin $\frac12$). The correction changes sign: **weak antilocalisation**, a positive magnetoresistance at low field. It is the signature of heavy-metal films, topological-insulator surfaces and graphene (where the sublattice pseudospin plays the role of spin).

:::widget weakloc
:::

:::quiz multi
A 2D film shows a sharp conductance minimum at $B = 0$ (conductance increases in both field directions), whose width grows as the temperature rises. Which conclusions are justified?
- [x] Weak localisation without strong spin–orbit coupling
- [x] The phase-coherence length shortens with increasing temperature
- [ ] The film is a topological insulator
- [ ] The effect is classical
> A minimum of $\sigma$ at $B = 0$ that is lifted by a field is weak localisation; antilocalisation would give a maximum. The width scales as $B_\varphi\propto1/\ell_\varphi^2$, so a widening cusp means a shorter $\ell_\varphi$ at higher temperature. The effect is purely quantum: it needs interference of time-reversed paths.
:::

## 12.3 Universal conductance fluctuations and the Thouless energy

Change the magnetic field, the Fermi energy or the impurity configuration of a coherent sample and its conductance fluctuates reproducibly, with an rms amplitude

$$\delta G_{rms}\approx\frac{e^2}{h}\quad\text{(UCF; Lee and Stone, 1985; Altshuler, 1985)},$$

independent of the sample's size and average conductance, as long as $L < \ell_\varphi, L_T$. Two energy scales organise this physics:

- the **Thouless energy** $E_{Th} = \hbar D/L^2$, the inverse time to diffuse across the sample. Energies differing by more than $E_{Th}$ see uncorrelated interference patterns; a field change of about $\Phi_0/L^2$ does the same.
- the **mean level spacing** $\Delta = 1/(\nu L^d)$ of the isolated sample.

Their ratio is the **Thouless conductance**, $g = E_{Th}/\Delta$, which equals the conductance in units of $e^2/h$ (up to a factor of order 1): a sample conducts well ($g\gg1$) when its levels are broadened by the escape rate more than they are spaced. Larger samples at finite temperature average over $(L/L_T)^d$ independent coherent boxes, and the fluctuations shrink as their square root.

## 12.4 Anderson localisation

Anderson (1958) showed that strong enough disorder stops diffusion: the eigenstates become exponentially localised, $|\psi(\mathbf r)|\sim e^{-|\mathbf r - \mathbf r_0|/\xi}$, and the zero-temperature conductivity vanishes. The **Anderson model** is a tight-binding lattice with random on-site energies uniformly distributed in $[-W/2, W/2]$.

- **1D**: every state is localised for any disorder, with $\xi\approx2\ell$ (for weak disorder, $\xi\approx96t^2(1 - E^2/4t^2)/W^2$ on a chain). The transmission decays as $\langle\ln T\rangle = -2L/\xi$, with log-normal statistics.
- **Quasi-1D wires** with $M$ channels: $\xi\approx M\ell$ (Thouless, 1977); a wire is diffusive for $\ell < L < M\ell$ and localised beyond.
- **2D**: all states are localised for any disorder (without spin–orbit coupling or magnetic field), but with $\xi\approx\ell\exp(\pi k_F\ell/2)$, which is astronomically large in clean samples.
- **3D**: a genuine **metal–insulator transition**. States at the band centre become localised at $W_c\approx16.5t$ on a cubic lattice; for $W < W_c$ a **mobility edge** $E_c$ separates localised band-tail states from extended ones.

**Transfer matrices and the Lyapunov exponent.** In 1D, the Schrödinger equation $\psi_{n+1} = (E - \varepsilon_n)\psi_n/t - \psi_{n-1}$ is a product of random $2\times2$ transfer matrices. By the Furstenberg theorem, their product grows exponentially with a rate $\gamma = 1/\xi$, the **Lyapunov exponent**, which is self-averaging. Computing it for long strips and extrapolating in width (the MacKinnon–Kramer method) is how $W_c$ and the critical exponent $\nu\approx1.57$ of the 3D Anderson transition were determined.

:::widget localization
:::

:::exercise Localisation length from the Lyapunov exponent
For a 1D Anderson chain with hopping $t = 1$, write `lyapunov(E, W, N=200000, seed=0)` that iterates $\psi_{n+1} = (E - \varepsilon_n)\psi_n - \psi_{n-1}$ with random $\varepsilon_n\in[-W/2, W/2]$, renormalising every step to avoid overflow, and returns $\gamma = \frac1N\sum_n\ln|\psi_{n+1}/\psi_n|$, so that $\xi = 1/\gamma$. Compare with the perturbative result $\gamma\approx W^2/[96(1 - E^2/4)]$.

```python starter
import numpy as np

def lyapunov(E, W, N=200000, seed=0):
    return 0.0
```

```python solution
import numpy as np

def lyapunov(E, W, N=200000, seed=0):
    rng = np.random.default_rng(seed)
    eps = rng.uniform(-W / 2, W / 2, N)
    psi_prev, psi = 0.0, 1.0
    total = 0.0
    for n in range(N):
        nxt = (E - eps[n]) * psi - psi_prev
        r = abs(nxt) + 1e-300
        total += np.log(r / abs(psi)) if psi != 0 else 0.0
        psi_prev, psi = psi / r, nxt / r        # renormalise both so |psi| = 1
    return total / N
```

```python tests
import numpy as np
for E, W in ((0.0, 1.0), (1.0, 0.8), (0.5, 1.5)):
    g = lyapunov(E, W)
    g0 = W ** 2 / (96 * (1 - E ** 2 / 4))
    check(abs(g - g0) / g0 < 0.15, f"E = {E}, W = {W}: gamma = {g:.5f} close to perturbation theory {g0:.5f}")
check(lyapunov(0.0, 3.0) > lyapunov(0.0, 1.0), "stronger disorder, shorter localisation length")
check(lyapunov(0.0, 0.0, N=1000) < 1e-3, "no disorder: no localisation")
```

**Line by line.** The recursion is the tight-binding Schrödinger equation solved as an initial-value problem. Its solution grows like $e^{\gamma n}$ for almost every disorder sequence, so we accumulate $\ln|\psi_{n+1}/\psi_n|$ and rescale both stored values by the same factor at every step (the ratio is unchanged, so the growth is still measured correctly). For weak disorder the result agrees with $W^2/96(1 - E^2/4)$ within statistical and higher-order corrections, except near the band centre, where a known anomaly (Kappus–Wegner) changes the prefactor by a few per cent. The transmission of a chain of length $L$ is then typically $e^{-2\gamma L}$.
:::

## 12.5 The scaling theory of localisation

Abrahams, Anderson, Licciardello and Ramakrishnan (1979) proposed that the dimensionless conductance $g(L) = G/(e^2/h)$ is the only parameter that controls how conductance changes with sample size:

$$\beta(g) = \frac{d\ln g}{d\ln L}.$$

- For large $g$ (good metal), Ohm's law $G = \sigma L^{d-2}$ gives $\beta = d - 2$, with a weak-localisation correction $\beta\approx d - 2 - \frac{a}{g}$.
- For small $g$ (insulator), $g\sim e^{-L/\xi}$ gives $\beta = \ln g\to-\infty$.

If $\beta(g)$ is continuous and monotonic, then in $d = 1$ and $d = 2$ it is negative everywhere: every sample flows to the insulator as $L$ grows ("there is no true metal in 2D", within this theory). In $d = 3$, $\beta$ crosses zero at a critical $g_c$: an unstable fixed point, the Anderson transition. Spin–orbit coupling changes the sign of the weak-localisation term in 2D (symplectic class), allowing a 2D metal–insulator transition, and the Wigner–Dyson symmetry classes (orthogonal, unitary, symplectic), with the additional chiral and Bogoliubov classes of the "tenfold way", organise localisation and topology together.

:::quiz multi
Which statements follow from the one-parameter scaling theory?
- [x] A 2D sample without spin–orbit coupling is ultimately an insulator at $T = 0$, however clean
- [x] In 3D there is a critical conductance separating metals and insulators
- [ ] A 1D wire is a metal if its disorder is weak enough
- [x] The temperature dependence of the conductivity tells you which side of the transition a sample is on
> $\beta < 0$ in 1D and 2D means $g$ decreases with $L$ until it is localised; in 2D the length scale can be enormous. In 3D, $\beta(g_c) = 0$. At finite temperature, the effective sample size is $\min(L, \ell_\varphi, L_T)$, which grows as $T$ falls: a metal's conductance saturates or rises while an insulator's falls toward zero.
:::

## 12.6 Many-body localisation

Does localisation survive interactions? In isolated systems at finite energy density, strong disorder in interacting 1D chains appears to produce a **many-body localised** phase in which the system fails to thermalise, retains memory of its initial state, and has an emergent set of local conserved quantities (Basko, Aleiner and Altshuler, 2006; Pal and Huse, 2010). Its stability in the thermodynamic limit has been challenged (avalanche instabilities; Šuntajs et al., 2020) and is an open problem. Cold-atom and superconducting-qubit experiments observe long-lived non-ergodic dynamics. For transport, the practical lesson is that coupling to phonons (a bath) always restores conduction at finite temperature, by hopping between localised states: **variable-range hopping**, $\sigma\propto\exp[-(T_0/T)^{1/(d+1)}]$ (Mott, 1969).

## Challenge questions

1. **Weak-localisation correction in 2D.** The relative correction is roughly the quantum return probability, $\delta\sigma/\sigma\approx-\int_\tau^{\tau_\varphi}\frac{\lambda_F^{d-1}v_F\,dt}{(Dt)^{d/2}}$. Show that this gives a logarithm in 2D whose coefficient, in $\delta\sigma$, does not depend on the disorder.

:::answer Answer
The classical probability density of returning to within a tube of cross-section $\lambda_F$ (in 2D, a strip of width $\lambda_F$ along a path of length $v_Fdt$) at time $t$ is about $\frac{\lambda_Fv_Fdt}{(4\pi Dt)}$ for diffusion in 2D. Integrating from the elastic time $\tau$ (shorter loops are ballistic) to the dephasing time $\tau_\varphi$ (longer loops lose coherence) gives $\frac{\lambda_Fv_F}{4\pi D}\ln\frac{\tau_\varphi}{\tau}$. With $D = v_F\ell/2$ and $\sigma = e^2\nu D$, $\delta\sigma\propto-\frac{e^2}{h}\ln\frac{\tau_\varphi}{\tau} = -\frac{e^2}{h}\cdot2\ln\frac{\ell_\varphi}{\ell}$, a universal coefficient of order $e^2/h$ independent of the disorder.
:::

2. **Thouless conductance.** Show that $E_{Th}/\Delta = \frac{\hbar D}{L^2}\nu L^d = \frac{h}{e^2}\cdot\frac{G}{2\pi}$ for a $d$-dimensional cube, using $G = \sigma L^{d-2}$ and $\sigma = e^2\nu D$.

:::answer Answer
$\frac{E_{Th}}{\Delta} = \frac{\hbar D}{L^2}\cdot\nu L^d = \hbar\nu DL^{d-2}$. Ohm's law with the Einstein relation gives $G = e^2\nu DL^{d-2}$, so $\frac{E_{Th}}{\Delta} = \frac{\hbar G}{e^2} = \frac{1}{2\pi}\frac{G}{e^2/h}$. Up to the factor $2\pi$ (and spin), the conductance in units of $e^2/h$ counts how many levels lie within the Thouless energy.
:::

3. **Why does magnetic field help conduction in weak localisation but not in strong localisation?** Discuss.

:::answer Answer
In the weakly localised regime the field only removes the extra backscattering from time-reversed loops, raising $\sigma$ by a universal amount. Deep in the localised regime, transport is by hopping or tunnelling between localised states, and the field can shrink the wavefunctions (orbital contraction) and reduce overlaps, giving a large positive magnetoresistance. In between, the field also changes the symmetry class (orthogonal to unitary), which increases $\xi$ by a factor of 2 in quasi-1D: a field can delocalise a marginally localised wire.
:::

## Plan your project: Aharonov–Bohm oscillations from h/e to h/2e

You will simulate an Aharonov–Bohm ring on a lattice, compute its transmission versus flux for single disorder realisations (sample-specific $h/e$ oscillations) and averaged over disorder and energy (where the $h/2e$ harmonic of time-reversed paths becomes prominent), and analyse the harmonics by Fourier transform.

**What to build.**

1. A 1D ring of $N = 24$ sites with leads attached at sites 0 and $N/2$ (coupling $t_c = 0.7$), the flux distributed as a phase $e^{2\pi i\phi/N}$ on every bond, and on-site disorder in $[-1, 1]$.
2. $T(\phi)$ for $\phi\in[0, 2]$ flux quanta for single samples, and the Fourier amplitudes of the $h/e$ and $h/2e$ harmonics.
3. The average over 200 samples and random energies in $[-1.5, 1.5]$, and the same harmonic analysis.
4. A check of Onsager's symmetry $T(\phi) = T(-\phi)$.

**Plan before you code.** Why is the period in $\phi$ exactly 1 for a single sample? Why does averaging over energy act like averaging over samples? What does Onsager symmetry imply for the phase of the $h/e$ oscillation in a two-terminal ring?

**Milestones.** (1) Ring Hamiltonian and $T(\phi)$. (2) Fourier harmonics of single samples. (3) Ensemble average. (4) Symmetry check.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import caroli, surface_g_1d

N, tc = 24, 0.7

def ring_T(E, phi, eps):
    H = np.zeros((N, N), complex)
    ph = np.exp(2j * np.pi * phi / N)                 # Peierls phase per bond; total flux phi * h/e
    for i in range(N):
        j = (i + 1) % N
        H[i, j], H[j, i] = -ph, -np.conj(ph)
    H += np.diag(eps)
    g = surface_g_1d(E)
    sL = np.zeros((N, N), complex); sL[0, 0] = tc * tc * g
    sR = np.zeros((N, N), complex); sR[N // 2, N // 2] = tc * tc * g
    return caroli(H, E, sL, sR)

phis = np.linspace(0, 2, 80, endpoint=False)          # two flux quanta, uniform for the FFT
def harmonics(T):
    F = np.abs(np.fft.rfft(T - T.mean())) / len(T) * 2
    return F[2], F[4]                                  # period 1 (h/e) and period 1/2 (h/2e) over a window of 2

rng = np.random.default_rng(0)
print("single samples: amplitude of h/e and h/2e harmonics")
for s in range(4):
    eps, E = rng.uniform(-1, 1, N), rng.uniform(-1.5, 1.5)
    T = np.array([ring_T(E, p, eps) for p in phis])
    he, h2e = harmonics(T)
    sym = max(abs(ring_T(E, p, eps) - ring_T(E, -p, eps)) for p in (0.13, 0.37))
    print(f"  sample {s}: h/e {he:.3f}  h/2e {h2e:.3f}   |T(phi) - T(-phi)| = {sym:.1e}")

avg = np.zeros_like(phis)
S = 200
for s in range(S):
    eps, E = rng.uniform(-1, 1, N), rng.uniform(-1.5, 1.5)
    avg += np.array([ring_T(E, p, eps) for p in phis])
avg /= S
he, h2e = harmonics(avg)
print(f"average over {S} samples and energies: h/e {he:.4f}  h/2e {h2e:.4f}  (ratio h/2e : h/e = {h2e / he:.2f})")
```

**Ring and flux.** Spreading the Peierls phase evenly over the $N$ bonds puts total phase $2\pi\phi$ around the ring; any other distribution with the same total differs by a gauge transformation. The leads couple with $t_c = 0.7$ (slightly weaker than the ring's hopping) to two opposite sites, making the two arms equal in length.

**Harmonics.** Over a window of two flux quanta, Fourier component 2 has period 1 ($h/e$) and component 4 has period $\frac12$ ($h/2e$); the factor $2/N$ converts the FFT coefficient to an oscillation amplitude.

**Onsager symmetry.** For a two-terminal measurement $T(\phi) = T(-\phi)$, here to $10^{-9}$ (the residual comes from the small broadening $\eta$). Hence each sample's $h/e$ oscillation is a cosine with phase 0 or $\pi$ only ("phase rigidity"), not an arbitrary phase.

**Results.** Single samples are dominated by the $h/e$ harmonic, with amplitudes from 0.03 to 0.47 that change from sample to sample: the mesoscopic fingerprint. After averaging over 200 samples and energies, the $h/e$ amplitude falls to 0.024, an order of magnitude below its typical single-sample value, while the $h/2e$ harmonic of time-reversed paths survives at a comparable level (0.022): the ratio $h/2e : h/e$ grows from about 0.3 in single samples to about 1. The $h/e$ part is not eliminated, because of phase rigidity: the signs of the single-sample cosines are not uniformly random in a two-terminal ring with single-channel arms. In multichannel diffusive rings, and in arrays of many rings measured together, the $h/e$ component averages away much more completely while the $h/2e$ Altshuler–Aronov–Spivak oscillation survives, as in the experiments of Sharvin and Sharvin and of Umbach, Webb and co-workers. Increasing $S$ shows the $h/e$ residual shrinking slowly, roughly as $1/\sqrt S$ on top of a phase-rigidity offset.
:::

## The research frontier

- **Anderson localisation of light, sound and matter waves**: direct imaging of localised Bose–Einstein condensates in disordered potentials (Billy et al. and Roati et al., *Nature* 2008), and of localised photons in disordered photonic lattices.
- **Critical states and multifractality**: wavefunctions at the Anderson transition are multifractal; scanning-tunnelling spectroscopy of dilute magnetic semiconductors near their metal–insulator transition has imaged this (Richardella et al., *Science* 2010).
- **Localisation and topology**: the plateau transitions of the quantum Hall effect are Anderson transitions with $\nu\approx2.6$; whether the Chalker–Coddington network model and real samples share the same exponent is debated.

**Read next.** Akkermans and Montambaux, *Mesoscopic Physics of Electrons and Photons* (Cambridge, 2007). Lee and Ramakrishnan, "Disordered electronic systems", *Rev. Mod. Phys.* 57, 287 (1985). Evers and Mirlin, "Anderson transitions", *Rev. Mod. Phys.* 80, 1355 (2008). Webb, Washburn, Umbach and Laibowitz, *PRL* 54, 2696 (1985).
