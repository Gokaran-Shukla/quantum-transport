---
title: "Linear Response and the Kubo Formula"
part: Part I · Foundations
focus: ★★★ Core
time: 8 h
summary: Transport as the response of an equilibrium system to a small field. Linear response and the retarded correlation function; the Kubo formula for the conductivity; the Kubo–Greenwood formula for non-interacting electrons and its disorder average; the Drude weight and the optical conductivity; sum rules; the fluctuation–dissipation theorem and Johnson–Nyquist noise; the Einstein relation; the Kubo–Středa and TKNN formulas for the Hall conductivity; and when Kubo and Landauer agree. Project - Kubo–Greenwood conductivity of the 2D Anderson model, compared with Boltzmann theory and the Landauer formula.
---

The Landauer formula (Modules 01, 06) views conductance as transmission between reservoirs. The other great framework is **linear response**: apply a weak field to a system in thermal equilibrium and compute the induced current to first order. The result, the **Kubo formula** (1957), expresses a transport coefficient as an equilibrium correlation function. It is the starting point for bulk conductivities, optical spectra, the Hall effect and its topological quantisation, and for transport in strongly correlated materials, where no scattering picture exists (Module 33). This module derives it, specialises it to non-interacting electrons, and connects it to Landauer.

## 5.1 Linear response theory

Let $\hat H_0$ be the unperturbed Hamiltonian, with equilibrium density matrix $\hat\rho_0 = e^{-\beta\hat H_0}/Z$, and switch on a perturbation $\hat H'(t) = -\hat B\,F(t)$ coupling an operator $\hat B$ to a classical field $F(t)$. To first order in $F$, the change in the expectation value of an operator $\hat A$ is

$$\delta\langle\hat A\rangle(t) = \int_{-\infty}^\infty dt'\,\chi_{AB}(t - t')\,F(t'),\qquad \chi_{AB}(t) = \frac{i}{\hbar}\theta(t)\big\langle[\hat A_I(t), \hat B_I(0)]\big\rangle_0,$$

with operators in the interaction picture, $\hat A_I(t) = e^{i\hat H_0t/\hbar}\hat Ae^{-i\hat H_0t/\hbar}$. The **retarded response function** $\chi_{AB}$ depends only on equilibrium properties, and the step function $\theta(t)$ enforces causality. In frequency space, $\delta\langle\hat A\rangle(\omega) = \chi_{AB}(\omega)F(\omega)$, and causality makes $\chi(\omega)$ analytic in the upper half plane, which gives the **Kramers–Kronig relations** between its real and imaginary parts.

**Derivation sketch.** In the interaction picture the density matrix evolves as $\hat\rho_I(t) = \hat\rho_0 - \frac{i}{\hbar}\int_{-\infty}^tdt'[\hat H'_I(t'), \hat\rho_0] + O(F^2)$. Then $\delta\langle\hat A\rangle = \mathrm{Tr}[\hat A_I(t)(\hat\rho_I(t) - \hat\rho_0)]$, and cyclic permutation under the trace gives the commutator $\langle[\hat A_I(t), \hat B_I(t')]\rangle_0$.

:::quiz single
Why is the response function retarded (proportional to $\theta(t - t')$)?
- [ ] Because the Hamiltonian is time independent
- [x] Because the system cannot respond before the field is applied: causality
- [ ] Because the commutator vanishes for $t < t'$
- [ ] It is an approximation valid only at low frequencies
> The integral over the perturbation runs only up to the present time $t$, so fields at later times $t' > t$ cannot contribute. The commutator itself is nonzero for both orders of time; the step function is put in by causality. Analyticity of $\chi(\omega)$ in the upper half plane (Kramers–Kronig) is the frequency-domain statement of the same fact.
:::

## 5.2 The Kubo formula for the conductivity

An electric field $\mathbf E(t) = -\partial_t\mathbf A$ couples to the current through the vector potential, $\hat H' = -\hat{\mathbf J}\cdot\mathbf A$ (plus a diamagnetic term $\propto A^2$ in continuum models, or a kinetic-energy term on a lattice). Applying linear response with $\hat A = \hat J_\alpha$, $\hat B = \hat J_\beta$ and including the diamagnetic part gives the **Kubo formula**

$$\sigma_{\alpha\beta}(\omega) = \frac{i}{\omega + i0^+}\Big[\frac{\langle-\hat K_{\alpha\beta}\rangle}{V} + \Pi^R_{\alpha\beta}(\omega)\Big],\qquad \Pi^R_{\alpha\beta}(\omega) = \frac{i}{\hbar V}\int_0^\infty dt\,e^{i(\omega+i0^+)t}\langle[\hat J_\alpha(t), \hat J_\beta(0)]\rangle,$$

where $\hat K$ is the diamagnetic (kinetic) term: $ne^2/m$ in the continuum, the expectation value of the hopping energy on a lattice. The DC conductivity is the limit $\omega\to0$, taken **after** the thermodynamic limit (otherwise a finite system's discrete levels give zero).

**Kubo–Greenwood formula.** For non-interacting electrons with single-particle eigenstates $|n\rangle$, energies $E_n$ and occupations $f_n$, the real part of the conductivity becomes

$$\operatorname{Re}\sigma_{\alpha\alpha}(\omega) = \frac{\pi\hbar}{V}\sum_{n,m}\frac{f_m - f_n}{E_n - E_m}\,|\langle n|\hat j_\alpha|m\rangle|^2\,\delta(E_n - E_m - \hbar\omega)\quad(\text{both spins: }\times2),$$

with $\hat j_\alpha = -e\hat v_\alpha$ and $\hat{\mathbf v} = \frac{i}{\hbar}[\hat H, \hat{\mathbf r}]$ the velocity operator. At $\omega\to0$ and $T = 0$ this becomes

$$\sigma_{\alpha\alpha} = \frac{2\pi\hbar e^2}{V}\sum_{nm}|\langle n|\hat v_\alpha|m\rangle|^2\delta(E_F - E_n)\delta(E_F - E_m) = \frac{2\pi\hbar e^2}{V}\mathrm{Tr}\big[\hat v_\alpha\,\delta(E_F - \hat H)\,\hat v_\alpha\,\delta(E_F - \hat H)\big],$$

the trace form used in large-scale simulations, where $\delta(E - \hat H) = -\frac1\pi\operatorname{Im}\hat G^R(E)$ is expanded in Chebyshev polynomials (the kernel polynomial method) for millions of atoms.

:::quiz multi
Which statements about the Kubo–Greenwood formula are correct?
- [x] It needs eigenstates at the Fermi energy connected by the velocity operator
- [x] For a finite sample, the delta functions must be broadened by an energy $\eta$ larger than the level spacing but smaller than other scales
- [ ] It includes vertex corrections from electron–electron interactions automatically
- [x] In a perfect crystal, the DC conductivity it gives is infinite (a Drude weight)
> The formula connects states at $E_F$ through matrix elements of $\hat v$. In a finite system the discrete spectrum must be broadened: $\eta$ should exceed the level spacing (so the spectrum looks continuous) and be smaller than the scattering rate (so it does not dominate the result). It is a non-interacting result; interactions add vertex corrections. In a clean crystal, $\hat v$ is diagonal in the Bloch basis and the conductivity is a delta function at $\omega = 0$: infinite DC conductivity.
:::

## 5.3 Drude weight, optical conductivity and sum rules

For a clean metal, the current does not decay and

$$\sigma(\omega) = \frac{iD}{\pi(\omega + i0^+)} = D\,\delta(\omega) + \frac{iD}{\pi\omega},\qquad D = \frac{\pi ne^2}{m}\ (\text{continuum}),$$

with the **Drude weight** $D$ (also called the charge stiffness). With a scattering rate $1/\tau$, the delta function broadens into the Drude peak

$$\sigma(\omega) = \frac{ne^2\tau/m}{1 - i\omega\tau},\qquad \operatorname{Re}\sigma(\omega) = \frac{\sigma_0}{1 + \omega^2\tau^2}.$$

Interband transitions add absorption at higher frequencies. The total spectral weight is fixed by the **f-sum rule**

$$\int_0^\infty\operatorname{Re}\sigma(\omega)\,d\omega = \frac{\pi ne^2}{2m}\quad(\text{continuum}),\qquad = \frac{\pi e^2}{2\hbar^2V}\langle-\hat K_{xx}\rangle\quad(\text{lattice, one band}).$$

On a lattice the right side is the kinetic energy, which interactions reduce. Optical measurements of the spectral weight in the Drude peak versus at high energy are a primary way to measure correlation strength: in Mott insulators the Drude weight vanishes and the weight moves to the Hubbard bands (Module 33).

:::widget drude
:::

:::quiz single
A metal's optical conductivity shows a narrow Drude peak holding 20 % of the kinetic-energy sum rule, with the rest at high frequency. What does this indicate?
- [ ] Strong disorder
- [x] Strong electronic correlations that renormalise the quasiparticle mass
- [ ] A semiconductor
- [ ] A violation of the f-sum rule
> The sum rule fixes the total weight; how it is divided is physics. Correlations transfer weight from the coherent quasiparticle (Drude) peak to incoherent features at the scale of $U$. The ratio of the Drude weight to the band-theory value estimates $m_b/m^*$; cuprates and iron pnictides show ratios of about 0.1–0.5 (Qazilbash et al., *Nature Physics* 2009).
:::

## 5.4 Fluctuations and dissipation

The imaginary (dissipative) part of a response function is tied to equilibrium fluctuations by the **fluctuation–dissipation theorem** (Callen and Welton, 1951):

$$S_{AA}(\omega) = \int dt\,e^{i\omega t}\langle\delta\hat A(t)\delta\hat A(0)\rangle = \frac{2\hbar}{1 - e^{-\beta\hbar\omega}}\operatorname{Im}\chi_{AA}(\omega).$$

For the current through a conductor of conductance $G$, at frequencies $\hbar\omega\ll k_BT$ this gives the **Johnson–Nyquist noise**

$$S_I = 4k_BTG\quad(\text{symmetrised, per unit bandwidth}),$$

measured in every resistor. It says that a conductor that dissipates must also fluctuate. Away from equilibrium, the shot noise (Module 11) is an additional, nonequilibrium source.

The **Einstein relation** $\sigma = e^2\nu D$ is another fluctuation–dissipation statement: the conductivity (response to a field) equals the diffusion constant (spreading of density fluctuations) times the compressibility. In the Kubo framework, $D$ follows from the long-time mean-square displacement of a wave packet,

$$\sigma(E) = e^2\nu(E)\lim_{t\to\infty}\frac{\langle\Delta X^2(E,t)\rangle}{t}\quad(1\text{D: }D = \lim\Delta X^2/2t),$$

the basis of real-space wave-packet propagation methods for disordered materials (Roche and co-workers).

:::exercise Johnson noise of a resistor
Write `johnson_noise(R_ohm, T_kelvin, bandwidth_Hz)` returning the RMS noise voltage $\sqrt{4k_BTR\,\Delta f}$ in volts, and `quantum_noise(R_ohm, T_kelvin, f_Hz)` returning the spectral density $S_V(f) = 4Rhf\big(\frac12 + \frac{1}{e^{hf/k_BT} - 1}\big)$ in V²/Hz (the symmetrised quantum form, which includes zero-point fluctuations).

```python starter
import numpy as np

def johnson_noise(R_ohm, T_kelvin, bandwidth_Hz):
    return 0.0

def quantum_noise(R_ohm, T_kelvin, f_Hz):
    return 0.0
```

```python solution
import numpy as np

KB = 1.380649e-23
H = 6.62607015e-34

def johnson_noise(R_ohm, T_kelvin, bandwidth_Hz):
    return np.sqrt(4 * KB * T_kelvin * R_ohm * bandwidth_Hz)

def quantum_noise(R_ohm, T_kelvin, f_Hz):
    x = H * f_Hz / (KB * T_kelvin)
    return 4 * R_ohm * H * f_Hz * (0.5 + 1.0 / np.expm1(x))
```

```python tests
import numpy as np
check_close(johnson_noise(1e3, 300, 1e4), 4.07e-7, "1 kOhm at 300 K over 10 kHz: about 0.41 uV", tol=1e-9)
check_close(quantum_noise(50, 300, 1e6) / (4 * 1.380649e-23 * 300 * 50), 1.0, "classical limit h f << kT gives 4 kT R", tol=1e-6)
r = quantum_noise(50, 0.01, 10e9) / (2 * 50 * 6.62607015e-34 * 10e9)
check_close(r, 1.0, "quantum limit h f >> kT gives zero-point noise 2 R h f", tol=1e-6)
check(quantum_noise(50, 4, 1e9) > quantum_noise(50, 1, 1e9), "hotter is noisier")
```

**Line by line.** The classical formula is $\overline{V^2} = 4k_BTR\Delta f$: about 0.4 μV for a 1 kΩ resistor over 10 kHz at room temperature, a real limit for sensitive amplifiers. The quantum form replaces $k_BT$ by $hf(\frac12 + n_B)$, the mean energy of a quantum oscillator at frequency $f$; `expm1` keeps precision when $hf\ll k_BT$, where it reduces to $k_BT$ (the $\frac12$ and the expansion of $n_B$ cancel to first order). At millikelvin temperatures and gigahertz frequencies, as in superconducting qubit readout, only the zero-point term $2Rhf$ survives.
:::

## 5.5 The Hall conductivity: Kubo–Středa and TKNN

With a magnetic field or broken time-reversal symmetry, the off-diagonal Kubo formula gives the Hall conductivity. For non-interacting electrons at $T = 0$ it splits (Středa, 1982) into a Fermi-surface term and a Fermi-sea term,

$$\sigma_{xy} = \sigma_{xy}^{I} + \sigma_{xy}^{II},\qquad \sigma^{II}_{xy} = e\,\frac{\partial n}{\partial B}\Big|_\mu\ \ (\text{Středa formula, in a gap}).$$

For a band insulator, only the sea term survives, and Thouless, Kohmoto, Nightingale and den Nijs (TKNN, 1982) showed that it is a topological invariant:

$$\sigma_{xy} = \frac{e^2}{h}\sum_{n\in\text{occ}}\frac{1}{2\pi}\int_{BZ}\Omega_n(\mathbf k)\,d^2k = \frac{e^2}{h}C,\qquad \Omega_n = i\big(\langle\partial_xu_n|\partial_yu_n\rangle - \langle\partial_yu_n|\partial_xu_n\rangle\big).$$

The **Berry curvature** $\Omega_n$ integrated over the Brillouin zone is $2\pi$ times an integer, the **Chern number** $C$. This explains the exactness of the quantum Hall plateaus and predicts the quantum anomalous Hall effect without a field (Haldane, 1988). `qt.chern_number` computes $C$ with the Fukui–Hatsugai–Suzuki lattice method (Module 13 develops the physics). For metals, the Fermi-sea Berry curvature gives the **intrinsic anomalous Hall effect** of ferromagnets, and its spin and orbital analogues give the spin and orbital Hall effects that drive spin–orbit torques (Module 14).

:::quiz multi
Which statements about the TKNN formula are correct?
- [x] It applies when the Fermi level lies in a gap
- [x] The Chern number is an integer, so $\sigma_{xy}$ is quantised in units of $e^2/h$
- [ ] It requires a magnetic field
- [x] It is a Fermi-sea property: all occupied states contribute
> In a gap the Fermi-surface term vanishes and $\sigma_{xy} = (e^2/h)C$. A field is one way to make $C\ne0$ (Landau levels), but broken time reversal suffices (the Haldane model and magnetic topological insulators such as MnBi₂Te₄). The integral involves every occupied state, not just those at $E_F$.
:::

## 5.6 Kubo and Landauer: two views of one quantity

For a finite phase-coherent sample connected to ideal leads, the Kubo formula for the conductance (with the current measured through a cross-section and the field applied over the whole sample) gives exactly the Landauer result, $G = \frac{2e^2}{h}\mathrm{Tr}\,t^\dagger t$ (Fisher and Lee, 1981). The two approaches answer slightly different questions:

| | Landauer–Büttiker | Kubo |
|---|---|---|
| Natural object | conductance of a device between reservoirs | conductivity of a bulk material |
| Dissipation | in the reservoirs | through a broadening $\eta$ or scattering rate |
| Interactions | Meir–Wingreen generalisation (Module 09) | correlation functions, vertex corrections (Module 33) |
| Nonlinear response | natural (finite bias) | needs higher orders |
| Cost | Green's functions of the device | eigenstates or Chebyshev expansion of the bulk |

In practice, DFT+NEGF (Module 22) uses Landauer for devices, while DFT+Kubo or Boltzmann theory (Module 24) gives bulk conductivities, Hall and spin Hall conductivities.

## Challenge questions

1. **Drude from Kubo.** Assuming the current correlation function decays as $\langle J(t)J(0)\rangle = \langle J^2\rangle e^{-|t|/\tau}$ and using the classical limit of the fluctuation–dissipation theorem, derive $\sigma(\omega) = \sigma_0/(1 - i\omega\tau)$.

:::answer Answer
In the classical limit, $\sigma(\omega) = \frac{1}{Vk_BT}\int_0^\infty dt\,e^{i\omega t}\langle J(t)J(0)\rangle$ (Green–Kubo). With an exponential decay, $\int_0^\infty e^{(i\omega - 1/\tau)t}dt = \frac{\tau}{1 - i\omega\tau}$, so $\sigma(\omega) = \frac{\langle J^2\rangle\tau}{Vk_BT}\frac{1}{1 - i\omega\tau}$. Equipartition for $N$ electrons, $\langle J^2\rangle = Ne^2\langle v_x^2\rangle = Ne^2k_BT/m$, gives $\sigma_0 = \frac{ne^2\tau}{m}$.
:::

2. **Sum rule check.** Show that the Drude form satisfies the f-sum rule $\int_0^\infty\operatorname{Re}\sigma\,d\omega = \pi ne^2/2m$ for any $\tau$.

:::answer Answer
$\int_0^\infty\frac{\sigma_0}{1 + \omega^2\tau^2}d\omega = \frac{\sigma_0}{\tau}\frac{\pi}{2} = \frac{ne^2\tau}{m\tau}\frac\pi2 = \frac{\pi ne^2}{2m}$. Scattering spreads the weight over frequencies of order $1/\tau$ but never changes the total, which counts electrons.
:::

3. **Why must $\omega\to0$ come after $V\to\infty$?** Consider a finite, clean ring of $N$ sites.

:::answer Answer
A finite system has discrete levels with spacing $\Delta\sim W/N$. At frequencies $\hbar\omega < \Delta$ no transitions are possible, and the dissipative conductivity vanishes; only the Drude weight remains as a delta function at exactly $\omega = 0$. If $\omega\to0$ first, one gets either zero (for $\omega > 0$ at fixed $N$) or the reactive response. Real systems have a continuum because of the leads or the inelastic broadening $\eta$, and the physical conductivity is obtained with $\Delta\ll\hbar\omega,\eta\ll\hbar/\tau$. The same care appears in the Kubo–Greenwood exercise and project below.
:::

## Plan your project: Kubo–Greenwood conductivity of the 2D Anderson model

You will compute the conductivity of a disordered 2D tight-binding model with the Kubo–Greenwood formula, compare it with the semiclassical Boltzmann (Drude) prediction from the Born approximation, and check it against the Landauer conductance of a strip, for a range of disorder strengths $W$.

**What to build.**

1. The Hamiltonian of an $L\times L$ square lattice with periodic boundaries and on-site disorder uniform in $[-W/2, W/2]$, and the velocity operator $\hat v_x = \frac{i}{\hbar}[\hat H, \hat x]$, defined bond by bond so that periodic boundaries are respected: $(\hat v_x)_{ij} = \frac{i}{\hbar}H_{ij}(x_i - x_j)$ with the minimum-image distance.
2. The Kubo–Greenwood conductivity at $E = -1t$ from eigenstates, with Lorentzian broadening $\eta$, averaged over disorder: $\sigma = \frac{2\pi e^2\hbar}{L^2}\sum_{nm}|v^x_{nm}|^2\delta_\eta(E - E_n)\delta_\eta(E - E_m)$, in units of $e^2/h$.
3. The Born-approximation Drude conductivity: scattering rate $\hbar/\tau = 2\pi\nu(E)\frac{W^2}{12}$, $\sigma_B = e^2\nu(E)\frac{v^2\tau}{2}$ (both spins; $\nu$ and $v^2$ averaged on the Fermi line of the clean band).
4. A comparison for $W = 1, 2, 3$, and the dependence on $\eta$.

**Plan before you code.** Why must $\eta$ exceed the level spacing $\approx 8t/L^2$? What happens to $\sigma$ as $W$ grows beyond 3? How many disorder realisations do you need?

**Milestones.** (1) Velocity operator that gives the right clean-band velocities. (2) Broadened delta functions and the double sum. (3) Disorder averages with error bars. (4) The Born comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def lattice(L, W, rng):
    n = L * L
    H = np.zeros((n, n))
    X = np.zeros(n)
    idx = lambda x, y: (x % L) * L + (y % L)
    for x in range(L):
        for y in range(L):
            i = idx(x, y)
            X[i] = x
            H[i, i] = rng.uniform(-W / 2, W / 2)
            for dx, dy in ((1, 0), (0, 1)):
                j = idx(x + dx, y + dy)
                H[i, j] = H[j, i] = -1.0
    return H, X

def velocity_x(H, X, L):
    d = X[:, None] - X[None, :]
    d = (d + L / 2) % L - L / 2              # minimum image: bonds across the boundary get +-1
    return 1j * H * d                        # hbar = a = 1;  v_ij = i H_ij (x_i - x_j)

def kubo_greenwood(H, X, L, E, eta):
    En, U = np.linalg.eigh(H)
    v = U.conj().T @ velocity_x(H, X, L) @ U
    delta = (eta / np.pi) / ((E - En) ** 2 + eta ** 2)
    S = np.einsum("n,nm,m->", delta, np.abs(v) ** 2, delta)
    return (2 * np.pi) ** 2 / L ** 2 * S       # sigma = (2 pi hbar e^2 / L^2) S  ->  in units of e^2/h

def born_drude(E, W, nk=600):
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    kx, ky = np.meshgrid(k, k)
    e = -2 * (np.cos(kx) + np.cos(ky))
    vx2 = (2 * np.sin(kx)) ** 2
    g = 0.02
    w = (g / np.pi) / ((e - E) ** 2 + g ** 2)
    nu = w.mean()                                     # DOS per site per spin
    v2 = (w * vx2).mean() / nu                        # <v_x^2> on the Fermi line
    tau = 1.0 / (2 * np.pi * nu * W ** 2 / 12)        # Born rate (hbar = 1)
    return 4 * np.pi * nu * v2 * tau                  # sigma = 2 e^2 nu <vx^2> tau (both spins) = 4 pi nu <vx^2> tau  e^2/h

rng = np.random.default_rng(1)
L, E = 24, -1.0
for W in (1.0, 2.0, 3.0):
    for eta in (0.05, 0.1):
        vals = [kubo_greenwood(*lattice(L, W, rng), L, E, eta) for _ in range(6)]
        print(f"W = {W}  eta = {eta}:  sigma_KG = {np.mean(vals):6.2f} +- {np.std(vals) / np.sqrt(len(vals)):.2f} e^2/h"
              f"   Born-Drude = {born_drude(E, W):6.2f} e^2/h")
```

**Lattice and velocity.** Sites are indexed $x L + y$; hoppings close the torus. The velocity operator $\frac{i}{\hbar}[\hat H, \hat x]$ has matrix elements $iH_{ij}(x_i - x_j)$, but on a torus $\hat x$ is not periodic, so we use the minimum-image bond vector: a bond across the boundary has displacement $\pm1$, not $\pm(L-1)$. This is the standard way to define currents with periodic boundary conditions.

**Kubo–Greenwood.** Transforming $\hat v_x$ to the eigenbasis, the conductivity (both spins) is $\sigma = \frac{2\pi\hbar e^2}{L^2}\sum_{nm}|v_{nm}|^2\delta_\eta(E - E_n)\delta_\eta(E - E_m)$. With $\hbar = a = 1$ and $e^2/h = e^2/2\pi\hbar$, the prefactor becomes $(2\pi)^2/L^2$ in units of $e^2/h$. As a check of the normalisation, for plane waves broadened by $\eta = \hbar/2\tau$ the double sum is $L^2\nu\langle v_x^2\rangle\tau/\pi\hbar$ (per spin $\nu$), which gives exactly the Drude result $\sigma = 2e^2\nu\langle v_x^2\rangle\tau$.

**Born–Drude.** In the Born approximation, an uncorrelated disorder of variance $W^2/12$ gives the Fermi golden-rule rate $\hbar/\tau = 2\pi\nu W^2/12$ (with $\nu$ per site and spin). The Drude conductivity is $\sigma = 2e^2\nu\langle v_x^2\rangle\tau = 4\pi\nu\langle v_x^2\rangle\tau$ in units of $e^2/h$ (with $\hbar = 1$).

**Results and interpretation.** The broadening $\eta$ acts as an extra scattering rate: the effective rate is $\hbar/\tau + 2\eta$. The Kubo–Greenwood result is therefore trustworthy only when the disorder scattering $\hbar/2\tau$ exceeds $\eta$, which in turn must exceed the level spacing ($\approx0.02t$ at $L = 24$).

- At $W = 1$ the Born scattering rate gives $\hbar/2\tau\approx0.03t$, smaller than $\eta$, and a mean free path of about 25 sites, longer than the sample. The result (25–40 $e^2/h$) is controlled by $\eta$ and $L$, not by the disorder: this sample is effectively ballistic and needs much larger $L$ and smaller $\eta$.
- At $W = 2$ ($\hbar/2\tau\approx0.12t$) the result still moves with $\eta$ (14 versus 10 $e^2/h$), approaching the Born value 15 as $\eta\to0$.
- At $W = 3$ ($\hbar/2\tau\approx0.28t$) the result is nearly independent of $\eta$ (about 5 $e^2/h$) and lies about 25 % below the Born–Drude value 6.8. Part of the difference is the Born approximation itself, which neglects multiple scattering, and part is the weak-localisation correction $\delta\sigma\approx-\frac{1}{\pi}\ln(L/\ell)\,e^2/h$ (Module 12).

In 2D all states are eventually localised for any disorder, on a length $\xi\approx\ell\,e^{\pi\sigma h/2e^2}$, astronomically large at weak disorder but within reach for $W\gtrsim6$, where $\sigma$ falls to order $e^2/h$. Larger $L$ (with sparse matrices and the kernel polynomial method) and more realisations sharpen all of these statements.
:::

## The research frontier

- **Linear-scaling Kubo methods**: Chebyshev expansions of $\delta(E - \hat H)$ and time evolution compute conductivities of disordered graphene, amorphous materials and twisted bilayers with $10^7$–$10^9$ atoms (Fan et al., *Physics Reports* 2021).
- **Nonlinear and quantum-geometric transport**: the nonlinear Hall effect from the Berry curvature dipole and the quantum metric (Sodemann and Fu, *PRL* 2015; Gao et al., *Science* 2023) extends Kubo theory to second order in the field.
- **Bounds on transport**: whether sum rules and causality bound diffusivity and scattering rates (Hartnoll's diffusion bound, the Planckian limit) is an open question at the heart of strange-metal physics (Module 33).

**Read next.** Mahan, *Many-Particle Physics* (Springer, 2000), Chapter 3. Bruus and Flensberg, *Many-Body Quantum Theory in Condensed Matter Physics*, Chapters 6 and 10. Kubo, "Statistical-mechanical theory of irreversible processes I", *J. Phys. Soc. Jpn.* 12, 570 (1957). Thouless et al., *PRL* 49, 405 (1982). Fisher and Lee, *PRB* 23, 6851 (1981).
