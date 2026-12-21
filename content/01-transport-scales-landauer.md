---
title: "Quantum Transport: Scales, Regimes and the Landauer Picture"
part: Part I · Foundations
focus: ★★★ Core
time: 6 h
summary: What changes when a conductor becomes small. The length scales that decide everything (Fermi wavelength, mean free path, phase-coherence length, localisation length); the Drude model and where it fails; ballistic, diffusive, mesoscopic and localised regimes; the Landauer idea that conductance is transmission; the conductance quantum and the contact resistance of a perfect wire; and a map of the methods in this course. Project - a regime map for real materials, from copper to graphene to a molecular junction.
---

A copper wire obeys Ohm's law: its resistance grows in proportion to its length and falls in proportion to its cross-section. Shrink the wire to a few nanometres, cool it to a few kelvin, and Ohm's law fails in every way it can. The resistance of a perfect wire no longer goes to zero but stops at $12.9\,\mathrm{k\Omega}$ per channel. Conductance comes in steps of $2e^2/h$. Two resistors in series no longer add. Conductance fluctuates reproducibly with magnetic field by an amount $e^2/h$ that does not depend on the sample's size or material. A disordered wire can stop conducting altogether.

**Quantum transport** is the theory of these phenomena and of the methods to compute them, from simple models to first-principles simulations of real devices. This module sets the stage: which length scales matter, which regime a device is in, and the central idea of the whole subject, that **conductance is transmission**.

## 1.1 The classical starting point: Drude

In the Drude model, electrons of density $n$ and mass $m$ are accelerated by a field $\mathbf E$ and lose their momentum in collisions at rate $1/\tau$:

$$m\frac{d\mathbf v}{dt} = -e\mathbf E - \frac{m\mathbf v}{\tau}\quad\Longrightarrow\quad \mathbf v_d = -\frac{e\tau}{m}\mathbf E,\qquad \mathbf j = -ne\mathbf v_d = \sigma\mathbf E,\qquad \sigma = \frac{ne^2\tau}{m}.$$

Quantum mechanics changes the meaning of the ingredients but not the form. Only electrons within $k_BT$ of the Fermi energy can scatter (the rest have no empty states to go to), they move at the **Fermi velocity** $v_F$, and the **elastic mean free path** is $\ell = v_F\tau$. Two equivalent forms are useful:

$$\sigma = \frac{ne^2\tau}{m^*} = e^2\,\nu(E_F)\,D,\qquad D = \frac{v_F^2\tau}{d}\ \ (\text{in } d \text{ dimensions}).$$

The second is the **Einstein relation**: the conductivity is the density of states at the Fermi level $\nu(E_F)$ (per volume, both spins) times the diffusion constant $D$. It says that conductivity is about how many states can carry current and how fast they diffuse, not about the total electron density.

Then a conductor of length $L$ and cross-section $A$ has conductance $G = \sigma A/L$. Two claims are hidden in this formula: that $G\to\infty$ as $L\to0$, and that conductances in series add as resistances. Both fail at small scales.

:::quiz single
Copper has $n = 8.5\times10^{28}\,\mathrm{m^{-3}}$, $v_F = 1.57\times10^6\,\mathrm{m/s}$ and room-temperature resistivity $\rho = 1.7\times10^{-8}\,\Omega\,\mathrm m$. What is its mean free path?
- [ ] About 0.4 nm, the interatomic spacing
- [x] About 40 nm
- [ ] About 4 μm
- [ ] It cannot be estimated without knowing the impurity concentration
> $\tau = m/(ne^2\rho) = 9.1\times10^{-31}/(8.5\times10^{28}\cdot(1.6\times10^{-19})^2\cdot1.7\times10^{-8}) \approx 2.5\times10^{-14}\,\mathrm s$, so $\ell = v_F\tau\approx 39\,\mathrm{nm}$. At room temperature this is set by phonons, not impurities, so the resistivity alone suffices. Interconnects in modern chips are about 20 nm wide, narrower than $\ell$: surface and grain-boundary scattering raise their resistivity well above the bulk value, one of the practical drivers of quantum transport research.
:::

## 1.2 The length scales

Four lengths decide which physics a device shows.

| Scale | Definition | Typical values |
|---|---|---|
| Fermi wavelength $\lambda_F = 2\pi/k_F$ | wavelength of the electrons that carry current | 0.5 nm (metals) – 50 nm (2D electron gases) |
| Mean free path $\ell = v_F\tau$ | distance between elastic (momentum-relaxing) collisions | 1 nm (dirty metals) – 100 μm (clean GaAs, graphene in hBN) |
| Phase-coherence length $\ell_\varphi$ | distance over which an electron keeps a definite phase; set by inelastic scattering (electron–electron, electron–phonon) and grows as $T$ falls | 10 nm (300 K) – 10 μm (below 1 K) |
| Localisation length $\xi$ | decay length of wavefunctions in a disordered system | $\xi\approx \ell$ in 1D, $\xi\approx \ell\,e^{\pi k_F\ell/2}$ in 2D |

Two further energy scales matter: the **thermal length** $L_T = \sqrt{\hbar D/k_BT}$, over which electrons with energies differing by $k_BT$ keep their relative phase, and the **charging energy** $E_C = e^2/2C$ of a small island, which competes with $k_BT$ (Module 30).

:::widget scales
:::

The comparison of the device length $L$ (and width $W$) with these scales defines the **regimes**:

- **Ballistic** ($L\ll\ell$): electrons fly through without scattering. Conductance is set by the number of propagating channels and by the contacts.
- **Diffusive** ($\ell\ll L$): many collisions; Ohm's law holds on average.
- **Mesoscopic** ($L\lesssim\ell_\varphi$): the sample is phase coherent; interference produces weak localisation and conductance fluctuations of order $e^2/h$.
- **Localised** ($L\gg\xi$): the conductance decays exponentially, $G\sim e^{-2L/\xi}$.
- **Classical/incoherent** ($L\gg\ell_\varphi$): the sample is a series of independent coherent boxes; semiclassical Boltzmann theory works.

:::quiz multi
A 200 nm long graphene ribbon encapsulated in hexagonal boron nitride has $\ell\approx 1\,\mu\mathrm m$ and, at 2 K, $\ell_\varphi\approx 3\,\mu\mathrm m$. Which statements hold?
- [x] Transport is ballistic
- [x] Transport is phase coherent
- [ ] The conductance should follow $G = \sigma W/L$
- [x] The contacts can contribute a large part of the measured resistance
> $L = 0.2\,\mu\mathrm m$ is smaller than both $\ell$ and $\ell_\varphi$, so electrons cross without scattering and keep their phase: ballistic and coherent. Then $G$ is set by the number of transverse modes and their transmission, and does not scale as $1/L$. The resistance of a ballistic conductor is entirely "contact resistance" (Section 1.4), so the quality of the metal–graphene contacts dominates measurements.
:::

## 1.3 Conductance is transmission

Rolf Landauer's insight (1957, made precise in 1970 and by Büttiker in 1986) was to think of a conductor as a **scatterer** between two electron reservoirs. Each reservoir is a large, disordered, thermalised piece of metal with its own electrochemical potential: $\mu_L$ on the left and $\mu_R$ on the right, with $\mu_L - \mu_R = eV$. Electrons leave each reservoir into the leads with the reservoir's Fermi distribution $f_{L,R}(E)$ and are absorbed without reflection when they come back.

Consider one transverse **channel** (mode) of a perfect lead: a 1D band $E(k)$. Electrons moving right at energy $E$ have velocity $v(E) = \frac1\hbar\frac{dE}{dk}$ and density of states per unit length (one direction, one spin) $\frac{1}{2\pi}\frac{dk}{dE} = \frac{1}{2\pi\hbar v}$. The current they carry in an energy interval $dE$ is

$$dI = e\cdot\underbrace{\frac{dE}{2\pi\hbar v}}_{\text{states per length}}\cdot\underbrace{v}_{\text{velocity}}\cdot f_L(E) = \frac{e}{h}f_L(E)\,dE.$$

The velocity cancels the density of states exactly. This cancellation, peculiar to 1D channels, is why the conductance quantum is universal. If a fraction $T(E)$ of the right-movers is transmitted through the conductor, and similarly for left-movers from the right reservoir, the net current with a factor 2 for spin is the **Landauer formula**

$$\boxed{\ I = \frac{2e}{h}\int dE\ T(E)\,\big[f_L(E) - f_R(E)\big]\ }$$

where $T(E) = \sum_n T_n(E)$ sums over channels. At low bias and temperature only $E\approx E_F$ matters, and $G = I/V$ becomes

$$G = \frac{2e^2}{h}\int dE\,T(E)\Big(-\frac{\partial f}{\partial E}\Big)\ \xrightarrow{\ T\to0\ }\ \frac{2e^2}{h}\,T(E_F),\qquad G_0 = \frac{2e^2}{h} = 77.48\,\mu\mathrm S = \frac{1}{12.906\,\mathrm{k\Omega}}.$$

:::widget fermiwindow
:::

:::note Why $T$ and not $T/(1-T)$?
Landauer's 1957 formula was $G = G_0\,T/(1-T)$, which diverges for a perfect conductor. The difference is *where* the voltage is measured. $T/(1-T)$ is the conductance measured with voltage probes inside ideal leads, on either side of the scatterer (a four-terminal measurement); $T$ is the conductance between the reservoirs (two-terminal). The difference, $1/G_0$, is the contact resistance of Section 1.4. Both are correct for their measurements; Büttiker's multi-terminal formula (Module 07) unifies them.
:::

:::quiz single
A molecule between gold electrodes transmits a single channel with $T(E_F) = 0.01$. What is its low-temperature conductance and resistance?
- [ ] $0.01\,\mu\mathrm S$ and $100\,\mathrm{M\Omega}$
- [x] $0.77\,\mu\mathrm S$ and about $1.3\,\mathrm{M\Omega}$
- [ ] $77\,\mu\mathrm S$ and $12.9\,\mathrm{k\Omega}$
- [ ] It depends on the length of the molecule only
> $G = G_0T = 77.48\,\mu\mathrm S\times0.01 = 0.775\,\mu\mathrm S$, so $R = 1.29\,\mathrm{M\Omega}$. Single-molecule conductances are usually quoted in units of $G_0$: $10^{-2}G_0$ is typical for short conjugated molecules, falling exponentially with length for tunnelling transport (Module 29).
:::

:::exercise The Landauer current
Write `landauer(T, E, V, kT)` that returns the current $I = \frac{2e}{h}\int T(E)[f_L - f_R]\,dE$ in **microamperes** for a transmission array `T` sampled on the uniform energy grid `E` (in eV), with $\mu_L = +V/2$ and $\mu_R = -V/2$ ($V$ in volts) and temperature `kT` in eV. Use the trapezoidal rule. Then write `conductance(T, E, kT)` returning $G/G_0$ in linear response.

```python starter
import numpy as np

def landauer(T, E, V, kT):
    return 0.0

def conductance(T, E, kT):
    return 0.0
```

```python solution
import numpy as np

TWO_E_OVER_H = 77.48091729  # 2e/h in microamperes per eV of energy window (= 2e^2/h in uS times 1 V)

def fermi(E, mu, kT):
    return 1.0 / (np.exp(np.clip((E - mu) / kT, -700, 700)) + 1.0)

def landauer(T, E, V, kT):
    window = fermi(E, V / 2, kT) - fermi(E, -V / 2, kT)
    return TWO_E_OVER_H * np.trapezoid(T * window, E)

def conductance(T, E, kT):
    f = fermi(E, 0.0, kT)
    return np.trapezoid(T * f * (1 - f) / kT, E)
```

```python tests
import numpy as np
E = np.linspace(-1, 1, 20001)
check_close(landauer(np.ones_like(E), E, 0.1, 0.005), 7.748, "one perfect channel at 0.1 V carries G0 * V = 7.75 uA", tol=1e-3)
check_close(conductance(np.ones_like(E), E, 0.01), 1.0, "a perfect channel has G = G0", tol=1e-6)
check_close(conductance(3 * np.ones_like(E), E, 0.01), 3.0, "three channels", tol=1e-6)
Tstep = (E > 0.05).astype(float)
check(landauer(Tstep, E, 0.02, 0.001) < 1e-6, "no current if the channel opens above the bias window")
check_close(landauer(Tstep, E, 0.3, 0.001), 77.48091729 * 0.10, "only the part of the window above 0.05 eV conducts", tol=1e-2)
```

**Line by line.** `TWO_E_OVER_H` is $2e/h$ in μA per volt: an energy window of 1 eV carries $77.48\,\mu$A per perfect channel. The bias window $f_L - f_R$ is computed with an overflow-safe Fermi function, multiplied by $T(E)$ and integrated with the trapezoidal rule. In linear response $-\partial f/\partial E = f(1-f)/k_BT$, a peak of width about $3.5\,k_BT$ that integrates to 1, so a constant $T$ gives $G = G_0T$ exactly. The step test checks the physics of the window: with $V = 0.3$ V the window is $[-0.15, 0.15]$ eV, and only $[0.05, 0.15]$ eV transmits.
:::

## 1.4 The resistance of a perfect wire

Take a perfect, ballistic wire with $M$ open channels: $T = M$. Its two-terminal resistance is not zero but

$$R = \frac{1}{MG_0} = \frac{12.9\,\mathrm{k\Omega}}{M}.$$

Where is this resistance? Not in the wire, where electrons do not scatter. It is at the **contacts**: a reservoir has infinitely many states, a wire only $M$ channels per energy, and reconnecting many channels to few (and few back to many in the other reservoir) is where the electrons equilibrate and dissipate energy. This is the **contact resistance** or **quantum resistance**, and it is half on each side.

For a wide 2D conductor, the number of channels is $M\approx k_FW/\pi$ (one per half Fermi wavelength of width). Combining the contact resistance with a diffusive region of length $L$, mean free path $\ell$ and Landauer transmission $T\approx M\,\ell_0/(L+\ell_0)$ (with $\ell_0 = \pi\ell/2$ in 2D) interpolates smoothly between the two limits:

$$R = \frac{1}{G_0M}\Big(1 + \frac{L}{\ell_0}\Big) = \underbrace{\frac{1}{G_0M}}_{\text{contact}} + \underbrace{\frac{L}{G_0M\ell_0}}_{\text{Ohmic: }\rho L/W}.$$

The second term is exactly the Drude resistance (check: $G_0M\ell_0/W = \sigma$ with the Einstein relation in 2D). Ohm's law is the large-$L$ limit of the Landauer formula.

:::quiz single
Two identical ballistic wires, each with one channel and $R = 12.9\,\mathrm{k\Omega}$, are connected in series by a short ballistic link. What is the total resistance?
- [ ] $25.8\,\mathrm{k\Omega}$, resistances add
- [x] $12.9\,\mathrm{k\Omega}$
- [ ] $6.45\,\mathrm{k\Omega}$
- [ ] Zero
> Without a reservoir between them, the electrons pass both wires coherently with $T = 1\times1 = 1$, and the contact resistance is paid once: $R = 1/G_0$. Resistances add only when an intermediate reservoir (or enough inelastic scattering) equilibrates the electrons between the scatterers. For two partially transmitting scatterers in series, the incoherent combination gives $1/T = 1/T_1 + 1/T_2 - 1$: the "scatterer resistances" $(1-T_i)/T_i$ add, not the total resistances.
:::

:::widget qpc
:::

**Quantised conductance.** In a narrow constriction defined by gates in a 2D electron gas (a **quantum point contact**), the number of open channels changes one by one as the gate voltage narrows the constriction, and the conductance falls in steps of $2e^2/h$ (van Wees et al. and Wharam et al., 1988). The steps are flat to about 1 % without any fine-tuning, because a smooth constriction transmits each mode either almost fully or almost not at all.

:::exercise Channels of a ballistic strip
In a 2D strip of width $W$ with hard walls, the transverse modes have energies $E_n = \frac{\hbar^2\pi^2n^2}{2m^*W^2}$, $n = 1, 2, \ldots$ A mode is open at Fermi energy $E_F$ if $E_n < E_F$. Write `n_channels(EF_meV, W_nm, mstar)` returning the number of open modes (use $\hbar^2/2m_e = 38.0998\,\mathrm{meV\,nm^2}$), and `ballistic_G(EF_meV, W_nm, mstar)` returning the conductance in units of $G_0$.

```python starter
import numpy as np

def n_channels(EF_meV, W_nm, mstar):
    return 1

def ballistic_G(EF_meV, W_nm, mstar):
    return 1.0
```

```python solution
import numpy as np

HB2M = 38.0998  # hbar^2 / (2 m_e) in meV nm^2

def n_channels(EF_meV, W_nm, mstar):
    E1 = HB2M / mstar * (np.pi / W_nm) ** 2      # lowest transverse energy
    if EF_meV <= E1:
        return 0
    return int(np.floor(np.sqrt(EF_meV / E1)))   # largest n with n^2 E1 < EF

def ballistic_G(EF_meV, W_nm, mstar):
    return float(n_channels(EF_meV, W_nm, mstar))
```

```python tests
check(n_channels(10.0, 100.0, 0.067) == 4, "GaAs 2DEG, EF = 10 meV, W = 100 nm: 4 modes")
check(n_channels(10.0, 30.0, 0.067) == 1, "a 30 nm constriction keeps one mode")
check(n_channels(10.0, 10.0, 0.067) == 0, "a 10 nm constriction is pinched off")
check_close(ballistic_G(10.0, 200.0, 0.067), 8.0, "doubling the width doubles the modes (approximately)")
import numpy as np
kF = np.sqrt(0.067 * 10.0 / 38.0998)
check(abs(n_channels(10.0, 500.0, 0.067) - kF * 500 / np.pi) < 1.0, "M is close to kF W / pi for a wide strip")
```

**Line by line.** $E_n = n^2E_1$ with $E_1 = \frac{\hbar^2}{2m^*}\frac{\pi^2}{W^2}$; the effective mass divides $\hbar^2/2m_e$. Mode $n$ is open when $n^2E_1 < E_F$, so the count is $\lfloor\sqrt{E_F/E_1}\rfloor$ (an exact square would sit on the threshold; the tests avoid it). Since $E_F = \hbar^2k_F^2/2m^*$, $\sqrt{E_F/E_1} = k_FW/\pi$: one channel per half Fermi wavelength of width. At $E_F = 10$ meV a GaAs 2DEG has $\lambda_F\approx 47$ nm, so a constriction 100 nm wide holds only four channels, which is why quantised conductance was first seen there and not in metals ($\lambda_F\approx0.5$ nm).
:::

## 1.5 Beyond coherent single-particle transport

The Landauer formula assumes that electrons cross the conductor **coherently and without interacting**. Much of this course is about what happens when these assumptions are relaxed, and about how to compute $T(E)$ for real materials.

| Question | Method | Modules |
|---|---|---|
| $T(E)$ for a model or a large device | tight binding, S-matrix, recursive Green's functions | 04, 06–10 |
| Nonequilibrium, finite bias, self-consistency | Keldysh NEGF + Poisson | 09–10 |
| Noise, interference, topology, spin, heat | scattering theory, Kubo, Berry phases | 11–15 |
| $T(E)$ from first principles | DFT, Wannier functions, DFT+NEGF | 16–22 |
| Wrong gaps and level alignment | GW, DFT+Σ, hybrid functionals | 23 |
| Inelastic scattering, heating | electron–phonon NEGF (SCBA), Boltzmann | 24 |
| Molecules | Hartree–Fock, coupled cluster, CASSCF, DMRG | 26–29 |
| Charging, Coulomb blockade | master equations | 30 |
| Kondo effect, Mott physics | Anderson model, NRG, DMFT | 31–33 |
| Correlated materials at scale | Gutzwiller, slave bosons, DFT+DMFT | 32–34 |
| 1D interacting electrons | Luttinger liquids, DMRG, tDMRG | 35–36 |
| Exact many-body numbers | quantum Monte Carlo | 37–41 |

:::quiz multi
Which of these require going beyond the non-interacting Landauer formula?
- [x] The zero-bias conductance peak of a quantum dot below its Kondo temperature
- [ ] Conductance quantisation in a quantum point contact
- [x] The suppression of current through a small island when $e^2/2C\gg k_BT$
- [x] Joule heating and inelastic tunnelling features in a molecular junction
- [ ] Resonant tunnelling through a double barrier
> Conductance steps and resonant tunnelling are single-particle coherent effects, fully described by $T(E)$. The Kondo resonance is a many-body state of the dot and the leads (Module 31); Coulomb blockade comes from the charging energy (Module 30); heating and inelastic features need electron–phonon interactions (Module 24). The Meir–Wingreen formula (Module 09) generalises Landauer to interacting regions.
:::

## Challenge questions

1. **Contact resistance from the Einstein relation.** Show that the Ohmic part of $R$ in Section 1.4 is the Drude resistance $\rho L/W$ for a 2D conductor, given $M = k_FW/\pi$, $\ell_0 = \pi\ell/2$ and the 2D Einstein relation $\sigma = e^2\nu D$ with $\nu = m^*/\pi\hbar^2$ (both spins) and $D = v_F\ell/2$.

:::answer Answer
The Ohmic part is $R_\Omega = L/(G_0M\ell_0)$. With $G_0 = 2e^2/h = e^2/\pi\hbar$, $M\ell_0 = \frac{k_FW}{\pi}\frac{\pi\ell}{2} = \frac{k_FW\ell}{2}$, so $R_\Omega = \frac{2\pi\hbar L}{e^2k_FW\ell}$. The Drude conductivity is $\sigma = e^2\frac{m^*}{\pi\hbar^2}\frac{v_F\ell}{2} = \frac{e^2k_F\ell}{2\pi\hbar}$ (using $m^*v_F = \hbar k_F$). Then $\rho L/W = \frac{2\pi\hbar L}{e^2k_F\ell W} = R_\Omega$. The factor $\pi/2$ in $\ell_0$ is the angular average of the distance travelled along the wire before backscattering in 2D.
:::

2. **Counting with the wrong density of states.** In 3D the density of states and the velocity do not cancel. Explain why the Landauer formula still gives a universal $G_0$ per channel for a 3D wire.

:::answer Answer
A 3D wire is a set of 1D channels, one per transverse mode. Within each mode the motion along the wire is one-dimensional, with its own 1D band $E = E_n + \hbar^2k^2/2m$, and the cancellation of $v$ and $dk/dE$ happens mode by mode. The 3D density of states is the sum over modes of 1D densities of states, so the total conductance is $G_0$ times the number of modes open at $E_F$, weighted by their transmissions. The universal quantity is the conductance per *channel*, not per unit area.
:::

3. **Heat dissipation in a ballistic wire.** A ballistic channel carries current $I$ at voltage $V$, so it dissipates $IV$. Where is the heat released, and how would you test this experimentally?

:::answer Answer
The electrons leaving the left contact above $\mu_R$ arrive in the right reservoir as hot electrons and relax there by emitting phonons and exciting other electrons, and holes left behind relax in the left reservoir. Thus heat $IV/2$ is released on each side (for symmetric contacts), within an energy-relaxation length of the contacts, and none in the wire. Scanning thermal microscopy and noise thermometry on carbon nanotubes and atomic-scale contacts have shown this: the wire itself stays cold, and the contacts heat up.
:::

## Plan your project: a regime map for real materials

You will build a small tool that takes the parameters of a material and a device and places it among the transport regimes, as a first step in any transport project.

**What to build.**

1. A table of materials (copper at 300 K and 4 K, a GaAs 2DEG at 1 K, graphene in hBN at 2 K, a disordered TiN film, a single-wall carbon nanotube) with $n$ or $k_F$, $v_F$, effective mass and mean free path.
2. Functions for $\lambda_F$, $\ell$ from mobility $\mu = e\tau/m^*$, the number of channels $M$ in a strip of width $W$, the Ioffe–Regel parameter $k_F\ell$, and the Landauer–Drude resistance $R(L) = \frac{1}{G_0M}(1 + L/\ell_0)$.
3. For a device of width 100 nm and lengths 10 nm, 1 μm and 100 μm: the regime and the fraction of the resistance that comes from the contacts.

**Plan before you code.** Which materials need the 2D formulas and which the 3D ones? How do you get $\ell$ from mobility? For a 3D film of thickness $t$, how many transverse modes are there?

**Milestones.** (1) Mobility to mean free path. (2) Channel counting. (3) The resistance and the contact fraction. (4) A printed regime table.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

HB2M = 38.0998e-21          # hbar^2/(2 m_e) in eV m^2  (38.0998 meV nm^2)
HBAR, ME, E = 1.054571817e-34, 9.1093837e-31, 1.602176634e-19
G0 = 7.748091729e-5         # siemens

# name, dimension, carrier density (m^-2 or m^-3), m*/m_e, mobility (m^2/Vs) or mean free path (m)
materials = [
    ("Cu, 300 K",            3, 8.5e28, 1.0,   ("ell", 39e-9)),
    ("Cu, 4 K (RRR 100)",    3, 8.5e28, 1.0,   ("ell", 3.9e-6)),
    ("GaAs 2DEG, 1 K",       2, 3e15,   0.067, ("mu", 100.0)),
    ("graphene/hBN, 2 K",    2, 1e16,   None,  ("ell", 1.0e-6)),
    ("TiN film (disordered)",3, 5e28,   1.0,   ("ell", 0.4e-9)),
]

def kF(dim, n):
    return np.sqrt(2 * np.pi * n) if dim == 2 else (3 * np.pi ** 2 * n) ** (1 / 3)   # both spins

def fermi_velocity(name, dim, n, mstar):
    if mstar is None:                    # graphene: linear dispersion, v_F = 1e6 m/s
        return 1.0e6
    return HBAR * kF(dim, n) / (mstar * ME)

def mean_free_path(spec, vF, mstar):
    kind, value = spec
    if kind == "ell":
        return value
    tau = value * mstar * ME / E         # mobility mu = e tau / m*
    return vF * tau

def channels(dim, k, W, t=None):
    if dim == 2:
        return max(1, int(k * W / np.pi))
    t = W if t is None else t
    return max(1, int(k ** 2 * W * t / (4 * np.pi)))   # 3D wire: M ~ kF^2 A / 4 pi

def resistance(M, L, ell, dim):
    ell0 = np.pi * ell / 2 if dim == 2 else 4 * ell / 3
    return (1 + L / ell0) / (G0 * M)

W = 100e-9
for name, dim, n, m, spec in materials:
    k = kF(dim, n)
    vF = fermi_velocity(name, dim, n, m)
    ell = mean_free_path(spec, vF, m if m else 1.0)
    M = channels(dim, k, W)
    print(f"{name:24s} lambda_F = {2 * np.pi / k * 1e9:6.2f} nm  ell = {ell * 1e9:9.1f} nm  "
          f"kF*ell = {k * ell:9.1f}  M(W=100 nm) = {M}")
    for L in (10e-9, 1e-6, 100e-6):
        R = resistance(M, L, ell, dim)
        contact = (1 / (G0 * M)) / R
        regime = "ballistic" if L < ell else "crossover" if L < 3 * ell else "diffusive"
        if k * ell < 10:
            regime += " (near the Ioffe-Regel limit kF*ell ~ 1: Drude is only qualitative)"
        print(f"    L = {L * 1e9:9.0f} nm  R = {R:11.1f} ohm  contact fraction {contact:5.2f}  {regime}")
```

**Fermi wavevector.** With both spins, $n = k_F^2/2\pi$ in 2D and $n = k_F^3/3\pi^2$ in 3D. Graphene has a linear dispersion, so its velocity is the constant $10^6$ m/s instead of $\hbar k_F/m^*$ (and its four-fold degeneracy changes $k_F(n)$; the order of magnitude is what matters here).

**Mean free path.** For the 2DEG we start from the mobility, $\mu = e\tau/m^*$, so $\tau = \mu m^*/e$ and $\ell = v_F\tau$. A mobility of $100\,\mathrm{m^2/Vs}$ ($10^6\,\mathrm{cm^2/Vs}$) gives $\ell\approx 10\,\mu$m: high-mobility GaAs is ballistic over many microns.

**Channels.** In 2D, one channel per $\lambda_F/2$ of width. In 3D the count is the number of transverse $k$-states inside the Fermi circle, $M\approx k_F^2A/4\pi$, which is about $10^5$ for a $100\times100$ nm copper wire, so its contact resistance is a fraction of an ohm.

**Resistance.** The interpolation formula has a contact term $1/G_0M$ and an Ohmic term; the ratio of the first to the total is the contact fraction. The 3D backscattering length is $4\ell/3$.

**What the table shows.** Copper at 300 K is diffusive beyond about 100 nm; its contact resistance is only 0.1 Ω because $M\approx1.5\times10^5$, so it matters only in the shortest wires. At 4 K copper's mean free path grows a hundredfold and a 1 μm wire is ballistic. The GaAs 2DEG has only 4 channels in 100 nm: it is ballistic even at 1 μm, the resistance is about $3.2\,\mathrm{k\Omega}$ and over 90 % of it is quantum contact resistance. Graphene in hBN is ballistic at 10 nm and at the ballistic–diffusive crossover at 1 μm. The disordered TiN film has $k_F\ell\approx5$, close to the Ioffe–Regel limit $k_F\ell\sim1$ where the picture of electrons travelling between collisions breaks down: Drude theory is only qualitative there. This is the regime of strongly disordered metals and of the superconductor–insulator transition.
:::

## The research frontier

- **Interconnect scaling**: copper's 40 nm mean free path exceeds modern wire widths, raising resistivity; materials with short $\ell$ but high $n$ (Ru, Mo, topological semimetals such as CoSi and NbP, with surface-dominated conduction) are being screened by DFT+Boltzmann and DFT+NEGF (Gall, *J. Appl. Phys.* 2020).
- **Hydrodynamic electron flow**: when electron–electron collisions are faster than momentum-relaxing ones ($\ell_{ee}\ll L\ll\ell$), electrons flow like a viscous fluid, giving super-ballistic conduction in graphene and PdCoO₂ (Bandurin et al., *Science* 2016; Moll et al., *Science* 2016).
- **Planckian dissipation**: in strange metals the scattering rate saturates at $\hbar/\tau\approx k_BT$, a bound with no accepted microscopic explanation (Module 33).

**Read next.** Datta, *Electronic Transport in Mesoscopic Systems* (Cambridge, 1995), Chapters 1–2. Imry, *Introduction to Mesoscopic Physics* (Oxford, 2002). Nazarov and Blanter, *Quantum Transport* (Cambridge, 2009), Chapter 1. Landauer, "Electrical resistance of disordered one-dimensional lattices", *Phil. Mag.* 21, 863 (1970). Büttiker, "Four-terminal phase-coherent conductance", *Phys. Rev. Lett.* 57, 1761 (1986).
