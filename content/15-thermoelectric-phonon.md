---
title: "Thermoelectric and Phonon Transport"
part: Part II · Coherent Transport
focus: ★★ Important
time: 8 h
summary: Heat and charge together. Onsager's reciprocal relations; Landauer coefficients for charge and heat; the Seebeck and Peltier coefficients, electronic thermal conductance and the Wiedemann–Franz law; the Mott formula; the figure of merit ZT and the Mahan–Sofo best thermoelectric; phonons as heat carriers: the phonon Landauer formula and the quantum of thermal conductance; phonon Green's functions and NEGF for interfaces; Boltzmann phonon transport and the role of anharmonicity; and spin caloritronics. Project - phonon NEGF for a mass-spring chain with an interface and a defect: transmission, thermal conductance from the quantum limit to room temperature, and the thermal boundary resistance.
---

A temperature difference drives a current, and a current carries heat: these coupled flows are the basis of thermoelectric generators, Peltier coolers and thermal management in chips, where heat removal limits performance. At the nanoscale, both electrons and phonons carry heat, both can be described by Landauer-type formulas, and interfaces and resonances can be engineered to separate them. This module extends the transport toolkit from charge to heat.

## 15.1 Onsager relations and the Landauer coefficients

Near equilibrium, the charge current $I$ and the heat current $J$ respond linearly to the voltage $\Delta V$ and the temperature difference $\Delta T$ across a conductor:

$$\begin{pmatrix}I\\ J\end{pmatrix} = \begin{pmatrix}G & GS\\ \Pi G & \kappa + \Pi GS\end{pmatrix}\begin{pmatrix}\Delta V\\ \Delta T\end{pmatrix},$$

which defines the electrical conductance $G$, the **Seebeck coefficient** $S = -\Delta V/\Delta T|_{I=0}$, the **Peltier coefficient** $\Pi = J/I|_{\Delta T=0}$ and the thermal conductance $\kappa$ at zero current. **Onsager reciprocity** (microscopic reversibility) gives the Kelvin relation $\Pi = TS$.

For non-interacting electrons with transmission $\mathcal T(E)$, the Landauer approach gives all of them from the integrals

$$L_n = \frac{2}{h}\int dE\,\mathcal T(E)\,(E - \mu)^n\Big(-\frac{\partial f}{\partial E}\Big),$$

$$G = e^2L_0,\qquad S = -\frac{1}{eT}\frac{L_1}{L_0},\qquad \kappa_e = \frac1T\Big(L_2 - \frac{L_1^2}{L_0}\Big).$$

$L_0$ counts carriers at the Fermi level, $L_1$ measures the asymmetry of transport above versus below $\mu$ (electrons above carry heat one way, holes below the other), and $L_2$ is the heat-carrying spread. `qt.onsager` evaluates them for any $\mathcal T(E)$.

:::quiz single
A material's transmission is symmetric about $\mu$: $\mathcal T(\mu + \epsilon) = \mathcal T(\mu - \epsilon)$. What is its Seebeck coefficient?
- [x] Zero
- [ ] $k_B/e$
- [ ] It depends on temperature only
- [ ] Infinite
> $L_1 = \int\mathcal T(E)(E - \mu)(-\partial f/\partial E)dE$ is odd under $E - \mu\to\mu - E$ when $\mathcal T$ is even, so $L_1 = 0$ and $S = 0$. Electrons and holes carry heat in opposite directions in equal amounts. A large Seebeck coefficient requires strong electron–hole asymmetry: a band edge or a sharp resonance near $\mu$.
:::

## 15.2 The Mott formula and the Wiedemann–Franz law

When $\mathcal T(E)$ varies slowly on the scale of $k_BT$, Sommerfeld expansion of the $L_n$ gives two classic results:

$$S\approx-\frac{\pi^2k_B^2T}{3e}\frac{d\ln\mathcal T(E)}{dE}\Big|_\mu\quad(\text{Mott}),\qquad \frac{\kappa_e}{GT}\approx\mathcal L_0 = \frac{\pi^2}{3}\Big(\frac{k_B}{e}\Big)^2 = 2.44\times10^{-8}\ \mathrm{W\,\Omega/K^2}\quad(\text{Wiedemann–Franz}).$$

The Wiedemann–Franz law says that the same electrons carry charge and heat, so their ratio is universal. It holds for elastic scattering in Fermi liquids; violations signal inelastic processes (at intermediate temperatures in metals), sharp energy dependence of $\mathcal T$, or non-Fermi-liquid physics: hydrodynamic electrons in graphene violate it by a factor of more than 20 near charge neutrality (Crossno et al., *Science* 2016).

:::exercise Onsager coefficients, Mott and Wiedemann–Franz
Write `coefficients(Tfun, mu, kT)` returning `(G, S, kappa)` in natural units ($e = h = k_B = 1$, spin factor 2 as above: $L_n = 2\int\mathcal T(E)(E - \mu)^n(-\partial_Ef)\,dE$) by numerical integration on a grid of $\pm40k_BT$ around $\mu$. Then write `mott(Tfun, mu, kT)` returning the Mott estimate $S = -\frac{\pi^2kT}{3}\frac{\mathcal T'(\mu)}{\mathcal T(\mu)}$ (numerical derivative), and `lorenz(Tfun, mu, kT)` returning $\kappa/(GT)$ (with $T = kT$ in these units).

```python starter
import numpy as np

def coefficients(Tfun, mu, kT):
    return 0.0, 0.0, 0.0

def mott(Tfun, mu, kT):
    return 0.0

def lorenz(Tfun, mu, kT):
    return 0.0
```

```python solution
import numpy as np

def coefficients(Tfun, mu, kT):
    E = np.linspace(mu - 40 * kT, mu + 40 * kT, 40001)
    f = 1 / (np.exp((E - mu) / kT) + 1)
    w = f * (1 - f) / kT                                   # -df/dE
    T = Tfun(E)
    L = [2 * np.trapezoid(T * w * (E - mu) ** n, E) for n in range(3)]
    G = L[0]
    S = -L[1] / (kT * L[0])
    kappa = (L[2] - L[1] ** 2 / L[0]) / kT
    return G, S, kappa

def mott(Tfun, mu, kT):
    h = 1e-4
    dlnT = (np.log(Tfun(np.array([mu + h]))[0]) - np.log(Tfun(np.array([mu - h]))[0])) / (2 * h)
    return -np.pi ** 2 * kT / 3 * dlnT

def lorenz(Tfun, mu, kT):
    G, S, kappa = coefficients(Tfun, mu, kT)
    return kappa / (G * kT)
```

```python tests
import numpy as np
smooth = lambda E: 1.0 + 0.3 * E
check_close(coefficients(smooth, 0.0, 0.01)[1], mott(smooth, 0.0, 0.01), "Mott formula is exact for a linear T(E) to leading order", tol=1e-5)
check_close(lorenz(smooth, 0.0, 0.01), np.pi ** 2 / 3, "Wiedemann-Franz for a smooth transmission", tol=1e-3)
sharp = lambda E: 0.01 ** 2 / ((E - 0.02) ** 2 + 0.01 ** 2)
check(lorenz(sharp, 0.0, 0.02) < 0.5 * np.pi ** 2 / 3, "a sharp resonance violates Wiedemann-Franz (acts as an energy filter)")
check(coefficients(sharp, 0.0, 0.02)[1] < 0, "level above mu: electrons dominate, S < 0")
```

**Line by line.** The weights $-\partial f/\partial E = f(1 - f)/k_BT$ are computed on a grid wide enough for the tails; the three moments give $G$, $S$ and $\kappa$ by the formulas above (the factor 2 is spin). For a linear transmission, the Sommerfeld expansion is exact at this order and Mott agrees. The Lorenz number of a smooth transmission is $\pi^2/3$ in units of $(k_B/e)^2$. A narrow resonance of width much smaller than $k_BT$ transmits electrons only in a narrow energy window: heat and charge become proportional (each electron carries energy $\approx\varepsilon_0 - \mu$), so $\kappa$ at zero current is strongly suppressed and the Lorenz number falls far below $\pi^2/3$.
:::

## 15.3 The figure of merit

A thermoelectric generator's efficiency at maximum power is set by the dimensionless **figure of merit**

$$ZT = \frac{S^2GT}{\kappa_e + \kappa_{ph}},\qquad \eta_{max} = \eta_C\,\frac{\sqrt{1 + ZT} - 1}{\sqrt{1 + ZT} + T_c/T_h}.$$

The best bulk materials (Bi₂Te₃ near room temperature, PbTe, SnSe at high temperature) reach $ZT\approx1$–2.6. Two strategies follow from the Landauer picture:

- **Band engineering**: Mahan and Sofo (1996) showed that, at fixed lattice thermal conductance, the best transmission is a **delta function** a few $k_BT$ from $\mu$: a perfect energy filter with $\kappa_e\to0$. Resonant levels, quantum dots and molecules approximate it.
- **Phonon engineering**: nanostructuring, interfaces and soft, anharmonic lattices reduce $\kappa_{ph}$ more than the electrical conductivity ("phonon glass, electron crystal").

:::widget thermo
:::

## 15.4 Phonons as heat carriers

Lattice vibrations carry heat. In the harmonic approximation, atoms of mass $m_i$ displaced by $u_i$ obey $m_i\ddot u_i = -\sum_jK_{ij}u_j$ with the force-constant matrix $K$. Writing $\tilde u_i = \sqrt{m_i}u_i$ gives the **dynamical matrix** $D = M^{-1/2}KM^{-1/2}$, whose eigenvalues are $\omega^2$. Phonon transport is a scattering problem for this wave equation, and the Landauer formula carries over with bosonic occupations (Rego and Kirczenow, 1998):

$$J = \int_0^\infty\frac{d\omega}{2\pi}\,\hbar\omega\,\mathcal T_{ph}(\omega)\big[n_B(\omega, T_L) - n_B(\omega, T_R)\big],\qquad \kappa_{ph} = \int_0^\infty\frac{d\omega}{2\pi}\hbar\omega\,\mathcal T_{ph}(\omega)\frac{\partial n_B}{\partial T}.$$

At low temperature, only long-wavelength acoustic modes with $\mathcal T = 1$ per channel are excited, and each channel carries the universal **quantum of thermal conductance**

$$\kappa_0 = \frac{\pi^2k_B^2T}{3h}\approx9.46\times10^{-13}\,T\ \mathrm{W/K^2},$$

measured in suspended nanobeams (Schwab et al., *Nature* 2000). It is the same for electrons, photons and phonons per channel, because it depends only on the 1D channel's density of states and velocity cancelling, as in Module 01.

**Phonon NEGF.** The machinery of Modules 08–09 applies with $E\to\omega^2$: the phonon Green's function $G(\omega) = [(\omega + i\eta)^2 - D - \Pi_L - \Pi_R]^{-1}$, lead self-energies $\Pi$ from surface Green's functions of semi-infinite crystals, and $\mathcal T_{ph} = \mathrm{Tr}[\Lambda_LG\Lambda_RG^\dagger]$ with $\Lambda = i(\Pi - \Pi^\dagger)$. This **atomistic Green's function** (AGF) method (Mingo and Yang, 2003; Zhang, Wang et al.) computes the thermal boundary conductance of interfaces, which dominates heat flow in nanostructures and power devices. Anharmonic phonon–phonon scattering adds self-energies (Module 24's methods), or is treated with the Boltzmann equation using third-order force constants from DFT (ShengBTE, phono3py), which predicts bulk thermal conductivities within 10–20 %.

:::exercise The quantum of thermal conductance
Write `kappa_ballistic(T_K, n_channels=1, omega_max=None)` returning the ballistic phonon thermal conductance in W/K for `n_channels` perfectly transmitting channels, by integrating $\kappa = \int_0^{\omega_{max}}\frac{d\omega}{2\pi}\hbar\omega\frac{\partial n_B}{\partial T}$ numerically (with $\omega_{max}$ in rad/s; `None` means effectively infinite, use $60k_BT/\hbar$). Check the low-temperature limit $\kappa_0 = \pi^2k_B^2T/3h$ and the saturation at high $T$ when $\omega_{max}$ is finite ($\kappa\to k_B\omega_{max}/2\pi$ per channel, the classical limit).

```python starter
import numpy as np

def kappa_ballistic(T_K, n_channels=1, omega_max=None):
    return 0.0
```

```python solution
import numpy as np

HBAR, KB, H = 1.054571817e-34, 1.380649e-23, 6.62607015e-34

def kappa_ballistic(T_K, n_channels=1, omega_max=None):
    wmax = 60 * KB * T_K / HBAR if omega_max is None else omega_max
    w = np.linspace(1e-6 * wmax, wmax, 200001)
    x = HBAR * w / (KB * T_K)
    dndT = x / T_K * np.exp(x) / np.expm1(x) ** 2          # d n_B / dT
    return n_channels * np.trapezoid(HBAR * w * dndT, w) / (2 * np.pi)
```

```python tests
import numpy as np
k0 = lambda T: np.pi ** 2 * 1.380649e-23 ** 2 * T / (3 * 6.62607015e-34)
check_close(kappa_ballistic(1.0) / k0(1.0), 1.0, "quantum of thermal conductance at 1 K", tol=1e-4)
check_close(kappa_ballistic(0.1, 4) / k0(0.1), 4.0, "four channels (a nanobeam's four acoustic modes)", tol=1e-3)
wmax = 2 * np.pi * 1e12                                    # 1 THz cutoff
classical = 1.380649e-23 * wmax / (2 * np.pi)
check_close(kappa_ballistic(3000.0, 1, wmax) / classical, 1.0, "high T: classical limit k_B omega_max / 2 pi", tol=2e-2)
```

**Line by line.** $\partial n_B/\partial T = \frac{x}{T}\frac{e^x}{(e^x - 1)^2}$ with $x = \hbar\omega/k_BT$; `expm1` keeps precision at small $x$. Integrating $\hbar\omega\,\partial n_B/\partial T$ over all frequencies gives $\frac{\pi^2k_B^2T}{3h}$ exactly, about 1 pW/K at 1 K. With a finite bandwidth (a real phonon branch ends at the zone boundary), at high temperature every mode carries $k_B$ of heat capacity and the conductance saturates at $k_B\omega_{max}/2\pi$ per channel: the classical limit, which is why the ballistic thermal conductance of a nanowire stops growing with temperature.
:::

## 15.5 Spin caloritronics

Heat can drive spin currents. In the **spin Seebeck effect** (Uchida et al., 2008, 2010) a temperature gradient across a ferromagnet, even an insulator such as YIG, pumps magnons into an adjacent Pt layer, where the inverse spin Hall effect converts the spin current into a voltage. The **spin-dependent Seebeck effect**, the **spin Peltier effect** and thermal spin-transfer torques complete the picture (Bauer, Saitoh and van Wees, *Nature Materials* 2012). The **anomalous Nernst effect**, a transverse voltage from a heat current in magnets, is governed by the Berry curvature at the Fermi level (Module 13) and is large in topological magnets such as Co₂MnGa and Fe₃Ga.

:::quiz multi
Which strategies can increase the figure of merit $ZT$?
- [x] Introducing a sharp feature in the electronic transmission a few $k_BT$ from $\mu$
- [x] Scattering phonons at interfaces more strongly than electrons
- [ ] Increasing the Lorenz number
- [x] Using soft, strongly anharmonic lattices with low phonon thermal conductivity
> Energy filtering raises $S$ and lowers the electronic heat leak (a small Lorenz number helps, not a large one). Nanostructured and anharmonic materials (SnSe, Cu₂Se, skutterudites with rattlers) cut $\kappa_{ph}$. The challenge is to do both without destroying $G$.
:::

## Challenge questions

1. **Kelvin relation from Landauer.** Show that the Landauer expressions give $\Pi = TS$.

:::answer Answer
Take the electron charge as $-e$ and a voltage $\Delta V$ that raises $\mu_L$ relative to $\mu_R$ by $-e\Delta V$. Linearising $f_L - f_R\approx(-\partial f/\partial E)(-e\Delta V)$, the charge current is $I = -e\cdot\frac2h\int\mathcal T(f_L - f_R)dE = e^2L_0\Delta V$ and the heat current is $J = \frac2h\int\mathcal T(E - \mu)(f_L - f_R)dE = -eL_1\Delta V$. Hence $\Pi = J/I = -L_1/(eL_0)$. The Seebeck coefficient defined above is $S = -L_1/(eTL_0)$, so $TS = -L_1/(eL_0) = \Pi$. Onsager reciprocity is automatic in the Landauer formalism because the same $\mathcal T(E)$ governs both flows.
:::

2. **Best thermoelectric.** For $\mathcal T(E) = \tau\,\delta(E - E_0)$ and $\kappa_{ph} = 0$, show that $\kappa_e = 0$ at zero current and that $ZT\to\infty$.

:::answer Answer
With a delta function, $L_n = \frac{2}{h}\tau(E_0 - \mu)^nw(E_0)$ where $w = -\partial f/\partial E$. Then $L_2 - L_1^2/L_0 = \frac2h\tau w[(E_0 - \mu)^2 - (E_0 - \mu)^2] = 0$: every transmitted electron carries exactly the energy $E_0 - \mu$, so no heat flows without charge. $ZT = S^2GT/\kappa_e$ diverges; the efficiency approaches Carnot as the current vanishes (and the power with it). Real devices trade efficiency against power by giving the level a finite width.
:::

3. **Thermal boundary resistance.** A 1D chain of masses $m_1$ joined to a chain of masses $m_2$ with the same springs: estimate the low-frequency phonon transmission.

:::answer Answer
At low frequency both chains are elastic strings with impedances $Z_i = \sqrt{Km_i}$ (per unit length, with the same spacing). The acoustic mismatch model gives $\mathcal T = \frac{4Z_1Z_2}{(Z_1 + Z_2)^2}$, which for $m_2 = 4m_1$ is $\frac{4\cdot2}{9} = 0.89$. At higher frequencies the heavier chain's band ends at $\omega_{max,2} = 2\sqrt{K/m_2}$, above which $\mathcal T = 0$: high-frequency phonons are reflected entirely, which dominates the thermal boundary resistance at high temperature. The project computes this exactly.
:::

## Plan your project: phonon NEGF of an interface

You will compute phonon transport through a 1D mass-spring chain with an interface between two materials and an isotopic defect, using the atomistic Green's function method: the phonon transmission $\mathcal T(\omega)$, the thermal conductance from 1 K to 1000 K, and the thermal boundary conductance compared with the acoustic mismatch model.

**What to build.**

1. Semi-infinite chains of masses $m_L = 1$ and $m_R = 3$ (in units of 28 amu, silicon-like), spring constant $K = 1$ (in units of 30 N/m, which puts the light chain's cutoff near 10 THz), and a device region of 20 sites with an optional heavy defect mass.
2. The lead surface Green's functions in $\omega^2$: for a chain with $D_{00} = 2K/m$, $D_{01} = -K/m$, the 1D analytic form, and the coupling across the interface $-K/\sqrt{m_Lm_R}$ in mass-weighted coordinates.
3. $\mathcal T(\omega)$ from the Caroli formula with $\omega^2$ in place of $E$.
4. $\kappa(T)$ from the phonon Landauer formula and the conductance quantum at low $T$.

**Plan before you code.** Why do mass-weighted coordinates make the problem look like electronic tight binding? Which frequencies can cross from the light to the heavy chain? Why does $\kappa$ saturate at high $T$?

**Milestones.** (1) Perfect chain: $\mathcal T = 1$ for $\omega < 2\sqrt{K/m}$. (2) Interface transmission vs acoustic mismatch. (3) Defect resonances. (4) $\kappa(T)$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import surface_g_1d, caroli

HBAR, KB = 1.054571817e-34, 1.380649e-23
amu = 1.66053907e-27
m0, K0 = 28 * amu, 30.0                       # mass unit (Si-like), spring constant (N/m)
w0 = np.sqrt(K0 / m0)                          # frequency unit (rad/s)

def device_D(masses, K=1.0):
    """Mass-weighted dynamical matrix (units of w0^2) of a chain segment with nearest-neighbour springs K."""
    m = np.asarray(masses, dtype=float)
    n = len(m)
    Kmat = np.diag(np.full(n, 2 * K)) - K * np.eye(n, k=1) - K * np.eye(n, k=-1)
    return Kmat / np.sqrt(np.outer(m, m))

def lead_pi(w2, m_lead, m_edge, K=1.0):
    """Self-energy of a semi-infinite chain of masses m_lead coupled by K to a device atom of mass m_edge.
    In w^2 language the lead is a TB chain with on-site 2K/m and hopping -K/m; the coupling is -K/sqrt(m_lead m_edge)."""
    t = K / m_lead
    g = surface_g_1d(w2 + 1e-12j, eps=2 * K / m_lead, t=t)
    c = K / np.sqrt(m_lead * m_edge)
    return c * c * g

def transmission(w, masses, mL, mR):
    D = device_D(masses)
    n = len(masses)
    w2 = w * w
    PL = np.zeros((n, n), complex); PL[0, 0] = lead_pi(w2, mL, masses[0])
    PR = np.zeros((n, n), complex); PR[-1, -1] = lead_pi(w2, mR, masses[-1])
    # the device's first and last atoms also feel the springs to the leads: already in D's 2K diagonal
    return caroli(D, w2, PL, PR)

ws = np.concatenate([np.geomspace(1e-5, 0.05, 300), np.linspace(0.05, 2.2, 400)[1:]])   # units of w0; fine at low w for low T
cases = {"perfect light chain": ([1.0] * 20, 1.0, 1.0),
         "interface 1 | 3": ([1.0] * 10 + [3.0] * 10, 1.0, 3.0),
         "light chain + heavy defect": ([1.0] * 9 + [4.0] + [1.0] * 10, 1.0, 1.0)}
Tw = {}
for name, (masses, mL, mR) in cases.items():
    Tw[name] = np.array([transmission(w, masses, mL, mR) for w in ws])
    print(f"{name:28s} T at w = 0.2, 0.8, 1.1, 1.5, 1.9 w0:",
          np.round(np.interp([0.2, 0.8, 1.1, 1.5, 1.9], ws, Tw[name]), 3))
Z1, Z2 = 1.0, np.sqrt(3.0)
print("acoustic mismatch estimate for 1|3:", round(4 * Z1 * Z2 / (Z1 + Z2) ** 2, 3))

def kappa(T_K, T):
    x = HBAR * ws * w0 / (KB * T_K)
    dndT = x / T_K * np.exp(x) / np.expm1(x) ** 2
    return np.trapezoid(HBAR * ws * w0 * T * dndT, ws * w0) / (2 * np.pi)

k0 = lambda T_K: np.pi ** 2 * KB ** 2 * T_K / (3 * 6.62607015e-34)
for T_K in (1, 10, 100, 300, 1000):
    vals = {k: kappa(T_K, Tw[k]) for k in Tw}
    print(f"T = {T_K:5d} K: kappa/kappa0 = " + "  ".join(f"{k.split()[0]} {v / k0(T_K):.3f}" for k, v in vals.items()))
```

**Mass-weighted coordinates.** With $\tilde u_i = \sqrt{m_i}u_i$, Newton's equations become $\omega^2\tilde u = D\tilde u$ with a symmetric $D$: an eigenproblem of exactly the tight-binding form, with $\omega^2$ playing the role of energy. A uniform chain has "on-site" $2K/m$ and "hopping" $-K/m$, so its band is $0\le\omega^2\le4K/m$, i.e. $\omega\le2\sqrt{K/m}$.

**Leads and interface.** The analytic surface Green's function of Module 08 gives each lead's self-energy in $\omega^2$, with the coupling to the first device atom $-K/\sqrt{m_{lead}m_{edge}}$ in mass-weighted form. The device matrix already contains the spring to the lead in its diagonal $2K/m$.

**Results.** The perfect light chain transmits $\mathcal T = 1$ up to its cutoff $\omega = 2\omega_0$ and 0 above. The interface with a three-times heavier chain transmits about 0.93 at low frequency, matching the acoustic-mismatch estimate $4Z_1Z_2/(Z_1 + Z_2)^2$, falls with frequency, and vanishes above the heavy chain's cutoff $2\omega_0/\sqrt3 = 1.15\omega_0$: high-frequency phonons of the light side cannot enter the heavy side. The heavy defect scatters high-frequency phonons strongly (Rayleigh-like at low $\omega$, strong near the band edge).

**Thermal conductance.** At 1 K only $\omega\ll\omega_0$ phonons are excited and every chain carries one quantum, $\kappa = \kappa_0$ (times the low-frequency transmission). As $T$ grows, $\kappa/\kappa_0$ falls because $\kappa_0\propto T$ while $\kappa$ saturates once all modes are populated (the classical limit $k_B\omega_{max}/2\pi$). The interface sample saturates lowest, because only modes below the heavy-chain cutoff can cross: this is the thermal boundary resistance, the dominant resistance to heat flow in nanostructured thermoelectrics and in transistors with many interfaces.
:::

## The research frontier

- **Thermal transport at the quantum limit**: heat conductance quantised in electronic and phononic channels, single-molecule thermal conductance (Cui et al., *Science* 2019), and heat valves and diodes.
- **Anharmonicity from first principles**: four-phonon scattering, temperature-dependent phonons and wave-like (coherent) heat transport in complex crystals (Simoncelli, Marzari and Mauri, *Nature Physics* 2019).
- **Molecular thermoelectrics**: quantum interference in molecules to engineer sharp transmission features for high ZT (Finch, García-Suárez and Lambert, *PRB* 2009); measurement of Peltier cooling in single-molecule junctions.

**Read next.** Datta, *Lessons from Nanoelectronics*, Part B. Dubi and Di Ventra, "Heat flow and thermoelectricity in atomic and molecular junctions", *Rev. Mod. Phys.* 83, 131 (2011). Wang, Wang and Lü, "Quantum thermal transport in nanostructures", *Eur. Phys. J. B* 62, 381 (2008). Mahan and Sofo, *PNAS* 93, 7436 (1996).
