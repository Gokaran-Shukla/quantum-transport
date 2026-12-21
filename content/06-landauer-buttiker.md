---
title: "The Scattering Matrix and the Landauer Formula"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 8 h
summary: Landauer's formula derived properly, for many channels. Leads, transverse modes and propagating versus evanescent channels; the multichannel scattering matrix and its symmetries; the Landauer formula with transmission eigenvalues; the Fisher–Lee relation connecting S to the Green's function; Breit–Wigner and Fano resonances; incoherent versus coherent combination of scatterers; and the practical workflow used by Kwant and other codes. Project - a quantum point contact simulated on a tight-binding lattice with recursive Green's functions, from the potential landscape to the conductance staircase.
---

Module 01 introduced the Landauer formula with a one-channel argument. Real conductors have many channels, mix them when they scatter, and are attached to leads of finite width. This module builds the full **scattering approach**: the leads define the channels, the conductor is a scattering matrix between them, and the conductance is the sum of transmission eigenvalues. The bridge to the Green's-function methods of the rest of Part II is the Fisher–Lee relation, which expresses the scattering matrix through the retarded Green's function of the device.

## 6.1 Leads and channels

A **lead** is a semi-infinite, translation-invariant waveguide: a strip, a ribbon, a nanowire or a half-crystal. Separating the motion along the lead (coordinate $x$) from the transverse motion gives modes

$$\psi_{n,E}^\pm(x, \mathbf y) = \frac{1}{\sqrt{v_n}}\,\chi_n(\mathbf y)\,e^{\pm ik_nx},\qquad E = \epsilon_n + \frac{\hbar^2k_n^2}{2m}\ \ \text{(continuum)},$$

with transverse wavefunction $\chi_n$, transverse energy $\epsilon_n$ and velocity $v_n = \hbar k_n/m$. The $1/\sqrt{v_n}$ normalisation makes every mode carry the same current, so that $|$amplitude$|^2$ is a probability flux. At energy $E$:

- modes with $\epsilon_n < E$ are **propagating** (real $k_n$): these are the **channels**, $M(E)$ of them in each direction;
- modes with $\epsilon_n > E$ are **evanescent** ($k_n = i\kappa_n$): they decay away from the scatterer and carry no current, but they matter near the scatterer and must be kept in matching calculations.

On a lattice, the modes of a lead with unit-cell blocks $H_0$, $H_1$ follow from $[E - H_0 - H_1\lambda - H_1^\dagger\lambda^{-1}]\phi = 0$: propagating modes have $|\lambda| = 1$ ($\lambda = e^{ik}$), evanescent ones $|\lambda|\neq1$. Module 04 counted the propagating ones from the band structure.

## 6.2 The multichannel scattering matrix

For a two-terminal conductor with $M_L$ and $M_R$ channels, incoming amplitudes $a$ and outgoing amplitudes $b$ are related by an $(M_L + M_R)$-dimensional matrix

$$\begin{pmatrix}b_L\\b_R\end{pmatrix} = \begin{pmatrix}r & t'\\ t & r'\end{pmatrix}\begin{pmatrix}a_L\\a_R\end{pmatrix},$$

with $t$ an $M_R\times M_L$ matrix of amplitudes for transmission from left channel $m$ to right channel $n$.

- **Current conservation**: $S^\dagger S = 1$, so $r^\dagger r + t^\dagger t = 1$ and $t^\dagger t$ and $t't'^\dagger$ have the same eigenvalues.
- **Time-reversal symmetry** (no magnetic field, no magnetic order): $S = S^T$, the Onsager reciprocity of conductances.
- **Spin**: with spin–orbit coupling and time-reversal symmetry, Kramers degeneracy makes the transmission eigenvalues doubly degenerate.

**The Landauer formula.** Summing the transmitted flux over incoming channels, each fed by the reservoir distribution,

$$I = \frac{2e}{h}\int dE\,\mathrm{Tr}[t^\dagger t](E)\,[f_L(E) - f_R(E)],\qquad G = \frac{2e^2}{h}\sum_{n=1}^{M}T_n,$$

where the **transmission eigenvalues** $T_n\in[0,1]$ are the eigenvalues of $t^\dagger t$. They are the natural description of a conductor: each eigenchannel is an independent conduit with its own transmission. The conductance needs only their sum; the shot noise (Module 11) needs $\sum T_n(1 - T_n)$, and the full counting statistics need all of them.

:::quiz multi
A conductor has transmission eigenvalues $\{1, 1, 0.5, 0.01\}$. Which statements are true?
- [x] $G = 2.51\,G_0$
- [x] Two channels are fully open; they contribute no shot noise
- [ ] The conductor has exactly four propagating channels in each lead
- [x] Measuring $G$ alone cannot distinguish this set from $\{0.84, 0.84, 0.83\}$
> $G = G_0\sum T_n = 2.51G_0$. Open channels ($T = 1$) are noiseless. The leads may have more channels with $T_n = 0$ (closed ones are often omitted). The conductance is only the first moment of the distribution; noise or the conductance of an atomic contact in a superconducting state (multiple Andreev reflections, Scheer et al. 1997) reveal the individual $T_n$.
:::

## 6.3 The Fisher–Lee relation

Scattering matrices are hard to compute directly for complicated structures; Green's functions are easy (Module 08). Fisher and Lee (1981) related them. For a device described by a tight-binding Hamiltonian $H_D$ attached to leads with self-energies $\Sigma_{L,R}(E)$, the retarded Green's function is

$$G^R(E) = \big[E - H_D - \Sigma_L(E) - \Sigma_R(E)\big]^{-1},\qquad \Gamma_{L,R} = i\big(\Sigma_{L,R} - \Sigma_{L,R}^\dagger\big),$$

and the transmission amplitude between channels is

$$t_{nm} = i\sqrt{\hbar v_n}\sqrt{\hbar v_m}\,\langle\chi_n|G^R_{RL}|\chi_m\rangle\quad\Longrightarrow\quad T(E) = \mathrm{Tr}\big[\Gamma_LG^R\Gamma_RG^A\big],$$

the **Caroli formula**. $\Gamma_{L,R}$ are the coupling (broadening) matrices: their eigenvalues are $\hbar$ times the rates at which an electron in the device escapes into each lead, and in the mode basis $\Gamma = \sum_n\hbar v_n|\chi_n\rangle\langle\chi_n|$ on the surface. For a 1D chain, $\Gamma(E) = 2t\sin k$ is $\hbar v$ per lattice spacing. The Caroli formula is what `qt.caroli` computes, and it underlies every NEGF transport code (Transiesta, Smeagol, Kwant's Green's-function solver, Nanodcal, QuantumATK).

:::quiz single
For a single level $\varepsilon_0$ coupled to two leads with energy-independent broadenings $\Gamma_L$, $\Gamma_R$ (the wide-band limit), what does the Caroli formula give?
- [ ] $T = \Gamma_L\Gamma_R/(\Gamma_L + \Gamma_R)^2$, independent of energy
- [x] $T = \Gamma_L\Gamma_R/[(E - \varepsilon_0)^2 + (\Gamma_L + \Gamma_R)^2/4]$
- [ ] $T = 1$ at all energies within the band
- [ ] $T = \delta(E - \varepsilon_0)$
> With $\Sigma = -i\Gamma/2$, $G = 1/(E - \varepsilon_0 + i(\Gamma_L + \Gamma_R)/2)$, and $T = \Gamma_L|G|^2\Gamma_R$: the Breit–Wigner Lorentzian of Module 02, now derived in two lines. The peak value $4\Gamma_L\Gamma_R/(\Gamma_L+\Gamma_R)^2$ is 1 only for symmetric coupling.
:::

:::widget resonant
:::

:::exercise Caroli formula for a chain with an impurity
Using `qt.chain` and `qt.lead_self_energy_1d`, write `T_impurity(E, U, N=5)` that returns the transmission through an $N$-site chain (hopping 1) whose middle site has on-site energy `U`, attached to ideal 1D leads, by evaluating $\mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ yourself (do not call `qt.caroli`). Compare with the analytic result of Module 02, $T = \frac{4 - E^2}{4 - E^2 + U^2}$.

```python starter
import numpy as np
from qt import chain, lead_self_energy_1d

def T_impurity(E, U, N=5):
    return 1.0
```

```python solution
import numpy as np
from qt import chain, lead_self_energy_1d

def T_impurity(E, U, N=5):
    eps = np.zeros(N); eps[N // 2] = U
    H = chain(N, eps, 1.0)
    sL = lead_self_energy_1d(E, N, side="left")
    sR = lead_self_energy_1d(E, N, side="right")
    G = np.linalg.inv((E + 1e-12j) * np.eye(N) - H - sL - sR)
    gL = 1j * (sL - sL.conj().T)
    gR = 1j * (sR - sR.conj().T)
    return float(np.real(np.trace(gL @ G @ gR @ G.conj().T)))
```

```python tests
import numpy as np
for E in (-1.5, 0.0, 0.7):
    for U in (0.5, 2.0):
        check_close(T_impurity(E, U), (4 - E * E) / (4 - E * E + U * U), f"E = {E}, U = {U}", tol=1e-8)
check_close(T_impurity(0.3, 0.0, 9), 1.0, "a clean chain transmits perfectly", tol=1e-9)
check(T_impurity(2.5, 1.0) < 1e-12, "outside the lead band nothing propagates")
```

**Line by line.** The device is the chain with the impurity in the middle; `lead_self_energy_1d` places the analytic surface Green's function of a semi-infinite chain, times $t_c^2$, on the first or last site. The broadening matrices are the anti-Hermitian parts of the self-energies, and the Caroli trace gives $T$. Only the end sites couple to leads, so the trace reduces to $\Gamma_L\Gamma_R|G_{1N}|^2$. The result does not depend on $N$ or on where the impurity sits, because the clean parts of the chain are perfectly matched to the leads.
:::

## 6.4 Fano resonances

When a discrete level is coupled to a continuum **in parallel** with a direct path (instead of in series), the two paths interfere and the transmission takes the **Fano** form (Fano, 1961):

$$T(E) = T_0\,\frac{(\epsilon + q)^2}{\epsilon^2 + 1},\qquad \epsilon = \frac{E - E_r}{\Gamma/2},$$

with an asymmetry parameter $q$ fixed by the ratio of the resonant and direct amplitudes. $q\to\infty$ gives a Breit–Wigner peak, $q = 0$ a symmetric dip (an **antiresonance**, where $T = 0$ exactly), and intermediate $q$ an asymmetric line shape. The simplest example is a chain with a **side-coupled** level: a site of energy $\varepsilon_d$ attached to site 0 of the chain with hopping $\tau$. Integrating it out adds a self-energy $\tau^2/(E - \varepsilon_d)$ to site 0, an impurity that diverges at $E = \varepsilon_d$: transmission vanishes exactly there. Fano resonances appear in quantum dots in Aharonov–Bohm rings, molecules with pendant groups (destructive quantum interference, Module 29), and photonic structures.

:::widget fano
:::

:::exercise Fano antiresonance of a side-coupled level
A chain (hopping 1) has a single level $\varepsilon_d$ attached to site 0 with hopping $\tau$. Write `T_side(E, ed, tau)` using the effective on-site energy $U(E) = \tau^2/(E - \varepsilon_d)$ on site 0 and the single-impurity result $T = \frac{4 - E^2}{4 - E^2 + U(E)^2}$. Then write `antiresonance_energy(ed, tau)` returning the energy where $T = 0$.

```python starter
import numpy as np

def T_side(E, ed, tau):
    return 1.0

def antiresonance_energy(ed, tau):
    return 0.0
```

```python solution
import numpy as np

def T_side(E, ed, tau):
    E = np.asarray(E, dtype=float)
    U = tau ** 2 / (E - ed)
    return (4 - E ** 2) / (4 - E ** 2 + U ** 2)

def antiresonance_energy(ed, tau):
    return ed
```

```python tests
import numpy as np
from qt import transmission_device, chain, lead_self_energy_1d
check_close(T_side(0.31, 0.3, 0.4), (4 - 0.31**2) / (4 - 0.31**2 + (0.16 / 0.01) ** 2), "formula", tol=1e-9)
check(T_side(0.3 + 1e-9, 0.3, 0.4) < 1e-6, "T vanishes at E = ed")
check_close(antiresonance_energy(0.3, 0.4), 0.3, "the antiresonance sits at the level energy, independent of tau")
# compare with a full calculation: 3-site chain + side site (index 3) attached to site 1
H = chain(3, 0, 1.0); H = np.pad(H, ((0, 1), (0, 1))).astype(complex); H[3, 3] = 0.3; H[1, 3] = H[3, 1] = -0.4
def sL(E):
    S = np.zeros((4, 4), complex); S[:3, :3] = lead_self_energy_1d(E, 3, side="left"); return S
def sR(E):
    S = np.zeros((4, 4), complex); S[:3, :3] = lead_self_energy_1d(E, 3, side="right"); return S
Es = np.array([-1.2, 0.0, 0.5, 1.1])
check_close(T_side(Es, 0.3, 0.4), transmission_device(H, sL, sR, Es), "agrees with the full Green's-function calculation", tol=1e-8)
```

**Line by line.** Eliminating the side level from the Schrödinger equation, $(E - \varepsilon_d)\psi_d = -\tau\psi_0$, and substituting into the equation for site 0 gives an extra term $\frac{\tau^2}{E - \varepsilon_d}\psi_0$: an energy-dependent impurity potential. The impurity formula from Module 02 then gives the Fano line shape. At $E = \varepsilon_d$ the effective potential is infinite and the wave is perfectly reflected, for any coupling $\tau$; $\tau$ sets the width of the dip. The last test builds the full four-site device and checks the formula against the Caroli formula: integrating out a site is exact.
:::

## 6.5 Coherent and incoherent combination

Two scatterers in series combine coherently through the composition rule of Module 02, with interference between multiple reflections. If the phase is randomised between them (by inelastic scattering, or by averaging over many configurations), the **probabilities** combine instead:

$$T_{12} = \frac{T_1T_2}{1 - R_1R_2}\quad\Longleftrightarrow\quad\frac{1 - T_{12}}{T_{12}} = \frac{1 - T_1}{T_1} + \frac{1 - T_2}{T_2}.$$

The quantity $(1-T)/T$, the "scatterer resistance" in units of $h/2e^2$, is additive: this is Ohm's law for incoherent scatterers. With $N$ identical scatterers, $T_N = \frac{T}{T + N(1 - T)}\approx\frac{\ell}{L + \ell}$ with $\ell = T/(1-T)$ in units of the scatterer spacing: the Drude decay $1/L$. Coherent combination of the same scatterers gives instead $\langle\ln T_N\rangle\propto -N$: exponential localisation (Module 12). Which of the two you observe depends on the ratio $L/\ell_\varphi$.

:::quiz single
Ten identical scatterers, each with $T = 0.9$, are placed in series with phase randomisation between them. What is the total transmission?
- [ ] $0.9^{10} = 0.35$
- [x] $0.47$
- [ ] $0.9$
- [ ] $0.09$
> $(1-T)/T = 1/9$ per scatterer, so the total is $10/9$ and $T_{10} = 1/(1 + 10/9) = 9/19 = 0.47$. The product $0.9^{10}$ ignores the multiple reflections that send electrons back through scatterers they already passed.
:::

## 6.6 The practical workflow

Modern codes such as Kwant (Groth et al., 2014) follow the same steps that you will implement in the project:

1. **Build the system**: sites, orbitals, on-site energies and hoppings (including Peierls phases and spin–orbit terms), on a finite scattering region.
2. **Attach leads**: translation-invariant semi-infinite systems defined by one unit cell ($H_0$) and its coupling ($H_1$).
3. **Compute lead modes or self-energies**: by mode matching (Kwant), decimation (`qt.decimation`) or analytic formulas.
4. **Solve for the scattering states or the Green's function**: sparse linear algebra (Kwant uses MUMPS) or the recursive Green's function method (Module 10), which treats the device slice by slice in $O(N_x\,M^3)$ time.
5. **Extract** $S$, $T(E)$, local densities, current densities and their averages over disorder or energy.

The conductance staircase of a quantum point contact is the canonical first calculation.

## Challenge questions

1. **Reciprocity.** Use $S = S^T$ to show that the two-terminal conductance is symmetric in magnetic field, $G(B) = G(-B)$, even though $S(B)\neq S^T(B)$ in a field. (Hint: Onsager–Casimir gives $S(B) = S^T(-B)$.)

:::answer Answer
With a field, time reversal maps $S(B)$ to $S^T(-B)$, so $t'(B) = t^T(-B)$. Then $\mathrm{Tr}[t^\dagger t](B) = \mathrm{Tr}[t'^\dagger t'](B)$ by unitarity, and $\mathrm{Tr}[t'^\dagger t'](B) = \mathrm{Tr}[(t^T)^\dagger t^T](-B) = \mathrm{Tr}[t^*t^T](-B) = \mathrm{Tr}[t^\dagger t](-B)$ (trace is invariant under transposition). So $G(B) = G(-B)$ for two terminals. Four-terminal resistances are not symmetric; instead $R_{mn,kl}(B) = R_{kl,mn}(-B)$ (Büttiker, 1986), Module 07.
:::

2. **Wide-band limit.** When is it accurate to replace $\Sigma(E)$ by a constant $-i\Gamma/2$? Estimate the error for a molecule level 1 eV from the band centre of a gold lead modelled as a chain with $t = 5$ eV.

:::answer Answer
The wide-band limit needs $\Sigma(E)$ to vary slowly over the energy range of interest: the lead's band must be much wider than the level broadening and the bias window. For a chain, $\Sigma(E) = t_c^2g(E)$ with $g = (E - i\sqrt{4t^2 - E^2})/2t^2$. At $E = 1$ eV with $t = 5$ eV, $\mathrm{Re}\,g = 0.02$ eV⁻¹ and $\mathrm{Im}\,g = -0.196$ eV⁻¹ versus $-0.2$ at the band centre: a 2 % change in $\Gamma$ and a small real shift $t_c^2\cdot0.02$ of the level. The approximation is good for gold's $s$ band but fails near band edges or for $d$-band features of transition-metal electrodes.
:::

3. **Evanescent modes matter.** A potential step in a 2D strip couples the propagating mode to evanescent modes. Explain why truncating to propagating modes only violates current conservation in mode matching.

:::answer Answer
Matching $\psi$ and $\partial_x\psi$ across the step projects onto the transverse modes on both sides. Because the transverse profiles differ, a propagating mode on one side overlaps with all modes on the other, including evanescent ones. Evanescent modes carry no current individually, but they carry current in combination with propagating modes (cross terms), and they are needed to satisfy the boundary conditions. Dropping them leaves the matching equations overdetermined and the resulting $S$ non-unitary. Green's-function methods include them automatically through the self-energy.
:::

## Plan your project: a quantum point contact on a lattice

You will simulate a quantum point contact as experimental groups do with Kwant: a 2D tight-binding strip with a smooth saddle-point constriction, attached to wide leads, and compute the conductance staircase with the recursive Green's function method.

**What to build.**

1. A strip of $W_y = 30$ sites and $N_x = 60$ slices (hopping $t = 1$, lattice constant $a$), with a saddle potential $V(x, y) = V_g\,g(x)\,\big[1 + \alpha(y - y_c)^2\big]$ and $g(x) = e^{-(x - x_c)^2/2\sigma^2}$.
2. Lead self-energies from decimation for the clean strip (`qt.lead_self_energy`), and the RGF transmission (`qt.rgf_transmission`) slice by slice.
3. $G(V_g)$ at fixed $E_F$ and $G(E_F)$ at fixed $V_g$; check that the clean strip gives integer $T = M(E)$.
4. The effect of a single impurity near the constriction on the plateaus.

**Plan before you code.** What makes plateaus flat (adiabatic constriction) versus oscillating (abrupt one)? How does the lattice dispersion differ from the continuum at the chosen Fermi energy? Why does RGF scale linearly with $N_x$?

**Milestones.** (1) Clean strip: integer transmission. (2) Pinch-off curve $G(V_g)$. (3) Smooth versus abrupt constriction. (4) Impurity.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import chain, lead_self_energy, rgf_transmission

Wy, Nx, t = 30, 60, 1.0
yc, xc = (Wy - 1) / 2, Nx / 2
H00 = chain(Wy, 0.0, t)                      # one lead slice: a transverse chain
H01 = -t * np.eye(Wy)                        # coupling between consecutive slices
coup = [H01] * (Nx - 1)

def slices(Vg, sigma=10.0, alpha=100.0 / Wy ** 2, impurity=None):
    out = []
    y = np.arange(Wy)
    for x in range(Nx):
        V = Vg * np.exp(-((x - xc) ** 2) / (2 * sigma ** 2)) * (1 + alpha * (y - yc) ** 2)
        if impurity is not None and x == impurity[0]:
            V = V.copy(); V[impurity[1]] += impurity[2]
        out.append(chain(Wy, V, t))
    return out

def G(E, Vg, **kw):
    sL = lead_self_energy(H00, H01.T, H01, E)    # left lead
    sR = lead_self_energy(H00, H01, H01.T, E)    # right lead
    return rgf_transmission(slices(Vg, **kw), coup, sL, sR, E)

EF = -3.2
print("clean strip T(EF) =", round(G(EF, 0.0), 6))
Vgs = np.arange(0.0, 0.8, 0.04)
def curve(**kw):
    return " ".join(f"{G(EF, Vg, **kw):5.2f}" for Vg in Vgs)
print("Vg:                  ", " ".join(f"{v:5.2f}" for v in Vgs))
print("smooth saddle        ", curve())
print("abrupt (sigma = 1.5) ", curve(sigma=1.5))
print("smooth + impurity    ", curve(impurity=(int(xc) + 5, int(yc) + 2, 1.5)))
```

**Geometry.** Each slice is a transverse chain of $W_y$ sites, and consecutive slices couple by $-t$ on every row, so the device Hamiltonian is block tridiagonal: exactly what RGF needs. The saddle potential rises with $V_g$ at the centre $x_c$ and grows quadratically across the strip, which narrows the region where electrons can pass.

**Leads.** The leads are the clean strip continued to $\pm\infty$; decimation of the semi-infinite stack gives the surface Green's function, and the self-energies are built as in Module 04. A clean strip must give an integer $T = M(E_F)$ (here 9 channels at $E_F = -3.2t$): if it does not, the lead coupling is wrong.

**RGF.** `rgf_transmission` sweeps from the left, building the Green's function of the left part with one slice added at a time, and accumulates $G_{1N}$; the cost is $N_x$ inversions of $W_y\times W_y$ matrices rather than one inversion of size $N_xW_y$.

**Results.** With the smooth saddle the conductance falls from 9 to 0 as $V_g$ rises, with flat plateaus at $2G_0$ and $1G_0$ (the last channels are the most widely spaced, so their plateaus are the longest), and quantised to better than 1 %. The abrupt constriction ($\sigma = 1.5$ slices) gives no plateaus at all, only a smooth decrease with a long tail: a short barrier transmits each mode partially over a wide range of energies instead of switching it on or off. An impurity of $1.5t$ just beside the constriction lowers the plateaus slightly (to about $1.93$ and $0.98\,G_0$) by backscattering the open channels, and lowers them more in dirtier samples, which is why experiments need clean, high-mobility 2DEGs. The "0.7 anomaly" seen in real QPCs at $0.7\,G_0$ is absent here: it is an interaction effect related to the Kondo physics of Module 31.
:::

## The research frontier

- **Electron quantum optics**: single-electron sources and quantum Hall edge channels used as beam splitters and interferometers (Bocquillon et al., *Science* 2013); scattering theory with time-dependent S-matrices (Floquet scattering).
- **Scattering theory for topological devices**: Majorana zero modes in nanowires show up as quantised zero-bias conductance $2e^2/h$ in normal–superconductor junctions; distinguishing them from trivial Andreev states is an active debate.
- **Large-scale scattering codes**: Kwant, Tkwant (time-dependent), and DFT-based codes now handle $10^5$-site devices with disorder averages.

**Read next.** Datta, *Electronic Transport in Mesoscopic Systems*, Chapters 2–3. Nazarov and Blanter, *Quantum Transport*, Chapter 1. Fisher and Lee, *PRB* 23, 6851 (1981). Groth, Wimmer, Akhmerov and Waintal, "Kwant: a software package for quantum transport", *New J. Phys.* 16, 063065 (2014).
