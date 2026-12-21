---
title: "Multi-terminal Transport and the Quantum Hall Effect"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 7 h
summary: Büttiker's generalisation of Landauer to many contacts. The multi-terminal formula and its sum rules; current and voltage probes; four-terminal resistances and their reciprocity; dephasing probes that make coherent transport incoherent; Landau levels and skipping orbits; edge states as one-way channels and the exact quantisation of the Hall resistance; the quantum spin Hall and quantum anomalous Hall effects in the same language; and nonlocal measurements. Project - a tight-binding Hall strip in a magnetic field, with Landau-level plateaus, chiral edge currents and Büttiker's analysis of the Hall bar.
---

Measurements use more than two contacts. A four-terminal measurement separates the voltage across a sample from the resistance of the wires and contacts; a Hall bar measures transverse voltages; nonlocal measurements send current through one pair of contacts and detect voltage at another. Büttiker (1986) showed that the Landauer formula extends naturally to any number of terminals. Applied to edge states in a magnetic field, the result explains why the quantum Hall resistance is quantised to one part in $10^{10}$, good enough to define the ohm.

## 7.1 The Büttiker formula

Contacts $p = 1, \ldots, N$ are reservoirs at electrochemical potentials $\mu_p$. Let $T_{qp}(E)$ be the total transmission from contact $p$ to contact $q$ (summed over channels). The current flowing **out of** contact $p$ into the sample is

$$I_p = \frac{2e}{h}\int dE\sum_q\big[T_{qp}(E)f_p(E) - T_{pq}(E)f_q(E)\big]\ \xrightarrow{\text{linear}}\ I_p = \frac{2e^2}{h}\sum_{q\neq p}\big(T_{qp}V_p - T_{pq}V_q\big),$$

using the sum rule $\sum_qT_{qp} = M_p - R_{pp} = \sum_qT_{pq}$ (current conservation and the absence of a net current at equilibrium). In matrix form $\mathbf I = \mathbf G\,\mathbf V$ with

$$G_{pp} = \frac{2e^2}{h}\sum_{q\neq p}T_{qp},\qquad G_{pq} = -\frac{2e^2}{h}T_{pq}\ (p\neq q),\qquad \sum_pG_{pq} = \sum_qG_{pq} = 0.$$

The zero row and column sums express charge conservation and gauge invariance (shifting all voltages together does nothing). To find resistances: fix the currents at the current contacts, set $I = 0$ at voltage probes, ground one contact, and solve for the remaining voltages. The course library's `qt.multiterminal(T, mu)` gives the currents for given potentials.

**Reciprocity.** With a magnetic field $B$, $T_{pq}(B) = T_{qp}(-B)$, which implies for four-terminal resistances $R_{mn,kl}(B) = R_{kl,mn}(-B)$: exchanging current and voltage contacts and reversing the field leaves the resistance unchanged (Büttiker, 1986), confirmed in mesoscopic rings.

:::quiz multi
Which properties hold for the conductance matrix $\mathbf G$ of an $N$-terminal conductor in linear response?
- [x] Each row sums to zero
- [x] Each column sums to zero
- [ ] It is symmetric in a magnetic field
- [x] It has a zero eigenvalue with eigenvector $(1, 1, \ldots, 1)$
> Column sums vanish by current conservation ($\sum_pI_p = 0$ for any $V$) and row sums by the absence of current when all voltages are equal. The vector of equal voltages is therefore a zero mode. In a field, $\mathbf G(B) = \mathbf G^T(-B)$, not $\mathbf G^T(B)$.
:::

:::exercise Solve a multi-terminal circuit
Write `four_terminal(T, I_in=1.0)` for a 4-terminal conductor with transmission matrix `T[p][q]` (from $q$ to $p$, in units of $2e^2/h$, conductance units with $2e^2/h = 1$). Current $I_{in}$ enters at contact 0 and leaves at contact 2; contacts 1 and 3 are voltage probes (zero current); contact 2 is grounded. Return the four potentials $(V_0, V_1, V_2 = 0, V_3)$.

```python starter
import numpy as np

def four_terminal(T, I_in=1.0):
    return np.zeros(4)
```

```python solution
import numpy as np

def four_terminal(T, I_in=1.0):
    T = np.asarray(T, dtype=float)
    N = len(T)
    G = -T.copy()
    np.fill_diagonal(G, 0.0)
    for p in range(N):
        G[p, p] = sum(T[q, p] for q in range(N) if q != p)
    keep = [0, 1, 3]                       # unknown voltages (contact 2 grounded)
    I = np.array([I_in, 0.0, 0.0])         # currents out of contacts 0, 1, 3 into the sample
    V = np.linalg.solve(G[np.ix_(keep, keep)], I)
    return np.array([V[0], V[1], 0.0, V[2]])
```

```python tests
import numpy as np
# ideal quantum Hall edge with nu channels: T[p+1][p] = nu (chiral, counterclockwise)
for nu in (1, 2, 3):
    T = np.zeros((4, 4))
    for p in range(4):
        T[(p + 1) % 4, p] = nu
    V = four_terminal(T)
    check_close(V[1] - V[3], 1.0 / nu, f"nu = {nu}: Hall resistance 1/nu", tol=1e-9)
    check_close(V[0] - V[1], 0.0, f"nu = {nu}: zero longitudinal resistance", tol=1e-9)
    check_close(V[0], 1.0 / nu, f"nu = {nu}: two-terminal resistance 1/nu", tol=1e-9)
T = np.ones((4, 4)) - np.eye(4)            # symmetric diffusive cross
V = four_terminal(T)
check_close(V[1], V[3], "symmetric sample: no Hall voltage", tol=1e-9)
```

**Line by line.** The diagonal of $\mathbf G$ is the total transmission out of each contact, the off-diagonal elements are $-T_{pq}$. Grounding contact 2 removes its row and column; the remaining $3\times3$ system with currents $(I, 0, 0)$ gives the voltages. For a chiral edge, current from contact 0 runs to contact 1, which floats at $V_0$; so does every contact downstream until the current is drained at contact 2. Then $V_1 = V_0$ (no longitudinal drop) while contact 3, downstream of the grounded contact, sits at 0: the Hall voltage is $V_1 - V_3 = I/\nu$ in units of $h/2e^2$, i.e. $R_H = h/\nu e^2$ for spin-resolved channels counted separately.
:::

## 7.2 Voltage probes and dephasing

A voltage probe is a contact that draws no net current: electrons that enter it are replaced by electrons emitted with the probe's own distribution, **with random phases**. A probe therefore destroys phase coherence for the fraction of electrons that visit it. Büttiker (1988) turned this into a model: attaching fictitious "dephasing probes" with coupling $\Gamma_\varphi$ to every site of a device turns coherent transport into incoherent transport and interpolates between Landauer (no probes) and Ohm's law (strong probes). The equivalent Green's-function picture is a self-energy $-i\Gamma_\varphi/2$ on every site plus the condition that no net current flows into it (the "D'Amato–Pastawski" model), a simple stand-in for electron–phonon scattering that Module 24 replaces with the real thing.

## 7.3 Landau levels and edge states

In a magnetic field $B$ perpendicular to a 2D electron gas, classical orbits are circles of cyclotron frequency $\omega_c = eB/m^*$, and quantum mechanically the energies form **Landau levels**

$$E_n = \hbar\omega_c\big(n + \tfrac12\big),\qquad \text{degeneracy } \frac{eB}{h}\ \text{per unit area per spin}.$$

The filling factor $\nu = nh/eB$ counts filled levels. In Landau gauge $\mathbf A = (-By, 0, 0)$, states are plane waves along $x$ centred at $y_0 = \ell_B^2k_x$ with magnetic length $\ell_B = \sqrt{\hbar/eB}$ (26 nm at 1 T). Near a sample edge, the confining potential bends the Landau levels up, so each level crosses $E_F$ at the edge: there it has a **dispersion** $dE/dk_x\neq0$ and carries current, in opposite directions on opposite edges. Classically, these are **skipping orbits** bouncing along the boundary.

Each filled Landau level contributes one **chiral edge channel** per edge: a one-way waveguide. Backscattering requires an electron to cross the whole sample to the opposite edge, which is exponentially suppressed in $W/\ell_B$. So edge channels transmit perfectly ($T = 1$) despite disorder, and Büttiker's formula with $T_{p+1,p} = \nu$ (all other $T = 0$) gives

$$R_{xy} = \frac{h}{\nu e^2},\qquad R_{xx} = 0$$

with $\nu$ counting spin-resolved channels. The plateaus persist over a range of $B$ because disorder localises the bulk states between Landau levels; $E_F$ moves through localised states without changing the number of edge channels. This is the integer quantum Hall effect (von Klitzing, Dorda and Pepper, 1980), and since 2019 $R_K = h/e^2 = 25\,812.807\ldots\,\Omega$ defines the SI ohm.

:::widget hallbar
:::

:::quiz single
In a Hall bar at $\nu = 2$, a defect lets 10 % of the current on each edge scatter to the opposite edge between contacts 1 and 2. What happens?
- [ ] Nothing: edge states are topologically protected against everything
- [x] $R_{xx}$ becomes nonzero and $R_{xy}$ deviates from $h/2e^2$
- [ ] Only $R_{xy}$ changes
- [ ] The Hall voltage vanishes
> Topological protection is against backscattering *within* an edge; a constriction or a defect that brings the edges close together allows inter-edge scattering. Then the contacts downstream no longer float at the source potential, $R_{xx}\neq0$, and the Hall resistance moves off the plateau. The widget's backscattering slider shows exactly this. Real devices avoid it by keeping the edges far apart compared with $\ell_B$.
:::

:::exercise Landau levels and filling
Write `landau_levels(B_tesla, mstar, n_max)` returning the first `n_max` Landau-level energies in meV, and `filling(n_cm2, B_tesla)` returning the filling factor $\nu = nh/eB$ for a sheet density in cm⁻² (counting spin-resolved levels, so $\nu = 2$ fills the lowest spin-degenerate level). Use $\hbar e/m_e = 0.11577$ meV/T.

```python starter
import numpy as np

def landau_levels(B_tesla, mstar, n_max):
    return np.zeros(n_max)

def filling(n_cm2, B_tesla):
    return 0.0
```

```python solution
import numpy as np

HBAR_E_OVER_ME = 0.11577          # meV per tesla: hbar * e / m_e
H_OVER_E = 4.135667696e-15        # flux quantum h/e in T m^2

def landau_levels(B_tesla, mstar, n_max):
    hw = HBAR_E_OVER_ME * B_tesla / mstar
    return hw * (np.arange(n_max) + 0.5)

def filling(n_cm2, B_tesla):
    n_m2 = n_cm2 * 1e4
    return n_m2 * H_OVER_E / B_tesla
```

```python tests
import numpy as np
check_close(landau_levels(1.0, 0.067, 3), 1.7279 * np.array([0.5, 1.5, 2.5]), "GaAs at 1 T: hbar w_c = 1.73 meV", tol=1e-3)
check_close(filling(2.4e11, 4.96), 2.0, "n = 2.4e11 cm^-2 at 4.96 T: nu = 2", tol=1e-2)
check(abs(filling(2.4e11, 9.92) - 1.0) < 0.01, "doubling B halves the filling")
check_close(landau_levels(10.0, 1.0, 1)[0], 0.5789, "free electron mass at 10 T", tol=1e-3)
```

**Line by line.** $\hbar\omega_c = \hbar eB/m^* = 0.11577\,\mathrm{meV}\times B/(m^*/m_e)$: 1.73 meV at 1 T in GaAs ($m^* = 0.067m_e$), so a few tesla and liquid-helium temperatures ($k_BT = 0.36$ meV at 4.2 K) separate the levels well. The density of flux quanta is $B/(h/e)$; dividing the electron density by it counts filled spin-resolved levels. A typical 2DEG density of $2.4\times10^{11}$ cm⁻² reaches $\nu = 2$ at 5 T.
:::

## 7.4 Topological edge transport without a field

The edge-state picture needs only chiral or helical edge modes, not a magnetic field.

- **Quantum anomalous Hall (QAH)**: a magnetic topological insulator (Cr- or V-doped (Bi,Sb)₂Te₃, MnBi₂Te₄) with Chern number $C$ has $|C|$ chiral edge modes at zero field, and $R_{xy} = h/Ce^2$ (Chang et al., *Science* 2013). The Haldane model of Module 13 is its lattice prototype.
- **Quantum spin Hall (QSH)**: a 2D topological insulator (HgTe quantum wells, WTe₂ monolayers) has a **helical** pair of edge modes, spin-up moving one way and spin-down the other, protected by time-reversal symmetry. In a Hall bar each edge has $T_{p+1,p} = T_{p,p+1} = 1$ (in units of $e^2/h$, spin resolved), and Büttiker's formula predicts a four-terminal resistance $R_{14,23} = h/4e^2$ and a two-terminal resistance $3h/2e^2$ in a six-terminal bar, the "smoking gun" measured by König et al. (*Science* 2007) and Roth et al. (*Science* 2009).

:::quiz single
For a QSH insulator in a 4-terminal square geometry with helical edges ($T_{p\pm1,p} = 1$ in units of $e^2/h$), current $I$ from contact 1 to 3, what is $R_{13,24}$ (voltage between 2 and 4)?
- [x] 0, by symmetry
- [ ] $h/e^2$
- [ ] $h/2e^2$
- [ ] $h/4e^2$
> With helical edges every contact is coupled symmetrically to both neighbours, so the floating probes 2 and 4 both sit at $(V_1 + V_3)/2$: no transverse voltage. The two-terminal resistance follows from $I_1 = \frac{e^2}{h}[(V_1 - V_2) + (V_1 - V_4)] = \frac{e^2}{h}V_1$ with $V_3 = 0$: $R_{13,13} = h/e^2$. The nonzero longitudinal resistances seen by König et al. arise because each contact equilibrates the counter-propagating channels, acting as a dephasing point between segments of helical edge.
:::

## Challenge questions

1. **Why are voltage contacts invasive?** A one-channel ballistic wire has a voltage probe attached in the middle. The junction splits every incoming electron equally between the two other contacts. Compute the resistance between the two ends of the wire.

:::answer Answer
Model the junction as a symmetric three-way splitter: an electron from either end goes into the probe with probability $\frac12$ and to the other end with $\frac12$; from the probe it goes to either end with $\frac12$. So $T_{21} = T_{12} = \frac12$, $T_{31} = T_{13} = T_{32} = T_{23} = \frac12$ (units of $G_0$). With $I_3 = 0$ the probe floats at $V_3 = (V_1 + V_2)/2$. Then $I_1 = G_0[T_{21}(V_1 - V_2) + T_{31}(V_1 - V_3)] = G_0[\frac12 + \frac14](V_1 - V_2)$, so $R = \frac{4}{3}\frac{h}{2e^2}$: the probe adds resistance. Half of the electrons that enter it lose their phase and are re-emitted in random directions, which is incoherent backscattering.
:::

2. **The Středa formula and plateaus.** Using $\sigma_{xy} = e\,\partial n/\partial B|_\mu$, show that a gap with $n = \nu eB/h$ at fixed $\mu$ gives $\sigma_{xy} = \nu e^2/h$.

:::answer Answer
If $\mu$ lies in a gap and $n = \nu\frac{eB}{h}$ (each of $\nu$ filled levels holds $eB/h$ states per area), then $\frac{\partial n}{\partial B}\big|_\mu = \frac{\nu e}{h}$, so $\sigma_{xy} = \frac{\nu e^2}{h}$. Streda's formula is the thermodynamic statement of Laughlin's gauge argument: threading a flux quantum pumps exactly $\nu$ electrons from one edge to the other.
:::

3. **Breakdown.** Estimate the Hall field at which the quantum Hall effect breaks down by inter-Landau-level tunnelling, by requiring the potential drop across a magnetic length to equal $\hbar\omega_c$.

:::answer Answer
Breakdown occurs when $eE_H\ell_B\approx\hbar\omega_c$, i.e. $E_H\approx\hbar\omega_c/(e\ell_B)$. For GaAs at 5 T, $\hbar\omega_c = 8.6$ meV and $\ell_B = 11.5$ nm, giving $E_H\approx7.5\times10^5$ V/m. Experiments see breakdown at fields roughly ten to a hundred times smaller, because of local heating and inhomogeneities ("bootstrap" electron heating), which sets the maximum current of resistance standards (around 100 μA in GaAs, more in graphene).
:::

## Plan your project: a tight-binding Hall strip

You will simulate a 2D strip in a perpendicular magnetic field on a square lattice (Peierls substitution in Landau gauge), compute its two-terminal conductance versus field and energy, show that the current flows along the edges, and use Büttiker's formula to obtain the Hall-bar resistances.

**What to build.**

1. A strip of width $W = 40$ sites with hoppings along $x$ multiplied by $e^{-2\pi i\phi y}$ ($\phi$ = flux per plaquette): in this gauge the strip is translation invariant along $x$, so leads are easy.
2. The lead band structure: Landau levels (flat bands) in the bulk bending up at the edges.
3. The two-terminal transmission $T(E)$ of a strip segment with leads (Caroli or RGF), and $T$ versus $\phi$ at fixed $E$: plateaus at integers.
4. The local density of right-moving states at $E$ across the strip (from the spectral function of the left lead injection, $A_L = G\Gamma_LG^\dagger$), showing the edge.
5. With an impurity in the bulk, $T$ is unchanged on a plateau; with a constriction it is not.

**Plan before you code.** In what gauge are the leads translation invariant? Why are lattice Landau levels at $E_n\approx -4t + 4\pi t\phi(n + \frac12)$? Where does $A_L$ peak for right movers, and why?

**Milestones.** (1) Lead bands. (2) $T(E)$ staircase. (3) Edge-resolved spectral function. (4) Robustness to disorder.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import chain, lead_self_energy, rgf_transmission, bands_1d

W, t = 40, 1.0
y = np.arange(W)

def blocks(phi):
    H0 = chain(W, 0.0, t)                                    # hopping across the strip (along y)
    H1 = np.diag(-t * np.exp(-2j * np.pi * phi * y))         # hopping along x with the Peierls phase
    return H0, H1

def transmission(E, phi, Nx=30, disorder=0.0, seed=0, constriction=0.0):
    H0, H1 = blocks(phi)
    rng = np.random.default_rng(seed)
    sl = []
    for x in range(Nx):
        V = disorder * rng.uniform(-0.5, 0.5, W)
        if constriction and abs(x - Nx / 2) < 3:
            V = V + constriction * ((y < 17) | (y > W - 18))     # pinch both edges inwards, leaving 6 sites
        sl.append(H0 + np.diag(V))
    sL = lead_self_energy(H0, H1.conj().T, H1, E)
    sR = lead_self_energy(H0, H1, H1.conj().T, E)
    return rgf_transmission(sl, [H1] * (Nx - 1), sL, sR, E)

phi = 0.04
hw = 4 * np.pi * t * phi
print(f"phi = {phi}: hbar w_c = {hw:.3f} t; expected Landau levels at E = -4t + hw (n + 1/2):",
      np.round(-4 + hw * (np.arange(4) + 0.5), 3))
H0, H1 = blocks(phi)
k = np.linspace(-np.pi, np.pi, 400)
kc = (2 * np.pi * phi * (W - 1) / 2 + np.pi) % (2 * np.pi) - np.pi     # orbit centred in the strip: y0 = k / (2 pi phi)
print("lowest lead bands for an orbit centred in the strip:", np.round(np.sort(bands_1d(H0, H1, [kc])[0])[:4], 3))

Es = -4 + hw * np.arange(1, 6)            # midway between consecutive Landau levels
print("T(E) clean:          ", [round(transmission(E, phi), 3) for E in Es])
print("T(E) with disorder:  ", [round(transmission(E, phi, disorder=0.5), 3) for E in Es])
print("T(E) with constriction:", [round(transmission(E, phi, constriction=3.0), 3) for E in Es])

# where do right movers flow?  spectral function injected from the left lead, A_L = G Gamma_L G^dag, on one slice
E = -3.1
sL = lead_self_energy(H0, H1.conj().T, H1, E)
sR = lead_self_energy(H0, H1, H1.conj().T, E)
G = np.linalg.inv((E + 1e-9j) * np.eye(W) - H0 - sL - sR)
AL = np.real(np.diag(G @ (1j * (sL - sL.conj().T)) @ G.conj().T))
print("A_L across the strip (left-lead injected density at E = -3.1t):")
print(" ".join(f"{a:.2f}" for a in AL[::2]))
```

**Gauge and blocks.** With $\mathbf A = (-By, 0)$, hopping along $x$ between $(x, y)$ and $(x+1, y)$ picks up $e^{-2\pi i\phi y}$, independent of $x$. The cell block $H_0$ is a transverse chain and $H_1$ is diagonal with the phases: the strip is a 1D crystal along $x$, and the leads are the same strip.

**Landau levels.** For small $\phi$, the lattice near the band bottom behaves like a continuum with $m^* = \hbar^2/2ta^2$, giving $\hbar\omega_c = 4\pi t\phi$. In this gauge the orbit centre is $y_0 = k/2\pi\phi$, so the bulk levels are read at the $k$ that puts $y_0$ mid-strip. The lowest level, $-3.756t$, matches the continuum value $-3.749t$; higher levels ($-3.285t$, $-2.843t$, $-2.431t$) are increasingly compressed by the lattice dispersion, the first sign of the Hofstadter butterfly of Module 04.

**Staircase.** At energies midway between the continuum Landau levels, $T$ counts the levels below $E$: 1, 2, 3, then 5 and 6 (the compressed lattice levels have moved below the fourth and fifth test energies). Each level contributes one right-moving edge channel. Disorder of $\pm0.25t$ in the bulk leaves every plateau intact to $10^{-3}$: right and left movers sit on opposite edges, 40 sites apart, and the bulk states that disorder mixes are localised. The constriction pushes the two edges to within 6 sites (three magnetic lengths) of each other, so only the lowest edge channels fit through; the others are reflected and $T$ drops to about 2 and 3 on the upper plateaus. This is the quantum Hall version of a quantum point contact, used in experiments to transmit a chosen number of edge channels.

**Edges.** The left-injected spectral function $A_L$ is the density of electrons arriving from the left lead (the right movers). It peaks at one edge of the strip and is nearly zero at the other: chiral edge transport made visible. Left movers, injected from the right lead, would peak at the opposite edge. Feeding the ideal edge transmissions into Büttiker's formula (the exercise above) gives $R_{xy} = h/\nu e^2$ and $R_{xx} = 0$, closing the loop from microscopic Hamiltonian to measured resistance.
:::

## The research frontier

- **Quantum Hall interferometry and anyons**: Fabry–Pérot interferometers in the fractional regime have revealed the braiding phase of anyons at $\nu = 1/3$ (Nakamura et al., *Nature Physics* 2020).
- **Quantum anomalous Hall standards**: QAH devices may replace GaAs resistance standards with zero-field operation (Okazaki et al., *Nature Physics* 2022), if their working temperature and current can be raised.
- **Nonlocal and thermal Hall transport**: heat-current and noise measurements on edge channels probe neutral modes and non-Abelian candidates at $\nu = 5/2$ (Banerjee et al., *Nature* 2018).

**Read next.** Datta, *Electronic Transport in Mesoscopic Systems*, Chapter 4. Büttiker, "Absence of backscattering in the quantum Hall effect in multiprobe conductors", *PRB* 38, 9375 (1988). Tong, *Lectures on the Quantum Hall Effect* (arXiv:1606.06687). König et al., "Quantum spin Hall insulator state in HgTe quantum wells", *Science* 318, 766 (2007).
