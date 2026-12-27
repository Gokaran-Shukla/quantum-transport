---
title: "Superconducting Junctions: Andreev Reflection and the Josephson Effect"
part: Part IX · Coherence and Superconductivity
focus: ★★ Useful
time: 8 h
summary: Transport between a normal metal and a superconductor. The Bogoliubov–de Gennes equations, Andreev reflection and the BTK formula, Andreev bound states and the supercurrent, multiple Andreev reflections, lattice Green's functions in Nambu space, and Majorana end states. Project - the conductance of a normal–superconductor contact from tunnelling to transparent.
---

Below the gap of a superconductor there are no single-particle states, so an electron with energy $E<\Delta$ can't enter. Yet a clean contact conducts *twice* as well as a normal one. This module explains why, and extends Landauer's picture to superconductors.

## 53.1 Andreev reflection

In mean-field theory a superconductor couples an electron with energy $E$ above the Fermi level to a hole. The two amplitudes obey the **Bogoliubov–de Gennes equations**

$$\begin{pmatrix}H_0-\mu & \Delta\\ \Delta^* & -(H_0^*-\mu)\end{pmatrix}\begin{pmatrix}u\\v\end{pmatrix} = E\begin{pmatrix}u\\v\end{pmatrix},\qquad E_k = \pm\sqrt{\xi_k^2+|\Delta|^2}.$$

Send an electron from a normal metal towards a perfect interface with $E<\Delta$. It can't enter as a quasiparticle, and nothing at the interface can turn its momentum round. The only way out is to come back as a **hole**: a pair has entered the superconductor. Matching the amplitudes at a transparent interface gives

$$\boxed{r_A(E) = e^{-i\phi}\,e^{-i\arccos(E/\Delta)}\quad(E<\Delta),\qquad|r_A|^2 = 1}$$

where $\phi$ is the phase of the superconductor. A returning hole carries the same current as an incoming electron. So each incident electron moves the charge $2e$.

With a barrier of transmission $T$ the electron may be reflected normally many times. At $E = 0$ summing all paths gives **Beenakker's formula** for the conductance at zero bias

$$G_{NS} = \frac{4e^2}h\sum_n\frac{T_n^2}{(2-T_n)^2}.$$

For $T = 1$ it is $4e^2/h$ per channel, twice the normal value. For a tunnel barrier it falls as $T^2$, since two electrons must cross.

:::quiz single
A single-channel contact has normal transmission $T = 0.1$. What is the ratio $G_{NS}/G_N$ at zero bias?
- [ ] 2
- [ ] 0.1
- [x] About 0.055
- [ ] 1
> $2T/(2-T)^2 = 0.2/3.61 = 0.055$. In a tunnel contact the subgap conductance nearly vanishes, which is how tunnelling measures the gap.
:::

:::exercise The BTK formula
Blonder, Tinkham and Klapwijk describe the barrier by $Z$, with $T = 1/(1+Z^2)$. For $E<\Delta$: $A = \Delta^2/[E^2+(\Delta^2-E^2)(1+2Z^2)^2]$, $B = 1-A$. For $E>\Delta$, with $u^2 = \frac12(1+\sqrt{E^2-\Delta^2}/E)$, $v^2 = 1-u^2$, $\gamma^2 = [u^2+Z^2(u^2-v^2)]^2$: $A = u^2v^2/\gamma^2$, $B = (u^2-v^2)^2Z^2(1+Z^2)/\gamma^2$. Write `btk(E, Delta, Z)` returning the conductance $1+A-B$ divided by its normal value $1/(1+Z^2)$, for a scalar $E\ge0$.

```python starter
import numpy as np

def btk(E, Delta, Z):
    return 1.0
```

```python solution
import numpy as np

def btk(E, Delta, Z):
    if E < Delta:
        A = Delta ** 2 / (E ** 2 + (Delta ** 2 - E ** 2) * (1 + 2 * Z ** 2) ** 2)
        B = 1 - A
    else:
        u2 = 0.5 * (1 + np.sqrt(E ** 2 - Delta ** 2) / E)
        v2 = 1 - u2
        g2 = (u2 + Z ** 2 * (u2 - v2)) ** 2
        A, B = u2 * v2 / g2, (u2 - v2) ** 2 * Z ** 2 * (1 + Z ** 2) / g2
    return (1 + A - B) * (1 + Z ** 2)
```

```python tests
check_close(btk(0.3, 1.0, 0.0), 2.0, "transparent contact doubles the conductance", tol=1e-12)
T = 1 / (1 + 0.8 ** 2)
check_close(btk(0.0, 1.0, 0.8), 2 * T / (2 - T) ** 2, "agrees with Beenakker's formula", tol=1e-12)
check(btk(0.0, 1.0, 5.0) < 0.03 and btk(1.0, 1.0, 5.0) > 20, "tunnel limit: a gap and a sharp peak at its edge")
check_close(btk(50.0, 1.0, 1.0), 1.0, "normal far above the gap", tol=2e-4)
```

**Line by line.** $A$ is the probability of coming back as a hole, $B$ of ordinary reflection. The current is one unit for the incoming electron, plus $A$, minus $B$. In the tunnel limit the formula becomes the density of states $E/\sqrt{E^2-\Delta^2}$.
:::

## 53.2 Two superconductors: bound states and supercurrent

Put a short normal region between two superconductors with phase difference $\phi$. An electron is reflected as a hole on the right, the hole as an electron on the left, and so on: a standing wave, an **Andreev bound state**. The condition that the phase returns to itself after one round gives, for a short channel of transmission $T$,

$$\boxed{E_\pm(\phi) = \pm\Delta\sqrt{1-T\sin^2(\phi/2)}}$$

The energy depends on the phase, and so a current flows without any voltage:

$$I(\phi) = \frac{2e}\hbar\frac{\partial F}{\partial\phi} = \frac{e\Delta}{2\hbar}\sum_n\frac{T_n\sin\phi}{\sqrt{1-T_n\sin^2(\phi/2)}}\tanh\frac{E_n(\phi)}{2k_BT}.$$

For small $T$ this is Josephson's sine with $I_cR_N = \pi\Delta/2e$. For $T\to1$ the curve becomes skewed, with its maximum near $\phi = \pi$. With a voltage the phase runs, $\dot\phi = 2eV/\hbar$: a constant voltage makes an alternating current, 483.6 GHz per millivolt.

```python
import numpy as np

phi = np.linspace(0, 2 * np.pi, 2001)
def current(phi, T, kT=0.05):                               # in units of e Delta / hbar, Delta = 1
    E = np.sqrt(1 - T * np.sin(phi / 2) ** 2)
    return 0.5 * T * np.sin(phi) / np.maximum(E, 1e-12) * np.tanh(E / (2 * kT))
print("   T    Ic (e Delta/hbar)   maximum at phi/pi   Ic R_N e/Delta")
for T in (0.05, 0.5, 0.9, 0.999):
    I = current(phi, T); k = np.argmax(I)
    print(f"{T:6.3f} {I[k]:12.4f} {phi[k]/np.pi:20.3f} {I[k]*np.pi/T:16.3f}")
```

:::quiz multi
Which statements about Andreev bound states are true?
- [x] They carry the supercurrent of a short junction
- [x] For perfect transmission they cross zero energy at $\phi = \pi$
- [ ] They exist only above the gap
- [x] Their occupation can be changed by microwaves
> The two states of one channel with $T<1$ form a two-level system, the basis of the Andreev qubit.
:::

## 53.3 Finite voltage: multiple Andreev reflections

At a voltage $V<2\Delta/e$ between two superconductors a single electron can't cross into empty states. But each crossing raises the energy by $eV$, also for the hole on its way back. After $n$ crossings a quasiparticle has gained $neV$. When $neV>2\Delta$, it escapes above the gap. The current therefore has steps at

$$eV_n = \frac{2\Delta}n,\qquad n = 1, 2, 3,\dots$$

and each process of order $n$ carries the charge $ne$ with probability of order $T^n$. In a contact of a single atom, the measured curve is a fingerprint: fitting it gives the transmission of *every* channel. That is how we know that an aluminium atom has three channels and a gold atom one (Module 29).

:::quiz single
A superconducting contact with $\Delta = 0.18$ meV shows a step in the current at 0.12 mV. How many electron charges cross in this process?
- [ ] 1
- [ ] 2
- [x] 3
- [ ] 6
> $2\Delta/e = 0.36$ mV, and $0.36/3 = 0.12$.
:::

## 53.4 On a lattice

All tools of Modules 8 to 10 go on working once each site gets an electron and a hole component (**Nambu space**). For a chain

$$H = \sum_j\begin{pmatrix}\epsilon_j-\mu&\Delta_j\\ \Delta_j^*&-(\epsilon_j-\mu)\end{pmatrix}\otimes|j\rangle\langle j|-t\,\tau_z\otimes(|j\rangle\langle j+1|+h.c.),$$

and with a normal lead the reflection matrix has blocks $r_{ee}$ and $r_{he}$. The conductance below the gap is

$$G = \frac{2e^2}h\left(N-\mathrm{Tr}\,r_{ee}^\dagger r_{ee}+\mathrm{Tr}\,r_{he}^\dagger r_{he}\right),\qquad \mathrm{Tr}\,r_{he}^\dagger r_{he} = \mathrm{Tr}[\Gamma_eG_{eh}\Gamma_hG_{eh}^\dagger].$$

**Topological superconductors.** Pair neighbouring sites of a spinless chain instead of the two spins of one site (Kitaev's chain). For $|\mu|<2t$ each end carries a state at exactly zero energy that is its own antiparticle: a **Majorana** state. A normal lead sees it as a perfect Andreev reflection, a peak of height $2e^2/h$. Ordinary bound states can imitate such a peak. One peak is therefore no proof, and the field has learned this the hard way.

```python
import numpy as np

def kitaev(N, t, mu, D):
    h = -mu * np.eye(N) - t * (np.eye(N, k=1) + np.eye(N, k=-1))
    d = D * (np.eye(N, k=1) - np.eye(N, k=-1))                     # odd pairing between neighbours
    return np.block([[h, d], [d.T, -h]])
for mu in (0.5, 1.5, 2.5):
    E, U = np.linalg.eigh(kitaev(60, 1.0, mu, 0.5))
    k = np.argmin(np.abs(E)); w = U[:60, k] ** 2 + U[60:, k] ** 2
    print(f"mu = {mu}:  lowest |E| = {abs(E[k]):.2e},  weight on the outer 10 sites {w[:10].sum() + w[-10:].sum():.2f}")
```

:::quiz multi
What would strengthen the case for a Majorana state?
- [x] Peaks at zero bias at both ends that appear and vanish together
- [x] A gap in the bulk that closes and reopens at the transition
- [ ] One peak at one end, tuned by hand to $2e^2/h$
- [x] Stability of the peak over a wide range of gate voltage and field
> Each single sign has an ordinary explanation. Only the whole pattern convinces.
:::

## Challenge questions

1. **Derive Beenakker's formula for one channel at $E = 0$.** The barrier has amplitudes $r, t$ for electrons and $r^*, t^*$ for holes, and $r_A = -i$ for both conversions at the superconductor.

:::answer Answer
The electron crosses (t), is converted to a hole (−i), and the hole either crosses ($t^*$) or is reflected ($r'^*$), converted back to an electron (−i), reflected ($r'$), and so on. The hole amplitude is $r_{he} = t^*(-i)t\,[1+(-i)^2|r'|^2+\dots] = -iT/(1+R)$ with $R = 1-T$. So $|r_{he}|^2 = T^2/(2-T)^2$, and with spin $G = (4e^2/h)\,T^2/(2-T)^2$.
:::

2. **Why is the shot noise of an NS tunnel contact doubled?**

:::answer Answer
In the tunnel limit the transfers are rare and independent, and each carries $2e$. Poisson statistics gives $S = 2qI$ with $q = 2e$. The measured doubling was a direct proof of the pairs (Module 11).
:::

## Plan your project: from a tunnel junction to a clean contact

**Brief.** Compute $G(E)$ of a normal chain connected to a superconducting chain by a weak bond, using Green's functions in Nambu space. Verify the doubling, Beenakker's formula and the coherence peak.

**Plan before you code.** What are the self-energies of the two leads? How do you get the superconducting lead? Which trace gives the Andreev reflection?

:::answer Full solution with line-by-line explanation

```python
import numpy as np

t, D, eta = 1.0, 0.02, 1e-6
tz, tx, I2 = np.diag([1.0, -1.0]), np.array([[0, 1.0], [1.0, 0]]), np.eye(2)

def surface(E, delta, n=60):                            # decimation with 2 x 2 blocks
    h0, a = delta * tx, -t * tz
    es, e, al, be = h0.astype(complex), h0.astype(complex), a.astype(complex), a.T.astype(complex)
    for _ in range(n):
        g = np.linalg.inv((E + 1j * eta) * I2 - e)
        es = es + al @ g @ be
        e = e + al @ g @ be + be @ g @ al
        al, be = al @ g @ al, be @ g @ be
    return np.linalg.inv((E + 1j * eta) * I2 - es)

def conductance(E, tc):
    """one site between a normal lead (bond t) and a superconducting one (bond tc); units 2e^2/h"""
    SL = t * tz @ surface(E, 0.0) @ (t * tz)
    SR = tc * tz @ surface(E, D) @ (tc * tz)
    G = np.linalg.inv((E + 1j * eta) * I2 - SL - SR)
    GL, GR = 1j * (SL - SL.conj().T), 1j * (SR - SR.conj().T)
    ge, gh = GL[0, 0].real, GL[1, 1].real
    RA = ge * gh * abs(G[0, 1]) ** 2                     # electron -> hole
    Tqp = (ge * (G @ GR @ G.conj().T)[0, 0]).real        # electron -> quasiparticle
    return 2 * RA + Tqp                                  # 1 - R_ee + R_A, with 1 = R_ee + R_A + T

print("  tc    T_N     G(0)    Beenakker   G(0.95 Delta)   G(3 Delta)")
for tc in (1.0, 0.8, 0.5, 0.2):
    TN = 4 * tc ** 2 / (1 + tc ** 2) ** 2                 # normal transmission of one weak bond at E = 0
    print(f"{tc:4.1f} {TN:7.3f} {conductance(1e-9, tc):8.4f} {2*TN**2/(2-TN)**2:10.4f} {conductance(0.95*D, tc):13.4f} {conductance(3*D, tc):12.4f}")
```

**Lead.** `surface` halves the chain again and again (Module 8). With $\delta = 0$ it is the normal lead in Nambu space, whose hole part is the mirror image of the electron part.

**Trace.** The electron comes in through $\Gamma_e$ and leaves as a hole through $\Gamma_h$ of the *same* lead. The off-diagonal element of $G$ is the amplitude to change from one to the other.

**Current.** Unitarity says $1 = R_{ee}+R_A+T_{qp}$, so $1-R_{ee}+R_A = 2R_A+T_{qp}$. Below the gap $T_{qp} = 0$, and everything is Andreev reflection.

**Check.** $G(0)$ follows Beenakker's formula within 2 %. The small rest comes from the finite ratio $\Delta/t$: the formula assumes a gap far smaller than the bandwidth. Make `D` ten times smaller and compare. For weak bonds the conductance is tiny at zero energy and large just below the gap.
:::

## The research frontier

- **Hybrid semiconductor–superconductor devices**, and reliable tests for Majorana states.
- **The superconducting diode**: a critical current that differs in the two directions, which needs broken inversion and time-reversal symmetry.
- **Josephson junctions through altermagnets and kagome metals**, where the spin-split bands give pairs a finite momentum.

**Read next.** Blonder, Tinkham and Klapwijk, *Phys. Rev. B* 25, 4515 (1982). Beenakker, *Phys. Rev. B* 46, 12841 (1992). Kitaev, *Phys.-Usp.* 44, 131 (2001). Nadeem, Fuhrer and Wang, *Nat. Rev. Phys.* 5, 558 (2023).
