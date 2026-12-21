---
title: "Scattering in One Dimension and the Probability Current"
part: Part I · Foundations
focus: ★★★ Core
time: 7 h
summary: The quantum mechanics behind T(E). The probability current and why transmission is a ratio of currents; steps, barriers and tunnelling; the transfer matrix for any piecewise potential; the scattering matrix, its unitarity and time-reversal symmetry; resonant tunnelling through a double barrier; the WKB tunnelling exponent; and scattering on a lattice, which connects to everything that follows. Project - a resonant-tunnelling diode simulated from the Schrödinger equation to its I–V curve with the Tsu–Esaki formula.
---

The Landauer formula of Module 01 turns the problem of conductance into the problem of computing a **transmission probability**. This module develops the tools to compute it for an electron moving in one dimension: the probability current, the transfer matrix and the scattering matrix. Every later method, from tight-binding Green's functions to DFT+NEGF, computes the same objects in more sophisticated ways.

## 2.1 The probability current

From the time-dependent Schrödinger equation $i\hbar\partial_t\psi = -\frac{\hbar^2}{2m}\partial_x^2\psi + V\psi$ and its complex conjugate, the probability density $\rho = |\psi|^2$ obeys a continuity equation:

$$\frac{\partial\rho}{\partial t} + \frac{\partial j}{\partial x} = 0,\qquad j = \frac{\hbar}{2mi}\Big(\psi^*\frac{\partial\psi}{\partial x} - \psi\frac{\partial\psi^*}{\partial x}\Big) = \frac{\hbar}{m}\operatorname{Im}\Big(\psi^*\frac{\partial\psi}{\partial x}\Big).$$

For a plane wave $\psi = Ae^{ikx}$, $j = |A|^2\hbar k/m = |A|^2v$: density times velocity. In a stationary state $\partial_t\rho = 0$, so $j$ is **the same everywhere**. This is what makes scattering theory work: the current incident from the left equals the transmitted plus reflected currents.

**Transmission is a ratio of currents, not of amplitudes.** If a wave $e^{ikx} + re^{-ikx}$ on the left becomes $te^{ik'x}$ on the right, where the potential (and so $k'$) differs, then

$$T = \frac{j_{\text{trans}}}{j_{\text{inc}}} = \frac{k'}{k}|t|^2,\qquad R = |r|^2,\qquad R + T = 1.$$

Forgetting the velocity factor $k'/k$ is the most common error in scattering calculations. With an effective mass that changes across an interface (heterostructures), the boundary condition also changes: $\psi$ and $\frac{1}{m}\psi'$ are continuous (BenDaniel–Duke), and the velocity factor becomes $\frac{k'/m'}{k/m}$.

:::quiz single
An electron with energy $E$ meets a potential step $V_0 < E$ at $x = 0$. Continuity of $\psi$ and $\psi'$ gives $t = 2k/(k+k')$. Why can $|t|$ exceed 1 when the step goes down ($V_0 < 0$)?
- [ ] It cannot; $|t|\le1$ always
- [x] Because $T = (k'/k)|t|^2$ and $k' > k$: the transmitted wave is faster, so a smaller amplitude carries the same current
- [ ] Because probability is not conserved at a step
- [ ] Because the reflected wave has negative probability
> For a downward step $k' > k$ and $t = 2k/(k+k') < 1$, while for an upward step $k' < k$ and $t > 1$. In both cases $T = \frac{k'}{k}|t|^2 = \frac{4kk'}{(k+k')^2}\le1$ and $R + T = 1$. The amplitude alone is not a probability; the current is.
:::

## 2.2 Barriers and tunnelling

For a rectangular barrier of height $V_0$ and width $a$, and $E < V_0$, the wavefunction inside decays as $e^{\pm\kappa x}$ with $\kappa = \sqrt{2m(V_0 - E)}/\hbar$. Matching at both edges gives the exact result

$$T = \Big[1 + \frac{V_0^2\sinh^2(\kappa a)}{4E(V_0-E)}\Big]^{-1}\ \xrightarrow{\ \kappa a\gg1\ }\ \frac{16E(V_0-E)}{V_0^2}\,e^{-2\kappa a}.$$

Above the barrier $\kappa\to ik_2$ and $\sinh\to i\sin$: transmission oscillates and reaches 1 whenever $k_2a = n\pi$, when the barrier holds an integer number of half wavelengths (the reflections from the two edges cancel).

:::widget barrier
:::

The exponential sensitivity $e^{-2\kappa a}$ is the basis of the scanning tunnelling microscope (one ångström changes the current by about a factor of 10 for a 4 eV work function) and of tunnel junctions in magnetic memories (Module 14).

:::quiz single
For a 4 eV barrier and a free-electron mass, by what factor does the tunnelling current change when the gap grows by 1 Å?
- [ ] About 2
- [x] About 8
- [ ] About 100
- [ ] It does not change at fixed voltage
> $\kappa = \sqrt{2mV_0}/\hbar = \sqrt{4\,\mathrm{eV}/0.0381\,\mathrm{eV\,nm^2}} = 10.2\,\mathrm{nm^{-1}}$, so $e^{-2\kappa\cdot0.1\,\mathrm{nm}} = e^{-2.05}\approx 1/7.8$. This order-of-magnitude per ångström is the "rule of thumb" that gives the STM its vertical resolution.
:::

## 2.3 The transfer matrix

For a piecewise-constant potential $V_j$ on intervals $[x_j, x_{j+1}]$, write the solution in region $j$ as $\psi_j = A_je^{ik_jx} + B_je^{-ik_jx}$, with $k_j = \sqrt{2m(E-V_j)}/\hbar$ (imaginary in classically forbidden regions). Continuity of $\psi$ and $\psi'$ at $x_j$ gives a linear map between the coefficient vectors:

$$\begin{pmatrix}A_{j+1}\\B_{j+1}\end{pmatrix} = M_j\begin{pmatrix}A_j\\B_j\end{pmatrix},\qquad
M_j = \frac{1}{2k_{j+1}}\begin{pmatrix}(k_{j+1}+k_j)e^{i(k_j-k_{j+1})x_j} & (k_{j+1}-k_j)e^{-i(k_j+k_{j+1})x_j}\\ (k_{j+1}-k_j)e^{i(k_j+k_{j+1})x_j} & (k_{j+1}+k_j)e^{-i(k_j-k_{j+1})x_j}\end{pmatrix}.$$

The total transfer matrix $M = M_{N-1}\cdots M_1M_0$ connects the first region to the last. Imposing the scattering boundary condition, incoming amplitude 1 from the left and nothing incoming from the right, $(A_N, B_N) = M(1, r)$ with $B_N = 0$, gives

$$r = -\frac{M_{21}}{M_{22}},\qquad t = A_N = \frac{\det M}{M_{22}},\qquad T = \frac{k_N}{k_0}|t|^2.$$

The transfer matrix is simple and general, but it multiplies exponentials $e^{\pm\kappa a}$: for thick barriers the growing and decaying parts differ by many orders of magnitude and the product loses precision. The scattering-matrix and Green's-function methods of Modules 06 and 08 avoid this by working only with outgoing quantities.

:::exercise Transfer matrix for any piecewise potential
Write `transmission(E, V, widths, m=1.0)` for a potential given by a list `V` of region potentials (in eV) and a list `widths` (in nm) of the *interior* regions (the first and last regions are semi-infinite, so `len(widths) == len(V) - 2`). Use $\hbar^2/2m_e = 0.0380998\,\mathrm{eV\,nm^2}$ and effective mass `m` (constant). Return $T$.

```python starter
import numpy as np

def transmission(E, V, widths, m=1.0):
    return 1.0
```

```python solution
import numpy as np

HB2M = 0.0380998  # eV nm^2

def transmission(E, V, widths, m=1.0):
    V = np.asarray(V, dtype=float)
    k = np.sqrt((E - V + 0j) / (HB2M / m))           # complex: imaginary where E < V
    k = np.where(np.abs(k) < 1e-12, 1e-12, k)       # avoid k = 0 exactly at a band edge
    xs = np.concatenate([[0.0], np.cumsum(widths)])  # interfaces x_0 .. x_{N-2}
    M = np.eye(2, dtype=complex)
    for j, x in enumerate(xs):
        k1, k2 = k[j], k[j + 1]
        Mj = np.array([[(k2 + k1) * np.exp(1j * (k1 - k2) * x), (k2 - k1) * np.exp(-1j * (k1 + k2) * x)],
                       [(k2 - k1) * np.exp(1j * (k1 + k2) * x), (k2 + k1) * np.exp(-1j * (k1 - k2) * x)]]) / (2 * k2)
        M = Mj @ M
    t = np.linalg.det(M) / M[1, 1]
    return float(np.real(k[-1] / k[0]) * abs(t) ** 2)
```

```python tests
import numpy as np
V0, a = 1.0, 0.5
kap = np.sqrt((V0 - 0.4) / 0.0380998)
exact = 1 / (1 + V0 ** 2 * np.sinh(kap * a) ** 2 / (4 * 0.4 * (V0 - 0.4)))
check_close(transmission(0.4, [0, V0, 0], [a]), exact, "rectangular barrier below the top", tol=1e-9)
check_close(transmission(0.3, [0, 0, 0], [2.0]), 1.0, "no barrier: T = 1", tol=1e-12)
k1, k2 = np.sqrt(1.0 / 0.0380998), np.sqrt(0.5 / 0.0380998)
check_close(transmission(1.0, [0, 0.5], []), 4 * k1 * k2 / (k1 + k2) ** 2, "a single step uses the velocity factor", tol=1e-9)
k_in = np.sqrt((1.6 - 1.0) / 0.0380998)
check_close(transmission(1.6, [0, 1.0, 0], [np.pi / k_in]), 1.0, "over-barrier resonance at k a = pi", tol=1e-9)
check(transmission(0.5, [0, 1, 0, 1, 0], [0.5, 2.0, 0.5]) <= 1.0, "a double barrier never exceeds T = 1")
```

**Line by line.** `k` is complex so that the same formula handles propagating ($k$ real) and evanescent ($k = i\kappa$) regions; the tiny floor avoids dividing by zero exactly at $E = V_j$. The interfaces sit at $x_0 = 0$ and the cumulative sums of the widths. Each $M_j$ is the matching matrix derived above, and we multiply on the left so that $M$ maps region 0 to region $N-1$. With incident amplitude 1 and no wave coming from the right, $t = \det M/M_{22}$; for constant mass $\det M = k_0/k_{N-1}$, which is the flux factor hidden in the matrix. Finally $T = \frac{k_N}{k_0}|t|^2$; the real part removes rounding noise when both outer regions propagate.
:::

## 2.4 The scattering matrix

The **scattering matrix** connects incoming to outgoing amplitudes, normalised by velocity so that $|\text{amplitude}|^2$ is a current:

$$\begin{pmatrix}b_L\\b_R\end{pmatrix} = S\begin{pmatrix}a_L\\a_R\end{pmatrix},\qquad S = \begin{pmatrix}r & t'\\ t & r'\end{pmatrix}.$$

Three properties follow from general principles.

- **Unitarity** $S^\dagger S = 1$ from current conservation: $|r|^2 + |t|^2 = 1$, $|r'|^2 + |t'|^2 = 1$, $r^*t' + t^*r' = 0$. Hence $T = |t|^2 = |t'|^2$: transmission is the same from both sides even for an asymmetric barrier.
- **Time-reversal symmetry** (no magnetic field) gives $S = S^T$, so $t = t'$.
- **Composition**: two scatterers in series combine as (for one channel)

$$t_{12} = \frac{t_1t_2}{1 - r_1'r_2},\qquad r_{12} = r_1 + \frac{t_1'r_2t_1}{1 - r_1'r_2}.$$

The denominator $1 - r_1'r_2$ is the sum of the geometric series of multiple reflections between the scatterers, $\sum_n(r_1'r_2)^n$, and contains their relative phase. With many channels, $r$ and $t$ become matrices and the same formula holds with matrix inverses; this is the basis of the S-matrix method of Module 06.

:::quiz multi
For any one-channel scatterer obeying current conservation, which statements are true?
- [x] $|t| = |t'|$, even if the potential is not symmetric
- [ ] $r = r'$, even if the potential is not symmetric
- [x] $r^*t' + t^*r' = 0$
- [x] Without magnetic field, $t = t'$ including the phase
> Unitarity gives the first and third; time reversal gives $t = t'$. Reflection amplitudes from the two sides have equal magnitude ($|r| = |r'|$) but generally different phases for an asymmetric potential; the phase difference is fixed by $r^*t' + t^*r' = 0$.
:::

## 2.5 Resonant tunnelling

Two barriers with transmission and reflection amplitudes $(t_1, r_1)$, $(t_2, r_2)$ separated by a well of width $w$ combine to

$$T = \frac{T_1T_2}{1 + R_1R_2 - 2\sqrt{R_1R_2}\cos\theta},\qquad \theta = 2kw + \phi_1 + \phi_2,$$

where $\phi_{1,2}$ are reflection phases. When $\theta = 2\pi n$ the multiply reflected waves interfere constructively and

$$T_{\max} = \frac{T_1T_2}{(1 - \sqrt{R_1R_2})^2}\ \xrightarrow{\ T_1,T_2\ll1\ }\ \frac{4T_1T_2}{(T_1+T_2)^2}.$$

For **symmetric** barriers $T_{\max} = 1$, however opaque each barrier is. Near a resonance at $E_r$, $T(E)$ is a Lorentzian, the **Breit–Wigner** form

$$T(E)\approx\frac{\Gamma_L\Gamma_R}{(E-E_r)^2 + (\Gamma_L+\Gamma_R)^2/4},\qquad \Gamma_{L,R} = \frac{\hbar v}{2w}T_{1,2},$$

where $\hbar v/2w$ is $\hbar$ times the attempt frequency of the electron bouncing in the well, and $\Gamma_{L,R}/\hbar$ are the escape rates through each barrier. The total width $\Gamma = \Gamma_L + \Gamma_R$ is $\hbar$ over the lifetime of the quasi-bound state. Module 06 derives the same form from Green's functions; it appears everywhere, from quantum dots to molecules.

:::widget tbdevice
:::

:::quiz single
A double-barrier structure has $T_1 = 0.01$ and $T_2 = 0.0001$. What is the peak transmission at resonance?
- [ ] $10^{-6}$, the product
- [x] About 0.04
- [ ] 1
- [ ] 0.01, set by the more transparent barrier
> $4T_1T_2/(T_1+T_2)^2 = 4\cdot10^{-6}/(0.0101)^2\approx0.039$. Asymmetry is penalised, but far less than the product of transmissions suggests: on resonance the electron piles up in the well until the escape rates balance.
:::

## 2.6 WKB tunnelling

For a smooth barrier $V(x)$ the Wentzel–Kramers–Brillouin approximation gives

$$T\approx\exp\Big(-2\int_{x_1}^{x_2}\kappa(x)\,dx\Big),\qquad \kappa(x) = \frac{\sqrt{2m(V(x) - E)}}{\hbar},$$

between the classical turning points $x_{1,2}$ where $V = E$. It fails near the top of the barrier and for abrupt potentials (where it misses the prefactor $16E(V_0-E)/V_0^2$), but it gives the exponent, which dominates. Two classic applications:

- **Fowler–Nordheim field emission**: a triangular barrier $V = \phi - eFx$ gives $T\propto\exp\big(-\frac{4\sqrt{2m}\phi^{3/2}}{3\hbar eF}\big)$, so $\ln(I/V^2)$ is linear in $1/V$, used to identify tunnelling mechanisms in thin oxides (Module 29 and the BARISTA-style mechanism analysis).
- **Alpha decay** (Gamow 1928): the same exponent through the Coulomb barrier explains lifetimes spanning 24 orders of magnitude.

:::exercise WKB versus exact
Write `wkb_T(E, Vfun, x)` that evaluates the WKB transmission $\exp(-2\int\kappa\,dx)$ on the grid `x` (nm) for a potential function `Vfun(x)` (eV), integrating only where $V > E$ ($\hbar^2/2m_e = 0.0380998$ eV nm², free-electron mass). Then write `fn_exponent(phi, F)` for the Fowler–Nordheim exponent $b = \frac{4\sqrt{2m}\phi^{3/2}}{3\hbar eF}$ with $\phi$ in eV and $F$ in V/nm, so that $T\approx e^{-b}$.

```python starter
import numpy as np

def wkb_T(E, Vfun, x):
    return 1.0

def fn_exponent(phi, F):
    return 0.0
```

```python solution
import numpy as np

HB2M = 0.0380998

def wkb_T(E, Vfun, x):
    V = Vfun(x)
    kappa = np.sqrt(np.clip(V - E, 0, None) / HB2M)     # zero where classically allowed
    return float(np.exp(-2 * np.trapezoid(kappa, x)))

def fn_exponent(phi, F):
    # 2 * int_0^{phi/F} sqrt((phi - F x)/HB2M) dx = (4/3) phi^{3/2} / (F sqrt(HB2M))
    return 4 * phi ** 1.5 / (3 * F * np.sqrt(HB2M))
```

```python tests
import numpy as np
x = np.linspace(-1, 6, 70001)
tri = lambda x: np.where(x > 0, 4.5 - 1.0 * x, 0.0)
check_close(np.log(wkb_T(0.0, tri, x)), -fn_exponent(4.5, 1.0), "WKB integral reproduces the Fowler-Nordheim exponent", tol=1e-2)
sq = lambda x: np.where((x > 0) & (x < 1.0), 2.0, 0.0)
kap = np.sqrt(1.0 / 0.0380998)
check_close(np.log(wkb_T(1.0, sq, x)), -2 * kap * 1.0, "square barrier: exponent 2 kappa a", tol=1e-2)
check(fn_exponent(4.5, 2.0) < fn_exponent(4.5, 1.0), "a stronger field thins the barrier")
check_close(fn_exponent(4.5, 1.0), 4 * 4.5 ** 1.5 / (3 * np.sqrt(0.0380998)), "formula", tol=1e-9)
```

**Line by line.** `np.clip` sets $\kappa = 0$ outside the forbidden region, so integrating over the whole grid is the same as integrating between turning points. For the triangular barrier $V = \phi - Fx$ (with $F$ in eV/nm, i.e. the field in V/nm times $e$), $\int_0^{\phi/F}\sqrt{\phi - Fx}\,dx = \frac{2}{3}\frac{\phi^{3/2}}{F}$, and the factor $2/\sqrt{\hbar^2/2m}$ gives $b$. For the square barrier, WKB gives $2\kappa a$ exactly; the true $T$ has the extra prefactor $16E(V_0-E)/V_0^2$, which WKB misses.
:::

## 2.7 Scattering on a lattice

Most of this course works with **tight-binding** models (Module 04): electrons hop between sites with amplitude $-t$. On an infinite chain with on-site energy $\varepsilon$, plane waves $\psi_n = e^{ikna}$ have energy $E = \varepsilon - 2t\cos ka$ (a band of width $4t$) and group velocity $v = \frac{2ta}{\hbar}\sin ka$. A defect (a different on-site energy $\varepsilon_0 + U$ at site 0) scatters these waves. Matching $\psi_n = e^{ikn} + re^{-ikn}$ ($n\le0$) and $te^{ikn}$ ($n\ge0$) through the Schrödinger equation at site 0,

$$(E - \varepsilon - U)\psi_0 = -t(\psi_1 + \psi_{-1}),$$

gives $t = 1 + r$ and

$$T(E) = \frac{1}{1 + \big(\frac{U}{2t\sin ka}\big)^2} = \frac{4t^2 - (E-\varepsilon)^2}{4t^2 - (E-\varepsilon)^2 + U^2}.$$

The defect reflects strongly near the **band edges**, where $\sin ka\to0$ and the electrons are slow. This is the lattice analogue of the continuum result, and it is exactly what the Green's-function solver in the widget computes. The general lesson: on a lattice, energies are confined to bands, velocities vanish at band edges, and transmission is computed channel by channel within the band.

:::quiz single
For a single impurity $U = t$ in a chain with $\varepsilon = 0$, what is $T$ at the band centre $E = 0$?
- [ ] 1
- [x] 0.8
- [ ] 0.5
- [ ] 0
> $T = 4t^2/(4t^2 + U^2) = 4/5 = 0.8$. At the band centre the velocity is maximal and the defect is least effective. Near $E = \pm2t$, $T\to0$ for any $U\ne0$.
:::

## Challenge questions

1. **Delta barrier.** Find $T(E)$ for $V(x) = \alpha\delta(x)$ in the continuum. Show that it is the continuum limit of the lattice defect result.

:::answer Answer
Integrating the Schrödinger equation across $x = 0$ gives a jump $\psi'(0^+) - \psi'(0^-) = \frac{2m\alpha}{\hbar^2}\psi(0)$. With $\psi = e^{ikx} + re^{-ikx}$ and $te^{ikx}$: $t = 1 + r$ and $ik(t - 1 + r) = \frac{2m\alpha}{\hbar^2}t$, so $t = \frac{1}{1 + im\alpha/\hbar^2k}$ and $T = \frac{1}{1 + m^2\alpha^2/\hbar^4k^2}$. On the lattice near the bottom of the band, $E\approx -2t + ta^2k^2$, so $\hbar^2/2m = ta^2$, and $\sin ka\approx ka$; a lattice impurity $U$ on one site of spacing $a$ is a delta of strength $\alpha = Ua$. Then $\frac{U}{2t\sin ka}\approx\frac{\alpha}{2ta^2k} = \frac{m\alpha}{\hbar^2k}$, the same expression.
:::

2. **Unitarity and the double barrier.** Derive $T = T_1T_2/(1 + R_1R_2 - 2\sqrt{R_1R_2}\cos\theta)$ from the composition rule of Section 2.4.

:::answer Answer
From $t_{12} = t_1t_2/(1 - r_1'r_2)$ (with propagation phases $e^{ikw}$ absorbed in $r_2$ and $t_2$ measured from the first barrier), $T = |t_1|^2|t_2|^2/|1 - r_1'r_2|^2$. Write $r_1'r_2 = \sqrt{R_1R_2}e^{i\theta}$; then $|1 - \sqrt{R_1R_2}e^{i\theta}|^2 = 1 + R_1R_2 - 2\sqrt{R_1R_2}\cos\theta$. Unitarity was used to write $|r_1'| = |r_1| = \sqrt{R_1}$.
:::

3. **Why is a symmetric double barrier perfectly transparent on resonance?** Give a physical argument using current conservation in the steady state.

:::answer Answer
On resonance the amplitude inside the well builds up until the current leaking back out through the first barrier interferes destructively with the directly reflected wave. For equal barriers the leaked wave has exactly the magnitude of the direct reflection and opposite phase, so total reflection vanishes and, by current conservation, $T = 1$. For unequal barriers the magnitudes cannot match: the leak through the more transparent barrier is too large or too small, and $T_{\max} = 4T_1T_2/(T_1+T_2)^2 < 1$.
:::

## Plan your project: a resonant-tunnelling diode from the Schrödinger equation

You will simulate an AlGaAs/GaAs/AlGaAs resonant-tunnelling diode (RTD), the device of Tsu and Esaki (1973) and Chang, Esaki and Tsu (1974), from the potential profile to the current–voltage curve with negative differential resistance.

**What to build.**

1. The conduction-band profile under bias $V$: two 0.3 eV barriers 3 nm thick around a 5 nm well, with a linear potential drop $-eV x/L$ across the active region (barriers and well), flat leads, effective mass $0.067\,m_e$.
2. $T(E, V)$ from your transfer-matrix code, discretising the linear drop into many thin slices.
3. The Tsu–Esaki current density for a 3D emitter with Fermi energy $E_F$ and temperature $T$:

$$J = \frac{em^*k_BT}{2\pi^2\hbar^3}\int dE_z\,T(E_z)\,\ln\frac{1 + e^{(E_F - E_z)/k_BT}}{1 + e^{(E_F - E_z - eV)/k_BT}},$$

which integrates over transverse momenta (conserved in a planar device).

4. The J–V curve from 0 to 0.5 V, the peak current, the valley current, and the peak-to-valley ratio.

**Plan before you code.** Where is the resonance at zero bias, and how does it move with bias? Why does the current drop after the peak? How fine must the energy grid be to resolve a resonance of width $\Gamma$?

**Milestones.** (1) The resonance energy at zero bias (compare with the particle-in-a-box estimate). (2) $T(E)$ at several biases. (3) The J–V curve. (4) Sensitivity to barrier thickness.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

HB2M = 0.0380998          # eV nm^2 for m_e
MSTAR = 0.067
KT = 0.0259               # 300 K
EF = 0.05                 # emitter Fermi energy (eV)

def transmission(E, V, widths):
    k = np.sqrt((E - np.asarray(V) + 0j) / (HB2M / MSTAR))
    k = np.where(np.abs(k) < 1e-9, 1e-9, k)
    xs = np.concatenate([[0.0], np.cumsum(widths)])
    M = np.eye(2, dtype=complex)
    for j, x in enumerate(xs):
        k1, k2 = k[j], k[j + 1]
        Mj = np.array([[(k2 + k1) * np.exp(1j * (k1 - k2) * x), (k2 - k1) * np.exp(-1j * (k1 + k2) * x)],
                       [(k2 - k1) * np.exp(1j * (k1 + k2) * x), (k2 + k1) * np.exp(-1j * (k1 - k2) * x)]]) / (2 * k2)
        M = Mj @ M
    if np.imag(k[-1]) > 1e-9:                    # collector side closed: no transmission
        return 0.0
    return float(np.real(k[-1] / k[0]) * abs(np.linalg.det(M) / M[1, 1]) ** 2)

def profile(V, b=3.0, w=5.0, V0=0.3, n=40):
    """Region potentials and widths of the biased RTD, the active region cut into n slices per layer."""
    L = 2 * b + w
    layers = [(V0, b), (0.0, w), (V0, b)]
    pots, widths, x = [0.0], [], 0.0
    for height, thick in layers:
        for s in range(n):
            xm = x + (s + 0.5) * thick / n
            pots.append(height - V * xm / L)
            widths.append(thick / n)
        x += thick
    pots.append(-V)                              # collector lead
    return pots, widths

def supply(Ez, V):
    """Tsu-Esaki supply function: ln[(1+exp((EF-E)/kT)) / (1+exp((EF-E-V)/kT))]."""
    return np.logaddexp(0, (EF - Ez) / KT) - np.logaddexp(0, (EF - Ez - V) / KT)

PREF = 1.602e-19 * MSTAR * 9.109e-31 * (KT * 1.602e-19) / (2 * np.pi ** 2 * 1.0546e-34 ** 3)   # A/m^2 per eV

Ez = np.linspace(1e-4, 0.35, 3500)
pots0, w0 = profile(0.0)
T0 = np.array([transmission(e, pots0, w0) for e in Ez])
print(f"zero-bias resonance at {Ez[np.argmax(T0)] * 1000:.1f} meV, peak T = {T0.max():.3f}")
print(f"infinite-well estimate: {HB2M / MSTAR * (np.pi / 5.0) ** 2 * 1000:.1f} meV")

biases = np.linspace(0.0, 0.5, 51)
J = []
for V in biases:
    pots, ws = profile(V)
    T = np.array([transmission(e, pots, ws) for e in Ez])
    J.append(PREF * np.trapezoid(T * supply(Ez, V), Ez) * 1.602e-19 / 1e4)   # A/cm^2 (energy in J -> /1e4 m^2->cm^2)
J = np.array(J)
ipk = int(np.argmax(J[: len(J) * 4 // 5]))
ival = ipk + int(np.argmin(J[ipk:]))
print(f"peak J = {J[ipk]:.3g} A/cm^2 at V = {biases[ipk]:.2f} V; valley J = {J[ival]:.3g} A/cm^2 at {biases[ival]:.2f} V; "
      f"peak-to-valley ratio {J[ipk] / J[ival]:.1f}")
```

**Transmission.** The transfer-matrix code from the exercise, with the effective mass in the wave number and a guard: if the collector side is classically forbidden ($E_z < -eV$ is impossible here since $E_z > 0$, but deep slices can be), there is no propagating outgoing wave and $T = 0$.

**Profile.** Each of the three layers is cut into 40 slices, each with the potential at its midpoint, so the linear drop is represented as a fine staircase; the collector lead sits at $-eV$. Slicing is the standard way to treat smooth potentials with transfer matrices.

**Tsu–Esaki supply function.** Integrating the Fermi functions over transverse momentum (each transverse state has its own energy $\hbar^2k_\parallel^2/2m^*$ and the same $T(E_z)$) gives the logarithm; `logaddexp` evaluates $\ln(1 + e^x)$ without overflow. The prefactor $em^*k_BT/2\pi^2\hbar^3$ has units of A m⁻² per J, and multiplying by an energy integral in eV (converted to J) gives a current density.

**Results.** The zero-bias resonance sits near 89 meV with $T = 1$ (symmetric barriers), far below the infinite-well estimate of 225 meV because the finite 0.3 eV barriers let the wavefunction leak into them, making the effective well wider. As bias rises, the resonance is pulled down by about half the voltage drop (the well is in the middle). Current flows when the resonance lies between the emitter band bottom and $E_F$, and **drops** when the resonance falls below the emitter's band bottom: there are no electrons left with that $E_z$, and transverse momentum conservation forbids others from using it. This is negative differential resistance. The peak, about $1.5\times10^5$ A/cm² at 0.13 V, is followed by a valley at 0.21 V with a peak-to-valley ratio of about 6.5. The valley current here comes only from thermal electrons tunnelling through the second resonance and over the barriers; in real devices phonon-assisted and interface-roughness scattering into the well add more valley current (Module 24), and room-temperature ratios of 3–10 are typical. Thicker barriers narrow the resonance and lower the peak current exponentially.
:::

## The research frontier

- **RTDs as terahertz sources**: resonant-tunnelling oscillators reach about 2 THz at room temperature, the fastest purely electronic oscillators (Asada and Suzuki, *Sensors* 2021).
- **Tunnelling time**: how long does tunnelling take? Attosecond "attoclock" experiments on helium and rubidium-atom Larmor-clock experiments (Ramos et al., *Nature* 2020) probe the Hartman effect and the meaning of dwell and traversal times.
- **Engineered tunnelling in 2D heterostructures**: graphene/hBN/graphene resonant tunnelling with momentum conservation and twist-angle control (Mishchenko et al., *Nature Nanotechnology* 2014).

**Read next.** Griffiths and Schroeter, *Introduction to Quantum Mechanics*, Chapter 2. Davies, *The Physics of Low-Dimensional Semiconductors* (Cambridge, 1998), Chapters 5 and 7. Datta, *Electronic Transport in Mesoscopic Systems*, Chapter 3. Tsu and Esaki, "Tunneling in a finite superlattice", *Appl. Phys. Lett.* 22, 562 (1973).
