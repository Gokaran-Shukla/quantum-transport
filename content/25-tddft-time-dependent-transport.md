---
title: "Time-Dependent DFT and Time-Dependent Transport"
part: Part III · Density Functional Theory
focus: ★★ Important
time: 8 h
summary: Electrons driven out of equilibrium in time. The Runge–Gross theorem and the time-dependent Kohn–Sham equations; adiabatic functionals and their failures; linear-response TDDFT and the Casida equation for excitation energies; real-time propagation (Crank–Nicolson, exponential integrators) and the absorption spectrum from a kick; transient currents after switching on a bias and the partition-free approach; time-dependent NEGF and the generalised Kadanoff–Baym ansatz; AC transport, photon-assisted tunnelling (Tien–Gordon), quantum pumping and Floquet engineering; dynamical corrections to the Landauer formula. Project - the transient current through a quantum dot after a sudden bias, computed by exact propagation of a large open chain, approaching the Landauer value.
---

Many transport experiments are not stationary: pulses in a gate, a microwave field on a junction, ultrafast laser excitation of a sample, the switching of a magnetic tunnel junction. And even for stationary currents, the steady state is reached by an evolution in time. Time-dependent DFT and time-dependent Green's functions extend Parts II and III to these problems.

## 25.1 The Runge–Gross theorem and TDKS equations

**Runge–Gross (1984).** For a fixed initial state, two time-dependent external potentials that differ by more than a purely time-dependent function produce different time-dependent densities. The density $n(\mathbf r, t)$ therefore determines the potential and all observables, as in ground-state DFT, but now as functionals of the density's **history** and of the initial state. The time-dependent Kohn–Sham equations

$$i\hbar\partial_t\phi_j(\mathbf r, t) = \Big[-\frac{\hbar^2\nabla^2}{2m} + v_{ext}(\mathbf r, t) + v_H[n](\mathbf r, t) + v_{xc}[n, \Psi_0, \Phi_0](\mathbf r, t)\Big]\phi_j(\mathbf r, t)$$

reproduce the exact density if $v_{xc}$ is exact. van Leeuwen (1999) showed that such a non-interacting system exists under mild conditions. For currents in a magnetic field or in periodic systems the density is not enough and **time-dependent current DFT** (Vignale–Kohn) uses the current density as the basic variable.

**Adiabatic approximations.** In practice $v_{xc}(\mathbf r, t) = v_{xc}^{GS}[n(t)](\mathbf r)$: the ground-state functional evaluated at the instantaneous density (ALDA, adiabatic GGA, adiabatic hybrids). It has no memory, which works well for valence excitations of molecules (errors of 0.2–0.4 eV) but fails for charge-transfer excitations (far too low), double excitations (absent), Rydberg states (with semilocal functionals) and excitons in solids (semilocal kernels have no long-range $1/q^2$ term).

## 25.2 Linear response: the Casida equation

For a weak perturbation, the density response is $\delta n = \chi\,\delta v_{ext}$ with the interacting response function obeying a Dyson-like equation,

$$\chi(\omega) = \chi_{KS}(\omega) + \chi_{KS}(\omega)\big[v + f_{xc}(\omega)\big]\chi(\omega),\qquad f_{xc} = \frac{\delta v_{xc}}{\delta n}.$$

Its poles are the excitation energies. Casida (1995) recast the problem as a matrix eigenvalue equation in the particle–hole space,

$$\begin{pmatrix}A & B\\ B^* & A^*\end{pmatrix}\begin{pmatrix}X\\ Y\end{pmatrix} = \Omega\begin{pmatrix}1 & 0\\ 0 & -1\end{pmatrix}\begin{pmatrix}X\\ Y\end{pmatrix},\quad A_{ia,jb} = \delta_{ij}\delta_{ab}(\varepsilon_a - \varepsilon_i) + K_{ia,jb},\ B = K,$$

with the coupling $K = \langle ia|v + f_{xc}|jb\rangle$ (times 2 for singlets). With $f_{xc} = 0$ this is the RPA used for the GW screening of Module 23; with HF-like exchange it becomes TDHF; adding the screened direct term gives the BSE. The Tamm–Dancoff approximation ($B = 0$) is often more robust. Oscillator strengths from $X + Y$ give the absorption spectrum.

## 25.3 Real-time propagation

Instead of solving for poles, one can propagate the TDKS orbitals in time. A short "kick" $\delta v = -\kappa x\,\delta(t)$ excites all dipole-allowed transitions at once; the dipole moment $d(t)$ after the kick, Fourier transformed, gives the absorption spectrum $\sigma(\omega)\propto\omega\,\mathrm{Im}\,\tilde d(\omega)/\kappa$ (Yabana and Bertsch, 1996). Real-time propagation also handles strong fields (high-harmonic generation, ionisation), charge migration, and transport out of equilibrium.

The propagator must be **unitary** (to conserve the norm) and **time-reversible**. The standard choice is **Crank–Nicolson**,

$$\Big(1 + \frac{i\,dt}{2\hbar}H\Big)\psi(t + dt) = \Big(1 - \frac{i\,dt}{2\hbar}H\Big)\psi(t),$$

which is exactly unitary for Hermitian $H$, second-order accurate in $dt$, and unconditionally stable; the self-consistent $H$ is evaluated at the midpoint (predictor–corrector). Alternatives: exponential midpoint, Magnus expansions, Lanczos/Krylov exponentials, and Chebyshev expansions for large systems. Codes: Octopus, SALMON, Qbox, RT-TDDFT in NWChem, Q-Chem, SIESTA and GPAW.

:::exercise Crank–Nicolson propagation
Write `cn_step(H, psi, dt)` returning $\psi(t + dt)$ by one Crank–Nicolson step ($\hbar = 1$) using `np.linalg.solve`, and `propagate(H, psi0, T, n)` applying `n` steps of size `T/n`. For a 60-site chain with a wave packet $\psi_0(j)\propto e^{-(j - 20)^2/18}e^{i\pi j/2}$ the norm must be conserved exactly and the result must approach the exact $e^{-iHT}\psi_0$ as $dt^2$.

```python starter
import numpy as np

def cn_step(H, psi, dt):
    return psi

def propagate(H, psi0, T, n):
    return psi0
```

```python solution
import numpy as np

def cn_step(H, psi, dt):
    I = np.eye(len(H))
    return np.linalg.solve(I + 0.5j * dt * H, (I - 0.5j * dt * H) @ psi)

def propagate(H, psi0, T, n):
    dt = T / n
    I = np.eye(len(H))
    U = np.linalg.solve(I + 0.5j * dt * H, I - 0.5j * dt * H)   # build the one-step propagator once
    psi = np.array(psi0, dtype=complex)
    for _ in range(n):
        psi = U @ psi
    return psi
```

```python tests
import numpy as np
import qt
H = qt.chain(60)
j = np.arange(60)
psi0 = np.exp(-(j - 20) ** 2 / 18) * np.exp(1j * np.pi * j / 2); psi0 /= np.linalg.norm(psi0)
e, U = np.linalg.eigh(H)
exact = U @ (np.exp(-1j * e * 10.0) * (U.conj().T @ psi0))
p1, p2 = propagate(H, psi0, 10.0, 100), propagate(H, psi0, 10.0, 200)
check(abs(np.linalg.norm(p1) - 1) < 1e-12, "the norm is conserved exactly (unitary propagator)")
e1, e2 = np.linalg.norm(p1 - exact), np.linalg.norm(p2 - exact)
check(abs(e1 / e2 - 4) < 0.3, f"halving dt divides the error by 4: second order (errors {e1:.1e}, {e2:.1e})")
check(np.allclose(cn_step(H, psi0, 0.05), propagate(H, psi0, 0.05, 1)), "one step agrees")
```

**Line by line.** Crank–Nicolson is the Cayley form $U = (1 + iHdt/2)^{-1}(1 - iHdt/2)$: the two factors commute and have eigenvalues of equal modulus, so $U$ is unitary for any $dt$ and the norm never drifts. It is the [1/1] Padé approximant of $e^{-iHdt}$, so the phase error per step is $O(dt^3)$ and the global error $O(dt^2)$. For time-independent $H$ the propagator is built once; with a self-consistent $H(t)$ it changes each step, and in large systems one solves sparse linear systems instead of forming $U$.
:::

## 25.4 Time-dependent transport

**Partitioned versus partition-free.** Caroli's approach (Module 09) starts with decoupled leads and device, each in equilibrium, and connects them. Cini (1980) proposed the **partition-free** approach: start from the ground state of the whole connected system and switch on a bias as a potential step in the leads. For non-interacting electrons both give the same steady state (if no bound states exist); with interactions only the partition-free approach is physically natural. Stefanucci and Almbladh (2004) proved that, under these conditions, the TDKS current reaches the Landauer steady state, with $T(E)$ evaluated on the steady KS potential, and gave the time-dependent generalisation with **TD-NEGF**:

$$I_L(t) = \frac{2e}{\hbar}\mathrm{Re}\,\mathrm{Tr}\int_{t_0}^tdt'\,\big[G^<(t, t')\Sigma_L^a(t', t) + G^r(t, t')\Sigma_L^<(t', t)\big]$$

(Jauho, Wingreen and Meir, 1994). Solving the full two-time Kadanoff–Baym equations is expensive; the **generalised Kadanoff–Baym ansatz** (GKBA) reduces it to a single time and, in the G1–G2 scheme (Schlünzen, Joost and Bonitz, PRL 2020), to linear scaling in propagation time, making correlated time-dependent transport and ultrafast spectroscopy of real materials feasible.

**Dynamical corrections.** Even with the exact steady density, the KS current differs from the true current by a dynamical xc correction: the xc potential develops a bias-dependent jump across a weak link (Kurth and Stefanucci, PRL 2013), which produces Coulomb-blockade steps that adiabatic functionals miss (Module 22).

## 25.5 AC transport, photon-assisted tunnelling and pumping

A periodic drive $V_{ac}\cos\Omega t$ on one lead dresses its electrons with sidebands: an electron at energy $E$ becomes a superposition of $E + n\hbar\Omega$ with amplitudes $J_n(\alpha)$, $\alpha = eV_{ac}/\hbar\Omega$. If the device does not respond to the AC field (it drops entirely across one contact), the **Tien–Gordon** formula gives the DC current under irradiation,

$$I_{dc}(V) = \sum_{n=-\infty}^\infty J_n^2(\alpha)\,I_0\Big(V + \frac{n\hbar\Omega}{e}\Big),$$

a weighted average of the undriven $I$–$V$ curve shifted by multiples of the photon energy. Resonances in $dI/dV$ acquire satellite peaks at $n\hbar\Omega$ (photon-assisted tunnelling, observed in quantum dots and superconducting junctions), and Shapiro steps appear in Josephson junctions.

:::widget tiengordon
:::

:::exercise Photon-assisted tunnelling
Write `tien_gordon(I0, V, alpha, hw, nmax=40)` returning the DC current $\sum_{n=-n_{max}}^{n_{max}}J_n(\alpha)^2I_0(V + n\,hw)$ for a vectorised callable `I0` and an array `V`. Compute the Bessel functions without SciPy, from the integral $J_n(\alpha) = \frac1\pi\int_0^\pi\cos(n\tau - \alpha\sin\tau)\,d\tau$ (use 2000 midpoints).

```python starter
import numpy as np

def bessel_j(n, x, m=2000):
    return 0.0

def tien_gordon(I0, V, alpha, hw, nmax=40):
    return I0(V)
```

```python solution
import numpy as np

def bessel_j(n, x, m=2000):
    tau = (np.arange(m) + 0.5) * np.pi / m
    return np.mean(np.cos(n * tau - x * np.sin(tau)))

def tien_gordon(I0, V, alpha, hw, nmax=40):
    V = np.asarray(V, dtype=float)
    out = np.zeros_like(V)
    for n in range(-nmax, nmax + 1):
        out += bessel_j(n, alpha) ** 2 * I0(V + n * hw)
    return out
```

```python tests
import numpy as np
check(abs(sum(bessel_j(n, 2.3) ** 2 for n in range(-40, 41)) - 1) < 1e-10, "sum rule: sum_n J_n^2 = 1")
check(abs(bessel_j(0, 2.404825557695773)) < 1e-9, "J_0 vanishes at its first zero 2.4048")
V = np.linspace(-1, 1, 11)
check(np.allclose(tien_gordon(lambda v: 3 * v, V, 1.7, 0.2), 3 * V), "an ohmic junction is unaffected: the drive averages out of a linear I-V")
step = lambda v: np.where(v > 0.5, 1.0, 0.0)
Iac = tien_gordon(step, np.array([0.41]), 1.0, 0.1)[0]
check(abs(Iac - sum(bessel_j(n, 1.0) ** 2 for n in range(1, 41))) < 1e-10, "below a threshold, photon absorption opens the channel early (sidebands n >= 1)")
```

**Line by line.** The Bessel integral is Bessel's own definition; midpoints integrate the periodic, smooth integrand to machine precision. The weights $J_n^2(\alpha)$ sum to one (probability conservation over sidebands), which is why a linear $I$–$V$ is untouched: shifting a straight line and averaging gives the same line, since $\sum nJ_n^2 = 0$. Nonlinear features are copied to $V - n\hbar\Omega/e$: a threshold at 0.5 V becomes a staircase with steps at 0.4, 0.3, ... V, with heights set by the probabilities of absorbing $n$ photons. At $\alpha = 2.405$ the central $n = 0$ weight vanishes: "coherent destruction" of the original resonance.
:::

**Quantum pumping.** Two parameters varied periodically and out of phase pump a DC current without bias (Thouless, 1983; Brouwer, 1998): the charge per cycle is a geometric (Berry-phase-like) area integral in parameter space, quantised in topological pumps (Module 13). **Floquet engineering** uses strong periodic drives to create effective Hamiltonians, for example light-induced anomalous Hall effects in graphene (McIver et al., *Nature Physics* 2020), with transport computed by Floquet–NEGF.

:::quiz multi
Which statements are correct?
- [x] Crank–Nicolson is unitary for any time step when $H$ is Hermitian
- [x] Adiabatic semilocal TDDFT underestimates charge-transfer excitation energies
- [ ] In the Tien–Gordon picture, an AC drive changes the current of an ohmic (linear) junction
- [x] Partition-free and partitioned approaches give the same steady state for non-interacting electrons without bound states
> For a linear $I$–$V$ the sideband average returns the same line because $\sum_nJ_n^2 = 1$ and $\sum_nnJ_n^2 = 0$. Bound states in the device can prevent a unique steady state: the current then oscillates forever with frequencies given by bound-state energy differences (Stefanucci 2007).
:::

## Challenge questions

1. **Charge-transfer failure.** Why does ALDA put the excitation energy of a donor–acceptor pair separated by $R$ far too low, and what fixes it?

:::answer Answer
The exact charge-transfer energy at large $R$ is $IP_D - EA_A - 1/R$. In TDDFT with a semilocal kernel, the particle–hole coupling $K_{ia,ia}$ involves the overlap of the donor orbital $i$ and the acceptor orbital $a$, which vanishes at large $R$, so $\Omega\to\varepsilon_a - \varepsilon_i$, the KS orbital-energy difference. Semilocal KS eigenvalues give a HOMO far too high and LUMO too low (no derivative discontinuity), so the CT energy is underestimated by eV and misses the $-1/R$ attraction. Range-separated hybrids include long-range exact exchange, whose kernel supplies $-1/R$, and optimal tuning makes $-\varepsilon_{HOMO} = IP$.
:::

2. **Rise time.** After a bias is switched on, how long does the current through a resonant level with total broadening $\Gamma$ take to reach its steady value?

:::answer Answer
The level's amplitude relaxes as $e^{-\Gamma t/2\hbar}$, its occupation as $e^{-\Gamma t/\hbar}$, so the transient decays over $\hbar/\Gamma$, with superimposed oscillations at frequencies set by the distances of the level from the two chemical potentials (from the band edges in a finite-bandwidth lead). For $\Gamma = 10$ meV, $\hbar/\Gamma\approx66$ fs; for a weakly coupled dot with $\Gamma = 10$ μeV, about 66 ps. The project shows the rise and the ringing.
:::

3. **Pumped charge.** A double-barrier structure has two gate voltages varied as $X_1 = \bar X + \delta\cos\omega t$, $X_2 = \bar X + \delta\sin\omega t$. Why is the pumped charge per cycle proportional to $\delta^2$ for small $\delta$?

:::answer Answer
Brouwer's formula writes the charge pumped into lead $L$ per cycle as an area integral over the region $A$ enclosed by the path in the $(X_1, X_2)$ plane, $Q = e\int_A dX_1dX_2\,\Pi(X_1, X_2)$ with $\Pi = \frac1\pi\sum_{\alpha\in L}\sum_\beta\mathrm{Im}\Big(\frac{\partial S_{\alpha\beta}^*}{\partial X_1}\frac{\partial S_{\alpha\beta}}{\partial X_2}\Big)$, a Berry curvature of the scattering matrix. A circle of radius $\delta$ encloses area $\pi\delta^2$; for small $\delta$ the curvature is constant over it, so $Q\approx\Pi(\bar X)\pi\delta^2$. Driving one parameter alone encloses no area and pumps nothing: pumping needs two parameters out of phase, which is why it is geometric.
:::

## Plan your project: transient current through a quantum dot

You will switch on a bias across a single-level quantum dot connected to two long chains and follow the current in time by exact evolution of all occupied orbitals (the partition-free approach for non-interacting electrons), then compare its long-time value with the Landauer formula.

**What to build.**

1. A chain of 300 + 1 + 300 sites, hopping $-1$ in the leads and $-t_c$ to the dot ($t_c = 0.5$ and 0.3), dot level $\varepsilon_d = 0$.
2. The ground state of the connected system at half filling (all orbitals with $\varepsilon < 0$).
3. At $t = 0$, a potential $+V/2$ on all left-lead sites and $-V/2$ on all right-lead sites ($V = 0.5$).
4. Exact propagation with the post-quench eigenbasis, $\Psi(t) = Ue^{-iEt}U^\dagger\Psi(0)$, evaluating only the three rows of $\Psi(t)$ needed for the bond currents into and out of the dot, $I = 4t_c\,\mathrm{Im}\sum_{occ}\psi_j^*\psi_{j+1}$ (spin included, units of $e/\hbar$ times energy).
5. The Landauer current with lead surface Green's functions shifted by $\pm V/2$.

**Plan before you code.** Why must the chains be long, and up to what time is the result valid? What sets the rise time? Why can the currents into and out of the dot differ during the transient?

**Milestones.** (1) Ground state and quench. (2) Currents vs time. (3) Landauer comparison. (4) Dependence on $t_c$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def transient(tc, V=0.5, eps_d=0.0, Nlead=300, times=np.arange(0, 141, 1.0)):
    N = 2 * Nlead + 1; d = Nlead
    H0 = np.zeros((N, N))
    for i in range(N - 1):
        H0[i, i + 1] = H0[i + 1, i] = -1.0
    H0[d - 1, d] = H0[d, d - 1] = H0[d, d + 1] = H0[d + 1, d] = -tc
    H0[d, d] = eps_d
    e0, U0 = np.linalg.eigh(H0)
    occ = U0[:, e0 < 0]                                   # Slater determinant of the connected ground state
    H1 = H0.copy()
    H1[np.arange(d), np.arange(d)] += V / 2               # bias switched on at t = 0 (partition-free)
    H1[np.arange(d + 1, N), np.arange(d + 1, N)] -= V / 2
    e1, U1 = np.linalg.eigh(H1)
    C = U1.T @ occ                                        # occupied orbitals in the post-quench eigenbasis
    IL, IR = [], []
    for t in times:
        P = U1[[d - 1, d, d + 1], :] @ (np.exp(-1j * e1 * t)[:, None] * C)
        IL.append(4 * tc * np.imag(np.sum(np.conj(P[0]) * P[1])))    # into the dot from the left
        IR.append(4 * tc * np.imag(np.sum(np.conj(P[1]) * P[2])))    # out of the dot to the right
    return times, np.array(IL), np.array(IR)

def landauer(tc, V=0.5, eps_d=0.0):
    E = np.linspace(-V / 2, V / 2, 4001)
    sL = tc ** 2 * qt.surface_g_1d(E, eps=V / 2); sR = tc ** 2 * qt.surface_g_1d(E, eps=-V / 2)
    G = 1 / (E - eps_d - sL - sR)
    T = 4 * sL.imag * sR.imag * abs(G) ** 2
    return 2 * np.trapezoid(T, E) / (2 * np.pi)

for tc in (0.5, 0.3):
    t, IL, IR = transient(tc)
    late = (t >= 40)
    print(f"t_c = {tc}: Landauer {landauer(tc):.4f}; time-averaged I_L for t >= 40: {IL[late].mean():.4f}"
          f" (oscillation +/- {IL[late].std():.4f})")
    print("   t   :", " ".join(f"{x:7.0f}" for x in (1, 2, 4, 8, 16, 32)))
    print("   I_L :", " ".join(f"{IL[int(x)]:7.4f}" for x in (1, 2, 4, 8, 16, 32)))
    print("   I_R :", " ".join(f"{IR[int(x)]:7.4f}" for x in (1, 2, 4, 8, 16, 32)))
```

**Setup.** The whole system, leads included, starts in its ground state: no partitioning and no assumption about the leads. The bias is a sudden potential step in the leads, exactly as in the Cini picture.

**Evolution.** For a time-independent post-quench Hamiltonian, the exact evolution is diagonal in its eigenbasis. Only the dot and its two neighbours are needed for the currents, so each time step costs a few small matrix products, and the 300 occupied orbitals are propagated at once.

**Finite leads.** The fastest electrons move at speed $2$ (bandwidth 4, lattice constant 1) and reflect from the far ends after reaching them: the 300-site leads give a clean window up to $t\approx150$ for currents at the dot. Longer leads extend the window; open-boundary (TD-NEGF) methods remove the limitation.

**Results.** The currents rise within a few time units and then settle at the Landauer value: averaged over $t\ge40$, the current is 0.1521 for $t_c = 0.5$ and 0.1129 for $t_c = 0.3$, equal to the Landauer values to four digits, with residual oscillations of about 1 %. With the weaker coupling ($\Gamma = \Gamma_L + \Gamma_R\approx4t_c^2 = 0.36$ at the band centre, against 1.0 for $t_c = 0.5$) the rise is slower and overshoots around $t\approx4$–8, ringing on the scale $\hbar/\Gamma$. During the transient $I_L\neq I_R$ because charge accumulates on the dot (a displacement current); on average they agree. The persistent small oscillations come from the sharp band edges of the shifted leads, which keep emitting coherent waves; they average out, and the steady state is the Landauer one, as the Stefanucci–Almbladh theorem predicts.
:::

## The research frontier

- **Ultrafast and attosecond transport**: light-field-driven currents in dielectrics and petahertz electronics (Schiffrin et al., Nature 2013), simulated with real-time TDDFT and time-dependent density-matrix methods.
- **Correlated real-time dynamics**: GKBA and G1–G2 schemes with GW and T-matrix self-energies for time-resolved ARPES and transient transport (Bonitz, Stefanucci, Perfetto); TDDFT functionals with memory.
- **Floquet materials and transport**: light-induced topological and anomalous Hall states, heating and dissipation in driven systems, and the Floquet–Keldysh description of steady states.
- **Time-resolved spintronics**: ultrafast demagnetisation, terahertz spin-current emission from ferromagnet/heavy-metal and ferromagnet/light-metal bilayers (orbital currents), and optical spin transfer, simulated with real-time TDDFT (Dewhurst, Sharma, Elliott).

**Read next.** Ullrich, *Time-Dependent Density-Functional Theory* (OUP, 2012). Stefanucci and van Leeuwen, *Nonequilibrium Many-Body Theory of Quantum Systems* (CUP, 2013). Jauho, Wingreen and Meir, *PRB* 50, 5528 (1994). Platero and Aguado, "Photon-assisted transport in semiconductor nanostructures", *Phys. Rep.* 395, 1 (2004).
