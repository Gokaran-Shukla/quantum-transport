---
title: "Ab Initio and Nonadiabatic Molecular Dynamics: BOMD, Ehrenfest, Surface Hopping"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★★ Core
time: 8 h
summary: Moving nuclei on quantum-mechanical potential energy surfaces. Classical equations of motion, the velocity Verlet integrator, symplecticity and energy conservation; Born–Oppenheimer MD with forces from SCF (Hellmann–Feynman and Pulay terms), Car–Parrinello MD and extended-Lagrangian schemes; thermostats and ensembles; when the Born–Oppenheimer approximation fails — conical intersections, avoided crossings, nonadiabatic couplings; the Landau–Zener formula; Ehrenfest mean-field dynamics and its failure; Tully's fewest-switches surface hopping, decoherence corrections; exact quantum wavepackets by the split-operator method, MCTDH; nuclear quantum effects with path-integral MD and ring polymers; links to current-induced forces, Joule heating and electron–phonon coupling in junctions (Module 25). Project - Tully's model 1 by surface hopping compared with exact split-operator wavepacket dynamics.
---

Everything so far in this part has been static: a geometry, its energy, its frequencies. Chemistry happens in motion. **Ab initio molecular dynamics** (AIMD) propagates the nuclei classically on a potential computed on the fly by electronic-structure theory, so bonds can break and form without a fitted force field. When electronic states come close, as after light absorption or at a metal surface, the nuclei can no longer move on one surface, and **nonadiabatic dynamics** is needed. In molecular junctions the same issues appear as current-induced forces, vibrational heating and inelastic transport.

## 51.1 Integrating Newton's equations

The **velocity Verlet** algorithm,

$$x_{n+1} = x_n + v_n\Delta t + \frac{F_n}{2m}\Delta t^2,\qquad v_{n+1} = v_n + \frac{F_n + F_{n+1}}{2m}\Delta t,$$

is time-reversible and **symplectic** (it preserves phase-space volume). As a result it does not conserve the true energy exactly but exactly conserves a nearby "shadow" Hamiltonian, so the energy error oscillates with amplitude $\propto\Delta t^2$ and does not drift, even over millions of steps. The time step must resolve the fastest vibration (about 0.5 fs for X–H stretches, 10 fs period).

:::exercise Velocity Verlet on a Morse oscillator
Write `velocity_verlet(force, x0, v0, m, dt, n)` returning arrays `x` and `v` of length `n + 1`. Test on the Morse potential of H₂ ($D = 0.1745$, $a = 1.0282$, $r_e = 1.4011$, reduced mass 918.6 a.u.): energy conservation with an error that scales as $\Delta t^2$, and time reversibility.

```python starter
import numpy as np

def velocity_verlet(force, x0, v0, m, dt, n):
    return np.zeros(n + 1), np.zeros(n + 1)
```

```python solution
import numpy as np

def velocity_verlet(force, x0, v0, m, dt, n):
    x = np.empty(n + 1); v = np.empty(n + 1)
    x[0], v[0] = x0, v0
    F = force(x0)
    for i in range(n):
        x[i + 1] = x[i] + v[i] * dt + 0.5 * F / m * dt ** 2
        Fn = force(x[i + 1])
        v[i + 1] = v[i] + 0.5 * (F + Fn) / m * dt
        F = Fn
    return x, v
```

```python tests
import numpy as np
D, a, re, mu = 0.1745, 1.0282, 1.4011, 918.6
V = lambda r: D * (1 - np.exp(-a * (r - re))) ** 2
F = lambda r: -2 * D * a * np.exp(-a * (r - re)) * (1 - np.exp(-a * (r - re)))
def drift(dt):
    x, v = velocity_verlet(F, 1.9, 0.0, mu, dt, int(2000 / dt))
    E = V(x) + 0.5 * mu * v ** 2
    return np.max(abs(E - E[0]))
e1, e2 = drift(10.0), drift(5.0)
check(e1 < 1e-3, f"energy conserved to {e1:.1e} Ha with dt = 10 a.u. (0.24 fs)")
check(3.0 < e1 / e2 < 5.0, f"halving dt reduces the error by {e1 / e2:.2f} (second order)")
x, v = velocity_verlet(F, 1.9, 0.0, mu, 5.0, 300)
xb, vb = velocity_verlet(F, x[-1], -v[-1], mu, 5.0, 300)
check(abs(xb[-1] - 1.9) < 1e-8, "time-reversible: running backwards returns to the start")
```

**Line by line.** One force evaluation per step, reused in the next: this matters in AIMD, where each force costs a full SCF. Starting the bond at 1.9 bohr (stretched by 0.5 bohr) gives a vibration with a period of about 8 fs; the energy error is bounded and drops by four when the step is halved, the signature of a second-order symplectic method. Reversing the velocities retraces the trajectory to machine precision, a property Runge–Kutta methods lack.
:::

## 51.2 Born–Oppenheimer and Car–Parrinello MD

**BOMD** solves the electronic problem to self-consistency at every step and uses $F_A = -\partial E/\partial R_A$. For SCF methods the force contains the Hellmann–Feynman term $\langle\psi|\partial\hat H/\partial R_A|\psi\rangle$ plus **Pulay terms** from the movement of atom-centred basis functions (absent for plane waves); incomplete SCF convergence breaks energy conservation, so tight convergence or extended-Lagrangian schemes (Niklasson's XL-BOMD) are used, with the previous density as an excellent starting guess. **Car–Parrinello MD** (1985) instead treats the orbitals as fictitious classical degrees of freedom with a small mass $\mu$, propagated alongside the nuclei, avoiding SCF at each step as long as the electrons stay adiabatically "cold"; it launched the field of AIMD and still underlies CPMD and CP2K. **Thermostats** (Nosé–Hoover, Langevin, CSVR) sample the canonical ensemble; barostats add pressure control. Typical AIMD with DFT reaches hundreds of atoms for tens of picoseconds; machine-learned potentials trained on AIMD data now extend this to millions of atoms and nanoseconds.

## 51.3 Beyond Born–Oppenheimer

Expanding the molecular wavefunction in adiabatic electronic states $\phi_k(\mathbf r;\mathbf R)$ gives nuclear equations coupled by **nonadiabatic couplings** $\mathbf d_{kl} = \langle\phi_k|\nabla_R\phi_l\rangle = \langle\phi_k|\nabla_R\hat H|\phi_l\rangle/(E_l - E_k)$. They are negligible when states are well separated, but diverge at **conical intersections**, points where two surfaces of the same symmetry meet in a double cone (in a molecule with $N$ internal coordinates, intersections form a seam of dimension $N - 2$). Conical intersections funnel photoexcited molecules back to the ground state in femtoseconds: the primary step of vision (retinal isomerisation), the photostability of DNA bases, and photoswitches.

For two diabatic states crossing linearly in time, with coupling $V_{12}$, slope difference $\alpha = |\partial(V_{11} - V_{22})/\partial x|$ and velocity $v$, the **Landau–Zener** formula gives the probability of staying on the diabatic surface (that is, hopping between adiabatic surfaces):

$$P_{LZ} = \exp\left(-\frac{2\pi V_{12}^2}{\hbar\,v\,\alpha}\right).$$

Slow passage or strong coupling keeps the system adiabatic; fast passage makes it jump.

:::exercise Landau–Zener
Write `landau_zener(V12, alpha, v)` returning the diabatic (hopping) probability, and `lz_numerical(V12, alpha, v, T=4000.0, n=40000)` which integrates the two-state Schrödinger equation with $H(t) = \begin{pmatrix}\alpha vt/2 & V_{12}\\V_{12} & -\alpha vt/2\end{pmatrix}$ from $t = -T$ to $T$, starting in diabatic state 1, using the exact propagator of the 2×2 Hamiltonian at each step, and returns the final population of diabatic state 1. Show that they agree.

```python starter
import numpy as np

def landau_zener(V12, alpha, v):
    return 0.0

def lz_numerical(V12, alpha, v, T=4000.0, n=40000):
    return 0.0
```

```python solution
import numpy as np

def landau_zener(V12, alpha, v):
    return float(np.exp(-2 * np.pi * V12 ** 2 / (v * alpha)))

def lz_numerical(V12, alpha, v, T=4000.0, n=40000):
    t = np.linspace(-T, T, n); dt = t[1] - t[0]
    c = np.array([1.0, 0.0], complex)
    for tt in t:
        d = alpha * v * tt / 2
        E = np.hypot(d, V12); nx, nz = V12 / E, d / E          # H = E (nx sigma_x + nz sigma_z)
        cs, sn = np.cos(E * dt), np.sin(E * dt)
        U = np.array([[cs - 1j * sn * nz, -1j * sn * nx], [-1j * sn * nx, cs + 1j * sn * nz]])
        c = U @ c
    return float(abs(c[0]) ** 2)
```

```python tests
import numpy as np
for V in (0.001, 0.002, 0.004):
    p, q = landau_zener(V, 0.01, 0.01), lz_numerical(V, 0.01, 0.01)
    check(abs(p - q) < 0.02, f"V12 = {V}: Landau-Zener {p:.3f} vs numerical {q:.3f}")
check(landau_zener(0.002, 0.01, 0.04) > landau_zener(0.002, 0.01, 0.01), "faster passage: more diabatic (more hopping)")
check(landau_zener(1e-6, 0.01, 0.01) > 0.999, "vanishing coupling: the system stays diabatic")
```

**Line by line.** Over each small step the Hamiltonian is $E(\hat n\cdot\boldsymbol\sigma)$, whose propagator is $\cos(E\Delta t) - i\sin(E\Delta t)\,\hat n\cdot\boldsymbol\sigma$, exact and unitary. Far from the crossing the states are decoupled and only phases accumulate; all the transfer happens within a time $\sim V_{12}/(\alpha v)$ of $t = 0$. The small residual differences come from the finite time window, because the populations still oscillate weakly at large $|t|$. Landau–Zener estimates electron-transfer rates (Marcus theory in its nonadiabatic limit), hopping probabilities in surface hopping and the switching of qubits swept through avoided crossings.
:::

## 51.4 Mixed quantum–classical dynamics

**Ehrenfest dynamics** propagates the electronic wavefunction coherently and moves the nuclei on the population-weighted average force. It is simple and conserves energy, but after a branching event the nuclei follow a single mean path, which is unphysical when the two surfaces push in different directions (for example a reflected and a transmitted branch). **Tully's fewest-switches surface hopping** (FSSH, 1990) instead runs an ensemble of trajectories, each on one active adiabatic surface, while integrating electronic amplitudes $c_k$ along the path:

$$i\hbar\dot c_k = E_kc_k - i\hbar\sum_l\dot{\mathbf R}\cdot\mathbf d_{kl}\,c_l.$$

At each step a trajectory on surface $k$ hops to $l$ with probability $g_{k\to l} = \max\left(0, \frac{-2\Delta t\,\mathrm{Re}(c_k^*c_l\,\dot{\mathbf R}\cdot\mathbf d_{kl})}{|c_k|^2}\right)$, the smallest switching rate consistent with the populations, and its velocity is rescaled along $\mathbf d_{kl}$ to conserve energy; hops that need more energy than available are **frustrated** and rejected. FSSH captures branching, but its electronic amplitudes stay coherent too long; **decoherence corrections** (energy-based, augmented FSSH, A-FSSH) fix this. Exact benchmarks come from grid-based wavepackets (split operator) in low dimensions and **MCTDH** for up to hundreds of modes; **ab initio multiple spawning**, **exact factorisation** and **ring-polymer surface hopping** are other routes. Nuclear quantum effects on a single surface (zero-point energy, tunnelling of protons) are captured by **path-integral MD**, which maps each quantum nucleus onto a classical ring polymer of beads (Module 40's imaginary-time path integral, applied to nuclei).

:::quiz multi
Which statements are correct?
- [x] Velocity Verlet does not drift in energy because it conserves a nearby shadow Hamiltonian
- [x] Nonadiabatic couplings diverge at conical intersections
- [ ] Ehrenfest dynamics correctly describes a wavepacket that splits into a transmitted and a reflected part
- [x] In FSSH, a hop that requires more kinetic energy than available is rejected (frustrated)
> Ehrenfest dynamics moves a single trajectory on the averaged force, so it cannot split into two branches heading in different directions; surface hopping fixes this with an ensemble of trajectories that each follow one surface.
:::

## Challenge questions

1. **Why are Pulay forces absent with plane waves but present with Gaussians?**

:::answer Answer
The force is the total derivative of the energy. With an atom-centred basis, the basis functions move with the atoms, so the derivative includes terms from $\partial\chi_\mu/\partial R_A$ even at the variational minimum; these are the Pulay terms. Plane waves do not depend on atomic positions, so only the Hellmann–Feynman term (and the derivatives of pseudopotentials) remains. A related effect in plane-wave codes is the Pulay stress when the cell changes at fixed cutoff, because the number of plane waves then changes.
:::

2. **Current-induced forces.** In a biased molecular junction, the force on the nuclei is not the gradient of any potential. Why, and what does that imply?

:::answer Answer
Out of equilibrium the electronic density is set by two reservoirs at different chemical potentials, not by minimising an energy. The resulting force, computed from the non-equilibrium Green's function density, can have a non-zero curl ("non-conservative" or "waterwheel" forces) and a velocity-dependent part with a Berry-phase (Lorentz-like) term and a friction that can become negative. Combined with Joule heating by inelastic scattering (Module 25), this can pump energy into vibrations and lead to runaway modes and junction breakdown: a nonadiabatic dynamics problem driven by transport.
:::

3. **Is FSSH exact in any limit?**

:::answer Answer
No: it is a heuristic, although derivable approximately from the quantum–classical Liouville equation. It becomes accurate when nuclear wavepackets on different surfaces separate quickly (so decoherence matters little), when nuclei are heavy and fast compared with the coupling region, and when only a few crossings occur. It fails for repeated crossings with coherent interference (Tully's model 2 at low energy, extended coupling in model 3 without decoherence), for deep tunnelling and for zero-point-energy leakage. That is why benchmarks against exact wavepackets, as in the project, matter.
:::

## Plan your project: Tully's model 1

You will simulate Tully's single-avoided-crossing model, $V_{11} = A(1 - e^{-Bx})$ for $x > 0$ and $-A(1 - e^{Bx})$ for $x < 0$, $V_{22} = -V_{11}$, $V_{12} = Ce^{-Dx^2}$ with $A = 0.01$, $B = 1.6$, $C = 0.005$, $D = 1$, mass 2000 a.u., for incident momenta $k = 8$ to 30 a.u. on the lower adiabatic state. Compare fewest-switches surface hopping (1000 trajectories, Wigner-sampled from the wavepacket) with the exact split-operator wavepacket propagation: probabilities of transmission on the lower and upper states and of reflection.

**What to build.**

1. Diabatic potentials and gradients; adiabatic energies $\pm\sqrt{V_{11}^2 + V_{12}^2}$, their gradients and the nonadiabatic coupling $d_{12} = d\theta/dx$ with $\tan2\theta = V_{12}/V_{11}$.
2. Vectorised FSSH: velocity Verlet for all trajectories at once, RK4 for amplitudes, fewest-switches hops with momentum rescaling and frustrated hops.
3. Split-operator propagation of the two-component wavepacket on a grid (FFT for kinetic energy, exact 2×2 exponential for potential).
4. Comparison table.

**Plan before you code.** At what $k$ does the upper state open (its asymptotic energy is $2A$ above the lower)? What should happen below that threshold?

**Milestones.** (1) Surfaces and couplings. (2) Exact wavepacket. (3) FSSH. (4) Comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

A, B, C, D, M = 0.01, 1.6, 0.005, 1.0, 2000.0

def diabatic(x):
    V11 = np.where(x > 0, A * (1 - np.exp(-B * x)), -A * (1 - np.exp(B * x)))
    return V11, C * np.exp(-D * x ** 2)

def adiabatic(x):
    V11, V12 = diabatic(x)
    d11 = A * B * np.exp(-B * abs(x)); d12 = -2 * D * x * C * np.exp(-D * x ** 2)
    E = np.sqrt(V11 ** 2 + V12 ** 2)                        # surfaces at -E (lower) and +E (upper)
    dE = (V11 * d11 + V12 * d12) / E                        # gradient of +E
    dth = 0.5 * (V11 * d12 - V12 * d11) / E ** 2            # nonadiabatic coupling d_12 = d(theta)/dx
    return E, dE, dth

def exact(k, L=60.0, n=4096, dt=2.0):
    x = np.linspace(-L, L, n, endpoint=False); dx = x[1] - x[0]
    p = 2 * np.pi * np.fft.fftfreq(n, dx)
    V11, V12 = diabatic(x); E = np.sqrt(V11 ** 2 + V12 ** 2); th = 0.5 * np.arctan2(V12, V11)
    sig, x0 = 20.0 / k, -15.0
    g = np.exp(-(x - x0) ** 2 / sig ** 2 + 1j * k * x)
    psi = np.array([-np.sin(th) * g, np.cos(th) * g])        # lower adiabatic state in the diabatic basis
    psi /= np.sqrt(np.sum(abs(psi) ** 2) * dx)
    c, s = np.cos(E * dt / 2), np.sin(E * dt / 2); nz, nx = V11 / E, V12 / E
    def half_V(ps):                                          # exact exp(-i V dt/2) for V = E (nz sz + nx sx)
        a, b = ps
        return np.array([c * a - 1j * s * (nz * a + nx * b), c * b - 1j * s * (nx * a - nz * b)])
    K = np.exp(-1j * p ** 2 / (2 * M) * dt)
    for _ in range(int((2 * abs(x0) + 20) / (k / M) / dt)):
        psi = half_V(psi)
        psi = np.fft.ifft(K * np.fft.fft(psi, axis=1), axis=1)
        psi = half_V(psi)
    lower = -np.sin(th) * psi[0] + np.cos(th) * psi[1]; upper = np.cos(th) * psi[0] + np.sin(th) * psi[1]
    right = x > 0
    return (np.sum(abs(lower[right]) ** 2) * dx, np.sum(abs(upper[right]) ** 2) * dx, np.sum(abs(lower[~right]) ** 2) * dx)

def fssh(k, ntraj=1000, dt=2.0, seed=1):
    rng = np.random.default_rng(seed)
    sig = 20.0 / k
    x = rng.normal(-15.0, sig / 2, ntraj); p = rng.normal(k, 1 / sig, ntraj)    # Wigner distribution of the packet
    c = np.zeros((ntraj, 2), complex); c[:, 0] = 1; st = np.zeros(ntraj, int)   # start on the lower surface
    E, dE, dth = adiabatic(x); F = np.where(st == 0, dE, -dE)                   # force = -grad(-E) on lower
    active = np.ones(ntraj, bool); idx = np.arange(ntraj)
    def deriv(c, E, dth, v):
        out = np.empty_like(c)
        out[:, 0] = 1j * E * c[:, 0] - v * dth * c[:, 1]
        out[:, 1] = -1j * E * c[:, 1] + v * dth * c[:, 0]
        return out
    while active.any():
        v = p / M
        x = x + np.where(active, v * dt + 0.5 * F / M * dt ** 2, 0)
        E2, dE2, dth2 = adiabatic(x)
        F2 = np.where(st == 0, dE2, -dE2)
        p = p + np.where(active, 0.5 * (F + F2) * dt, 0); v2 = p / M
        Em, thm, vm = 0.5 * (E + E2), 0.5 * (dth + dth2), 0.5 * (v + v2)
        k1 = deriv(c, E, dth, v); k2 = deriv(c + dt / 2 * k1, Em, thm, vm)
        k3 = deriv(c + dt / 2 * k2, Em, thm, vm); k4 = deriv(c + dt * k3, E2, dth2, v2)
        c = np.where(active[:, None], c + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4), c)
        flux_to_1 = 2 * v2 * dth2 * np.real(c[:, 0] * np.conj(c[:, 1]))          # d|c_1|^2/dt
        rate = np.where(st == 0, flux_to_1, -flux_to_1)                          # rate into the other surface
        g = np.clip(dt * rate / np.maximum(abs(c[idx, st]) ** 2, 1e-12), 0, 1)
        hop = active & (rng.random(ntraj) < g)
        gap = np.where(st == 0, 2 * E2, -2 * E2)                                 # energy needed to switch
        ke = p ** 2 / (2 * M); ok = hop & (ke >= gap)                            # frustrated hops are rejected
        p[ok] = np.sign(p[ok]) * np.sqrt(2 * M * (ke[ok] - gap[ok]))
        st[ok] = 1 - st[ok]
        F = np.where(st == 0, dE2, -dE2); E, dE, dth = E2, dE2, dth2
        active &= (x > -25) & (x < 25)
    return np.mean((x > 0) & (st == 0)), np.mean((x > 0) & (st == 1)), np.mean((x < 0) & (st == 0))

print("  k  |  exact: T_lower T_upper R_lower |  FSSH: T_lower T_upper R_lower")
for k in (8, 12, 16, 20, 30):
    ex, sh = exact(k), fssh(k)
    print(f"{k:3d}  |        {ex[0]:.3f}   {ex[1]:.3f}   {ex[2]:.3f}  |       {sh[0]:.3f}   {sh[1]:.3f}   {sh[2]:.3f}")
```

**Surfaces.** The adiabatic states are rotations of the diabatic ones by the mixing angle $\theta$; the coupling $d_{12} = d\theta/dx$ is sharply peaked at the crossing at $x = 0$, where the gap is smallest ($2C = 0.01$ Ha).

**Exact dynamics.** The Trotter split $e^{-iV\Delta t/2}e^{-iT\Delta t}e^{-iV\Delta t/2}$ is second order and unitary; the potential factor is the exact exponential of the 2×2 matrix at each grid point, the kinetic factor is diagonal in momentum space. At the end, projecting onto the adiabatic states on each side of the crossing gives the three channels.

**FSSH.** All trajectories move together as numpy arrays. Positions and momenta are sampled from the Wigner function of the Gaussian packet; amplitudes are integrated with RK4 using quantities interpolated to the midpoint; each trajectory hops with the fewest-switches probability, and its kinetic energy is adjusted by the gap (in one dimension the rescaling direction is unambiguous).

**Results.** The upper state lies $2A = 0.02$ Ha above the lower asymptotically, so it opens at $k = \sqrt{2M\cdot0.02} \approx 8.9$ a.u. At $k = 8$, just below threshold, the exact result is 0.944 transmitted on the lower surface, 0.029 on the upper (the high-momentum tail of the packet lies above threshold) and 0.017 reflected. FSSH gets the lower transmission (0.952) but misses the upper channel and doubles the reflection (0.048): near threshold most hops are frustrated, and a trajectory that has just hopped up with almost no kinetic energy is turned back. Above threshold the upper-state transmission grows steadily: exact 0.22, 0.36, 0.49 and 0.71 at $k$ = 12, 16, 20, 30, matched by FSSH to within 0.025, comparable to the statistical error of 1000 trajectories (about 0.015). Ehrenfest dynamics also does well here, because the two branches both transmit; FSSH's advantage shows in Tully's models 2 and 3 and in reflection problems, while its weakness (overcoherence) shows when trajectories recross the coupling region, which decoherence corrections fix.
:::

## The research frontier

- **Machine-learned excited-state surfaces**: neural networks for energies, gradients and nonadiabatic couplings make nanosecond surface hopping of photochemical reactions possible.
- **Nonadiabatic dynamics at metal surfaces and in junctions**: electronic friction, independent-electron surface hopping and NEGF-based Langevin dynamics for current-driven motion and vibrational heating.
- **Exact factorisation and quantum trajectories**: formally exact mixed quantum–classical frameworks that derive decoherence instead of adding it.
- **Quantum computers for nuclear–electronic dynamics**: grid-based and vibronic-model simulations of conical intersections have been demonstrated on trapped-ion quantum simulators.

**Read next.** Marx and Hutter, *Ab Initio Molecular Dynamics* (Cambridge, 2009). Tully, "Molecular dynamics with electronic transitions", *J. Chem. Phys.* 93, 1061 (1990). Subotnik et al., "Understanding the surface hopping view of electronic transitions and decoherence", *Annu. Rev. Phys. Chem.* 67, 387 (2016). Domcke, Yarkony and Köppel (eds.), *Conical Intersections* (World Scientific, 2004).
