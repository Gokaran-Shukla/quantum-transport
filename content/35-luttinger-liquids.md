---
title: "One-Dimensional Conductors: Luttinger Liquids"
part: Part V · Strongly Correlated Transport
focus: ★★ Important
time: 8 h
summary: Why Fermi-liquid theory fails in one dimension and what replaces it. Linearised spectra and bosonisation; the Tomonaga–Luttinger Hamiltonian, the Luttinger parameter K and the velocities; spin–charge separation; power-law correlations and the tunnelling density of states; the conductance of a clean wire (e²/h, not Ke²/h, with Fermi-liquid leads); a single impurity and the Kane–Fisher renormalisation-group flow; experiments in carbon nanotubes, quantum Hall edges, cleaved-edge and semiconductor wires; Bethe-ansatz results for the t–V and Hubbard chains. Project - extracting K and the charge velocity of an interacting spinless chain from exact diagonalisation and checking them against the Bethe ansatz.
---

In one dimension, every particle that moves must push its neighbours: individual quasiparticles cannot exist, and the low-energy excitations are collective density waves. The resulting state, the **Luttinger liquid**, has no quasiparticle peak in its spectral function, separates spin from charge, and has power-law correlations whose exponents depend continuously on the interaction. Its transport properties are equally unusual: a single impurity cuts a repulsive wire at low temperature, and tunnelling into it is suppressed as a power law. Carbon nanotubes, quantum Hall edges and semiconductor nanowires are its realisations.

## 35.1 Bosonisation and the Luttinger Hamiltonian

Linearise the spectrum near the two Fermi points, $\varepsilon\approx\pm v_F(k\mp k_F)$, and describe density fluctuations by bosonic fields $\phi(x)$ (density, $\rho = -\partial_x\phi/\pi$) and $\theta(x)$ (current, conjugate to $\phi$). For spinless fermions with forward-scattering interactions, the Hamiltonian becomes quadratic (Tomonaga 1950, Luttinger 1963, Mattis and Lieb 1965, Haldane 1981):

$$\hat H = \frac{\hbar}{2\pi}\int dx\,\Big[uK(\partial_x\theta)^2 + \frac uK(\partial_x\phi)^2\Big].$$

Two parameters describe all low-energy physics: the velocity $u$ of the collective modes and the **Luttinger parameter** $K$ ($K = 1$ free fermions, $K < 1$ repulsive, $K > 1$ attractive). With spin, the charge and spin sectors decouple, each with its own $u_\rho, K_\rho$ and $u_\sigma, K_\sigma$ ($K_\sigma = 1$ with spin-rotation symmetry): **spin–charge separation**. An electron injected into the wire splits into a charge wave packet moving at $u_\rho$ and a spin wave packet at $u_\sigma < u_\rho$ (Auslaender et al., Science 2005; Jompol et al., Science 2009).

$K$ and $u$ are fixed by two thermodynamic quantities: the compressibility $\kappa\propto K/u$ and the Drude weight (charge stiffness) $D\propto uK$. For integrable lattice models the Bethe ansatz gives them exactly; for the spinless t–V chain (equivalently the XXZ spin chain with $\Delta = V/2t$),

$$K = \frac{\pi}{2(\pi - \arccos\Delta)},\qquad u = \frac{\pi t\sqrt{1 - \Delta^2}}{\arccos\Delta},\qquad|\Delta| < 1.$$

## 35.2 Correlations and tunnelling

Correlation functions decay as power laws with $K$-dependent exponents. The momentum distribution has no jump at $k_F$ but a power-law singularity $|k - k_F|^{2\gamma}$; the single-particle spectral function has no quasiparticle peak. The **tunnelling density of states** vanishes at the Fermi level,

$$\rho(\varepsilon)\propto|\varepsilon|^\alpha,\qquad\alpha_{bulk} = \frac{K + K^{-1} - 2}{2},\quad\alpha_{end} = K^{-1} - 1\quad(\text{spinless}),$$

so tunnelling conductances behave as $G\propto T^\alpha$ at low bias and $dI/dV\propto V^\alpha$ at $eV\gg k_BT$, with a universal scaling function of $eV/k_BT$. With $N$ channels (spin, and valleys in nanotubes) the exponents are divided by $N$ because only the total charge mode is interacting: for a single-walled nanotube ($N = 4$), $\alpha_{end} = (K^{-1} - 1)/4$ and $\alpha_{bulk} = (K + K^{-1} - 2)/8$. Bockrath et al. (Nature 1999) measured $\alpha_{end}\approx0.6$ and $\alpha_{bulk}\approx0.3$, implying $K\approx0.28$: strongly repulsive, as expected for unscreened Coulomb interactions.

:::exercise Tunnelling exponents
Write `tunnel_exponents(K, N=1)` returning `(alpha_bulk, alpha_end)` for $N$ equivalent channels where only the total charge mode has Luttinger parameter $K$ (the others have $K = 1$): $\alpha_{bulk} = (K + K^{-1} - 2)/(2N)$ and $\alpha_{end} = (K^{-1} - 1)/N$. Then write `K_from_end(alpha_end, N)` inverting the end exponent.

```python starter
def tunnel_exponents(K, N=1):
    return 0.0, 0.0

def K_from_end(alpha_end, N=1):
    return 1.0
```

```python solution
def tunnel_exponents(K, N=1):
    return (K + 1 / K - 2) / (2 * N), (1 / K - 1) / N

def K_from_end(alpha_end, N=1):
    return 1 / (1 + N * alpha_end)
```

```python tests
import numpy as np
check(tunnel_exponents(1.0) == (0.0, 0.0), "free fermions: no anomaly")
ab, ae = tunnel_exponents(0.28, N=4)
check(abs(ae - 0.643) < 1e-3 and abs(ab - 0.231) < 1e-3, f"nanotube with K = 0.28: alpha_end = {ae:.3f}, alpha_bulk = {ab:.3f} (Bockrath et al.: ~0.6, ~0.3)")
check(abs(K_from_end(ae, 4) - 0.28) < 1e-12, "inversion")
check(tunnel_exponents(0.5)[1] > tunnel_exponents(0.5)[0], "tunnelling into the end is more suppressed than into the bulk")
check(abs(tunnel_exponents(1 / 3)[1] - 2) < 1e-12, "a nu = 1/3 quantum Hall edge (K = 1/3): end exponent 2, so I ~ V^3 for edge tunnelling")
```

**Line by line.** An electron added to the wire must excite the interacting charge mode; the overlap of the bare electron with the eigenmodes falls as a power of energy whose exponent measures the mismatch between $K$ and 1. At the end of a wire the electron can spread in only one direction, which doubles the effect. With $N$ channels the added electron's charge is shared among them, so only $1/N$ of the anomaly survives. For fractional quantum Hall edges chiral Luttinger-liquid theory gives $K = \nu$ for Laughlin states, so tunnelling into a $\nu = 1/3$ edge gives $I\propto V^3$ (Chang, Pfeiffer and West 1996 found exponents near 2.7).
:::

## 35.3 Conductance of a clean wire

A clean Luttinger liquid of infinite length would have conductance $Ke^2/h$, but a real wire is connected to Fermi-liquid leads. The leads fix the result: $G = e^2/h$ per channel independent of $K$ (Maslov and Stone; Ponomarenko; Safi and Schulz, 1995). This explains why semiconductor wires show quantised plateaus despite strong interactions; deviations (the "0.7 anomaly") come from other physics. Interactions show up at finite frequency, in noise, and as soon as there is backscattering.

## 35.4 One impurity: the Kane–Fisher problem

A single backscattering impurity of strength $\lambda$ in a spinless Luttinger liquid has scaling dimension $K$ (Kane and Fisher, PRL 1992): under the renormalisation group, $\frac{d\lambda}{dl} = (1 - K)\lambda$. For **repulsive** interactions ($K < 1$) a weak barrier grows at low energies and the wire is cut: the conductance vanishes as $G\propto T^{2(1/K - 1)}$ (tunnelling between the two half-wire ends). For attractive interactions even a strong barrier heals. The crossover temperature for a weak barrier is $T^*\propto\lambda^{1/(1 - K)}$. Physically, the barrier creates Friedel oscillations in the density, which scatter electrons further: the self-consistent "screened barrier" grows logarithmically in perturbation theory (Matveev, Yue and Glazman 1993), a power law once resummed. Resonant tunnelling through a double barrier in a Luttinger liquid has resonances whose widths scale as power laws of $T$ (Postma et al., Science 2001, in nanotubes).

:::exercise The Kane–Fisher flow
Integrate $d\lambda/dl = (1 - K)\lambda$ for a weak barrier, with $l = \ln(\Lambda_0/T)$ and $\lambda(0) = \lambda_0$, until $\lambda = 1$ (the barrier becomes strong). Write `crossover_temperature(lam0, K, Lambda0=1.0)` returning $T^* = \Lambda_0e^{-l^*}$ (solve analytically or by stepping), and show $T^*\propto\lambda_0^{1/(1 - K)}$. For $K\ge1$ return 0 (the barrier never becomes strong).

```python starter
import numpy as np

def crossover_temperature(lam0, K, Lambda0=1.0):
    return 0.0
```

```python solution
import numpy as np

def crossover_temperature(lam0, K, Lambda0=1.0):
    if K >= 1:
        return 0.0                                     # irrelevant or marginal: no crossover to the cut wire
    lstar = np.log(1 / lam0) / (1 - K)                 # lambda(l) = lam0 exp((1 - K) l) reaches 1
    return Lambda0 * np.exp(-lstar)
```

```python tests
import numpy as np
check(abs(crossover_temperature(0.01, 0.5) - 1e-4) < 1e-15, "K = 1/2: T* = lam0^2")
r = crossover_temperature(0.02, 0.7) / crossover_temperature(0.01, 0.7)
check(abs(r - 2 ** (1 / 0.3)) < 1e-9, f"T* scales as lam0^(1/(1-K)): doubling lam0 multiplies T* by {r:.1f}")
check(crossover_temperature(0.01, 1.2) == 0.0, "attractive interactions: the barrier heals, no crossover")
check(crossover_temperature(0.01, 0.9) < crossover_temperature(0.01, 0.5), "weak repulsion gives a much lower crossover temperature")
```

**Line by line.** The flow equation is linear in $\lambda$ with growth rate $1 - K$, so $\lambda(l) = \lambda_0e^{(1 - K)l}$; it reaches order one at $l^* = \ln(1/\lambda_0)/(1 - K)$. Below $T^*$ the wire is effectively cut and the conductance follows the end-to-end tunnelling law $T^{2(1/K - 1)}$; above it, the weak-barrier correction $\delta G\propto-\lambda_0^2T^{2(K - 1)}$ grows as $T$ decreases. For weak interactions ($K$ near 1), $1/(1 - K)$ is large and $T^*$ is exponentially small, which is why Luttinger effects in quasi-1D metals are seen only in strongly interacting or very clean systems.
:::

:::widget luttinger
:::

:::quiz multi
Which statements are correct?
- [x] In a Luttinger liquid the spectral function has no quasiparticle peak
- [x] A clean wire attached to Fermi-liquid leads has conductance $e^2/h$ per channel, independent of K
- [ ] A weak impurity in a repulsive Luttinger liquid becomes irrelevant at low temperature
- [x] Spin and charge excitations propagate with different velocities
> For $K < 1$ the backscattering amplitude grows under the RG ($d\lambda/dl = (1 - K)\lambda$): the impurity is relevant and cuts the wire at low temperature. Only for attractive interactions ($K > 1$) does it heal.
:::

## Challenge questions

1. **Why no Fermi liquid in 1D?** Explain using the phase space of particle–hole excitations.

:::answer Answer
In 1D the particle–hole continuum at small momentum $q$ collapses to a line, $\omega = v_Fq$: all low-energy particle–hole pairs move at the same velocity as the electron itself. An electron therefore decays resonantly into a particle plus pairs without any phase-space suppression, so the decay rate is not small compared with the energy (unlike the $\varepsilon^2$ law of higher dimensions). The single-particle excitation is not long-lived; the density waves (pairs) are the true eigenmodes, and bosonisation makes this exact for a linear spectrum.
:::

2. **Charge and spin velocities in the Hubbard chain.** For the half-filled Hubbard chain the charge sector is gapped for any $U > 0$. Away from half filling with $U = 4t$, which velocity is larger, and why?

:::answer Answer
The charge velocity is larger. Repulsion stiffens charge fluctuations ($K_\rho < 1$ and $u_\rho > v_F$), while the spin velocity is set by the effective exchange between neighbouring spins, $J\sim4t^2/U$ at large $U$, which is smaller than $t$, so $u_\sigma < v_F$. At $U\to\infty$, $u_\sigma\to0$: the spins form an almost degenerate background through which charges move freely ("spin-incoherent" regime at temperatures above $u_\sigma$).
:::

3. **Measuring K with shot noise.** Tunnelling between fractional quantum Hall edges at $\nu = 1/3$ gives a Fano factor of 1/3. Why is this a measurement of fractional charge rather than of $K$ alone?

:::answer Answer
Weak backscattering between edges transfers the elementary excitations of the edge Luttinger liquid, which for Laughlin states are quasiparticles of charge $e^* = \nu e$. In the Poissonian weak-tunnelling limit the noise is $2e^*I$, so the Fano factor directly gives $e^*/e = 1/3$ (de-Picciotto et al.; Saminadayar et al., 1997). $K$ determines the power-law $I$–$V$ characteristics, whereas the noise measures the charge of the tunnelling object; in chiral Luttinger-liquid theory of Laughlin edges they coincide ($e^*/e = K = \nu$), which is what makes the two measurements complementary checks.
:::

## Plan your project: the Luttinger parameter of an interacting chain

You will compute $K$ and $u$ of the spinless t–V chain $\hat H = -t\sum_i(c_i^\dagger c_{i+1} + \text{h.c.}) + V\sum_in_in_{i+1}$ at half filling from exact ground-state energies on rings of $L = 10$ and 14 sites, using the two Luttinger-liquid relations

$$E(\Phi) - E(0) = \frac{uK}{2\pi L}\Phi^2,\qquad E(N + 1) + E(N - 1) - 2E(N) = \frac{\pi u}{KL},$$

and compare with the Bethe ansatz for $V/t$ from $-1.5$ to 1.9.

**What to build.**

1. A spinless-fermion Hamiltonian in a fixed-$N$ sector with bit strings, fermion signs for the ring's closing bond, and a flux $\Phi$ threaded through the ring (Peierls phases $e^{\pm i\Phi/L}$).
2. A Lanczos ground-state energy (a sparse matrix–vector product with `np.add.at`).
3. Closed-shell boundary conditions: for even $N$ add $\Phi = \pi$ to make the free ground state non-degenerate.
4. $uK$ from the flux curvature, $u/K$ from the charge gap, then $K$ and $u$, compared with the Bethe-ansatz formulas.

**Plan before you code.** Why does threading a flux measure the Drude weight? Why do the finite-size corrections vanish quickly? What happens at $V = 2t$?

**Milestones.** (1) Free fermions ($K = 1$, $u = 2t$). (2) Repulsive and attractive cases. (3) Comparison with the Bethe ansatz. (4) Finite-size trend.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import itertools

def tv_ground_energy(L, N, V, phi=0.0, t=1.0, m=150):
    states = [sum(1 << i for i in c) for c in itertools.combinations(range(L), N)]
    idx = {s: i for i, s in enumerate(states)}; dim = len(states)
    diag = np.zeros(dim); rows, cols, vals = [], [], []
    for a, s in enumerate(states):
        occ = [(s >> i) & 1 for i in range(L)]
        diag[a] = V * sum(occ[i] * occ[(i + 1) % L] for i in range(L))
        for i in range(L):
            j = (i + 1) % L
            for p, q, ph in ((i, j, np.exp(1j * phi / L)), (j, i, np.exp(-1j * phi / L))):
                if (s >> q) & 1 and not (s >> p) & 1:                      # c_p^dag c_q
                    s2 = s ^ (1 << q)
                    sign = (-1) ** bin(s & ((1 << q) - 1)).count("1") * (-1) ** bin(s2 & ((1 << p) - 1)).count("1")
                    rows.append(idx[s2 | (1 << p)]); cols.append(a); vals.append(-t * sign * ph)
    rows, cols, vals = np.array(rows), np.array(cols), np.array(vals)
    def mv(x):
        y = diag * x; np.add.at(y, rows, vals * x[cols]); return y
    v = np.random.default_rng(0).standard_normal(dim) + 0j; v /= np.linalg.norm(v)
    Vs, a, b = [v], [], []
    for k in range(m):                                                       # Lanczos with reorthogonalisation
        w = mv(Vs[-1]); al = np.vdot(Vs[-1], w).real; a.append(al)
        w = w - al * Vs[-1] - (b[-1] * Vs[-2] if b else 0)
        for u in Vs:
            w -= np.vdot(u, w) * u
        bt = np.linalg.norm(w)
        if bt < 1e-10:
            break
        b.append(bt); Vs.append(w / bt)
    T = np.diag(a) + np.diag(b[:len(a) - 1], 1) + np.diag(b[:len(a) - 1], -1)
    return np.linalg.eigvalsh(T)[0]

def luttinger(L, V, dphi=0.2):
    N = L // 2
    bc = lambda n: 0.0 if n % 2 == 1 else np.pi                               # closed-shell boundary condition
    E0 = tv_ground_energy(L, N, V, bc(N))
    uK = (tv_ground_energy(L, N, V, bc(N) + dphi) - E0) / dphi ** 2 * 2 * np.pi * L
    u_K = (tv_ground_energy(L, N + 1, V, bc(N + 1)) + tv_ground_energy(L, N - 1, V, bc(N - 1)) - 2 * E0) * L / np.pi
    return np.sqrt(uK / u_K), np.sqrt(uK * u_K)

print("  V/t    K(L=10)  K(L=14)  K(Bethe)   u(L=14)  u(Bethe)")
for V in (-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 1.9):
    K10, _ = luttinger(10, V); K14, u14 = luttinger(14, V)
    D = V / 2
    Kb, ub = np.pi / (2 * (np.pi - np.arccos(D))), np.pi * np.sqrt(1 - D * D) / np.arccos(D)
    print(f" {V:5.1f}   {K10:7.4f}  {K14:7.4f}  {Kb:7.4f}    {u14:7.4f}  {ub:7.4f}")
```

**Hamiltonian.** Each basis state is a bit string of occupied sites. Hopping across the closing bond of the ring passes every other fermion, and the bit-count signs implement the Jordan–Wigner string exactly. A flux $\Phi$ adds the Peierls phase $e^{i\Phi/L}$ to each hop.

**Boundary conditions.** For even $N$ the free Fermi sea on a periodic ring has degenerate states at the Fermi points; adding $\Phi = \pi$ (antiperiodic boundary conditions) makes it a closed shell. Odd $N$ is closed-shell with periodic conditions. This removes level crossings that would spoil the curvature.

**Luttinger relations.** Threading a flux boosts the whole liquid (a current $J\propto\Phi$) and costs energy $\propto uK$: the Drude weight. Adding or removing a particle changes the zero mode $\Delta N$ and costs energy $\propto u/K$: the inverse compressibility. Their ratio gives $K^2$, their product $u^2$.

**Results.** For $V = 0$ the method gives $K = 1.002$ and $u = 2.01$ on 14 sites. For $V = 1$ it gives $K = 0.754$ against the exact 0.750, and for $V = -1$, 1.502 against 1.500; velocities agree to about 1 %. The finite-size corrections fall rapidly from $L = 10$ to 14. Near $V = 2t$ ($\Delta\to1$) the Bethe ansatz gives $K\to1/2$ and the finite rings deviate more: at $\Delta = 1$ a Kosterlitz–Thouless transition to a charge-density-wave insulator occurs, with logarithmic corrections that small systems capture poorly. With $K$ in hand, the exponents of Exercise 35.1 and the Kane–Fisher flow give the transport predictions for this chain: for $V = t$, a weak impurity grows as $\lambda\propto T^{-1/4}$.
:::

## The research frontier

- **Helical and topological Luttinger liquids**: edges of quantum spin Hall insulators (WTe₂, InAs/GaSb), where interactions and magnetic impurities limit quantised conduction; Majorana nanowires with interactions.
- **Nonlinear Luttinger liquids**: beyond the linear spectrum, edge singularities and finite lifetimes of excitations (Imambekov, Schmidt and Glazman, RMP 2012); spin-charge separation beyond low energies.
- **Luttinger physics in new platforms**: moiré 1D channels, twisted WTe₂ "sliding Luttinger liquids", cold-atom wires with tunable interactions and quantum simulation of bosonisation.
- **Hydrodynamics and transport in integrable systems**: generalised hydrodynamics, ballistic and superdiffusive (KPZ) spin transport in the XXZ chain observed in neutron scattering and cold atoms.

**Read next.** Giamarchi, *Quantum Physics in One Dimension* (OUP, 2004). Voit, "One-dimensional Fermi liquids", *Rep. Prog. Phys.* 58, 977 (1995). Kane and Fisher, *PRL* 68, 1220 (1992). Deshpande, Bockrath, Glazman and Yacoby, "Electron liquids and solids in one dimension", *Nature* 464, 209 (2010).
