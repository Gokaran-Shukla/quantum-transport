---
title: "Wannier Functions: From DFT Bands to Tight-Binding Hamiltonians"
part: Part III · Density Functional Theory
focus: ★★★ Essential
time: 8 h
summary: The bridge from first principles to model Hamiltonians and transport. Bloch and Wannier functions and the gauge freedom; the spread functional and maximally localised Wannier functions (Marzari–Vanderbilt); Berry phases, Wannier centres and electric polarisation; parallel transport in 1D; entangled bands and disentanglement; Wannier interpolation of bands, Berry curvature and conductivities; projections and symmetry; how Wannier Hamiltonians feed NEGF, Kubo and many-body (DFT+DMFT) calculations. Project - building a maximally localised Wannier function for a 1D crystal from plane-wave Bloch states and using it to interpolate the band.
---

Plane-wave DFT gives Bloch states on a $\mathbf k$-grid. Transport and many-body calculations want something else: a small, local, real-space Hamiltonian, $H_{mn}(\mathbf R) = \langle m\mathbf 0|\hat H|n\mathbf R\rangle$, of the tight-binding form used in Parts I and II. **Wannier functions** provide it. A Wannier Hamiltonian reproduces the DFT bands exactly on the grid and almost exactly between grid points, its hoppings decay exponentially, and its orbitals have chemical meaning ($d_{xy}$ on Mn, $p_z$ on C). This is how first-principles calculations of the anomalous, spin and orbital Hall conductivities, Edelstein responses, Berry curvature dipoles and DFT+DMFT are done in practice, and how many NEGF calculations of real devices start.

## 21.1 Bloch functions, Wannier functions and gauge freedom

For an isolated band $n$, the Wannier function in cell $\mathbf R$ is the Fourier transform of the Bloch functions over the Brillouin zone,

$$w_n(\mathbf r - \mathbf R) = \frac{V}{(2\pi)^3}\int_{BZ}e^{-i\mathbf k\cdot\mathbf R}\psi_{n\mathbf k}(\mathbf r)\,d\mathbf k,\qquad \psi_{n\mathbf k}(\mathbf r) = \sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}w_n(\mathbf r - \mathbf R).$$

On a discrete grid of $N_k$ points the integral becomes a sum and the Wannier functions are periodic with the supercell $N_k$ cells long. Wannier functions in different cells are orthonormal, $\langle w_n\mathbf R|w_m\mathbf R'\rangle = \delta_{nm}\delta_{\mathbf R\mathbf R'}$, and span the same space as the Bloch functions.

The catch is the **gauge freedom**: each Bloch state is defined only up to a phase, $\psi_{n\mathbf k}\to e^{i\phi_n(\mathbf k)}\psi_{n\mathbf k}$, and for a group of $J$ bands up to a unitary mixing $U^{(\mathbf k)}$. Diagonalisation routines return arbitrary phases at each $\mathbf k$. With random phases the Fourier sum produces a delocalised mess; with phases that vary smoothly in $\mathbf k$, the Wannier function is localised. The smoother $\psi_{n\mathbf k}$ is in $\mathbf k$, the faster $w_n$ decays in $\mathbf r$, exactly as for any Fourier pair: an analytic periodic function of $\mathbf k$ gives exponential decay (Kohn 1959; des Cloizeaux 1964).

**Topological obstruction.** A smooth, periodic gauge over the whole zone exists only if the band group has zero Chern number (Module 13). Chern insulators have no exponentially localised Wannier functions; $\mathbb Z_2$ topological insulators have none that respect time reversal. This is the deep link between Wannier functions and topology.

## 21.2 The spread functional and maximal localisation

Marzari and Vanderbilt (1997) defined the "best" gauge as the one minimising the total quadratic spread,

$$\Omega = \sum_n\big[\langle r^2\rangle_n - \langle\mathbf r\rangle_n^2\big],\qquad \langle\mathbf r\rangle_n = \langle w_{n\mathbf0}|\mathbf r|w_{n\mathbf0}\rangle.$$

On a discrete grid, everything is expressed through the **overlap matrices** between neighbouring $\mathbf k$-points,

$$M_{mn}^{(\mathbf k,\mathbf b)} = \langle u_{m\mathbf k}|u_{n,\mathbf k+\mathbf b}\rangle,$$

where $u$ are the cell-periodic parts of the Bloch functions. The centre is $\langle\mathbf r\rangle_n = -\frac1{N_k}\sum_{\mathbf k,\mathbf b}w_b\mathbf b\,\mathrm{Im}\ln M_{nn}^{(\mathbf k,\mathbf b)}$. The spread splits into a gauge-invariant part $\Omega_I$ (set by how fast the band subspace rotates with $\mathbf k$) and a gauge-dependent part $\tilde\Omega$, which a steepest-descent minimisation over the unitaries $U^{(\mathbf k)}$ drives to its minimum. Wannier90 implements this from the $M$ matrices and initial projections that any DFT code can export.

**One dimension, one band.** Here the minimisation can be done exactly. The product of overlaps around the zone gives the **Berry phase**,

$$\gamma = -\mathrm{Im}\ln\prod_{j=0}^{N_k-1}\langle u_{k_j}|u_{k_{j+1}}\rangle,\qquad \bar x = \frac{a\gamma}{2\pi}\pmod a,$$

which is gauge invariant (every phase appears once in a bra and once in a ket) and gives the Wannier centre. The maximally localised gauge is **parallel transport**: choose phases so that each overlap is real and positive, then spread the remaining mismatch $e^{-i\gamma}$ uniformly over the loop. This is exactly what the project does.

:::quiz multi
Which statements about Wannier functions are correct?
- [x] They are not unique: each choice of Bloch-state gauge gives a different set
- [x] The Berry phase of a band, and so its Wannier centre modulo a lattice vector, is gauge invariant
- [ ] Every band of every crystal has an exponentially localised Wannier function
- [x] Smoother Bloch phases in $\mathbf k$ give more localised Wannier functions
> The Chern number obstructs exponential localisation: a band with nonzero Chern number has Wannier functions that decay only as a power law. The Berry phase is invariant because each Bloch state enters the closed product once as a bra and once as a ket.
:::

## 21.3 Berry phases, Wannier centres and polarisation

The **modern theory of polarisation** (King-Smith and Vanderbilt, 1993; Resta, 1994) identifies the electronic polarisation of an insulator with the sum of Wannier centres: $\mathbf P = \frac{e}{V}\sum_n\bar{\mathbf r}_n$ (plus ionic charges), defined modulo a quantum $e\mathbf R/V$. Polarisation *changes* are well defined and measurable: ferroelectric switching, piezoelectricity and Born effective charges. Pumping a Wannier centre by one lattice vector during an adiabatic cycle transports exactly one electron: the **Thouless pump**, the 1D cousin of the quantum Hall effect. In the SSH model (Module 13), the occupied band's Wannier centre sits at the bond centre ($a/2$) in the topological phase and on the atom ($0$) in the trivial phase; the jump is the Berry phase $\pi$.

:::exercise Berry phase and Wannier centre of the SSH chain
For the SSH Bloch Hamiltonian $H(k) = \begin{pmatrix}0 & v + we^{-ik}\\ v + we^{ik} & 0\end{pmatrix}$ (both orbitals placed at the cell origin, lattice constant 1), write `wannier_center(v, w, nk=64)` that computes the Berry phase of the lower band by the discrete Wilson loop $\prod_j\langle u_{k_j}|u_{k_{j+1}}\rangle$ over $k_j = 2\pi j/N_k$ (closing the loop with $u_{k_{N_k}} = u_{k_0}$, which is the periodic gauge here) and returns the Wannier centre $\bar x = -\gamma/2\pi$ mapped into $[0, 1)$. Use `np.linalg.eigh` at each $k$ (its arbitrary phases must not matter).

```python starter
import numpy as np

def wannier_center(v, w, nk=64):
    return 0.0
```

```python solution
import numpy as np

def wannier_center(v, w, nk=64):
    us = []
    for j in range(nk):
        k = 2 * np.pi * j / nk
        h = v + w * np.exp(-1j * k)
        H = np.array([[0, h], [np.conj(h), 0]])
        e, U = np.linalg.eigh(H)
        us.append(U[:, 0])                     # lower band, arbitrary phase
    prod = 1.0 + 0j
    for j in range(nk):
        prod *= np.vdot(us[j], us[(j + 1) % nk])
    gamma = -np.angle(prod)
    return (gamma / (2 * np.pi)) % 1.0
```

```python tests
import numpy as np
check(min(wannier_center(1.0, 0.5), 1 - wannier_center(1.0, 0.5)) < 1e-6, "trivial phase (v > w): centre on the atoms, x = 0")
check(abs(wannier_center(0.5, 1.0) - 0.5) < 1e-6, "topological phase (v < w): centre at the bond centre, x = 1/2")
check(abs(wannier_center(0.3, 1.0, nk=16) - 0.5) < 1e-6, "independent of the grid and of eigh's arbitrary phases")
```

**Line by line.** `eigh` returns eigenvectors with arbitrary phases, but in the product every $u_{k_j}$ appears once as a ket and once as a bra, so the phases cancel and only the geometric phase survives. With both orbitals at the origin, $H(k+2\pi) = H(k)$ and closing the loop with $u_{k_0}$ is legitimate. For $v > w$ the vector $(v + we^{-ik})$ never winds around the origin and $\gamma = 0$; for $v < w$ it winds once and the lower band acquires $\gamma = \pi$: the Wannier function sits on the bond between cells. The answer is exact on any grid here because the SSH Berry phase is quantised by chiral symmetry.
:::

## 21.4 Entangled bands and disentanglement

In metals and for $d$ bands, the bands of interest cross other bands, so no isolated group exists. Souza, Marzari and Vanderbilt (2001) select, at each $\mathbf k$, an optimal $J$-dimensional subspace from a larger outer window, minimising $\Omega_I$ (the subspace that changes least between neighbouring $\mathbf k$); a **frozen (inner) window** forces the states inside it to be reproduced exactly. In practice:

- The **outer window** must contain all states with significant weight of the chosen orbitals.
- The **frozen window** covers the energies you care about, typically up to 1–2 eV above $E_F$ for transport and Hall responses.
- **Initial projections** ($d$ on transition metals, $sp^3$ on Si, $p_z$ on C) set the character and symmetry; projections that match the chemistry lead to symmetric, atom-centred orbitals.

Checks: the Wannier-interpolated bands must match DFT inside the frozen window (a few meV), the spreads should be a few Å², and the Wannier centres should sit near atoms or bonds as expected. For spin–orbit-coupled calculations the Wannier functions are spinors, and **symmetry-adapted** Wannier functions (Sakuma 2013) preserve crystal symmetry exactly, which matters for tensor responses where small symmetry breaking produces spurious components.

## 21.5 Wannier interpolation

Once the Wannier gauge $U^{(\mathbf k)}$ is known, the Hamiltonian in the Wannier basis is

$$H_{mn}(\mathbf R) = \frac1{N_k}\sum_{\mathbf k}e^{-i\mathbf k\cdot\mathbf R}\big[U^{(\mathbf k)\dagger}\varepsilon_{\mathbf k}U^{(\mathbf k)}\big]_{mn},\qquad H(\mathbf k') = \sum_{\mathbf R}e^{i\mathbf k'\cdot\mathbf R}H(\mathbf R)$$

for **any** $\mathbf k'$. Because $H(\mathbf R)$ decays exponentially, a coarse DFT grid (say $8^3$) gives bands on a $200^3$ grid at the cost of small matrix diagonalisations. The sum over $\mathbf R$ uses **Wigner–Seitz** vectors of the $N_k$ supercell with degeneracy weights, so that each hopping is counted at its shortest image.

The same trick interpolates any operator: position matrix elements give the Berry connection and **Berry curvature** (Wang, Yates, Souza and Vanderbilt, 2006), from which the anomalous Hall conductivity needs $\sim10^6$–$10^8$ $\mathbf k$-points near band crossings; spin and orbital angular-momentum operators give spin and **orbital Hall conductivities**, Edelstein and torque responses; electron–phonon matrix elements give mobilities and superconducting couplings (EPW, Module 24).

:::exercise Wannier (Fourier) interpolation of a band
Given a band sampled on the coarse grid $k_j = 2\pi j/N_k$ ($j = 0\ldots N_k - 1$, lattice constant 1), write `interpolate(eps_coarse, k_fine)` that computes $h(R) = \frac1{N_k}\sum_je^{-ik_jR}\varepsilon(k_j)$ for the Wigner–Seitz set of $R$ (integers with $|R|\le N_k/2$, giving weight 1/2 to $R = \pm N_k/2$ when $N_k$ is even) and returns $\varepsilon(k) = \sum_Rw_Rh(R)e^{ikR}$ (real part) on `k_fine`.

```python starter
import numpy as np

def interpolate(eps_coarse, k_fine):
    return np.zeros(len(k_fine))
```

```python solution
import numpy as np

def interpolate(eps_coarse, k_fine):
    eps = np.asarray(eps_coarse, dtype=float)
    Nk = len(eps)
    kc = 2 * np.pi * np.arange(Nk) / Nk
    half = Nk // 2
    Rs = np.arange(-half, half + 1)
    wts = np.ones(len(Rs))
    if Nk % 2 == 0:
        wts[0] = wts[-1] = 0.5                   # R = +-Nk/2 are the same supercell image
    h = np.array([np.mean(np.exp(-1j * kc * R) * eps) for R in Rs])
    kf = np.asarray(k_fine, dtype=float)
    return np.real(np.exp(1j * np.outer(kf, Rs)) @ (wts * h))
```

```python tests
import numpy as np
band = lambda k: -2 * np.cos(k) - 0.5 * np.cos(2 * k)
kc = 2 * np.pi * np.arange(6) / 6
kf = np.linspace(-np.pi, np.pi, 101)
check(np.max(abs(interpolate(band(kc), kf) - band(kf))) < 1e-12, "a band with hoppings up to R = 2 is reproduced exactly from 6 k-points")
check(np.max(abs(interpolate(band(kc), kc) - band(kc))) < 1e-12, "the coarse points themselves are reproduced")
soft = lambda k: -np.sqrt(1.2 + np.cos(k))
errs = [np.max(abs(interpolate(soft(2 * np.pi * np.arange(n) / n), kf) - soft(kf))) for n in (8, 16, 32)]
check(errs[2] < errs[1] < errs[0] and errs[2] < 1e-3, f"for a band with long-range hoppings the error falls quickly with N_k: {['%.1e' % e for e in errs]}")
```

**Line by line.** `h` holds the real-space hoppings: the Fourier coefficients of the band. With $N_k$ points, $R$ and $R + N_k$ are indistinguishable (aliasing); the Wigner–Seitz choice keeps the shortest one and splits the ambiguous $R = \pm N_k/2$ equally, which keeps the interpolated band real and symmetric. If the true hoppings vanish beyond $|R| < N_k/2$, the interpolation is exact; otherwise the error equals the neglected hoppings, which decay exponentially at a rate set by the distance of the nearest complex-$k$ singularity of the band (here the branch point of the square root). That is why insulators and isolated bands interpolate beautifully and why metals with entangled bands need care.
:::

:::widget wannierinterp
:::

## 21.6 Wannier Hamiltonians in transport and many-body physics

- **NEGF transport.** A Wannier Hamiltonian of the electrodes and of a supercell containing the interface gives $H_{00}$, $H_{01}$ and $H_C$ for the methods of Module 10. Codes: Wannier90's own Landauer module, Kwant with Wannier input, WannierTools, and custom RGF codes. Care: the Wannier functions of the scattering region and of the leads must be consistent (same projections and energy alignment).
- **Linear response.** Kubo formulas for Hall, spin and orbital Hall conductivities, Edelstein effects and spin–orbit torques evaluated with Wannier interpolation (Wannier90 postw90, WannierBerri, and custom codes). Questions of orbital-moment definition (atom-centred versus modern theory) are active research.
- **Model building.** Hoppings and on-site energies of a Wannier Hamiltonian become parameters of minimal models (graphene $p_z$, kagome $d$ orbitals, cuprate $d_{x^2-y^2}$).
- **Correlated materials.** The correlated subspace of DFT+DMFT (Module 32) and the target bands for cRPA (Module 23) are Wannier functions.
- **Magnetic interactions.** Green's functions built from Wannier Hamiltonians give exchange constants and DMI via the Liechtenstein formula (TB2J-type calculations).

## Challenge questions

1. **Gauge invariance.** Show that the closed product $\prod_j\langle u_{k_j}|u_{k_{j+1}}\rangle$ is unchanged by $|u_{k_j}\rangle\to e^{i\phi_j}|u_{k_j}\rangle$, but each individual overlap is not.

:::answer Answer
Each factor becomes $e^{-i\phi_j}e^{i\phi_{j+1}}\langle u_{k_j}|u_{k_{j+1}}\rangle$. In the product around the closed loop the phases telescope: $\prod_je^{i(\phi_{j+1} - \phi_j)} = e^{i(\phi_N - \phi_0)} = 1$ because the loop closes on the same state ($\phi_N = \phi_0$). An individual overlap carries $e^{i(\phi_{j+1} - \phi_j)}$, which can be anything: local phases are gauge, the loop phase is physics.
:::

2. **Why must hoppings decay exponentially?** Relate the decay length of $h(R)$ to the analytic properties of $\varepsilon(k)$ for the band $\varepsilon(k) = -\sqrt{1.2 + \cos k}$ in the exercise.

:::answer Answer
The Fourier coefficients of a periodic function analytic in a strip $|\mathrm{Im}\,k| < \kappa$ decay as $e^{-\kappa|R|}$. Here the singularity is the branch point where $1.2 + \cos k = 0$: $\cos k = -1.2$ gives $k = \pi\pm i\,\mathrm{arccosh}(1.2)$, so $\kappa = \mathrm{arccosh}(1.2)\approx0.62$. The hoppings decay as $e^{-0.62|R|}$ (times a power), so doubling $N_k$ from 16 to 32 reduces the error by roughly $e^{-0.62\times8}\approx7\times10^{-3}$. Bands with a large gap to other bands have distant singularities and very short-ranged hoppings.
:::

3. **Polarisation quantum.** In a 1D chain with lattice constant $a$ and one electron per cell, why can the polarisation only be defined modulo $e$?

:::answer Answer
The Wannier centre is defined modulo $a$: the Berry phase is defined modulo $2\pi$. Moving every centre by $a$ changes the dipole per cell by $ea$ and the polarisation (dipole per length) by $ea/a = e$. Physically, the bulk cannot tell whether the electron "belongs" to the cell on the left or the right; only changes of $P$ along a continuous path are observable, and the surface charge of a finite sample is fixed by $P$ modulo this quantum, the rest depends on how the surface is terminated.
:::

## Plan your project: a maximally localised Wannier function in a 1D crystal

You will compute Bloch states of a 1D crystal of Gaussian wells (Module 19: $a = 3$, $V_0 = 2$, $\sigma = 0.6$) by plane waves on an 8-point $k$-grid, randomise their phases as a diagonaliser would, and then construct the maximally localised Wannier function by parallel transport. You will measure its centre and spread, check the centre against the Berry phase when the well is shifted off the origin, and use it to interpolate the band.

**What to build.**

1. A plane-wave Hamiltonian $H_{GG'}(k) = \frac12(k + G)^2\delta_{GG'} + V(G - G')$ with $V(G) = -\frac{V_0\sigma\sqrt{2\pi}}{a}e^{-G^2\sigma^2/2}e^{-iGx_0}$ (a well at $x_0$).
2. The lowest band's coefficients at $k_j = 2\pi j/(N_ka)$ with random phases; the periodic gauge closure $u_{k + 2\pi/a}(G) = u_k(G + 2\pi/a)$.
3. The Berry phase and the predicted centre.
4. The Wannier function on a real-space grid spanning the $N_k$-cell supercell, before and after parallel transport; its centre and spread.
5. Wannier interpolation of the band at intermediate $k$ and comparison with direct diagonalisation.

**Plan before you code.** Which index shift implements $u_{k+b}$ in the plane-wave basis? How do you distribute the leftover phase? What spread do you expect relative to the well width?

**Milestones.** (1) Bands. (2) Berry phase and centre. (3) Localised Wannier function. (4) Interpolation.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

a, Nk, nG = 3.0, 8, 12
ms = np.arange(-nG, nG + 1); G = 2 * np.pi * ms / a

def hamiltonian(k, x0, V0=2.0, sig=0.6):
    dG = G[:, None] - G[None, :]
    V = -V0 * sig * np.sqrt(2 * np.pi) / a * np.exp(-dG ** 2 * sig ** 2 / 2) * np.exp(-1j * dG * x0)
    return V + np.diag(0.5 * (k + G) ** 2)

shift = lambda c: np.concatenate([c[1:], [0]])     # u_{k + 2pi/a}(G) = u_k(G + 2pi/a)
x = np.linspace(-Nk * a / 2, Nk * a / 2, 1600, endpoint=False); dx = x[1] - x[0]
ks = 2 * np.pi / a * np.arange(Nk) / Nk

def wannier(C):
    w = sum(np.exp(1j * np.outer(x, k + G)) @ C[i] for i, k in enumerate(ks)) / Nk
    w /= np.sqrt(np.sum(abs(w) ** 2) * dx)
    xc = np.sum(x * abs(w) ** 2) * dx
    return w, xc, np.sum((x - xc) ** 2 * abs(w) ** 2) * dx

rng = np.random.default_rng(1)
for x0 in (0.0, 0.7):
    E, C = [], []
    for k in ks:
        e, U = np.linalg.eigh(hamiltonian(k, x0))
        E.append(e[0]); C.append(U[:, 0] * np.exp(2j * np.pi * rng.random()))   # random phase
    E, C = np.array(E), np.array(C)
    nxt = lambda i: C[i + 1] if i < Nk - 1 else shift(C[0])
    gamma = -np.angle(np.prod([np.vdot(C[i], nxt(i)) for i in range(Nk)]))
    print(f"well at x0 = {x0}: Berry phase {gamma:+.4f}, predicted centre {(a * gamma / (2 * np.pi)) % a:.4f}")
    _, xc, s = wannier(C)
    print(f"   random gauge:       centre {xc:+.4f}, spread {s:8.3f} bohr^2")
    Cp = C.copy()
    for i in range(1, Nk):                                         # parallel transport
        Cp[i] *= np.exp(-1j * np.angle(np.vdot(Cp[i - 1], Cp[i])))
    mismatch = np.angle(np.vdot(Cp[-1], shift(Cp[0])))
    Cp *= np.exp(1j * mismatch * np.arange(Nk) / Nk)[:, None]       # spread the loop phase evenly
    w, xc, s = wannier(Cp)
    print(f"   parallel transport: centre {xc:+.4f}, spread {s:8.4f} bohr^2")

# Wannier interpolation of the band (x0 = 0)
E = np.array([np.linalg.eigvalsh(hamiltonian(k, 0.0))[0] for k in ks])
Rs = np.arange(-Nk // 2, Nk // 2 + 1); wts = np.ones(len(Rs)); wts[[0, -1]] = 0.5
h = np.array([np.mean(np.exp(-1j * ks * R * a) * E) for R in Rs])
print("hoppings h(R), R = 0..4:", np.round(h.real[Nk // 2:], 6))
for k in np.pi / a * np.array([0.17, 0.43, 0.81]):        # between coarse grid points
    exact = np.linalg.eigvalsh(hamiltonian(k, 0.0))[0]
    interp = np.real(np.sum(wts * h * np.exp(1j * k * Rs * a)))
    print(f"k = {k:.4f}: direct {exact:.6f}, interpolated {interp:.6f}, error {abs(exact - interp):.1e}")
```

**Bloch states.** The Hamiltonian is the Module 19 plane-wave matrix with the well moved to $x_0$, which multiplies each Fourier component by $e^{-iGx_0}$. Each eigenvector gets a random phase, mimicking an eigensolver.

**Periodic gauge.** $u_{k+2\pi/a}$ is the same function as $u_k$ written with $G$ relabelled: coefficient $c(G)$ at $k + 2\pi/a$ equals $c(G + 2\pi/a)$ at $k$, a shift of the index by one. This closes the loop.

**Berry phase.** The product of overlaps is gauge invariant and gives the centre: 0 for the well at the origin and 0.7 for the shifted well, exactly as it should.

**Wannier functions.** With random phases the Fourier sum spreads the function across the whole 24-bohr supercell (spreads of 27–40 bohr² and a meaningless centre). Parallel transport makes every overlap real and positive, then spreads the residual loop phase evenly so the gauge is smooth and periodic. The result is centred on the well (0.0000 and 0.7000) with a spread of 0.436 bohr², the same for both positions: a localised orbital, comparable to the atomic orbital of the well (Module 19).

**Interpolation.** The hoppings fall from 1.08 Ha (on-site magnitude) to 0.055, 0.005, 0.0007 Ha: roughly a factor of 10 per neighbour. Interpolating from 8 points reproduces the band between grid points to 3–6 × $10^{-5}$ Ha (about 1–2 meV), limited by the hoppings beyond the supercell. A denser coarse grid or a more strongly bound band would improve it exponentially.
:::

## The research frontier

- **Automated Wannierisation**: selected columns of the density matrix (SCDM; Damle, Lin and Ying, 2015), projectability-disentangled Wannier functions (Qiao et al., *npj Comput. Mater.* 2023) and high-throughput Wannier Hamiltonians for thousands of materials (Vitale et al. 2020).
- **Orbital magnetism and responses**: consistent definitions of orbital angular momentum and orbital currents in Wannier-based calculations of the orbital Hall effect and orbital torques; position-operator and intra-atomic contributions; comparisons of atom-centred and modern-theory approaches.
- **Topology and fragile obstructions**: obstructed atomic limits, fragile topology and Wannier-based diagnosis of higher-order topology (Bradlyn et al., Nature 2017; Po, Watanabe and Vishwanath).
- **Machine-learned Hamiltonians**: neural networks (DeepH, MACE-H) that predict tight-binding or Wannier-like Hamiltonians directly from structure, bypassing DFT for large systems (Module 42).

**Read next.** Marzari, Mostofi, Yates, Souza and Vanderbilt, "Maximally localized Wannier functions: theory and applications", *Rev. Mod. Phys.* 84, 1419 (2012). Vanderbilt, *Berry Phases in Electronic Structure Theory* (CUP, 2018). Pizzi et al., "Wannier90 as a community code", *J. Phys.: Condens. Matter* 32, 165902 (2020).
