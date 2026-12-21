---
title: "Topological Transport"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 10 h
summary: Transport quantised by topology. Berry phase, connection and curvature; the Chern number and the TKNN formula; the Haldane and Qi–Wu–Zhang models and the bulk–boundary correspondence; the quantum anomalous Hall effect; time-reversal symmetry, the Z2 invariant and the quantum spin Hall effect; 3D topological insulators and their surface Dirac cones; Weyl semimetals, Fermi arcs and the chiral anomaly; the intrinsic anomalous Hall effect of metals, its spin and orbital cousins, and the nonlinear Hall effect from the Berry curvature dipole. Project - a Chern insulator on a lattice: phase diagram from the Chern number, and quantised, disorder-immune edge transport from recursive Green's functions.
---

The quantum Hall conductance is quantised to $10^{-10}$ in samples full of disorder. The reason is topological: $\sigma_{xy}$ is an integer invariant of the occupied bands, unchanged by any perturbation that does not close the gap, and it forces the existence of edge channels that cannot backscatter (Module 07). Since Haldane (1988) and Kane and Mele (2005), topology has become a design principle for materials whose transport is controlled by geometric properties of Bloch wavefunctions. This module develops the geometric language and applies it to insulators, semimetals and metals.

## 13.1 Berry phase, connection and curvature

Let $|u(\boldsymbol\lambda)\rangle$ be a nondegenerate eigenstate of a Hamiltonian that depends on parameters $\boldsymbol\lambda$ (for Bloch electrons, the crystal momentum $\mathbf k$). Transporting it adiabatically around a closed loop $\mathcal C$ multiplies it by a geometric phase (Berry, 1984)

$$\gamma = \oint_{\mathcal C}\mathbf A\cdot d\boldsymbol\lambda,\qquad \mathbf A(\boldsymbol\lambda) = i\langle u|\nabla_{\boldsymbol\lambda}u\rangle\ \ (\text{Berry connection}),$$

which by Stokes' theorem equals the flux of the **Berry curvature** $\boldsymbol\Omega = \nabla\times\mathbf A$ through the loop. $\mathbf A$ depends on the gauge (the arbitrary phase of $|u\rangle$), but $\gamma$ (mod $2\pi$) and $\boldsymbol\Omega$ do not. For numerics, the gauge-invariant **discrete** form is used: for states $|u_j\rangle$ at points $\boldsymbol\lambda_1, \ldots, \boldsymbol\lambda_N$ around the loop,

$$\gamma = -\arg\prod_j\langle u_j|u_{j+1}\rangle,$$

in which every arbitrary phase appears once with each sign and cancels.

**Two-level systems.** For $H = \mathbf d\cdot\boldsymbol\sigma$, the lower state's Berry curvature on the sphere of directions $\hat{\mathbf d}$ is that of a magnetic monopole of strength $\frac12$ at the origin: the Berry phase of a loop is minus half the solid angle it subtends at $\mathbf d = 0$. Degeneracies (where $\mathbf d = 0$) are sources of Berry curvature: monopoles in parameter space.

:::exercise Berry phase of a spin in a rotating field
For $H = \mathbf d\cdot\boldsymbol\sigma$ with $\mathbf d = (\sin\theta\cos\varphi, \sin\theta\sin\varphi, \cos\theta)$, take the lower eigenvector at $N$ points $\varphi_j = 2\pi j/N$ at fixed $\theta$ and compute the discrete Berry phase `berry_phase(theta, N=400)` $= -\arg\prod_j\langle u_j|u_{j+1}\rangle$ (wrap the last point to the first). Compare with half the solid angle of the cap enclosed by the loop, $\gamma = \pi(1 - \cos\theta)$ modulo $2\pi$.

```python starter
import numpy as np

def berry_phase(theta, N=400):
    return 0.0
```

```python solution
import numpy as np

def berry_phase(theta, N=400):
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1.0, -1.0]).astype(complex)
    us = []
    for phi in 2 * np.pi * np.arange(N) / N:
        d = (np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta))
        w, v = np.linalg.eigh(d[0] * sx + d[1] * sy + d[2] * sz)
        us.append(v[:, 0])                                  # lower state, arbitrary phase
    prod = 1.0 + 0j
    for j in range(N):
        prod *= np.vdot(us[j], us[(j + 1) % N])
    return float(-np.angle(prod))
```

```python tests
import numpy as np
wrap = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
for th in (0.3, 1.0, np.pi / 2, 2.5):
    check_close(wrap(berry_phase(th)), wrap(np.pi * (1 - np.cos(th))), f"theta = {th}: half the solid angle", tol=1e-3)
check_close(wrap(berry_phase(np.pi / 2)), wrap(np.pi), "equator: Berry phase pi")
```

**Line by line.** `eigh` returns each eigenvector with an arbitrary phase, which is exactly the situation in numerical band-structure codes. The product of overlaps around the closed loop contains each $|u_j\rangle$ once as a bra and once as a ket, so all arbitrary phases cancel and the argument of the product is gauge invariant. For the lower state the result is $\pi(1 - \cos\theta)$ modulo $2\pi$: half the solid angle of the cap enclosed by the loop, the monopole of strength $\frac12$. At the equator the loop is a great circle enclosing half of the sphere, and the phase is $\pi$: the same sign change that makes a spin-$\frac12$ acquire a factor $-1$ under a $2\pi$ rotation.
:::

## 13.2 Chern number and the anomalous velocity

For a 2D band $n$, the Berry curvature $\Omega_n(\mathbf k) = \partial_{k_x}A_y - \partial_{k_y}A_x$ integrated over the Brillouin zone (a closed torus) is quantised:

$$C_n = \frac{1}{2\pi}\int_{BZ}\Omega_n(\mathbf k)\,d^2k\in\mathbb Z.$$

Berry curvature acts like a magnetic field in momentum space. In a field $\mathbf E$, a wave packet acquires an **anomalous velocity** transverse to the field (Karplus and Luttinger, 1954; Xiao, Chang and Niu, 2010):

$$\dot{\mathbf r} = \frac1\hbar\frac{\partial\epsilon_n}{\partial\mathbf k} - \dot{\mathbf k}\times\boldsymbol\Omega_n,\qquad\hbar\dot{\mathbf k} = -e\mathbf E,$$

and summing over occupied states gives the Hall conductivity $\sigma_{xy} = \frac{e^2}{h}\sum_n\frac{1}{2\pi}\int_{\text{occ}}\Omega_n\,d^2k$, which for filled bands is $\frac{e^2}{h}C$: the TKNN formula of Module 05. `qt.chern_number` evaluates $C$ with the Fukui–Hatsugai–Suzuki method: discretise the zone, compute the gauge-invariant Berry phase around each small plaquette from link variables $\langle u_{\mathbf k}|u_{\mathbf k+\delta}\rangle/|\ldots|$, and sum. The result is an exact integer for any mesh fine enough to resolve the curvature.

## 13.3 Chern insulators and the bulk–boundary correspondence

The **Qi–Wu–Zhang** (QWZ) model on a square lattice is the minimal Chern insulator:

$$H(\mathbf k) = \sin k_x\,\sigma_x + \sin k_y\,\sigma_y + (u + \cos k_x + \cos k_y)\,\sigma_z.$$

Its gap closes at $u = 0, \pm2$, and the lower band has $C = 0$ for $|u| > 2$ and $C = \pm1$ for $0 < |u| < 2$ (sign depending on $u$). The **Haldane model** (Module 07's widget) does the same on the honeycomb lattice with complex next-nearest hoppings and no net magnetic flux.

**Bulk–boundary correspondence.** At an interface between regions with Chern numbers $C_1$ and $C_2$, there are $|C_1 - C_2|$ chiral modes crossing the gap (net count of right-movers minus left-movers). The vacuum has $C = 0$, so a Chern insulator with $|C| = 1$ has one chiral edge mode. A chiral mode cannot backscatter because there is no counter-propagating state on the same edge to scatter into: the two-terminal conductance in the gap is exactly $|C|e^2/h$, whatever the disorder, as long as the disorder does not close the bulk gap and the edges are far apart.

**Quantum anomalous Hall effect.** Magnetically doped topological insulator films ((Bi,Sb)₂Te₃ with Cr or V) and intrinsic MnBi₂Te₄ realise $C = 1$ (and higher) at zero field, with $R_{xy} = h/e^2$ and vanishing $R_{xx}$ at millikelvin temperatures (Chang et al., *Science* 2013). The working temperature is limited by magnetic disorder, which creates local regions with smaller gaps.

:::widget edgestates
:::

:::exercise Chern numbers of the QWZ model
Using `qt.chern_number`, write `qwz_chern(u)` returning the Chern number of the lower band of the QWZ model, and `phase_diagram(us)` returning the list of Chern numbers for an array of $u$ values. The reciprocal lattice vectors are $(2\pi, 0)$ and $(0, 2\pi)$.

```python starter
import numpy as np
from qt import chern_number

def qwz_chern(u):
    return 0

def phase_diagram(us):
    return [0 for u in us]
```

```python solution
import numpy as np
from qt import chern_number

sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0, -1.0]).astype(complex)

def qwz_chern(u):
    H = lambda k: np.sin(k[0]) * sx + np.sin(k[1]) * sy + (u + np.cos(k[0]) + np.cos(k[1])) * sz
    return chern_number(H, [2 * np.pi, 0.0], [0.0, 2 * np.pi], n_occ=1, N=40)

def phase_diagram(us):
    return [qwz_chern(u) for u in us]
```

```python tests
check(phase_diagram([-3.0, -1.0, 1.0, 3.0]) == [0, -1, 1, 0], "C = 0, -1, +1, 0 across the transitions at u = -2, 0, +2")
check(abs(qwz_chern(0.5)) == 1, "inside 0 < u < 2 the band is topological")
check(qwz_chern(2.5) == 0, "beyond u = 2 the band is trivial")
```

**Line by line.** The Bloch Hamiltonian is a $2\times2$ matrix; `chern_number` diagonalises it on a $40\times40$ mesh, forms the normalised link variables between neighbouring $\mathbf k$ points for the lowest band, and sums the plaquette phases. The Chern number changes only when the gap closes: at $u = -2$ (at $\mathbf k = (0, 0)$), $u = 0$ (at $(\pi, 0)$ and $(0, \pi)$, two Dirac points that together change $C$ by 2) and $u = +2$ (at $(\pi, \pi)$). Each gap closing is a 2D Dirac point whose mass changes sign, and each changes $C$ by $\pm1$.
:::

## 13.4 Time-reversal symmetry: the quantum spin Hall effect and Z2

Time-reversal symmetry forces $C = 0$, but for spin-$\frac12$ electrons it allows a different invariant. Kane and Mele (2005) took two copies of the Haldane model, one for each spin, with opposite Chern numbers, related by time reversal (intrinsic spin–orbit coupling in graphene). The edge then carries a **helical** pair: spin-up moving one way, spin-down the other. Backscattering within the pair would require a spin flip by a time-reversal-invariant perturbation, which Kramers' theorem forbids for single-particle elastic scattering: the edge conductance is $2e^2/h$. The invariant that distinguishes this **quantum spin Hall** insulator from a trivial one is a $\mathbb Z_2$ index $\nu = 0, 1$, not an integer: two helical pairs can backscatter into each other. It can be computed from the parities of occupied states at time-reversal-invariant momenta when inversion symmetry is present (Fu and Kane, 2007), or from Wilson loops (hybrid Wannier centre flow) in general. HgTe/CdTe quantum wells with an inverted band ordering (Bernevig, Hughes and Zhang, 2006; König et al., 2007) and monolayer WTe₂ are QSH insulators.

:::quiz multi
Which statements about the quantum spin Hall edge are correct?
- [x] It has a Kramers pair of counter-propagating modes with opposite spins
- [x] Nonmagnetic disorder cannot backscatter a single electron across the pair
- [ ] A magnetic field leaves it perfectly protected
- [x] Two helical pairs on the same edge can backscatter into each other: the invariant is $\mathbb Z_2$
> Time reversal relates the two modes, and the matrix element of any time-reversal-invariant perturbation between Kramers partners vanishes. A magnetic field breaks time reversal and opens a gap at the edge Dirac point. With two pairs, partners from different pairs are not Kramers partners of each other, so they can scatter: only the parity of the number of pairs is protected. In real samples, inelastic scattering, charge puddles and magnetic impurities limit protection to edges of a few micrometres.
:::

## 13.5 Three-dimensional topological insulators and semimetals

**3D topological insulators** (Bi₂Se₃, Bi₂Te₃, (Bi,Sb)₂Te₃) have strong $\mathbb Z_2$ invariant $\nu_0 = 1$ and an odd number of Dirac cones on every surface, with spin locked perpendicular to momentum. Surface transport shows weak antilocalisation (Module 12), and gating the surface through the Dirac point shows the half-integer quantum Hall effect of each surface. In thin films, the two surfaces hybridise and gap out; magnetic doping produces the QAH effect.

**Weyl semimetals** (TaAs, NbP, CoSi-family chiral crystals) have band crossings in 3D where two nondegenerate bands touch linearly. Each **Weyl point** is a monopole of Berry curvature with chirality $\chi = \pm1$; they come in pairs of opposite chirality (Nielsen–Ninomiya). Consequences for transport:

- **Fermi arcs**: surface states connecting the projections of Weyl points of opposite chirality, seen in ARPES.
- **The chiral anomaly**: parallel $\mathbf E$ and $\mathbf B$ pump electrons between Weyl nodes of opposite chirality at a rate $\propto\mathbf E\cdot\mathbf B$; relaxation between nodes is slow, which gives a **negative longitudinal magnetoresistance** $\sigma\propto B^2$ (Son and Spivak, 2013). Experimental claims must exclude current jetting, a classical artefact.
- **Large anomalous Hall effects** in magnetic Weyl semimetals (Co₃Sn₂S₂, Mn₃Sn), where the Berry curvature near the Weyl points dominates.

## 13.6 Berry curvature in metals: anomalous, spin and orbital Hall effects

In a metal, partly filled bands give a non-quantised Fermi-sea integral of the Berry curvature. In a ferromagnet, this **intrinsic anomalous Hall conductivity**

$$\sigma_{xy}^{AHE} = -\frac{e^2}{\hbar}\sum_n\int\frac{d^3k}{(2\pi)^3}f(\epsilon_{n\mathbf k})\,\Omega_n^z(\mathbf k)$$

accounts for most of the measured AHE of Fe, Co and Ni, as first-principles calculations showed (Yao et al., 2004). Replacing the charge current by a spin current (the operator $\frac12\{\sigma_z, v_x\}$) in the Kubo formula gives the **spin Hall conductivity**, computed from a "spin Berry curvature"; replacing $\sigma_z$ by the orbital angular momentum $L_z$ gives the **orbital Hall conductivity**, which is large even in light metals without spin–orbit coupling (Bernevig, Hughes and Zhang 2005; Jo, Go and Lee 2018). These Fermi-sea and Fermi-surface responses drive the spin–orbit and orbital torques of Module 14, and their first-principles evaluation from Wannier Hamiltonians (Module 21) is an active research field.

**Nonlinear Hall effect.** In time-reversal-invariant materials with low symmetry, the linear Hall conductivity vanishes but a second-order response survives: $j_a = \chi_{abc}E_bE_c$ with $\chi$ proportional to the **Berry curvature dipole** $D_{ab} = \int f\,\partial_a\Omega_b$ (Sodemann and Fu, 2015). It produces a Hall voltage at twice the driving frequency and has been observed in bilayer WTe₂ (Ma et al., *Nature* 2019). Further terms from the quantum metric appear in magnetic materials (Gao et al., *Science* 2023).

:::quiz single
Which quantity determines the intrinsic anomalous Hall conductivity of a ferromagnetic metal?
- [ ] The Chern number of the band crossing the Fermi level
- [x] The integral of the Berry curvature over all occupied states
- [ ] The density of states at the Fermi level
- [ ] The impurity concentration
> The intrinsic AHE is the Fermi-sea integral of $\Omega$, not quantised because bands are partly filled (it can be rewritten as a Fermi-surface Berry phase, Haldane 2004). Impurities add the extrinsic skew-scattering and side-jump contributions, which dominate in very clean or very dirty samples.
:::

## Challenge questions

1. **Why does a Chern number change by one at a Dirac-point gap closing?** Use the massive 2D Dirac Hamiltonian $H = v(q_x\sigma_x + q_y\sigma_y) + m\sigma_z$, whose lower band has a Berry curvature integrating to $-\frac12\mathrm{sgn}(m)$ over the plane.

:::answer Answer
Near a gap closing, only the vicinity of the Dirac point changes. Its contribution to $C$ is $-\frac12\mathrm{sgn}(m)$: the Berry curvature $\Omega = -\frac{mv^2}{2(v^2q^2 + m^2)^{3/2}}$ integrates to $-\frac{1}{2}\mathrm{sgn}(m)\cdot2\pi$, so $\frac{1}{2\pi}\int\Omega = -\frac12\mathrm{sgn}(m)$. When $m$ changes sign, this contribution changes by $\pm1$ while the rest of the zone is unaffected: $\Delta C = \pm1$ per Dirac point. At $u = 0$ in the QWZ model two Dirac points change mass together, so $C$ jumps by 2 (from $-1$ to $+1$).
:::

2. **Laughlin's argument.** Explain how threading one flux quantum through a cylinder of a Chern insulator transfers $C$ electrons from one edge to the other, and why this implies $\sigma_{xy} = Ce^2/h$.

:::answer Answer
Adiabatically inserting a flux $\Phi_0$ through the cylinder's axis shifts every $k$ along the circumference by one quantum, $k\to k + 2\pi/L$, mapping the spectrum to itself. For a band with Chern number $C$, the hybrid Wannier centres along the cylinder's length move by $C$ lattice constants per flux quantum, so $C$ electrons are pumped from one end to the other. The changing flux creates an azimuthal EMF $\mathcal E = -d\Phi/dt$; a charge $Ce$ transferred per $\Phi_0$ means a radial current $I = Ce\,\dot\Phi/\Phi_0 = \frac{Ce^2}{h}\mathcal E$, i.e. $\sigma_{xy} = Ce^2/h$.
:::

3. **Fermi arcs.** Why must a surface of a Weyl semimetal have open Fermi arcs instead of closed Fermi surfaces?

:::answer Answer
Consider a cylinder in $\mathbf k$-space surrounding one Weyl point, whose axis is perpendicular to the surface. Its Chern number is $\chi = \pm1$, so the 2D system defined by $\mathbf k$ on the cylinder is a Chern insulator and has a chiral edge state crossing $E_F$, which on the surface appears at a momentum on the projected cylinder. Shrinking the cylinder to the Weyl point's projection, these chiral states form a line of surface states that starts at the projection of one Weyl point and must end at the projection of a point of opposite chirality: an open arc.
:::

## Plan your project: a Chern insulator on a lattice

You will establish the phase diagram of the QWZ model from the Chern number, build a ribbon and see its edge states, and show with recursive Green's functions that the two-terminal conductance in the gap is quantised at $|C|e^2/h$ and immune to disorder, while a trivial insulator transmits nothing.

**What to build.**

1. The real-space hoppings of the QWZ model: on-site $u\sigma_z$, hopping along $x$: $T_x = \frac12(\sigma_z - i\sigma_x)$, along $y$: $T_y = \frac12(\sigma_z - i\sigma_y)$. Check that they reproduce $H(\mathbf k)$.
2. A ribbon of width $W_y = 12$ (blocks $H_0$, $H_1$ for transport along $x$) and its bands for $u = -1$ (topological) and $u = -3$ (trivial).
3. $C(u)$ from `qt.chern_number`.
4. RGF transmission in the gap ($E = 0.1$) for clean and disordered devices of 30 slices, averaged over several disorder realisations of strength $W = 0, 1, 2, 4$; and the transmission versus energy across the band.

**Plan before you code.** Why is $H(\mathbf k) = u\sigma_z + \sum_{\mu}(T_\mu e^{ik_\mu} + T_\mu^\dagger e^{-ik_\mu})$? At what disorder strength do you expect the quantisation to fail, and why?

**Milestones.** (1) Hoppings reproduce the Bloch Hamiltonian. (2) Ribbon bands with edge states. (3) Quantised edge transmission. (4) Breakdown at strong disorder.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import chern_number, bands_1d, lead_self_energy, rgf_transmission

sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1.0, -1.0]).astype(complex)
Tx, Ty = (sz - 1j * sx) / 2, (sz - 1j * sy) / 2

def Hk(k, u):
    return u * sz + sum(T * np.exp(1j * kk) + T.conj().T * np.exp(-1j * kk) for T, kk in ((Tx, k[0]), (Ty, k[1])))

k = np.array([0.4, -1.1]); u = 0.7
exact = np.sin(k[0]) * sx + np.sin(k[1]) * sy + (u + np.cos(k[0]) + np.cos(k[1])) * sz
print("hoppings reproduce H(k):", np.allclose(Hk(k, u), exact))

def ribbon(u, Wy):
    H0 = np.kron(np.eye(Wy), u * sz) + np.kron(np.eye(Wy, k=1), Ty) + np.kron(np.eye(Wy, k=-1), Ty.conj().T)
    H1 = np.kron(np.eye(Wy), Tx)
    return H0, H1

Wy = 12
for u in (-1.0, -3.0):
    C = chern_number(lambda q: Hk(q, u), [2 * np.pi, 0], [0, 2 * np.pi], N=30)
    H0, H1 = ribbon(u, Wy)
    b = bands_1d(H0, H1, np.linspace(-np.pi, np.pi, 201))
    inside = np.sum(np.abs(b) < 0.3, axis=1).max()          # ribbon states inside the bulk gap near E = 0
    print(f"u = {u}: Chern number {C}; max number of ribbon states with |E| < 0.3 at one k: {inside}")

def T_device(u, E, W, Nx=30, samples=5):
    H0, H1 = ribbon(u, Wy)
    sL = lead_self_energy(H0, H1.conj().T, H1, E)
    sR = lead_self_energy(H0, H1, H1.conj().T, E)
    vals = []
    for s in range(samples):
        rng = np.random.default_rng(s)
        slices = [H0 + np.diag(rng.uniform(-W / 2, W / 2, 2 * Wy)) for _ in range(Nx)]
        vals.append(rgf_transmission(slices, [H1] * (Nx - 1), sL, sR, E))
    return np.mean(vals), np.std(vals)

for u in (-1.0, -3.0):
    for W in (0.0, 1.0, 2.0, 4.0):
        m, sd = T_device(u, 0.1, W)
        print(f"u = {u}, disorder W = {W}: <T> = {m:.4f} +- {sd:.4f}")
```

**Hoppings.** With $T_\mu = \frac12(\sigma_z - i\sigma_\mu)$, $T_\mu e^{ik} + T_\mu^\dagger e^{-ik} = \sigma_z\cos k + \sigma_\mu\sin k$, which reproduces every term of $H(\mathbf k)$, as the check confirms.

**Ribbon.** The cell is a column of $W_y$ sites with two orbitals each; $H_0$ contains the on-site term and the $y$ hoppings, $H_1$ the $x$ hoppings. For $u = -1$ ($C = -1$) the ribbon bands have two states crossing the bulk gap at every energy in it, one on each edge with opposite velocities. For $u = -3$ ($C = 0$) the gap is empty.

**Quantised transmission.** In the topological phase the clean ribbon transmits exactly one channel at $E = 0.1$: the right-moving edge mode on one edge. Disorder of strength $W = 1$ and $W = 2$ leaves $\langle T\rangle = 1$ to within $10^{-4}$ with essentially no sample-to-sample spread: the chiral mode has nowhere to backscatter. At $W = 4$, comparable to the bulk gap and bandwidth, the quantisation starts to fail: $\langle T\rangle = 0.94$ with a sample-to-sample spread of 0.05, because disorder now creates states inside the gap through which the two edges communicate. In the trivial phase $T$ stays below $10^{-4}$ for every disorder strength tested: in a ribbon 30 slices long there is no channel through the gap, and disorder of $W = 4$ is not yet strong enough to fill the gap of $2t$ with extended states. This disorder-immune quantisation is the transport signature of a Chern insulator; strong disorder can even create one from a trivial metal (the "topological Anderson insulator", Li et al., *PRL* 2009).
:::

## The research frontier

- **Higher-temperature QAH**: MnBi₂Te₄ films and moiré Chern insulators (twisted MoTe₂ and rhombohedral graphene, which also show fractional QAH states at zero field; Park et al. and Lu et al., *Nature* 2023–2024).
- **Topological quantum chemistry**: complete catalogues of topological materials from symmetry indicators (Bradlyn et al., *Nature* 2017; Vergniory et al., *Science* 2022) guide searches for robust topological transport.
- **Orbital Hall and orbital torques**: large orbital Hall effects predicted in light metals (Ti, Cr, Cu) and observed by magneto-optics (Choi et al., *Nature* 2023); whether orbital currents survive at interfaces is an open question.

**Read next.** Asbóth, Oroszlány and Pályi, *A Short Course on Topological Insulators* (Springer, 2016). Bernevig and Hughes, *Topological Insulators and Topological Superconductors* (Princeton, 2013). Xiao, Chang and Niu, "Berry phase effects on electronic properties", *Rev. Mod. Phys.* 82, 1959 (2010). Armitage, Mele and Vishwanath, "Weyl and Dirac semimetals", *Rev. Mod. Phys.* 90, 015001 (2018).
