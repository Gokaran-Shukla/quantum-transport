---
title: "Green's Functions and Lead Self-Energies"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 9 h
summary: The central object of quantum transport. Retarded and advanced Green's functions, the spectral function and local density of states; the Lehmann representation and analytic properties; the Dyson equation and the T-matrix; partitioning an infinite system into a device and leads, which turns leads into self-energies; surface Green's functions analytically, by decimation and by modes; bound states, resonances and sum rules; and the many-body Green's function, the quasiparticle and the self-energy as a preview of Parts V–VI. Project - surface spectral functions of semi-infinite crystals, from the SSH end state to the zigzag edge band of graphene, computed by decimation.
---

The Caroli formula $T = \mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ of Module 06 needs one object: the retarded Green's function of the device with the leads folded in. This module builds it from the ground up. Green's functions do more than give transmissions: they give densities of states, local charges, spectral functions measured by photoemission and tunnelling, and, in their many-body form, the self-energies that describe interactions in every advanced method of this course.

## 8.1 The retarded Green's function

For a single-particle Hamiltonian $H$ (a matrix in a tight-binding basis), the **retarded Green's function** is the resolvent

$$G^R(E) = \big[(E + i\eta)I - H\big]^{-1},\qquad \eta\to0^+,$$

and the **advanced** one is $G^A = (G^R)^\dagger$. In the time domain $G^R(t) = -\frac{i}{\hbar}\theta(t)e^{-iHt/\hbar}$: it propagates a particle forward in time, and $G^R_{ij}(t)$ is the amplitude to find at site $i$ at time $t$ an electron injected at site $j$ at time 0. The $+i\eta$ selects this causal solution and makes $G^R(E)$ analytic in the upper half of the complex energy plane.

In the eigenbasis $H|n\rangle = E_n|n\rangle$,

$$G^R(E) = \sum_n\frac{|n\rangle\langle n|}{E - E_n + i\eta},\qquad \frac{1}{x + i\eta} = \mathcal P\frac1x - i\pi\delta(x).$$

The **spectral function** and **local density of states** follow:

$$A(E) = i\big(G^R - G^A\big) = -2\operatorname{Im}G^R = 2\pi\sum_n|n\rangle\langle n|\,\delta(E - E_n),\qquad \rho_i(E) = \frac{A_{ii}(E)}{2\pi} = -\frac1\pi\operatorname{Im}G^R_{ii}(E).$$

The LDOS is what a scanning tunnelling microscope measures ($dI/dV\propto\rho(\mathbf r, eV)$ in the Tersoff–Hamann approximation). The spectral function obeys the **sum rule** $\int\frac{dE}{2\pi}A_{ii}(E) = 1$: every orbital holds exactly one state per spin, spread over energy.

:::quiz multi
Which statements about $G^R(E)$ for a finite Hermitian $H$ are correct?
- [x] Its poles lie at the eigenvalues, just below the real axis
- [x] $-\frac1\pi\operatorname{Im}\mathrm{Tr}\,G^R(E)$ is the total density of states
- [ ] $G^R$ is Hermitian
- [x] $G^R(E)$ is analytic for $\operatorname{Im}E > 0$
> Poles at $E = E_n - i\eta$. The trace of $-\frac1\pi\operatorname{Im}G$ sums the delta functions: the DOS. $G^R$ is not Hermitian ($G^A = G^{R\dagger}\neq G^R$); its anti-Hermitian part is the spectral function. Analyticity in the upper half plane is causality, and gives Kramers–Kronig relations between $\operatorname{Re}G$ and $\operatorname{Im}G$.
:::

## 8.2 The Dyson equation and the T-matrix

Split $H = H_0 + V$ with a known $G_0 = (E - H_0)^{-1}$. Then

$$G = G_0 + G_0VG = G_0 + G_0VG_0 + G_0VG_0VG_0 + \cdots,$$

the **Dyson equation**, an exact rearrangement whose series has a direct interpretation: propagate freely, scatter off $V$, propagate, scatter again. Summing the series defines the **T-matrix**:

$$G = G_0 + G_0TG_0,\qquad T = V + VG_0T = V(1 - G_0V)^{-1}.$$

For a single impurity $V = U|0\rangle\langle0|$ the series is geometric:

$$T(E) = \frac{U}{1 - UG_0^{00}(E)},\qquad G_{ij} = G^0_{ij} + G^0_{i0}\frac{U}{1 - UG^0_{00}}G^0_{0j}.$$

Poles of $T$ outside the band, where $1 = UG^0_{00}(E)$ with $G^0_{00}$ real, are **bound states**. For a 1D chain $G^0_{00}(E) = 1/\sqrt{E^2 - 4t^2}$ outside the band, so an impurity of any strength $U$ binds a state at $E_b = \mathrm{sgn}(U)\sqrt{U^2 + 4t^2}$: in 1D (and 2D) any attractive potential binds.

:::widget impurityspec
:::

:::exercise Impurity bound state from the T-matrix
For an infinite chain with hopping $t = 1$, $G^0_{00}(E) = \frac{1}{\sqrt{E - 2}\sqrt{E + 2}}$ for real $E$ outside the band (with the branch that decays: positive above the band, negative below). Write `g00(E)` returning this real value for $|E| > 2$, and `bound_state(U)` returning the bound-state energy (solve $1 = U\,g_{00}(E)$; return the closed form). Then write `ldos_impurity(E, U, eta=1e-3)` returning $-\frac1\pi\operatorname{Im}G_{00}$ at the impurity site, using the T-matrix and $G^0_{00}(E + i\eta) = 1/(\sqrt{z - 2}\sqrt{z + 2})$ with $z = E + i\eta$.

```python starter
import numpy as np

def g00(E):
    return 0.0

def bound_state(U):
    return 0.0

def ldos_impurity(E, U, eta=1e-3):
    return 0.0
```

```python solution
import numpy as np

def g00(E):
    return 1.0 / (np.sqrt(E - 2 + 0j) * np.sqrt(E + 2 + 0j)).real

def bound_state(U):
    return np.sign(U) * np.sqrt(U * U + 4.0)

def ldos_impurity(E, U, eta=1e-3):
    z = E + 1j * eta
    G0 = 1.0 / (np.sqrt(z - 2) * np.sqrt(z + 2))
    G = G0 / (1 - U * G0)              # G00 = G0 + G0 T G0 with T = U / (1 - U G0)
    return float(-np.imag(G) / np.pi)
```

```python tests
import numpy as np
from qt import green, chain
check_close(g00(3.0), 1 / np.sqrt(5), "above the band", tol=1e-12)
check_close(g00(-3.0), -1 / np.sqrt(5), "below the band", tol=1e-12)
for U in (0.5, -1.0, 2.0):
    Eb = bound_state(U)
    check(abs(Eb) > 2, f"U = {U}: bound state outside the band")
    check_close(U * g00(Eb), 1.0, f"U = {U}: pole condition", tol=1e-10)
H = chain(301, 0.0, 1.0); H[150, 150] = 1.0
check(abs(np.max(np.linalg.eigvalsh(H)) - bound_state(1.0)) < 1e-6, "agrees with diagonalising a long chain")
check_close(ldos_impurity(0.0, 0.0), 1 / (2 * np.pi), "clean chain LDOS at the band centre is 1/(2 pi t)", tol=1e-4)
check(ldos_impurity(0.0, 3.0) < ldos_impurity(0.0, 0.0), "a strong impurity depletes the band LDOS on its site")
```

**Line by line.** The product $\sqrt{E - 2}\sqrt{E + 2}$ with complex square roots picks the correct branch automatically: for $E > 2$ both roots are positive, for $E < -2$ both are $i$ times positive numbers and the product is negative. The pole condition $1 = U/\sqrt{E^2 - 4}$ gives $E^2 = U^2 + 4$, on the side of the band set by the sign of $U$. In the band, $z\to E + i\eta$ selects the retarded branch, the T-matrix gives $G_{00} = G^0_{00}/(1 - UG^0_{00})$, and its imaginary part is the LDOS. The clean value $1/2\pi$ at $E = 0$ is the 1D band-centre LDOS $1/(\pi\cdot2t)$. The bound state carries spectral weight $\big|\frac{d}{dE}(1 - Ug_{00})\big|^{-1}/U^2$ taken from the band, so the sum rule is kept.
:::

## 8.3 Partitioning: leads become self-energies

Divide an infinite system into a finite device $D$ and leads $L$, $R$:

$$H = \begin{pmatrix}H_L & V_{LD} & 0\\ V_{DL} & H_D & V_{DR}\\ 0 & V_{RD} & H_R\end{pmatrix}.$$

Solving $(E - H)G = I$ for the device block by eliminating the lead blocks gives

$$G_D(E) = \big[E - H_D - \Sigma_L(E) - \Sigma_R(E)\big]^{-1},\qquad \Sigma_L(E) = V_{DL}\,g_L(E)\,V_{LD},$$

where $g_L = (E + i\eta - H_L)^{-1}$ is the Green's function of the **isolated** semi-infinite lead. Only the surface block of $g_L$ enters, because $V_{LD}$ couples only the lead's surface. This is the most important equation of Part II. It is exact, and it turns an infinite problem into a finite one with an energy-dependent, non-Hermitian effective Hamiltonian $H_D + \Sigma(E)$:

- $\operatorname{Re}\Sigma$ shifts the device levels (hybridisation with the lead);
- $\Gamma = i(\Sigma - \Sigma^\dagger) = -2\operatorname{Im}\Sigma$ broadens them: $\Gamma/\hbar$ is the rate at which an electron escapes into the lead. The level becomes a resonance with lifetime $\hbar/\Gamma$.

The same "integrating out" works for any subsystem we do not want to treat explicitly: a substrate, a side chain, a bath of phonons (Module 24), or, in DMFT, the whole lattice around one site (Module 32).

:::quiz single
A device has one level $\varepsilon_0$ coupled with hopping $\tau$ to the end of a semi-infinite chain with hopping $t$. In the wide-band limit $|E|\ll2t$, what is the level's broadening $\Gamma$?
- [ ] $\tau$
- [x] $2\tau^2/t$
- [ ] $\tau^2/2t$
- [ ] $2t$
> $\Sigma = \tau^2g_s$ with surface Green's function $g_s(E) = \frac{E - i\sqrt{4t^2 - E^2}}{2t^2}$. At $E = 0$, $g_s = -i/t$, so $\Sigma = -i\tau^2/t$ and $\Gamma = -2\operatorname{Im}\Sigma = 2\tau^2/t$ (the half-width of the resonance is $\tau^2/t$). The quadratic dependence on $\tau$ is Fermi's golden rule: $\Gamma = 2\pi\tau^2\rho_s(E)$ with surface LDOS $\rho_s(0) = 1/\pi t$.
:::

## 8.4 Surface Green's functions

**Analytically (1D chain).** The surface element $g$ of a semi-infinite chain satisfies a self-similarity relation: removing the first site leaves an identical semi-infinite chain, so $g = 1/(E - \varepsilon - t^2g)$, whose retarded root is

$$g_s(E) = \frac{E - \varepsilon - \sqrt{(E - \varepsilon)^2 - 4t^2}}{2t^2},$$

with the branch chosen so that $\operatorname{Im}g_s\le0$ in the band and $|g_s|\to0$ far outside it (`qt.surface_g_1d`). For a lead with many orbitals per slice the same relation holds with matrices,

$$g_s = \big[E - H_{00} - H_{01}\,g_s\,H_{10}\big]^{-1},$$

a quadratic matrix equation solved by one of three standard methods:

1. **Iteration** of the fixed point: simple, but convergence is slow (linear in $1/\eta$).
2. **Decimation** (López Sancho, López Sancho and Rubio, 1985): eliminate every other layer repeatedly, doubling the effective layer thickness each step, so $2^n$ layers are folded in after $n$ steps. Convergence is quadratic; about 30 steps suffice for $\eta = 10^{-8}$. This is `qt.decimation`.
3. **Mode decomposition** (Ando, 1991): solve the generalised eigenproblem $[E - H_{00} - H_{01}\lambda - H_{10}\lambda^{-1}]\phi = 0$ for the Bloch factors $\lambda$, keep the right-going propagating ($|\lambda| = 1$, $v > 0$) and decaying ($|\lambda| < 1$) modes, and build $g_s$ in closed form. Exact for $\eta = 0$ and gives the channels explicitly; it is what Kwant uses.

:::exercise Sancho–Rubio decimation
Implement `surface_green(H00, H01, E, eta=1e-8, tol=1e-12, maxit=100)` by decimation: start with $\epsilon_s = \epsilon = H_{00}$, $\alpha = H_{01}$, $\beta = H_{01}^\dagger$; at each step $g = (z - \epsilon)^{-1}$, $\epsilon_s\mathrel{+}=\alpha g\beta$, $\epsilon\mathrel{+}=\alpha g\beta + \beta g\alpha$, $\alpha\leftarrow\alpha g\alpha$, $\beta\leftarrow\beta g\beta$; stop when $\|\alpha\|,\|\beta\| <$ `tol`; return $(z - \epsilon_s)^{-1}$.

```python starter
import numpy as np

def surface_green(H00, H01, E, eta=1e-8, tol=1e-12, maxit=100):
    return np.zeros_like(np.atleast_2d(H00), dtype=complex)
```

```python solution
import numpy as np

def surface_green(H00, H01, E, eta=1e-8, tol=1e-12, maxit=100):
    H00 = np.atleast_2d(H00).astype(complex)
    H01 = np.atleast_2d(H01).astype(complex)
    z = (E + 1j * eta) * np.eye(len(H00))
    eps_s, eps = H00.copy(), H00.copy()
    a, b = H01.copy(), H01.conj().T.copy()
    for _ in range(maxit):
        g = np.linalg.inv(z - eps)
        agb, bga = a @ g @ b, b @ g @ a
        eps_s = eps_s + agb
        eps = eps + agb + bga
        a, b = a @ g @ a, b @ g @ b
        if np.abs(a).max() < tol and np.abs(b).max() < tol:
            break
    return np.linalg.inv(z - eps_s)
```

```python tests
import numpy as np
from qt import surface_g_1d, chain
for E in (-1.3, 0.37, 2.6):
    check_close(surface_green(np.array([[0.0]]), np.array([[-1.0]]), E)[0, 0], surface_g_1d(E), f"1D chain at E = {E}", tol=1e-6)
W = 4
H00, H01 = chain(W, 0.0, 1.0), -np.eye(W)
gs = surface_green(H00, H01, -0.7123)
fixed = np.linalg.inv((-0.7123 + 1e-8j) * np.eye(W) - H00 - H01 @ gs @ H01.conj().T)
check_close(gs, fixed, "satisfies the self-consistency g = [E - H00 - H01 g H10]^-1", tol=1e-5)
check(np.all(np.imag(np.diag(gs)) <= 1e-9), "retarded: Im g_ii <= 0")
```

**Line by line.** Each pass eliminates the odd layers of the current effective chain: the surface layer picks up $\alpha g\beta$ (it is coupled to layer 2, which now couples to layer 3), bulk layers pick up couplings from both neighbours, and the new effective couplings skip a layer, $\alpha g\alpha$. After $n$ passes the effective coupling connects layers $2^n$ apart; it decays like $e^{-2^n\eta/v}$ inside the band and much faster outside, which sets the stopping test. The tests check the 1D analytic result and the defining fixed-point equation for a 4-site-wide strip, at an energy chosen away from the eigenvalues of $H_{00}$ (at those special energies the first inversion is nearly singular and the doubling loses precision; `qt.decimation` nudges the energy slightly to avoid this).
:::

## 8.5 The many-body Green's function

For interacting electrons the single-particle Green's function generalises to

$$G^R_{ij}(t) = -\frac{i}{\hbar}\theta(t)\big\langle\{c_i(t), c_j^\dagger(0)\}\big\rangle,$$

with Heisenberg operators and a thermal average. It still has a spectral representation (the **Lehmann representation**) over many-body eigenstates, $A(\omega)$ is still positive with the same sum rule, and its peaks are the energies to add or remove an electron, measured by photoemission and inverse photoemission. Interactions enter through the **self-energy**:

$$G(E) = \big[E - H_0 - \Sigma(E)\big]^{-1},$$

the Dyson equation again, with $\Sigma(E)$ now encoding interaction effects: energy shifts from $\operatorname{Re}\Sigma$, finite lifetimes from $\operatorname{Im}\Sigma$, and the **quasiparticle weight** $Z = [1 - \partial_E\operatorname{Re}\Sigma]^{-1}\le1$, the fraction of spectral weight left in the coherent peak. A Fermi liquid has $\operatorname{Im}\Sigma\propto(E - E_F)^2 + (\pi k_BT)^2$; a Mott insulator has a pole in $\Sigma$ at $E_F$. Hartree–Fock is the static (frequency-independent) self-energy; GW (Module 23), DMFT (Module 32) and diagrammatic Monte Carlo (Module 41) are increasingly complete approximations to $\Sigma$. In transport, the lead self-energies and the interaction self-energy simply add.

:::quiz multi
A photoemission spectrum shows a sharp peak near $E_F$ with weight 0.3 and a broad hump 1 eV below. In terms of the self-energy, which interpretations are reasonable?
- [x] $Z\approx0.3$: strong renormalisation, $\partial_E\operatorname{Re}\Sigma\approx-2.3$
- [x] The hump is an incoherent feature (for example a lower Hubbard band) carrying the missing weight
- [ ] The total spectral weight is 0.3 because interactions destroy electrons
- [x] The quasiparticle effective mass is enhanced by about $1/Z\approx3$ if $\Sigma$ is momentum independent
> $Z = 1/(1 - \partial_E\operatorname{Re}\Sigma) = 0.3$ gives $\partial_E\operatorname{Re}\Sigma = -2.33$. The sum rule keeps the total weight at 1, so the remaining 0.7 sits in incoherent structures. With a local (momentum-independent) self-energy, as in DMFT, $m^*/m = 1/Z$.
:::

## Challenge questions

1. **Sum rule for a resonance.** A level $\varepsilon_0$ coupled to a wide band has $G = 1/(E - \varepsilon_0 + i\Gamma/2)$. Verify $\int\frac{dE}{2\pi}A(E) = 1$ and find the occupation at $T = 0$ with the Fermi level at $\mu$.

:::answer Answer
$A = \Gamma/[(E - \varepsilon_0)^2 + \Gamma^2/4]$ is a Lorentzian of total area $2\pi$, so the sum rule holds. The occupation per spin is $n = \int_{-\infty}^\mu\frac{dE}{2\pi}A = \frac12 + \frac1\pi\arctan\frac{\mu - \varepsilon_0}{\Gamma/2}$: half filled when the level sits at $\mu$. This formula reappears in the Anderson model (Module 31), where the Friedel sum rule relates $n$ to the scattering phase shift $\delta = \pi n$.
:::

2. **Golden rule from the self-energy.** Show that $\Gamma(E) = 2\pi\sum_k|V_k|^2\delta(E - \epsilon_k)$ for a level coupled to states $|k\rangle$.

:::answer Answer
Integrating out the states $|k\rangle$ gives $\Sigma(E) = \sum_k\frac{|V_k|^2}{E - \epsilon_k + i\eta}$, so $-2\operatorname{Im}\Sigma = 2\pi\sum_k|V_k|^2\delta(E - \epsilon_k)$: Fermi's golden rule for the decay rate $\Gamma/\hbar$ into the continuum. The real part, $\mathcal P\sum_k\frac{|V_k|^2}{E - \epsilon_k}$, is the second-order level shift.
:::

3. **Why the device Green's function suffices.** Show that the current, the charge on the device and the transmission depend only on $G_D$ and $\Sigma_{L,R}$, not on the lead Green's functions away from the surface.

:::answer Answer
The transmission is $\mathrm{Tr}[\Gamma_LG_D\Gamma_RG_D^\dagger]$, the device charge is $\int\frac{dE}{2\pi}\mathrm{Tr}[G_D(\Gamma_Lf_L + \Gamma_Rf_R)G_D^\dagger]$ (Module 09), and both contain only device-sized matrices. The leads enter only through $\Sigma$, which depends on the surface block of $g$ because $V_{LD}$ is non-zero only on the surface. Everything inside the leads is summarised by the reservoir distributions $f_{L,R}$, which is why the leads must be ideal and in equilibrium.
:::

## Plan your project: surface spectral functions by decimation

Angle-resolved photoemission and STM measure surface spectral functions. You will compute them for two semi-infinite systems with the decimation method: the end of an SSH chain (a zero-dimensional "surface" with a topological end state) and the zigzag edge of a graphene half-plane, where the edge band appears in $A(k, E)$.

**What to build.**

1. The surface LDOS of the semi-infinite SSH chain, $-\frac1\pi\operatorname{Im}[g_s]_{AA}$, for $v > w$ and $v < w$, with the principal layer = one unit cell.
2. For graphene with a zigzag edge: at each momentum $k$ along the edge, the half-plane is a semi-infinite stack of zigzag chains, with $2\times2$ blocks $H_{00}(k)$, $H_{01}(k)$. Compute $A_s(k, E) = -2\operatorname{Im}\mathrm{Tr}\,g_s(k, E)$ and the bulk-projected spectrum.
3. Identify the edge band: weight at $E = 0$ for $|k| > 2\pi/3$ (in units of the edge lattice constant).

**Plan before you code.** Which unit cell (principal layer) makes the coupling nearest-neighbour only? For the SSH chain, which sublattice carries the end state? Why does the edge state exist only for $|k| > 2\pi/3$?

**Milestones.** (1) SSH surface LDOS with and without the end state. (2) Graphene blocks $H_{00}(k)$, $H_{01}(k)$. (3) $A_s(k, E)$ on a grid. (4) The edge band.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import decimation

def ssh_surface_ldos(E, v, w, eta=1e-3):
    H00 = np.array([[0.0, -v], [-v, 0.0]])          # one cell: A-B bond v
    H01 = np.array([[0.0, 0.0], [-w, 0.0]])          # B of this cell to A of the next: w (row B, column A_next)
    gs = decimation(H00, H01, E, eta=eta)
    return -np.imag(gs[0, 0]) / np.pi                # LDOS on the terminating A site

for v, w in ((1.0, 0.5), (0.5, 1.0)):
    vals = [ssh_surface_ldos(E, v, w) for E in (0.0, 0.3, 1.0)]
    print(f"SSH v={v}, w={w}: surface LDOS at E = 0, 0.3, 1.0 -> {np.round(vals, 3)}")

def graphene_blocks(k, t=1.0):
    """Zigzag edge along x (period 1); layers are zigzag chains (A, B) stacked in y.
    Inside a chain, A couples to B in the same and previous cell: -t (1 + e^{-ik}).
    Between chains, B of layer n couples to A of layer n+1: -t."""
    h = -t * (1 + np.exp(-1j * k))
    H00 = np.array([[0.0, h], [np.conj(h), 0.0]])
    H01 = np.array([[0.0, 0.0], [-t, 0.0]])          # B(n) -> A(n+1)
    return H00, H01

ks = np.linspace(-np.pi, np.pi, 61)
Es = np.linspace(-3.2, 3.2, 129)
A = np.zeros((len(Es), len(ks)))
for j, k in enumerate(ks):
    H00, H01 = graphene_blocks(k)
    for i, E in enumerate(Es):
        gs = decimation(H00, H01, E, eta=2e-2)
        A[i, j] = -2 * np.imag(np.trace(gs))
i0 = np.argmin(np.abs(Es))
edge = A[i0] > 10 * np.median(A[i0])
print("k values with a sharp E = 0 edge peak:", np.round(ks[edge], 2))
print(f"expected |k| > 2 pi / 3 = {2 * np.pi / 3:.3f}")
```

**SSH.** With the cell (A, B) joined by $v$ and B coupled to the next A by $w$, the surface site is an A atom bonded only by $v$. When $w > v$ the chain ends on a weak bond and the A sublattice hosts a zero-energy end state decaying as $(v/w)^n$: a large LDOS peak at $E = 0$ (of height $\approx(1 - v^2/w^2)/\pi\eta$). When $v > w$ the LDOS at $E = 0$ is zero (inside the gap $|E| < |v - w|$) and only the bulk bands, with square-root band edges, remain.

**Graphene blocks.** For a fixed momentum $k$ along the zigzag edge, each zigzag chain is a layer with one A and one B atom per period. Within a chain, A bonds to B in its own cell and in the neighbouring one, giving $-t(1 + e^{-ik})$; consecutive chains are joined by vertical B–A bonds. The half-plane at fixed $k$ is therefore a semi-infinite 1D chain of $2\times2$ blocks, and decimation gives its surface Green's function.

**Edge band.** At each $k$ the effective chain is an SSH chain with intracell hopping $|1 + e^{-ik}|t = 2t|\cos\frac k2|$ and intercell hopping $t$. Its end state exists when the intercell bond is the stronger one, $2|\cos\frac k2| < 1$, i.e. $|k| > 2\pi/3$: exactly the flat edge band of zigzag graphene, connecting the projections of the two Dirac cones at $k = \pm2\pi/3$. The program finds the sharp $E = 0$ peaks precisely there. Spin-polarised edge states predicted from this flat band (Fujita et al., 1996) have been seen in STM on atomically precise ribbons.
:::

## The research frontier

- **Green's-function embedding**: quantum embedding methods (DMET, self-energy embedding, Green's-function embedding of molecules on surfaces) use the partitioning idea to treat a small region with high-level methods and the rest with DFT.
- **Surface Green's functions for topological materials**: Wannier-based iterative Green's functions (WannierTools, Wu et al., 2018) compute Fermi arcs and surface states that ARPES measures on Weyl semimetals.
- **Non-Hermitian physics**: effective Hamiltonians $H + \Sigma$ with gain and loss have exceptional points and a non-Hermitian skin effect, now studied in photonic and electronic systems.

**Read next.** Economou, *Green's Functions in Quantum Physics* (Springer, 2006), Chapters 1, 5–6. Datta, *Quantum Transport: Atom to Transistor* (Cambridge, 2005), Chapters 8–9. Bruus and Flensberg, Chapters 8–9. López Sancho, López Sancho and Rubio, *J. Phys. F* 15, 851 (1985).
