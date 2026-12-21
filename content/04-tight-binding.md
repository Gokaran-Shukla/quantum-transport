---
title: "Tight-Binding Models and Band Structure"
part: Part I · Foundations
focus: ★★★ Core
time: 8 h
summary: The workhorse of quantum transport. Bloch's theorem and the Bloch Hamiltonian; the linear combination of atomic orbitals and Slater–Koster parameters; chains, dimerised chains and the SSH model; the square lattice and graphene with its Dirac cones; effective masses, group velocities and densities of states with van Hove singularities; nanoribbons and edge states; magnetic fields through the Peierls substitution and the Hofstadter butterfly; and the number of channels from a band structure. Project - graphene nanoribbons, from band structure to the ballistic conductance staircase.
---

Almost every transport calculation in this course, from a two-site model to a DFT-derived Hamiltonian of a thousand atoms, is a **tight-binding** calculation: electrons occupy localised orbitals on atoms and hop between them. Tight binding is simple enough to solve by hand for chains and lattices, flexible enough to describe graphene, topological insulators and transition-metal oxides, and exact in the sense that any band structure can be represented in a basis of localised Wannier functions (Module 21). This module builds the toolkit.

## 4.1 Bloch's theorem and the Bloch Hamiltonian

In a crystal with lattice vectors $\mathbf R$, the Hamiltonian commutes with translations, so eigenstates can be chosen as Bloch waves: $\psi_{n\mathbf k}(\mathbf r + \mathbf R) = e^{i\mathbf k\cdot\mathbf R}\psi_{n\mathbf k}(\mathbf r)$, with crystal momentum $\mathbf k$ in the Brillouin zone and band index $n$.

In a tight-binding model with orbitals $\alpha$ in each unit cell and hopping matrices $h_{\alpha\beta}(\mathbf R) = \langle\alpha,\mathbf 0|\hat H|\beta,\mathbf R\rangle$, Bloch sums $|\beta,\mathbf k\rangle = \frac{1}{\sqrt N}\sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}|\beta,\mathbf R\rangle$ reduce the infinite problem to a small matrix at each $\mathbf k$:

$$H(\mathbf k)_{\alpha\beta} = \sum_{\mathbf R}h_{\alpha\beta}(\mathbf R)\,e^{i\mathbf k\cdot\mathbf R},\qquad H(\mathbf k)\,u_{n\mathbf k} = E_n(\mathbf k)\,u_{n\mathbf k}.$$

An infinite crystal with $N_{orb}$ orbitals per cell is solved by diagonalising an $N_{orb}\times N_{orb}$ matrix at each $\mathbf k$. This is how DFT band structures are computed too (Module 20).

**The monatomic chain.** One orbital per site, on-site energy $\varepsilon$, nearest-neighbour hopping $-t$:

$$E(k) = \varepsilon - 2t\cos ka,\qquad v(k) = \frac1\hbar\frac{dE}{dk} = \frac{2ta}{\hbar}\sin ka,\qquad m^* = \hbar^2\Big(\frac{d^2E}{dk^2}\Big)^{-1}_{k=0} = \frac{\hbar^2}{2ta^2}.$$

The band has width $4t$; near its bottom electrons behave as free particles with mass $m^*$ and near its top as particles with negative mass (holes). A narrow band (small $t$) means heavy electrons, a key ingredient of correlated materials.

:::widget bands1d chain
:::

:::quiz single
A chain has lattice constant $a = 0.25$ nm and hopping $t = 2$ eV. What is the effective mass at the bottom of the band?
- [ ] $0.1\,m_e$
- [x] about $0.30\,m_e$
- [ ] $1\,m_e$
- [ ] $3.3\,m_e$
> $m^* = \hbar^2/(2ta^2)$. With $\hbar^2/2m_e = 0.0381$ eV nm², $m^*/m_e = 0.0381/(ta^2) = 0.0381/(2\cdot0.0625) = 0.305$. Wide bands and short bonds give light electrons; narrow $d$ and $f$ bands give heavy ones.
:::

## 4.2 Orbitals and Slater–Koster parameters

Where do the hoppings come from? In the linear combination of atomic orbitals (LCAO), the hopping between orbitals on two atoms depends on the orbitals' symmetry and on the direction cosines $(l, m, n)$ of the bond. Slater and Koster (1954) showed that all two-centre integrals reduce to a few parameters per pair of orbital types: $V_{ss\sigma}$, $V_{sp\sigma}$, $V_{pp\sigma}$, $V_{pp\pi}$, $V_{dd\sigma}$, $V_{dd\pi}$, $V_{dd\delta}$, and so on. For example,

$$E_{s,x} = l\,V_{sp\sigma},\qquad E_{x,x} = l^2V_{pp\sigma} + (1-l^2)V_{pp\pi},\qquad E_{x,y} = lm\,(V_{pp\sigma} - V_{pp\pi}).$$

Fitted parameter sets (Harrison's universal parameters, Papaconstantopoulos' handbook, Jancu's $sp^3d^5s^*$ for semiconductors) reproduce band structures well; modern practice extracts them from DFT through Wannier functions (Module 21) or trains them with machine learning (Module 42). Orthogonality of the basis is an approximation: in a non-orthogonal basis the eigenproblem becomes $H(\mathbf k)u = ES(\mathbf k)u$ with an overlap matrix $S$, as in SIESTA and other LCAO DFT codes used for DFT+NEGF (Module 22).

## 4.3 Two sites per cell: dimers, SSH and gaps

With two orbitals per cell (sites A and B), $H(k)$ is $2\times2$:

$$H(k) = \begin{pmatrix}\varepsilon_A & -(v + we^{-ik})\\ -(v + we^{ik}) & \varepsilon_B\end{pmatrix},\qquad E_\pm(k) = \frac{\varepsilon_A+\varepsilon_B}{2}\pm\sqrt{\Big(\frac{\varepsilon_A-\varepsilon_B}{2}\Big)^2 + |v + we^{ik}|^2}.$$

Two mechanisms open a gap at the zone boundary: different on-site energies ($\varepsilon_A\neq\varepsilon_B$, an ionic insulator), or alternating hoppings ($v\neq w$, the Peierls/SSH dimerisation of polyacetylene). The **Su–Schrieffer–Heeger (SSH)** chain with $\varepsilon_A = \varepsilon_B$ has two phases with the same bulk spectrum but different topology: for $w > v$ the vector $v + we^{ik}$ winds around the origin once as $k$ crosses the zone, and a finite chain has zero-energy states bound to its ends. These end states are the 1D prototype of the topological edge states of Module 13.

:::exercise SSH chain: bulk gap and end states
Write `ssh_bands(v, w, k)` returning the two bands $\pm|v + we^{ik}|$ as an array of shape `(len(k), 2)` (lower band first), and `end_states(v, w, N)` returning the number of eigenvalues of an open SSH chain of `N` unit cells (use `qt.ssh`) with $|E| < 10^{-6}$.

```python starter
import numpy as np
from qt import ssh

def ssh_bands(v, w, k):
    return np.zeros((len(k), 2))

def end_states(v, w, N):
    return 0
```

```python solution
import numpy as np
from qt import ssh

def ssh_bands(v, w, k):
    e = np.abs(v + w * np.exp(1j * np.asarray(k)))
    return np.stack([-e, e], axis=1)

def end_states(v, w, N):
    E = np.linalg.eigvalsh(ssh(N, v, w))
    return int(np.sum(np.abs(E) < 1e-6))
```

```python tests
import numpy as np
k = np.linspace(-np.pi, np.pi, 101)
B = ssh_bands(1.0, 0.6, k)
check_close(B[50], [-1.6, 1.6], "k = 0: |v + w|")
check_close(B[0], [-0.4, 0.4], "zone edge: |v - w| (the gap edge)")
check(end_states(1.0, 0.5, 30) == 0, "v > w: trivial, no end states")
check(end_states(0.5, 1.0, 30) == 2, "w > v: topological, one zero mode at each end")
check(end_states(1.0, 1.0, 30) == 0, "v = w: gapless bulk, no isolated end states")
```

**Line by line.** The bands are the eigenvalues of the $2\times2$ off-diagonal Bloch matrix, $\pm|v + we^{ik}|$; the gap $2|v - w|$ sits at $k = \pi$. For the open chain, `qt.ssh` starts and ends with a strong or weak bond depending on $v$ and $w$. When the end bonds are the weak ones ($v < w$, the chain ends with a dangling site coupled by $v$), each end hosts a state at zero energy whose amplitude decays into the bulk as $(v/w)^n$. With 30 cells, the overlap of the two end states is about $(0.5)^{30}$, far below $10^{-6}$.
:::

## 4.4 Two dimensions: square lattice and graphene

**Square lattice**: $E(\mathbf k) = -2t(\cos k_xa + \cos k_ya)$. At half filling the Fermi surface is a square (perfect nesting), and the density of states has a logarithmic van Hove singularity at $E = 0$ from the saddle points at $(\pi, 0)$ and $(0, \pi)$. Both features make the 2D Hubbard model unstable towards antiferromagnetism.

**Graphene**: a honeycomb lattice with two carbon atoms (A, B) per cell and one $p_z$ orbital each. With nearest-neighbour vectors $\boldsymbol\delta_{1,2,3}$ and $f(\mathbf k) = \sum_je^{i\mathbf k\cdot\boldsymbol\delta_j}$,

$$H(\mathbf k) = \begin{pmatrix}0 & -tf(\mathbf k)\\ -tf^*(\mathbf k) & 0\end{pmatrix},\qquad E_\pm = \pm t|f(\mathbf k)|,\qquad t\approx2.7\ \mathrm{eV}.$$

$f(\mathbf k) = 0$ at the two inequivalent corners $\mathbf K$, $\mathbf K'$ of the Brillouin zone. Expanding around them, $\mathbf k = \mathbf K + \mathbf q$:

$$H\approx\hbar v_F\begin{pmatrix}0 & q_x - iq_y\\ q_x + iq_y & 0\end{pmatrix} = \hbar v_F\,\boldsymbol\sigma\cdot\mathbf q,\qquad v_F = \frac{3ta}{2\hbar}\approx10^6\ \mathrm{m/s},$$

with $a = 0.142$ nm the C–C distance. Electrons in graphene obey a massless Dirac equation, with the sublattice playing the role of spin ("pseudospin"). Consequences for transport: a density of states $\nu(E)\propto|E|$ that vanishes at the Dirac point, Klein tunnelling (perfect transmission through barriers at normal incidence, because backscattering would flip the pseudospin), a Berry phase $\pi$ around each cone (giving weak antilocalisation and the half-integer quantum Hall effect), and a minimum conductivity of order $4e^2/\pi h$.

:::quiz multi
Which properties of graphene follow from the Dirac form $\hbar v_F\boldsymbol\sigma\cdot\mathbf q$?
- [x] The energy is linear in $|\mathbf q|$: $E = \pm\hbar v_F|\mathbf q|$
- [x] The density of states vanishes linearly at the Dirac point
- [ ] Electrons have an effective mass $m^* = \hbar^2/(2ta^2)$
- [x] A smooth potential cannot backscatter an electron at normal incidence (Klein tunnelling)
> The cones are linear, so the DOS per area is $\nu(E) = \frac{2|E|}{\pi\hbar^2v_F^2}$ (with spin and valley degeneracy 4). There is no parabolic band bottom and no finite mass. Backscattering $\mathbf q\to-\mathbf q$ requires flipping the pseudospin, which a potential diagonal in the sublattice (smooth on the atomic scale) cannot do.
:::

## 4.5 Ribbons, edges and channels

Cutting a 2D crystal into a strip of width $W$ quantises the transverse momentum and turns the 2D bands into many 1D **subbands**. A ribbon is a 1D crystal with a large unit cell; its Bloch Hamiltonian $H(k) = H_0 + H_1e^{ik} + H_1^\dagger e^{-ik}$ is built from the cell block $H_0$ and the coupling $H_1$ to the next cell. The library provides `qt.graphene_ribbon(W, kind)` and `qt.bands_1d(H0, H1, k)`.

**The number of channels.** In a perfect ribbon, every right-moving state at energy $E$ is a channel with $T = 1$, so the ballistic conductance is

$$G(E) = G_0\,M(E),\qquad M(E) = \#\{\text{bands crossing } E\text{ with } v > 0\}.$$

As $E$ crosses the bottom of each subband, $M$ jumps by one: a conductance staircase, the band-structure origin of the quantised conductance of Module 01.

Graphene ribbons show striking edge physics:

- **Zigzag** ribbons have flat bands at $E = 0$ near $k = \pi$ (in units of the cell): states localised on the edges, with a huge density of states that makes them unstable to edge magnetism when interactions are included.
- **Armchair** ribbons are metallic when the number of dimer lines is $3p + 2$ and gapped otherwise (in nearest-neighbour tight binding), with gaps $\propto 1/W$. Gapped armchair ribbons are candidate transistor channels; bottom-up synthesis (Cai et al., *Nature* 2010) makes them atomically precise.

:::exercise Ballistic conductance from a band structure
Write `n_channels(H0, H1, E, nk=2001)` that counts the right-moving channels of a 1D lead at energy `E` from its Bloch bands: sample $k\in[-\pi, \pi)$, find each band's crossings of `E` (sign changes of $E_n(k) - E$) and count those where the band slope is positive. Test it on a chain and on graphene ribbons.

```python starter
import numpy as np
from qt import bands_1d

def n_channels(H0, H1, E, nk=2001):
    return 0
```

```python solution
import numpy as np
from qt import bands_1d

def n_channels(H0, H1, E, nk=2001):
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    bands = bands_1d(H0, H1, k) - E                 # shape (nk, nbands)
    nxt = np.roll(bands, -1, axis=0)                # periodic in k
    up = (bands < 0) & (nxt >= 0)                   # crossing E from below as k increases: positive slope
    return int(up.sum())
```

```python tests
import numpy as np
from qt import graphene_ribbon
check(n_channels(np.array([[0.0]]), np.array([[-1.0]]), 0.3) == 1, "a chain inside its band has one channel")
check(n_channels(np.array([[0.0]]), np.array([[-1.0]]), 2.5) == 0, "outside the band: no channel")
H0, H1 = graphene_ribbon(5, "armchair")
check(n_channels(H0, H1, 0.05) == 1, "metallic armchair ribbon (W = 5) has one channel at the Dirac point")
H0, H1 = graphene_ribbon(6, "armchair")
check(n_channels(H0, H1, 0.05) == 0, "W = 6 armchair ribbon is gapped")
H0, H1 = graphene_ribbon(8, "zigzag")
check(n_channels(H0, H1, 0.3) == 1, "zigzag ribbon near E = 0 has one channel")
check(n_channels(H0, H1, 1.2) >= 3, "more subbands open at higher energy")
```

**Line by line.** Sampling one full Brillouin zone and treating it as periodic (with `np.roll`) catches crossings at the zone boundary. A band crosses $E$ with positive slope exactly where $E_n(k) - E$ changes sign from negative to positive between consecutive $k$ points; each such crossing is one right-moving channel. Counting crossings with negative slope instead would give the same number (left movers), since every closed band crosses each energy an even number of times. `eigvalsh` returns sorted eigenvalues, so at band crossings two bands may swap labels; the count of sign changes is unaffected because it only depends on the sorted set at each $k$.
:::

## 4.6 Magnetic fields: the Peierls substitution

A vector potential $\mathbf A$ enters tight-binding models through phases on the hoppings (Peierls, 1933):

$$t_{ij}\to t_{ij}\exp\Big(\frac{ie}{\hbar}\int_{\mathbf r_j}^{\mathbf r_i}\mathbf A\cdot d\mathbf l\Big).$$

The product of phases around a closed loop is $e^{2\pi i\Phi/\Phi_0}$ with $\Phi$ the enclosed flux and $\Phi_0 = h/e$ the flux quantum. On a square lattice with flux $\phi = \Phi/\Phi_0$ per plaquette (`qt.square_lattice(..., phi=...)`), the spectrum versus $\phi$ forms the fractal **Hofstadter butterfly** (1976): for $\phi = p/q$ the band splits into $q$ subbands, each carrying a quantised Hall conductance given by the Diophantine (TKNN) equation. At small $\phi$ the subbands are Landau levels $E_n = -4t + \hbar\omega_c(n + \frac12)$ with $\hbar\omega_c = 4\pi t\phi$. For ordinary lattices $\phi = 1$ needs thousands of tesla; moiré superlattices in twisted graphene have cells large enough to reach it at about 20 T.

:::widget hofstadter
:::

:::quiz single
On a square lattice with $t = 1$ eV and $a = 0.3$ nm, what field gives one flux quantum per plaquette?
- [ ] 1 T
- [ ] 460 T
- [x] about 46 000 T
- [ ] It depends on the electron density
> $B = \Phi_0/a^2 = 4.14\times10^{-15}\,\mathrm{Wb}/(9\times10^{-20}\,\mathrm{m^2})\approx4.6\times10^4$ T. In a moiré superlattice with a 13 nm period, the same flux needs only about 25 T, which is why the butterfly was first observed in graphene/hBN moirés (Dean et al., Ponomarenko et al., Hunt et al., 2013).
:::

## Challenge questions

1. **Van Hove singularities.** Show that in 1D the density of states diverges as $|E - E_0|^{-1/2}$ at a band edge, and that in 2D a saddle point gives a logarithmic divergence.

:::answer Answer
In 1D, $\nu(E) = \frac{1}{\pi}\big|\frac{dk}{dE}\big|$ per spin per length. Near a band edge $E\approx E_0 + \frac{\hbar^2(k-k_0)^2}{2m^*}$, so $\frac{dk}{dE} = \frac{m^*}{\hbar^2|k - k_0|} = \sqrt{\frac{m^*}{2\hbar^2|E - E_0|}}$. In 2D near a saddle $E = E_0 + \alpha q_x^2 - \beta q_y^2$, the area of the shell $E < E(\mathbf q) < E + dE$ within a cutoff $\Lambda$ is $\propto\int\frac{dq_x}{\sqrt{\alpha q_x^2 - (E-E_0)}}$-type integrals, giving $\nu\propto\ln\frac{\Lambda^2}{|E - E_0|}$.
:::

2. **The Dirac velocity.** Derive $v_F = 3ta/2\hbar$ by expanding $f(\mathbf k)$ around $\mathbf K = (\frac{2\pi}{3a}, \frac{2\pi}{3\sqrt3a})$ with $\boldsymbol\delta_1 = a(1,0)$, $\boldsymbol\delta_{2,3} = a(-\frac12,\pm\frac{\sqrt3}{2})$.

:::answer Answer
$f(\mathbf K + \mathbf q)\approx\sum_je^{i\mathbf K\cdot\boldsymbol\delta_j}(1 + i\mathbf q\cdot\boldsymbol\delta_j)$. The phases $e^{i\mathbf K\cdot\boldsymbol\delta_j}$ are $e^{2\pi i/3}$, $e^{-2\pi i/3}\cdot e^{\ldots}$ arranged so that their sum vanishes (that is why $\mathbf K$ is a Dirac point). The linear term $i\sum_je^{i\mathbf K\cdot\boldsymbol\delta_j}\,\mathbf q\cdot\boldsymbol\delta_j$ evaluates to $\frac{3a}{2}(q_x\mp iq_y)$ times a phase. Then $|tf| = \frac{3ta}{2}|\mathbf q|$, so $\hbar v_F = 3ta/2$: with $t = 2.7$ eV and $a = 0.142$ nm, $v_F\approx0.88\times10^6$ m/s.
:::

3. **Gauge invariance.** Show that the spectrum of a tight-binding model in a magnetic field depends only on the fluxes through closed loops, not on the gauge.

:::answer Answer
A gauge transformation $\mathbf A\to\mathbf A + \nabla\chi$ multiplies each hopping phase by $e^{ie(\chi_i - \chi_j)/\hbar}$. This is undone by the unitary transformation $c_j\to e^{ie\chi_j/\hbar}c_j$, which does not change the spectrum. Only gauge-invariant combinations, products of phases around closed loops (fluxes), can affect eigenvalues.
:::

## Plan your project: graphene nanoribbons from bands to conductance

You will compute the band structures of zigzag and armchair graphene nanoribbons, extract the conductance staircase $G(E) = G_0M(E)$, check it against a direct Green's-function transmission calculation (preview of Module 08), and map the armchair gap versus width.

**What to build.**

1. Bands of zigzag ribbons ($W = 6, 12$) and armchair ribbons ($W = 5, 6, 7$), with $t = 2.7$ eV.
2. $M(E)$ from band crossings on a fine energy grid.
3. The transmission of a perfect ribbon from the Caroli formula with lead self-energies from `qt.lead_self_energy`, and the check $T(E) = M(E)$.
4. The armchair gap versus $W = 4\ldots 30$: the three families $3p$, $3p+1$, $3p+2$.

**Plan before you code.** What is the unit cell of each ribbon, and which block is $H_0$ and which $H_1$? Why does the Caroli formula for a perfect ribbon reproduce the channel count? How does the gap scale with width?

**Milestones.** (1) Bands. (2) Staircase. (3) Green's-function check. (4) Gap families.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import graphene_ribbon, bands_1d, lead_self_energy, caroli

t = 2.7

def n_channels(H0, H1, E, nk=1501):
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    b = bands_1d(H0, H1, k) - E
    return int(((b < 0) & (np.roll(b, -1, axis=0) >= 0)).sum())

def perfect_ribbon_T(H0, H1, E):
    """Transmission of one cell of a perfect ribbon between two semi-infinite ribbon leads."""
    sL = lead_self_energy(H0, H1.conj().T, H1, E)   # left lead extends to the left; it couples to the device by H1
    sR = lead_self_energy(H0, H1, H1.conj().T, E)   # right lead extends to the right; coupling H1^dag (lead x device)
    return caroli(H0, E, sL, sR)

for kind, W in (("zigzag", 6), ("armchair", 5), ("armchair", 6)):
    H0, H1 = graphene_ribbon(W, kind, t)
    Es = np.linspace(-3.0, 3.0, 13) + 0.013                   # avoid band edges exactly
    M = [n_channels(H0, H1, E) for E in Es]
    T = [perfect_ribbon_T(H0, H1, E) for E in Es]
    print(f"{kind:8s} W={W:2d}  M(E): {M}")
    print(f"{'':8s}       T(E): {[round(x, 3) for x in T]}")

print("armchair gaps (eV):")
for W in range(4, 31):
    H0, H1 = graphene_ribbon(W, "armchair", t)
    b = bands_1d(H0, H1, np.linspace(-np.pi, np.pi, 401))
    gap = 2 * np.abs(b).min()                       # particle-hole symmetric spectrum: gap = 2 min |E|
    print(f"  W = {W:2d} (family {W % 3}): gap = {gap:.3f} eV")
```

**Channel count.** As in the exercise, each upward crossing of $E$ by a band is a right-moving channel.

**Green's-function check.** A perfect ribbon cut anywhere is a device (one cell, $H_0$) between two semi-infinite leads made of the same cells. `lead_self_energy(H00, H01, Hc, E)` computes the surface Green's function $g_s$ of a lead whose cells are coupled by $H_{01}$ in the direction away from the device, by decimation, and returns $\Sigma = H_c^\dagger g_sH_c$ with $H_c$ the (lead × device) coupling block. For the right lead, cells are coupled by $H_1$ going right and the first lead cell couples back to the device through $H_1^\dagger$; for the left lead, going left means $H_1^\dagger$, and the coupling from the last left cell to the device is $H_1$. The Caroli formula $T = \mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ then gives exactly $M(E)$: a perfect lead transmits every propagating mode with probability 1. This check is worth doing for every new lead you build in Module 10, because a wrong coupling block shows up immediately as $T\neq M$.

**Results.** The zigzag ribbon has one channel near $E = 0$ (from its edge bands) and steps up at the subband edges; the $W = 5$ armchair ribbon is metallic with one channel at $E = 0$; $W = 6$ has $M = 0$ in its gap. The gaps fall into three families: $W = 3p+2$ is gapless, while $3p$ and $3p+1$ have similar gaps that fall roughly as $1/W$ (from 1.33 eV at $W = 6$ to 0.31 eV at $W = 30$ with $t = 2.7$ eV): the transverse quantisation of the Dirac cone. With DFT, edge relaxation opens a small gap in the $3p+2$ family too and reorders the other two (Son, Cohen and Louie, *PRL* 2006), a reminder that nearest-neighbour tight binding is a model, not the material.
:::

## The research frontier

- **Machine-learned tight binding**: neural networks that predict Wannier or LCAO Hamiltonians directly from atomic structures (DeepH, Li et al., *Nature Computational Science* 2022) make DFT-quality transport possible for 10⁴–10⁵ atoms (Module 42).
- **Flat bands and moiré materials**: twisted bilayers have nearly flat bands where interactions dominate, giving correlated insulators and superconductivity (Cao et al., *Nature* 2018); continuum and tight-binding models of moirés are an active field.
- **Atomically precise ribbons and junctions**: bottom-up synthesis builds ribbon heterojunctions and topological SSH-like ribbon chains (Gröning et al., *Nature* 2018).

**Read next.** Ashcroft and Mermin, *Solid State Physics*, Chapter 10. Harrison, *Electronic Structure and the Properties of Solids* (Dover, 1989). Castro Neto et al., "The electronic properties of graphene", *Rev. Mod. Phys.* 81, 109 (2009). Asbóth, Oroszlány and Pályi, *A Short Course on Topological Insulators* (Springer, 2016), Chapter 1.
