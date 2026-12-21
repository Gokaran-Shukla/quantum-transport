---
title: "NEGF Device Simulation: RGF, Bias and Self-Consistency"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 10 h
summary: From formalism to a working device simulator. Discretising a device in real space; the recursive Green's function algorithms for transmission, diagonal blocks of G^R and the nonequilibrium density; contacts as reservoirs with their own Fermi levels; the Poisson equation and the self-consistent NEGF–Poisson loop with mixing; mode space for wide devices; the ballistic transistor and the top-of-barrier model; source–drain tunnelling and the limits of scaling. Project - a self-consistent NEGF–Poisson simulation of a gate-all-around nanowire transistor, from the potential profile to the transfer curve and its subthreshold swing.
---

Modules 08–09 gave the equations; this module turns them into a device simulator of the kind used to design transistors at the 2–5 nm node (NEMO5, Nextnano, QuantumATK, OMEN). Three ingredients are needed: an efficient way to get the parts of $G^R$ and $G^<$ that matter, without inverting the full device matrix; electrostatics, because the charge in the channel changes the potential that the electrons feel; and a robust self-consistency loop between the two. The result explains how a transistor works at the quantum level, and why it stops working when it is too short.

## 10.1 Discretising a device

A device is described by a block-tridiagonal Hamiltonian: slices $i = 1\ldots N$ along the transport direction, each with $M$ orbitals (grid points across the device, atomic orbitals, or transverse modes), coupled only to neighbouring slices.

$$H = \begin{pmatrix}H_1 & V_{12} & & \\ V_{21} & H_2 & V_{23} & \\ & \ddots & \ddots & \ddots\\ & & V_{N,N-1} & H_N\end{pmatrix},\qquad H_i = H_i^{(0)} + \mathrm{diag}\big(U(\mathbf r)\big),$$

with $U(\mathbf r) = -e\phi(\mathbf r)$ the electrostatic potential energy from Poisson's equation. In the **effective-mass** approximation on a grid of spacing $a$, the 1D kinetic energy is a chain with $t = \hbar^2/2m^*a^2$ and on-site energy $2t + E_c + U$; in an atomistic tight-binding or DFT basis, $H$ comes from the material's parameters (Modules 04, 21–22).

## 10.2 Recursive Green's functions

Inverting the $NM\times NM$ matrix $E - H - \Sigma$ costs $O(N^3M^3)$. But the transmission needs only the corner block $G_{1N}$, and the density needs only the diagonal blocks $G^<_{ii}$. The **recursive Green's function** (RGF) method (Thouless and Kirkpatrick, 1981; Lake, Klimeck et al., 1997) obtains them in $O(NM^3)$:

1. **Forward sweep** (left-connected functions): $g^L_1 = [E - H_1 - \Sigma_L]^{-1}$, then
$$g^L_i = \big[E - H_i - V_{i,i-1}\,g^L_{i-1}\,V_{i-1,i}\big]^{-1}.$$
2. **Backward sweep** (fully connected): $G_{NN} = [E - H_N - \Sigma_R - V_{N,N-1}g^L_{N-1}V_{N-1,N}]^{-1}$, then
$$G_{ii} = g^L_i + g^L_iV_{i,i+1}\,G_{i+1,i+1}\,V_{i+1,i}\,g^L_i,\qquad G_{1N} = g^L_1V_{12}g^L_2\cdots V_{N-1,N}G_{NN}\ \text{(accumulated in the sweep)}.$$
3. The lesser function follows the same pattern, with $g^{L<}_i = g^L_i\big[\Sigma^<_i + V_{i,i-1}g^{L<}_{i-1}V_{i-1,i}\big]g^{L\dagger}_i$ and an analogous backward recursion.

`qt.rgf_transmission` implements the transmission sweep; the exercise below builds the diagonal.

:::exercise RGF for the diagonal of G
Write `rgf_diagonal(blocks, couplings, sigL, sigR, E, eta=1e-9)` returning the list of diagonal blocks $G_{ii}$ of $G = [E + i\eta - H - \Sigma]^{-1}$ for a block-tridiagonal $H$ (on-site blocks `blocks[i]`, `couplings[i]` coupling slice $i$ to $i+1$, so $V_{i,i+1}$ = `couplings[i]` and $V_{i+1,i}$ its conjugate transpose), with `sigL` added to the first block and `sigR` to the last. Use the forward and backward sweeps above.

```python starter
import numpy as np

def rgf_diagonal(blocks, couplings, sigL, sigR, E, eta=1e-9):
    return [np.zeros_like(b, dtype=complex) for b in blocks]
```

```python solution
import numpy as np

def rgf_diagonal(blocks, couplings, sigL, sigR, E, eta=1e-9):
    n = len(blocks)
    z = E + 1j * eta
    gl = [None] * n
    for i in range(n):
        A = z * np.eye(len(blocks[i])) - blocks[i]
        if i == 0:
            A = A - sigL
        else:
            V = couplings[i - 1]                       # V_{i-1, i}
            A = A - V.conj().T @ gl[i - 1] @ V         # V_{i,i-1} g_{i-1} V_{i-1,i}
        if i == n - 1:
            A = A - sigR
        gl[i] = np.linalg.inv(A)
    G = [None] * n
    G[-1] = gl[-1]
    for i in range(n - 2, -1, -1):
        V = couplings[i]                               # V_{i, i+1}
        G[i] = gl[i] + gl[i] @ V @ G[i + 1] @ V.conj().T @ gl[i]
    return G
```

```python tests
import numpy as np
rng = np.random.default_rng(3)
m, n = 3, 5
blocks = [(lambda X: (X + X.T) / 2)(rng.standard_normal((m, m))) for _ in range(n)]
couplings = [rng.standard_normal((m, m)) for _ in range(n - 1)]
sigL = -0.3j * np.eye(m); sigR = -0.2j * np.eye(m) + 0.1
H = np.zeros((m * n, m * n))
for i in range(n):
    H[i*m:(i+1)*m, i*m:(i+1)*m] = blocks[i]
for i in range(n - 1):
    H[i*m:(i+1)*m, (i+1)*m:(i+2)*m] = couplings[i]
    H[(i+1)*m:(i+2)*m, i*m:(i+1)*m] = couplings[i].T
S = np.zeros((m * n, m * n), complex); S[:m, :m] = sigL; S[-m:, -m:] = sigR
E = 0.37
Gfull = np.linalg.inv((E + 1e-9j) * np.eye(m * n) - H - S)
Gd = rgf_diagonal(blocks, couplings, sigL, sigR, E)
check(all(np.allclose(Gd[i], Gfull[i*m:(i+1)*m, i*m:(i+1)*m], atol=1e-8) for i in range(n)), "all diagonal blocks match the full inverse")
check_close(Gd[0], Gfull[:m, :m], "first block", tol=1e-8)
```

**Line by line.** The forward sweep builds $g^L_i$, the Green's function of slices $1\ldots i$ with everything to the right cut off; the left self-energy enters at slice 1 and, by the convention $V_{i-1,i}$ = `couplings[i-1]`, the coupling back to the left is its conjugate transpose. The last slice also gets $\Sigma_R$, so $g^L_N = G_{NN}$ is already fully connected. The backward sweep reattaches the right part: $G_{ii}$ equals $g^L_i$ plus the correction from paths that leave slice $i$ to the right and come back, $g^L_iV_{i,i+1}G_{i+1,i+1}V_{i+1,i}g^L_i$. The test compares with a dense inverse of a random block-tridiagonal matrix with non-Hermitian boundary self-energies.
:::

## 10.3 Contacts, charge and the nonequilibrium density

The source and drain are reservoirs with electrochemical potentials $\mu_S$ and $\mu_D = \mu_S - eV_{DS}$. The electron density on site $i$ (both spins) is

$$n_i = 2\int\frac{dE}{2\pi}\big[A^S_{ii}(E)f_S(E) + A^D_{ii}(E)f_D(E)\big],\qquad A^{S,D} = G\Gamma_{S,D}G^\dagger.$$

States injected from the source are filled up to $\mu_S$, those from the drain up to $\mu_D$. In the channel of a transistor, right-moving states (from the source) and left-moving states (from the drain) have different occupations: the population is far from equilibrium, which classical drift–diffusion models cannot capture.

**Energy grids.** The integrand has sharp resonances and band-edge singularities; codes use adaptive grids, or a contour integral in the complex plane for the equilibrium part (where $A f$ is analytic except at the Matsubara poles) plus a real-axis integral only over the bias window, the standard trick of DFT+NEGF (Module 22).

## 10.4 Electrostatics and self-consistency

The charge creates a potential through Poisson's equation,

$$\nabla\cdot\big[\varepsilon(\mathbf r)\nabla\phi(\mathbf r)\big] = -e\big[N_D^+(\mathbf r) - n(\mathbf r)\big],$$

with boundary conditions from the gate (Dirichlet, $\phi = V_G - \Phi_{ms}$) and from the contacts (charge neutrality deep in the leads). The potential enters $H$, which changes $n$. The **NEGF–Poisson loop**:

1. Guess $\phi$ (for example the solution with $n = N_D$).
2. Build $H[\phi]$, compute $n[\phi]$ with RGF over the energy grid.
3. Solve Poisson for a new $\phi$ with this $n$.
4. Mix and repeat until $\|\phi_{new} - \phi_{old}\| < 10^{-6}$ V.

Plain substitution is unstable: a small increase of $\phi$ (lower electron energy) draws in exponentially more charge, which overshoots. Two cures are standard: a **nonlinear Poisson** step (Newton's method with a local estimate $\partial n/\partial\phi\approx n/k_BT$, the "predictor–corrector" of Trellakis et al., 1997), or **Anderson/Pulay mixing** of successive potentials. Both are used in the project below.

**A simple gate model.** For a gate-all-around nanowire, the 3D Poisson equation can be reduced to a 1D equation along the wire with a **natural length** $\lambda$ that encodes how strongly the gate controls the channel:

$$\frac{d^2\phi}{dx^2} - \frac{\phi - \phi_G}{\lambda^2} = -\frac{e(N_D - n)}{\varepsilon},\qquad \lambda\approx\sqrt{\frac{\varepsilon_{ch}t_{ch}^2}{8\varepsilon_{ox}}\Big(1 + \frac{2\varepsilon_{ox}t_{ox}}{\varepsilon_{ch}t_{ch}}\Big)}\ \text{(Auth and Plummer)}.$$

A gate potential penetrates the source and drain over a distance $\lambda$; a channel much longer than $\lambda$ is fully controlled by the gate, a channel comparable to $\lambda$ suffers **short-channel effects**: the drain lowers the barrier (drain-induced barrier lowering, DIBL).

:::exercise 1D Poisson with a gate
Solve $\phi'' - (\phi - \phi_G(x))/\lambda^2 = -\rho(x)$ on a uniform grid of spacing `dx` with Dirichlet boundary values $\phi(0) = \phi_L$, $\phi(L) = \phi_R$, by finite differences. Write `poisson_gate(rho, phiG, lam, dx, phiL, phiR)` returning $\phi$ at the interior points (arrays `rho` and `phiG` are given at the interior points).

```python starter
import numpy as np

def poisson_gate(rho, phiG, lam, dx, phiL, phiR):
    return np.zeros(len(rho))
```

```python solution
import numpy as np

def poisson_gate(rho, phiG, lam, dx, phiL, phiR):
    n = len(rho)
    main = np.full(n, -2.0 / dx ** 2 - 1.0 / lam ** 2)
    A = np.diag(main) + np.diag(np.ones(n - 1) / dx ** 2, 1) + np.diag(np.ones(n - 1) / dx ** 2, -1)
    b = -np.asarray(rho, dtype=float) - np.asarray(phiG, dtype=float) / lam ** 2
    b[0] -= phiL / dx ** 2
    b[-1] -= phiR / dx ** 2
    return np.linalg.solve(A, b)
```

```python tests
import numpy as np
n, dx, lam = 199, 0.05, 1.0
x = dx * np.arange(1, n + 1)
phi = poisson_gate(np.zeros(n), 0.7 * np.ones(n), lam, dx, 0.0, 0.0)
check(abs(phi[n // 2] - 0.7) < 0.01, "a long channel follows the gate in the middle")
check(phi[0] < 0.1, "near the grounded contact the potential stays close to the contact value")
L = dx * (n + 1)
exact = 0.7 * (1 - np.cosh((x - L / 2) / lam) / np.cosh(L / 2 / lam))
check_close(phi, exact, "matches the analytic solution", tol=2e-3)
phi2 = poisson_gate(np.ones(n), np.zeros(n), 1e6, dx, 0.0, 0.0)
check_close(phi2[n // 2], (L / 2) ** 2 / 2, "no gate (lambda -> infinity): uniform charge gives a parabola", tol=1e-3)
```

**Line by line.** The second derivative becomes $(\phi_{i+1} - 2\phi_i + \phi_{i-1})/\Delta x^2$, and the gate term adds $-1/\lambda^2$ to the diagonal and $-\phi_G/\lambda^2$ to the right side; the known boundary values move to the right side of the first and last equations. The analytic solution for a uniform gate and grounded ends is $\phi_G[1 - \cosh((x - L/2)/\lambda)/\cosh(L/2\lambda)]$: the gate's influence decays into the contacts over $\lambda$, which is why $\lambda$ sets the minimum channel length of a transistor.
:::

## 10.5 The ballistic transistor

In a well-designed short transistor the current is set by the **top of the barrier** between source and channel. Electrons with energies above the barrier top $E_{top}$ cross ballistically; the source fills right-movers up to $\mu_S$ and the drain fills left-movers up to $\mu_D$. With one subband in a nanowire (1D),

$$I = \frac{2e}{h}\int_{E_{top}}^\infty dE\,\big[f_S(E) - f_D(E)\big] = \frac{2ek_BT}{h}\Big[\ln\big(1 + e^{(\mu_S - E_{top})/k_BT}\big) - \ln\big(1 + e^{(\mu_D - E_{top})/k_BT}\big)\Big].$$

The gate controls $E_{top}$ through the gate capacitance and the **quantum capacitance** of the channel. Below threshold, $I\propto e^{-(E_{top} - \mu_S)/k_BT}$, and since at best $dE_{top} = -e\,dV_G$, the current can rise at most tenfold per $2.3\,k_BT/e = 60$ mV of gate voltage at room temperature: the **thermionic limit of the subthreshold swing**, $S\ge60$ mV/decade. Above threshold, the current saturates with $V_{DS}$ once $\mu_D$ falls below $E_{top}$: drain electrons no longer flow back. This **top-of-barrier model** (Natori, 1994; Rahman, Lundstrom et al., 2003) is the conceptual basis of nanotransistor design. Tunnelling field-effect transistors and negative-capacitance devices try to beat 60 mV/decade by changing the injection mechanism.

:::widget fet
:::

:::quiz multi
In a ballistic nanowire FET at room temperature, which statements are correct?
- [x] Below threshold, the current depends exponentially on the barrier height
- [x] The subthreshold swing cannot be below about 60 mV/decade if electrons cross by thermionic emission over the barrier
- [ ] The on-current grows without bound as the drain voltage increases
- [x] When the channel is too short, tunnelling through the barrier raises the off-current and degrades the swing
> The Boltzmann tail $e^{-E/k_BT}$ fixes the 60 mV/decade limit for thermionic injection with perfect gate control. Once $\mu_D$ falls below the barrier top, back-injection from the drain vanishes and the current saturates. Below about 10 nm channel length, source-to-drain tunnelling through the thin barrier adds off-current, one of the fundamental limits of scaling that NEGF captures and semiclassical models miss.
:::

## 10.6 Mode space and atomistic devices

For wide devices, the transverse problem can be solved first, giving subbands (modes) $\chi_n(\mathbf y; x)$ that vary slowly along the device. Projecting onto a few low-lying modes (**mode space**) reduces $M$ from thousands of grid points to a handful of modes, at the cost of neglecting coupling between modes, which is valid for smooth confinement. Atomistic simulations of silicon nanowires (sp³d⁵s* tight binding, $M\sim10^3$–$10^4$) or of 2D-material transistors from DFT Wannier Hamiltonians push RGF to its limits and use parallel block solvers, contour integration and GPU acceleration (OMEN, Luisier et al.). Electron–phonon scattering (Module 24) adds self-energies that make the problem self-consistent in the Green's functions as well as in the potential.

## Challenge questions

1. **RGF cost.** Compare the cost of computing $T(E)$ for a device of $N = 1000$ slices and $M = 100$ orbitals by full inversion and by RGF.

:::answer Answer
Full inversion of a $10^5\times10^5$ matrix costs about $(10^5)^3 = 10^{15}$ operations and $10^{10}$ complex numbers of memory (160 GB). RGF needs $N = 1000$ inversions of $100\times100$ matrices, about $10^3\times10^6 = 10^9$ operations, and stores $N$ blocks of $10^4$ numbers (160 MB, or nothing if only the transmission is needed). The ratio is $N^2 = 10^6$.
:::

2. **Quantum capacitance.** Show that a 1D channel with a single subband has a quantum capacitance per length $C_Q = e^2\nu_{1D}$ that becomes small when the subband edge is far above $\mu$, and explain why this limits gate control in the on-state.

:::answer Answer
The gate charges the channel through two capacitors in series: the geometric (oxide) capacitance $C_{ox}$ and the quantum capacitance $C_Q = e^2\partial n/\partial\mu = e^2\nu(E_F)$ with $\nu$ the (thermally smeared) 1D density of states. The channel potential follows the gate with efficiency $d\phi_{ch}/dV_G = C_{ox}/(C_{ox} + C_Q)$. Below threshold $C_Q\to0$ and the gate controls the potential perfectly (good swing). In the on-state $C_Q$ can exceed $C_{ox}$ in low-DOS materials (nanotubes, III-Vs); then the gate changes the charge rather than the potential and the on-current is limited by the density of states ("DOS bottleneck").
:::

3. **Source–drain tunnelling.** Estimate the channel length below which direct tunnelling through a 0.3 eV barrier in silicon ($m^*\approx0.2m_e$) exceeds thermionic emission at 300 K.

:::answer Answer
Compare $e^{-2\kappa L}$ with $e^{-\Delta E/k_BT}$: $\kappa = \sqrt{2m^*\Delta E}/\hbar = \sqrt{0.2\cdot0.3/0.0381}$ nm⁻¹ $= 1.25$ nm⁻¹, and $\Delta E/k_BT = 0.3/0.0259 = 11.6$. Equality at $2\kappa L = 11.6$, i.e. $L\approx4.6$ nm (for a rectangular barrier; real barriers are rounded, so tunnelling sets in at somewhat longer lengths). Below about 5 nm, tunnelling dominates the off-current, which is why industry projections place the end of conventional scaling near this length.
:::

## Plan your project: a nanowire transistor with NEGF–Poisson

You will build a self-consistent quantum simulator for a gate-all-around silicon-like nanowire transistor: effective-mass NEGF along the wire (one subband) coupled to the 1D gate-Poisson equation, and compute the transfer curve $I_D(V_G)$, the subthreshold swing and the effect of channel length.

**What to build.**

1. A grid of 0.25 nm spacing: source (10 nm, doped $N_D$), channel ($L_{ch}$, undoped, under the gate), drain (10 nm, doped). Effective mass $0.2m_e$, $k_BT = 0.0259$ eV, natural length $\lambda = 1.5$ nm.
2. The NEGF density $n(x)$ per unit length from $A_S f_S + A_D f_D$ on an energy grid, with 1D leads.
3. The gate-Poisson equation for $\phi(x)$, with a gate potential only over the channel, and a damped (or Newton-like) update.
4. The current from the Landauer formula with the self-consistent potential.
5. $I_D(V_G)$ at $V_{DS} = 0.4$ V for $L_{ch} = 15$ nm and 5 nm; the subthreshold swing $S = dV_G/d\log_{10}I$.

**Plan before you code.** How do you choose the doping so that the source is degenerate? What sets the energy grid? How will you keep the SCF stable when the charge depends exponentially on the potential?

**Milestones.** (1) NEGF density for a fixed potential, compared with the equilibrium 1D density in a flat lead. (2) Poisson with a gate. (3) The SCF loop. (4) Transfer curves and swing for two lengths.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

HB2M, kT = 0.0380998, 0.0259           # eV nm^2, eV (300 K)
mstar, a = 0.2, 0.25                    # effective mass (m_e), grid spacing (nm)
t = HB2M / mstar / a ** 2               # hopping of the discretised kinetic energy (eV)
lam, Ls, Ld = 1.5, 10.0, 10.0           # gate natural length, source and drain lengths (nm)
ND = 0.5                                # doping of source and drain (electrons per nm)
s_el = 0.17                             # e^2 / (eps * area) in eV/nm: Si wire of about 9 nm^2 cross-section
offset = 0.3                            # gate work-function offset (eV)
E = np.linspace(-0.5, 0.7, 1200)        # energy grid (eV); source Fermi level at 0

def fermi(E, mu):
    return 1.0 / (np.exp(np.clip((E - mu) / kT, -700, 700)) + 1.0)

def lead_sigma(E, Ulead):
    z = E - Ulead - 2 * t + 1e-12j
    g = (z - np.sqrt(z - 2 * t) * np.sqrt(z + 2 * t)) / (2 * t * t)
    return t * t * g

def negf(U, muS, muD):
    """Density per nm (both spins) and current (uA) for potential energy U; vectorised RGF over all energies."""
    N, z = len(U), E + 1e-9j
    sL, sR = lead_sigma(E, U[0]), lead_sigma(E, U[-1])
    d = 2 * t + U
    gl = np.empty((N, len(E)), complex)          # left-connected g^L_i
    gr = np.empty((N, len(E)), complex)          # right-connected g^R_i
    gl[0] = 1 / (z - d[0] - sL)
    for i in range(1, N):
        gl[i] = 1 / (z - d[i] - (sR if i == N - 1 else 0) - t * t * gl[i - 1])
    gr[-1] = 1 / (z - d[-1] - sR)
    for i in range(N - 2, -1, -1):
        gr[i] = 1 / (z - d[i] - (sL if i == 0 else 0) - t * t * gr[i + 1])
    G0 = np.empty_like(gl); GN = np.empty_like(gl)  # first and last columns of G
    G0[0] = 1 / (z - d[0] - sL - t * t * gr[1])
    for i in range(1, N):
        G0[i] = gr[i] * t * G0[i - 1]
    GN[-1] = gl[-1]
    for i in range(N - 2, -1, -1):
        GN[i] = gl[i] * t * GN[i + 1]
    gamS, gamD, dE = -2 * sL.imag, -2 * sR.imag, E[1] - E[0]
    n = ((gamS * np.abs(G0) ** 2 * fermi(E, muS) + gamD * np.abs(GN) ** 2 * fermi(E, muD)).sum(axis=1)
         * dE / (2 * np.pi) * 2 / a)
    I = 77.48 * np.sum(gamS * gamD * np.abs(GN[0]) ** 2 * (fermi(E, muS) - fermi(E, muD))) * dE
    return n, I

def neutral_Uc():
    """Band-bottom energy of a flat lead that holds exactly ND electrons per nm (charge neutrality)."""
    lo, hi = -1.0, 1.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        n, _ = negf(np.full(20, mid), 0.0, 0.0)
        lo, hi = (mid, hi) if n[10] > ND else (lo, mid)
    return 0.5 * (lo + hi)

Uc = neutral_Uc()

def solve(Lch, VG, VDS, U0=None, tol=1e-3, mix=0.3):
    x = np.arange(0, Ls + Lch + Ld, a)
    N = len(x)
    doping = np.where((x < Ls) | (x >= Ls + Lch), ND, 0.0)
    inv_l2 = np.where((x >= Ls) & (x < Ls + Lch), 1 / lam ** 2, 0.0)   # gate acts on the channel only
    UG = Uc + offset - VG                                               # gate-imposed potential energy
    U = np.where(x < Ls + Lch / 2, Uc, Uc - VDS) if U0 is None else U0.copy()
    for it in range(1000):
        n, I = negf(U, 0.0, -VDS)
        # U'' - (U - UG)/lam^2 = s (ND - n(U)), linearised with dn/dU ~ -n/kT (Newton-like predictor)
        A = (np.diag(-2 / a ** 2 - inv_l2 - s_el * n / kT)
             + np.eye(N, k=1) / a ** 2 + np.eye(N, k=-1) / a ** 2)
        rhs = s_el * (doping - n) - inv_l2 * UG - s_el * n / kT * U
        rhs[0] -= Uc / a ** 2
        rhs[-1] -= (Uc - VDS) / a ** 2
        Unew = np.linalg.solve(A, rhs)
        err = np.max(np.abs(Unew - U))
        U = (1 - mix) * U + mix * Unew
        if err < tol:
            return U, I, it + 1
    raise RuntimeError("SCF did not converge")

print(f"hopping t = {t:.3f} eV, neutral lead band bottom Uc = {Uc:.4f} eV")
for Lch in (15.0, 5.0):
    print(f"L_ch = {Lch} nm, V_DS = 0.4 V")
    U, curve = None, []
    for VG in np.arange(-0.2, 0.41, 0.1):
        U, I, its = solve(Lch, VG, 0.4, U0=U)
        curve.append((VG, I))
        print(f"  VG = {VG:5.2f} V   barrier top {U.max():6.3f} eV   I = {I:9.3e} uA   ({its} SCF iterations)")
    VG, I = np.array(curve).T
    print("  swing between successive points (mV/dec):", np.round(np.diff(VG) / np.diff(np.log10(I)) * 1000))
```

**Grid and Hamiltonian.** The effective-mass kinetic energy on a grid is a chain with $t = \hbar^2/2m^*a^2$ (3.05 eV here) and on-site energy $2t + U$, so the band bottom of a flat region sits at $U$. The leads are semi-infinite continuations of the first and last grid points, with the analytic chain self-energy shifted by the local potential.

**Vectorised RGF.** For a 1D device the blocks are $1\times1$, so the left- and right-connected Green's functions are scalars at each energy, and the recursions run over sites with whole arrays of energies at once. The first and last columns of $G$, which give $A_S = G\Gamma_SG^\dagger$ and $A_D$ on every site, follow from $G_{i,1} = g^R_i\,t\,G_{i-1,1}$ and $G_{i,N} = g^L_i\,t\,G_{i+1,N}$. Filling with $f_S$ and $f_D$, summing over energy, times 2 for spin and divided by $a$ gives the density per nm; the current uses $|G_{1N}|^2$.

**Contacts.** The source band-bottom energy $U_c$ is set by charge neutrality: bisection finds the value at which a flat lead holds $N_D$ electrons per nm, computed with the same NEGF density so that the contacts are exactly neutral at self-consistency. The drain is pulled down by $eV_{DS}$.

**Electrostatics and the Newton-like step.** The potential energy $U = -e\phi$ obeys the gate equation with the charge term $s(N_D - n)$, where $s = e^2/\varepsilon A$ lumps the permittivity and the wire cross-section. Plain substitution diverges because the charge depends exponentially on $U$. Linearising $n(U)\approx n - (n/k_BT)\delta U$, the nondegenerate estimate of $\partial n/\partial U$, moves the stiff part of the problem into the matrix; with 30 % mixing and a 1 meV tolerance every point converges in tens to a few hundred iterations. Each solution starts from the previous gate voltage's potential (continuation), which also speeds convergence.

**Results.** For $L_{ch} = 15$ nm the barrier top falls almost one-for-one with $V_G$ below threshold (0.371, 0.272, 0.173 eV at $V_G = -0.2, -0.1, 0$ V) and the current rises a hundredfold per 0.1 V: a swing of **60 mV/decade**, the thermionic limit, as expected for a channel ten times longer than $\lambda$. Above threshold the swing grows as the device turns on and saturates near 10 μA. For $L_{ch} = 5$ nm (about $3\lambda$) the gate controls the barrier poorly: at $V_G = -0.2$ V the barrier is only 0.22 eV instead of 0.37 eV because the drain field pulls it down (DIBL), the off-current is about 3000 times larger (4×10⁻³ versus 1.2×10⁻⁶ μA), and the swing degrades to about 90 mV/decade, partly from source-to-drain tunnelling under the thin barrier. This is the short-channel problem that drove the industry from planar transistors to FinFETs and gate-all-around nanosheets: better gate control means a smaller $\lambda$.
:::

## The research frontier

- **Atomistic NEGF at scale**: device simulations with $10^5$ atoms, electron–phonon scattering and self-heating on GPUs (Luisier group, Gordon Bell Prize finalist 2019; Ziogas et al., SC19).
- **Beyond CMOS**: tunnel FETs, negative-capacitance FETs, 2D-material and nanosheet transistors evaluated by NEGF for sub-60 mV/decade switching and low-power logic.
- **Machine-learned device models**: surrogate models trained on NEGF results for circuit simulation (Module 42).

**Read next.** Datta, *Quantum Transport: Atom to Transistor*, Chapters 9–11. Lundstrom and Guo, *Nanoscale Transistors: Device Physics, Modeling and Simulation* (Springer, 2006). Lake, Klimeck, Bowen and Jovanovic, "Single and multiband modeling of quantum electron transport through layered semiconductor devices", *J. Appl. Phys.* 81, 7845 (1997). Luisier et al., *PRB* 74, 205323 (2006).
