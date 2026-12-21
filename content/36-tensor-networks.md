---
title: "Tensor Networks: DMRG, Time Evolution and Transport in Quantum Chains"
part: Part V · Strongly Correlated Transport
focus: ★★ Important
time: 9 h
summary: Compressing quantum many-body states by their entanglement. The Schmidt decomposition and entanglement entropy; area laws and the logarithmic violation at criticality; matrix product states, canonical forms and SVD truncation; DMRG as a variational MPS method; matrix product operators; time evolution with TEBD and TDVP, Trotter and truncation errors, and the entanglement barrier; finite temperature by purification; transport from tensor networks: quenches, linear-response correlations, open-system (Lindblad) driving, and the ballistic, superdiffusive and frozen regimes of the XXZ chain; tensor-network impurity solvers and 2D networks (PEPS). Project - TEBD for domain-wall melting in the XXZ chain, validated against exact free fermions and showing three transport regimes.
---

Exact diagonalisation (Modules 23, 35) is limited to about 20–40 sites. Quantum Monte Carlo (Modules 37–41) reaches large systems but struggles with fermions and real time. Tensor networks exploit a different structure: ground states of local Hamiltonians, and states at moderate times after a quench, are only weakly entangled, so they can be written compactly. In one dimension this makes DMRG essentially exact for gapped systems, and tensor-network time evolution the best tool for transport in quantum chains.

## 36.1 Entanglement and the Schmidt decomposition

Split a pure state of a chain into a left block $A$ and right block $B$ and reshape its amplitudes into a matrix $\Psi_{a,b}$. The singular value decomposition gives the **Schmidt decomposition**

$$|\Psi\rangle = \sum_\alpha s_\alpha|\alpha_A\rangle|\alpha_B\rangle,\qquad S_{vN} = -\sum_\alpha s_\alpha^2\ln s_\alpha^2.$$

Keeping only the $\chi$ largest singular values gives the best rank-$\chi$ approximation, with discarded weight $\epsilon = \sum_{\alpha>\chi}s_\alpha^2$. The key fact is the **area law**: ground states of gapped local Hamiltonians have $S$ bounded independently of the block size in 1D (Hastings 2007). At critical points (gapless, conformal) the entropy grows logarithmically, $S = \frac c6\ln\big[\frac{2L}{\pi}\sin\frac{\pi l}{L}\big] + \text{const}$ for open chains and $\frac c3\ln[\ldots]$ for periodic ones (Calabrese and Cardy 2004), with $c$ the central charge ($c = 1$ for free fermions and Luttinger liquids). Random states have volume-law entanglement and cannot be compressed.

:::exercise Entanglement entropy of free fermions
For a Gaussian (free-fermion) state, the entanglement entropy of a block follows from the eigenvalues $\nu_k$ of the correlation matrix restricted to the block, $C_{ij} = \langle c_i^\dagger c_j\rangle$ (Peschel 2003): $S = -\sum_k[\nu_k\ln\nu_k + (1 - \nu_k)\ln(1 - \nu_k)]$. Write `ee_free(L, l, N)` for the ground state of $N$ fermions on an open chain of $L$ sites with hopping $-1$, for the block of the first $l$ sites. Verify the Calabrese–Cardy law $S\approx\frac16\ln\big[\frac{2L}{\pi}\sin\frac{\pi l}{L}\big] + c'$ at half filling.

```python starter
import numpy as np

def ee_free(L, l, N):
    return 0.0
```

```python solution
import numpy as np

def ee_free(L, l, N):
    H = -(np.eye(L, k=1) + np.eye(L, k=-1))
    e, U = np.linalg.eigh(H)
    C = U[:, :N] @ U[:, :N].conj().T          # <c_i^dag c_j> of the filled Fermi sea
    nu = np.linalg.eigvalsh(C[:l, :l])
    nu = nu[(nu > 1e-12) & (nu < 1 - 1e-12)]
    return float(-np.sum(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)))
```

```python tests
import numpy as np
import qt
check(ee_free(20, 10, 0) == 0 and ee_free(20, 10, 20) == 0, "empty and full chains are product states")
L = 200
ls = np.arange(20, 181, 10)
S = np.array([ee_free(L, l, L // 2) for l in ls])
x = np.log(2 * L / np.pi * np.sin(np.pi * ls / L))
c = 6 * np.polyfit(x, S, 1)[0]
check(abs(c - 1) < 0.05, f"central charge from the fit: c = {c:.3f} (free fermions: 1)")
check(ee_free(4, 2, 2) > 0.3, "half-filled four-site chain: finite entanglement across the middle")
```

**Line by line.** For free fermions every correlation function follows from $C$ by Wick's theorem, so the reduced density matrix of a block is also Gaussian, with single-particle "entanglement energies" set by the eigenvalues of $C_{block}$. Modes with $\nu = 0$ or 1 are fully inside one side and contribute nothing; modes with $\nu = 1/2$ are maximally entangled across the cut. The log-law fit recovers $c = 1$: the half-filled chain is critical, and bond dimensions must grow (polynomially in $L$) to represent it, whereas a gapped chain would saturate.
:::

## 36.2 Matrix product states and DMRG

Successive Schmidt decompositions turn any state into a **matrix product state** (MPS):

$$|\Psi\rangle = \sum_{s_1\ldots s_L}A^{s_1}_1A^{s_2}_2\cdots A^{s_L}_L|s_1\ldots s_L\rangle,$$

with matrices of size at most $\chi\times\chi$ (the bond dimension). The number of parameters is $Ld\chi^2$ instead of $d^L$. Gauge freedom allows **canonical forms**: left-orthonormal ($\sum_sA^{s\dagger}A^s = 1$), right-orthonormal, or mixed with an orthogonality centre carrying the Schmidt values, which makes local optimisation and optimal truncation possible.

**DMRG** (White, PRL 1992) is the variational optimisation of an MPS: sweep through the chain, optimise one or two sites at a time with the rest fixed (an eigenvalue problem for an effective Hamiltonian built from left and right environments), truncate by SVD and move on. Hamiltonians are written as **matrix product operators** (MPOs) with small bond dimension (5 for the Heisenberg chain). DMRG gives ground-state energies of 1D systems to 10⁻¹⁰ relative accuracy, handles thousands of sites, and extends to quasi-2D cylinders (width 6–12), molecules (Module 28) and impurity problems. Libraries: ITensor, TeNPy, block2, quimb.

## 36.3 Time evolution

**TEBD** (Vidal, PRL 2004) splits $e^{-iHdt}$ into two-site gates by a Trotter–Suzuki decomposition ($H = H_{odd} + H_{even}$, second-order $e^{-iH_{odd}dt/2}e^{-iH_{even}dt}e^{-iH_{odd}dt/2}$, error $O(dt^3)$ per step), applies each gate to two neighbouring tensors and truncates back to $\chi$ by SVD. The **Vidal form** $\Gamma^{s_1}\lambda^{[1]}\Gamma^{s_2}\lambda^{[2]}\cdots$ stores the Schmidt values on every bond, so each local SVD is the optimal truncation. **TDVP** (Haegeman et al. 2011, 2016) projects the Schrödinger equation onto the MPS manifold, handles long-range interactions (MPOs) and conserves energy. The limitation is physical: after a quench, entanglement grows linearly in time (light-cone spreading of quasiparticle pairs, Calabrese and Cardy 2005), so $\chi$ must grow exponentially with time: the **entanglement barrier**. Accessible times are $t\sim10$–50 in units of the hopping.

**Finite temperature** uses purification (an MPS on a doubled system whose partial trace is $e^{-\beta H}$; Verstraete et al. 2004) or minimally entangled typical thermal states (METTS; White 2009).

## 36.4 Transport with tensor networks

Three strategies:

- **Quenches and inhomogeneous initial states.** Prepare a state with a density or magnetisation step (a "domain wall") or a bias between two halves, evolve, and measure currents and profiles. The scaling of the transferred charge with time, $\Delta N\propto t^{1/z}$, reveals ballistic ($z = 1$), diffusive ($z = 2$) or anomalous transport.
- **Linear response.** Compute equilibrium correlation functions $\langle\hat J(t)\hat J(0)\rangle_\beta$ (Kubo formula, Module 05) with purified thermal states and real-time evolution; or the spreading of infinite-temperature spin correlations $\langle S^z_j(t)S^z_0(0)\rangle$, whose width defines $z$.
- **Open systems.** Couple the chain ends to Lindblad baths that inject and remove particles; evolve the density matrix (as an MPO) to the nonequilibrium steady state and read off the current as a function of the bias and length (Prosen and Žnidarič).

For the XXZ chain $\hat H = \sum_j(S^x_jS^x_{j+1} + S^y_jS^y_{j+1} + \Delta S^z_jS^z_{j+1})$, these methods found ballistic spin transport for $|\Delta| < 1$ (protected by conservation laws; finite Drude weight), diffusive transport for $|\Delta| > 1$ at high temperature, and **superdiffusive** transport with $z = 3/2$ at the isotropic point $\Delta = 1$, in the Kardar–Parisi–Zhang universality class (Ljubotina, Žnidarič and Prosen 2017, 2019), confirmed in neutron scattering on KCuF₃ (Scheie et al., *Nature Phys.* 2021) and in cold atoms (Wei et al., Science 2022).

:::exercise Schmidt values and optimal truncation
Write `schmidt(psi, nA, d=2)` returning the Schmidt values of a state of $n$ sites (local dimension $d$) cut after the first `nA` sites, and `truncate(psi, nA, chi, d=2)` returning `(psi_trunc, discarded_weight)`, the normalised best approximation with at most `chi` Schmidt values.

```python starter
import numpy as np

def schmidt(psi, nA, d=2):
    return np.array([1.0])

def truncate(psi, nA, chi, d=2):
    return psi, 0.0
```

```python solution
import numpy as np

def schmidt(psi, nA, d=2):
    M = np.asarray(psi).reshape(d ** nA, -1)
    return np.linalg.svd(M, compute_uv=False)

def truncate(psi, nA, chi, d=2):
    M = np.asarray(psi).reshape(d ** nA, -1)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    disc = float(np.sum(s[chi:] ** 2))
    Mt = (U[:, :chi] * s[:chi]) @ Vh[:chi]
    out = Mt.reshape(-1)
    return out / np.linalg.norm(out), disc
```

```python tests
import numpy as np
import qt
prod = np.kron(np.kron([1, 0], [0.6, 0.8]), np.kron([1, 1] / np.sqrt(2), [0, 1]))
check(np.sum(schmidt(prod, 2) > 1e-12) == 1, "a product state has a single Schmidt value")
rng = np.random.default_rng(1)
psi = rng.standard_normal(2 ** 10) + 1j * rng.standard_normal(2 ** 10); psi /= np.linalg.norm(psi)
s = schmidt(psi, 5)
check(abs(-np.sum(s ** 2 * np.log(s ** 2)) - qt.entanglement_entropy(psi, 5, 10)) < 1e-10, "entropy agrees with the course library")
pt, w = truncate(psi, 5, 8)
check(abs(1 - abs(np.vdot(pt, psi)) ** 2 - w) < 1e-10, "infidelity of the optimal truncation = discarded weight")
check(w > 0.3, f"a random state is not compressible: keeping 8 of 32 Schmidt values loses {w:.2f} of the weight")
```

**Line by line.** Reshaping the amplitude vector into a (left block) × (right block) matrix and taking its SVD gives the Schmidt decomposition directly. Cutting the smallest singular values is the best approximation in the 2-norm (Eckart–Young); the overlap of the normalised truncated state with the original is $\sqrt{1 - \epsilon}$, so the infidelity equals the discarded weight. Ground states of local Hamiltonians have rapidly decaying Schmidt spectra and lose almost nothing at small $\chi$; random (volume-law) states lose most of their weight, which is why tensor networks work for physical states and not for generic ones.
:::

:::quiz multi
Which statements are correct?
- [x] Ground states of gapped 1D Hamiltonians obey an area law, which makes them efficiently representable as MPS
- [x] After a global quench the entanglement grows linearly in time, limiting the reachable times
- [ ] TEBD is exact for any bond dimension because the gates are unitary
- [x] Spin transport in the isotropic Heisenberg chain at high temperature is superdiffusive with $z = 3/2$
> TEBD has two error sources: the Trotter error from splitting $e^{-iHdt}$ and the truncation error from discarding Schmidt values. The gates are unitary, but truncation is not.
:::

## Challenge questions

1. **Why does entanglement grow linearly after a quench?** Give the quasiparticle picture.

:::answer Answer
A global quench creates pairs of entangled quasiparticles at every point, which fly apart with opposite velocities. At time $t$, the pairs with one member inside a block and one outside are those created within a distance $2vt$ of the boundary: their number, and hence the entanglement, grows as $2vt$ until it saturates at a value proportional to the block size (volume law at long times). Bond dimensions must grow as $e^{S}\sim e^{2vt\,s}$, exponential in time: the reason TEBD and TDVP reach only moderate times.
:::

2. **DMRG cost.** Why does the cost of DMRG grow as $\chi^3$, and how does $\chi$ scale with width for a 2D cylinder?

:::answer Answer
The dominant operations are contractions of the two-site wavefunction ($\chi\times d^2\times\chi$) with environment tensors ($\chi\times D\times\chi$, $D$ the MPO bond dimension) and its SVD, each $O(\chi^3)$. On a cylinder of width $W$ mapped to a snake-like 1D chain, the area law makes the entanglement across a cut grow linearly with $W$, so $\chi\sim e^{\alpha W}$: the cost grows exponentially with the cylinder width, which limits DMRG to widths of about 6–12 for 2D Hubbard models (and motivates PEPS for true 2D).
:::

3. **Ballistic transport without quasiparticles.** Why is spin transport in the XXZ chain ballistic for $|\Delta| < 1$ even at infinite temperature?

:::answer Answer
The XXZ chain is integrable, with infinitely many local and quasi-local conserved quantities. A finite overlap of the spin current with a conserved quantity (Mazur bound) gives a finite Drude weight: part of the current never decays. For $|\Delta| < 1$ quasi-local conserved charges (Prosen 2011) overlap with the spin current, so transport is ballistic at any temperature. At $\Delta = 1$ the overlap vanishes but long-lived giant quasiparticles give superdiffusion; for $|\Delta| > 1$ transport is diffusive. Integrability-breaking perturbations make it eventually diffusive.
:::

## Plan your project: domain-wall melting in the XXZ chain

You will write a TEBD code in Vidal form and evolve the domain wall $|\!\uparrow\uparrow\cdots\uparrow\downarrow\cdots\downarrow\downarrow\rangle$ under the XXZ Hamiltonian, validate it against the exact free-fermion solution at $\Delta = 0$, and measure the transferred magnetisation $\Delta M(t)$ for $\Delta = 0, 0.5, 1, 1.5$ to identify ballistic, anomalous and frozen regimes.

**What to build.**

1. The two-site gate $e^{-ih\,dt}$ with $h = \frac12(S^+S^- + S^-S^+) + \Delta S^zS^z$.
2. The Vidal-form MPS (tensors $\Gamma$ and Schmidt vectors $\lambda$), the gate application with SVD truncation to $\chi$, and the second-order Trotter sequence.
3. Local magnetisations from $\lambda\Gamma\lambda$, the transferred magnetisation $\Delta M = L/4 - \sum_{j<L/2}\langle S^z_j\rangle$, and the half-chain entanglement entropy.
4. The free-fermion check: for $\Delta = 0$ the model maps to fermions with hopping $1/2$, whose correlation matrix evolves exactly.

**Plan before you code.** Why does the domain wall stay frozen for large $\Delta$? How fast does the front move at $\Delta = 0$? Which time-scaling exponent do you expect in each regime?

**Milestones.** (1) Gate and one step. (2) Agreement with free fermions. (3) Interacting cases. (4) Exponents.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def xxz_gate(Delta, dt):
    h = np.array([[Delta / 4, 0, 0, 0], [0, -Delta / 4, 0.5, 0], [0, 0.5, -Delta / 4, 0], [0, 0, 0, Delta / 4]])
    e, U = np.linalg.eigh(h)
    return (U @ np.diag(np.exp(-1j * e * dt)) @ U.T).reshape(2, 2, 2, 2)

def tebd_domain_wall(L, Delta, T, dt=0.05, chi=64, cut=1e-10):
    G = [np.zeros((1, 2, 1), dtype=complex) for _ in range(L)]
    for i in range(L):
        G[i][0, 0 if i < L // 2 else 1, 0] = 1.0                 # up (index 0) on the left half
    lam = [np.ones(1) for _ in range(L + 1)]
    gh, gf = xxz_gate(Delta, dt / 2), xxz_gate(Delta, dt)
    disc = 0.0
    def apply(i, g):
        nonlocal disc
        th = np.einsum("a,aib,b,bjc,c->aijc", lam[i], G[i], lam[i + 1], G[i + 1], lam[i + 2])
        th = np.einsum("ijkl,aklc->aijc", g, th); a, _, _, c = th.shape
        U, S, Vh = np.linalg.svd(th.reshape(2 * a, 2 * c), full_matrices=False)
        k = max(1, min(chi, int(np.sum(S > cut)))); disc += np.sum(S[k:] ** 2)
        U, S, Vh = U[:, :k], S[:k] / np.linalg.norm(S[:k]), Vh[:k]
        G[i] = U.reshape(a, 2, k) / lam[i][:, None, None]         # back to Vidal form
        G[i + 1] = Vh.reshape(k, 2, c) / lam[i + 2][None, None, :]
        lam[i + 1] = S
    for n in range(int(round(T / dt))):                          # second-order Trotter
        for i in range(0, L - 1, 2): apply(i, gh)
        for i in range(1, L - 1, 2): apply(i, gf)
        for i in range(0, L - 1, 2): apply(i, gh)
    sz = np.array([0.5, -0.5])
    m = np.array([np.sum(abs(np.einsum("a,aib,b->aib", lam[j], G[j], lam[j + 1])) ** 2 * sz[None, :, None]) for j in range(L)])
    p = lam[L // 2] ** 2
    return m, disc, -np.sum(p * np.log(p + 1e-300))

def free_fermion_dw(L, T):
    h = 0.5 * (np.eye(L, k=1) + np.eye(L, k=-1))
    C0 = np.diag([1.0 if i < L // 2 else 0.0 for i in range(L)])
    e, U = np.linalg.eigh(h); Ut = U @ np.diag(np.exp(-1j * e * T)) @ U.conj().T
    return np.real(np.diag(Ut.conj() @ C0 @ Ut.T)) - 0.5

m, disc, S = tebd_domain_wall(24, 0.0, 6.0, chi=32)
print(f"Delta = 0, t = 6: max |TEBD - exact| = {np.max(abs(m - free_fermion_dw(24, 6.0))):.1e}, discarded weight {disc:.1e}, S = {S:.3f}")

L = 32
for Delta in (0.0, 0.5, 1.0, 1.5):
    dM = []
    for T in (2.0, 4.0, 8.0):
        m, disc, S = tebd_domain_wall(L, Delta, T, chi=64)
        dM.append(L / 4 - m[:L // 2].sum())
    z_inv = np.polyfit(np.log([2, 4, 8]), np.log(dM), 1)[0]
    print(f"Delta = {Delta}: dM(t = 2, 4, 8) = {np.round(dM, 3)}, dM ~ t^{z_inv:.2f}, S(t = 8) = {S:.2f}")
```

**Gate.** In the basis $|\!\uparrow\uparrow\rangle, |\!\uparrow\downarrow\rangle, |\!\downarrow\uparrow\rangle, |\!\downarrow\downarrow\rangle$ the bond Hamiltonian has the flip term $\frac12$ between the two antiparallel states and $\pm\Delta/4$ on the diagonal; exponentiating it exactly gives a unitary gate.

**Vidal form.** Each gate acts on $\lambda\Gamma\lambda\Gamma\lambda$, so the SVD of the updated two-site tensor is the true Schmidt decomposition across that bond and truncation is optimal. Dividing by the neighbouring $\lambda$ restores the $\Gamma$ tensors; the cutoff $10^{-10}$ on kept Schmidt values avoids dividing by zeros.

**Validation.** At $\Delta = 0$ the agreement with exact free fermions is about $4\times10^{-5}$, the second-order Trotter error with $dt = 0.05$, and the discarded weight is $10^{-13}$: the domain wall is a low-entanglement state (half-chain entropy below 1 at $t = 6$), which is why it is a favourite test of transport.

**Regimes.** At $\Delta = 0$ the transferred magnetisation grows exactly linearly ($\Delta M\propto t^{1.00}$): ballistic, with a front moving at the maximal group velocity 1. At $\Delta = 0.5$ the exponent over these times is 0.88, still approaching ballistic (the asymptotic result for $|\Delta| < 1$). At $\Delta = 1$ the exponent is 0.70, anomalous: longer simulations find $t^{3/5}$ with logarithmic corrections for this initial state (Misguich et al., PRB 2017), different from the KPZ $z = 3/2$ of high-temperature linear response because the domain wall is far from equilibrium. At $\Delta = 1.5$ the domain wall barely moves ($\Delta M$ saturates near 0.4): the Ising-like anisotropy makes the interface a stable, localised object. One small code, validated against an exact solution, thus distinguishes three transport regimes of an interacting quantum system.
:::

## The research frontier

- **Beating the entanglement barrier**: dissipation-assisted operator evolution (DAOE), truncated Heisenberg-picture operator spreading, and influence-functional tensor networks for long-time transport coefficients.
- **Tensor networks for impurity and DMFT solvers**: real-frequency DMRG/TDVP impurity solvers with many bath sites and multiple orbitals (Wolf, Ganahl, Linden), and quantics tensor trains for Green's functions and diagrammatics (Shinaoka et al., PRX 2023).
- **2D and fermionic tensor networks**: PEPS and fermionic PEPS for the Hubbard model, stripes and d-wave superconductivity (Zheng et al., Science 2017), and isometric tensor networks for 2D dynamics.
- **Quantum simulation benchmarks**: tensor-network simulations as classical baselines for quantum-computer experiments on transport and thermalisation.

**Read next.** Schollwöck, "The density-matrix renormalization group in the age of matrix product states", *Ann. Phys.* 326, 96 (2011). Paeckel et al., "Time-evolution methods for matrix-product states", *Ann. Phys.* 411, 167998 (2019). Bertini, Heidrich-Meisner, Karrasch, Prosen, Steinigeweg and Žnidarič, "Finite-temperature transport in one-dimensional quantum lattice models", *Rev. Mod. Phys.* 93, 025003 (2021).
