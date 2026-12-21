---
title: "Basis Sets, Pseudopotentials and k-points"
part: Part III · Density Functional Theory
focus: ★★★ Core
time: 8 h
summary: How DFT is actually discretised. Bloch's theorem and plane waves with an energy cutoff; why core electrons are expensive and how norm-conserving, ultrasoft and PAW pseudopotentials remove them; the Kleinman–Bylander separable form; localised basis sets — numerical atomic orbitals, their confinement, single-zeta, double-zeta and polarisation functions, overlap matrices and basis-set superposition error; Gaussian basis sets for molecules; real-space grids and augmented methods; and Brillouin-zone sampling with Monkhorst–Pack grids. Project - a 1D crystal solved with plane waves and with numerical atomic orbitals: convergence, the generalised eigenproblem, confinement and linear dependence.
---

The Kohn–Sham equations are partial differential equations in 3D. To solve them on a computer, the orbitals are expanded in a finite basis, the core electrons are removed or treated specially, and Brillouin-zone integrals become sums over a finite set of $\mathbf k$-points. These choices determine the cost and accuracy of every calculation, and for transport they also determine the form of the Hamiltonian: NEGF needs a **localised** basis in which the device is block tridiagonal (Modules 10 and 22).

## 19.1 Plane waves

In a crystal, Bloch's theorem lets us expand each orbital at wavevector $\mathbf k$ in plane waves with reciprocal lattice vectors $\mathbf G$:

$$\psi_{n\mathbf k}(\mathbf r) = \frac{1}{\sqrt\Omega}\sum_{\mathbf G}c_{n\mathbf k}(\mathbf G)\,e^{i(\mathbf k + \mathbf G)\cdot\mathbf r},\qquad \frac12|\mathbf k + \mathbf G|^2 < E_{cut}.$$

The Hamiltonian matrix is $H_{\mathbf G\mathbf G'} = \frac12|\mathbf k + \mathbf G|^2\delta_{\mathbf G\mathbf G'} + v_s(\mathbf G - \mathbf G')$. Plane waves are complete, unbiased (no dependence on atomic positions, so forces are simple: no Pulay terms) and systematically improvable through a single parameter, $E_{cut}$. Applying $H$ costs $O(N_{PW}\log N_{PW})$ with fast Fourier transforms: kinetic energy in reciprocal space, potential in real space. The number of plane waves scales as $\Omega E_{cut}^{3/2}$.

The catch: wavefunctions near nuclei oscillate rapidly (core states are localised within a fraction of a bohr, and valence states must be orthogonal to them, so they wiggle in the core too). Representing these features needs cutoffs of tens of thousands of eV. Pseudopotentials solve this.

:::widget pwconv
:::

## 19.2 Pseudopotentials and PAW

Chemistry and transport are governed by valence electrons. A **pseudopotential** replaces the nucleus and core electrons by a smooth effective potential that reproduces the valence eigenvalues and the valence wavefunctions outside a core radius $r_c$:

- **Norm-conserving** (Hamann, Schlüter and Chiang, 1979; Troullier and Martins, 1991): the pseudo wavefunction inside $r_c$ is smooth and nodeless and has the same norm as the all-electron one, which guarantees correct scattering properties (logarithmic derivatives) near the reference energy. Cutoffs of 50–100 Ry.
- **Ultrasoft** (Vanderbilt, 1990): the norm constraint is relaxed, with augmentation charges restoring the density; cutoffs of 25–40 Ry, at the price of a generalised eigenproblem $H\psi = \varepsilon S\psi$.
- **Projector augmented wave** (PAW; Blöchl, 1994): a linear transformation maps smooth pseudo wavefunctions to all-electron ones inside spheres around atoms, $|\psi\rangle = |\tilde\psi\rangle + \sum_i(|\phi_i\rangle - |\tilde\phi_i\rangle)\langle\tilde p_i|\tilde\psi\rangle$. It gives all-electron accuracy (including the core region for hyperfine fields and core spectroscopy) at pseudopotential cost; it is the method of VASP and GPAW.

Pseudopotentials are angular-momentum dependent (different potentials for $s$, $p$, $d$ scattering). The **Kleinman–Bylander** (1982) separable form writes the non-local part as $\sum_{lm}|\chi_{lm}\rangle E_l\langle\chi_{lm}|$, which makes applying it to a vector cheap. Modern libraries (SSSP, PseudoDojo) are tested systematically against all-electron calculations through the "Δ-gauge" equation-of-state benchmark.

:::quiz multi
Which statements about pseudopotentials are correct?
- [x] They remove core electrons and smooth the valence wavefunctions inside a core radius
- [x] Norm conservation ensures the correct scattering properties near the reference energy
- [ ] They change the valence wavefunctions everywhere, including the bonding region
- [x] PAW allows reconstruction of all-electron wavefunctions inside atomic spheres
> Outside $r_c$, pseudo and all-electron wavefunctions coincide, so bonding and transport, which happen between atoms, are unaffected. The core radius must be small enough that spheres on neighbouring atoms do not overlap much, which limits transferability under compression.
:::

## 19.3 Localised basis sets

**Numerical atomic orbitals** (NAOs), used by SIESTA, OpenMX, FHI-aims and most DFT+NEGF codes, are products of a radial function and a spherical harmonic, $\phi_{Ilmn}(\mathbf r) = R_{Iln}(r)Y_{lm}(\hat{\mathbf r})$, centred on atom $I$. The radial functions are solutions of the free atom with its pseudopotential, **confined** so that they vanish beyond a cutoff radius $r_c$ (the "energy shift" parameter in SIESTA controls how much the confinement raises the orbital energy). Strict confinement makes the Hamiltonian and overlap matrices **sparse**: only orbitals whose spheres overlap interact. A basis is described by its size:

- **single-zeta (SZ)**: one radial function per valence orbital (the minimal basis);
- **double-zeta (DZ)**: a second radial function per orbital ("split valence") for radial flexibility;
- **polarisation (P)**: orbitals of higher angular momentum ($p$ on H, $d$ on C) for angular flexibility in bonds.

DZP is the standard for production calculations. Because the basis is not orthogonal, the eigenproblem is generalised:

$$H(\mathbf k)\,c = \varepsilon\,S(\mathbf k)\,c,\qquad H_{\mu\nu}(\mathbf k) = \sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}\langle\phi_\mu(\mathbf r)|\hat H|\phi_\nu(\mathbf r - \mathbf R)\rangle,$$

with $S$ defined in the same way. NEGF in a non-orthogonal basis replaces $E$ by $ES$ in all Green's functions, $G = [ES - H - \Sigma]^{-1}$, and the self-energies include overlap couplings, $\Sigma = (ES_{DL} - H_{DL})g_L(ES_{LD} - H_{LD})$.

Two pitfalls: **basis-set superposition error** (a molecule near a surface borrows the surface's orbitals and is artificially stabilised; fixed by the counterpoise correction), and **linear dependence** (as the basis grows, $S$ becomes nearly singular and the generalised eigenproblem ill conditioned).

**Gaussian basis sets** (Module 26), $e^{-\alpha r^2}$ times polynomials, dominate molecular quantum chemistry because all integrals are analytic. **Augmented methods** (LAPW, all-electron FLAPW in WIEN2k and FLEUR) combine atomic-like functions inside spheres with plane waves between them: the reference standard for accuracy.

:::exercise The generalised eigenproblem of a non-orthogonal basis
A dimer of two identical orbitals with on-site energy $\varepsilon$, hopping $h$ and overlap $s$ has $H = \begin{pmatrix}\varepsilon & h\\ h & \varepsilon\end{pmatrix}$, $S = \begin{pmatrix}1 & s\\ s & 1\end{pmatrix}$. Write `dimer_levels(eps, h, s)` that solves $Hc = ES\,c$ by Löwdin orthogonalisation: form $S^{-1/2}$ from the eigen-decomposition of $S$, diagonalise $S^{-1/2}HS^{-1/2}$, and return the sorted eigenvalues. Compare with the closed form $E_\pm = (\varepsilon\pm h)/(1\pm s)$.

```python starter
import numpy as np

def dimer_levels(eps, h, s):
    return np.array([eps - h, eps + h])
```

```python solution
import numpy as np

def dimer_levels(eps, h, s):
    H = np.array([[eps, h], [h, eps]], dtype=float)
    S = np.array([[1, s], [s, 1]], dtype=float)
    w, U = np.linalg.eigh(S)
    Sm12 = U @ np.diag(w ** -0.5) @ U.T
    return np.sort(np.linalg.eigvalsh(Sm12 @ H @ Sm12))
```

```python tests
import numpy as np
eps, h, s = -5.0, -2.0, 0.25
check_close(dimer_levels(eps, h, s), np.sort([(eps + h) / (1 + s), (eps - h) / (1 - s)]), "closed form (eps +- h)/(1 +- s)")
check_close(dimer_levels(eps, h, 0.0), [eps + h, eps - h], "orthogonal basis: eps +- h")
E = dimer_levels(-5.0, -2.0, 0.25)
check((E[1] - (-5.0)) > (-5.0 - E[0]), "overlap pushes the antibonding level up more than it pulls the bonding level down")
```

**Line by line.** Löwdin's $S^{-1/2}$ transforms the problem to an orthonormal basis without losing symmetry: $(S^{-1/2}HS^{-1/2})(S^{1/2}c) = E(S^{1/2}c)$. For the dimer the bonding and antibonding combinations are eigenvectors of both $H$ and $S$, with $E_\pm = (\varepsilon\pm h)/(1\pm s)$. Overlap makes the splitting asymmetric: with $\varepsilon = -5$, $h = -2$, $s = 0.25$, the bonding level is $-5.6$ ($0.6$ below $\varepsilon$) and the antibonding level $-4.0$ ($1.0$ above): antibonding states are destabilised more than bonding states are stabilised, which is why two filled shells repel (Pauli repulsion).
:::

## 19.4 Brillouin-zone sampling

Densities and energies involve integrals over the Brillouin zone, $\frac{1}{\Omega_{BZ}}\int_{BZ}F(\mathbf k)\,d\mathbf k\approx\sum_jw_jF(\mathbf k_j)$. **Monkhorst–Pack** grids are uniform meshes $\mathbf k = \sum_i\frac{2n_i - N_i - 1}{2N_i}\mathbf b_i$, reduced by symmetry to the irreducible wedge. For insulators, integrands are smooth and the error falls exponentially with $N$. For **metals**, occupations jump at the Fermi surface and convergence is slow unless the step is smoothed (Module 20). Transport adds a further requirement: transverse $\mathbf k_\parallel$ sampling in NEGF calculations of periodic interfaces, often much denser than for the total energy, because transmission resonances are sharp in $\mathbf k_\parallel$ (Fe/MgO/Fe needs thousands of $\mathbf k_\parallel$ points to converge the minority channel's interface resonances).

:::exercise Monkhorst–Pack grids and integration
Write `mp_grid(N)` returning the $N$ Monkhorst–Pack points in reduced coordinates for one dimension, $(2n - N - 1)/(2N)$ for $n = 1\ldots N$, and `bz_average(f, N)` returning the average of $f(k)$ over the grid with $k = 2\pi\times$(reduced coordinate). Show that for $f(k) = \cos(mk)$ the grid integrates exactly ($=0$) for all $m$ not a multiple of $N$.

```python starter
import numpy as np

def mp_grid(N):
    return np.zeros(N)

def bz_average(f, N):
    return 0.0
```

```python solution
import numpy as np

def mp_grid(N):
    n = np.arange(1, N + 1)
    return (2 * n - N - 1) / (2 * N)

def bz_average(f, N):
    k = 2 * np.pi * mp_grid(N)
    return float(np.mean(f(k)))
```

```python tests
import numpy as np
check_close(mp_grid(4), [-0.375, -0.125, 0.125, 0.375], "even grid avoids Gamma")
check_close(mp_grid(3), [-1 / 3, 0.0, 1 / 3], "odd grid includes Gamma")
check(all(abs(bz_average(lambda k, m=m: np.cos(m * k), 6)) < 1e-12 for m in (1, 2, 3, 4, 5)), "cos(mk) integrates exactly for m < N")
check_close(bz_average(lambda k: np.cos(6 * k), 6), -1.0, "aliasing: m = N is not integrated correctly (exact average is 0)")
```

**Line by line.** The Monkhorst–Pack points are the centres of $N$ equal intervals, shifted so that even grids avoid $\Gamma$. A uniform grid integrates exactly every Fourier component $e^{imk}$ with $|m| < N$: a periodic function whose Fourier series is dominated by short-range real-space couplings (an insulator's localised Wannier functions) is integrated with an error that decays as fast as those couplings. Components with $m$ a multiple of $N$ alias, which is why metals, whose occupation step has all Fourier components, converge slowly.
:::

## Challenge questions

1. **Plane-wave count.** Estimate the number of plane waves for silicon (fcc cell volume 270 bohr³) at $E_{cut} = 30$ Ha.

:::answer Answer
The plane waves inside a sphere of radius $G_{max} = \sqrt{2E_{cut}} = 7.75$ bohr⁻¹ number $N_{PW} = \frac{\Omega}{(2\pi)^3}\frac43\pi G_{max}^3 = \frac{270}{248}\times1950\approx2100$. A cell of 64 atoms has 32 times more: about 68 000 plane waves, still small for FFT-based iterative solvers. An all-electron calculation resolving Si 1s states (radius about 0.07 bohr) would need $G_{max}\sim100$ bohr⁻¹, ten thousand times more plane waves.
:::

2. **Why localised bases for NEGF?** Explain why plane waves are awkward for transport calculations and how codes based on them (Quantum ESPRESSO's PWcond, wannier-based workflows) cope.

:::answer Answer
NEGF needs a Hamiltonian that separates into leads and device with short-range couplings, so that self-energies can be computed from semi-infinite leads and the device is block tridiagonal. Plane waves extend over the whole cell, so the system cannot be cut. PWcond uses a mixed approach (plane waves in the transverse plane, real-space along the transport direction, with complex-band matching), and many workflows transform plane-wave results into maximally localised Wannier functions (Module 21) to obtain a tight-binding Hamiltonian for NEGF.
:::

3. **BSSE.** A water dimer binding energy computed with a small Gaussian basis is too large by 1 kcal/mol. Explain the counterpoise correction.

:::answer Answer
In the dimer, each monomer can use the basis functions of the other to improve its own description, lowering the dimer energy artificially relative to monomers computed with their own basis only. The counterpoise correction computes each monomer in the full dimer basis (with "ghost" functions on the partner's atoms) and uses those energies as the reference. The error vanishes in the complete-basis limit; plane waves have no BSSE because the basis does not move with the atoms.
:::

## Plan your project: plane waves versus atomic orbitals

You will solve a 1D crystal of Gaussian-well atoms (lattice constant $a = 3$ bohr, $v_{at}(x) = -2e^{-x^2/2\cdot0.6^2}$) in two ways: plane waves up to convergence, and a basis of numerical atomic orbitals obtained from the confined free atom. You will compare the band energies, study the effect of the confinement radius and the number of orbitals, and observe linear dependence.

**What to build.**

1. The periodic potential and its Fourier coefficients by FFT; the plane-wave Hamiltonian at $k$ for a given cutoff; the band energies at $k = 0$ and $\pi/a$ versus $E_{cut}$.
2. Numerical atomic orbitals: eigenstates of the isolated atom on a fine grid with a confining wall at $|x| = r_c$; single-zeta (ground state), and adding the next one or two confined states.
3. Bloch-summed $H(k)$ and $S(k)$ by grid integration, the generalised eigenproblem, and the eigenvalues of $S$.
4. A comparison table and a discussion of what the minimal basis gets right and wrong.

**Plan before you code.** Which bands should a single-zeta basis describe? How does confinement trade accuracy for sparsity? What happens to $S$ when you add very diffuse orbitals?

**Milestones.** (1) Converged plane-wave bands. (2) Confined atomic orbitals. (3) LCAO bands. (4) Overlap eigenvalues and conditioning.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from scipy.linalg import eigh

a, V0, sig = 3.0, 2.0, 0.6
vat = lambda x: -V0 * np.exp(-x ** 2 / (2 * sig ** 2))
vcrys = lambda x: sum(vat(x - R * a) for R in range(-10, 11))

# --- plane waves
Ng = 1024
xg = np.linspace(0, a, Ng, endpoint=False)
Vg = np.fft.fft(vcrys(xg)) / Ng
G = 2 * np.pi * np.fft.fftfreq(Ng, d=a / Ng)

def pw_bands(k, Ecut, nb=2):
    sel = np.where(0.5 * (k + G) ** 2 < Ecut)[0]
    H = np.diag(0.5 * (k + G[sel]) ** 2).astype(complex) + Vg[np.subtract.outer(sel, sel) % Ng]
    return np.linalg.eigvalsh(H)[:nb], len(sel)

print("plane waves:")
for Ec in (2, 5, 10, 20, 50):
    e0, n0 = pw_bands(0.0, Ec); e1, _ = pw_bands(np.pi / a, Ec)
    print(f"  Ecut = {Ec:3d} Ha ({n0:2d} PWs): k=0 {np.round(e0, 5)}  k=pi/a {np.round(e1, 5)}")
ref0, ref1 = pw_bands(0.0, 50)[0], pw_bands(np.pi / a, 50)[0]

# --- numerical atomic orbitals
L, M = 30.0, 3001
xs = np.linspace(-L / 2, L / 2, M); dx = xs[1] - xs[0]
T = (np.diag(np.full(M, 1 / dx ** 2)) - 0.5 * np.diag(np.ones(M - 1), 1) / dx ** 2 - 0.5 * np.diag(np.ones(M - 1), -1) / dx ** 2)
Vc = vcrys(xs)

def orbitals(rc, n):
    conf = np.where(np.abs(xs) > rc, 50.0, 0.0)                 # hard-ish confining wall
    w, U = np.linalg.eigh(T + np.diag(vat(xs) + conf))
    return w[:n], [U[:, i] / np.sqrt(dx) for i in range(n)]

def lcao(k, orbs):
    n = len(orbs)
    H = np.zeros((n, n), complex); S = np.zeros((n, n), complex)
    for R in range(-5, 6):
        ph = np.exp(1j * k * R * a)
        for j in range(n):
            fj = np.roll(orbs[j], int(round(R * a / dx)))          # orbital j on the atom at R a
            Hf = T @ fj + Vc * fj
            for i in range(n):
                H[i, j] += ph * np.sum(orbs[i] * Hf) * dx
                S[i, j] += ph * np.sum(orbs[i] * fj) * dx
    return eigh(H, S, eigvals_only=True), np.linalg.eigvalsh(S)

for rc in (2.5, 4.0):
    w, orbs = orbitals(rc, 3)
    print(f"confinement r_c = {rc}: atomic levels {np.round(w, 3)}")
    for nb, name in ((1, "SZ"), (2, "SZ+1")):
        e0, S0 = lcao(0.0, orbs[:nb]); e1, _ = lcao(np.pi / a, orbs[:nb])
        print(f"  {name:5s} k=0 {np.round(e0, 5)} (PW {np.round(ref0[:nb], 5)})   k=pi/a {np.round(e1, 5)} (PW {np.round(ref1[:nb], 5)})   eig(S) {np.round(S0, 4)}")
```

**Plane waves.** The potential is sampled on an FFT grid of one cell, and its Fourier coefficients fill the off-diagonal elements $V(G - G')$. At $E_{cut} = 2$ Ha only one plane wave survives at $k = 0$; by 10–20 Ha (5–7 plane waves) the lowest band is converged to $10^{-5}$ Ha because the Gaussian well is smooth. A sharper well (try $\sigma = 0.1$) needs far more: the essence of why pseudopotentials are smoothed.

**Atomic orbitals.** The isolated atom has one bound state at $-1.08$ Ha. Confining it within $r_c$ makes higher "states" exist as bound states of the box, giving extra radial and angular-like (odd) functions: the analogue of double-zeta and polarisation orbitals. Tighter confinement raises the energies and makes the orbitals shorter ranged.

**LCAO bands.** One orbital per atom (SZ) reproduces the valence band at both $k$ points to $3\times10^{-5}$–$5\times10^{-4}$ Ha, better with the looser confinement $r_c = 4$: the valence band is made of atomic ground states. The second band is a free-electron-like conduction band, which the confined orbitals describe only roughly (errors of 0.01–0.16 Ha), and its accuracy depends on $r_c$: conduction states need diffuse, longer-range functions. This is the general lesson for transport, where states near the Fermi level of metals and the conduction bands of semiconductors are exactly those that minimal bases describe worst.

**Overlap.** The eigenvalues of $S$ show how linearly independent the basis is. With the looser confinement the smallest eigenvalue drops from 0.29 to 0.04: diffuse orbitals on neighbouring atoms overlap so strongly that they become nearly linearly dependent, and adding more orbitals can produce spurious eigenvalues of the generalised problem (try three orbitals at $k = \pi/a$). Codes handle this by removing near-dependent combinations, which is why "bigger basis" is not automatically "better result" in practice.
:::

## The research frontier

- **Systematically improvable localised bases**: optimised NAOs, multi-wavelets and finite-element bases with error control, and adaptive real-space grids for exascale DFT.
- **Linear-scaling DFT**: localised orbitals and density-matrix methods (ONETEP, CONQUEST, BigDFT) handle $10^4$–$10^6$ atoms, enabling realistic device and interface models for transport.
- **Pseudopotential verification**: community-wide verification efforts compare dozens of codes and pseudopotential libraries across the periodic table (Bosoni et al., *Nature Reviews Physics* 2024).

**Read next.** Martin, *Electronic Structure*, Chapters 11–13 and 16. Payne et al., "Iterative minimization techniques for ab initio total-energy calculations", *Rev. Mod. Phys.* 64, 1045 (1992). Soler et al., "The SIESTA method for ab initio order-N materials simulation", *J. Phys.: Condens. Matter* 14, 2745 (2002). Blöchl, *PRB* 50, 17953 (1994).
