---
title: "Solvation, QM/MM and Quantum Embedding"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 8 h
summary: Treating a small region accurately and its surroundings cheaply. Continuum solvation (Born, Onsager, PCM, COSMO, SMD) and the reaction field; nonelectrostatic terms; explicit solvation and the cluster–continuum approach; QM/MM with mechanical, electrostatic and polarisable embedding, link atoms and boundaries; frozen-density and projection-based embedding (DFT-in-DFT, CC-in-DFT); density-matrix embedding theory (DMET) and its relation to DMFT and Gutzwiller; Green's-function embedding; and why electrodes in transport are themselves an embedding problem. Project - a COSMO-style conductor-like screening model for an ion, electrostatic embedding of a molecule in point charges, and one-shot DMET for the Hubbard chain compared with the exact Bethe-ansatz double occupancy.
---

Most quantum chemistry happens somewhere: in water, in a protein, on a surface, between electrodes. Treating the whole environment at the level of the region of interest is impossible, and ignoring it is wrong. **Embedding** methods divide the system into a small, accurately treated region and an environment described more cheaply, and couple them. The ideas range from a dielectric continuum to rigorous quantum embeddings that are close cousins of DMFT (Module 32) and of the lead self-energies of NEGF (Module 08): in transport, the electrodes *are* the environment, and the self-energy is the embedding.

## 48.1 Continuum solvation

The simplest environment is a dielectric continuum of permittivity $\varepsilon$ outside a cavity containing the solute. The solute's charge distribution polarises the medium, which creates a **reaction field** acting back on the solute; the free energy of solvation follows.

- **Born** (1920): a charge $Q$ in a spherical cavity of radius $a$: $\Delta G = -\big(1 - \frac1\varepsilon\big)\frac{Q^2}{2a}$.
- **Onsager** (1936): a point dipole $\mu$: $\Delta G = -\frac{\varepsilon - 1}{2\varepsilon + 1}\frac{\mu^2}{a^3}$.
- **Polarisable continuum models** (PCM, Tomasi; IEF-PCM, C-PCM) and **COSMO** (Klamt and Schüürmann, 1993) use molecule-shaped cavities made of atomic spheres, discretise the surface into tesserae, and solve for apparent surface charges $\mathbf q$. COSMO first solves the conductor problem ($\varepsilon = \infty$, potential zero on the surface), $A\mathbf q = -\mathbf V$, then scales by $f(\varepsilon) = (\varepsilon - 1)/(\varepsilon + x)$ with $x$ between 0 and 1/2. The charges enter the Fock operator self-consistently.
- **Nonelectrostatic terms**: cavitation, dispersion and repulsion, parametrised in SMD (Marenich, Cramer, Truhlar), which gives solvation free energies to about 1 kcal/mol for neutral molecules and several kcal/mol for ions.

Continua miss specific interactions (hydrogen bonds, coordination); the **cluster–continuum** approach adds the first solvation shell explicitly. Electrochemistry and electrolyte-gated molecular junctions use continuum models with a fixed electrode potential (grand-canonical DFT, the computational hydrogen electrode).

:::exercise A conductor-like screening model
Place a charge $Q$ at the centre of a sphere of radius $a$. Distribute $N$ points uniformly on the sphere (Fibonacci lattice, area $S = 4\pi a^2/N$ each), set up $A_{ij} = 1/|\mathbf r_i - \mathbf r_j|$ with the self-term $A_{ii} = 1.07\sqrt{4\pi/S}$, solve $A\mathbf q = -f(\varepsilon)\mathbf V$ with $V_i = Q/a$ and $f = (\varepsilon - 1)/\varepsilon$, and return the solvation energy $\frac12\mathbf q\cdot\mathbf V$ and the total screening charge. Write `cosmo_sphere(Q, a, eps, N=400)` and compare with Born.

```python starter
import numpy as np

def cosmo_sphere(Q, a, eps, N=400):
    return 0.0, 0.0
```

```python solution
import numpy as np

def cosmo_sphere(Q, a, eps, N=400):
    k = np.arange(N) + 0.5
    th = np.arccos(1 - 2 * k / N); ph = np.pi * (1 + 5 ** 0.5) * k          # Fibonacci sphere
    r = a * np.c_[np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]
    S = 4 * np.pi * a * a / N
    D = np.linalg.norm(r[:, None] - r[None], axis=2); np.fill_diagonal(D, 1.0)
    A = 1 / D; np.fill_diagonal(A, 1.07 * np.sqrt(4 * np.pi / S))           # self-interaction of a tessera
    V = np.full(N, Q / a)
    q = -(eps - 1) / eps * np.linalg.solve(A, V)
    return 0.5 * q @ V, q.sum()
```

```python tests
import numpy as np
for eps in (2.0, 78.4):
    E, qtot = cosmo_sphere(1.0, 3.0, eps)
    born = -(1 - 1 / eps) / (2 * 3.0)
    check(abs(E / born - 1) < 0.01, f"eps = {eps}: COSMO {E:.4f} Ha vs Born {born:.4f} Ha")
    check(abs(qtot + (1 - 1 / eps)) < 0.02, f"screening charge {qtot:.3f} = -(1 - 1/eps) Q (Gauss's law)")
E2, _ = cosmo_sphere(2.0, 3.0, 78.4)
check(abs(E2 / cosmo_sphere(1.0, 3.0, 78.4)[0] - 4) < 1e-9, "the solvation energy scales as Q^2")
```

**Line by line.** For a conductor ($\varepsilon\to\infty$) the surface charges must make the potential vanish on the cavity surface; on a discretised surface this is the linear system $A\mathbf q = -\mathbf V$. The diagonal element represents the self-potential of a uniformly charged tessera (the factor 1.07 is Klamt's empirical value for its shape). Scaling by $(\varepsilon - 1)/\varepsilon$ reproduces Born exactly for a central charge, and Gauss's law fixes the total screening charge. For water the solvation energy of a unit charge in a 3-bohr cavity is about 4.5 eV, comparable to ionisation energies: why ions exist in solution and why electrolyte gating shifts molecular levels so strongly.
:::

## 48.2 QM/MM

**QM/MM** (Warshel and Levitt, 1976; Nobel Prize 2013) treats a reactive region with quantum mechanics and the rest with a molecular-mechanics force field. Coupling schemes in increasing order of rigour:

- **Mechanical embedding**: QM and MM interact only through the force field; the QM wavefunction feels no environment.
- **Electrostatic embedding**: MM point charges enter the QM one-electron Hamiltonian, $h\to h - \sum_Kq_K/|\mathbf r - \mathbf R_K|$, polarising the QM density (the standard).
- **Polarisable embedding**: MM sites carry induced dipoles or Drude oscillators that respond to the QM density, self-consistently (AMOEBA, PE, FQ).

Covalent bonds cut by the boundary are capped by **link atoms** or frozen/hybrid orbitals; charges near the boundary must be redistributed to avoid over-polarisation. Subtractive schemes (ONIOM) combine levels of theory without explicit coupling terms. In molecular electronics, QM/MM-style approaches describe molecules in solvent between electrodes and the fluctuations of their levels, which broaden conductance histograms (Module 29).

## 48.3 Quantum embedding

When the environment is itself quantum mechanical and strongly coupled (a metal surface, a crystal around a defect, the rest of a correlated lattice), a classical description fails. Quantum embedding methods partition the electrons:

- **Frozen-density embedding** (Wesolowski and Warshel 1993; Neugebauer): the environment is a fixed density, entering via an embedding potential with a nonadditive kinetic-energy functional.
- **Projection-based embedding** (Manby and Miller, 2012): a projector keeps the subsystem orbitals orthogonal to the environment's, allowing exact DFT-in-DFT and accurate CCSD(T)-in-DFT for reactions on surfaces and in enzymes.
- **Density-matrix embedding theory** (DMET; Knizia and Chan, PRL 2012): from a mean-field wavefunction of the whole system, the **Schmidt decomposition** (Module 36) of the one-particle density matrix gives exactly as many **bath orbitals** as there are impurity orbitals; the impurity plus bath form a small embedding problem solved accurately (FCI, CC, DMRG), and a correlation potential is fitted so that the mean field reproduces the impurity's density matrix. It is a frequency-independent cousin of DMFT and is closely related to Gutzwiller/RISB (Module 34).
- **Green's-function embedding** (DMFT, self-energy embedding theory, GW+DMFT; Modules 32–33): the environment enters through a frequency-dependent hybridisation, exactly like electrode self-energies in NEGF.

:::quiz multi
Which statements are correct?
- [x] The Born model gives a solvation energy proportional to the square of the ion's charge and inversely proportional to the cavity radius
- [x] Electrostatic embedding lets the MM charges polarise the QM wavefunction
- [ ] DMET bath orbitals are chosen as the lowest-energy orbitals of the environment
- [x] Lead self-energies in NEGF are an embedding of the device in semi-infinite electrodes
> The DMET bath comes from the Schmidt decomposition of the mean-field wavefunction: the environment orbitals entangled with the impurity, whose number equals the number of impurity orbitals, not the lowest-energy environment orbitals.
:::

:::exercise Bath orbitals from the Schmidt decomposition
For a Slater determinant with one-particle density matrix $P$ (occupied projector) on $L$ sites, the environment orbitals entangled with an impurity of sites $0\ldots n - 1$ are the left singular vectors of the off-diagonal block $P_{env, imp}$. Write `bath_orbitals(P, nimp)` returning the $(L - n)\times n$ bath orbitals and their singular values. Check for a half-filled chain that there are exactly `nimp` entangled bath orbitals and that impurity plus bath contain exactly `nimp` electrons per spin (the embedding problem is half filled).

```python starter
import numpy as np

def bath_orbitals(P, nimp):
    return np.zeros((len(P) - nimp, nimp)), np.zeros(nimp)
```

```python solution
import numpy as np

def bath_orbitals(P, nimp):
    u, s, vt = np.linalg.svd(P[nimp:, :nimp], full_matrices=False)
    return u, s
```

```python tests
import numpy as np
L = 40
h = -(np.eye(L, k=1) + np.eye(L, k=-1)); h[0, -1] = h[-1, 0] = 1.0       # antiperiodic ring
e, C = np.linalg.eigh(h); P = C[:, :L // 2] @ C[:, :L // 2].T
for nimp in (1, 2, 3):
    B, s = bath_orbitals(P, nimp)
    check(B.shape == (L - nimp, nimp) and np.all(s > 1e-6), f"nimp = {nimp}: {nimp} entangled bath orbitals")
    Bf = np.zeros((L, 2 * nimp)); Bf[:nimp, :nimp] = np.eye(nimp); Bf[nimp:, nimp:] = B
    check(abs(np.trace(Bf.T @ P @ Bf) - nimp) < 1e-8, f"impurity + bath hold exactly {nimp} electrons per spin")
```

**Line by line.** A Slater determinant restricted to a subsystem $A$ of $n$ orbitals is entangled with at most $n$ orbitals of the rest: the Schmidt decomposition of a determinant factorises orbital by orbital. Those environment orbitals are spanned by $P_{env, imp}$, so its left singular vectors give the bath. The remaining environment orbitals are either fully occupied or empty (unentangled core and virtual), and contribute only a mean-field potential. Because impurity and bath together hold exactly $n$ electrons per spin, the embedding problem has the size of a small molecule regardless of the size of the lattice.
:::

## Challenge questions

1. **Why does COSMO scale by $(\varepsilon - 1)/(\varepsilon + x)$ rather than solve the dielectric problem?** What is lost?

:::answer Answer
The conductor problem has a simple, well-conditioned boundary condition (zero potential on the surface), and for high-dielectric solvents (water, $\varepsilon = 78$) it is within 1 % of the dielectric result. The scaling interpolates to finite $\varepsilon$; for a central charge with $x = 0$ it is exact, and $x = 1/2$ is exact for a central dipole. What is lost is the exact treatment of escaped charge and of the true dielectric boundary condition (continuity of the displacement field) for low-dielectric solvents; IEF-PCM solves the dielectric problem exactly within the cavity model at similar cost.
:::

2. **Over-polarisation at QM/MM boundaries.** Why can a point charge near the QM region produce unphysical results, and how is it mitigated?

:::answer Answer
A bare point charge close to the QM electrons creates a singular potential; QM electrons are drawn towards positive MM charges, sometimes spilling into the MM region (electron spill-out), especially with diffuse basis functions. Remedies: Gaussian-smeared MM charges, deleting or redistributing charges of MM atoms bonded to link atoms, pseudopotentials on boundary MM atoms, and larger QM regions. Polarisable embedding also reduces artefacts by letting the environment respond.
:::

3. **DMET versus DMFT.** What does DMFT include that DMET does not, and when does it matter?

:::answer Answer
DMFT's bath is a frequency-dependent hybridisation $\Delta(\omega)$, equivalent to an infinite number of bath orbitals with a continuous spectrum; it reproduces the full local spectral function, including Hubbard bands and quasiparticle peaks, and gives transport. DMET uses only as many bath orbitals as impurity orbitals, chosen to reproduce ground-state entanglement; it targets ground-state energies and density matrices efficiently, but its spectra are discrete. For ground-state properties (energies, order parameters, phase diagrams of the 2D Hubbard model) DMET is accurate and cheap; for spectral functions and finite-temperature transport DMFT is needed.
:::

## Plan your project: three levels of embedding

You will (1) check the COSMO screening model against Born for an ion in water and a dielectric of 2, (2) put a hydrogen molecule into the field of two point charges (electrostatic embedding) and measure its polarisation and stabilisation, and (3) run one-shot DMET for the infinite half-filled Hubbard chain with impurities of one, two and three sites, comparing the double occupancy with the exact Bethe-ansatz result.

**What to build.**

1. COSMO for a central unit charge (exercise 48.1) in a 3-bohr cavity.
2. H₂ (STO-3G, 1.4 bohr) between point charges $+0.5$ at $x = -4$ and $-0.5$ at $x = +5.4$ bohr: add $-\sum_Kq_K\langle\mu|1/|\mathbf r - \mathbf R_K||\nu\rangle$ to the core Hamiltonian (computed with `qt.sto3g_molecule` by adding ghost "atoms": the attraction integrals of a centre with nuclear charge 1 give $-\langle\mu|1/r_K|\nu\rangle$); compare the RHF energy and dipole with and without embedding, and with the bare-density (unpolarised) estimate.
3. DMET: a 240-site antiperiodic chain at half filling; bath orbitals (exercise 48.2); the embedding Hamiltonian with $U$ only on impurity sites and the chemical potential $-U/2$; full CI with `qt.fci`; the impurity double occupancy.
4. The Bethe-ansatz energy $E/L = -4\int_0^\infty\frac{J_0(\omega)J_1(\omega)}{\omega(1 + e^{\omega U/2})}d\omega$ (Lieb–Wu) and $\langle n_\uparrow n_\downarrow\rangle = \partial(E/L)/\partial U$.

**Plan before you code.** How large is the solvation energy of an ion compared with chemical bond energies? Why should polarisation lower the H₂ energy? How should DMET converge with impurity size?

**Milestones.** (1) COSMO vs Born. (2) Embedded H₂. (3) DMET double occupancies. (4) Comparison with the exact result.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

# ---------- 1. Continuum: COSMO vs Born ----------
def cosmo_sphere(Q, a, eps, N=400):
    k = np.arange(N) + 0.5; th = np.arccos(1 - 2 * k / N); ph = np.pi * (1 + 5 ** 0.5) * k
    r = a * np.c_[np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]
    S = 4 * np.pi * a * a / N
    D = np.linalg.norm(r[:, None] - r[None], axis=2); np.fill_diagonal(D, 1.0)
    A = 1 / D; np.fill_diagonal(A, 1.07 * np.sqrt(4 * np.pi / S))
    V = np.full(N, Q / a); q = -(eps - 1) / eps * np.linalg.solve(A, V)
    return 0.5 * q @ V
for eps in (2.0, 78.4):
    print(f"1. eps = {eps:5.1f}: COSMO {cosmo_sphere(1, 3.0, eps) * 27.2114:.3f} eV, Born {-(1 - 1 / eps) / 6 * 27.2114:.3f} eV")

# ---------- 2. Electrostatic embedding of H2 ----------
H2 = np.array([[0, 0, 0], [1.4, 0, 0.]])
charges = [(+0.5, np.array([-4.0, 0, 0])), (-0.5, np.array([5.4, 0, 0]))]
m = qt.sto3g_molecule(H2, [1, 1])
Vemb = np.zeros((2, 2))
for qK, RK in charges:                                   # attraction integrals of a unit "ghost nucleus" at R_K
    g = qt.sto3g_molecule(np.vstack([H2, RK]), [1, 1, 1])
    g0 = qt.sto3g_molecule(H2, [1, 1])
    unit = (g["H"][:2, :2] - g0["H"][:2, :2])            # = -<mu|1/|r - R_K||nu> (kinetic parts cancel)
    Vemb += qK * unit                                     # potential energy of an electron near charge q_K: -q_K/|r - R_K|
r0 = qt.rhf(m["S"], m["H"], m["eri"], 2)
r1 = qt.rhf(m["S"], m["H"] + Vemb, m["eri"], 2)
dipole = lambda P: -np.sum(P * m["dip"][0]) + H2[:, 0].sum()
E_unpol = r0["E_el"] + np.sum(r0["P"] * Vemb)            # frozen (unpolarised) density in the external field
print(f"2. H2: RHF energy shift in the field {(r1['E_el'] - r0['E_el']) * 27.2114:+.4f} eV (electronic),"
      f" frozen-density estimate {(E_unpol - r0['E_el']) * 27.2114:+.4f} eV, polarisation {(r1['E_el'] - E_unpol) * 27.2114 * 1000:+.2f} meV;"
      f" dipole {dipole(r0['P']):+.4f} -> {dipole(r1['P']):+.4f} a.u.")

# ---------- 3-4. DMET for the Hubbard chain vs Bethe ansatz ----------
def bessel(n, x, m=400):
    tau = (np.arange(m) + 0.5) * np.pi / m
    return np.mean(np.cos(n * tau[None, :] - np.outer(x, np.sin(tau))), axis=1)
w = np.linspace(1e-6, 60, 30001); J0, J1 = bessel(0, w), bessel(1, w)
E_BA = lambda U: -4 * np.trapezoid(J0 * J1 / (w * (1 + np.exp(w * U / 2))), w)
D_BA = lambda U, d=1e-4: (E_BA(U + d) - E_BA(U - d)) / (2 * d)

L = 240
h = -(np.eye(L, k=1) + np.eye(L, k=-1)); h[0, -1] = h[-1, 0] = 1.0
e, C = np.linalg.eigh(h); P = C[:, :L // 2] @ C[:, :L // 2].T

def dmet_double_occupancy(U, nimp):
    u, s, vt = np.linalg.svd(P[nimp:, :nimp], full_matrices=False)
    B = np.zeros((L, 2 * nimp)); B[:nimp, :nimp] = np.eye(nimp); B[nimp:, nimp:] = u
    hemb = B.T @ h @ B; hemb[np.arange(nimp), np.arange(nimp)] -= U / 2
    g = np.zeros((2 * nimp,) * 4)
    for i in range(nimp):
        g[i, i, i, i] = U
    E, v, dets = qt.fci(hemb, g, nimp, nimp)
    return np.mean([sum(v[k, 0] ** 2 * ((a >> i) & 1) * ((b >> i) & 1) for k, (a, b) in enumerate(dets)) for i in range(nimp)])

print("3. <n_up n_dn>:   U     HF     DMET(1)  DMET(2)  DMET(3)  exact (Bethe ansatz)")
for U in (2.0, 4.0, 8.0):
    print(f"               {U:4.1f}   0.250   " + "   ".join(f"{dmet_double_occupancy(U, n):.4f}" for n in (1, 2, 3)) + f"   {D_BA(U):.4f}")
```

**Continuum.** For a unit charge in a 3-bohr cavity the COSMO solvation energy is −2.27 eV in a dielectric of 2 and −4.48 eV in water, within 0.2 % of Born: ion solvation energies are as large as covalent bond energies.

**Electrostatic embedding.** Ghost centres with unit nuclear charge give the attraction integrals for a unit charge at each position; multiplying by the point charges builds the embedding potential in the core Hamiltonian. The charges sit symmetrically about the bond centre (4.7 bohr from it on each side, with opposite signs), so the unpolarised density feels no net potential: the entire electronic energy change, about −89 meV, is polarisation, and the field induces a dipole of 0.14 a.u. along the bond. With an asymmetric arrangement the frozen-density term would dominate and polarisation would be the smaller correction. Because the minimal basis has only $s$ functions, only polarisation along the bond is possible (Module 46).

**DMET.** The bath from the Schmidt decomposition makes the embedding problem tiny (2, 4 or 6 orbitals) for a 240-site chain. With a one-site impurity, DMET recovers part of the suppression of double occupancy relative to Hartree–Fock's 0.25; larger impurities converge towards the exact Bethe-ansatz value (0.1755, 0.1002 and 0.0366 at $U = 2, 4, 8$), but slowly: for $U = 4$ the double occupancy goes 0.159, 0.144, 0.134 for 1, 2, 3 sites. Correlations in the 1D chain are long-ranged (a Luttinger-liquid-like spin sector, Module 35), and one-shot DMET without a self-consistent correlation potential and with tiny impurities captures only the short-range part. Full DMET calculations use larger clusters, energy partitioning and correlation-potential fitting, and reach high accuracy for the 2D Hubbard model (Zheng and Chan, PRB 2016).
:::

## The research frontier

- **Embedding for surfaces and electrochemistry**: CCSD(T)-in-DFT and periodic DMET for adsorption and catalysis; constant-potential and explicit-electrolyte simulations of electrified interfaces and electrolyte-gated junctions.
- **Quantum embedding of correlated materials**: ab initio DMET and self-energy embedding for transition-metal oxides and cuprates, systematically improvable with cluster size; links with DMFT and RISB.
- **Machine-learned QM/MM**: ML potentials for the QM region and learned environment polarisation (Module 42), extending QM/MM sampling to nanoseconds.
- **Quantum computing for embedded problems**: small active spaces from embedding as targets for quantum algorithms.

**Read next.** Tomasi, Mennucci and Cammi, "Quantum mechanical continuum solvation models", *Chem. Rev.* 105, 2999 (2005). Senn and Thiel, "QM/MM methods for biomolecular systems", *Angew. Chem. Int. Ed.* 48, 1198 (2009). Knizia and Chan, "Density matrix embedding: a simple alternative to dynamical mean-field theory", *PRL* 109, 186404 (2012). Sun and Chan, "Quantum embedding theories", *Acc. Chem. Res.* 49, 2705 (2016).
