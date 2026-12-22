---
title: "Semi-Empirical Methods and Tight-Binding DFT: Hückel, PPP, NDDO, DFTB and xTB"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 7 h
summary: Fast electronic structure for thousands of atoms and millions of configurations. The zero-differential-overlap idea; Hückel and extended Hückel theory; the Pariser–Parr–Pople model for π electrons with Ohno interactions, its SCF and CIS; CNDO, INDO and NDDO and the AM1/PM3/PM6/PM7 parametrisations; density-functional tight binding (DFTB, SCC-DFTB, DFTB3) derived from a Taylor expansion of DFT; GFN-xTB; what parameters mean and where transferability fails; tight-binding Hamiltonians as the bridge to transport (Parts I–II) and to molecular junction design. Project - PPP-SCF plus CIS for linear polyenes from ethylene to decapentaene, compared with Hückel and with experimental excitation energies.
---

Ab initio methods scale as $N^3$ (DFT) to $N^7$ (CCSD(T)). Many tasks need far more: molecular dynamics of thousands of atoms for nanoseconds, conformer searches over millions of structures, screening thousands of molecules for junctions, quick tight-binding parameters for transport models. **Semi-empirical** methods keep the quantum-mechanical structure (orbitals, self-consistency, excitations) but replace expensive integrals by simple formulas with parameters fitted to experiment or to higher-level calculations. They are also the historical root of the tight-binding models used throughout this course.

## 49.1 Zero differential overlap and Hückel theory

The **zero-differential-overlap** (ZDO) approximation sets $\chi_\mu(\mathbf r)\chi_\nu(\mathbf r) = 0$ for $\mu\neq\nu$ in two-electron integrals, which removes all three- and four-centre integrals: $(\mu\nu|\lambda\sigma)\to\delta_{\mu\nu}\delta_{\lambda\sigma}\gamma_{\mu\lambda}$. In its simplest limit, with no interactions at all, it becomes **Hückel theory** (1931) for π electrons: one $p_z$ orbital per carbon, $H_{ii} = \alpha$, $H_{ij} = \beta$ for bonded neighbours. Hückel theory explains aromaticity ($4n + 2$ rule), bond orders, the alternation of charges in heteroatomic π systems, and, via its Green's function, quantum interference in molecular junctions (Module 29). **Extended Hückel** (Hoffmann, 1963) includes all valence orbitals with $H_{ij} = \frac{K}{2}S_{ij}(H_{ii} + H_{jj})$ (the Wolfsberg–Helmholz formula) and explicit overlaps; it is still used for qualitative orbital pictures and in transport codes (YAeHMOP, extended-Hückel NEGF).

:::exercise Hückel aromaticity
Write `annulene(N, beta=-1.0)` returning the Hückel orbital energies (in units of $|\beta|$, $\alpha = 0$) of a ring of $N$ carbons, and `resonance_energy(N)` returning the π energy of the closed-shell ring minus that of the open chain with the same number of atoms (both with $N$ electrons, doubly occupying the lowest levels; for degenerate open-shell HOMOs fill electrons one at a time). Show that $4n + 2$ rings (benzene) are stabilised and $4n$ rings (cyclobutadiene) have a zero HOMO–LUMO gap.

```python starter
import numpy as np

def annulene(N, beta=-1.0):
    return np.zeros(N)

def resonance_energy(N):
    return 0.0
```

```python solution
import numpy as np

def annulene(N, beta=-1.0):
    H = np.zeros((N, N))
    for i in range(N):
        H[i, (i + 1) % N] = H[(i + 1) % N, i] = beta
    return np.linalg.eigvalsh(H)

def pi_energy(levels, nel):
    occ = np.zeros(len(levels)); occ[:nel // 2] = 2
    if nel % 2:
        occ[nel // 2] = 1
    return float(np.sum(occ * np.sort(levels)))

def resonance_energy(N):
    chain = np.zeros((N, N))
    for i in range(N - 1):
        chain[i, i + 1] = chain[i + 1, i] = -1.0
    return pi_energy(annulene(N), N) - pi_energy(np.linalg.eigvalsh(chain), N)
```

```python tests
import numpy as np
e6 = annulene(6)
check(np.allclose(e6, [-2, -1, -1, 1, 1, 2]), "benzene levels alpha +- 2 beta, alpha +- beta (doubly degenerate)")
check(e6[3] - e6[2] > 1.9, "benzene: a large HOMO-LUMO gap (2|beta|)")
e4 = annulene(4)
check(abs(e4[2] - e4[1]) < 1e-12, "cyclobutadiene: degenerate half-filled HOMO, zero gap (antiaromatic in Hückel theory)")
check(resonance_energy(6) < -0.9 and resonance_energy(4) > -0.01, f"ring closure stabilises benzene by {-resonance_energy(6):.3f} |beta| and not cyclobutadiene ({resonance_energy(4):.3f})")
```

**Line by line.** The ring's levels are $\alpha + 2\beta\cos(2\pi k/N)$; for $N = 4n + 2$ the $N$ electrons exactly fill the lowest $2n + 1$ levels, ending with a filled degenerate pair, while for $N = 4n$ the last two electrons half-fill a degenerate pair. Comparing with the open chain (hexatriene, butadiene) isolates the effect of ring closure: about 1 $|\beta|$ (roughly 2 eV, or 20–36 kcal/mol depending on the value of β used) for benzene and nothing for cyclobutadiene, which in reality distorts to a rectangle (a Jahn–Teller/Peierls effect) to open a gap.
:::

## 49.2 The Pariser–Parr–Pople model

PPP (1953) adds electron–electron interactions to Hückel theory within ZDO:

$$\hat H = \sum_{\langle ij\rangle\sigma}\beta_{ij}c_{i\sigma}^\dagger c_{j\sigma} + \sum_iU\,n_{i\uparrow}n_{i\downarrow} + \frac12\sum_{i\neq j}\gamma_{ij}(n_i - Z_i)(n_j - Z_j),$$

with the Ohno interpolation $\gamma_{ij} = U/\sqrt{1 + (UR_{ij}/14.397)^2}$ (eV, Å), $U\approx11.1$ eV for carbon. It is a Hubbard model with long-range Coulomb interactions (Module 31's Anderson model and Module 32's Hubbard model are its cousins), solved by SCF, CIS, CI or DMRG. With CIS or better, PPP gives remarkably good π→π* excitation energies of conjugated molecules and was the first method to explain the dark $2A_g$ state of polyenes (Schulten and Karplus, 1972; Hudson and Kohler).

## 49.3 NDDO methods

**CNDO, INDO, NDDO** (Pople and coworkers, Dewar and coworkers) extend ZDO to all valence electrons with different levels of retained integrals. NDDO keeps all one- and two-centre integrals between orbitals on the same atom pair, with multipole expansions for the two-centre terms, and adds parametrised core–core repulsions. Parametrisations **MNDO, AM1, PM3, PM6, PM7** (Dewar, Stewart) are fitted to heats of formation, geometries, dipoles and ionisation energies of thousands of molecules; errors in heats of formation are about 4–8 kcal/mol, with failures for hydrogen bonds, dispersion and unusual bonding that corrections (PM6-D3H4) partly fix. Their cost is dominated by matrix diagonalisation: millions of SCF calculations per day on a workstation.

## 49.4 Density-functional tight binding and xTB

**DFTB** (Seifert, Porezag, Frauenheim, Elstner) derives tight binding from DFT by expanding the Kohn–Sham energy around a reference density $\rho_0$ made of neutral atomic densities:

$$E = \underbrace{\sum_i\langle\psi_i|\hat H^0|\psi_i\rangle}_{\text{DFTB1: band structure}} + \underbrace{\frac12\sum_{AB}\gamma_{AB}\Delta q_A\Delta q_B}_{\text{SCC (DFTB2)}} + \underbrace{\frac13\sum_A\Gamma_A\Delta q_A^3}_{\text{DFTB3}} + E_{rep},$$

with the Hamiltonian and overlap matrix elements tabulated from atomic DFT orbitals as functions of distance (Slater–Koster tables), $\gamma_{AB}$ interpolating between the atomic Hubbard $U$ (chemical hardness) and $1/R_{AB}$, and a pairwise repulsive potential fitted to DFT. **Self-consistent charges** (SCC) make charge transfer respond to electronegativity differences and to the Coulomb cost of charging. **GFN-xTB** (Grimme, Bannwarth, Ehlert) is a broadly parametrised extended-tight-binding method for nearly all elements, with multipole electrostatics and dispersion, designed for geometries, frequencies and non-covalent interactions (GFN = geometries, frequencies, non-covalent); combined with conformer search tools it is the workhorse for preparing structures of large molecules for higher-level calculations, including molecules in junctions. DFTB+NEGF codes (DFTB+, with Green's-function transport) bring these Hamiltonians to devices with tens of thousands of atoms.

:::exercise Self-consistent charges in a heteronuclear dimer
A dimer AB has on-site energies $\varepsilon_A = -0.5$, $\varepsilon_B = 0.5$ (eV units arbitrary), hopping $t = -1$, two electrons, and Hubbard parameters $U_A = U_B = U$ (with neutral reference charge 1 electron per site). SCC tight binding uses $H_{ii} = \varepsilon_i + U\Delta q_i$ with $\Delta q_i = n_i - 1$. Write `scc_dimer(U, tol=1e-12)` returning the charge transfer $\Delta q_A$ (electrons gained by A) at self-consistency. Show that $U = 0$ gives the plain tight-binding result $\Delta q_A = \Delta\varepsilon/\sqrt{\Delta\varepsilon^2 + 4t^2}$ and that a growing $U$ suppresses charge transfer.

```python starter
import numpy as np

def scc_dimer(U, tol=1e-12):
    return 0.0
```

```python solution
import numpy as np

def scc_dimer(U, tol=1e-12):
    eA, eB, t = -0.5, 0.5, -1.0
    def response(dq):                                   # charge A gains when its level sits at eA + U dq
        H = np.array([[eA + U * dq, t], [t, eB - U * dq]])
        w, V = np.linalg.eigh(H)
        return 2 * V[0, 0] ** 2 - 1                     # two electrons in the bonding orbital
    lo, hi = -1.0, 1.0                                  # response(dq) - dq decreases monotonically: bisect
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if response(mid) - mid > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
```

```python tests
import numpy as np
d0 = scc_dimer(0.0)
check(abs(d0 - 1 / np.sqrt(1 + 4)) < 1e-9, f"U = 0: tight-binding charge transfer {d0:.4f} = (eB - eA) / sqrt((eB - eA)^2 + 4 t^2)")
for U in (2.0, 10.0):
    d = scc_dimer(U)
    eff = 1.0 - 2 * U * d                                # effective splitting: A's level rises, B's falls
    check(abs(d - eff / np.sqrt(eff ** 2 + 4)) < 1e-8, f"U = {U}: self-consistent with the screened splitting (dq = {d:.4f})")
check(scc_dimer(10.0) < scc_dimer(2.0) < d0, "the charging energy suppresses charge transfer")
```

**Line by line.** Simple linear mixing oscillates and can even converge to the wrong sign at large $U$ (charge sloshing, the same instability that plagues SCF in metals), so the solution brackets the fixed point and bisects: the output charge decreases as the input charge grows, so the fixed point is unique. With two electrons in the bonding orbital, site A's occupation is $2|c_A|^2 = 1 + \Delta\varepsilon/\sqrt{\Delta\varepsilon^2 + 4t^2}$ for a level splitting $\Delta\varepsilon = \varepsilon_B - \varepsilon_A$. Charging A raises its level by $U\Delta q$ and lowers B's by the same, so the effective splitting becomes $\Delta\varepsilon_{eff} = \Delta\varepsilon - 2U\Delta q$, and the self-consistent solution satisfies $\Delta q = \Delta\varepsilon_{eff}/\sqrt{\Delta\varepsilon_{eff}^2 + 4t^2}$, which the test checks. For large $U$, $\Delta q\approx\Delta\varepsilon/(2U + 2|t|)$ shrinks. Self-consistency balances electronegativity against chemical hardness: the same physics as the charging term of Module 22's self-consistent junction and of DFT+U.
:::

:::quiz multi
Which statements are correct?
- [x] ZDO removes all three- and four-centre two-electron integrals
- [x] The PPP model is a Hubbard model with long-range Ohno interactions for π electrons
- [ ] DFTB Hamiltonian matrix elements are fitted to experimental heats of formation
- [x] Self-consistent charges in DFTB let charge transfer respond to the Coulomb cost of charging
> DFTB matrix elements come from DFT calculations on atomic orbitals (Slater–Koster tables); only the repulsive pair potential is fitted, usually to DFT reference data. NDDO methods (AM1, PM7) are the ones fitted to experimental heats of formation.
:::

## Challenge questions

1. **Why can Hückel theory reproduce trends in excitation energies but not their absolute values?** Compare Hückel gaps with PPP-CIS.

:::answer Answer
Hückel theory has no electron–electron interaction: its HOMO–LUMO gap is a pure kinetic (hopping) gap, $\approx4|\beta|\sin(\pi/(2N + 2))$ for a chain, which closes as $1/N$. Real π systems have interaction effects of two kinds: the HF gap opens strongly (adding the on-site and long-range Coulomb terms), and the excitonic electron–hole attraction (the CIS $-(ij|ab)$ term) lowers the optical gap again. Hückel's $\beta$ is effectively fitted to absorb both, so trends can look right with an empirical β, but the correct physics (and, e.g., the dark $2A_g$ state below $1B_u$, a correlation effect) requires PPP with CI.
:::

2. **Transferability.** Why do NDDO methods fail for systems far from their training set, such as transition states with unusual bonding?

:::answer Answer
Their parameters absorb missing physics (correlation, basis incompleteness, neglected integrals) in an average way for the molecules they were fitted to. For geometries or bonding situations that differ (stretched bonds at transition states, hypervalent species, metal clusters, dispersion-bound complexes), the error cancellation that the fit relied on no longer holds. DFTB and xTB are more transferable because their electronic part is derived from DFT, but their repulsive potentials and charge models still limit them; the rule is to validate on a few systems with higher-level methods before trusting large-scale results.
:::

3. **PPP and the Kondo effect?** Can a PPP-type model describe a radical molecule in a junction showing a Kondo resonance?

:::answer Answer
Yes, as a starting Hamiltonian. A neutral radical (odd number of π electrons) has a singly occupied orbital with a large charging energy $U$ from the Ohno interactions; coupled to electrodes, it is an Anderson impurity (Module 31). PPP gives the level position and $U$; the coupling $\Gamma$ comes from the electrode self-energy. Mean-field PPP alone cannot produce the Kondo resonance; the impurity must be solved with NRG, CT-QMC or similar. This "PPP + NRG" or "DFT + Anderson + NRG" strategy is used for radical and metal-complex junctions.
:::

## Plan your project: polyene excitations with PPP

You will build PPP Hamiltonians for linear all-trans polyenes with 2 to 10 carbons (bond lengths 1.35/1.46 Å, β = −2.6/−2.2 eV, U = 11.13 eV, Ohno γ), solve the restricted Hartree–Fock equations within ZDO, compute singlet CIS excitation energies, and compare the lowest bright singlet with Hückel gaps and with experiment (vertical 1¹Bᵤ energies: about 7.7, 5.9, 5.0, 4.4 and 4.0 eV).

**What to build.**

1. A zigzag geometry and the Ohno matrix $\gamma_{ij}$; the alternating hopping matrix.
2. PPP Fock matrix in ZDO: $F_{ii} = \sum_j\gamma_{ij}(P_{jj} - 1) + \ldots$, $F_{ij} = \beta_{ij} - \frac12\gamma_{ij}P_{ij}$; SCF with damping.
3. MO two-electron integrals $(pq|rs) = \sum_{kl}C_{kp}C_{kq}\gamma_{kl}C_{lr}C_{ls}$ and singlet CIS (Module 44).
4. Hückel gaps, PPP HF gaps and PPP-CIS excitations versus length.

**Plan before you code.** How should the gaps scale with chain length? Why is the HF gap so much larger than the optical gap? Which state does CIS miss?

**Milestones.** (1) Geometry and γ. (2) SCF. (3) CIS. (4) Comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def polyene(n, b_double=-2.6, b_single=-2.2, r_double=1.35, r_single=1.46, U=11.13):
    pos = [np.zeros(2)]; angles = (np.deg2rad(30), np.deg2rad(-30))
    for i in range(n - 1):
        r = r_double if i % 2 == 0 else r_single
        a = angles[i % 2]
        pos.append(pos[-1] + r * np.array([np.cos(a), np.sin(a)]))
    pos = np.array(pos); R = np.linalg.norm(pos[:, None] - pos[None], axis=2)
    h = np.zeros((n, n))
    for i in range(n - 1):
        h[i, i + 1] = h[i + 1, i] = b_double if i % 2 == 0 else b_single
    gamma = U / np.sqrt(1 + (U * R / 14.397) ** 2)            # Ohno interpolation (eV, Angstrom)
    return h, gamma

def ppp_scf(h, gamma, nel):
    n = len(h); P = np.eye(n) * nel / n
    for it in range(1000):
        F = h + np.diag(gamma @ np.diag(P) - gamma.sum(1)) - 0.5 * gamma * P   # Coulomb (minus core charges) and exchange
        e, C = np.linalg.eigh(F)
        Pn = 2 * C[:, :nel // 2] @ C[:, :nel // 2].T
        if np.max(abs(Pn - P)) < 1e-10:
            break
        P = 0.5 * (P + Pn)
    return e, C

def cis_singlets(e, C, gamma, nocc):
    n = len(e); pairs = [(i, a) for i in range(nocc) for a in range(nocc, n)]
    g = lambda p, q, r, s: (C[:, p] * C[:, q]) @ gamma @ (C[:, r] * C[:, s])       # ZDO MO integrals
    A = np.array([[(e[a] - e[i]) * (i == j and a == b) + 2 * g(i, a, j, b) - g(i, j, a, b) for j, b in pairs] for i, a in pairs])
    return np.linalg.eigvalsh(A)

expt = {2: 7.7, 4: 5.9, 6: 5.0, 8: 4.4, 10: 4.0}
print(" N   Huckel gap   PPP HF gap   PPP-CIS S1   experiment (1Bu)")
for n in (2, 4, 6, 8, 10):
    h, gamma = polyene(n)
    eh = np.linalg.eigvalsh(h)
    e, C = ppp_scf(h, gamma, n)
    w = cis_singlets(e, C, gamma, n // 2)
    print(f"{n:2d}   {eh[n // 2] - eh[n // 2 - 1]:8.2f}    {e[n // 2] - e[n // 2 - 1]:8.2f}    {w[0]:8.2f}       {expt[n]:4.1f}")
```

**Geometry and interactions.** The all-trans zigzag chain has alternating double and single bonds; the Ohno formula interpolates between $U$ at zero distance and the bare Coulomb $14.397/R$ eV at large distances, mimicking screening by σ electrons.

**SCF.** In ZDO the Coulomb term is diagonal, $\sum_j\gamma_{ij}(P_{jj} - 1)$, measuring the charge on each site against the neutral carbon core, and exchange is $-\frac12\gamma_{ij}P_{ij}$. Damped iteration converges in tens of steps.

**Results.** Hückel gaps (5.2 to 1.9 eV with these β) fall too fast and are too small; the PPP HF gaps (12.9 to 8.0 eV) are far too large, because HF orbital energies measure ionisation and attachment, not optical excitation. CIS restores the electron–hole attraction and gives 6.9, 5.5, 4.7, 4.2 and 3.8 eV, close to the experimental 1¹Bᵤ trend (7.7, 5.9, 5.0, 4.4, 4.0 eV) with errors of 0.2–0.8 eV, best for the longer chains. What CIS cannot give is the dark 2¹A_g state of double-excitation character, which lies below 1¹Bᵤ in octatetraene and longer polyenes and controls their fluorescence; PPP with configuration interaction including doubles (or DMRG) reproduces it.
:::

## The research frontier

- **Modern tight binding at scale**: GFN-FF and GFN2-xTB for systems of 10⁴–10⁶ atoms, quantum-chemistry-quality conformer ensembles, and DFTB+NEGF transport of large molecular and 2D-material devices.
- **Machine-learned semi-empirics**: ML-corrected NDDO and DFTB (Δ-learning, learned Slater–Koster parameters) approaching DFT or CCSD(T) accuracy at semi-empirical cost.
- **PPP and Hubbard models for nanographenes**: π-magnetism, edge states and spin chains in graphene nanoribbons and triangulenes, built atom by atom on surfaces and probed by STM.
- **Excited states of large chromophores**: semi-empirical TDDFT (sTDA, sTD-DFT) and xTB-based excited states for screening organic semiconductors and photoswitches.

**Read next.** Thiel, "Semiempirical quantum-chemical methods", *WIREs Comput. Mol. Sci.* 4, 145 (2014). Elstner and Seifert, "Density functional tight binding", *Phil. Trans. R. Soc. A* 372, 20120483 (2014). Bannwarth et al., "Extended tight-binding quantum chemistry methods", *WIREs Comput. Mol. Sci.* 11, e1493 (2021). Salem, *The Molecular Orbital Theory of Conjugated Systems* (Benjamin, 1966).
