---
title: "Quantum Chemistry for Large Systems: Density Fitting, Cholesky, Local Correlation, F12"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 7 h
summary: How correlated quantum chemistry reaches hundreds of atoms. The four-index integral bottleneck and its low rank; resolution of the identity / density fitting with auxiliary basis sets; pivoted Cholesky decomposition of the ERI matrix; tensor hypercontraction; integral screening (Schwarz) and linear-scaling Fock builds (J-engine, chain of spheres, fast multipole); orbital localisation (Foster–Boys, Pipek–Mezey, intrinsic bond orbitals); the nearsightedness of correlation and the decay of pair energies; local MP2 and local coupled cluster (PAO, PNO, DLPNO-CCSD(T)); fragment methods; explicitly correlated F12 methods and the electron–electron cusp; basis-set extrapolation; what all this means for computing molecules in junctions and on surfaces. Project - local MP2 for a chain of H₂ molecules: Boys-localised orbitals, pair energies versus distance, truncation errors, and Cholesky-vector MP2.
---

The methods of Part III scale steeply: four-index integrals cost $N^4$ storage and the transformation to molecular orbitals $N^5$, MP2 is $N^5$, CCSD $N^6$, CCSD(T) $N^7$. Doubling a molecule multiplies the CCSD(T) cost by 128. Yet DLPNO-CCSD(T) calculations on proteins with a thousand atoms are now routine. The tricks that made this possible are all about **redundancy**: the integral tensor has low rank, and electron correlation is local. Both are physically intuitive, and both are exploited by every modern code.

## 52.1 The integral tensor is low rank

The electron-repulsion integrals $(\mu\nu|\lambda\sigma)$ form a symmetric positive semi-definite matrix $V_{(\mu\nu),(\lambda\sigma)}$ of size $N^2\times N^2$ (it is the Coulomb metric between orbital products). Its eigenvalues decay rapidly because products of Gaussians on nearby centres are nearly linearly dependent. Two ways to exploit this:

- **Resolution of the identity / density fitting** (RI, DF): expand each product in an auxiliary basis $\{P\}$, typically 3–4 times larger than the orbital basis, with coefficients fixed by minimising the Coulomb self-repulsion of the fitting error, $(\mu\nu|\lambda\sigma)\approx\sum_{PQ}(\mu\nu|P)[\mathbf J^{-1}]_{PQ}(Q|\lambda\sigma) = \sum_PB^P_{\mu\nu}B^P_{\lambda\sigma}$. Errors are about 50 μHa per atom in energies, mostly cancelling in energy differences. RI-MP2 is 10–100 times faster than conventional MP2.
- **Pivoted Cholesky decomposition** (Beebe and Linderberg, 1977; Aquilante, Pedersen, Lindh): build $V\approx LL^T$ column by column, always choosing the largest remaining diagonal element. The threshold $\tau$ bounds the error of every integral, and the number of vectors grows linearly with system size. It needs no pre-optimised auxiliary basis, and is the basis of MOLCAS/OpenMolcas.

**Tensor hypercontraction** (THC) goes further, $(\mu\nu|\lambda\sigma)\approx\sum_{PQ}X_\mu^PX_\nu^PZ^{PQ}X_\lambda^QX_\sigma^Q$, reducing MP2 and CC scaling by one or two powers and lowering the cost of quantum-computing algorithms for chemistry (Module 41's resource estimates rely on THC and double factorisation).

:::exercise Pivoted Cholesky decomposition
Write `pivoted_cholesky(V, tol)` returning a matrix `L` of shape `(k, N)` such that `L.T @ L` approximates the symmetric positive semi-definite matrix `V` with every element error below `tol` (stop when the largest remaining diagonal element is below `tol`). Test on a Gaussian-kernel matrix, whose spectrum decays as fast as that of the ERI matrix.

```python starter
import numpy as np

def pivoted_cholesky(V, tol):
    return np.zeros((0, V.shape[0]))
```

```python solution
import numpy as np

def pivoted_cholesky(V, tol):
    d = np.diag(V).astype(float).copy()                  # diagonal of the remaining (Schur-complement) matrix
    L = []
    while d.max() > tol:
        p = int(np.argmax(d))                            # pivot: the worst-described column
        l = V[:, p].astype(float).copy()
        for Lk in L:
            l -= Lk * Lk[p]                              # remove what earlier vectors already describe
        l /= np.sqrt(d[p])
        L.append(l)
        d -= l ** 2
    return np.array(L).reshape(-1, V.shape[0])
```

```python tests
import numpy as np
x = np.linspace(0, 6, 200)
V = np.exp(-(x[:, None] - x[None, :]) ** 2)
for tol in (1e-4, 1e-8):
    L = pivoted_cholesky(V, tol)
    err = np.max(abs(L.T @ L - V))
    check(err < tol * 1.0001, f"tol = {tol:g}: {L.shape[0]} vectors for a 200 x 200 matrix, max error {err:.1e}")
check(pivoted_cholesky(V, 1e-4).shape[0] < 30, "rank compression: far fewer vectors than rows")
check(pivoted_cholesky(V, 1e-8).shape[0] > pivoted_cholesky(V, 1e-4).shape[0], "a tighter threshold needs more vectors")
```

**Line by line.** The algorithm is ordinary Cholesky with full pivoting, stopped early. After each vector, the remaining diagonal $d$ is the diagonal of the residual $V - LL^T$; since the residual is positive semi-definite, every off-diagonal element is bounded by $\sqrt{d_id_j}$, so stopping at $\max d < \tau$ bounds every error by $\tau$. Only the pivot columns of $V$ are ever needed: for ERIs this means computing a few columns of integrals instead of the full tensor.
:::

## 52.2 Fast Fock builds

For Hartree–Fock and hybrid DFT, the bottleneck is the Fock matrix. **Schwarz screening**, $|(\mu\nu|\lambda\sigma)|\le\sqrt{(\mu\nu|\mu\nu)(\lambda\sigma|\lambda\sigma)}$, discards the vast majority of integrals in extended systems, because products of distant Gaussians vanish: the number of significant integrals grows as $N^2$. The Coulomb part is then made linear-scaling with the **fast multipole method** (CFMM) or density fitting with J-engines; exchange, which decays exponentially in insulators, with **LinK**, ONX or the seminumerical **chain-of-spheres** (COSX) approach. Combined with density-matrix purification instead of diagonalisation, HF and DFT become linear scaling for insulators, the same nearsightedness exploited by ONETEP, CONQUEST and SIESTA's order-N mode.

## 52.3 Localised orbitals

The occupied orbitals can be rotated by any unitary matrix without changing the determinant. Canonical orbitals are delocalised; **localised orbitals** make the locality of correlation explicit. **Foster–Boys** localisation maximises $\sum_i|\langle i|\mathbf r|i\rangle|^2$ (equivalently, minimises the total spatial spread); **Pipek–Mezey** maximises Mulliken or intrinsic-atomic-orbital charges on atoms and keeps σ and π separate; **Edmiston–Ruedenberg** maximises self-repulsion; **intrinsic bond orbitals** (Knizia) are a robust, basis-independent construction. All are optimised by successive 2×2 Jacobi rotations or by Newton methods. The result recovers the chemist's picture of bonds and lone pairs, and is the starting point of local correlation and of Wannier functions in solids (maximally localised Wannier functions are the periodic analogue of Boys orbitals, Module 9).

:::exercise Foster–Boys localisation
Write `boys_localize(C, dip, sweeps=100)` where `C` holds orbital coefficients (columns, orthonormal in a basis with identity overlap for this exercise) and `dip` is a list of position-operator matrices; return the rotated coefficients maximising $\sum_i\sum_\alpha\langle i|r_\alpha|i\rangle^2$, using Jacobi rotations. For a pair $(i, j)$ with $R^\alpha$ the 2×2 block of $r_\alpha$, the optimal angle is $\theta = \frac14\operatorname{atan2}(B, -A)$ with $A = \sum_\alpha[(R^\alpha_{ij})^2 - \frac14(R^\alpha_{ii} - R^\alpha_{jj})^2]$ and $B = \sum_\alpha R^\alpha_{ij}(R^\alpha_{ii} - R^\alpha_{jj})$, applied as $\phi_i\to\cos\theta\,\phi_i + \sin\theta\,\phi_j$, $\phi_j\to-\sin\theta\,\phi_i + \cos\theta\,\phi_j$.

```python starter
import numpy as np

def boys_localize(C, dip, sweeps=100):
    return C.copy()
```

```python solution
import numpy as np

def boys_localize(C, dip, sweeps=100):
    C = C.copy(); n = C.shape[1]
    for _ in range(sweeps):
        biggest = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                R = [C[:, [i, j]].T @ d @ C[:, [i, j]] for d in dip]
                A = sum(r[0, 1] ** 2 - 0.25 * (r[0, 0] - r[1, 1]) ** 2 for r in R)
                B = sum(r[0, 1] * (r[0, 0] - r[1, 1]) for r in R)
                if abs(A) + abs(B) < 1e-14:
                    continue
                th = 0.25 * np.arctan2(B, -A)
                biggest = max(biggest, abs(th))
                c, s = np.cos(th), np.sin(th)
                ci, cj = C[:, i].copy(), C[:, j].copy()
                C[:, i] = c * ci + s * cj
                C[:, j] = -s * ci + c * cj
        if biggest < 1e-10:
            break
    return C
```

```python tests
import numpy as np
sites = np.array([0.0, 1.0, 10.0, 11.0, 20.0, 21.0])            # three well-separated dimers
H = np.zeros((6, 6))
for a, b, t in ((0, 1, -1.0), (2, 3, -1.0), (4, 5, -1.0), (1, 2, -0.2), (3, 4, -0.2)):
    H[a, b] = H[b, a] = t
C = np.linalg.eigh(H)[1][:, :3]                                  # three delocalised bonding orbitals
X = np.diag(sites)
L = boys_localize(C, [X])
cent = np.sort([L[:, i] @ X @ L[:, i] for i in range(3)])
check(np.allclose(L.T @ L, np.eye(3)), "localised orbitals stay orthonormal")
check(np.allclose(L @ L.T, C @ C.T), "the occupied space (density matrix) is unchanged")
check(np.allclose(cent, [0.5, 10.5, 20.5], atol=0.05), f"one orbital per bond, centred at {np.round(cent, 3)}")
check(sum((L[:, i] @ X @ L[:, i]) ** 2 for i in range(3)) > sum((C[:, i] @ X @ C[:, i]) ** 2 for i in range(3)), "the Boys functional increased")
```

**Line by line.** Each 2×2 rotation is solved exactly, because the functional restricted to one pair is a sinusoid in $4\theta$; sweeping over pairs until no rotation exceeds $10^{-10}$ converges to a local maximum. Rotations within the occupied space leave the density matrix $CC^T$ unchanged, so the energy and every observable are untouched: localisation is pure bookkeeping, but bookkeeping that exposes locality. In a basis with non-trivial overlap (Gaussians), the same code works with $C$ orthonormal in the $S$ metric and the position matrices computed in the atomic-orbital basis, as in the project.
:::

## 52.4 Local correlation and DLPNO

Dynamic correlation between two electron pairs decays as $R^{-6}$ (dispersion) once the pairs no longer overlap: correlation is **nearsighted** (Kohn's term). In localised orbitals the MP2 energy splits into pair contributions $E = \sum_{ij}e_{ij}$, and distant pairs can be treated cheaply or neglected. Local methods restrict, for each pair, the virtual space to orbitals near $i$ and $j$:

- **Pulay–Saebø** local MP2 (1983–86) with projected atomic orbitals (PAOs) and pair domains; Werner and Schütz's local CCSD(T) in Molpro.
- **Pair natural orbitals** (PNOs; Edmiston–Krauss, Meyer, revived by Neese): diagonalise an approximate pair density for each pair and keep only virtuals with occupation above $T_{CutPNO}$ (about $10^{-7}$); typically 20–40 PNOs per pair suffice.
- **DLPNO-CCSD(T)** (Riplinger and Neese, 2013–16): domain-based PNOs, pre-screening of weak pairs by dipole-approximated MP2, and sparse-map infrastructure, reaching linear scaling with 99.9 % of the canonical correlation energy. Reaction energies agree with canonical CCSD(T) to about 1 kcal/mol.

**Fragment methods** (fragment molecular orbitals, many-body expansion, incremental scheme, cluster-in-molecule) achieve similar goals by solving overlapping pieces, and connect to the embedding of Module 48.

## 52.5 Explicit correlation and basis-set extrapolation

Correlation energies converge painfully slowly with the basis, as $(L_{max} + 1)^{-3}$ for the highest angular momentum $L_{max}$, because products of one-electron functions cannot describe the **electron–electron cusp** (Kato's condition: $\partial\Psi/\partial r_{12} = \frac12\Psi$ at $r_{12} = 0$). **F12 methods** add explicitly correlated pair functions $f(r_{12}) = -\frac1\gamma e^{-\gamma r_{12}}$ (a Slater geminal) to the wavefunction, with fixed cusp-satisfying amplitudes, and evaluate the many-electron integrals with RI in a complementary auxiliary basis. A triple-zeta CCSD(T)-F12 result is typically as good as a conventional quintuple-zeta one, for a fraction of the cost. The alternative is **two-point extrapolation**, $E_X = E_{CBS} + AX^{-3}$, from correlation-consistent basis sets cc-pVXZ.

:::quiz multi
Which statements are correct?
- [x] The ERI matrix is positive semi-definite, which makes a pivoted Cholesky decomposition possible
- [x] Rotating occupied orbitals among themselves leaves the Hartree–Fock energy unchanged
- [ ] Dispersion pair energies decay exponentially with distance
- [x] F12 methods accelerate basis convergence by building the electron–electron cusp into the wavefunction
> Dispersion pair energies decay as a power law, $R^{-6}$, not exponentially; exchange-type (overlap) contributions decay exponentially in insulators. That power law is why distant pairs are not simply discarded in DLPNO but treated with a cheap multipole estimate.
:::

## Challenge questions

1. **Why are local correlation methods so much harder for metals?**

:::answer Answer
Locality rests on a gap. In insulators the density matrix and Wannier functions decay exponentially, so localised orbitals are compact and pair domains are small. In metals the density matrix decays only as a power law (because of the sharp Fermi surface), localised orbitals have long tails, and MP2 itself diverges for the uniform electron gas. Methods for metals use finite temperature smearing, random-phase approximation resummations, or periodic coupled cluster with twist averaging instead.
:::

2. **What does a quantum chemistry calculation for a molecular junction need from this module?**

:::answer Answer
A molecule bonded to two metal clusters has hundreds of atoms. Getting reliable level alignment (the energies of frontier orbitals relative to the electrode Fermi level) needs more than DFT: GW (Module 34) or correlated wavefunction methods on the molecule plus embedding of the leads. Density fitting and local correlation make correlated calculations on the molecule and nearby metal atoms affordable, Schwarz screening and linear-scaling Fock builds handle the cluster, and embedding (Module 48) connects to the semi-infinite electrodes. The same toolkit underlies accurate adsorption energies of molecules on surfaces.
:::

3. **Can the error of DLPNO-CCSD(T) be controlled systematically?**

:::answer Answer
Yes, mostly: tightening $T_{CutPNO}$, the pair pre-screening threshold and the domain thresholds converges the result to canonical CCSD(T), and "TightPNO" settings recover 99.9 % of the correlation energy. Errors are larger for systems with delocalised electronic structure (long conjugated chains, small-gap systems) and for weak interactions dominated by many small pair contributions, where the PNO truncation error accumulates. Extrapolation in $T_{CutPNO}$ (complete PNO space limit) is now common practice for benchmark-quality numbers.
:::

## Plan your project: local MP2 in a chain of H₂ molecules

You will build a chain of eight H₂ molecules (bond 1.4 bohr, molecules 4 bohr apart, STO-3G), run RHF and canonical MP2, then localise the occupied orbitals with Foster–Boys and decompose the MP2 energy into pair energies $e_{IJ}$ between localised orbitals. You will plot (print) pair energies against the distance between orbital centroids, estimate the error from truncating pairs beyond a cutoff, and recompute MP2 with integrals from a pivoted Cholesky decomposition.

**What to build.**

1. Geometry, integrals (`sto3g_molecule`), RHF (`rhf`), MO integrals (`mo_eri`) and canonical MP2 amplitudes $T^{ab}_{ij} = (ia|jb)/(\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b)$.
2. Boys localisation of the occupied orbitals with the AO dipole integrals (overlap-aware).
3. Transformation of amplitudes and integrals to localised occupied orbitals; pair energies $e_{IJ} = \sum_{ab}T^{ab}_{IJ}[2(Ia|Jb) - (Ib|Ja)]$.
4. Truncation error versus cutoff; Cholesky ranks and Cholesky-MP2 error.

**Plan before you code.** Why must the pair energies still add up to the canonical MP2 energy? How fast should they decay with distance? What rank do you expect for the 256 × 256 ERI matrix?

**Milestones.** (1) RHF and MP2. (2) Localisation. (3) Pair energies. (4) Truncation. (5) Cholesky.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import sto3g_molecule, rhf, mo_eri

nmol = 8
xs = []
for m in range(nmol):
    xs += [4.0 * m, 4.0 * m + 1.4]                           # H2 units, 1.4 bohr bonds, 4 bohr apart
mol = sto3g_molecule(np.array([[x, 0.0, 0.0] for x in xs]), [1] * len(xs))
n = len(xs); no = n // 2
scf = rhf(mol["S"], mol["H"], mol["eri"], n)
eps, C = scf["eps"], scf["C"]
print(f"RHF energy {scf['E_el'] + mol['Enuc']:.6f} Ha (converged: {scf['converged']})")

mo = mo_eri(mol["eri"], C)
o, v = slice(0, no), slice(no, n)
g = mo[o, v, o, v]                                           # (ia|jb)
De = eps[o, None, None, None] - eps[None, v, None, None] + eps[None, None, o, None] - eps[None, None, None, v]
T = g / De
E_mp2 = np.einsum("iajb,iajb", T, 2 * g - g.transpose(0, 3, 2, 1))
print(f"canonical MP2 correlation energy {E_mp2:.6f} Ha")

def boys(C, dip, S, sweeps=200):                             # Jacobi sweeps; C orthonormal in the S metric
    C = C.copy(); m = C.shape[1]
    for _ in range(sweeps):
        biggest = 0.0
        for i in range(m):
            for j in range(i + 1, m):
                R = [C[:, [i, j]].T @ d @ C[:, [i, j]] for d in dip]
                A = sum(r[0, 1] ** 2 - 0.25 * (r[0, 0] - r[1, 1]) ** 2 for r in R)
                B = sum(r[0, 1] * (r[0, 0] - r[1, 1]) for r in R)
                if abs(A) + abs(B) < 1e-14:
                    continue
                th = 0.25 * np.arctan2(B, -A); biggest = max(biggest, abs(th))
                c, s = np.cos(th), np.sin(th); ci, cj = C[:, i].copy(), C[:, j].copy()
                C[:, i] = c * ci + s * cj; C[:, j] = -s * ci + c * cj
        if biggest < 1e-10:
            break
    return C

Cl = boys(C[:, o], mol["dip"], mol["S"])
U = C[:, o].T @ mol["S"] @ Cl                                # canonical -> localised rotation (orthogonal)
cent = np.array([Cl[:, i] @ mol["dip"][0] @ Cl[:, i] for i in range(no)])
print("localised orbital centroids (bohr):", np.round(np.sort(cent), 3))

TL = np.einsum("iajb,iI,jJ->IaJb", T, U, U)
gL = np.einsum("iajb,iI,jJ->IaJb", g, U, U)
e = np.einsum("iajb,iajb->ij", TL, 2 * gL - gL.transpose(0, 3, 2, 1))
print(f"sum of pair energies {e.sum():.6f} Ha")
dist = abs(cent[:, None] - cent[None, :])
for d in (0, 4, 8, 12, 16, 20):
    sel = abs(dist - d) < 0.5
    print(f"pairs {d:2d} bohr apart: {sel.sum():2d} ordered pairs, mean |e_IJ| = {abs(e[sel]).mean():.2e} Ha")
for cut in (0.5, 4.5, 8.5, 12.5):
    print(f"keep pairs closer than {cut:4.1f} bohr: error {(e[dist < cut].sum() - E_mp2) * 1000:8.4f} mHa")

def pivoted_cholesky(V, tol):
    d = np.diag(V).copy(); L = []
    while d.max() > tol:
        p = int(np.argmax(d)); l = V[:, p].copy()
        for Lk in L:
            l -= Lk * Lk[p]
        l /= np.sqrt(d[p]); L.append(l); d -= l ** 2
    return np.array(L)

V = mol["eri"].reshape(n * n, n * n)
for tol in (1e-4, 1e-6, 1e-8):
    L = pivoted_cholesky(V, tol)
    Bv = np.einsum("Ppq,pi,qa->Pia", L.reshape(-1, n, n), C[:, o], C[:, v])
    gC = np.einsum("Pia,Pjb->iajb", Bv, Bv)
    EC = np.einsum("iajb,iajb", gC / De, 2 * gC - gC.transpose(0, 3, 2, 1))
    print(f"Cholesky tol {tol:g}: {len(L)} vectors (of {n * n}), max integral error {abs(L.T @ L - V).max():.1e}, MP2 error {abs(EC - E_mp2):.1e} Ha")
```

**SCF and MP2.** The chain of 16 hydrogens is a well-gapped insulator (eight weakly interacting H₂ molecules); RHF gives −8.82715 Ha and canonical MP2 −0.10900 Ha of correlation energy.

**Localisation.** The Boys functional is evaluated with AO dipole matrices and coefficients orthonormal in the overlap metric, so the same 2×2 formula applies. The eight localised orbitals sit at 0.7, 4.7, …, 28.7 bohr: exactly one bonding orbital per H₂ unit, the chemist's picture, while the canonical orbitals were delocalised over the whole chain.

**Pair energies.** Because the transformation is orthogonal and acts on both occupied indices, $\sum_{IJ}e_{IJ}$ equals the canonical MP2 energy to machine precision. Each diagonal (intra-molecule) pair contributes about −12.7 mHa on average; pairs on neighbouring molecules 4 bohr apart about −0.47 mHa; then −0.052, −0.0061, −0.00085 mHa at 8, 12, 16 bohr, a decay of roughly an order of magnitude per 4 bohr.

**Truncation.** Keeping only diagonal pairs misses 7.3 mHa (the intermolecular correlation, about 7 % of the total, which is dispersion-like and binds the molecules); adding nearest neighbours reduces the error to 0.70 mHa; second neighbours to 0.07 mHa; third neighbours to 0.008 mHa. Since the number of pairs within a cutoff grows only linearly with chain length, this is the origin of linear scaling.

**Cholesky.** The 256 × 256 ERI matrix (136 unique orbital pairs) needs only 31 vectors for $10^{-4}$, 45 for $10^{-6}$ and 52 for $10^{-8}$; with 45 vectors every integral is accurate to $4\times10^{-8}$ and the MP2 energy to about $2\times10^{-9}$ Ha. In large molecules the number of vectors grows linearly with size, so storage drops from $N^4$ to $N^3$, and the MP2 cost from $N^5$ with a large prefactor to an $N^5$ step with a much smaller one (or lower with local schemes).
:::

## The research frontier

- **Local coupled cluster at scale**: DLPNO-CCSD(T) and LNO-CCSD(T) on systems with thousands of atoms, with error control approaching canonical benchmarks, and periodic local correlation for surfaces and molecular crystals.
- **Tensor factorisations**: THC, double factorisation and low-rank amplitudes in classical codes and as the compression behind quantum-algorithm resource estimates.
- **GPU-accelerated quantum chemistry**: density-fitted HF, DFT and MP2 on GPUs (for example GPU4PySCF, TeraChem, Quick) making correlated calculations interactive.
- **Machine-learned corrections**: Δ-learning from DFT to DLPNO-CCSD(T), and learned PNO truncation, for chemical accuracy at DFT cost.

**Read next.** Riplinger, Pinski, Becker, Valeev and Neese, "Sparse maps — a systematic infrastructure for reduced-scaling electronic structure methods. II. Linear scaling domain based pair natural orbital coupled cluster theory", *J. Chem. Phys.* 144, 024109 (2016). Aquilante et al., "Cholesky decomposition techniques in electronic structure theory", in *Linear-Scaling Techniques in Computational Chemistry and Physics* (Springer, 2011). Kong, Bischoff and Valeev, "Explicitly correlated R12/F12 methods for electronic structure", *Chem. Rev.* 112, 75 (2012). Helgaker, Jørgensen and Olsen, *Molecular Electronic-Structure Theory* (Wiley, 2000).
