---
title: "Molecular Symmetry and Group Theory: Point Groups, Characters, Selection Rules"
part: Part VIII · Advanced Quantum Chemistry
focus: ★★ Important
time: 6 h
summary: Symmetry as a computational and conceptual tool. Symmetry operations and point groups (Cn, Cnv, Dnh, Td, Oh, Ih) and how to find a molecule's group; matrix representations, irreducible representations and character tables; the great orthogonality theorem and the reduction formula; projection operators and symmetry-adapted linear combinations; block diagonalisation of Hamiltonians and why it saves orders of magnitude; term symbols and state labels; direct products and selection rules for dipole, Raman and vibronic transitions; Jahn–Teller distortions; descent in symmetry and correlation tables; abelian subgroups in practice (D2h in quantum chemistry codes); space groups, little groups and band labels as the bridge to solids and to symmetry-protected transport. Project - symmetry-adapted π orbitals of benzene, block-diagonalised Hückel, dipole selection rules, and descent from C6v to Cs for pyridine.
---

Every quantum chemistry output labels orbitals and states by symmetry ($a_{1g}$, $e_{1u}$, $^1B_{2u}$), every spectroscopist reads selection rules from character tables, and every efficient code uses symmetry to split one large matrix into several small ones. Group theory turns these from folklore into arithmetic. The same mathematics, extended from point groups to space groups, labels bands in solids, decides which tensor components of a conductivity are allowed (Modules 9 and 36), and underlies symmetry-protected topological phases.

## 50.1 Operations and point groups

A **symmetry operation** leaves the molecule indistinguishable: identity $E$, rotations $C_n$, reflections $\sigma$ (vertical $\sigma_v$, dihedral $\sigma_d$, horizontal $\sigma_h$), inversion $i$, improper rotations $S_n$. The operations of a molecule form a **point group**. Finding it follows a flowchart: linear molecules are $C_{\infty v}$ or $D_{\infty h}$; high-symmetry polyhedra are $T_d$, $O_h$ or $I_h$; otherwise find the principal axis $C_n$, then check for $n$ perpendicular $C_2$ axes ($D$ groups) and for $\sigma_h$, $\sigma_v$ planes. Examples: H₂O ($C_{2v}$), NH₃ ($C_{3v}$), CH₄ ($T_d$), benzene ($D_{6h}$), SF₆ ($O_h$), C₆₀ ($I_h$).

## 50.2 Representations and character tables

Acting on any set of functions (atomic orbitals, displacements, determinants), each operation $R$ becomes a matrix $\Gamma(R)$; the matrices multiply like the operations. A representation is **reducible** if a single change of basis block-diagonalises all matrices at once; the smallest blocks are **irreducible representations** (irreps). Their traces, the **characters** $\chi(R)$, depend only on the class of $R$ and are tabulated. The **great orthogonality theorem** gives

$$\sum_R\chi^{(i)}(R)^*\chi^{(j)}(R) = h\,\delta_{ij},\qquad n_i = \frac1h\sum_{\text{classes}}g_c\,\chi^{(i)}(c)^*\chi^{\Gamma}(c),$$

where $h$ is the group order, $g_c$ the class size, and $n_i$ the number of times irrep $i$ occurs in a representation $\Gamma$ (the **reduction formula**). For a set of equivalent atomic orbitals permuted by the operations, $\chi^\Gamma(R)$ is simply the number of orbitals left in place (times $\pm1$ if the orbital itself changes sign).

:::exercise The reduction formula
Write `reduce_rep(chi, table, sizes)` where `chi` is the list of characters of a representation by class, `table` a dict irrep → list of characters, and `sizes` the class sizes; return a dict irrep → multiplicity (integers). Apply it to the three H 1s orbitals of NH₃ in $C_{3v}$ (classes $E$, $2C_3$, $3\sigma_v$), and to the four C–H bonds of methane in $T_d$.

```python starter
def reduce_rep(chi, table, sizes):
    return {}
```

```python solution
def reduce_rep(chi, table, sizes):
    h = sum(sizes)                                       # group order
    out = {}
    for irrep, chars in table.items():
        n = sum(g * c * x for g, c, x in zip(sizes, chars, chi)) / h
        if abs(n - round(n)) > 1e-9:
            raise ValueError("not a representation of this group")
        out[irrep] = int(round(n))
    return out
```

```python tests
C3v = {"A1": [1, 1, 1], "A2": [1, 1, -1], "E": [2, -1, 0]}
r = reduce_rep([3, 0, 1], C3v, [1, 2, 3])
check(r == {"A1": 1, "A2": 0, "E": 1}, f"NH3 hydrogens: {r} = A1 + E")
Td = {"A1": [1, 1, 1, 1, 1], "A2": [1, 1, 1, -1, -1], "E": [2, -1, 2, 0, 0], "T1": [3, 0, -1, 1, -1], "T2": [3, 0, -1, -1, 1]}
r = reduce_rep([4, 1, 0, 0, 2], Td, [1, 8, 3, 6, 6])            # classes E, 8C3, 3C2, 6S4, 6sigma_d
check(r["A1"] == 1 and r["T2"] == 1 and sum(r.values()) == 2, f"CH4 bonds: {r} = A1 + T2 (one s-like and three p-like combinations)")
try:
    reduce_rep([2, 0, 1], C3v, [1, 2, 3]); bad = False
except ValueError:
    bad = True
check(bad, "characters that are not a representation are rejected")
```

**Line by line.** Characters for permuted orbitals count fixed atoms: the identity fixes all three hydrogens of NH₃, a $C_3$ fixes none, a $\sigma_v$ fixes one. The reduction gives $A_1 + E$: one totally symmetric combination and a degenerate pair, which is why NH₃'s photoelectron spectrum shows two N–H bonding bands, not three. For methane, the four bonds span $A_1 + T_2$; in a minimal basis these combine with carbon's $2s$ ($a_1$) and $2p$ ($t_2$), giving the famous two-band photoelectron spectrum that contradicts the naive picture of four equivalent localised bonds (both pictures are right: localised orbitals are a unitary rotation of delocalised ones, Module 52).
:::

## 50.3 Projection operators and block diagonalisation

The **projection operator** for irrep $i$ of dimension $d_i$,

$$\hat P^{(i)} = \frac{d_i}{h}\sum_R\chi^{(i)}(R)^*\hat R,$$

applied to any function, gives its component transforming as $i$ (or zero). Applied to atomic orbitals it produces **symmetry-adapted linear combinations** (SALCs). Because the Hamiltonian commutes with every symmetry operation, $\langle\phi^{(i)}|\hat H|\phi^{(j)}\rangle = 0$ for $i\neq j$: in the SALC basis $\hat H$ is block-diagonal. Since diagonalisation costs $N^3$, splitting into $k$ equal blocks saves a factor $k^2$; for correlated methods, symmetry restricts which excitations, integrals and determinants are non-zero, often saving more. Production codes (Molpro, CFOUR, PySCF, DALTON) use the largest **abelian** subgroup ($D_{2h}$ and its subgroups), whose irreps are all one-dimensional, because then every orbital has a single label and integrals vanish by simple sign rules.

:::exercise Projection operators
Write `salcs(ops, chars, dim)` where `ops` is a list of operator matrices (one per group element), `chars` the characters of an irrep for each element, `dim` the irrep dimension; return an orthonormal basis (columns) of the subspace transforming as that irrep, obtained from the projection operator. Test on NH₃'s hydrogens in $C_{3v}$ with permutation matrices.

```python starter
import numpy as np

def salcs(ops, chars, dim):
    return np.zeros((ops[0].shape[0], 0))
```

```python solution
import numpy as np

def salcs(ops, chars, dim):
    h = len(ops)
    P = dim / h * sum(c * O for c, O in zip(chars, ops))   # projector onto the irrep's subspace
    w, V = np.linalg.eigh((P + P.T) / 2)                    # a projector has eigenvalues 0 and 1
    return V[:, w > 0.5]
```

```python tests
import numpy as np
def perm(p):
    M = np.zeros((3, 3))
    for i, j in enumerate(p):
        M[j, i] = 1
    return M
ops = [perm([0, 1, 2]), perm([1, 2, 0]), perm([2, 0, 1]), perm([0, 2, 1]), perm([2, 1, 0]), perm([1, 0, 2])]
A1 = salcs(ops, [1, 1, 1, 1, 1, 1], 1)
E = salcs(ops, [2, -1, -1, 0, 0, 0], 2)
A2 = salcs(ops, [1, 1, 1, -1, -1, -1], 1)
check(A1.shape[1] == 1 and np.allclose(abs(A1[:, 0]), 1 / np.sqrt(3)), "A1 SALC = (s1 + s2 + s3)/sqrt(3)")
check(E.shape[1] == 2 and A2.shape[1] == 0, "the E pair spans the remaining two dimensions; no A2 combination exists")
H = np.full((3, 3), -0.3) + np.eye(3) * 0.3                 # any symmetric H commuting with the operations
B = np.hstack([A1, E])
Hb = B.T @ H @ B
check(abs(Hb[0, 1]) < 1e-12 and abs(Hb[0, 2]) < 1e-12, "the Hamiltonian has no matrix elements between A1 and E SALCs")
```

**Line by line.** The sum of operator matrices weighted by characters is (up to the prefactor) an orthogonal projector; its eigenvectors with eigenvalue 1 span the irrep's subspace. For the three hydrogens, the $A_1$ combination is the in-phase sum; the two $E$ combinations are any orthonormal pair orthogonal to it (for example $(2s_1 - s_2 - s_3)/\sqrt6$ and $(s_2 - s_3)/\sqrt2$). The final test is the whole point of symmetry: $A_1$ and $E$ functions do not mix under any Hamiltonian with the molecule's symmetry.
:::

## 50.4 Direct products, selection rules and Jahn–Teller

The character of a product of two representations is the product of characters. A matrix element $\langle\psi_a|\hat O|\psi_b\rangle$ can be non-zero only if $\Gamma_a\otimes\Gamma_O\otimes\Gamma_b$ contains the totally symmetric irrep. With $\hat O$ the dipole $(x, y, z)$ this gives **electric-dipole selection rules**; with quadratic functions ($x^2$, $xy$, …) **Raman** rules; in centrosymmetric molecules the two are mutually exclusive (the rule of mutual exclusion). Forbidden transitions can borrow intensity through vibrations that break symmetry (**Herzberg–Teller** coupling), which is why benzene's lowest band, $^1B_{2u}$ at 4.9 eV, is weak but visible. The **Jahn–Teller theorem** states that a non-linear molecule in an orbitally degenerate state distorts to lift the degeneracy (Cu²⁺ in octahedra, cyclobutadiene, the C₆₀ anion); in solids the cooperative version drives orbital ordering in manganites. State labels for many-electron states follow from direct products of occupied orbitals: $(e_{1g})^3(e_{2u})^1$ in benzene gives $B_{1u} + B_{2u} + E_{1u}$.

## 50.5 From point groups to space groups

A crystal's symmetry is a **space group** (point operations combined with translations, including screw axes and glide planes). At each $\mathbf k$ only operations leaving $\mathbf k$ invariant (the **little group**) label the Bloch states, which is how band structures get labels such as $\Gamma_5^+$ or $K_6$, why bands stick together at zone boundaries in non-symmorphic crystals, and how symmetry indicators diagnose topology. Magnetic (Shubnikov) groups, which add time reversal combined with spatial operations, determine which components of the anomalous Hall, spin Hall and Edelstein tensors survive: the same reduction logic, applied to tensors instead of orbitals (Neumann's principle).

:::quiz multi
Which statements are correct?
- [x] The Hamiltonian has no matrix elements between functions of different irreps
- [x] A transition is dipole-allowed only if the product of the two states' irreps and that of x, y or z contains the totally symmetric irrep
- [ ] Group theory gives the energies of molecular orbitals
- [x] Quantum chemistry codes usually exploit only the largest abelian subgroup
> Symmetry tells you which matrix elements vanish and how levels are degenerate, not the numerical energies; those still require diagonalising each block. Abelian subgroups are used because all their irreps are one-dimensional, which keeps integral and orbital bookkeeping simple.
:::

## Challenge questions

1. **Why does the $T_d$ analysis of methane give two ionisation bands, when chemistry draws four identical C–H bonds?**

:::answer Answer
The canonical (delocalised) molecular orbitals are eigenfunctions of the Fock operator and therefore of the symmetry operations: one $a_1$ and three degenerate $t_2$ orbitals with different energies, measured by photoelectron spectroscopy (about 23 and 14 eV). The four equivalent localised bonds are a unitary rotation of the same occupied space; they give the same total wavefunction and energy but are not eigenfunctions of the Fock operator, so they have no single orbital energy. Both descriptions are valid; spectroscopy (removing one electron) probes the canonical one, chemistry (local bonds) the localised one.
:::

2. **Symmetry breaking in a calculation.** An unrestricted calculation of stretched H₂ gives orbitals that do not transform as irreps of $D_{\infty h}$. Is this an error?

:::answer Answer
No; it is the symmetry dilemma of approximate methods. The exact wavefunction has the full symmetry, but a single determinant may lower its energy by breaking spin or spatial symmetry (the UHF solution localises one electron per atom). The broken-symmetry determinant is a better energy but a worse wavefunction (spin contamination, wrong state labels). Fixes are symmetry projection or multireference methods (Module 15), or methods that restore symmetry after the fact.
:::

3. **Transport.** A molecular junction has a mirror plane through both electrodes. How can symmetry make the transmission through some orbitals exactly zero?

:::answer Answer
If the electrode coupling orbitals (the contact atoms' states) are even under the mirror and a molecular orbital is odd, the coupling matrix elements between that orbital and the leads vanish, so the orbital cannot carry current regardless of its energy. More generally, in the Green's-function expression $T = \mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger]$ the problem splits into independent symmetry channels; a channel with zero coupling contributes nothing. This is one route to the quantum-interference effects of Module 29, and the basis of symmetry-based spin filtering in magnetic tunnel junctions (the $\Delta_1$ band of Fe/MgO/Fe).
:::

## Plan your project: the π system of benzene by symmetry

You will build the six-element rotation group and six reflections of benzene's π system as permutation matrices ($C_{6v}$ acting on the six $p_z$ orbitals), reduce the representation, construct SALCs with projection operators, block-diagonalise the Hückel Hamiltonian, check dipole selection rules between the HOMO and LUMO irreps, and follow the descent in symmetry to pyridine.

**What to build.**

1. The 12 operations as permutation matrices and their class labels; the $C_{6v}$ character table.
2. Characters of the $p_z$ representation and its reduction.
3. SALCs for each irrep and the Hückel blocks.
4. Dipole matrix elements $\langle\phi_i|x|\phi_j\rangle$ between irreps.
5. Pyridine: a heteroatom at site 0 ($h = 0.5$ in Hückel units) reduces the symmetry to the mirror through it; reclassify.

**Plan before you code.** Which irreps should appear? How many independent blocks, and of what sizes? Which degeneracies should pyridine lift?

**Milestones.** (1) Operations. (2) Reduction. (3) SALCs and blocks. (4) Selection rules. (5) Descent.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

N = 6
def perm(f):
    M = np.zeros((N, N))
    for i in range(N):
        M[f(i), i] = 1
    return M

ops, classes = [], []
for k in range(6):                                             # rotations by k * 60 degrees
    ops.append(perm(lambda i, k=k: (i + k) % N))
    classes.append({0: "E", 1: "C6", 5: "C6", 2: "C3", 4: "C3", 3: "C2"}[k])
for k in range(6):                                             # reflections i -> k - i
    ops.append(perm(lambda i, k=k: (k - i) % N))
    classes.append("sv" if k % 2 == 0 else "sd")               # even k: the plane passes through two atoms

names = ["E", "C6", "C3", "C2", "sv", "sd"]; sizes = [1, 2, 2, 1, 3, 3]
table = {"A1": [1, 1, 1, 1, 1, 1], "A2": [1, 1, 1, 1, -1, -1], "B1": [1, -1, 1, -1, 1, -1],
         "B2": [1, -1, 1, -1, -1, 1], "E1": [2, 1, -1, -2, 0, 0], "E2": [2, -1, -1, 2, 0, 0]}

chi = [int(np.trace(ops[classes.index(c)])) for c in names]
print("characters of the pz representation:", chi)
mult = {ir: round(sum(g * a * b for g, a, b in zip(sizes, chi, t)) / 12) for ir, t in table.items()}
print("reduction:", mult)

H = np.zeros((N, N))
for i in range(N):
    H[i, (i + 1) % N] = H[(i + 1) % N, i] = -1.0                 # Hückel, energies in units of |beta|

basis = {}
for ir, t in table.items():
    P = t[0] / 12 * sum(t[names.index(c)] * O for O, c in zip(ops, classes))
    w, V = np.linalg.eigh(P)
    B = V[:, w > 0.5]
    if B.shape[1]:
        basis[ir] = B
        print(f"{ir}: {B.shape[1]} SALC(s), Hückel block eigenvalues {np.round(np.linalg.eigvalsh(B.T @ H @ B), 3)}")

ang = np.arange(N) * np.pi / 3
X = np.diag(np.cos(ang)); Y = np.diag(np.sin(ang))            # dipole operators on a unit-radius ring
for a in basis:
    for b in basis:
        if a < b:
            m = max(abs(basis[a].T @ X @ basis[b]).max(), abs(basis[a].T @ Y @ basis[b]).max())
            if m > 1e-10:
                print(f"in-plane dipole couples {a} and {b}: {m:.3f}")

Hp = H.copy(); Hp[0, 0] = -0.5                                 # nitrogen at site 0
Cs = [ops[0], ops[6]]                                          # identity and the mirror through atom 0
print("pyridine levels:", np.round(np.linalg.eigvalsh(Hp), 4))
for ir, t in {"A'": [1, 1], "A''": [1, -1]}.items():
    P = sum(c * O for c, O in zip(t, Cs)) / 2
    w, V = np.linalg.eigh(P); B = V[:, w > 0.5]
    print(f"{ir}: {B.shape[1]} functions, levels {np.round(np.linalg.eigvalsh(B.T @ Hp @ B), 4)}")
```

**Operations.** Rotations shift site labels; reflections $i\to k - i$ fix two atoms when $k$ is even (planes through atoms, $\sigma_v$) and none when $k$ is odd (planes through bonds, $\sigma_d$). The $p_z$ orbitals are even under these vertical planes, so they transform exactly as the site permutations.

**Reduction.** The characters are 6, 0, 0, 0, 2, 0 for $E$, $C_6$, $C_3$, $C_2$, $\sigma_v$, $\sigma_d$, giving $A_1 + B_1 + E_1 + E_2$: six functions in four irreps (in the full $D_{6h}$ these are $a_{2u}$, $b_{2g}$, $e_{1g}$, $e_{2u}$).

**Blocks.** Each one-dimensional irrep gives a $1\times1$ block, so its energy is read off without diagonalising: $A_1$ at $\alpha + 2\beta$ (the all-bonding orbital, $-2$ in these units) and $B_1$ at $\alpha - 2\beta$ ($+2$). Each two-dimensional irrep gives a $2\times2$ block proportional to the identity: $E_1$ at $-1$ (the degenerate HOMO pair) and $E_2$ at $+1$ (the LUMO pair). No matrix larger than 2×2 was diagonalised.

**Selection rules.** The in-plane dipole couples $A_1$ with $E_1$ (0.707), $B_1$ with $E_2$ (0.707) and $E_1$ with $E_2$ (0.5), and nothing else, because $(x, y)$ transform as $E_1$: the triple products $A_1\otimes E_1\otimes E_1$, $B_1\otimes E_1\otimes E_2$ and $E_1\otimes E_1\otimes E_2$ contain $A_1$, while for example $A_1\otimes E_1\otimes E_2$ and $A_1\otimes E_1\otimes B_1$ do not. The HOMO→LUMO ($e_1\to e_2$) single excitations span $B_1 + B_2 + E_1$; only the $E_1$ (in $D_{6h}$, $^1E_{1u}$) combination is dipole-allowed. This is the strong 6.9 eV absorption of benzene, while $^1B_{2u}$ (4.9 eV) and $^1B_{1u}$ (6.2 eV) are formally forbidden and appear weakly through vibronic coupling.

**Descent to pyridine.** Making site 0 more electronegative leaves only the identity and the mirror through atoms 0 and 3. The six functions become 4 $A'$ + 2 $A''$; each $E$ pair splits into one $A'$ and one $A''$ (the correlation $E\to A' + A''$). The $A''$ functions have a node at the nitrogen and keep their benzene energies exactly ($-1$ and $+1$), while the $A'$ levels shift ($-2.107$, $-1.167$, $0.841$, $1.934$). This "node through the heteroatom" rule is why aza-substitution splits benzene's degenerate orbitals the way it does, and it reappears in the design of junctions where a substituent placed on a nodal site leaves a transport channel untouched.
:::

## The research frontier

- **Symmetry in solids and topology**: topological quantum chemistry and symmetry indicators classify band topology from irreps at high-symmetry points; catalogues of materials have been built this way.
- **Magnetic symmetry and altermagnets**: spin groups, which treat spin and spatial rotations separately, explain spin-split bands without net magnetisation and decide which spin-transport tensors survive.
- **Symmetry-adapted machine learning**: equivariant neural networks (e3nn, MACE, NequIP) build rotation and permutation symmetry into interatomic potentials and Hamiltonian predictions.
- **Point-group symmetry in tensor networks and quantum computing**: symmetry-adapted DMRG and symmetry-preserving quantum circuits reduce resource counts for molecular simulation.

**Read next.** Cotton, *Chemical Applications of Group Theory* (Wiley, 3rd ed. 1990). Dresselhaus, Dresselhaus and Jorio, *Group Theory: Application to the Physics of Condensed Matter* (Springer, 2008). Bradlyn et al., "Topological quantum chemistry", *Nature* 547, 298 (2017). Šmejkal, Sinova and Jungwirth, "Emerging research landscape of altermagnetism", *Phys. Rev. X* 12, 040501 (2022).
