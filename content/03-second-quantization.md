---
title: "Second Quantisation for Transport"
part: Part I · Foundations
focus: ★★★ Core
time: 8 h
summary: The language of many electrons. Fock space and occupation numbers; creation and annihilation operators and their anticommutation relations; one- and two-body operators; field operators and the change of basis; the tight-binding, Hubbard and Anderson Hamiltonians that run through this course; the Jordan–Wigner representation for computers; Slater determinants, the Hartree–Fock idea and Wick's theorem; and the current operator. Project - exact diagonalisation of the Hubbard ring with symmetry sectors, charge and spin gaps, and a comparison with the Bethe-ansatz energy.
---

A single electron is described by a wavefunction. Ten electrons need an antisymmetric function of ten coordinates; $10^{23}$ electrons in a wire, or an indefinite number of them exchanged with leads, need a better language. **Second quantisation** describes states by how many electrons occupy each single-particle orbital and writes Hamiltonians with operators that add and remove electrons. Antisymmetry is built into the algebra, the number of particles need not be fixed, and interacting Hamiltonians take a compact form. Every model in Parts II–VI of this course (tight-binding, Hubbard, Anderson, Holstein) is written this way.

## 3.1 Fock space and occupation numbers

Choose an orthonormal set of single-particle orbitals (spin included) $\{\phi_1, \phi_2, \ldots, \phi_M\}$. A many-fermion basis state is specified by occupation numbers $n_j\in\{0,1\}$:

$$|n_1n_2\cdots n_M\rangle,\qquad N = \sum_jn_j.$$

The space spanned by all of these for all $N$ is **Fock space**, of dimension $2^M$. The state with all $n_j = 0$ is the **vacuum** $|0\rangle$. Each basis state corresponds to a Slater determinant of the occupied orbitals, with a sign fixed by an ordering convention.

**Creation and annihilation operators.** $c_j^\dagger$ adds an electron to orbital $j$, $c_j$ removes one:

$$c_j^\dagger|\ldots n_j\ldots\rangle = (-1)^{\sum_{i<j}n_i}(1-n_j)\,|\ldots 1_j\ldots\rangle,\qquad c_j|\ldots n_j\ldots\rangle = (-1)^{\sum_{i<j}n_i}n_j\,|\ldots 0_j\ldots\rangle.$$

The sign counts the occupied orbitals to the left of $j$; it is how the antisymmetry of the wavefunction survives. These operators obey the **canonical anticommutation relations**

$$\{c_i, c_j^\dagger\} = \delta_{ij},\qquad \{c_i, c_j\} = \{c_i^\dagger, c_j^\dagger\} = 0,\qquad \{A,B\} = AB + BA.$$

In particular $(c_j^\dagger)^2 = 0$: the Pauli principle. The **number operator** $\hat n_j = c_j^\dagger c_j$ has eigenvalues 0 and 1, and $\hat N = \sum_j\hat n_j$ counts electrons.

:::quiz multi
Which of these follow from the anticommutation relations?
- [x] $c_j^\dagger c_j^\dagger = 0$
- [x] $\hat n_j^2 = \hat n_j$
- [x] $c_1^\dagger c_2^\dagger|0\rangle = -c_2^\dagger c_1^\dagger|0\rangle$
- [ ] $[c_i, c_j^\dagger] = \delta_{ij}$
> $\{c_j^\dagger, c_j^\dagger\} = 2(c_j^\dagger)^2 = 0$. $\hat n^2 = c^\dagger cc^\dagger c = c^\dagger(1 - c^\dagger c)c = c^\dagger c$. Swapping the order of two creation operators changes the sign: the two-electron state is antisymmetric. The *commutator* relation $[a, a^\dagger] = 1$ is for bosons.
:::

## 3.2 Operators in second quantisation

**One-body operators.** A single-particle operator $h$ (kinetic energy, potential, hopping) with matrix elements $h_{ij} = \langle\phi_i|h|\phi_j\rangle$ becomes

$$\hat H_1 = \sum_{ij}h_{ij}\,c_i^\dagger c_j.$$

It moves one electron from $j$ to $i$ with amplitude $h_{ij}$. A tight-binding chain is $\hat H = \sum_j\varepsilon_jc_j^\dagger c_j - t\sum_j(c_j^\dagger c_{j+1} + c_{j+1}^\dagger c_j)$.

**Two-body operators.** A pair interaction $v(\mathbf r, \mathbf r')$ becomes

$$\hat V = \frac12\sum_{ijkl}v_{ijkl}\,c_i^\dagger c_j^\dagger c_lc_k,\qquad v_{ijkl} = \int\!\!\int\phi_i^*(\mathbf r)\phi_j^*(\mathbf r')\,v(\mathbf r,\mathbf r')\,\phi_k(\mathbf r)\phi_l(\mathbf r')\,d\mathbf r\,d\mathbf r'.$$

Note the reversed order $c_lc_k$: the electron removed last is created first. (Quantum chemists use "chemists' notation" $(ik|jl) = v_{ijkl}$ for the same integral; Module 26.)

**Change of basis.** If $\psi_\alpha = \sum_jU_{j\alpha}\phi_j$ is another orthonormal basis, then $a_\alpha^\dagger = \sum_jU_{j\alpha}c_j^\dagger$. Diagonalising a quadratic Hamiltonian $\sum h_{ij}c_i^\dagger c_j$ is just diagonalising the matrix $h$: with $h = U\,\mathrm{diag}(\epsilon_\alpha)U^\dagger$, $\hat H = \sum_\alpha\epsilon_\alpha a_\alpha^\dagger a_\alpha$, and the many-body ground state with $N$ electrons is the Slater determinant filling the $N$ lowest $\epsilon_\alpha$.

**Field operators.** Expanding in position space, $\hat\psi^\dagger(\mathbf r) = \sum_j\phi_j^*(\mathbf r)c_j^\dagger$ creates an electron at $\mathbf r$, with $\{\hat\psi(\mathbf r), \hat\psi^\dagger(\mathbf r')\} = \delta(\mathbf r - \mathbf r')$. The density operator is $\hat\rho(\mathbf r) = \hat\psi^\dagger(\mathbf r)\hat\psi(\mathbf r)$.

:::quiz single
For a non-interacting Hamiltonian with $M$ orbitals, what is the cost of finding the exact $N$-electron ground state?
- [ ] $O(2^M)$, the size of Fock space
- [ ] $O\big(\binom MN^3\big)$, diagonalising the $N$-electron sector
- [x] $O(M^3)$, diagonalising the $M\times M$ matrix $h_{ij}$
- [ ] It cannot be found exactly
> A quadratic Hamiltonian is diagonalised by a single-particle basis change, and the ground state is a Slater determinant. This is why non-interacting transport (Landauer, NEGF with a static self-energy, DFT) is tractable for thousands of atoms, while interactions make the problem exponentially hard in general.
:::

## 3.3 The models of this course

With $\sigma\in\{\uparrow,\downarrow\}$ and $\hat n_{i\sigma} = c_{i\sigma}^\dagger c_{i\sigma}$:

**Tight-binding (non-interacting).**
$$\hat H = \sum_{i\sigma}\varepsilon_i\hat n_{i\sigma} - \sum_{\langle ij\rangle\sigma}t_{ij}\big(c_{i\sigma}^\dagger c_{j\sigma} + \text{h.c.}\big).$$

**Hubbard model** (Hubbard, Kanamori, Gutzwiller, 1963): electrons on a lattice repel only when they share a site.
$$\hat H = -t\sum_{\langle ij\rangle\sigma}\big(c_{i\sigma}^\dagger c_{j\sigma} + \text{h.c.}\big) + U\sum_i\hat n_{i\uparrow}\hat n_{i\downarrow} - \mu\sum_{i\sigma}\hat n_{i\sigma}.$$
At half filling and large $U/t$ it is a Mott insulator with antiferromagnetic correlations; doped in 2D it is the leading model for cuprate superconductivity. Modules 30–40 solve it with every method in the book.

**Anderson impurity model** (Anderson, 1961): one interacting level coupled to a sea of non-interacting conduction electrons.
$$\hat H = \sum_{k\sigma}\epsilon_kc_{k\sigma}^\dagger c_{k\sigma} + \sum_\sigma\varepsilon_d\hat n_{d\sigma} + U\hat n_{d\uparrow}\hat n_{d\downarrow} + \sum_{k\sigma}\big(V_kc_{k\sigma}^\dagger d_\sigma + \text{h.c.}\big).$$
It describes magnetic impurities in metals, quantum dots and molecules between leads (the Kondo effect, Module 31), and it is the auxiliary problem solved at every step of dynamical mean-field theory (Module 32).

**Electron–phonon (Holstein) model**: $\hat H = \hat H_{el} + \omega_0\sum_ib_i^\dagger b_i + g\sum_i\hat n_i(b_i + b_i^\dagger)$, with bosonic $b_i$ obeying $[b_i, b_j^\dagger] = \delta_{ij}$ (Module 24).

:::widget hubbarddimer
:::

## 3.4 Fermions on a computer: Jordan–Wigner

To diagonalise a small Hubbard cluster exactly we represent Fock space as $2^M$-dimensional vectors, one bit per orbital. The **Jordan–Wigner** construction gives matrices that satisfy the anticommutation relations:

$$c_j = Z\otimes\cdots\otimes Z\otimes\underbrace{\sigma^+}_{j}\otimes I\otimes\cdots\otimes I,\qquad \sigma^+ = \begin{pmatrix}0&1\\0&0\end{pmatrix},\ Z = \begin{pmatrix}1&0\\0&-1\end{pmatrix},$$

with basis $(|0\rangle, |1\rangle)$ = (empty, occupied) for each orbital. The string of $Z$'s produces exactly the sign $(-1)^{\sum_{i<j}n_i}$. The course library provides `qt.fock_ops(M)`.

:::exercise Build and test fermion operators
Write `annihilators(M)` returning the list of $M$ Jordan–Wigner matrices $c_j$ ($2^M\times2^M$, orbital 0 is the leftmost tensor factor). Then write `number_op(cs)` returning $\hat N = \sum_jc_j^\dagger c_j$.

```python starter
import numpy as np

def annihilators(M):
    return [np.eye(2 ** M) for _ in range(M)]

def number_op(cs):
    return np.zeros_like(cs[0])
```

```python solution
import numpy as np

def annihilators(M):
    sp = np.array([[0.0, 1.0], [0.0, 0.0]])   # removes an electron: |1> -> |0>
    Z = np.diag([1.0, -1.0])
    I = np.eye(2)
    ops = []
    for j in range(M):
        m = np.array([[1.0]])
        for k in range(M):
            m = np.kron(m, Z if k < j else (sp if k == j else I))
        ops.append(m)
    return ops

def number_op(cs):
    return sum(c.T @ c for c in cs)
```

```python tests
import numpy as np
cs = annihilators(3)
ok = True
for i in range(3):
    for j in range(3):
        ok &= np.allclose(cs[i] @ cs[j].T + cs[j].T @ cs[i], np.eye(8) * (i == j))
        ok &= np.allclose(cs[i] @ cs[j] + cs[j] @ cs[i], 0)
check(ok, "canonical anticommutation relations hold for all pairs")
N = number_op(cs)
check_close(np.diag(N), [bin(k).count("1") for k in range(8)], "the number operator counts the set bits")
vac = np.zeros(8); vac[0] = 1
s12 = cs[0].T @ cs[1].T @ vac
s21 = cs[1].T @ cs[0].T @ vac
check_close(s12, -s21, "c0^dag c1^dag |0> = - c1^dag c0^dag |0>")
check(np.allclose(cs[1].T @ cs[1].T, 0), "Pauli principle: (c^dag)^2 = 0")
```

**Line by line.** For orbital $j$ we build a Kronecker product with $Z$ on every orbital to its left, $\sigma^+$ (which maps occupied to empty) on orbital $j$, and the identity to its right. The matrices are real, so $c_j^\dagger$ is the transpose. With orbital 0 as the leftmost factor, the basis index $k$ in binary lists the occupations $n_0n_1n_2$, so $\hat N$ is diagonal with the bit counts. The $Z$ string makes operators on different orbitals *anti*commute: without it they would commute and describe hard-core bosons instead of fermions.
:::

## 3.5 The Hubbard dimer: the smallest strongly correlated system

Two sites, two electrons, $\hat H = -t\sum_\sigma(c_{1\sigma}^\dagger c_{2\sigma} + \text{h.c.}) + U\sum_i\hat n_{i\uparrow}\hat n_{i\downarrow}$. In the $S_z = 0$ sector the basis is $|\!\uparrow,\downarrow\rangle$, $|\!\downarrow,\uparrow\rangle$, $|\!\uparrow\downarrow,0\rangle$, $|0,\uparrow\downarrow\rangle$. The ground state is a singlet with energy

$$E_0 = \frac{U - \sqrt{U^2 + 16t^2}}{2}\ \xrightarrow{\ U\gg t\ }\ -\frac{4t^2}{U}.$$

At $U = 0$ it is the Slater determinant with both electrons in the bonding orbital (half covalent, half ionic). At large $U$ the ionic configurations are suppressed and the electrons localise, one per site, with an effective antiferromagnetic exchange $J = 4t^2/U$ between their spins (the singlet lies $J$ below the triplet, at energy 0). The dimer contains the essential physics of the Mott transition, of superexchange, and of why a single Slater determinant (Hartree–Fock) fails for stretched bonds such as dissociating H₂ (Module 26).

:::quiz single
In the Hubbard dimer at $U = 8t$, what is the singlet–triplet gap?
- [ ] $8t$
- [x] about $0.47t$
- [ ] $4t$
- [ ] 0: the spins are independent
> The triplet has energy 0 (hopping is blocked by Pauli for parallel spins, and no double occupancy). The singlet is at $(8 - \sqrt{64+16})t/2 = (8 - 8.944)t/2 = -0.472t$. The large-$U$ estimate $4t^2/U = 0.5t$ is already close. This superexchange scale $J = 4t^2/U$ sets the Néel temperature of Mott insulators like La₂CuO₄.
:::

:::exercise The Hubbard dimer exactly
Using `qt.fock_ops`, build the full Fock-space Hamiltonian of the Hubbard dimer (orbitals ordered 1↑, 1↓, 2↑, 2↓) with hopping $t$ and interaction $U$ and **no chemical potential**, restrict it to the subspace with exactly 2 electrons, and return its lowest eigenvalue from `dimer_ground_energy(t, U)`.

```python starter
import numpy as np
from qt import fock_ops

def dimer_ground_energy(t, U):
    return 0.0
```

```python solution
import numpy as np
from qt import fock_ops

def dimer_ground_energy(t, U):
    c = fock_ops(4)                          # 1up, 1dn, 2up, 2dn
    n = [ci.T @ ci for ci in c]
    H = -t * sum(c[a].T @ c[b] + c[b].T @ c[a] for a, b in [(0, 2), (1, 3)])
    H = H + U * (n[0] @ n[1] + n[2] @ n[3])
    N = np.real(np.diag(sum(n)))
    idx = np.where(np.isclose(N, 2))[0]      # the 6-dimensional two-electron sector
    return float(np.linalg.eigvalsh(H[np.ix_(idx, idx)])[0])
```

```python tests
import numpy as np
for U in (0.0, 2.0, 8.0):
    check_close(dimer_ground_energy(1.0, U), (U - np.sqrt(U * U + 16)) / 2, f"U = {U}: E0 = (U - sqrt(U^2+16t^2))/2", tol=1e-9)
check_close(dimer_ground_energy(0.5, 4.0), (4 - np.sqrt(16 + 4)) / 2, "scales with t", tol=1e-9)
check(dimer_ground_energy(1.0, 100.0) > -0.05, "large U: E0 -> -4t^2/U")
```

**Line by line.** Hopping connects the same spin on the two sites: orbitals (0, 2) for spin up and (1, 3) for spin down, each with its Hermitian conjugate. The interaction counts double occupancy on each site. The Hamiltonian conserves particle number, so it is block diagonal; selecting the basis states with $N = 2$ (bit count 2, six states) and diagonalising that block gives the two-electron ground state. Without restricting the sector, the lowest eigenvalue could belong to a different $N$, here three or four electrons, because there is no chemical potential to penalise adding electrons.
:::

## 3.6 Mean field, Slater determinants and Wick's theorem

Interacting Hamiltonians are rarely solvable. The simplest approximation, **Hartree–Fock**, replaces the two-body term by an effective one-body term chosen self-consistently. For the Hubbard interaction,

$$U\hat n_\uparrow\hat n_\downarrow\approx U\langle\hat n_\uparrow\rangle\hat n_\downarrow + U\hat n_\uparrow\langle\hat n_\downarrow\rangle - U\langle\hat n_\uparrow\rangle\langle\hat n_\downarrow\rangle,$$

which neglects the fluctuation term $U(\hat n_\uparrow - \langle\hat n_\uparrow\rangle)(\hat n_\downarrow - \langle\hat n_\downarrow\rangle)$. The ground state of the mean-field Hamiltonian is a Slater determinant. The justification for which averages to keep is **Wick's theorem**: in a Slater determinant (or any state of a quadratic Hamiltonian), expectation values of products of operators reduce to sums over products of two-point contractions, with a sign for each crossing. For example,

$$\langle c_i^\dagger c_j^\dagger c_lc_k\rangle = \langle c_i^\dagger c_k\rangle\langle c_j^\dagger c_l\rangle - \langle c_i^\dagger c_l\rangle\langle c_j^\dagger c_k\rangle,$$

the **Hartree** (direct) and **Fock** (exchange) terms. Wick's theorem is also the engine of diagrammatic perturbation theory (Modules 08–09 and 33): Feynman diagrams are a bookkeeping of contractions. Density functional theory (Module 17) keeps a Slater determinant of Kohn–Sham orbitals but replaces the Fock term with an exchange-correlation potential designed to give the exact density.

:::quiz multi
Which statements about Hartree–Fock for the Hubbard dimer at large $U$ are correct?
- [x] Restricted HF (same orbital for both spins) puts 50 % weight on doubly occupied configurations, giving energy close to $U/2$
- [x] Unrestricted HF lowers the energy by breaking spin symmetry (an up electron on site 1, a down electron on site 2)
- [ ] Unrestricted HF gives the exact singlet ground state
- [x] The exact ground state is a superposition of two Slater determinants with large weight
> With both electrons in the bonding orbital, the state is half ionic and pays $U/2$ on average. UHF localises the spins and gets energy $\approx -2t^2/U$ (missing half of the superexchange), but its state is not a spin eigenstate (half singlet, half triplet). The exact singlet is $(|\!\uparrow,\downarrow\rangle - |\!\downarrow,\uparrow\rangle)/\sqrt2$ plus small ionic admixtures: two determinants. This is the simplest example of **static correlation**, the domain of multireference methods (Module 28).
:::

## 3.7 The current operator

To compute currents we need an operator for them. For a tight-binding chain, the continuity equation for the number on site $j$ follows from the Heisenberg equation $\frac{d\hat n_j}{dt} = \frac{i}{\hbar}[\hat H, \hat n_j]$. Using $[c_a^\dagger c_b, \hat n_j] = c_a^\dagger c_b(\delta_{bj} - \delta_{aj})$,

$$\frac{d\hat n_j}{dt} = \hat I_{j-1\to j} - \hat I_{j\to j+1},\qquad \hat I_{j\to j+1} = \frac{it}{\hbar}\big(c_{j+1}^\dagger c_j - c_j^\dagger c_{j+1}\big)$$

(times $-e$ for the electric current). The expectation value $\langle c_{j+1}^\dagger c_j\rangle$ is an equal-time correlation function, which the NEGF formalism (Module 09) expresses through the lesser Green's function $G^<_{j,j+1}(t,t)$. The same construction applied to the bond between a lead and the device gives the Meir–Wingreen formula.

:::quiz single
For a single electron in the state $\psi_j = e^{ikj}/\sqrt N$ on a ring with $E = -2t\cos k$, what is $\langle\hat I_{j\to j+1}\rangle$?
- [x] $\frac{2t}{\hbar N}\sin k$: the group velocity (per lattice spacing) divided by the ring length
- [ ] 0, because the state is stationary
- [ ] $\frac{2t}{\hbar N}\cos k$
- [ ] $\frac{t}{\hbar}$ independently of $k$
> $\langle c_{j+1}^\dagger c_j\rangle = \psi_{j+1}^*\psi_j = e^{-ik}/N$ and $\langle c_j^\dagger c_{j+1}\rangle = e^{ik}/N$, so $\langle\hat I\rangle = \frac{it}{\hbar N}(e^{-ik} - e^{ik}) = \frac{2t}{\hbar N}\sin k$, which is $v/N$ with $v = \frac1\hbar\frac{dE}{dk} = \frac{2t}{\hbar}\sin k$. A stationary state can carry a steady current: stationarity means the density does not change, not that nothing flows.
:::

## Challenge questions

1. **Particle–hole transformation.** Show that $c_{j\sigma}\to(-1)^jc_{j\sigma}^\dagger$ maps the Hubbard model on a bipartite lattice at $\mu = U/2$ to itself. What does this imply about the filling?

:::answer Answer
Hopping: $c_i^\dagger c_j\to(-1)^{i+j}c_ic_j^\dagger = -(-1)^{i+j}c_j^\dagger c_i$; for nearest neighbours on a bipartite lattice $(-1)^{i+j} = -1$, so $c_i^\dagger c_j\to c_j^\dagger c_i$ and the hopping term (with its Hermitian conjugate) is invariant. $\hat n_\sigma\to1-\hat n_\sigma$, so $U\hat n_\uparrow\hat n_\downarrow - \frac U2(\hat n_\uparrow+\hat n_\downarrow)\to U(1-\hat n_\uparrow)(1-\hat n_\downarrow) - \frac U2(2 - \hat n_\uparrow - \hat n_\downarrow) = U\hat n_\uparrow\hat n_\downarrow - \frac U2(\hat n_\uparrow + \hat n_\downarrow)$: invariant. The transformation maps $N$ electrons to $2L - N$; since the Hamiltonian is invariant and the grand-canonical ensemble at $\mu = U/2$ is symmetric, $\langle n\rangle = 1$ at any temperature: half filling.
:::

2. **Counting.** How many basis states does the $N_\uparrow = N_\downarrow = 8$ sector of a 16-site Hubbard model have? Why does this make 16 sites about the limit of brute-force diagonalisation (and 20–24 with Lanczos and symmetries)?

:::answer Answer
$\binom{16}{8}^2 = 12870^2\approx1.66\times10^8$ states. A dense Hamiltonian would need $10^{17}$ entries, impossible; a sparse Lanczos calculation stores a few vectors of $1.66\times10^8$ doubles (1.3 GB each) and is feasible. Translation and spin symmetries reduce the sector by a factor of up to about $16\times8$. Each added pair of sites multiplies the dimension by roughly 16, so 20–24 sites is the practical frontier for exact diagonalisation, and larger systems need the approximate or stochastic methods of Parts V and VI.
:::

3. **Two-body operator check.** Show that $\frac12\sum_{ijkl}v_{ijkl}c_i^\dagger c_j^\dagger c_lc_k$ applied to the Hubbard on-site interaction ($v$ nonzero only for the same site, opposite spins) gives $U\hat n_\uparrow\hat n_\downarrow$.

:::answer Answer
On one site with orbitals $\uparrow,\downarrow$, a spin-independent contact interaction has $v_{ijkl} = U$ when $\{i,k\}$ have one spin and $\{j,l\}$ the other with $i = k$, $j = l$, i.e. $v_{\uparrow\downarrow\uparrow\downarrow} = v_{\downarrow\uparrow\downarrow\uparrow} = U$ (same-spin terms vanish by Pauli). Then $\frac12U(c_\uparrow^\dagger c_\downarrow^\dagger c_\downarrow c_\uparrow + c_\downarrow^\dagger c_\uparrow^\dagger c_\uparrow c_\downarrow)$. Each term equals $c_\uparrow^\dagger c_\uparrow c_\downarrow^\dagger c_\downarrow$ after two anticommutations (each pair swap gives a sign, and they cancel), so the sum is $U\hat n_\uparrow\hat n_\downarrow$.
:::

## Plan your project: the Hubbard ring by exact diagonalisation

You will build an exact-diagonalisation (ED) code for the Hubbard model on a ring that works in a fixed particle-number and spin sector, and use it to measure the charge gap and the spin gap, and to test against the exact Bethe-ansatz energy.

**What to build.**

1. A basis of the sector $(N_\uparrow, N_\downarrow)$ as pairs of bit strings, with a dictionary from state to index.
2. A sparse (or dense, for small $L$) Hamiltonian built by applying hopping to each bit string, with the correct fermionic sign, and adding $U$ times the number of doubly occupied sites.
3. Ground-state energies $E_0(N_\uparrow, N_\downarrow)$ for $L = 4, 6, 8, 10$ at half filling, the **charge gap** $\Delta_c = E_0(N+1) + E_0(N-1) - 2E_0(N)$ and the **spin gap** $\Delta_s = E_0(N_\uparrow+1, N_\downarrow-1) - E_0(N_\uparrow, N_\downarrow)$.
4. The energy per site versus $1/L$, compared with the Lieb–Wu result for $L\to\infty$:

$$\frac{E_0}{L} = -4t\int_0^\infty\frac{J_0(\omega)J_1(\omega)}{\omega\,\big(1 + e^{\omega U/2t}\big)}\,d\omega.$$

**Plan before you code.** How do you get the fermionic sign of a hop between sites $i$ and $j$ in one spin species? Which boundary conditions make the $L = 4n$ and $L = 4n+2$ rings closed-shell, and why does it matter? What do you expect for $\Delta_s$ as $L\to\infty$ in 1D?

**Milestones.** (1) Basis and indexing. (2) A Hamiltonian that matches `qt.hubbard_hamiltonian` for $L = 4$. (3) Gaps. (4) Finite-size extrapolation and Bethe ansatz.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from itertools import combinations
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh
from scipy.special import j0, j1
from scipy.integrate import quad

def states(L, n):
    """All L-bit integers with n set bits."""
    return [sum(1 << p for p in c) for c in combinations(range(L), n)]

def hop_sign(s, i, j):
    """Sign of c_i^dag c_j on bit string s: (-1)^(number of occupied sites strictly between i and j)."""
    lo, hi = min(i, j), max(i, j)
    mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
    return -1 if bin(s & mask).count("1") % 2 else 1

def hubbard_sector(L, nu, nd, t=1.0, U=4.0, twist=0.0):
    ups, dns = states(L, nu), states(L, nd)
    index = {(a, b): k for k, (a, b) in enumerate((a, b) for a in ups for b in dns)}
    dim = len(index)
    H = lil_matrix((dim, dim))
    bonds = [(i, (i + 1) % L) for i in range(L)]
    for (a, b), k in index.items():
        H[k, k] += U * bin(a & b).count("1")
        for spin in (0, 1):
            s = a if spin == 0 else b
            for i, j in bonds:
                for src, dst in ((i, j), (j, i)):
                    if (s >> src) & 1 and not (s >> dst) & 1:
                        s2 = s ^ (1 << src) ^ (1 << dst)
                        sign = hop_sign(s, dst, src)
                        # boundary hop: the electron passes all other electrons of its spin -> extra (-1)^(n-1) handled by sign;
                        # twist allows periodic (0) or antiperiodic (pi) boundary conditions
                        phase = np.cos(twist) if {src, dst} == {0, L - 1} and L > 2 else 1.0
                        new = (s2, b) if spin == 0 else (a, s2)
                        H[index[new], k] += -t * sign * phase
    return H.tocsr()

def E0(L, nu, nd, U, twist=0.0):
    if nu < 0 or nd < 0 or nu > L or nd > L:
        return np.inf
    H = hubbard_sector(L, nu, nd, U=U, twist=twist)
    if H.shape[0] < 400:
        return float(np.linalg.eigvalsh(H.toarray())[0])
    return float(eigsh(H, k=1, which="SA")[0][0])

def lieb_wu(U, t=1.0):
    f = lambda w: j0(w) * j1(w) / (w * (1 + np.exp(w * U / (2 * t))))
    return -4 * t * quad(f, 0, np.inf, limit=400)[0]

U = 4.0
print(f"Bethe ansatz E0/L at U = {U}: {lieb_wu(U):.5f}")
for L in (4, 6, 8, 10):
    n = L // 2
    tw = 0.0 if (n % 2 == 1) else np.pi                 # closed shell: periodic for odd n, antiperiodic for even n
    e0 = E0(L, n, n, U, tw)
    dc = E0(L, n + 1, n, U, tw) + E0(L, n - 1, n, U, tw) - 2 * e0     # adding/removing one up electron
    ds = E0(L, n + 1, n - 1, U, tw) - e0
    print(f"L = {L:2d}  E0/L = {e0 / L:.5f}  charge gap = {dc:.4f}  spin gap = {ds:.4f}")
```

**Basis.** For each spin species, states are $L$-bit integers with the right number of set bits; a basis state is a pair (up string, down string), and the dictionary turns a pair into a row index. The sector dimension is $\binom{L}{N_\uparrow}\binom{L}{N_\downarrow}$: 63 504 at $L = 10$ half filling, which a sparse solver handles in seconds.

**Fermionic sign.** With up electrons ordered before down electrons, a hop of an up electron only passes other up electrons. Moving an electron from site $j$ to site $i$ picks up $(-1)$ to the number of same-spin electrons strictly between them; the mask selects those bits. On the bond closing the ring (between sites $L-1$ and 0) the electron passes all the others, and the sign implements that automatically.

**Boundary conditions.** A twist (periodic $\theta = 0$, antiperiodic $\theta = \pi$) on the closing bond chooses which $k$ values are allowed. With $N_\sigma$ odd, periodic boundary conditions give a closed shell (a unique non-interacting ground state); with $N_\sigma$ even, antiperiodic ones do. Closed shells give smooth finite-size behaviour.

**Results.** The energy per site converges quickly towards the Lieb–Wu value ($-0.5737t$ at $U = 4t$). The **charge gap** stays finite as $L$ grows (about $1.29t$ in the thermodynamic limit at $U = 4t$, from the Lieb–Wu solution): the 1D Hubbard model is a Mott insulator for any $U > 0$ at half filling. The **spin gap** decreases roughly as $1/L$ towards zero: spin excitations are gapless spinons, as in the Heisenberg chain. This separation of charge and spin is the hallmark of 1D physics (Luttinger liquids, Module 35).
:::

## The research frontier

- **The 2D Hubbard model**: whether its ground state at moderate doping is superconducting or striped is still debated; DMRG, AFQMC, and DMFT-based methods now agree on stripes near 1/8 doping for the pure model (Simons Collaboration, *Science* 2017; Xu et al., *Science* 2024).
- **Quantum simulation**: cold fermionic atoms in optical lattices realise the Hubbard model directly, with single-site imaging of spin and charge correlations (Mazurenko et al., *Nature* 2017).
- **Fermions on quantum computers**: Jordan–Wigner strings make operators non-local; alternative encodings (Bravyi–Kitaev, compact encodings) trade locality for qubits.

**Read next.** Bruus and Flensberg, *Many-Body Quantum Theory in Condensed Matter Physics* (Oxford, 2004), Chapter 1. Coleman, *Introduction to Many-Body Physics* (Cambridge, 2015), Chapter 3. Fazekas, *Lecture Notes on Electron Correlation and Magnetism* (World Scientific, 1999). Essler et al., *The One-Dimensional Hubbard Model* (Cambridge, 2005).
