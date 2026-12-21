---
title: "The Many-Electron Problem"
part: Part III · Density Functional Theory
focus: ★★★ Core
time: 7 h
summary: Why electronic structure is hard and what we do about it. The Born–Oppenheimer approximation; the electronic Hamiltonian and atomic units; the variational principle; Hartree and Hartree–Fock theory, Koopmans' theorem and their failures in metals; the homogeneous electron gas, the density parameter r_s and the energy scales of kinetic, exchange and correlation energy; Thomas–Fermi theory and screening; the definition of the correlation energy; and the exponential wall that motivates density functional theory. Project - a two-electron model atom solved exactly on a grid and with Hartree–Fock, to measure the correlation energy that DFT must capture.
---

To compute the transmission of a real molecule or interface (Module 22), the band structure of a real metal (Module 20) or the parameters of a Hubbard model (Module 23), we need the electronic structure of real materials. The Hamiltonian is known exactly: electrons and nuclei interacting through Coulomb forces. Solving it is not. This module sets up the many-electron problem, introduces the mean-field approximations that came first, and quantifies what they miss, which is what density functional theory (Modules 17–20) and the correlated methods of Parts IV–VI are designed to recover.

## 16.1 The electronic Hamiltonian

Nuclei are thousands of times heavier than electrons, so on the electrons' time scale they are almost static. The **Born–Oppenheimer approximation** separates the problem: for fixed nuclear positions $\{\mathbf R_I\}$, solve for the electrons; the electronic energy $E_0(\{\mathbf R_I\})$ is then the potential energy surface on which the nuclei move (giving structures, phonons and molecular dynamics). In **atomic units** ($\hbar = m_e = e = 4\pi\varepsilon_0 = 1$; energy in hartree, 1 Ha = 27.211 eV; length in bohr, $a_0 = 0.529$ Å):

$$\hat H = -\frac12\sum_i\nabla_i^2 - \sum_{i,I}\frac{Z_I}{|\mathbf r_i - \mathbf R_I|} + \frac12\sum_{i\neq j}\frac{1}{|\mathbf r_i - \mathbf r_j|} + E_{NN} = \hat T + \hat V_{ext} + \hat V_{ee} + E_{NN}.$$

Everything about a material's electronic properties is in the ground state $\Psi(\mathbf r_1\sigma_1, \ldots, \mathbf r_N\sigma_N)$ of this Hamiltonian, and much of its excited-state physics in its spectrum. The problem: $\Psi$ is a function of $3N$ variables. Storing it on a grid of only 10 points per coordinate needs $10^{3N}$ numbers: $10^{30}$ for ten electrons. This **exponential wall** (Kohn's term) is why we need approximations that never write down $\Psi$.

:::quiz single
What does the Born–Oppenheimer approximation neglect?
- [ ] The electron–electron repulsion
- [x] The coupling of electronic states through the motion of the nuclei (non-adiabatic effects)
- [ ] The kinetic energy of the electrons
- [ ] Spin–orbit coupling
> Electrons are assumed to follow the nuclei adiabatically, staying in an eigenstate of the instantaneous Hamiltonian. Non-adiabatic couplings matter when electronic states come close (conical intersections in photochemistry) and for electron–phonon coupling in metals, which Module 24 treats perturbatively.
:::

## 16.2 The variational principle and Hartree–Fock

The ground-state energy is the minimum of $\langle\Psi|\hat H|\Psi\rangle$ over normalised antisymmetric $\Psi$. Restricting $\Psi$ to a single **Slater determinant** of orbitals $\phi_i$ and minimising gives the **Hartree–Fock** equations:

$$\Big[-\frac12\nabla^2 + v_{ext}(\mathbf r) + v_H(\mathbf r)\Big]\phi_i(\mathbf r) - \sum_j\int\frac{\phi_j^*(\mathbf r')\phi_i(\mathbf r')}{|\mathbf r - \mathbf r'|}d\mathbf r'\,\phi_j(\mathbf r)\,\delta_{\sigma_i\sigma_j} = \varepsilon_i\phi_i(\mathbf r),$$

with the Hartree potential $v_H(\mathbf r) = \int\frac{n(\mathbf r')}{|\mathbf r - \mathbf r'|}d\mathbf r'$ and a non-local **exchange** operator acting between electrons of the same spin. Exchange removes the spurious self-interaction contained in $v_H$ (an electron does not repel itself) and keeps same-spin electrons apart: around each electron there is an **exchange hole** containing exactly one missing electron of the same spin. By **Koopmans' theorem**, $-\varepsilon_i$ approximates the energy to remove an electron from orbital $i$ (neglecting orbital relaxation).

Hartree–Fock is the foundation of quantum chemistry (Module 26), but for metals it fails badly: the exchange term makes the single-particle energy $\varepsilon(k)$ of the electron gas have a logarithmically divergent slope at $k_F$, so the density of states at the Fermi level vanishes and the specific heat and conductivity come out wrong. The missing ingredient is **screening**: other electrons rearrange to screen the bare Coulomb interaction, which Hartree–Fock cannot describe. GW (Module 23) restores it.

## 16.3 The homogeneous electron gas

The **homogeneous electron gas** (jellium: electrons in a uniform positive background) is the reference system for DFT. Its density $n$ is measured by the Wigner–Seitz radius $r_s$, the radius of a sphere containing one electron: $\frac43\pi r_s^3 = 1/n$ (in bohr). Metals have $r_s\approx2$–6. Per electron, in hartree,

$$t_s = \frac{3}{10}k_F^2 = \frac{1.105}{r_s^2},\qquad \epsilon_x = -\frac{3}{4\pi}k_F = -\frac{0.458}{r_s},\qquad k_F = \frac{(9\pi/4)^{1/3}}{r_s}.$$

Kinetic energy dominates at high density (small $r_s$), interactions at low density: at very large $r_s$ (above about 80 in 3D) electrons crystallise into a **Wigner crystal**. The **correlation energy** is defined as everything beyond Hartree–Fock,

$$E_c = E_{exact} - E_{HF},$$

and for the electron gas it was computed essentially exactly by quantum Monte Carlo (Ceperley and Alder, 1980; Module 38): $\epsilon_c\approx-0.04$ Ha at $r_s = 2$. Parametrisations of $\epsilon_c(r_s)$ (Perdew and Zunger; Vosko, Wilk and Nusair) are the input to the local density approximation (Module 18). That a stochastic many-body calculation underlies almost every DFT calculation ever done is one of the beautiful connections in this course.

:::widget heg
:::

:::exercise Energies of the electron gas
Write `heg_energies(rs)` returning the kinetic, exchange and (Perdew–Zunger) correlation energies per electron, in hartree, for a spin-unpolarised electron gas. For $r_s\ge1$: $\epsilon_c = \gamma/(1 + \beta_1\sqrt{r_s} + \beta_2r_s)$ with $\gamma = -0.1423$, $\beta_1 = 1.0529$, $\beta_2 = 0.3334$; for $r_s < 1$: $\epsilon_c = A\ln r_s + B + Cr_s\ln r_s + Dr_s$ with $A = 0.0311$, $B = -0.048$, $C = 0.0020$, $D = -0.0116$. Then write `equilibrium_rs()` that finds the $r_s$ minimising the total $t_s + \epsilon_x + \epsilon_c$ (the jellium "binding" estimate).

```python starter
import numpy as np

def heg_energies(rs):
    return 0.0, 0.0, 0.0

def equilibrium_rs():
    return 1.0
```

```python solution
import numpy as np

def heg_energies(rs):
    kF = (9 * np.pi / 4) ** (1 / 3) / rs
    t = 0.3 * kF ** 2
    ex = -3 * kF / (4 * np.pi)
    if rs >= 1:
        ec = -0.1423 / (1 + 1.0529 * np.sqrt(rs) + 0.3334 * rs)
    else:
        ec = 0.0311 * np.log(rs) - 0.048 + 0.0020 * rs * np.log(rs) - 0.0116 * rs
    return t, ex, ec

def equilibrium_rs():
    rs = np.linspace(1.0, 10.0, 90001)
    tot = [sum(heg_energies(r)) for r in rs]
    return float(rs[int(np.argmin(tot))])
```

```python tests
import numpy as np
t, ex, ec = heg_energies(2.0)
check_close(t, 1.105 / 4, "kinetic energy 1.105 / rs^2", tol=1e-3)
check_close(ex, -0.458 / 2, "exchange -0.458 / rs", tol=1e-3)
check_close(ec, -0.1423 / (1 + 1.0529 * np.sqrt(2) + 0.6668), "PZ correlation at rs = 2")
check(abs(heg_energies(0.999)[2] - heg_energies(1.0)[2]) < 2e-3, "the two PZ branches join smoothly at rs = 1")
check(4.0 < equilibrium_rs() < 4.4, "jellium is most stable near rs = 4.2 (close to sodium, rs = 3.9)")
```

**Line by line.** With $k_F = (9\pi/4)^{1/3}/r_s = 1.919/r_s$, $\frac{3}{10}k_F^2 = 1.105/r_s^2$ and $-\frac{3}{4\pi}k_F = -0.458/r_s$. The Perdew–Zunger fit to Ceperley–Alder QMC data uses a high-density form from perturbation theory below $r_s = 1$ and a Padé-like form above. Minimising the total energy of jellium gives $r_s\approx4.2$, close to the alkali metals (Na 3.9, K 4.9): the simplest model already explains why metals have the densities they have, with kinetic energy pushing electrons apart and exchange and correlation pulling them together.
:::

## 16.4 Thomas–Fermi theory and screening

The first density functional: treat the electrons locally as an electron gas of density $n(\mathbf r)$, with kinetic energy density $\frac{3}{10}(3\pi^2)^{2/3}n^{5/3}$ (Thomas and Fermi, 1927):

$$E_{TF}[n] = C_F\int n^{5/3}d\mathbf r + \int v_{ext}n\,d\mathbf r + \frac12\int\!\!\int\frac{n(\mathbf r)n(\mathbf r')}{|\mathbf r - \mathbf r'|}d\mathbf r\,d\mathbf r',\qquad C_F = \frac{3}{10}(3\pi^2)^{2/3}.$$

It gives qualitatively correct total energies of atoms (within about 10 %) but no shell structure and no chemical bonding (Teller's theorem: molecules are unstable in Thomas–Fermi theory). Its linearised version describes **screening** in metals: a test charge is screened over the Thomas–Fermi length $\lambda_{TF} = (4\pi\nu(E_F))^{-1/2}$, about 0.5 Å in copper. Screening is why the electron–impurity and electron–electron interactions in metals are short ranged, why Fermi-liquid theory works, and why the transport calculations of Part II can treat leads as charge neutral beyond a few ångströms.

:::quiz multi
Which statements about the correlation energy are correct?
- [x] It is defined relative to Hartree–Fock: $E_c = E_{exact} - E_{HF}$
- [x] It is negative
- [x] For the electron gas it was obtained from quantum Monte Carlo and is the input to the LDA
- [ ] It is negligible for chemistry because it is only about 1 % of the total energy
> The variational principle guarantees $E_{exact}\le E_{HF}$. Although small relative to the total energy (about 1 %), correlation is comparable to bond energies and reaction barriers: H₂'s correlation energy is 1.1 eV, a quarter of its binding energy. Getting it right is the central task of electronic-structure theory.
:::

## 16.5 Why density functional theory

The many-electron wavefunction contains far more information than we need. Energies, forces, densities and currents depend on one- and two-body quantities. The Hohenberg–Kohn theorems (Module 17) show that the ground-state **density** $n(\mathbf r)$, a function of 3 variables instead of $3N$, determines everything in principle. Kohn and Sham turned this into a practical method that keeps the exact kinetic energy of non-interacting electrons and approximates only the exchange-correlation energy. DFT now scales to thousands of atoms on a laptop cluster and to millions with linear-scaling methods, and it is the starting point of nearly every first-principles transport calculation.

## Challenge questions

1. **Virial theorem.** For Coulomb systems, $2\langle T\rangle + \langle V\rangle = 0$ at equilibrium. Use it to show $E = -\langle T\rangle$ and check it for the hydrogen atom.

:::answer Answer
For a potential homogeneous of degree $-1$, the virial theorem gives $2\langle T\rangle = -\langle V\rangle$, so $E = \langle T\rangle + \langle V\rangle = -\langle T\rangle$. For hydrogen, $\langle T\rangle = \frac12$ Ha and $\langle V\rangle = -1$ Ha, so $E = -\frac12$ Ha. The theorem is a useful check on approximate wavefunctions and on the convergence of electronic-structure calculations (with nuclear forces included, it holds at equilibrium geometries).
:::

2. **Exchange hole.** Show that for a Slater determinant the exchange hole of an electron at $\mathbf r$ integrates to exactly $-1$, while the Hartree potential contains a self-interaction.

:::answer Answer
The pair density of a Slater determinant is $n_2(\mathbf r, \mathbf r') = n(\mathbf r)n(\mathbf r') - \sum_\sigma|\rho_\sigma(\mathbf r, \mathbf r')|^2$ with the one-body density matrix $\rho_\sigma$. The exchange hole is $h_x(\mathbf r, \mathbf r') = -\sum_\sigma|\rho_\sigma(\mathbf r, \mathbf r')|^2/n(\mathbf r)$; integrating over $\mathbf r'$ and using the idempotency $\int\rho_\sigma(\mathbf r, \mathbf r')\rho_\sigma(\mathbf r', \mathbf r)d\mathbf r' = \rho_\sigma(\mathbf r, \mathbf r)$ gives $-\sum_\sigma n_\sigma(\mathbf r)/n(\mathbf r) = -1$. The Hartree energy counts each electron's interaction with the whole density, including itself; the exchange energy, the interaction with the hole, cancels this self-interaction exactly in HF. Approximate DFT functionals do not cancel it exactly, a source of errors (Module 18).
:::

3. **Wigner crystal.** Estimate the $r_s$ at which the potential energy per electron ($\sim -1/r_s$) dominates the kinetic energy ($\sim1/r_s^2$) by a factor of 100. Why is the true transition at $r_s\approx80$–100?

:::answer Answer
$\frac{1/r_s}{1/r_s^2} = r_s$, so the potential energy exceeds the kinetic energy by a factor of 100 at $r_s\approx100$. The crystal must also beat the liquid's correlation energy, which already includes most of the potential-energy gain, and zero-point motion of the localised electrons must be smaller than the lattice spacing (a Lindemann criterion). QMC finds the transition at $r_s\approx86$ in 3D and $r_s\approx31$–38 in 2D; 2D Wigner crystals have been imaged in moiré heterostructures.
:::

## Plan your project: the correlation energy of a model atom

You will solve a one-dimensional model of the helium atom exactly, by diagonalising the two-electron Hamiltonian on a grid, and with Hartree–Fock, and measure the correlation energy. The same model is used in Module 17 to test Kohn–Sham DFT.

**What to build.**

1. A grid $x\in[-10, 10]$ bohr with about 150 points, the soft-Coulomb interaction $w(x - x') = 1/\sqrt{(x - x')^2 + 1}$ and nuclear potential $v(x) = -2/\sqrt{x^2 + 1}$.
2. The exact singlet ground state: the two-electron Hamiltonian $h(x_1) + h(x_2) + w(x_1 - x_2)$ on the $150\times150$ product grid as a sparse matrix, lowest eigenvalue with `eigsh`.
3. Restricted Hartree–Fock: both electrons in one orbital $\phi$; for a two-electron singlet the Fock operator is $h + \int w(x - x')|\phi(x')|^2dx'$, the Hartree potential of the other electron. Iterate to self-consistency; the energy is $2\varepsilon - J$.
4. $E_c = E_{exact} - E_{HF}$ and its sensitivity to grid size and box length.

**Plan before you code.** Why does the singlet have a symmetric spatial wavefunction? Why is the HF potential that of one electron, not two? How will you check convergence?

**Milestones.** (1) One-electron problem: the hydrogen-like ground state. (2) Exact two-electron energy. (3) HF energy. (4) Correlation energy and convergence.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from scipy.sparse import diags, kron, identity
from scipy.sparse.linalg import eigsh

def setup(L=10.0, M=151, Z=2.0):
    x = np.linspace(-L, L, M)
    dx = x[1] - x[0]
    T = diags([np.full(M, 1 / dx ** 2), np.full(M - 1, -0.5 / dx ** 2), np.full(M - 1, -0.5 / dx ** 2)], [0, 1, -1])
    h = T + diags(-Z / np.sqrt(x ** 2 + 1))
    W = 1 / np.sqrt((x[:, None] - x[None, :]) ** 2 + 1)
    return x, dx, h, W

def exact(L=10.0, M=151):
    x, dx, h, W = setup(L, M)
    I = identity(M)
    H = kron(h, I) + kron(I, h) + diags(W.ravel())
    return float(eigsh(H, k=1, which="SA")[0][0])

def hartree_fock(L=10.0, M=151, tol=1e-10):
    x, dx, h, W = setup(L, M)
    hd = h.toarray()
    phi = np.exp(-x ** 2); phi /= np.sqrt(np.sum(phi ** 2) * dx)
    E_old = 0.0
    for it in range(500):
        vH = W @ (phi ** 2) * dx                      # potential of the *other* electron
        eps, U = np.linalg.eigh(hd + np.diag(vH))
        phi = U[:, 0] / np.sqrt(dx)
        J = np.sum((W @ (phi ** 2) * dx) * phi ** 2) * dx
        E = 2 * eps[0] - J
        if abs(E - E_old) < tol:
            break
        E_old = E
    return float(E), float(eps[0])

for L, M in ((10.0, 101), (10.0, 151), (14.0, 211)):
    Eex = exact(L, M)
    Ehf, eps = hartree_fock(L, M)
    print(f"L = {L}, M = {M}: E_exact = {Eex:.5f}  E_HF = {Ehf:.5f}  E_c = {Eex - Ehf:.5f} Ha   (Koopmans IP = {-eps:.4f} Ha)")
```

**Grid.** The second derivative on a uniform grid gives a tridiagonal kinetic matrix; adding the soft-Coulomb nuclear potential gives the one-electron $h$. The softening parameter 1 removes the 1D Coulomb singularity while keeping a long-range $1/|x|$ tail.

**Exact solution.** The two-electron Hamiltonian on the product grid is $h\otimes I + I\otimes h + \mathrm{diag}(w)$: 22 801 unknowns for $M = 151$, sparse with about five non-zeros per row, so `eigsh` finds the lowest eigenvalue in a fraction of a second. The lowest state is the spin singlet with a symmetric spatial wavefunction (the triplet is antisymmetric and higher).

**Hartree–Fock.** Two electrons of opposite spin in the same orbital: each feels the nucleus and the Hartree potential of the *other* electron, $\int w|\phi|^2$. (In the general formula, the full Hartree potential of both electrons is partly cancelled by exchange with the same-spin electron, which here is the electron itself: exactly half of $v_H$ survives.) The total energy is $2\varepsilon - J$, subtracting the double-counted repulsion $J$.

**Results.** $E_{exact} = -2.2388$ Ha and $E_{HF} = -2.2247$ Ha, so $E_c\approx-0.014$ Ha (0.38 eV), converged to about $10^{-4}$ Ha with respect to box and grid. As in real helium ($E_c = -0.042$ Ha), correlation is under 1 % of the total energy but larger than the energy scales of chemical bonding. Koopmans' theorem gives an ionisation energy of $-\varepsilon$; comparing it with $E(\mathrm{He}^+) - E(\mathrm{He})$ from separate calculations measures orbital relaxation. In Module 17 you will add a DFT functional to the same model and see how much of $E_c$ it recovers.
:::

## The research frontier

- **The exponential wall, revisited**: neural-network wavefunctions (FermiNet, PauliNet) trained with variational Monte Carlo reach chemical accuracy for small molecules (Pfau et al., *PRR* 2020; Hermann et al., *Nature Chemistry* 2020).
- **Uniform electron gas at warm dense conditions**: path-integral Monte Carlo for the warm dense electron gas, input to finite-temperature DFT for planetary interiors and inertial fusion (Dornheim, Groth and Bonitz, *Physics Reports* 2018).
- **Benchmarks**: high-accuracy reference energies for solids (AFQMC, coupled cluster, DMC) are now available to test DFT functionals beyond molecules.

**Read next.** Martin, *Electronic Structure: Basic Theory and Practical Methods* (Cambridge, 2nd ed. 2020), Chapters 1–5. Szabo and Ostlund, *Modern Quantum Chemistry* (Dover, 1996), Chapters 2–3. Giuliani and Vignale, *Quantum Theory of the Electron Liquid* (Cambridge, 2005). Ceperley and Alder, *PRL* 45, 566 (1980).
