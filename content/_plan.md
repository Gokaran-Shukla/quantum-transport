## How this course is organised

**54 modules in nine parts** take you from the probability current of a single electron to the methods used in current research on quantum transport in real materials. Every module has the same shape:

1. **Lessons** with the derivations written out in full, interactive simulations, and Python you can run in the page.
2. **Quizzes** after each idea: single-answer and multiple-answer questions, each with an explanation.
3. **Auto-graded exercises** in Python (NumPy and the course library `qt`), each with a line-by-line solution.
4. **Challenge questions** that need a derivation or an estimate, with full answers.
5. **A project**: a brief that tells you what to build and how to plan it, milestones, then a complete solution explained line by line.
6. **The research frontier**: open problems, who works on them, and where to read next.

| Part | Modules | What you will be able to do |
|---|---|---|
| I · Foundations | 01–05 | Place a device among the length scales, solve 1D scattering problems, use second quantisation, build tight-binding models and derive the Kubo formula |
| II · Coherent transport | 06–15 | Compute conductance with the Landauer–Büttiker formalism, Green's functions and Keldysh NEGF; simulate devices under bias; predict noise, interference, localisation, topological edge transport, spin transport and thermoelectric response |
| III · Density functional theory | 16–25 | Derive and run Kohn–Sham DFT, choose functionals, basis sets and pseudopotentials, build Wannier models, combine DFT with NEGF, go beyond DFT with GW, include electron–phonon scattering and time dependence |
| IV · Quantum chemistry | 26–29 | Run Hartree–Fock, MP2, configuration interaction and coupled cluster, understand multireference methods and DMRG, and model molecular junctions |
| V · Strongly correlated transport | 30–36 | Treat Coulomb blockade, the Kondo effect, DMFT and DFT+DMFT, transport in correlated metals, Gutzwiller and slave-boson theories, Luttinger liquids and tensor-network dynamics |
| VI · Quantum Monte Carlo | 37–41 | Write and analyse Monte Carlo simulations, run VMC and DMC, determinant and auxiliary-field QMC, continuous-time impurity solvers with analytic continuation, and real-time QMC for transport |
| VII · Practice | 42–43 | Use machine learning for transport and electronic structure, and run a complete workflow from a crystal structure to an I–V curve |
| VIII · Advanced quantum chemistry | 44–52 | Compute excited states, optimise geometries and transition states with frequencies and thermochemistry, evaluate response properties, include relativity, solvents and embedding, use semi-empirical and tight-binding methods, exploit symmetry, run ab initio and nonadiabatic dynamics, and scale correlated methods to large systems |
| IX · Coherence and superconductivity | 53–54 | Compute transport with superconducting contacts, explain dephasing, and predict how long a qubit lives |

## Prerequisites

Undergraduate quantum mechanics (Schrödinger equation, operators, perturbation theory), linear algebra, and some Python. Statistical mechanics and solid-state physics at the level of Ashcroft and Mermin help but are reviewed where needed. Modules 03 and 08 build the many-body and Green's-function machinery from scratch.

## Study plans

| Plan | Pace | Route |
|---|---|---|
| **Full course** | 8–10 h a week, about 12 months | Every module in order, every exercise and project |
| **Device modelling (DFT + NEGF)** | 6 h a week, 4 months | 01–02, 04, 06, 08–10, 14, 16–22, 24, 43 |
| **Mesoscopic and topological physics** | 6 h a week, 3 months | 01–08, 11–13, 35 |
| **Strongly correlated electrons** | 8 h a week, 5 months | 03–05, 08–09, 16–17, 23, 30–37, 39–40 |
| **Electronic-structure methods** | 8 h a week, 5 months | 03, 16–21, 23, 26–28, 37–39 |
| **Quantum chemistry** | 8 h a week, 5 months | 03, 16–17, 26–29, 44–52 |
| **Exam revision** | 2 weeks | The quizzes in the Practice Arena (review deck), the cheat sheet, and the challenge questions |

## Conventions

Unless stated otherwise: energies in eV or in units of the hopping $t$; $\hbar = e = k_B = 1$ in formulas marked "natural units"; the conductance quantum is $G_0 = 2e^2/h \approx 77.5\,\mu\mathrm{S}$ (spin degenerate); retarded Green's functions carry $+i\eta$; Fourier transforms use $f(t) = \int\frac{dE}{2\pi\hbar}\,e^{-iEt/\hbar}f(E)$. Every Python example runs in the page with NumPy and the course library [`qt.py`](assets/qt.py), which you can also download and use on your own computer.
