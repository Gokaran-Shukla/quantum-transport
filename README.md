# Quantum Transport Mastery

**An interactive course in quantum transport, from Landauer to the research frontier.**

**🌐 Website: <https://gokaran-shukla.github.io/quantum-transport/>**

Scattering theory, Green's functions and Keldysh NEGF; density functional theory, Wannier functions and DFT+NEGF; GW, electron–phonon and time-dependent transport; quantum chemistry from Hartree–Fock to coupled cluster, CASSCF and DMRG, with excited states, potential energy surfaces, response properties, relativistic methods, solvation and embedding, semi-empirical and tight-binding methods, symmetry, nonadiabatic dynamics and large-system techniques; strongly correlated transport (Coulomb blockade, Kondo and NRG, DMFT, Gutzwiller and slave bosons, Luttinger liquids, tensor networks); and quantum Monte Carlo (VMC, DMC, DQMC, CT-QMC, diagrammatic and real-time QMC). Every module has full derivations, quizzes, Python exercises that run and are graded in the browser, interactive simulations, challenge questions, a fully solved project and a research-frontier section.

## Built on twenty books

Every module ends with **Twenty books, one chapter**: what the books agree on about its topic, what each adds, and where they differ. The site's Book Map lists 89 chapters and links each to the sections that teach its main topics. The text, programs and exercises are original; nothing is copied from the books.

1. *Electronic Transport in Mesoscopic Systems*, Supriyo Datta (1995)
2. *Quantum Transport: Atom to Transistor*, Supriyo Datta (2005)
3. *Quantum Transport: Introduction to Nanoscience*, Yuli V. Nazarov and Yaroslav M. Blanter (2009)
4. *Electrical Transport in Nanoscale Systems*, Massimiliano Di Ventra (2008)
5. *Quantum Kinetics in Transport and Optics of Semiconductors*, Hartmut Haug and Antti-Pekka Jauho (2nd ed., 2008)
6. *Nonequilibrium Many-Body Theory of Quantum Systems*, Gianluca Stefanucci and Robert van Leeuwen (1st ed., 2013)
7. *Many-Body Quantum Theory in Condensed Matter Physics*, Henrik Bruus and Karsten Flensberg (2004)
8. *Introduction to Mesoscopic Physics*, Yoseph Imry (2nd ed., 2002)
9. *Molecular Electronics: An Introduction to Theory and Experiment*, Juan Carlos Cuevas and Elke Scheer (2nd ed., 2017)
10. *Transport in Nanostructures*, David K. Ferry, Stephen M. Goodnick and Jonathan Bird (2nd ed., 2009)
11. *Semiconductor Nanostructures: Quantum States and Electronic Transport*, Thomas Ihn (2010)
12. *Berry Phases in Electronic Structure Theory*, David Vanderbilt (2018)
13. *Electronic Structure: Basic Theory and Practical Methods*, Richard M. Martin (2nd ed., 2020)
14. *Interacting Electrons: Theory and Computational Approaches*, Richard M. Martin, Lucia Reining and David M. Ceperley (2016)
15. *Modern Quantum Chemistry*, Attila Szabo and Neil S. Ostlund (revised ed., 1989)
16. *Molecular Electronic-Structure Theory*, Trygve Helgaker, Poul Jørgensen and Jeppe Olsen (2000)
17. *Introduction to Computational Chemistry*, Frank Jensen (3rd ed., 2017)
18. *The Kondo Problem to Heavy Fermions*, Alexander C. Hewson (1993)
19. *Quantum Physics in One Dimension*, Thierry Giamarchi (2003)
20. *Quantum Monte Carlo Approaches for Correlated Systems*, Federico Becca and Sandro Sorella (2017)

## At a glance

- **54 modules in 9 parts**, about 425 hours of study
- **83 quizzes** (56 multiple-answer) and **94 auto-graded Python exercises**, each with a line-by-line solution
- **54 projects** with complete, explained solutions, every number in the text produced by running the code
- **37 interactive simulations** (transmission, NEGF devices, Hofstadter butterfly, Coulomb diamonds, Kondo, Mott transition inputs, live Ising model, and more)
- **About 6,800 typeset formulas**, a one-page cheat sheet, and a Transport Lab
- Python runs in the browser (Pyodide); the course library [`assets/qt.py`](assets/qt.py) also works on your own computer (NumPy only)

## Contents

### Part I · Foundations

1. Quantum Transport: Scales, Regimes and the Landauer Picture
2. Scattering in One Dimension and the Probability Current
3. Second Quantisation for Transport
4. Tight-Binding Models and Band Structure
5. Linear Response and the Kubo Formula

### Part II · Coherent Transport

6. The Scattering Matrix and the Landauer Formula
7. Multi-terminal Transport and the Quantum Hall Effect
8. Green's Functions and Lead Self-Energies
9. Nonequilibrium Green's Functions: the Keldysh Formalism
10. NEGF Device Simulation: RGF, Bias and Self-Consistency
11. Shot Noise and Full Counting Statistics
12. Interference, Weak Localisation and Anderson Localisation
13. Topological Transport
14. Spin Transport and Spintronics
15. Thermoelectric and Phonon Transport

### Part III · Density Functional Theory

16. The Many-Electron Problem
17. Hohenberg–Kohn and Kohn–Sham
18. Exchange-Correlation Functionals and DFT+U
19. Basis Sets, Pseudopotentials and k-points
20. Self-Consistency, Metals and Band Structures in Practice
21. Wannier Functions: From DFT Bands to Tight-Binding Hamiltonians
22. DFT+NEGF: First-Principles Quantum Transport
23. Beyond DFT: Quasiparticles, GW, DFT+Σ and Constrained RPA
24. Electron–Phonon Coupling and Inelastic Transport
25. Time-Dependent DFT and Time-Dependent Transport

### Part IV · Quantum Chemistry

26. Hartree–Fock Theory and Gaussian Basis Sets
27. Electron Correlation: Perturbation Theory, Configuration Interaction and Coupled Cluster
28. Strong Correlation in Molecules: CASSCF, Multireference Theory and DMRG
29. Molecular Junctions: Where Quantum Chemistry Meets Transport

### Part V · Strongly Correlated Transport

30. Coulomb Blockade and Master Equations
31. The Kondo Effect and Transport Through Correlated Impurities
32. Dynamical Mean-Field Theory and DFT+DMFT
33. Transport in Correlated Metals: Fermi Liquids, Bad Metals, Strange Metals and Electron Hydrodynamics
34. Gutzwiller Wavefunctions, Slave Bosons and Rotationally Invariant Slave Bosons
35. One-Dimensional Conductors: Luttinger Liquids
36. Tensor Networks: DMRG, Time Evolution and Transport in Quantum Chains

### Part VI · Quantum Monte Carlo

37. Monte Carlo Foundations: Sampling, Markov Chains and Error Analysis
38. Variational and Diffusion Monte Carlo
39. Determinant and Auxiliary-Field Quantum Monte Carlo, and the Sign Problem
40. Continuous-Time Quantum Monte Carlo and Analytic Continuation
41. Diagrammatic and Real-Time Quantum Monte Carlo

### Part VII · Practice

42. Machine Learning for Electronic Structure and Quantum Transport
43. Codes, Workflows and the Capstone: From an Atom to an I–V Curve

### Part VIII · Advanced Quantum Chemistry

44. Excited States: CIS, TDHF, EOM-CC, ADC and Conical Intersections
45. Potential Energy Surfaces: Gradients, Geometry Optimisation, Frequencies, Transition States and Thermochemistry
46. Molecular Properties and Response Theory
47. Relativistic Quantum Chemistry: Dirac, X2C, Effective Core Potentials and Spin–Orbit Coupling
48. Solvation, QM/MM and Quantum Embedding
49. Semi-Empirical Methods and Tight-Binding DFT: Hückel, PPP, NDDO, DFTB and xTB
50. Molecular Symmetry and Group Theory: Point Groups, Characters, Selection Rules
51. Ab Initio and Nonadiabatic Molecular Dynamics: BOMD, Ehrenfest, Surface Hopping
52. Quantum Chemistry for Large Systems: Density Fitting, Cholesky, Local Correlation, F12

### Part IX · Coherence and Superconductivity

53. Superconducting Junctions: Andreev Reflection and the Josephson Effect
54. Dephasing, Dissipation and Qubits

## Study plans

| Plan | Modules |
|---|---|
| Full course | 01–54 in order |
| Device modelling (DFT + NEGF) | 01–02, 04, 06, 08–10, 14, 16–22, 24, 43 |
| Mesoscopic and topological physics | 01–08, 11–13, 35 |
| Strongly correlated electrons | 03–05, 08–09, 16–17, 23, 30–37, 39–40 |
| Electronic-structure methods | 03, 16–21, 23, 26–28, 37–39 |
| Quantum chemistry | 03, 16–17, 26–29, 44–52 |

## Run it locally

```bash
pip install markdown pygments numpy scipy matplotlib
cd tools && npm install && cd ..     # KaTeX, used to render the mathematics at build time
python3 tools/build.py               # writes the website to docs/
python3 -m http.server -d docs 8000  # open http://localhost:8000
python3 tools/check.py               # runs every code block and checks every exercise
```

`python3 tools/check.py 22` checks a single module; `SHOW=1` prints the outputs. See [`tools/AUTHORING.md`](tools/AUTHORING.md) for the content format.

## Citing

If you use this course in teaching or research, please cite it using the metadata in [`CITATION.cff`](CITATION.cff).

## Licence

© 2026 Gokaran Shukla. Course text and figures: CC BY 4.0. Code: MIT. See [`LICENSE`](LICENSE).

## Author

**Gokaran Shukla** — computational condensed matter physicist ([website](https://gokaran-shukla.github.io), [Google Scholar](https://scholar.google.com/citations?user=ChR9ktYAAAAJ), [ORCID](https://orcid.org/0000-0001-9332-3332))
