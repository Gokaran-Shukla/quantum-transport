# Quantum Transport Mastery

**An interactive course in quantum transport, from Landauer to the research frontier.**

**🌐 Website: <https://gokaran-shukla.github.io/quantum-transport/>**

Scattering theory, Green's functions and Keldysh NEGF, density functional theory and DFT+NEGF, quantum chemistry, strongly correlated transport (Coulomb blockade, Kondo, DMFT, slave bosons, Luttinger liquids, tensor networks) and quantum Monte Carlo — with derivations, quizzes, Python exercises that run in the browser, interactive simulations and a fully solved project in every module.

The course is being written; modules are added as they are completed.

## Run it locally

```bash
pip install markdown pygments numpy scipy matplotlib
cd tools && npm install && cd ..     # KaTeX, used to render the mathematics at build time
python3 tools/build.py               # writes the website to docs/
python3 -m http.server -d docs 8000  # open http://localhost:8000
python3 tools/check.py               # runs every code block and exercise
```

The course library [`assets/qt.py`](assets/qt.py) (NumPy only) implements the methods taught in the course.

© Gokaran Shukla. Course text and figures CC BY 4.0; code MIT.

## Author

**Gokaran Shukla** — computational condensed matter physicist
