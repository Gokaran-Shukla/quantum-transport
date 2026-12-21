---
title: "Gutzwiller Wavefunctions, Slave Bosons and Rotationally Invariant Slave Bosons"
part: Part V · Strongly Correlated Transport
focus: ★★ Important
time: 7 h
summary: Fast, variational routes to correlated quasiparticles. The Gutzwiller wavefunction and why it is hard to evaluate; the Gutzwiller approximation and the Brinkman–Rice transition; Kotliar–Ruckenstein slave bosons and their equivalence to the Gutzwiller approximation; rotationally invariant slave bosons (RISB) for multi-orbital problems, the embedding formulation and its link to DMET and DMFT; ghost Gutzwiller; Hund's metals and orbital-selective Mott transitions; renormalised bands, Drude weights and DFT+Gutzwiller. Project - the Gutzwiller approximation for the doped Hubbard model, Z(U, n) and comparison with IPT-DMFT.
---

DMFT (Module 32) is accurate but expensive, especially for many orbitals and in high-throughput settings. A family of variational and mean-field methods captures the central effect of local correlations, the renormalisation of quasiparticles and the Mott transition, at a cost close to DFT. They give $Z$, effective masses, renormalised Fermi surfaces and Drude weights for transport, and they are the natural first step for multi-orbital materials such as Hund's metals, nickelates and kagome metals. Their limitation is equally clear: they describe quasiparticles but not the Hubbard bands.

## 34.1 The Gutzwiller wavefunction

Gutzwiller (1963) proposed reducing the weight of doubly occupied sites in the Fermi sea:

$$|\Psi_G\rangle = \prod_i\big[1 - (1 - g)\hat n_{i\uparrow}\hat n_{i\downarrow}\big]|\Phi_0\rangle,\qquad0\le g\le1,$$

with $g = 1$ the uncorrelated Fermi sea and $g = 0$ the fully projected state with no double occupancy. Evaluating $\langle\Psi_G|\hat H|\Psi_G\rangle$ exactly is possible only in 1D (Metzner and Vollhardt, 1987) and in infinite dimensions; in general one uses variational Monte Carlo (Module 38) or approximations.

**The Gutzwiller approximation** (GA) treats the configurations of different sites as independent and counts them combinatorially. For a paramagnetic single band with filling $n$ ($n_\sigma = n/2$) and double occupancy $d$, the energy per site is

$$E(d) = q(d, n)\,\bar\varepsilon_{kin}(n) + Ud,\qquad q = \frac{\big[\sqrt{(n_\sigma - d)(1 - n + d)} + \sqrt{(n_\sigma - d)d}\big]^2}{n_\sigma(1 - n_\sigma)},$$

where $\bar\varepsilon_{kin} < 0$ is the kinetic energy of the uncorrelated Fermi sea. The hopping is reduced by $q$, which plays the role of the quasiparticle weight $Z$. At half filling $q = 8d(1 - 2d)$, and minimising gives the **Brinkman–Rice** result (1970):

$$d = \frac14\Big(1 - \frac{U}{U_c}\Big),\qquad Z = q = 1 - \Big(\frac{U}{U_c}\Big)^2,\qquad U_c = 8|\bar\varepsilon_{kin}|.$$

At $U_c$ the double occupancy and $Z$ vanish together, the effective mass $m^*/m = 1/Z$ diverges, and the metal becomes a "Brinkman–Rice insulator" with localised electrons and no charge fluctuations at all. The GA is exact for the Gutzwiller wavefunction in infinite dimensions, where it describes the quasiparticle part of the DMFT solution.

:::widget gutzwiller
:::

:::exercise Brinkman–Rice from the Gutzwiller energy
At half filling, $q(d) = 8d(1 - 2d)$ and $E(d) = q(d)\bar\varepsilon_{kin} + Ud$. Write `gutzwiller_half(U, ekin)` that minimises $E(d)$ numerically on $0\le d\le1/4$ (a fine grid is enough) and returns `(d, Z, E)`; check against $d = \frac14(1 - U/U_c)$, $Z = 1 - (U/U_c)^2$ with $U_c = 8|\bar\varepsilon_{kin}|$, and that $E = 0$ for $U\ge U_c$. For the half-filled semicircular band of half-width 1, $\bar\varepsilon_{kin} = -4/(3\pi)$ (both spins), so $U_c = 32/3\pi\approx3.40$.

```python starter
import numpy as np

def gutzwiller_half(U, ekin):
    return 0.0, 1.0, 0.0
```

```python solution
import numpy as np

def gutzwiller_half(U, ekin):
    d = np.linspace(0, 0.25, 250001)
    q = 8 * d * (1 - 2 * d)
    E = q * ekin + U * d
    i = np.argmin(E)
    return d[i], q[i], E[i]
```

```python tests
import numpy as np
import qt
ek = -4 / (3 * np.pi); Uc = 8 * abs(ek)
for U in (0.5, 2.0, 3.0):
    d, Z, E = gutzwiller_half(U, ek)
    check(abs(d - 0.25 * (1 - U / Uc)) < 1e-5, f"U = {U}: d = (1 - U/Uc)/4")
    check(abs(Z - float(qt.gutzwiller_z(U))) < 1e-4, f"U = {U}: Z = 1 - (U/Uc)^2 = {Z:.4f}")
d, Z, E = gutzwiller_half(4.0, ek)
check(d == 0 and Z == 0 and E == 0, "beyond Uc: the Brinkman-Rice insulator (no double occupancy, no kinetic energy)")
```

**Line by line.** The kinetic energy is reduced by $q(d)$, which vanishes without double occupancy (an electron can only hop onto a half-filled neighbour by creating a doubly occupied site) and equals 1 at the uncorrelated value $d = 1/4$. The interaction pays $U$ per doubly occupied site. Since $E(d)$ is quadratic, the minimum is $d = \frac14(1 - U/8|\bar\varepsilon|)$, which reaches zero at $U_c$. A fine grid avoids any optimiser and gives the analytic results to the grid spacing. The GA's $U_c\approx3.40$ is close to DMFT's $U_{c2}\approx2.9$–3.3, but the approach to it differs (project).
:::

## 34.2 Slave bosons

Kotliar and Ruckenstein (1986) reformulated the problem by enlarging the Hilbert space: each local configuration of a site gets a boson ($e$ for empty, $p_\sigma$ for singly occupied, $d$ for doubly occupied), and the physical electron is $c_\sigma^\dagger = f_\sigma^\dagger z_\sigma$ with $z_\sigma$ built from the bosons, subject to constraints enforced by Lagrange multipliers. At the saddle point (bosons condensed), the fermions move in bands renormalised by $\langle z\rangle^2 = q$, and the paramagnetic saddle point reproduces the Gutzwiller approximation exactly. Fluctuations around it give collective modes and corrections. Simpler variants include the $U = \infty$ slave boson (Barnes, Coleman; heavy fermions and the Kondo resonance, Module 31), slave spins (de' Medici, Georges and Biermann 2005) and slave rotors (Florens and Georges 2004).

**Rotationally invariant slave bosons** (RISB; Lechermann, Georges, Kotliar and Parcollet, PRB 2007) generalise the construction to multi-orbital problems with the full local Coulomb vertex, spin–orbit coupling and crystal fields: the bosons $\phi_{An}$ connect local many-body states $A$ and quasiparticle Fock states $n$, and the electron operator becomes $c_\alpha^\dagger = \sum_aR_{a\alpha}f_a^\dagger$ with a **renormalisation matrix** $R$ (quasiparticle weights $Z = R^\dagger R$) and a matrix of Lagrange multipliers $\lambda$ (renormalised crystal fields). The saddle-point equations are equivalent to the multi-orbital Gutzwiller approximation (Lanatà et al., PRX 2015), and they can be written as an **embedding problem**: a small impurity-plus-bath Hamiltonian, solved by exact diagonalisation, whose ground state determines $R$ and $\lambda$ self-consistently with the lattice, as in DMET. **Ghost Gutzwiller** (Lanatà 2017; Frank, Lee and Lanatà 2021) adds auxiliary quasiparticle orbitals and reproduces Hubbard bands and the Mott insulator with near-DMFT accuracy at a fraction of the cost.

## 34.3 Multi-orbital physics: Hund's metals and orbital selectivity

With several orbitals, the Hund's coupling $J$ has two opposite effects (de' Medici, Mravlje and Georges, PRL 2011; Georges, de' Medici and Mravlje, *Annu. Rev. CMP* 2013): away from half filling, it **reduces** $Z$ dramatically even far from any Mott transition (Hund's metals: iron pnictides and chalcogenides, Sr₂RuO₄), because it blocks the orbital fluctuations that screen the local moment; at half filling it **lowers** $U_c$. Orbitals with different bandwidths or fillings can localise at different $U$: the **orbital-selective Mott phase**, where some orbitals are Mott-localised while others stay metallic (Anisimov et al. 2002 for Ca₂₋ₓSrₓRuO₄; de' Medici et al., PRL 2014 for iron chalcogenides). Gutzwiller/RISB and slave-spin methods map these phase diagrams across hundreds of materials cheaply.

## 34.4 What these methods give for transport

The quasiparticle picture gives renormalised band velocities $v^* = Zv$, an effective mass $m^*/m = 1/Z$ (for a $\mathbf k$-independent self-energy), and a Drude weight reduced in proportion to the coherent kinetic energy (for nearest-neighbour hopping the Drude weight is proportional to $-\langle\hat T\rangle$ of the coherent quasiparticles):

$$\frac{D^*}{D_0}\approx\frac{\langle\hat T\rangle_{coh}}{\langle\hat T\rangle_0} = q,$$

measurable in optics as the ratio of the coherent to band-theory kinetic energy (Qazilbash et al., *Nature Phys.* 2009: 0.3–0.5 in pnictides and cuprates). Combined with Boltzmann transport (Module 24) and a scattering rate, GA/RISB gives Fermi-liquid conductivities, Hall coefficients and thermopowers of correlated metals. What it cannot give: incoherent transport above $T^*$, the bad-metal regime and the Hubbard-band contributions to optics, which need DMFT or ghost GA.

:::quiz multi
Which statements are correct?
- [x] The paramagnetic Kotliar–Ruckenstein saddle point is equivalent to the Gutzwiller approximation
- [x] In the Gutzwiller approximation the hopping is reduced by a factor $q$ that acts as a quasiparticle weight
- [ ] The Gutzwiller approximation describes the Hubbard bands of the Mott insulator
- [x] Hund's coupling can make a metal strongly correlated far from the Mott transition when it is away from half filling
> The GA (and the standard RISB saddle point) describes only coherent quasiparticles; at $U_c$ it gives an insulator with no charge fluctuations and no spectral weight at all. Ghost Gutzwiller and DMFT add the Hubbard bands.
:::

## Challenge questions

1. **Why does the GA miss the Hubbard bands?** Relate the answer to what $|\Psi_G\rangle$ can represent.

:::answer Answer
The Gutzwiller wavefunction is a projected Fermi sea: its low-energy excitations are projected particle–hole excitations of the quasiparticle band, with spectral weight $q$ near $E_F$. The incoherent weight $1 - Z$, which in reality forms the Hubbard bands at $\pm U/2$, corresponds to excitations that create or remove doubly occupied sites; the GA represents them only through the static parameter $d$, not as dynamical excitations. Hence the spectral function has a quasiparticle band of weight $Z$ and nothing else: correct for the low-energy Fermi-liquid properties and wrong for photoemission at high energy.
:::

2. **The infinite-U limit.** Show that for $U\to\infty$ at filling $n = 1 - \delta$, $q = 2\delta/(1 + \delta)$.

:::answer Answer
With $U\to\infty$, $d = 0$. Then $q = \frac{(n_\sigma)(1 - n)}{n_\sigma(1 - n_\sigma)} = \frac{1 - n}{1 - n/2}$. With $n = 1 - \delta$: $q = \frac{\delta}{(1 + \delta)/2} = \frac{2\delta}{1 + \delta}$. Hopping requires an empty neighbour, so the coherent weight vanishes linearly as the doping goes to zero: a doped Mott insulator is a metal whose Drude weight scales with the number of holes, as in the cuprates' optical spectral weight.
:::

3. **RISB versus DMFT.** For a three-orbital model of Sr₂RuO₄, RISB gives quasiparticle weights within 10–20 % of DMFT. Why does it work so well there, and where would you expect it to fail?

:::answer Answer
Sr₂RuO₄ is a Fermi liquid below about 25 K with moderate renormalisations ($Z\approx0.2$–0.3); its low-energy physics is governed by the local quasiparticle renormalisation from Hund's coupling, which RISB captures through the full local vertex and the multiplet structure in its embedding problem. RISB fails where incoherent spectral weight matters: at higher temperature (the bad-metal regime above $T^*$), for photoemission satellites, near Mott transitions where Hubbard bands carry most of the weight, and for properties sensitive to the frequency dependence of $\Sigma$ (lifetimes, resistivity), unless the ghost extension is used.
:::

## Plan your project: the Gutzwiller approximation for the doped Hubbard model

You will implement the paramagnetic Gutzwiller approximation for the Hubbard model with a semicircular density of states (half-bandwidth 1) at any filling $n$, map $Z(U, n)$, check the $U\to\infty$ limit, and compare $Z(U)$ at half filling with IPT-DMFT from Module 32.

**What to build.**

1. $\bar\varepsilon_{kin}(n)$: the kinetic energy of the uncorrelated Fermi sea at filling $n$ (both spins), by filling the semicircular DOS up to the chemical potential.
2. $q(d, n)$ and the minimisation of $E(d) = q\bar\varepsilon_{kin} + Ud$ over $\max(0, n - 1)\le d\le n/2$.
3. $Z$ for $n = 1, 0.95, 0.9, 0.8$ and $U = 1$–20; the large-$U$ limit $2\delta/(1 + \delta)$.
4. $Z$ from `qt.ipt_bethe` (β = 100, 400 frequencies) at $n = 1$ and $U = 1, 2, 2.5, 3$.

**Plan before you code.** Why does doping prevent the Brinkman–Rice transition? Where should GA and DMFT agree best? What does the large-$U$ limit say about the Drude weight?

**Milestones.** (1) Kinetic energy. (2) Half-filled Brinkman–Rice. (3) Doped $Z(U)$. (4) DMFT comparison.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

E = np.linspace(-1, 1, 40001); rho = qt.bethe_dos(E); dE = E[1] - E[0]
cum = np.cumsum(rho) * dE

def ekin(n):                                     # both spins, filling n per site
    i = np.searchsorted(cum, n / 2)
    return 2 * np.trapezoid(E[:i] * rho[:i], E[:i])

def gutzwiller(U, n):
    ns = n / 2; e0 = ekin(n)
    d = np.linspace(max(0.0, n - 1), ns, 40001)[1:-1]
    q = (np.sqrt((ns - d) * (1 - n + d)) + np.sqrt((ns - d) * d)) ** 2 / (ns * (1 - ns))
    Etot = q * e0 + U * d
    i = np.argmin(Etot)
    return q[i], d[i]

print("kinetic energy at half filling:", round(ekin(1.0), 5), " (exact -4/(3 pi) =", round(-4 / (3 * np.pi), 5), ")")
Us = [1, 2, 3, 4, 8, 20]
print("   n    " + "  ".join(f"U={U:<4}" for U in Us) + "   2d/(1+d)")
for n in (1.0, 0.95, 0.9, 0.8):
    Z = [gutzwiller(U, n)[0] for U in Us]
    dlt = 1 - n
    print(f" {n:4.2f}  " + "  ".join(f"{z:6.3f}" for z in Z) + f"   {2 * dlt / (1 + dlt):6.3f}")

print(" U    Z (GA)   Z (IPT-DMFT, beta = 100)")
for U in (1.0, 2.0, 2.5, 3.0):
    print(f" {U:3.1f}  {gutzwiller(U, 1.0)[0]:6.3f}   {qt.ipt_bethe(U, beta=100.0, n_iw=400)['Z']:6.3f}")
```

**Kinetic energy.** The Fermi sea fills the semicircle to the filling $n$; at half filling the result reproduces $-4/3\pi$.

**Minimisation.** The physical range of $d$ is set by the filling: at most $n/2$ doubly occupied sites per spin, at least $n - 1$ when $n > 1$. The grid minimisation is robust and exact to the grid spacing for this one-dimensional problem.

**Results.** At half filling $Z$ follows Brinkman–Rice and vanishes at $U_c\approx3.40$. Away from half filling there is no transition: $Z$ decreases with $U$ and approaches $2\delta/(1 + \delta)$ (0.18 for $n = 0.9$, 0.33 for $n = 0.8$; at $U = 20$ it is 0.197 and 0.358); the Drude weight of a doped Mott insulator is proportional to its doping. Compared with IPT-DMFT at half filling, the GA gives $Z = 0.91$ against 0.74 at $U = 1$, 0.65 against 0.35 at $U = 2$, and 0.22 against 0.07 at $U = 3$: the GA strongly overestimates $Z$ at intermediate coupling, because it lacks the dynamical charge fluctuations (the Hubbard bands) that take spectral weight from the quasiparticle peak. Both put the critical interaction near 3.3, but DMFT's metal loses coherence much earlier. RISB with an embedding solver and ghost orbitals closes most of this gap.
:::

## The research frontier

- **Ghost Gutzwiller and embedding**: g-GA and its connection to DMET and DMFT, with accuracy close to DMFT for spectra and transport at a fraction of the cost (Lanatà et al., PRX 2023).
- **High-throughput correlated materials**: DFT+GA/RISB screening of Hund's-metal and orbital-selective behaviour across transition-metal compounds and kagome metals; machine-learned interaction parameters (Module 42).
- **Time-dependent Gutzwiller**: nonequilibrium dynamics, quenches and driven Mott insulators (Schiró and Fabrizio, PRL 2010).
- **Gutzwiller-projected wavefunctions beyond the approximation**: variational Monte Carlo with neural-network Jastrow factors (Module 38) for doped Hubbard models and spin liquids.

**Read next.** Vollhardt, "Normal ³He: an almost localized Fermi liquid", *Rev. Mod. Phys.* 56, 99 (1984). Kotliar and Ruckenstein, *PRL* 57, 1362 (1986). Lechermann, Georges, Kotliar and Parcollet, "Rotationally invariant slave-boson formalism and momentum dependence of the quasiparticle weight", *PRB* 76, 155102 (2007). Lanatà, Yao, Wang, Ho and Kotliar, "Phase diagram and electronic structure of praseodymium and plutonium", *PRX* 5, 011008 (2015).
