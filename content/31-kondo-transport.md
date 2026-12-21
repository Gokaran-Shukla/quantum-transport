---
title: "The Kondo Effect and Transport Through Correlated Impurities"
part: Part V · Strongly Correlated Transport
focus: ★★★ Essential
time: 10 h
summary: The paradigm of strong correlation in transport. The Anderson impurity model and local-moment formation; the Schrieffer–Wolff transformation to the Kondo model; logarithmic divergences, poor man's scaling and the Kondo temperature; the Kondo singlet, Abrikosov–Suhl resonance and Fermi-liquid fixed point; the Friedel sum rule and the unitary limit 2e²/h; Wilson's numerical renormalisation group; Kondo physics in quantum dots, molecules and adatoms (zero-bias anomalies, Fano line shapes, Zeeman splitting, out-of-equilibrium); underscreened, two-channel and SU(4) Kondo; from impurities to the Kondo lattice and heavy fermions. Project - a working Wilson NRG for the Anderson model: the impurity susceptibility from free orbital to local moment to Kondo singlet, and the exponential dependence of T_K on U/Γ.
---

The Coulomb blockade of Module 30 freezes the charge of an island. If the frozen state carries a spin, something remarkable happens at low temperature: the conduction electrons screen the spin by forming a many-body singlet with it, a sharp resonance appears at the Fermi level, and the blockaded dot becomes a perfect conductor with $G = 2e^2/h$. This is the **Kondo effect**, discovered as a resistance minimum in dilute magnetic alloys (1930s), explained by Kondo (1964), solved by Wilson's numerical renormalisation group (1975) and by the Bethe ansatz (1980), and observed in quantum dots in 1998. It is the simplest problem in which perturbation theory fails completely and a new energy scale emerges.

## 31.1 The Anderson model and local moments

The single-impurity Anderson model (SIAM; Anderson, 1961) describes a localised level $d$ with on-site repulsion $U$ hybridised with a band:

$$\hat H = \sum_\sigma\varepsilon_dn_{d\sigma} + Un_{d\uparrow}n_{d\downarrow} + \sum_{k\sigma}\varepsilon_kc_{k\sigma}^\dagger c_{k\sigma} + \sum_{k\sigma}\big(V_kd_\sigma^\dagger c_{k\sigma} + \text{h.c.}\big),\qquad\Gamma = \pi\rho V^2.$$

It describes a magnetic atom in a metal, a quantum dot between leads (with $\Gamma = \Gamma_L + \Gamma_R$), a molecule in a junction, and, in DMFT (Module 32), every site of a correlated lattice. In the **local-moment regime** $-U < \varepsilon_d < 0$ with $|\varepsilon_d|, \varepsilon_d + U\gg\Gamma$, the level holds one electron: charge fluctuations are frozen (Coulomb blockade), but the spin is free. At high temperature the impurity contributes a Curie susceptibility $\chi\approx\frac{1}{4T}$ (in units of $(g\mu_B)^2$). Hartree–Fock (Anderson's original treatment) gives a moment by breaking spin symmetry for $U\gtrsim\pi\Gamma$; the exact solution never breaks symmetry: the moment is screened below $T_K$.

## 31.2 Schrieffer–Wolff, the Kondo model and scaling

Eliminating the charge fluctuations to second order in $V$ (Schrieffer and Wolff, 1966) leaves an antiferromagnetic exchange between the impurity spin and the conduction electrons:

$$\hat H_K = J\,\hat{\mathbf S}\cdot\hat{\mathbf s}(0),\qquad\rho J = \frac{2\Gamma}{\pi}\Big(\frac{1}{|\varepsilon_d|} + \frac{1}{\varepsilon_d + U}\Big)\quad\Big(\rho J = \frac{8\Gamma}{\pi U}\text{ at the symmetric point}\Big).$$

At second order in $J$, spin-flip scattering produces a correction $\propto J^3\rho^2\ln(D/T)$ to the resistivity: Kondo's explanation of the resistance minimum, and a divergence at low $T$. Anderson's **poor man's scaling** (1970) reduces the bandwidth $D$ step by step and absorbs the eliminated states into a renormalised coupling,

$$\frac{d(\rho J)}{d\ln D} = -2(\rho J)^2\quad\Rightarrow\quad\rho J(D) = \frac{\rho J_0}{1 - 2\rho J_0\ln(D_0/D)},$$

which grows without bound as $D$ decreases and diverges at the **Kondo temperature**

$$k_BT_K\approx D_0e^{-1/(2\rho J_0)}\quad\to\quad k_BT_K\approx\sqrt{\frac{U\Gamma}{2}}\exp\Big(-\frac{\pi U}{8\Gamma} + \frac{\pi\Gamma}{2U}\Big)\ \text{(Haldane, symmetric SIAM)}.$$

The exponential makes $T_K$ range from mK to hundreds of K. Perturbation theory fails at $T_K$: the coupling flows to strong coupling, where the impurity spin binds a conduction electron into a singlet.

:::exercise Poor man's scaling
Integrate the scaling equation $dg/dl = 2g^2$ for $g = \rho J$ in $l = \ln(D_0/D)$ with fourth-order Runge–Kutta (step `dl`), starting at $g_0$, until $g\ge1$. Write `kondo_scale(g0, D0=1.0, dl=1e-3)` returning the bandwidth $D^* = D_0e^{-l^*}$ at which $g$ reaches 1, and compare with $D_0\exp[-\frac{1}{2g_0} + \frac12]$ (the analytic solution at $g = 1$).

```python starter
import numpy as np

def kondo_scale(g0, D0=1.0, dl=1e-3):
    return D0
```

```python solution
import numpy as np

def kondo_scale(g0, D0=1.0, dl=1e-3):
    f = lambda g: 2 * g * g
    g, l = g0, 0.0
    while g < 1.0:
        k1 = f(g); k2 = f(g + 0.5 * dl * k1); k3 = f(g + 0.5 * dl * k2); k4 = f(g + dl * k3)
        g_new = g + dl * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        if g_new >= 1.0:                       # interpolate the crossing inside the last step
            l += dl * (1.0 - g) / (g_new - g)
            break
        g, l = g_new, l + dl
    return D0 * np.exp(-l)
```

```python tests
import numpy as np
for g0 in (0.05, 0.1, 0.2):
    ana = np.exp(-1 / (2 * g0) + 0.5)
    check(abs(kondo_scale(g0) / ana - 1) < 1e-3, f"g0 = {g0}: D* = {kondo_scale(g0):.3e}, analytic {ana:.3e}")
check(kondo_scale(0.05) < 1e-3 * kondo_scale(0.2), "the Kondo scale is exponentially sensitive to the bare coupling")
```

**Line by line.** In logarithmic variables the flow is a simple Riccati equation with solution $g(l) = g_0/(1 - 2g_0l)$; it reaches 1 at $l^* = \frac{1}{2g_0} - \frac12$ and diverges at $l = 1/(2g_0)$, so $D^*$ and $T_K$ differ only by a constant factor. Halving $g_0$ from 0.1 to 0.05 lowers the scale by $e^5\approx150$: the reason a modest change of gate voltage (which changes $\varepsilon_d$ and hence $J$) moves $T_K$ by orders of magnitude in quantum dots.
:::

## 31.3 The Kondo fixed point and transport

Below $T_K$ the system flows to a **local Fermi liquid** (Nozières, 1974): the impurity spin is screened, and the remaining conduction electrons scatter elastically with a phase shift $\delta_\sigma$. The **Friedel sum rule** fixes it by the impurity occupation, $\delta_\sigma = \pi\langle n_{d\sigma}\rangle$, so in the local-moment regime ($\langle n_{d\sigma}\rangle = 1/2$) $\delta = \pi/2$: the maximum possible scattering. The impurity spectral function develops the **Abrikosov–Suhl (Kondo) resonance** of width $\sim T_K$ pinned at $E_F$, with its height at $\omega = 0$ fixed at $1/(\pi\Gamma)$, as for a non-interacting resonant level, plus Hubbard side peaks at $\varepsilon_d$ and $\varepsilon_d + U$.

For a quantum dot with symmetric coupling this gives perfect transmission at $T\ll T_K$:

$$G(T = 0) = \frac{2e^2}{h}\frac{4\Gamma_L\Gamma_R}{(\Gamma_L + \Gamma_R)^2}\sin^2\Big(\frac{\pi}{2}\langle n_d\rangle\Big)\quad\to\quad\frac{2e^2}{h}\ \text{(unitary limit)}.$$

In a bulk metal the same maximal scattering *increases* the resistivity (the Kondo resistance minimum); in a dot, where the impurity is the only path, it *opens* the blockade. The temperature dependence is universal, $G(T) = G_0F(T/T_K)$; a convenient empirical form fitted to NRG is $G(T) = G_0\big[1 + (2^{1/s} - 1)(T/T_K)^2\big]^{-s}$ with $s\approx0.22$ (Goldhaber-Gordon et al., PRL 1998), which also defines $T_K$ through $G(T_K) = G_0/2$. At low $T$, $G\approx G_0[1 - c(T/T_K)^2]$ (Fermi liquid); at high $T$, $G\propto1/\ln^2(T/T_K)$.

:::exercise Kondo conductance and the Friedel sum rule
Write `kondo_G(T, TK, nd=1.0, gL=1.0, gR=1.0, s=0.22)` returning $G/(2e^2/h)$ from the zero-temperature value given by the Friedel sum rule (with the coupling-asymmetry factor $4\Gamma_L\Gamma_R/(\Gamma_L + \Gamma_R)^2$) times the empirical temperature dependence.

```python starter
import numpy as np

def kondo_G(T, TK, nd=1.0, gL=1.0, gR=1.0, s=0.22):
    return 0.0
```

```python solution
import numpy as np

def kondo_G(T, TK, nd=1.0, gL=1.0, gR=1.0, s=0.22):
    G0 = 4 * gL * gR / (gL + gR) ** 2 * np.sin(np.pi * nd / 2) ** 2
    return G0 / (1 + (2 ** (1 / s) - 1) * (np.asarray(T) / TK) ** 2) ** s
```

```python tests
import numpy as np
check(abs(kondo_G(0.0, 1.0) - 1) < 1e-12, "symmetric dot, one electron: unitary limit G = 2e^2/h")
check(abs(kondo_G(1.0, 1.0) - 0.5) < 1e-12, "G(T_K) = G0 / 2 defines T_K")
check(abs(kondo_G(0.0, 1.0, nd=0.5) - 0.5) < 1e-12, "mixed valence (n_d = 1/2): sin^2(pi/4) = 1/2")
check(abs(kondo_G(0.0, 1.0, gL=1.0, gR=0.25) - 0.64) < 1e-12, "asymmetric coupling caps the conductance at 4 gL gR / (gL + gR)^2")
check(kondo_G(10.0, 1.0) < 0.25, "well above T_K the Kondo enhancement disappears")
```

**Line by line.** The Friedel sum rule ties the scattering phase shift to the impurity charge, so the zero-temperature conductance depends only on $\langle n_d\rangle$ and the coupling asymmetry: no other parameter. It is maximal at $\langle n_d\rangle = 1$ (the Kondo valley) and falls in the mixed-valence and empty-orbital regimes. Asymmetric coupling prevents perfect transmission because the Kondo resonance, while fully formed, is shared unequally between the leads. The empirical temperature dependence encodes the universal crossover; experiments plot $G/G_0$ against $T/T_K$ for different gate voltages and see one curve.
:::

:::widget kondo
:::

## 31.4 Wilson's numerical renormalisation group

Wilson (1975) solved the Kondo problem by mapping the band onto a semi-infinite **Wilson chain** with hoppings that decrease exponentially along the chain:

1. Divide the band $[-D, D]$ logarithmically, at $\pm D\Lambda^{-n}$ ($\Lambda\approx2$–3), and keep one state per interval.
2. Tridiagonalise (Lanczos) to a chain $f_0, f_1, \ldots$ with the impurity coupled to $f_0$ by $\sqrt{2\Gamma D/\pi}$ and hoppings $t_n\approx\frac{1 + \Lambda^{-1}}{2}\Lambda^{-n/2}D$.
3. Diagonalise iteratively: add one site, diagonalise, keep the lowest $N_{keep}$ states, repeat. Each step resolves an energy scale $\omega_N\sim\Lambda^{-N/2}D$ lower than the last.
4. The flow of rescaled energies shows the fixed points: free orbital → local moment → strong coupling (Kondo singlet). Thermodynamics at $T_N\sim\omega_N$, and spectral functions (with full-density-matrix NRG; Weichselbaum and von Delft 2007) follow.

NRG is the method of choice for quantum impurity problems with few channels: Kondo in dots and molecules, Fano–Kondo in STM, and DMFT at real frequencies.

## 31.5 Kondo in nanostructures, and beyond

- **Quantum dots** (Goldhaber-Gordon et al., Nature 1998; Cronenwett, Oosterkamp and Kouwenhoven, Science 1998): zero-bias peaks in $dI/dV$ in odd-$N$ diamonds; the unitary limit (van der Wiel et al., Science 2000); splitting by $2g\mu_BB$ in a field.
- **Molecules** (Park et al., Nature 2002; Liang et al., Nature 2002): Kondo in single-molecule transistors; spin-1 underscreened Kondo (Roch et al., PRL 2009); tuning $T_K$ by mechanical stretching.
- **Adatoms on surfaces** (Madhavan et al., Science 1998; Li et al., PRL 1998): Fano line shapes in STM spectra from interference between tunnelling into the resonance and into the substrate.
- **Variants**: SU(4) Kondo with orbital degeneracy (nanotubes), two-channel Kondo with non-Fermi-liquid $\sqrt T$ behaviour (Potok et al., Nature 2007; Iftikhar et al., Nature 2015), Kondo out of equilibrium (decoherence by bias), and the competition with RKKY in double dots.
- **Kondo lattice and heavy fermions**: a lattice of moments (Ce, Yb, U compounds) gives coherent heavy bands with masses up to 1000 $m_e$, competing with magnetic order (Doniach phase diagram) and hosting quantum criticality and unconventional superconductivity (Module 33).

:::quiz multi
Which statements are correct?
- [x] The Kondo temperature depends exponentially on $U/\Gamma$
- [x] At $T\ll T_K$ a symmetric quantum dot with one electron has $G = 2e^2/h$
- [ ] The Kondo resonance sits at the energy of the bare level $\varepsilon_d$
- [x] In a bulk metal, Kondo scattering increases the resistivity at low temperature
> The Abrikosov–Suhl resonance is pinned at the Fermi level; the bare level appears as a broad Hubbard peak at $\varepsilon_d$. The same unitary scattering that blocks bulk conduction opens the only path through a dot.
:::

## Challenge questions

1. **Why does Hartree–Fock give a moment but the exact solution does not?** Explain in terms of time scales.

:::answer Answer
Hartree–Fock is static: it chooses $\langle n_\uparrow\rangle\neq\langle n_\downarrow\rangle$ and freezes it forever. In reality the moment flips by virtual charge fluctuations (spin-flip cotunnelling) at a rate that grows as temperature decreases (the renormalised $J$); below $T_K$ it flips faster than $\hbar/k_BT$ and the time-averaged moment vanishes, replaced by a singlet. HF is a fair description above $T_K$ (a fluctuating moment looks static on short time scales) and fails below it.
:::

2. **Fermi-liquid coefficient.** The low-temperature conductance follows $G = G_0[1 - c_T(T/T_K)^2]$. Use the empirical formula to find $c_T$ for $s = 0.22$.

:::answer Answer
Expand $[1 + (2^{1/s} - 1)x^2]^{-s}\approx1 - s(2^{1/s} - 1)x^2$. With $s = 0.22$, $2^{1/0.22} = 2^{4.545}\approx23.35$, so $c_T\approx0.22\times22.35\approx4.9$. NRG gives $c_T = \pi^4/16\approx6.1$ when $T_K$ is defined by the Wilson susceptibility rather than $G(T_K) = G_0/2$; definitions of $T_K$ differ by factors of order one, which matters when comparing papers.
:::

3. **Gate dependence of $T_K$.** In a dot with $U = 2$ meV and $\Gamma = 0.3$ meV, estimate how much $T_K$ changes between the middle of the Kondo valley and a point 0.5 meV away from it.

:::answer Answer
Use $T_K\propto\exp\big[\frac{\pi\varepsilon_d(\varepsilon_d + U)}{2\Gamma U}\big]$ (Haldane's general form). At the valley centre $\varepsilon_d = -U/2 = -1$ meV: exponent $\frac{\pi(-1)(1)}{2\times0.3\times2} = -2.62$. At $\varepsilon_d = -0.5$ meV: $\frac{\pi(-0.5)(1.5)}{1.2} = -1.96$. Ratio $e^{0.66}\approx1.9$: $T_K$ almost doubles; closer to the charge-degeneracy points the increase is much faster, which is why the Kondo ridge in $G(V_g)$ is lowest in the middle of the valley.
:::

## Plan your project: a numerical renormalisation group for the Anderson model

You will implement Wilson's NRG for the symmetric Anderson model on a flat band ($D = 1$, $\Gamma = 0.025$, $\Lambda = 2.5$, 150 kept states) and compute the impurity contribution to $T\chi(T)$, which should go from $1/8$ (free orbital) towards $1/4$ (local moment) and then to 0 (Kondo singlet). From $T\chi_{imp}(T_K) = 0.07$ you will extract $T_K$ for $U = 0.2$, 0.3, 0.4 and verify the exponent $\pi U/8\Gamma$.

**What to build.**

1. Operators for one spinful site ($|0\rangle, |\!\uparrow\rangle, |\!\downarrow\rangle, |\!\uparrow\downarrow\rangle$): $c_\uparrow$, $c_\downarrow$ (with the on-site sign), the parity $P$ and $s_z$.
2. The Wilson-chain hoppings $t_n$ and the impurity coupling $\sqrt{2\Gamma/\pi}$.
3. The iteration: $H_{N+1} = H_N\otimes1 + t_N\sum_\sigma(f_{N\sigma}^\dagger f_{N+1,\sigma} + \text{h.c.})$, with new-site operators carrying the parity string of the old block; diagonalise, shift the ground state to zero, keep $N_{keep}$ states without splitting degenerate multiplets, and transform $f_{N+1}$, $P$, $S_z$ to the kept basis.
4. $T\chi = \langle S_z^2\rangle_{T_N}$ at $T_N = \omega_N/\bar\beta$ ($\bar\beta = 0.75$) for the chain with and without the impurity; the difference is $T\chi_{imp}$, averaged over consecutive (even/odd) iterations.

**Plan before you code.** Why does the chain resolve exponentially small energies? Why must the parity string be included? Why subtract the free chain?

**Milestones.** (1) Site operators and anticommutation checks. (2) The free chain. (3) The impurity flow. (4) $T_K(U)$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def site_ops():
    cu = np.zeros((4, 4)); cd = np.zeros((4, 4))
    cu[0, 1] = 1; cu[2, 3] = 1                   # c_up|up> = |0>, c_up|updn> = |dn>
    cd[0, 2] = 1; cd[1, 3] = -1                  # c_dn|dn> = |0>, c_dn|updn> = -|up> (passes the up electron)
    return cu, cd, np.diag([1.0, -1, -1, 1]), np.diag([0, 0.5, -0.5, 0])

def nrg(U, Gamma, Lam=2.5, Nmax=40, Nkeep=150, impurity=True):
    cu, cd, P, sz = site_ops()
    n = np.arange(Nmax + 2)
    t = (1 + 1 / Lam) / 2 * (1 - Lam ** (-n - 1)) / np.sqrt((1 - Lam ** (-2 * n - 1)) * (1 - Lam ** (-2 * n - 3))) * Lam ** (-n / 2)
    if impurity:
        H = -U / 2 * (cu.T @ cu + cd.T @ cd) + U * (cu.T @ cu) @ (cd.T @ cd)      # symmetric Anderson impurity
        couplings = [np.sqrt(2 * Gamma / np.pi)] + list(t)
    else:
        H = np.zeros((4, 4)); couplings = list(t)[:Nmax + 1]                    # the bare chain starts at f_0
    w, Uv = np.linalg.eigh(H)
    H = np.diag(w); ops = [Uv.T @ cu @ Uv, Uv.T @ cd @ Uv]; Pt = Uv.T @ P @ Uv; Sz = Uv.T @ sz @ Uv
    out = []
    for N in range(len(couplings) - 1):
        d = len(H); I4 = np.eye(4)
        Hn = np.kron(H, I4)
        new = [np.kron(Pt, cu), np.kron(Pt, cd)]                                 # Jordan-Wigner string through the block
        for o, on in zip(ops, new):
            hop = couplings[N] * (np.kron(o.T, I4) @ on)
            Hn += hop + hop.T
        Szn = np.kron(Sz, I4) + np.kron(np.eye(d), sz)
        w, Uv = np.linalg.eigh(Hn); w -= w[0]
        T = couplings[N + 1] / 0.75                                              # temperature resolved at this step
        b = np.exp(-w / T)
        Szd = Uv.T @ Szn @ Uv
        out.append((T, np.sum(b * np.einsum("ij,ji->i", Szd, Szd)) / b.sum()))   # T chi = <Sz^2>
        k = min(Nkeep, len(w))
        while k < len(w) and w[k] - w[k - 1] < 1e-9:                             # keep whole multiplets
            k += 1
        Uk = Uv[:, :k]
        H = np.diag(w[:k]); ops = [Uk.T @ on @ Uk for on in new]
        Pt = Uk.T @ np.kron(Pt, P) @ Uk; Sz = Uk.T @ Szn @ Uk
    return np.array(out)

def t_chi_imp(a, b):
    Tb, cb = b[::-1, 0], b[::-1, 1]
    ci = np.array([c - np.interp(np.log(T), np.log(Tb), cb) for T, c in a])
    return np.sqrt(a[1:, 0] * a[:-1, 0]), 0.5 * (ci[1:] + ci[:-1])          # even/odd average

free = nrg(0, 0, impurity=False)
TKs = {}
for U in (0.2, 0.3, 0.4):
    T, c = t_chi_imp(nrg(U, 0.025), free)
    if U == 0.3:
        for i in range(0, len(T), 4):
            print(f"   T = {T[i]:.2e}   T chi_imp = {c[i]:+.4f}")
    j = np.where((c < 0.07) & (np.arange(len(c)) > 5))[0][0]
    TKs[U] = np.exp(np.interp(0.07, [c[j], c[j - 1]], [np.log(T[j]), np.log(T[j - 1])]))
    print(f"U = {U}: T_K(NRG) = {TKs[U]:.2e},  Haldane estimate {np.sqrt(U * 0.025 / 2) * np.exp(-np.pi * U / 0.2 + np.pi * 0.025 / (2 * U)):.2e}")
slope = np.log(TKs[0.2] / TKs[0.4]) / 0.2
print(f"d ln T_K / dU = -{slope:.2f}  (theory: pi / (8 Gamma) = {np.pi / 0.2:.2f}, plus a small correction)")
```

**Site operators.** With the order ↑ before ↓ inside a site, $c_\downarrow$ acting on a doubly occupied site passes the ↑ electron and picks up a minus sign. Operators of the new site in the enlarged space are $P_{block}\otimes c$: the parity string makes operators on different sites anticommute, as fermions must.

**Wilson chain.** The hoppings fall as $\Lambda^{-n/2}$: each new site introduces an energy scale smaller by $\sqrt\Lambda\approx1.6$, so 40 iterations reach $10^{-8}D$. Diagonalising the enlarged block and keeping only the lowest 150 states is justified because high-energy states barely affect much lower scales: the essence of the renormalisation group.

**Thermodynamics.** At step $N$ the spectrum is accurate at energies of order $t_N$, so the susceptibility is evaluated at $T_N = t_N/\bar\beta$. Subtracting the bare chain at the same temperature isolates the impurity, and averaging consecutive steps removes the even/odd oscillations of the discretised chain.

**Results.** For $U = 0.3$, $T\chi_{imp}$ starts near 0.07–0.14 at high temperature, rises towards the local-moment value $1/4$ (reaching about 0.19 for these moderate $U/\Gamma$) and falls to zero below $T_K\approx2\times10^{-4}$: the moment is screened. The extracted $T_K$ falls from about $8\times10^{-4}$ to $4\times10^{-5}$ as $U$ goes from 0.2 to 0.4, with $d\ln T_K/dU\approx-15.7$, matching $\pi/8\Gamma = 15.7$. The prefactor differs from Haldane's estimate by a factor of 3–4, partly from the definition of $T_K$ and partly from the discretisation (the "$A_\Lambda$" correction of the hybridisation). This 60-line code is a real NRG; production codes add quantum numbers (charge, spin) for speed, the full density matrix for spectral functions, and z-averaging.
:::

## The research frontier

- **Nonequilibrium Kondo**: the Kondo effect at bias voltages comparable to $T_K$ and in time-dependent driving, with tensor-network, QMC and functional-RG methods; current-induced decoherence and nonequilibrium spectral functions.
- **Multichannel and exotic Kondo**: charge-Kondo circuits realising two- and three-channel Kondo with fractional entropies (Iftikhar et al., Science 2018), topological Kondo with Majorana islands, and Kondo in flat-band and moiré systems.
- **Kondo lattice and quantum criticality**: Kondo breakdown at heavy-fermion quantum critical points, strange-metal transport and the role of Kondo physics in moiré and kagome metals.
- **Kondo with spin–orbit and magnetic anisotropy**: adatoms with large anisotropy, Kondo screening of molecular magnets, and interplay with superconductivity (Yu–Shiba–Rusinov states).

**Read next.** Hewson, *The Kondo Problem to Heavy Fermions* (CUP, 1993). Bulla, Costi and Pruschke, "Numerical renormalization group method for quantum impurity systems", *Rev. Mod. Phys.* 80, 395 (2008). Pustilnik and Glazman, "Kondo effect in quantum dots", *J. Phys.: Condens. Matter* 16, R513 (2004). Wilson, *Rev. Mod. Phys.* 47, 773 (1975).
