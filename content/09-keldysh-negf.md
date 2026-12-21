---
title: "Nonequilibrium Green's Functions: the Keldysh Formalism"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 10 h
summary: Green's functions out of equilibrium. Why equilibrium many-body theory fails under bias; the Keldysh contour and contour-ordered Green's functions; the lesser and greater functions and what they measure; Langreth rules for products on the contour; the Keldysh equation G< = G^R Σ< G^A and the nonequilibrium density matrix; lead self-energies out of equilibrium; the Meir–Wingreen current formula for interacting regions and its reduction to Landauer; conserving approximations; and time-dependent transport and the Kadanoff–Baym equations. Project - a self-consistent molecular level under bias: charging, level pinning and the I–V curve with a Hartree self-energy.
---

Equilibrium Green's functions describe a system that has relaxed to the Gibbs state of its Hamiltonian. A biased device is not in such a state: electrons from the left reservoir arrive with the left Fermi distribution and from the right with the right one, and the steady state is a nonequilibrium state carrying a current. Its occupations are not given by any single Fermi function. The **nonequilibrium Green's function** (NEGF) formalism of Schwinger (1961), Kadanoff and Baym (1962) and Keldysh (1965) handles this. It is the theoretical engine of DFT+NEGF device simulation (Module 22), inelastic transport (Module 24), and transport through interacting quantum dots (Modules 30–31).

## 9.1 Why equilibrium theory fails

Equilibrium many-body theory uses a trick: the state at $t = +\infty$ evolves adiabatically from the state at $t = -\infty$ and returns to it up to a phase (Gell-Mann–Low). This lets time-ordered products be evaluated with a single time axis. Out of equilibrium, after a bias is switched on or with a time-dependent drive, the state at $+\infty$ is not related to the initial one, and the trick fails. Keldysh's solution: never go to $+\infty$ on its own. Evolve from the initial time to the time of interest **and back**, on a closed time path.

## 9.2 The Keldysh contour and the four Green's functions

On the contour $\mathcal C$ running from $t_0$ to $+\infty$ (forward branch) and back to $t_0$ (backward branch), define the contour-ordered Green's function

$$G(\tau, \tau') = -\frac{i}{\hbar}\big\langle T_{\mathcal C}\,c(\tau)c^\dagger(\tau')\big\rangle,$$

where $T_{\mathcal C}$ orders operators along the contour. Depending on which branch $\tau$ and $\tau'$ sit on, it reduces to four real-time functions, of which two are independent physical quantities:

$$G^<_{ij}(t, t') = \frac{i}{\hbar}\langle c_j^\dagger(t')c_i(t)\rangle,\qquad G^>_{ij}(t, t') = -\frac{i}{\hbar}\langle c_i(t)c_j^\dagger(t')\rangle,$$

$$G^R = \theta(t - t')\big[G^> - G^<\big],\qquad G^A = -\theta(t' - t)\big[G^> - G^<\big],\qquad G^R - G^A = G^> - G^<.$$

- $G^<$ (**lesser**) is the occupied-state correlation: its equal-time value is the density matrix, $\rho_{ij}(t) = \langle c_j^\dagger(t)c_i(t)\rangle = -i\hbar G^<_{ij}(t, t)$. In energy space, $-iG^<(E) = $ "electron spectral density": where the electrons are.
- $G^>$ (**greater**) is the empty-state correlation: where the holes are.
- $A = i(G^R - G^A) = i(G^> - G^<)$: where the states are.

In **equilibrium**, the **fluctuation–dissipation theorem** fixes the occupation: $-iG^<(E) = A(E)f(E)$ and $iG^>(E) = A(E)[1 - f(E)]$. Out of equilibrium $G^<$ is an independent quantity that must be computed, and $-iG^<(E)/A(E)$ defines a nonequilibrium distribution that need not be a Fermi function.

:::quiz multi
Which statements about $G^<$ are correct?
- [x] $-i\hbar G^<_{ii}(t, t)$ is the occupation of orbital $i$ at time $t$
- [x] In equilibrium, $-iG^<(E) = A(E)f(E)$
- [ ] $G^<$ is determined by $G^R$ alone, also out of equilibrium
- [x] Out of equilibrium, $-iG^<(E)/A(E)$ can have two steps, at $\mu_L$ and $\mu_R$
> $G^<$ is the density matrix at equal times. Its relation to $G^R$ via $f(E)$ holds only in equilibrium; out of equilibrium it carries the extra information about which states are filled. A level coupled to two reservoirs at different potentials has an occupation function that is a weighted average of $f_L$ and $f_R$, with two steps (Section 9.5).
:::

## 9.3 Langreth rules

Equations on the contour look like equilibrium equations, e.g. the Dyson equation $G = G_0 + G_0\Sigma G$ with contour integrals. To turn them into real-time equations one needs the components of a contour product $C = AB$ (Langreth, 1976):

$$C^R = A^RB^R,\qquad C^A = A^AB^A,\qquad C^< = A^RB^< + A^<B^A,\qquad C^> = A^RB^> + A^>B^A,$$

and for a triple product $D = ABC$, $D^< = A^RB^RC^< + A^RB^<C^A + A^<B^AC^A$. In a steady state, all functions depend on $t - t'$ only and products become products in energy space.

Applying the rules to the Dyson equation gives the two working equations of NEGF:

$$\boxed{\ G^R = \big[E - H - \Sigma^R\big]^{-1},\qquad G^< = G^R\,\Sigma^<\,G^A\ }$$

The second is the **Keldysh equation** (in a steady state, once initial correlations have died out). Everything that fills the device enters through the lesser self-energy $\Sigma^<$.

## 9.4 Leads out of equilibrium

Each lead is an ideal reservoir in its own equilibrium, with chemical potential $\mu_\alpha$ and temperature $T_\alpha$. Its surface Green's function obeys the equilibrium relation, $g_\alpha^< = -f_\alpha(g_\alpha^R - g_\alpha^A)$, and the Langreth rules applied to $\Sigma_\alpha = Vg_\alpha V^\dagger$ give

$$\Sigma^<_\alpha(E) = i\,f_\alpha(E)\,\Gamma_\alpha(E),\qquad \Sigma^>_\alpha(E) = -i\,[1 - f_\alpha(E)]\,\Gamma_\alpha(E).$$

For a non-interacting device the Keldysh equation then reads

$$-iG^<(E) = G^R\big[\Gamma_Lf_L + \Gamma_Rf_R\big]G^A = A_L(E)f_L(E) + A_R(E)f_R(E),\qquad A_\alpha = G^R\Gamma_\alpha G^A,$$

where $A_L$ and $A_R$ are the parts of the spectral function filled from each lead ($A_L + A_R = A$). The nonequilibrium **density matrix** follows by integration:

$$\rho = \int\frac{dE}{2\pi}\big[A_L(E)f_L(E) + A_R(E)f_R(E)\big].$$

This is the quantity that DFT+NEGF codes compute at every self-consistency step under bias, in place of the equilibrium $\rho = \int\frac{dE}{2\pi}A(E)f(E)$ (Module 22).

:::widget negflevel
:::

:::exercise Nonequilibrium occupation of a level
A single level $\varepsilon_0$ is coupled to two wide-band leads with broadenings $\Gamma_L$, $\Gamma_R$ at chemical potentials $\pm V/2$ and temperature $k_BT$. Write `occupation(e0, gL, gR, V, kT)` returning the occupation per spin $n = \int\frac{dE}{2\pi}\frac{\Gamma_Lf_L + \Gamma_Rf_R}{(E - \varepsilon_0)^2 + \Gamma^2/4}$ by numerical integration on a fine grid (wide enough to contain the Lorentzian tails: use $\pm 200\Gamma$ around the level and the bias window), and `occupation_T0(e0, gL, gR, V)` returning the closed form at $T = 0$:
$n = \sum_\alpha\frac{\Gamma_\alpha}{\Gamma}\Big[\frac12 + \frac1\pi\arctan\frac{\mu_\alpha - \varepsilon_0}{\Gamma/2}\Big]$.

```python starter
import numpy as np

def occupation(e0, gL, gR, V, kT):
    return 0.5

def occupation_T0(e0, gL, gR, V):
    return 0.5
```

```python solution
import numpy as np

def fermi(E, mu, kT):
    return 1.0 / (np.exp(np.clip((E - mu) / kT, -700, 700)) + 1.0)

def occupation(e0, gL, gR, V, kT):
    G = gL + gR
    lo = min(e0, -V / 2) - 200 * G - 20 * kT
    hi = max(e0, V / 2) + 200 * G + 20 * kT
    E = np.linspace(lo, hi, 400001)
    A_lor = 1.0 / ((E - e0) ** 2 + G * G / 4)
    integrand = (gL * fermi(E, V / 2, kT) + gR * fermi(E, -V / 2, kT)) * A_lor
    return float(np.trapezoid(integrand, E) / (2 * np.pi))

def occupation_T0(e0, gL, gR, V):
    G = gL + gR
    n = 0.0
    for g, mu in ((gL, V / 2), (gR, -V / 2)):
        n += g / G * (0.5 + np.arctan((mu - e0) / (G / 2)) / np.pi)
    return float(n)
```

```python tests
import numpy as np
check_close(occupation_T0(0.0, 0.1, 0.1, 0.0), 0.5, "level at mu: half filled")
check_close(occupation_T0(0.0, 0.1, 0.1, 2.0), 0.5, "level inside a large symmetric bias window: half filled")
check_close(occupation_T0(0.0, 0.3, 0.1, 40.0), 0.75, "asymmetric coupling: n -> GammaL/Gamma when the level is deep inside the window", tol=0.01)
check_close(occupation(0.2, 0.05, 0.05, 0.6, 0.001), occupation_T0(0.2, 0.05, 0.05, 0.6), "numerical integral agrees with the T = 0 formula", tol=2e-3)
check(occupation(1.0, 0.01, 0.01, 0.0, 0.025) < 0.01, "a level far above mu is empty")
```

**Line by line.** The occupation is the integral of $-iG^<$ over energy, and for one level $-iG^< = |G|^2(\Gamma_Lf_L + \Gamma_Rf_R)$ with $|G|^2$ a Lorentzian of half-width $\Gamma/2$. The grid must reach far into the Lorentzian tails because they decay only as $1/E^2$: at $\pm200\Gamma$ the missing weight is about $1/(200\pi)$ of each lead's contribution, about 0.2 %. At $T = 0$ each Fermi function cuts the Lorentzian at $\mu_\alpha$, and $\int_{-\infty}^{\mu}\frac{dE}{2\pi}\frac{\Gamma}{(E - \varepsilon_0)^2 + \Gamma^2/4} = \frac12 + \frac1\pi\arctan\frac{\mu - \varepsilon_0}{\Gamma/2}$. A level deep inside the bias window is filled from the left and emptied to the right, so $n\to\Gamma_L/\Gamma$: a "leaky bucket" whose level depends on the ratio of the input and output rates.
:::

## 9.5 The current: Meir–Wingreen and Landauer

The current from lead $\alpha$ into the device is minus the rate of change of the lead's electron number, $I_\alpha = -e\frac{d}{dt}\langle\hat N_\alpha\rangle$, which the equation of motion expresses through the mixed lead–device lesser function. Eliminating the lead with the Langreth rules gives the **Meir–Wingreen formula** (1992), valid for an **interacting** device:

$$I_\alpha = \frac{ie}{h}\int dE\ \mathrm{Tr}\Big\{\Gamma_\alpha(E)\big[G^<(E) + f_\alpha(E)\big(G^R(E) - G^A(E)\big)\big]\Big\}\quad(\text{per spin}),$$

where $G$ is the full device Green's function including interactions. It is exact, but needs $G^<$ and $G^R$ of the interacting device, which must be approximated (Modules 24, 30–31). For a **non-interacting** device, substituting $G^< = iG^R(\Gamma_Lf_L + \Gamma_Rf_R)G^A$ and $G^R - G^A = -iG^R(\Gamma_L + \Gamma_R)G^A$ gives

$$I_L = \frac{e}{h}\int dE\ \mathrm{Tr}\big[\Gamma_LG^R\Gamma_RG^A\big]\big(f_L - f_R\big),$$

the **Landauer formula with the Caroli transmission**, now derived rigorously, including the case where $H$ depends on the bias through self-consistency. When the coupling to both leads is proportional ($\Gamma_L = \lambda\Gamma_R$), Meir–Wingreen simplifies to a Landauer-like form with the interacting spectral function, $I = \frac{e}{h}\int dE\,\mathrm{Tr}\big[\frac{\Gamma_L\Gamma_R}{\Gamma_L + \Gamma_R}A(E)\big](f_L - f_R)$: the basis of Kondo transport (Module 31).

:::quiz single
For a non-interacting single level with $\Gamma_L = \Gamma_R = \Gamma/2$, what does Meir–Wingreen give for the current at large bias, with the level deep inside the window?
- [x] $I = \frac{e}{\hbar}\frac{\Gamma_L\Gamma_R}{\Gamma_L + \Gamma_R}$ per spin, independent of $V$
- [ ] $I = \frac{e^2}{h}V$, Ohmic
- [ ] $I = 0$: a level cannot carry current at large bias
- [ ] $I\propto\Gamma^2V$
> Integrating the Breit–Wigner transmission over the whole Lorentzian gives $\frac{e}{h}\cdot2\pi\frac{\Gamma_L\Gamma_R}{\Gamma_L + \Gamma_R} = \frac e\hbar\frac{\Gamma_L\Gamma_R}{\Gamma_L+\Gamma_R}$: the sequential rate formula $e/(1/\gamma_L + 1/\gamma_R)$ with $\gamma = \Gamma/\hbar$. It saturates once the whole resonance is in the window. This matches the resonant-level widget of Module 06.
:::

## 9.6 Conserving approximations and self-consistency

Interactions enter through $\Sigma^R$ and $\Sigma^<$, which must be approximated. Not every approximation conserves particle number: the current into the device must equal the current out. Baym and Kadanoff (1961) showed that self-energies obtained as functional derivatives of a functional $\Phi[G]$, $\Sigma = \delta\Phi/\delta G$, with $G$ computed **self-consistently**, conserve particle number, energy and momentum. Hartree–Fock, the self-consistent second Born approximation, GW and the self-consistent Born approximation for phonons (Module 24) are all "$\Phi$-derivable"; non-self-consistent perturbation theory generally is not, and gives currents that differ between the two leads.

The simplest interacting self-energy is the **Hartree** term, a mean-field potential from the device's own charge:

$$\Sigma_H = U\,(n - n_0),\qquad n = \int\frac{dE}{2\pi}(-i)G^<(E).$$

Under bias, the charge $n(V)$ changes, which shifts the level, which changes the charge: the device's electrostatics must be solved self-consistently with its occupation. In real devices this is the Poisson equation (Module 10), and in DFT+NEGF the Hartree and exchange-correlation potentials of DFT (Module 22).

## 9.7 Time-dependent transport

Without the steady-state assumption, the functions depend on two times and obey the **Kadanoff–Baym equations**, $i\hbar\partial_tG(t, t') = H(t)G + \int_{\mathcal C}\Sigma G$, integro-differential equations on the two-time plane. Two practical routes:

- **Jauho–Wingreen–Meir** (1994): for non-interacting devices with time-dependent level energies and lead potentials, the current follows from $G^R(t, t')$ in closed form, describing photon-assisted tunnelling and transient currents after a bias step.
- **Generalised Kadanoff–Baym ansatz** (GKBA) and wave-function methods (tKwant): reduce the cost from $O(N_t^3)$ to $O(N_t)$ or $O(N_t^2)$ for time evolution after a quench or under a pulse, used for ultrafast electronics and transient spectroscopy (Module 25).

## Challenge questions

1. **Current conservation.** For a non-interacting device, show that $I_L = -I_R$ follows from the Keldysh equation.

:::answer Answer
For a non-interacting device $I_L\propto\int\mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger](f_L - f_R)$ and $I_R\propto\int\mathrm{Tr}[\Gamma_RG\Gamma_LG^\dagger](f_R - f_L)$, so we need $\mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger] = \mathrm{Tr}[\Gamma_RG\Gamma_LG^\dagger]$. The Dyson equation gives the identity $G\Gamma G^\dagger = G^\dagger\Gamma G = A$ with $\Gamma = \Gamma_L + \Gamma_R$. Then $\mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger] = \mathrm{Tr}[\Gamma_LA] - \mathrm{Tr}[\Gamma_LG\Gamma_LG^\dagger]$, and by cyclicity $\mathrm{Tr}[\Gamma_RG\Gamma_LG^\dagger] = \mathrm{Tr}[\Gamma_LG^\dagger\Gamma_RG] = \mathrm{Tr}[\Gamma_LA] - \mathrm{Tr}[\Gamma_LG^\dagger\Gamma_LG]$. The last traces are equal ($\mathrm{Tr}[\Gamma_LG\Gamma_LG^\dagger] = \mathrm{Tr}[G^\dagger\Gamma_LG\Gamma_L]$). Hence $I_L = -I_R$.
:::

2. **The occupation function.** Show that for a single level $-iG^<(E)/A(E) = \frac{\Gamma_Lf_L + \Gamma_Rf_R}{\Gamma_L + \Gamma_R}$. Sketch it at $T = 0$ for $\Gamma_L = 3\Gamma_R$ and bias $V$.

:::answer Answer
$-iG^< = |G|^2(\Gamma_Lf_L + \Gamma_Rf_R)$ and $A = |G|^2(\Gamma_L + \Gamma_R)$, so the ratio is the weighted average of the two Fermi functions. At $T = 0$ with $\mu_L > \mu_R$: it is 1 below $\mu_R$, $\Gamma_L/\Gamma = 0.75$ between $\mu_R$ and $\mu_L$, and 0 above $\mu_L$. A double-step distribution of this kind was measured directly with tunnelling spectroscopy on mesoscopic wires (Pothier et al., *PRL* 1997), and is what inelastic scattering relaxes toward a Fermi function.
:::

3. **Why must $\Sigma$ be self-consistent to conserve current?** Give a one-sentence argument.

:::answer Answer
Conservation laws follow from symmetries of $\Phi[G]$; the derivation requires $\Sigma$ to be evaluated with the same $G$ that it produces, so that the continuity equation derived from the equation of motion for $G$ holds exactly. With a non-self-consistent $\Sigma[G_0]$, the device's $G$ and its $\Sigma$ are inconsistent, and the charge balance between in-flowing and out-flowing currents is violated at the order of the neglected terms.
:::

## Plan your project: a self-consistent molecular level under bias

You will compute the I–V curve of a single molecular level whose energy depends on its own charge (a Hartree self-energy), as in Datta's model of molecular conduction, and see how charging changes the current: the level is pulled into or held out of the bias window, the current step is broadened and shifted, and the I–V becomes asymmetric for asymmetric coupling.

**What to build.**

1. A level $\varepsilon_0 = 0.2$ eV above $\mu = 0$, broadenings $\Gamma_L$, $\Gamma_R$, temperature $k_BT = 0.025$ eV, and a charging energy $U$ (eV per electron).
2. The self-consistent loop at each bias: $\varepsilon = \varepsilon_0 + \eta_VV + U(n - n_0)$, with $n$ the nonequilibrium occupation from the Keldysh equation (both spins), $n_0$ the equilibrium occupation, and $\eta_V$ the fraction of the bias that shifts the level (0 for a level fixed to the right lead's potential, here use the symmetric choice and $\eta_V = 0$ with $\mu_{L,R} = \pm V/2$).
3. The current from the Landauer formula with the self-consistent level, for $U = 0$, $0.5$ and $1$ eV, and symmetric versus asymmetric coupling.

**Plan before you code.** Why does charging delay the current onset? Why does mixing help convergence? How would you detect a bistable (hysteretic) solution?

**Milestones.** (1) Occupation and current for a fixed level. (2) The SCF loop with mixing and a convergence check. (3) I–V for several $U$. (4) Asymmetry from $\Gamma_L\neq\Gamma_R$.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

kT, e0 = 0.025, 0.2
E = np.linspace(-3, 3, 30001)

def fermi(E, mu):
    return 1.0 / (np.exp(np.clip((E - mu) / kT, -700, 700)) + 1.0)

def occupation_and_current(eps, gL, gR, V):
    G = gL + gR
    A = G / ((E - eps) ** 2 + G * G / 4)                 # spectral function of the level
    fL, fR = fermi(E, V / 2), fermi(E, -V / 2)
    n = 2 * np.trapezoid((gL * fL + gR * fR) / G * A, E) / (2 * np.pi)       # both spins
    T = gL * gR / ((E - eps) ** 2 + G * G / 4)
    I = 77.48 * np.trapezoid(T * (fL - fR), E)          # uA: (2e/h) int T (fL - fR) dE, with 2e/h = 77.48 uA per V
    return n, I

def solve(V, U, gL, gR, n0, tol=1e-7):
    """Self-consistent level: find eps with eps = e0 + U (n(eps) - n0).
    F(eps) = eps - e0 - U (n(eps) - n0) increases monotonically (n falls as the level rises), so bisection always converges."""
    F = lambda eps: eps - e0 - U * (occupation_and_current(eps, gL, gR, V)[0] - n0)
    lo, hi = e0 - 2 * U - 1, e0 + 2 * U + 1
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if F(mid) > 0:
            hi = mid
        else:
            lo = mid
    eps = 0.5 * (lo + hi)
    n, I = occupation_and_current(eps, gL, gR, V)
    return eps, n, I

Vs = np.linspace(-1.2, 1.2, 25)
for gL, gR in ((0.01, 0.01), (0.018, 0.002)):
    n0 = occupation_and_current(e0, gL, gR, 0.0)[0]
    print(f"Gamma_L = {gL}, Gamma_R = {gR}, equilibrium n0 = {n0:.4f}")
    for U in (0.0, 0.5, 1.0):
        row = [solve(V, U, gL, gR, n0)[2] for V in Vs]
        print(f"  U = {U}: I(V) uA at V = -1.2 ... 1.2 ->", " ".join(f"{i:6.2f}" for i in row[::3]))
```

**Spectral function and occupation.** For a single level the Keldysh equation gives $-iG^< = A(\Gamma_Lf_L + \Gamma_Rf_R)/\Gamma$; integrating and multiplying by 2 for spin gives $n$. The current uses the Breit–Wigner transmission in the Landauer formula with $2e/h = 77.48\,\mu$A/V (both spins). Once the whole resonance is inside the window it should saturate at $\frac{2e}{\hbar}\frac{\Gamma_L\Gamma_R}{\Gamma} = 2\pi\times77.48\,\mu\mathrm{A/V}\times0.005\,\mathrm{V} = 2.43\,\mu$A for $\Gamma_{L,R} = 0.01$ eV.

**SCF loop.** The level position depends on the charge through $U(n - n_0)$, and the charge depends on the level. A direct substitution $\varepsilon\leftarrow\varepsilon_0 + U(n - n_0)$ oscillates and diverges when $U$ times the slope $|dn/d\varepsilon|$ exceeds 1 (here $U = 1$ eV against a level width of 20 meV), and even simple mixing needs a tiny mixing fraction. For one unknown, bisection on the monotonic function $F(\varepsilon)$ is foolproof. With many unknowns (a density on a grid), DFT+NEGF codes use Pulay or Broyden mixing for the same reason (Module 20).

**Results.** Without charging ($U = 0$) the current rises in one step when a chemical potential crosses the level, at $|V| = 2\varepsilon_0 = 0.4$ V, and saturates at 2.43 μA. With $U > 0$, as soon as the level starts to fill it is pushed up, away from $\mu_L$: the onset is delayed and the step is stretched over a bias range of order $U\Delta n$ (with $U = 1$ eV the current has reached only 1.06 μA at 1.2 V), because the level must be dragged through the window as it charges. For **asymmetric coupling** the I–V is asymmetric: when electrons enter through the strongly coupled lead and leave through the weak one, the level fills ($n\to\Gamma_L/\Gamma\approx0.9$ per spin) and charging shifts it strongly; for the opposite polarity it stays nearly empty and barely shifts. At $U = 1$ eV the current is 0.22 μA at $+1.2$ V but 0.86 μA at $-1.2$ V, a rectification ratio of 4 from a perfectly symmetric level position. This rectification from charging is the mechanism behind many molecular-diode observations, and it is captured only by a self-consistent NEGF calculation.
:::

## The research frontier

- **Time-dependent NEGF for ultrafast transport**: GKBA-based methods now simulate femtosecond pulses in nanostructures and molecular junctions with GW-level self-energies (Schlünzen et al., *PRL* 2020).
- **NEGF for strongly correlated devices**: combining Keldysh with DMFT and tensor networks to describe nonequilibrium Mott and Kondo physics (Aoki et al., *Rev. Mod. Phys.* 2014).
- **Quantum thermodynamics**: NEGF descriptions of heat engines, refrigerators and fluctuation theorems at the nanoscale (Esposito, Ochoa and Galperin, *PRB* 2015).

**Read next.** Haug and Jauho, *Quantum Kinetics in Transport and Optics of Semiconductors* (Springer, 2008), Chapters 4 and 12. Stefanucci and van Leeuwen, *Nonequilibrium Many-Body Theory of Quantum Systems* (Cambridge, 2013). Datta, *Quantum Transport: Atom to Transistor*, Chapters 1 and 9. Meir and Wingreen, *PRL* 68, 2512 (1992).
