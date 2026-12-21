---
title: "Transport in Correlated Metals: Fermi Liquids, Bad Metals, Strange Metals and Electron Hydrodynamics"
part: Part V · Strongly Correlated Transport
focus: ★★ Important
time: 8 h
summary: What happens to resistivity when interactions dominate. Landau Fermi-liquid theory and the T² law, why Umklapp is needed, the Kadowaki–Woods ratio; heavy-fermion metals; the Mott–Ioffe–Regel limit and bad metals; strange metals with T-linear resistivity, Planckian dissipation and quantum criticality; Hall angle, optical sum rules and Wiedemann–Franz violations; hydrodynamic electron flow, Poiseuille profiles, the Gurzhi effect and negative nonlocal resistance in ultraclean conductors. Project - a Boltzmann solver for a narrow channel that crosses from ballistic to hydrodynamic to Ohmic flow and shows the Gurzhi effect.
---

Module 24 explained the resistivity of simple metals by phonons. In correlated metals, electron–electron scattering dominates, sometimes producing behaviour that defies the quasiparticle picture altogether. This module collects the experimental phenomenology that any theory of correlated transport must explain, and the theoretical frameworks: Fermi-liquid theory, its breakdown near quantum critical points, the bounds on scattering, and the hydrodynamic regime where electrons flow like a viscous liquid.

## 33.1 Fermi liquids

Landau's theory (1956) says that the low-energy excitations of an interacting Fermi system are quasiparticles in one-to-one correspondence with those of the free gas, with a renormalised mass $m^*$, interactions described by Landau parameters, and a decay rate set by phase space:

$$\frac{1}{\tau_{qp}}\propto\frac{(\varepsilon - E_F)^2 + (\pi k_BT)^2}{\hbar E_F}\quad\Rightarrow\quad\rho(T) = \rho_0 + AT^2.$$

Two subtleties: electron–electron collisions conserve total momentum, so they relax the current only through **Umklapp** processes (or with help from impurities or multiple bands); and the coefficient $A$ scales with the square of the effective mass. The **Kadowaki–Woods ratio** $A/\gamma^2\approx10^{-5}\ \mu\Omega\,\mathrm{cm\,(mol\,K/mJ)^2}$, with $\gamma$ the Sommerfeld coefficient, holds across heavy-fermion compounds whose masses differ by a factor of 100 (Kadowaki and Woods, 1986; Jacko, Fjærestad and Powell, *Nature Phys.* 2009 for the generalisation including carrier density and dimensionality). In DMFT (Module 32), the $T^2$ law holds below a coherence scale $T^*\sim ZD$; above it, transport is incoherent.

**Heavy fermions.** In Kondo lattices (CeCu₆, UPt₃, YbRh₂Si₂), the conduction electrons hybridise with screened $f$ moments below a coherence temperature, forming bands with $m^*$ up to $10^3m_e$, $T^2$ resistivity with huge $A$, and often superconductivity near magnetic quantum critical points.

## 33.2 The Mott–Ioffe–Regel limit and bad metals

Boltzmann theory needs quasiparticles that travel at least one lattice spacing between collisions, $k_F\ell\gtrsim1$. For a 3D metal this gives a maximum resistivity of order $\rho_{MIR}\sim\frac{3\pi^2\hbar}{e^2k_F^2}\approx100$–200 μΩ cm. Many metals approach this limit and **saturate** (the resistivity of A15 compounds levels off; Fisk and Webb, 1976). **Bad metals** (cuprates at high $T$, ruthenates, vanadium oxides, organics, iron pnictides) exceed it without saturating, so the very notion of a mean free path loses meaning (Emery and Kivelson, PRL 1995; Hussey, Takenaka and Takagi, *Phil. Mag.* 2004). DMFT reproduces bad-metal behaviour from the melting of quasiparticles with "resilient" quasiparticle-like features persisting above $T^*$ (Deng et al., PRL 2013).

## 33.3 Strange metals and Planckian dissipation

In optimally doped cuprates, heavy fermions at quantum critical points, iron pnictides, twisted bilayer graphene and ruthenates, the resistivity is **linear in temperature** from the lowest accessible $T$ to hundreds of kelvin. Writing $\rho = m^*/(ne^2\tau)$ and $1/\tau = \alpha k_BT/\hbar$, measured strange metals give $\alpha\approx1$ (Bruin, Sakai, Perry and Mackenzie, Science 2013; Legros et al., *Nature Phys.* 2019): the scattering rate sits at the **Planckian bound** $\hbar/\tau\sim k_BT$, the fastest rate allowed for a system without a scale other than temperature (Zaanen, 2004; Hartnoll and Mackenzie, RMP 2022). Accompanying anomalies: a Hall angle $\cot\theta_H\propto T^2$ distinct from $\rho\propto T$, linear-in-field magnetoresistance, $\omega/T$ scaling of the optical conductivity, and suppressed shot noise (Chen et al., Science 2023: strange-metal YbRh₂Si₂ nanowires with reduced Fano factor suggest no well-defined quasiparticles). Theories: marginal Fermi liquids (Varma et al., PRL 1989), quantum critical points (Hertz–Millis and beyond), Sachdev–Ye–Kitaev models with spatially random interactions (Patel, Guo, Esterlis and Sachdev, Science 2023), holography.

:::exercise The Planckian coefficient
Given a $T$-linear slope $d\rho/dT$, carrier density $n$ and effective mass $m^* = \mu m_e$, the dimensionless coefficient of $1/\tau = \alpha k_BT/\hbar$ is

$$\alpha = \frac{e^2n}{m^*}\frac{\hbar}{k_B}\frac{d\rho}{dT}.$$

Write `planckian_alpha(drho_dT, n, mstar)` with $d\rho/dT$ in μΩ cm K⁻¹, $n$ in m⁻³ and $m^*$ in units of $m_e$, returning $\alpha$ (use SI constants inside).

```python starter
def planckian_alpha(drho_dT, n, mstar):
    return 0.0
```

```python solution
def planckian_alpha(drho_dT, n, mstar):
    e, me, hbar, kB = 1.602176634e-19, 9.1093837e-31, 1.054571817e-34, 1.380649e-23
    slope = drho_dT * 1e-8                 # uOhm cm / K -> Ohm m / K
    return e ** 2 * n / (mstar * me) * hbar / kB * slope
```

```python tests
import numpy as np
# Bi2212-like numbers (Legros et al. 2019): slope ~ 0.62 uOhm cm/K per CuO2 plane density, n ~ 6.8e27 m^-3, m* ~ 8.4 m_e
a = planckian_alpha(0.62, 6.8e27, 8.4)
check(0.5 < a < 2.0, f"a cuprate strange metal is Planckian: alpha = {a:.2f}")
check(abs(planckian_alpha(1.0, 1e28, 1.0) / planckian_alpha(0.5, 1e28, 1.0) - 2) < 1e-12, "alpha is proportional to the slope")
# copper: d(rho)/dT ~ 0.0068 uOhm cm/K at room temperature, n = 8.5e28, m* = 1.4
check(planckian_alpha(0.0068, 8.5e28, 1.4) < 3, "copper: phonon scattering above Theta_D is also near the bound (alpha ~ 1-3)")
```

**Line by line.** The Drude formula $\rho = m^*/(ne^2\tau)$ turns a resistivity slope into a scattering-rate slope, $d(1/\tau)/dT = (ne^2/m^*)d\rho/dT$; multiplying by $\hbar/k_B$ makes it dimensionless. Strange metals with very different densities and masses land at $\alpha\approx0.7$–1.2. Ordinary metals above their Debye temperature also have $\alpha$ of order one (phonon scattering with $\lambda_{tr}\sim0.2$–1 gives $\alpha = 2\pi\lambda_{tr}$), which is the subtle point: Planckian scattering is remarkable in strange metals because it persists to low temperature with no phonon scale.
:::

## 33.4 Hydrodynamic electron flow

In ultraclean conductors (graphene encapsulated in hBN, PdCoO₂, WTe₂, GaAs), momentum-conserving electron–electron collisions can be far more frequent than momentum-relaxing ones: $\ell_{ee}\ll W\ll\ell_{mr}$ with $W$ the sample width. The electrons then behave as a viscous fluid obeying a Navier–Stokes equation,

$$\frac{\partial\mathbf u}{\partial t} = \nu\nabla^2\mathbf u - \frac{\mathbf u}{\tau_{mr}} - \frac{e\mathbf E}{m} - \frac{\nabla P}{mn},\qquad\nu = \frac{v_F\ell_{ee}}{4}\ (2D),$$

with signatures absent in ordinary Ohmic transport: **Poiseuille flow** (parabolic current profile, imaged with NV magnetometry; Sulpizio et al., Nature 2019; Ku et al., Nature 2020), the **Gurzhi effect** (resistance decreasing with temperature because $\ell_{ee}\propto T^{-2}$ shortens and $\rho\propto W^{-2}\nu$; Gurzhi 1963; de Jong and Molenkamp 1995), **negative nonlocal resistance** from current whirlpools (Bandurin et al., Science 2016), superballistic flow through constrictions (Krishna Kumar et al., *Nature Phys.* 2017), and Wiedemann–Franz violation in the Dirac fluid of graphene (Crossno et al., Science 2016), where the electron and hole fluids flow with relative motion limited only by Coulomb drag. Hydrodynamics links to the strange-metal problem through viscosity bounds ($\eta/s\ge\hbar/4\pi k_B$, from holography).

:::exercise Poiseuille flow with momentum relaxation
For steady flow in a channel $0\le y\le W$ with no-slip walls, the drift velocity obeys $\nu u'' - u/\tau + a = 0$ ($a = eE/m$). Solve it by finite differences on $N$ interior points, `poiseuille(W, nu, tau, a=1.0, N=400)` returning `(y, u)` (including the walls), and check against $u(y) = a\tau\big[1 - \frac{\cosh((y - W/2)/\lambda)}{\cosh(W/2\lambda)}\big]$ with $\lambda = \sqrt{\nu\tau}$.

```python starter
import numpy as np

def poiseuille(W, nu, tau, a=1.0, N=400):
    y = np.linspace(0, W, N + 2)
    return y, np.zeros_like(y)
```

```python solution
import numpy as np

def poiseuille(W, nu, tau, a=1.0, N=400):
    y = np.linspace(0, W, N + 2); h = y[1] - y[0]
    M = (np.diag(np.full(N, -2.0)) + np.diag(np.ones(N - 1), 1) + np.diag(np.ones(N - 1), -1)) * nu / h ** 2
    M -= np.eye(N) / tau
    u = np.zeros(N + 2)
    u[1:-1] = np.linalg.solve(M, -a * np.ones(N))      # u = 0 at both walls (no slip)
    return y, u
```

```python tests
import numpy as np
W, nu, tau = 1.0, 0.01, 5.0
y, u = poiseuille(W, nu, tau)
lam = np.sqrt(nu * tau)
exact = tau * (1 - np.cosh((y - W / 2) / lam) / np.cosh(W / (2 * lam)))
check(np.max(abs(u - exact)) < 1e-3 * tau, "matches the analytic profile")
y, u = poiseuille(1.0, 1e-4, 1e9)
check(np.allclose(u, u[::-1]) and abs(np.trapezoid(u, y) - 1 / (12 * 1e-4)) / (1 / (12 * 1e-4)) < 1e-3, "no momentum relaxation: symmetric parabolic Poiseuille profile, flux W^3 a / 12 nu")
y, u = poiseuille(1.0, 1e-6, 1.0)
check(abs(np.median(u) - 1.0) < 1e-3, "tiny viscosity: flat Ohmic profile u = a tau away from thin boundary layers")
```

**Line by line.** The second derivative becomes the tridiagonal $[1, -2, 1]/h^2$ matrix; the walls enter as zero boundary values. Two length scales compete: the Gurzhi length $\lambda = \sqrt{\nu\tau}$ and the width $W$. For $\lambda\gg W$ the profile is parabolic and the resistance $\propto\nu/W^2$, decreasing as $\nu\propto\ell_{ee}$ decreases with temperature (the Gurzhi effect). For $\lambda\ll W$ the profile is flat except for boundary layers of thickness $\lambda$, and the resistance is the Ohmic $m/(ne^2\tau)$. Real walls are not perfectly no-slip; a slip length of order $\ell_{ee}$ appears from kinetic theory, which the project captures.
:::

:::quiz multi
Which statements are correct?
- [x] Electron–electron collisions alone relax current only through Umklapp (or with impurities or multiple bands)
- [x] The Planckian scattering rate is $\hbar/\tau\approx k_BT$
- [ ] Bad metals always saturate at the Mott–Ioffe–Regel resistivity
- [x] In the hydrodynamic regime of a narrow channel, the resistance can decrease with increasing temperature
> Bad metals are defined by exceeding the Mott–Ioffe–Regel value without saturating; saturation occurs in some conventional metals. The Gurzhi effect arises because faster momentum-conserving collisions lower the viscosity.
:::

## Challenge questions

1. **Why $T^2$?** Explain with phase space why the quasiparticle decay rate in a Fermi liquid scales as $(\varepsilon - E_F)^2$.

:::answer Answer
A quasiparticle of energy $\varepsilon$ above $E_F$ decays by scattering with an electron below $E_F$, producing two quasiparticles above and one hole below. Energy conservation and the Pauli principle confine both the partner electron and one of the final states to a shell of width $\varepsilon - E_F$ around the Fermi surface; the third state is then fixed. Two free energy integrals each of range $\varepsilon - E_F$ give a rate $\propto(\varepsilon - E_F)^2$. At finite temperature the shell width becomes $\sim k_BT$, giving $1/\tau\propto T^2$, much smaller than the quasiparticle energy: that is why quasiparticles are well defined near $E_F$.
:::

2. **The MIR limit in 2D.** Show that in two dimensions the Mott–Ioffe–Regel sheet resistance per layer is of order $h/e^2$ divided by the number of spin and valley channels times $k_F\ell$.

:::answer Answer
In 2D, $\sigma = ne^2\tau/m$ with $n = g k_F^2/4\pi$ ($g$ the spin × valley degeneracy) and $\ell = v_F\tau = \hbar k_F\tau/m$: $\sigma = \frac{g k_F^2}{4\pi}\frac{e^2\ell}{\hbar k_F} = \frac{g}{2}\frac{e^2}{h}k_F\ell$. Setting $k_F\ell\sim1$ gives $R_\square\sim\frac{2}{g}\frac{h}{e^2}\approx13$ kΩ for $g = 2$. For layered materials the 3D resistivity is $R_\square$ times the layer spacing (about 1 mΩ cm for 0.6 nm), the scale above which cuprates become bad metals.
:::

3. **Wiedemann–Franz in a Dirac fluid.** Why can the Lorenz ratio in graphene near charge neutrality exceed $L_0 = \pi^2k_B^2/3e^2$ by a factor of 20?

:::answer Answer
At charge neutrality, electrons and holes move in opposite directions under an electric field (carrying charge current) but in the same direction under a temperature gradient (carrying heat). Electron–hole collisions (Coulomb drag) strongly relax the relative motion, limiting the electrical conductivity, but barely affect the centre-of-mass motion that carries heat, which is limited only by weak momentum relaxation. The ratio $\kappa/\sigma T$ therefore becomes large, violating the WF law that relies on the same quasiparticles carrying charge and heat with the same scattering time.
:::

## Plan your project: a Boltzmann solver for the Gurzhi effect

You will solve the linearised Boltzmann equation for a 2D Fermi liquid in a channel of width $W$ (units $v_F = 1$, $W = 1$) with diffuse walls, a momentum-relaxing time ($\ell_{mr} = 20$) and a momentum-conserving relaxation towards the locally drifted distribution ($\ell_{ee}$ variable). Sweeping $\ell_{ee}$ from 100 to 0.03 (or, with $\ell_{ee}\propto T^{-2}$, sweeping temperature) shows the crossover from ballistic flow through a Knudsen maximum of the resistance to the hydrodynamic Gurzhi regime.

**What to build.**

1. A grid of angles $\theta$ (128) and positions $y$ (160). The distribution deviation $g(y, \theta)$ obeys $\sin\theta\,\partial_yg = \cos\theta\,(1 + u_x/\ell_{ee}) - (1/\ell_{ee} + 1/\ell_{mr})g$ with drift $u_x(y) = 2\langle g\cos\theta\rangle_\theta$.
2. Diffuse (fully absorbing in the deviation) walls: $g = 0$ for electrons leaving each wall.
3. For a given $u_x(y)$, integrate along characteristics (exponential stepping) upward for $\sin\theta > 0$ and downward for $\sin\theta < 0$; then update $u_x$, accelerated by Anderson mixing (Module 20).
4. The resistance $R\propto1/\int u_xdy$ normalised to the bulk Drude value $1/(\ell_{mr}W)$; the hydrodynamic Navier–Stokes prediction with $\nu = \ell_{ee}/4$ for comparison.

**Plan before you code.** What is $R$ in the ballistic limit? Why does it rise first as $\ell_{ee}$ decreases? Why does the Navier–Stokes prediction with no-slip walls overestimate $R$?

**Milestones.** (1) Bulk limit check ($u_x = \ell_{mr}$ without walls). (2) Channel profile. (3) The sweep. (4) Comparison with hydrodynamics.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

def channel(W, lee, lmr, Nth=128, Ny=160, tol=1e-10, maxit=600, hist=8):
    th = (np.arange(Nth) + 0.5) * 2 * np.pi / Nth; c, s = np.cos(th), np.sin(th)
    y = np.linspace(0, W, Ny); dy = y[1] - y[0]; gam = 1 / lee + 1 / lmr
    up, dn = s > 0, s < 0
    aup, adn = np.exp(-gam * dy / s[up]), np.exp(-gam * dy / -s[dn])
    def F(ux):                                                # drift -> distribution -> new drift
        src = c[None, :] * (1.0 + ux[:, None] / lee)
        g = np.zeros((Ny, Nth))
        val = np.zeros(up.sum())
        for i in range(1, Ny):                                # electrons moving up start at the bottom wall
            val = val * aup + 0.5 * (src[i, up] + src[i - 1, up]) / gam * (1 - aup); g[i, up] = val
        val = np.zeros(dn.sum())
        for i in range(Ny - 2, -1, -1):                       # electrons moving down start at the top wall
            val = val * adn + 0.5 * (src[i, dn] + src[i + 1, dn]) / gam * (1 - adn); g[i, dn] = val
        return 2 * np.mean(g * c[None, :], axis=1)
    x = np.zeros(Ny); X, R = [], []
    for k in range(maxit):                                    # Anderson-accelerated fixed point
        r = F(x) - x
        if np.linalg.norm(r) / np.sqrt(Ny) < tol:
            break
        X.append(x.copy()); R.append(r.copy()); X, R = X[-(hist + 1):], R[-(hist + 1):]
        if len(X) > 1:
            DX = np.array([X[i + 1] - X[i] for i in range(len(X) - 1)]).T
            DR = np.array([R[i + 1] - R[i] for i in range(len(R) - 1)]).T
            x = x + r - (DX + DR) @ np.linalg.lstsq(DR, r, rcond=None)[0]
        else:
            x = x + r
    return np.trapezoid(x, y), y, x

W, lmr = 1.0, 20.0
R_drude = 1 / (lmr * W)
print("  l_ee     R / R_Drude   (Navier-Stokes, no slip)")
for lee in (100.0, 10.0, 3.0, 1.0, 0.3, 0.1, 0.03):
    I, y, ux = channel(W, lee, lmr)
    lam = np.sqrt(lee / 4 * lmr)
    I_ns = lmr * (W - 2 * lam * np.tanh(W / (2 * lam)))
    print(f"{lee:7.2f}    {1 / I / R_drude:8.3f}        {1 / I_ns / R_drude:8.3f}")
I, y, ux = channel(W, 0.1, lmr)
print("profile at l_ee = 0.1, u(y)/u(centre):", np.round(ux[::20] / ux[len(ux) // 2], 3))
```

**Kinetic equation.** The field drives every electron along $x$ (the $\cos\theta$ source); collisions relax $g$ at the total rate, but the momentum-conserving part relaxes towards $u_x\cos\theta$, the locally drifted Fermi surface, so it redistributes rather than destroys momentum. Walls absorb the deviation of electrons leaving them (diffuse scattering).

**Characteristics.** For fixed $u_x$ the equation is first-order along $y$ for each angle; exponential stepping integrates it exactly for piecewise-linear sources, from the wall each electron leaves. The self-consistency in $u_x$ is a fixed point that becomes slow in the hydrodynamic regime (information diffuses across the channel through many collisions); Anderson mixing makes it converge in tens of iterations.

**Results.** With $\ell_{ee} = 100$ (ballistic, $W\ll\ell_{ee}$) the resistance is about nine times the bulk Drude value because electrons hit the walls. As $\ell_{ee}$ decreases to about 1, it rises further to a maximum of about 11.3 (the **Knudsen** regime: collisions randomise directions and send more electrons into the walls without yet forming a fluid). Below $\ell_{ee}\approx W$ the electrons form a fluid; the resistance then **falls** as $\ell_{ee}$ decreases, the Gurzhi effect: 8.9 at $\ell_{ee} = 0.3$, 5.4 at 0.1, 2.8 at 0.03, approaching the Navier–Stokes prediction (3.0 at 0.03), which with no-slip walls overestimates $R$ because kinetic theory gives a slip length of order $\ell_{ee}$. (For $\ell_{ee}\gtrsim W$ the Navier–Stokes numbers are meaningless: hydrodynamics needs $\ell_{ee}\ll W$.) The profile at $\ell_{ee} = 0.1$ is a rounded Poiseuille shape, still 17 % of the centre value at the first grid point next to the wall: slip. Since $\ell_{ee}\propto T^{-2}$, this is a resistance that decreases with temperature in a metal, the signature first seen by de Jong and Molenkamp in GaAs wires and now in graphene and PdCoO₂.
:::

## The research frontier

- **Strange-metal transport**: shot noise, thermal transport and Hall measurements that test for quasiparticles; SYK-based and holographic models with disorder; the role of quantum criticality versus extended strange-metal phases.
- **Electron hydrodynamics**: viscometry by local imaging (NV centres, scanning SET), odd (Hall) viscosity, hydrodynamics in Weyl semimetals and PdCoO₂, and tomographic (odd–even) transport predicted at intermediate scales.
- **Correlated transport in moiré materials**: linear-in-$T$ resistivity in twisted bilayer graphene, electron–phonon versus strange-metal scenarios, and Planckian behaviour in flat-band systems.
- **Kagome metals**: anomalous transport in charge-ordered kagome metals (CsV₃Sb₅), large anomalous Hall effects and their connection to correlations and orbital magnetism.

**Read next.** Hartnoll and Mackenzie, "Colloquium: Planckian dissipation in metals", *Rev. Mod. Phys.* 94, 041002 (2022). Narozhny, "Hydrodynamic approach to two-dimensional electron systems", *Riv. Nuovo Cim.* 45, 661 (2022). Lucas and Fong, "Hydrodynamics of electrons in graphene", *J. Phys.: Condens. Matter* 30, 053001 (2018). Varma, "Colloquium: Linear in temperature resistivity and associated mysteries including high temperature superconductivity", *Rev. Mod. Phys.* 92, 031001 (2020).
