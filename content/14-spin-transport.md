---
title: "Spin Transport and Spintronics"
part: Part II · Coherent Transport
focus: ★★★ Core
time: 10 h
summary: Transport with spin as an active degree of freedom. The two-current model and giant magnetoresistance; tunnelling magnetoresistance from Jullière to Slonczewski and to symmetry filtering in Fe/MgO/Fe; spin injection, spin accumulation, spin diffusion and the conductivity mismatch; Hanle precession and nonlocal spin valves; spin-transfer torque and the Landau–Lifshitz–Gilbert–Slonczewski equation; spin–orbit torques from the spin Hall and Rashba–Edelstein effects and their orbital counterparts; spin pumping and magnonics; and NEGF in spin space for noncollinear devices. Project - a tight-binding magnetic tunnel junction with NEGF in spin space: TMR versus barrier thickness, the angular dependence and comparison with the Jullière and Slonczewski models.
---

The electron's spin was a spectator in conventional electronics. Spintronics makes it an actor. Giant magnetoresistance (GMR, Fert and Grünberg, 1988; Nobel Prize 2007) turned hard disks into terabyte devices; tunnelling magnetoresistance (TMR) in Fe/MgO/Fe junctions reads every modern drive and stores bits in magnetic random-access memory (MRAM); spin-transfer and spin–orbit torques write them. This module develops the transport theory behind these effects, from simple resistor models to NEGF in spin space.

## 14.1 The two-current model and GMR

At low temperature spin-flip scattering is rare, so up- and down-spin electrons carry current in parallel channels with their own resistivities $\rho_\uparrow$, $\rho_\downarrow$ (Mott, 1936). In a ferromagnet they differ, because the density of states and the scattering at the Fermi level depend on spin. Define the spin asymmetry $\beta = (\rho_\downarrow - \rho_\uparrow)/(\rho_\downarrow + \rho_\uparrow)$.

A multilayer FM/NM/FM with layers thinner than the spin-diffusion length is, for each spin, a series of resistors. In the **parallel** (P) configuration, one spin channel has low resistance in both layers and shorts the other; in the **antiparallel** (AP) configuration, each channel has one high and one low resistance:

$$R_P = \frac{2r_\uparrow r_\downarrow}{r_\uparrow + r_\downarrow},\qquad R_{AP} = \frac{r_\uparrow + r_\downarrow}{2},\qquad \mathrm{GMR} = \frac{R_{AP} - R_P}{R_P} = \frac{(r_\downarrow - r_\uparrow)^2}{4r_\uparrow r_\downarrow},$$

with $r_\sigma$ the resistance per spin of one magnetic layer. Fe/Cr and Co/Cu multilayers reach GMR above 100 % at low temperature. The Valet–Fert theory (1993) generalises this to layers thicker than the spin-diffusion length, with spin accumulation at interfaces (Section 14.3).

:::exercise The two-current resistor model
Write `gmr(r_up, r_dn)` returning $(R_P, R_{AP}, \mathrm{GMR})$ for two identical magnetic layers in series (each with resistance `r_up` for spin parallel to its magnetisation and `r_dn` for antiparallel), using the two-current model with no spin flips and a nonmagnetic spacer of negligible resistance.

```python starter
def gmr(r_up, r_dn):
    return 0.0, 0.0, 0.0
```

```python solution
def gmr(r_up, r_dn):
    par = lambda a, b: a * b / (a + b)
    R_P = par(2 * r_up, 2 * r_dn)            # spin up sees r_up + r_up, spin down sees r_dn + r_dn
    R_AP = par(r_up + r_dn, r_dn + r_up)     # each spin sees one low and one high resistance
    return R_P, R_AP, (R_AP - R_P) / R_P
```

```python tests
RP, RAP, G = gmr(1.0, 3.0)
check_close(RP, 1.5, "R_P = 2 r_up r_dn / (r_up + r_dn)")
check_close(RAP, 2.0, "R_AP = (r_up + r_dn) / 2")
check_close(G, (3 - 1) ** 2 / (4 * 3), "GMR = (r_dn - r_up)^2 / (4 r_up r_dn)")
check_close(gmr(2.0, 2.0)[2], 0.0, "no spin asymmetry, no GMR")
```

**Line by line.** In the P state each spin channel passes through two layers of the same kind, so the up channel has $2r_\uparrow$ and the down channel $2r_\downarrow$, in parallel. In the AP state both channels have $r_\uparrow + r_\downarrow$. The ratio depends only on the asymmetry: $r_\downarrow/r_\uparrow = 3$ gives 33 %; the record GMR of Fe/Cr superlattices needs asymmetries of about 10.
:::

## 14.2 Tunnelling magnetoresistance

**Jullière (1975).** If tunnelling conserves spin and the conductance of each spin channel is proportional to the product of the densities of states at the Fermi level on the two sides,

$$G_P\propto D_1^\uparrow D_2^\uparrow + D_1^\downarrow D_2^\downarrow,\qquad G_{AP}\propto D_1^\uparrow D_2^\downarrow + D_1^\downarrow D_2^\uparrow,\qquad \mathrm{TMR} = \frac{G_P - G_{AP}}{G_{AP}} = \frac{2P_1P_2}{1 - P_1P_2},$$

with $P = (D^\uparrow - D^\downarrow)/(D^\uparrow + D^\downarrow)$. With amorphous Al₂O₃ barriers ($P\approx0.4$–0.5 for Fe, Co) this gives TMR of 30–70 % at room temperature, close to experiment (Moodera et al. and Miyazaki and Tezuka, 1995).

**Slonczewski (1989).** Free electrons tunnelling through a rectangular barrier do not just count states: the transmission of each spin depends on its wavevector $k_\sigma$ and on the barrier decay constant $\kappa$. Slonczewski found an effective polarisation

$$P_{\text{eff}} = \frac{k_\uparrow - k_\downarrow}{k_\uparrow + k_\downarrow}\cdot\frac{\kappa^2 - k_\uparrow k_\downarrow}{\kappa^2 + k_\uparrow k_\downarrow},$$

which can even change sign with the barrier height, and the angular dependence

$$G(\theta) = \bar G\,(1 + P_{\text{eff}}^2\cos\theta)$$

for magnetisations at angle $\theta$. The conductance interpolates smoothly between P and AP as $\cos\theta$: each spin is projected onto the other electrode's quantisation axis.

**Symmetry filtering in Fe/MgO/Fe.** Butler et al. and Mathon and Umerski (2001) predicted, from first-principles NEGF (Module 22), TMR above 1000 % for crystalline Fe(001)/MgO(001)/Fe(001). The mechanism: states of different symmetry (Δ₁, Δ₂, Δ₅) decay in MgO with different rates, the totally symmetric Δ₁ states decay slowest, and in bcc Fe the Δ₁ band crosses $E_F$ **only for majority spin**. For Δ₁ the junction acts as a half-metal. Experiments reached 180–220 % at room temperature (Parkin et al. and Yuasa et al., 2004) and 600 % in CoFeB/MgO/CoFeB (Ikeda et al., 2008). Interface resonance states, oxidation and disorder at the interfaces reduce the ideal values: the same physics that shapes TMR in 2D-material and van der Waals magnetic tunnel junctions today.

:::widget tmr
:::

:::quiz multi
Which statements about TMR are correct?
- [x] Jullière's model relates TMR to the spin polarisations of the electrode densities of states
- [x] In Fe/MgO/Fe, the barrier selects the Δ₁ symmetry, which is fully spin polarised in Fe
- [ ] TMR is independent of the barrier material in the Slonczewski model
- [x] The conductance at intermediate angles follows $G(\theta) = \bar G(1 + P^2\cos\theta)$ for a simple barrier
> Jullière's formula is a DOS argument. Coherent tunnelling makes TMR depend on the barrier through $\kappa$ (Slonczewski) and on the symmetry of the wavefunctions (symmetry filtering). The cosine angular dependence follows from spin projection between the two quantisation axes.
:::

## 14.3 Spin injection, accumulation and diffusion

A current flowing from a ferromagnet into a nonmagnetic metal carries a spin current $J_s = (J_\uparrow - J_\downarrow)$, which cannot continue unchanged in the nonmagnet, where both spins conduct equally. Spins pile up near the interface: a **spin accumulation** $\mu_s = (\mu_\uparrow - \mu_\downarrow)/2$, which relaxes by spin-flip scattering over the **spin-diffusion length** $\lambda_s = \sqrt{D\tau_{sf}}$:

$$\frac{d^2\mu_s}{dx^2} = \frac{\mu_s}{\lambda_s^2},\qquad \mu_s(x) = \mu_s(0)\,e^{-x/\lambda_s}.$$

$\lambda_s$ is about 1 μm in Cu and Al at low temperature, a few nm in Pt and Ta, and tens of μm in graphene. In **nonlocal spin valves** (Johnson and Silsbee, 1985; Jedema et al., 2001), a current is injected from one ferromagnet and the spin accumulation is detected as a voltage by a second ferromagnet outside the current path, free of charge-current artefacts; precession in a perpendicular field (**Hanle effect**) gives $\tau_{sf}$ directly.

**Conductivity mismatch.** Injecting spins from a metallic ferromagnet into a semiconductor is inefficient: the semiconductor's much larger resistance (per spin-diffusion length) forces the current to divide equally between the spins at the interface, killing the polarisation (Schmidt et al., 2000). A spin-dependent interface resistance, such as a tunnel barrier, restores it (Rashba, 2000; Fert and Jaffrès, 2001).

## 14.4 Spin-transfer torque

When a spin-polarised current enters a ferromagnet magnetised in another direction, the transverse component of its spin is absorbed within a few ångströms (spin dephasing). By conservation of angular momentum, the lost transverse spin current acts as a torque on the magnetisation (Slonczewski, 1996; Berger, 1996):

$$\boldsymbol\tau_{STT} = \frac{\hbar}{2e}\,\eta\,\frac{J}{t_F}\ \hat{\mathbf m}\times(\hat{\mathbf p}\times\hat{\mathbf m}) + \text{field-like term},$$

with $\hat{\mathbf p}$ the polarisation direction of the incoming current and $\eta$ an efficiency. Added to the **Landau–Lifshitz–Gilbert** equation,

$$\frac{d\hat{\mathbf m}}{dt} = -\gamma\hat{\mathbf m}\times\mathbf H_{\text{eff}} + \alpha\,\hat{\mathbf m}\times\frac{d\hat{\mathbf m}}{dt} + \boldsymbol\tau_{STT},$$

the torque can act as negative damping: above a critical current density ($\sim10^6$–$10^7$ A/cm²) it switches the free layer or drives steady precession (spin-torque oscillators). STT-MRAM, in production since 2019, writes bits this way. In NEGF the torque is computed as the divergence of the transverse spin current, or equivalently as $\boldsymbol\tau = \mathrm{Tr}[\hat{\mathbf m}\times\boldsymbol\sigma\,\Delta\rho]$ from the nonequilibrium spin density (Theodonis et al., 2006; Haney et al., 2007).

:::exercise Macrospin LLG with spin-transfer torque
Integrate the LLG equation for a unit vector $\hat{\mathbf m}$ in the explicit Landau–Lifshitz form, with an easy-axis field $\mathbf H_{\text{eff}} = H_K m_z\hat{\mathbf z}$, Gilbert damping $\alpha$ and an antidamping torque $a_J\,\hat{\mathbf m}\times(\hat{\mathbf p}\times\hat{\mathbf m})$ with $\hat{\mathbf p} = -\hat{\mathbf z}$:
$\frac{d\hat{\mathbf m}}{dt} = -\frac{\gamma}{1 + \alpha^2}\big[\hat{\mathbf m}\times\mathbf H + \alpha\,\hat{\mathbf m}\times(\hat{\mathbf m}\times\mathbf H)\big] + a_J\,\hat{\mathbf m}\times(\hat{\mathbf p}\times\hat{\mathbf m})$. Write `switch(aJ, HK=1.0, alpha=0.02, gamma=1.0, dt=0.01, steps=20000)` starting from $\hat{\mathbf m}$ tilted 0.1 rad from $+\hat{\mathbf z}$, renormalising $|\hat{\mathbf m}| = 1$ each step, and return the final $m_z$. Then find numerically that switching (final $m_z < 0$) requires $a_J$ above about $\alpha\gamma H_K$.

```python starter
import numpy as np

def switch(aJ, HK=1.0, alpha=0.02, gamma=1.0, dt=0.01, steps=20000):
    return 1.0
```

```python solution
import numpy as np

def switch(aJ, HK=1.0, alpha=0.02, gamma=1.0, dt=0.01, steps=20000):
    m = np.array([np.sin(0.1), 0.0, np.cos(0.1)])
    p = np.array([0.0, 0.0, -1.0])
    pref = gamma / (1 + alpha ** 2)
    def rhs(m):
        H = np.array([0.0, 0.0, HK * m[2]])
        mxH = np.cross(m, H)
        return -pref * (mxH + alpha * np.cross(m, mxH)) + aJ * np.cross(m, np.cross(p, m))
    for _ in range(steps):
        k1 = rhs(m); k2 = rhs(m + 0.5 * dt * k1); k3 = rhs(m + 0.5 * dt * k2); k4 = rhs(m + dt * k3)
        m = m + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        m /= np.linalg.norm(m)
    return float(m[2])
```

```python tests
check(switch(0.0) > 0.99, "no current: damping keeps m along +z")
check(switch(0.01) > 0.9, "a weak torque (below alpha*gamma*HK = 0.02) cannot switch")
check(switch(0.05) < -0.9, "a torque above the threshold switches the magnetisation to -z")
```

**Line by line.** The Landau–Lifshitz form makes the time derivative explicit; the precession term rotates $\hat{\mathbf m}$ around the field, the damping term pulls it toward the field, and the spin-transfer term pushes it toward $\hat{\mathbf p} = -\hat{\mathbf z}$. Near $+\hat{\mathbf z}$ the damping torque is about $\alpha\gamma H_K\theta$ and the antidamping torque about $a_J\theta$, so the small-angle precession grows when $a_J > \alpha\gamma H_K$: the critical current is proportional to the damping, which is why low-damping materials (CoFeB, $\alpha\approx0.005$) are used in MRAM. Fourth-order Runge–Kutta with renormalisation keeps $|\hat{\mathbf m}| = 1$ accurately over thousands of precession periods.
:::

## 14.5 Spin–orbit and orbital torques

In a heavy-metal/ferromagnet bilayer (Pt/Co, Ta/CoFeB, W/CoFeB), an in-plane charge current generates a perpendicular spin current through the **spin Hall effect** of the heavy metal, $J_s = \theta_{SH}\frac{\hbar}{2e}J_c$, and a nonequilibrium spin density at the interface through the **Rashba–Edelstein effect**, $\delta\mathbf s\propto\hat{\mathbf z}\times\mathbf E$. Both exert torques on the ferromagnet: **spin–orbit torques** (Miron et al., 2011; Liu et al., 2012). Three-terminal SOT-MRAM separates the read and write paths. The spin Hall angle $\theta_{SH}$ (about 0.1 for Pt, $-0.3$ for β-W) is computed from the spin Berry curvature (Module 13) and measured by spin-torque ferromagnetic resonance and harmonic Hall methods.

**Orbital torques.** The orbital angular momentum of Bloch states responds to fields through the **orbital Hall** and **orbital Edelstein** effects, which do not need spin–orbit coupling and can be large in light metals (Ti, Cr, Cu/oxide interfaces). An orbital current entering a ferromagnet with strong spin–orbit coupling (Ni rather than Fe) is converted to a spin torque. Disentangling spin and orbital contributions, and understanding how orbital currents propagate and relax, is a current research question that first-principles Kubo and NEGF calculations address (Go et al., *PRR* 2020; Hayashi et al., *Commun. Phys.* 2023).

**Unconventional torques.** In crystals with low symmetry (WTe₂, NbP, altermagnets such as RuO₂ and CrSb), symmetry allows spin currents polarised out of the plane, which can switch perpendicular magnets without an external field (MacNeill et al., *Nature Physics* 2017). Symmetry analysis of the response tensors, using magnetic point groups, predicts which components are allowed.

## 14.6 Spin pumping and magnonics

The reciprocal of spin-transfer torque: a precessing magnetisation pumps a spin current into an adjacent normal metal, $\mathbf J_s = \frac{\hbar}{4\pi}g_{\uparrow\downarrow}\,\hat{\mathbf m}\times\frac{d\hat{\mathbf m}}{dt}$, with the **spin-mixing conductance** $g_{\uparrow\downarrow}$ (Tserkovnyak, Brataas and Bauer, 2002), increasing the damping. The pumped spin current is detected through the **inverse spin Hall effect** as a voltage. Spin waves (magnons) carry spin without charge, even through insulators such as YIG over centimetres: magnon spintronics and the spin Seebeck effect (Module 15) build on this.

## 14.7 NEGF in spin space

Spin enters tight-binding NEGF by doubling every orbital, $c_{i\sigma}$, and using $2\times2$ blocks. A ferromagnet with exchange splitting $\Delta$ and magnetisation $\hat{\mathbf m}$ has on-site blocks $\varepsilon - \frac\Delta2\hat{\mathbf m}\cdot\boldsymbol\sigma$; spin–orbit coupling adds spin-dependent hoppings, e.g. Rashba $i\lambda_R(\boldsymbol\sigma\times\mathbf d_{ij})_z$. The Caroli formula with spin-resolved self-energies gives spin-resolved transmissions, and the lesser Green's function gives spin densities and spin currents: everything needed for TMR, STT and SOT from one calculation.

## Challenge questions

1. **Jullière with half-metals.** What TMR does Jullière's formula predict for two half-metallic electrodes ($P = 1$)? Why is the measured value finite?

:::answer Answer
$P_1P_2 = 1$ makes the denominator vanish: infinite TMR, because the AP state has no states to tunnel into. Measured values are finite because of minority states at interfaces, spin-flip tunnelling via magnons and impurities, finite temperature (spin waves reduce $P$), and imperfect half-metallicity (Heusler alloys and La₀.₇Sr₀.₃MnO₃ show TMR of a few hundred to 1800 % at low temperature, much less at room temperature).
:::

2. **Spin-diffusion length from the Einstein relation.** In Cu at 4 K, $D\approx0.02$ m²/s and $\tau_{sf}\approx40$ ps. What is $\lambda_s$?

:::answer Answer
$\lambda_s = \sqrt{D\tau_{sf}} = \sqrt{0.02\times4\times10^{-11}}\,\mathrm m\approx0.9\,\mu$m. Nonlocal spin valves therefore need ferromagnet separations below a micrometre; in graphene, with $\tau_{sf}$ of nanoseconds, spin transport over 10–30 μm has been shown.
:::

3. **Why does the critical current for STT switching scale with damping?** Use the energy balance argument.

:::answer Answer
Damping removes energy from the precession at a rate $\propto\alpha\omega$ times the precession amplitude, while the antidamping torque supplies energy at a rate proportional to the current. Switching requires the supplied energy to exceed the loss for every orbit between the minimum and the barrier, giving $J_c\propto\alpha(H_K + 2\pi M_s)M_st_F/\eta$ for in-plane magnets and $J_c\propto\alpha H_KM_st_F/\eta$ for perpendicular ones. Lower damping, thinner free layers and perpendicular anisotropy all reduce $J_c$.
:::

## Plan your project: a tight-binding magnetic tunnel junction

You will build a minimal MTJ, two semi-infinite ferromagnetic chains with exchange splitting joined through a nonmagnetic tunnel barrier, compute its spin-resolved transmission with NEGF in spin space, and compare the TMR and its angular dependence with the Jullière and Slonczewski pictures.

**What to build.**

1. Leads: chains with hopping $t = 1$ and on-site $2\times2$ blocks $-\frac\Delta2\hat{\mathbf m}\cdot\boldsymbol\sigma$ ($\Delta = 2$), with $\hat{\mathbf m} = \hat{\mathbf z}$ on the left and rotated by $\theta$ in the $xz$ plane on the right. Lead self-energies by decimation with $2\times2$ blocks.
2. Barrier: $N_b$ sites with on-site energy $V_b = 2$ (no exchange).
3. $T_P$, $T_{AP}$ and TMR at $E = -0.5$ for $N_b = 2\ldots 8$, and $T(\theta)/T(0)$ compared with $1 + P^2\cos\theta$ form.
4. The Jullière prediction from the lead DOS, and the Slonczewski effective polarisation with lattice wavevectors $\cos k_\sigma$ and decay constant $\cosh\kappa$ from the band equations.

**Plan before you code.** Which spin has the larger Fermi velocity at $E = -0.5$? Why can a DOS-based polarisation (Jullière) misjudge how well each spin tunnels? Why does TMR saturate with barrier thickness?

**Milestones.** (1) Spin-space leads, checked by a device made of the lead material, which must transmit exactly 2 (two spin channels). (2) TMR versus $N_b$. (3) Angular dependence. (4) Comparison with the two models.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import lead_self_energy, caroli

sx = np.array([[0, 1], [1, 0]], complex)
sz = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2)
Delta, Vb, E = 2.0, 2.0, -0.5

def mdots(theta):
    return np.sin(theta) * sx + np.cos(theta) * sz

def transmission(Nb, theta, Vbar=Vb):
    H00L, H00R, H01 = -Delta / 2 * mdots(0.0), -Delta / 2 * mdots(theta), -I2
    H = np.kron(np.eye(Nb), Vbar * I2) + np.kron(np.eye(Nb, k=1), H01) + np.kron(np.eye(Nb, k=-1), H01)
    n = 2 * Nb
    sL = np.zeros((n, n), complex); sR = np.zeros((n, n), complex)
    sL[:2, :2] = lead_self_energy(H00L, H01, H01, E)
    sR[-2:, -2:] = lead_self_energy(H00R, H01, H01, E)
    return caroli(H, E, sL, sR)

def same_as_leads(Nb=3):
    H00, H01 = -Delta / 2 * sz, -I2
    H = np.kron(np.eye(Nb), H00) + np.kron(np.eye(Nb, k=1), H01) + np.kron(np.eye(Nb, k=-1), H01)
    n = 2 * Nb
    sL = np.zeros((n, n), complex); sR = np.zeros((n, n), complex)
    sL[:2, :2] = lead_self_energy(H00, H01, H01, E)
    sR[-2:, -2:] = lead_self_energy(H00, H01, H01, E)
    return caroli(H, E, sL, sR)
print("check: device made of lead material, parallel -> T =", round(same_as_leads(), 6), "(two open spin channels)")
for Nb in (2, 3, 4, 6, 8):
    TP, TAP = transmission(Nb, 0.0), transmission(Nb, np.pi)
    print(f"Nb = {Nb}: T_P = {TP:.3e}  T_AP = {TAP:.3e}  TMR = {100 * (TP - TAP) / TAP:6.1f} %")

thetas = np.linspace(0, np.pi, 7)
ratio = np.array([transmission(6, th) for th in thetas]) / transmission(6, 0.0)
Tbar = 0.5 * (transmission(6, 0.0) + transmission(6, np.pi))
P2 = (transmission(6, 0.0) - Tbar) / Tbar
print("T(theta)/T(0):          ", np.round(ratio, 4))
print("(1 + P^2 cos)/(1 + P^2):", np.round((1 + P2 * np.cos(thetas)) / (1 + P2), 4))

# models: lattice wavevectors from E = -2 cos k -+ Delta/2 (majority shifted down), barrier E = Vb - 2 cosh(kappa)
k_up = np.arccos(-(E + Delta / 2) / 2)
k_dn = np.arccos(-(E - Delta / 2) / 2)
kappa = np.arccosh((Vb - E) / 2)
dos = lambda k: 1 / (np.pi * 2 * np.sin(k))           # 1D DOS per spin, proportional to 1/velocity
P_jul = (dos(k_up) - dos(k_dn)) / (dos(k_up) + dos(k_dn))
# lattice Slonczewski: each interface contributes g(k) = sin k / |e^{-kappa} - e^{-ik}|^2 to the transmission
g = lambda k: np.sin(k) / abs(np.exp(-kappa) - np.exp(-1j * k)) ** 2
P_slon = (g(k_up) - g(k_dn)) / (g(k_up) + g(k_dn))
tmr = lambda P: 100 * 2 * P ** 2 / (1 - P ** 2)
print(f"Jullière (DOS):        P = {P_jul:+.3f}, TMR = {tmr(P_jul):5.1f} %")
print(f"Slonczewski (lattice): P = {P_slon:+.3f}, TMR = {tmr(P_slon):5.1f} %")
print(f"NEGF:                  |P| = {np.sqrt(P2):.3f}, TMR = {tmr(np.sqrt(P2)):5.1f} %")
```

**Spin-space leads.** Each lead site has a $2\times2$ block $-\frac\Delta2\hat{\mathbf m}\cdot\boldsymbol\sigma$: majority electrons (spin along $\hat{\mathbf m}$) are lowered by $\Delta/2$, minority raised. Rotating the right lead's $\hat{\mathbf m}$ by $\theta$ rotates its spin quantisation axis; decimation with $2\times2$ blocks gives the self-energies, which are not diagonal in the left lead's spin basis when $\theta\neq0$. A device made of the lead material itself transmits exactly 2: both spin channels are open at $E = -0.5$ (majority band $[-3, 1]$, minority $[-1, 3]$). This is the standard check of the leads.

**TMR versus thickness.** For two or more barrier sites the transmissions fall exponentially, $\propto e^{-2\kappa N_b}$ with the same $\kappa$ for both spins (the barrier is nonmagnetic), so their ratio, and the TMR, saturates at about 27 %: the thickness-independent value set by the interfaces, as in Slonczewski's model. The thinnest barrier deviates because evanescent states from the two leads overlap.

**Angular dependence.** $T(\theta)$ follows $\bar T(1 + P^2\cos\theta)$ to four digits: tunnelling projects each spin onto the other electrode's axis, and only the $\cos\theta$ harmonic survives for a single-orbital barrier.

**Models.** Both simple models give a **negative** polarisation here: minority electrons dominate the tunnelling current, because at $E = -0.5$ the minority band is closer to the barrier's energy and its states match better onto the evanescent barrier state. Jullière's DOS-based $P = -0.19$ predicts only 7 % TMR: in 1D the DOS is inversely proportional to the velocity and does not measure how well each spin tunnels. The lattice version of Slonczewski's argument does: matching a Bloch wave $e^{ikn}$ onto the barrier's decaying solution $e^{-\kappa n}$ at an interface gives a transmission factor $g(k) = \sin k/|e^{-\kappa} - e^{-ik}|^2$ per interface (the lattice analogue of $k/(k^2 + \kappa^2)$), and $P = (g_\uparrow - g_\downarrow)/(g_\uparrow + g_\downarrow) = -0.344$ gives a TMR of 26.9 %, exactly the thick-barrier NEGF result. The lesson carries over to real junctions: the tunnelling polarisation is a property of the electrode–barrier pair, set by velocities, wavefunction matching, symmetry and interface states, not of the electrode DOS alone. That is why first-principles DFT+NEGF (Module 22) is needed to explain Fe/MgO/Fe.
:::

## The research frontier

- **Altermagnetic spintronics**: altermagnets (RuO₂, MnTe, CrSb) have spin-split bands without net magnetisation, allowing TMR and spin-splitter torques with antiferromagnetic speed and stability (Šmejkal, Sinova and Jungwirth, *PRX* 2022).
- **Orbitronics**: orbital Hall and orbital Edelstein effects as a route to efficient torques without heavy metals; separating orbital from spin contributions in experiments and theory.
- **2D magnets and van der Waals MTJs**: CrI₃ and Fe₃GeTe₂ junctions with spin-filter TMR of 10⁴–10⁶ % at low temperature (Song et al. and Klein et al., *Science* 2018), modelled by DFT+NEGF.

**Read next.** Žutić, Fabian and Das Sarma, "Spintronics: fundamentals and applications", *Rev. Mod. Phys.* 76, 323 (2004). Ralph and Stiles, "Spin transfer torques", *J. Magn. Magn. Mater.* 320, 1190 (2008). Manchon et al., "Current-induced spin-orbit torques in ferromagnetic and antiferromagnetic systems", *Rev. Mod. Phys.* 91, 035004 (2019). Butler et al., *PRB* 63, 054416 (2001).
