---
title: "Molecular Junctions: Where Quantum Chemistry Meets Transport"
part: Part IV · Quantum Chemistry
focus: ★★ Important
time: 8 h
summary: Single-molecule electronics from experiment to theory. Break-junction and STM measurements and conductance histograms; anchoring groups and contact geometry; the single-level model and its parameters; tunnelling decay with molecular length and the transition to hopping; quantum interference in π-conjugated molecules, Hückel Green's functions, magic ratios and the rules for destructive interference; thermopower and the sign of the dominant orbital; rectification, switching and spin-dependent junctions; which electronic-structure method to use for which question. Project - quantum-interference design rules for naphthalene: magic ratios for every pair of contact atoms, checked against the full transmission and the Seebeck coefficient.
---

A molecule bridging two electrodes is the ultimate miniaturisation of an electronic component and a laboratory for quantum transport at room temperature. Its conductance depends on the alignment of the frontier orbitals with $E_F$ (Modules 22–23), on how strongly it couples to the electrodes, and on the phase of its orbitals: interference between paths through the molecule can switch the current off. This module puts together the transport formalism of Part II and the electronic structure of Parts III and IV.

## 29.1 Measuring a single molecule

In a **scanning-tunnelling-microscope break junction** (STM-BJ; Xu and Tao, Science 2003) or a **mechanically controllable break junction** (MCBJ; Reed et al., 1997), a gold contact is repeatedly broken in a solution of molecules. As the gold neck thins, the conductance falls in steps of $G_0 = 2e^2/h$ (atomic contacts, Module 06); after the last gold atom breaks, a molecule may bridge the gap and a plateau appears at $10^{-2}$–$10^{-6}G_0$. Thousands of traces are compiled into a **conductance histogram**, whose peak gives the most probable single-molecule conductance and whose width reflects the variability of contact geometries. Plateau lengths tell how far the junction can be stretched; flicker noise distinguishes through-bond from through-space coupling.

**Anchoring groups** set both the coupling $\Gamma$ and the level alignment: thiols (–SH, strong covalent Au–S bond, broad histograms), amines (–NH₂, donor bonds to undercoordinated Au, narrow peaks; Venkataraman et al., 2006), pyridines, methyl sulphides, and direct Au–C bonds (very strong coupling). Amines conduct through the HOMO, pyridines through the LUMO, which the thermopower confirms.

## 29.2 The single-level model

Near $E_F$, most junctions are dominated by one frontier orbital at energy $\varepsilon_0$ coupled to the left and right electrodes with broadenings $\Gamma_L$, $\Gamma_R$ (Module 08):

$$T(E) = \frac{\Gamma_L\Gamma_R}{(E - \varepsilon_0)^2 + (\Gamma_L + \Gamma_R)^2/4},\qquad G\approx G_0\frac{\Gamma_L\Gamma_R}{(E_F - \varepsilon_0)^2}\quad(|E_F - \varepsilon_0|\gg\Gamma).$$

Typical values: $|E_F - \varepsilon_0|\approx1$–2 eV and $\Gamma\approx10$–100 meV give $G\approx10^{-3}$–$10^{-4}G_0$. Fitting $I$–$V$ curves, transition voltage spectroscopy (the minimum of a Fowler–Nordheim plot) and thermopower measurements give $\varepsilon_0$ and $\Gamma$ independently.

## 29.3 Length dependence: tunnelling and hopping

For an oligomer of $N$ units with $E_F$ in the gap, the conductance decays exponentially, $G = G_ce^{-\beta N}$ (or $e^{-\beta L}$): coherent tunnelling through the molecular "barrier". The decay constant is the imaginary wave vector of the oligomer's complex band structure at $E_F$ (Module 02): about 1 per CH₂ for alkanes (0.8–1.0 Å⁻¹), 0.2–0.4 Å⁻¹ for conjugated oligophenylenes and oligoynes. Beyond 3–5 nm the mechanism changes to **hopping**: incoherent, thermally activated, with much weaker length dependence ($G\propto1/L$) and Arrhenius temperature dependence (Choi, Kim and Frisbie, Science 2008). Charge then sits on the molecule and reorganises its geometry (Marcus theory, polarons; Module 24).

:::exercise The tunnelling decay constant of a conjugated chain
Model a conjugated oligomer as a chain of $2N$ sites with alternating hoppings $t_1 = -1.2$ and $t_2 = -0.8$ (bond alternation, eV), coupled at its ends to wide-band electrodes ($\Sigma_L = -i\Gamma/2$ on the first site and $\Sigma_R$ on the last, $\Gamma = 0.5$ eV). Write `transmission(N, E, gamma=0.5)` with $T = \Gamma^2|G_{1,2N}|^2$ and `beta(Ns, E)` returning the slope of $-\ln T$ versus $N$ from a linear fit. Compare with the complex-band prediction $\beta = 2\,\mathrm{arccosh}\big(\frac{t_1^2 + t_2^2 - E^2}{2|t_1t_2|}\big)$ for $|E|$ inside the gap.

```python starter
import numpy as np

def transmission(N, E, gamma=0.5):
    return 0.0

def beta(Ns, E):
    return 0.0
```

```python solution
import numpy as np

def transmission(N, E, gamma=0.5, t1=-1.2, t2=-0.8):
    M = 2 * N
    H = np.zeros((M, M))
    for i in range(M - 1):
        H[i, i + 1] = H[i + 1, i] = t1 if i % 2 == 0 else t2
    Sig = np.zeros((M, M), dtype=complex)
    Sig[0, 0] = Sig[-1, -1] = -0.5j * gamma
    G = np.linalg.inv(E * np.eye(M) - H - Sig)
    return gamma ** 2 * abs(G[0, -1]) ** 2

def beta(Ns, E):
    lnT = [np.log(transmission(N, E)) for N in Ns]
    return -np.polyfit(Ns, lnT, 1)[0]
```

```python tests
import numpy as np
t1, t2 = 1.2, 0.8
for E in (0.0, 0.2):
    pred = 2 * np.arccosh((t1 ** 2 + t2 ** 2 - E ** 2) / (2 * t1 * t2))
    b = beta(range(4, 12), E)
    check(abs(b - pred) < 0.01, f"E = {E}: beta = {b:.4f} per unit, complex-band prediction {pred:.4f}")
check(beta(range(4, 12), 0.0) > beta(range(4, 12), 0.35), "beta is largest at mid-gap and falls towards the band edge")
check(transmission(3, 0.0) > 30 * transmission(8, 0.0), "conductance falls by more than an order of magnitude over five units")
```

**Line by line.** The device Green's function between the two ends is the amplitude to tunnel through the chain. Inside the gap $|E| < |t_1| - |t_2| = 0.4$ eV, no propagating state exists; the Bloch factor per unit cell is real, $\lambda = e^{-\kappa}$ with $\cosh\kappa = (t_1^2 + t_2^2 - E^2)/2|t_1t_2|$, and the transmission falls as $\lambda^{2N}$, so $\beta = 2\kappa$ per unit. Mid-gap gives the strongest decay; near the band edges $\kappa\to0$. Contact effects only change the prefactor $G_c$, which is why $\beta$ is a robust molecular property while absolute conductances depend on anchoring.
:::

## 29.4 Quantum interference

Electrons traverse a molecule along all paths at once, and the transmission is the squared sum of their amplitudes. In cross-conjugated or *meta*-connected aromatic molecules, paths cancel at $E_F$: **destructive quantum interference** (DQI) suppresses the conductance by orders of magnitude (Guédon et al., *Nature Nanotech.* 2012; Arroyo et al., *Angew. Chem.* 2013). In the weak-coupling limit,

$$T(E)\approx\Gamma_L\Gamma_R|G_{ij}(E)|^2,$$

where $G_{ij}$ is the isolated molecule's Green's function between the contact atoms $i$ and $j$. Within Hückel theory at the gap centre ($E = \alpha$), $G = -H^{-1}$, and Lambert's **magic ratios** $M_{ij} = |G_{ij}(E_F)|^2/|G_{kl}(E_F)|^2$ predict conductance ratios of different connectivities from a table of integers (Geng et al., JACS 2015). For alternant hydrocarbons (bipartite graphs), $G_{ij}(\alpha) = 0$ when $i$ and $j$ are on the same sublattice ("starred" and "unstarred" atoms): *meta*-benzene and many naphthalene connectivities. The curly-arrow rules (Stuyver, Fias, De Proft, Geerlings) and graphical rules (Markussen, Stadler and Thygesen; Tsuji and Yoshizawa's orbital rule) give the same answers by hand.

DQI is not a curiosity: it produces the largest conductance on/off ratios, sharp antiresonances whose steep $T(E)$ enhances thermopower (Module 15), and it survives at room temperature because it is a property of the orbitals, not of phase-breaking-sensitive long paths.

:::widget qibenzene
:::

:::exercise Para, meta and ortho benzene
In Hückel theory with $\alpha = 0$ and hopping $\beta = -2.7$ eV, attach wide-band leads ($\Sigma = -i\Gamma/2$) to atoms $i$ and $j$ of benzene. Write `benzene_T(E, i, j, gamma=0.3)` returning $T(E) = \Gamma^2|G_{ij}(E)|^2$ with $G = (E - H - \Sigma_L - \Sigma_R)^{-1}$. Atoms are numbered 0–5 around the ring.

```python starter
import numpy as np

def benzene_T(E, i, j, gamma=0.3):
    return 0.0
```

```python solution
import numpy as np

def benzene_T(E, i, j, gamma=0.3, b=-2.7):
    H = np.zeros((6, 6))
    for k in range(6):
        H[k, (k + 1) % 6] = H[(k + 1) % 6, k] = b
    Sig = np.zeros((6, 6), dtype=complex)
    Sig[i, i] += -0.5j * gamma
    Sig[j, j] += -0.5j * gamma
    G = np.linalg.inv((E + 1e-9j) * np.eye(6) - H - Sig)     # tiny eta: orbitals with nodes on both contacts stay sharp
    return gamma ** 2 * abs(G[i, j]) ** 2
```

```python tests
import numpy as np
para, meta, ortho = benzene_T(0.0, 0, 3), benzene_T(0.0, 0, 2), benzene_T(0.0, 0, 1)
check(meta < 1e-12, f"meta: destructive interference at the gap centre, T = {meta:.1e}")
check(abs(para / ortho - 1) < 0.05, f"para and ortho are equal at E = 0: |G_03| = |G_01| = 1/(2|beta|) (ratio {para / ortho:.3f})")
check(benzene_T(1.0, 0, 2) > 1e-4, "meta transmission is not zero away from the gap centre: an antiresonance, not a gap")
check(abs(max(benzene_T(E, 0, 3) for E in np.linspace(-5.6, -5.2, 4001)) - 1) < 1e-3, "on resonance with the lowest orbital (E = 2 beta) para transmits perfectly")
```

**Line by line.** With leads on atoms 0 and 2 (*meta*), $G_{02}(0)$ vanishes: in the isolated ring $G_{02}(E) = \sum_n\psi_n(0)\psi_n(2)/(E - \varepsilon_n)$, and at $E = 0$ the contributions of the occupied and empty orbitals cancel pairwise, because in a bipartite lattice orbitals $\pm\varepsilon$ have the same amplitudes on one sublattice and opposite on the other, and 0 and 2 are on the same sublattice. Ortho and para connect opposite sublattices and add constructively; in benzene both have $|G_{ij}(0)| = 1/(2|\beta|)$ (with opposite signs), so their weak-coupling conductances are equal at the gap centre, a prediction confirmed experimentally once contact effects are accounted for. Near $E = 2\beta$ (the nodeless lowest orbital, equally weighted on all atoms and therefore equally coupled to both leads) the para transmission reaches 1. A small $i\eta$ is needed because at $E = \pm\beta$ one orbital of each degenerate pair has nodes on both para atoms: it does not couple to the leads at all and remains an infinitely sharp, decoupled state.
:::

## 29.5 Thermopower, rectification and spin

**Thermopower.** In the linear regime $S = -\frac{\pi^2k_B^2T}{3e}\frac{\partial\ln T(E)}{\partial E}\big|_{E_F}$ (Mott formula, Module 15). HOMO conduction gives $S > 0$, LUMO conduction $S < 0$: the sign identifies the transport orbital (Reddy, Jang, Segalman and Majumdar, Science 2007). Near a DQI antiresonance $\partial\ln T/\partial E$ is very large, a route to high thermoelectric efficiency in molecular films.

**Rectification.** Asymmetric junctions rectify through asymmetric coupling combined with charging (Module 22), through a donor–acceptor level alignment that crosses under bias (Aviram–Ratner), or through an asymmetric potential drop. Ratios above 100 have been achieved in self-assembled monolayers (Chen et al., *Nature Nanotech.* 2017).

**Spin.** Molecules with spin (radicals, metal complexes, single-molecule magnets) show Kondo resonances when strongly coupled (Module 31), spin-flip inelastic steps when weakly coupled, spin-crossover switching, and spin filtering between ferromagnetic electrodes. **Chiral-induced spin selectivity** (CISS): electrons transmitted through chiral molecules acquire spin polarisation, sometimes tens of per cent, far beyond what light-element spin–orbit coupling seems to permit (Naaman and Waldeck); its microscopic origin, possibly involving orbital polarisation and electrode spin–orbit coupling, is an open problem.

**Choosing the method.** Level alignment: DFT+Σ, GW or EOM-CC with image-charge corrections. Interference and trends across a family: Hückel or DFT transmission (DQI is robust). Weak coupling with charging: master equations (Module 30). Open shells and Kondo: multireference plus NRG/DMFT (Modules 28, 31). Vibrations: LOE or SCBA (Module 24).

:::quiz multi
Which statements are correct?
- [x] The tunnelling decay constant β is set by the imaginary wave vector of the molecular backbone at $E_F$
- [x] In Hückel theory, connecting two atoms of the same sublattice of an alternant hydrocarbon gives destructive interference at the gap centre
- [ ] A positive Seebeck coefficient indicates LUMO-dominated transport
- [x] Long molecular wires change from tunnelling to thermally activated hopping
> A positive thermopower means $\partial T/\partial E < 0$ at $E_F$: the transmission rises towards lower energies, toward the HOMO. Hopping takes over beyond a few nanometres, where tunnelling has died out.
:::

## Challenge questions

1. **Why β per CH₂ is about 1.** Estimate the tunnelling decay through an alkane from a HOMO–LUMO gap of about 8 eV and a σ-bond coupling of about 4 eV, treating the chain as a two-band tight-binding model.

:::answer Answer
For a two-band chain with gap $\Delta$ and inter-unit coupling $t$, at mid-gap $\cosh\kappa\approx1 + \Delta^2/8t^2$ (from the exercise formula with $|t_1|, |t_2|$ chosen to give the gap). With $\Delta = 8$ eV and $t\approx4$ eV, $\cosh\kappa\approx1.5$, $\kappa\approx0.96$ per unit and $\beta = 2\kappa$ per two-site unit. Per CH₂, with one effective site per CH₂ group, this is about 1. The real alkane value, 0.9–1.0 per CH₂, reflects exactly this: a wide gap and strong σ coupling.
:::

2. **Is DQI destroyed by electron–electron interactions?** Pariser–Parr–Pople calculations show that DQI positions shift but survive. Why does the antiresonance persist?

:::answer Answer
The zero of $G_{ij}(E)$ in a bipartite (alternant) molecule follows from particle–hole (chiral) symmetry, which the PPP Hamiltonian at half filling also has. Interactions renormalise the orbital energies and amplitudes, and can move the zero away from the gap centre when the symmetry is broken (heteroatoms, substituents, asymmetric level alignment), but they do not remove the cancellation, which is enforced by symmetry rather than by a fine-tuned parameter. Experiments see DQI at room temperature for exactly this reason.
:::

3. **A molecular switch.** How could you use DQI to build a switch controlled by a redox reaction?

:::answer Answer
Choose a molecule whose two redox states have different conjugation patterns: for example anthraquinone (cross-conjugated, DQI, low conductance) versus its reduced form dihydroanthracene (linearly conjugated, constructive, high conductance), demonstrated with on/off ratios of about 10–100 (Darwish et al.). Electrochemical gating changes the oxidation state, switching the interference pattern rather than merely shifting a level, and so gives a large, robust on/off ratio.
:::

## Plan your project: interference design rules for naphthalene

You will compute the Hückel Green's function of naphthalene at the gap centre, tabulate the conductance magic ratios for all pairs of contact atoms, check them against the full transmission with weakly coupled wide-band leads, and compute the room-temperature Seebeck coefficient for a constructive and a destructive connectivity with a gate-shifted Fermi level.

**What to build.**

1. The Hückel Hamiltonian of naphthalene (10 carbon atoms; 11 bonds; $\beta = -2.7$ eV) with atoms 4 and 9 as the bridgehead atoms.
2. The magic-ratio table $M_{ij} = (G_{ij}(0)|\beta|)^2$ with $G = -H^{-1}$.
3. The transmission $T(E)$ for weak coupling ($\Gamma = 0.05$ eV) at $E = 0$ and comparison $T_{ij}(0)/T_{kl}(0)$ with $M_{ij}/M_{kl}$.
4. The Seebeck coefficient $S = -\frac{\pi^2k_B^2T}{3e}\frac{\partial\ln T}{\partial E}$ at $E_F = 0.5$ eV (a gate or anchoring shift) for one constructive and one destructive pair.

**Plan before you code.** Which pairs are on the same sublattice? How large is the conductance ratio between the best and worst constructive pairs? What sign of $S$ do you expect near an antiresonance?

**Milestones.** (1) Green's function. (2) Magic-ratio table. (3) Transmission check. (4) Thermopower.

:::answer Full solution with line-by-line explanation
```python
import numpy as np

bonds = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 9), (9, 0), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9)]
b = -2.7
H = np.zeros((10, 10))
for i, j in bonds:
    H[i, j] = H[j, i] = b

G0 = -np.linalg.inv(H)                      # Green's function at E = alpha = 0
M = (G0 * abs(b)) ** 2                      # magic ratios (dimensionless)
print("magic ratios M_ij = (G_ij |beta|)^2 (x 9 to show the integers):")
print((9 * M).round(2))

def T(E, i, j, gamma=0.05):
    Sig = np.zeros((10, 10), dtype=complex)
    Sig[i, i] -= 0.5j * gamma; Sig[j, j] -= 0.5j * gamma
    G = np.linalg.inv(E * np.eye(10) - H - Sig)
    return gamma ** 2 * abs(G[i, j]) ** 2

pairs = [(0, 3), (0, 1), (1, 6), (0, 5), (1, 2), (0, 2), (1, 5)]
ref = (0, 3)
print("pair   magic ratio   T(0)/T(0,3)  M/M(0,3)")
for p in pairs:
    print(f"{p}   {M[p]:10.4f}   {T(0.0, *p) / T(0.0, *ref):10.4f}   {M[p] / M[ref]:8.4f}")

kB, Tk = 8.617e-5, 300.0
def seebeck(EF, i, j, dE=1e-4):
    dlnT = (np.log(T(EF + dE, i, j)) - np.log(T(EF - dE, i, j))) / (2 * dE)
    return -np.pi ** 2 * kB ** 2 * Tk / 3 * dlnT * 1e6            # microvolts per kelvin
for p, name in (((0, 3), "constructive"), ((0, 2), "destructive")):
    print(f"{name} {p}: T(0.5 eV) = {T(0.5, *p):.2e}, S = {seebeck(0.5, *p):+.1f} uV/K")
```

**Green's function.** At the gap centre the Hückel Green's function is $-H^{-1}$, real and symmetric. Multiplying by $|\beta|$ makes it dimensionless and parameter-free: $9M_{ij}$ is a table of integers (4, 1, 0 for naphthalene: $G_{ij}|\beta|\in\{\pm2/3, \pm1/3, 0\}$).

**Magic ratios.** Pairs on the same sublattice (for example 0 and 2, or 1 and 5) have $M = 0$: destructive interference. Among constructive pairs, those with $|G_{ij}||\beta| = 2/3$, such as (0, 1), (0, 3) and (5, 6), have magic integer 4, and all others, such as (1, 6), (0, 5) and (1, 2), have magic integer 1: a fourfold conductance difference predicted without any calculation of contacts.

**Check.** With weak coupling the computed transmission ratios match the magic ratios to four digits, confirming that $T\approx\Gamma^2|G_{ij}|^2$ when $\Gamma\ll$ the HOMO–LUMO gap.

**Thermopower.** Shifting $E_F$ to 0.5 eV (towards the LUMO at 1.67 eV, since the LUMO of naphthalene lies at $0.618|\beta|$) gives a negative $S$ for the constructive pair, typical of LUMO transport, of about $-5$ μV/K. For the destructive pair the transmission is 40 times smaller at 0.5 eV, but rising steeply away from the antiresonance at $E = 0$, so $S\approx-35$ μV/K, almost seven times larger: a quantitative version of the argument that DQI enhances thermopower at the cost of conductance.
:::

## The research frontier

- **Room-temperature quantum interference devices**: DQI switches, thermoelectric materials based on molecular monolayers (Lambert's group; Gemma et al.), and robustness to fluctuations and dephasing.
- **Chiral-induced spin selectivity**: theory beyond single-particle spin–orbit coupling (electron correlation, electrode spin–orbit, orbital polarisation, vibrations) and quantitative comparison with magnetoresistance and photoemission experiments.
- **Single-molecule spintronics**: spin-crossover junctions, molecular qubits read out electrically, and molecules coupled to superconductors (Yu–Shiba–Rusinov states).
- **Data-driven molecular electronics**: high-throughput DFT/NEGF screening and machine-learning models trained on break-junction databases to design molecules with targeted conductance and thermopower.

**Read next.** Cuevas and Scheer, *Molecular Electronics* (World Scientific, 2nd ed. 2017). Su, Venkataraman et al., "Chemical principles of single-molecule electronics", *Nat. Rev. Mater.* 1, 16002 (2016). Lambert, "Basic concepts of quantum interference and electron transport in single-molecule electronics", *Chem. Soc. Rev.* 44, 875 (2015). Evers, Korytár, Tewari and van Ruitenbeek, "Advances and challenges in single-molecule electron transport", *Rev. Mod. Phys.* 92, 035001 (2020).
