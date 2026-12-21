---
title: "Coulomb Blockade and Master Equations"
part: Part V · Strongly Correlated Transport
focus: ★★★ Essential
time: 8 h
summary: Transport when the charging energy wins over the coupling. Single-electron charging and the orthodox theory of the single-electron transistor; the constant-interaction model; addition energies, shell filling and spin; sequential tunnelling rates and the Pauli master equation; Coulomb oscillations and diamonds, excited-state lines and negative differential resistance; asymmetric coupling, spin degeneracy and current rectification; cotunnelling inside the diamonds; Franck–Condon blockade; double dots, Pauli spin blockade and spin qubits; when the master equation fails (Γ ≈ k_BT) and what replaces it. Project - Coulomb diamonds of a two-orbital quantum dot from a general master equation, with addition energies read off the stability diagram.
---

In Parts II–III the electrons in a device interacted only through a mean field. When a small island is weakly coupled to its leads, adding a single electron costs an energy $E_C = e^2/C$ that can exceed $k_BT$ and the level broadening $\Gamma$. Charge then becomes quantised on the island, and transport proceeds one electron at a time. This is the regime of single-electron transistors, quantum-dot spin qubits, weakly coupled molecules and nanocrystals, and it requires a different language: many-body states of the island and rate equations between them.

## 30.1 Charging energy and the single-electron transistor

An island with total capacitance $C_\Sigma = C_L + C_R + C_g$ to its leads and gate holds $N$ excess electrons with electrostatic energy

$$E(N) = \frac{(Ne - C_gV_g)^2}{2C_\Sigma}\quad\Rightarrow\quad\mu(N) = E(N) - E(N - 1) = \Big(N - \frac12\Big)E_C - e\alpha V_g,$$

with $E_C = e^2/C_\Sigma$ and the gate lever arm $\alpha = C_g/C_\Sigma$. Current flows only when some electrochemical potential $\mu(N)$ lies inside the bias window: otherwise the charge is frozen (**Coulomb blockade**). Sweeping $V_g$ at small bias gives sharp **Coulomb oscillations** of the conductance, one per added electron, separated by $\Delta V_g = E_C/e\alpha$. Plotting $dI/dV$ against $V_g$ and $V$ gives the **Coulomb diamonds**: blockaded rhombi whose height measures the addition energy and whose slopes give the capacitance ratios. Observing them requires $E_C\gg k_BT$ (islands below about 10 nm at room temperature) and tunnel resistances $R_{L,R}\gg h/e^2\approx25.8$ kΩ so that charge is a good quantum number.

## 30.2 Quantum dots: the constant-interaction model

In semiconductor quantum dots, carbon nanotubes and molecules, the island also has discrete single-particle levels $\varepsilon_i$. The **constant-interaction model** writes the energy of a many-body state with occupations $\{n_i\}$ as

$$E(\{n_i\}) = \sum_i\varepsilon_in_i + \frac U2N(N - 1) - e\alpha V_gN,\qquad N = \sum_in_i,$$

so the **addition energy** $E_{add}(N) = \mu(N + 1) - \mu(N)$ is $U$ when the next electron enters the same (spin-degenerate) orbital and $U + \Delta\varepsilon$ when it starts a new shell. Shell filling in circular dots (2, 6, 12 electrons; Tarucha et al., PRL 1996), fourfold shells in nanotubes and Hund's-rule spin states all show up as pattern of diamond sizes. Exchange, spin–orbit and orbital degeneracies go beyond the constant-interaction model but fit the same framework.

## 30.3 Sequential tunnelling and the Pauli master equation

To lowest order in the coupling, an electron tunnels from lead $\alpha$ into the dot, changing the state from $a$ ($N$ electrons) to $b$ ($N + 1$), at the Fermi golden-rule rate

$$W_{b\leftarrow a}^{\alpha,+} = \Gamma_\alpha^{(i)}f_\alpha(E_b - E_a),\qquad W_{a\leftarrow b}^{\alpha,-} = \Gamma_\alpha^{(i)}\big[1 - f_\alpha(E_b - E_a)\big]\qquad(\hbar = 1),$$

with $\Gamma_\alpha^{(i)} = 2\pi\rho_\alpha|t_{\alpha i}|^2$ the tunnelling rate into orbital $i$. The occupation probabilities of the many-body states obey the **Pauli master equation**

$$\frac{dP_b}{dt} = \sum_a\big[W_{b\leftarrow a}P_a - W_{a\leftarrow b}P_b\big],$$

whose stationary solution (with $\sum P = 1$) gives the current $I = e\sum_{a,b}\big[W_{b\leftarrow a}^{L,+} - W_{b\leftarrow a}^{L,-}\big]P_a$, counting electrons entering from the left. This is valid for $\Gamma\ll k_BT$; coherences between degenerate states require the full reduced density matrix (Bloch–Redfield, Lindblad, real-time diagrammatics).

:::exercise Spin degeneracy makes the current rectify
A single spin-degenerate level with $U\to\infty$ can be empty or singly occupied (spin ↑ or ↓). Deep in the bias window ($e|V|\gg k_BT$, level inside the window), the master equation for $V > 0$ (electrons enter from the left, leave to the right) is

$$\dot P_0 = -2\Gamma_LP_0 + \Gamma_R(P_\uparrow + P_\downarrow),\qquad\dot P_\sigma = \Gamma_LP_0 - \Gamma_RP_\sigma.$$

Write `uinf_current(gL, gR)` returning the stationary currents $(I_+, I_-)$ (in units of $e$ per unit time) for positive and negative bias (for $V < 0$ swap the roles of the leads), solving the $3\times3$ master equation numerically with the normalisation condition. Check $I_+ = \frac{2\Gamma_L\Gamma_R}{2\Gamma_L + \Gamma_R}$ and compare with `qt.master_equation_dot` at large $U$.

```python starter
import numpy as np

def uinf_current(gL, gR):
    return 0.0, 0.0
```

```python solution
import numpy as np

def uinf_current(gL, gR):
    def solve(gin, gout):
        M = np.array([[-2 * gin, gout, gout],
                      [gin, -gout, 0.0],
                      [gin, 0.0, -gout]])
        A = np.vstack([M, np.ones(3)])
        P = np.linalg.lstsq(A, np.array([0, 0, 0, 1.0]), rcond=None)[0]
        return 2 * gin * P[0]                    # electrons entering from the source lead per unit time
    return solve(gL, gR), -solve(gR, gL)
```

```python tests
import numpy as np
import qt
Ip, Im = uinf_current(1.0, 0.2)
check(abs(Ip - 2 * 1.0 * 0.2 / (2 * 1.0 + 0.2)) < 1e-12, "I(+) = 2 gL gR / (2 gL + gR)")
check(abs(Im + 2 * 1.0 * 0.2 / (2 * 0.2 + 1.0)) < 1e-12, "I(-) = -2 gL gR / (gL + 2 gR)")
check(abs(Ip / Im) < 0.7, f"asymmetric coupling + spin degeneracy -> rectification ratio |I+/I-| = {abs(Ip / Im):.3f}")
Iq, _ = qt.master_equation_dot(1.0, 0.0, 50.0, gL=1.0, gR=0.2, kT=0.005)
check(abs(Iq - Ip) < 1e-6, "agrees with the library's master equation for a level deep in the window with large U")
check(abs(sum(uinf_current(0.5, 0.5))) < 1e-12, "symmetric coupling: no rectification")
```

**Line by line.** The empty dot can be filled by either spin from the source, at total rate $2\Gamma_{in}$; an occupied dot empties to the drain at $\Gamma_{out}$, and the infinite $U$ forbids double occupation. Solving the stationary equations with the normalisation row gives $P_0 = \Gamma_{out}/(2\Gamma_{in} + \Gamma_{out})$, so $I = 2\Gamma_{in}P_0 = 2\Gamma_{in}\Gamma_{out}/(2\Gamma_{in} + \Gamma_{out})$. When the strongly coupled lead is the source, the dot is almost always occupied and the weak drain limits the current; when the weak lead is the source, its rate is doubled by the two spin channels. Without interaction ($U = 0$) the two spins would be independent and the current symmetric. This is the same rectification mechanism as Module 22's self-consistent junction, now in the fully quantised limit.
:::

:::widget coulombdiamond
:::

## 30.4 Beyond sequential tunnelling

**Cotunnelling.** Inside a diamond, first-order processes are blocked, but second-order processes transfer an electron through a virtual state: elastic cotunnelling (the dot returns to its initial state; current $\propto\Gamma_L\Gamma_R/E_{add}^2\cdot V$) and inelastic cotunnelling (the dot ends in an excited state; onset at $e|V| = \Delta$, giving horizontal lines inside diamonds that measure excitation energies, Zeeman splittings and singlet–triplet gaps directly; De Franceschi et al., PRL 2001). At low temperature, coherent spin-flip cotunnelling builds the Kondo effect (Module 31).

**Franck–Condon blockade.** If the charge state couples strongly to a vibration (displacement parameter $g = \lambda^2/\omega^2$), tunnelling into the vibrational ground state of the new charge state is exponentially suppressed, $\propto e^{-g}$: the current is blocked at low bias and proceeds through vibrational sidebands, with avalanche-like noise (Koch and von Oppen, PRL 2005; Leturcq et al., *Nature Phys.* 2009 in nanotubes).

**Double dots and spin blockade.** Two dots in series have a honeycomb stability diagram with triple points. Pauli spin blockade: in the (1,1) → (0,2) transition only the singlet can enter the doubly occupied dot; a triplet blocks the current until spin relaxes. This is how spin qubits in GaAs, Si and Ge dots are read out (Ono et al., Science 2002; Petta et al., Science 2005), and how hyperfine and spin–orbit interactions are measured.

**When it fails.** For $\Gamma\gtrsim k_BT$, level broadening and higher-order processes matter: real-time diagrammatic expansions (Schoeller and Schön), the resonant-tunnelling approximation, hierarchical equations of motion (HEOM), and NRG or QMC for the equilibrium properties (Modules 31, 40, 41).

:::quiz multi
Which statements are correct?
- [x] Coulomb diamonds have heights equal to the addition energies
- [x] Inelastic cotunnelling produces bias-independent lines inside the diamonds at the excitation energy
- [ ] The Pauli master equation is valid when $\Gamma\gg k_BT$
- [x] Pauli spin blockade lets a double dot distinguish singlet from triplet states
> The master equation treats tunnelling to lowest order and neglects level broadening, so it needs $\Gamma\ll k_BT$; for stronger coupling, cotunnelling, Kondo and broadening effects require higher-order or nonperturbative methods.
:::

## Challenge questions

1. **How small must the island be?** Estimate the diameter of a metallic sphere in vacuum whose charging energy is $10k_BT$ at 300 K.

:::answer Answer
The self-capacitance of a sphere of radius $r$ is $4\pi\varepsilon_0r$, so $E_C = e^2/(4\pi\varepsilon_0r) = 1.44\ \text{eV·nm}/r$. Requiring $E_C = 10\times25.9$ meV $= 0.26$ eV gives $r\approx5.6$ nm, a diameter of about 11 nm in vacuum; on a substrate or in a dielectric with $\varepsilon_r\approx4$ and with lead capacitances, a few nanometres. Room-temperature single-electron devices therefore need molecular or nanocrystal islands.
:::

2. **Degeneracy shifts the peaks.** For a spin-degenerate level with $U\to\infty$ and symmetric coupling, find where the zero-bias sequential-tunnelling conductance peaks as a function of the level position $\varepsilon - \mu$.

:::answer Answer
In linear response the conductance is proportional to the rate of 0 ↔ 1 transitions at equilibrium, $G\propto P_0\cdot2f(x)$ with $x = (\varepsilon - \mu)/k_BT$ and $P_0 = 1/(1 + 2e^{-x})$ the equilibrium probability of the empty dot (the factor 2 counts the two spin states that can be entered). Using $f(x) = 1/(1 + e^x)$, $G\propto\frac{2}{(1 + 2e^{-x})(1 + e^{x})} = \frac{2}{e^{x} + 2e^{-x} + 3}$. The denominator is smallest when $e^x = 2e^{-x}$, i.e. $x = \frac12\ln2$. The peak therefore occurs with the level $\frac{k_BT}{2}\ln2$ **above** $\mu$ (a master-equation calculation gives 0.345 $k_BT$ against $\frac12\ln2 = 0.347$), and the peak at the other side of the $N = 1$ diamond shifts the opposite way. The temperature dependence of peak positions measures the ground-state degeneracies and the entropy change on charging.
:::

3. **Negative differential resistance.** In the constant-interaction model with an excited state that couples weakly to the drain, the current can decrease when the bias increases. Explain.

:::answer Answer
When the bias brings the excited state into the window, electrons can enter it from the source. If it couples weakly to the drain, an electron that enters it stays a long time, and while it is there no other electron can enter (Coulomb blockade). The dot is trapped in a slow state, and the total current falls although a new channel has opened: negative differential resistance, a hallmark of interacting rate equations that has no counterpart in non-interacting Landauer transport.
:::

## Plan your project: Coulomb diamonds of a two-orbital dot

You will write a general Pauli master equation for a dot with $M$ spin-orbitals in the constant-interaction model and compute the stability diagram $dI/dV(V_g, V)$ of a dot with two spin-degenerate orbitals ($\varepsilon_0 = 0$, $\varepsilon_1 = 0.3$, $U = 1$, all $\Gamma = 10^{-3}$, $k_BT = 0.01$, symmetric bias).

**What to build.**

1. The $2^M$ Fock states, their energies $E = \sum\varepsilon_in_i + UN(N - 1)/2 - eV_gN$ (lever arm 1).
2. The rate matrix with in and out rates from each lead for each spin-orbital, and the left-lead current matrix.
3. The stationary solution and $I(V_g, V)$ on an 81 × 81 grid; $dI/dV$ by finite differences.
4. Zero-bias conductance peaks in $V_g$, and diamond heights from fine bias sweeps through the centres of the $N = 1$ and $N = 2$ diamonds.

**Plan before you code.** At which $V_g$ do you expect zero-bias peaks? How tall is the $N = 2$ diamond compared with $N = 1$? Where do excited-state lines appear?

**Milestones.** (1) States and energies. (2) Rates and stationary probabilities. (3) The map. (4) Addition energies.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import itertools

def fermi(E, mu, kT):
    return 1 / (np.exp(np.clip((E - mu) / kT, -700, 700)) + 1)

def dot_current(V, Vg, eps, U, gL, gR, kT=0.01):
    M = len(eps)
    states = list(itertools.product([0, 1], repeat=M)); idx = {s: i for i, s in enumerate(states)}
    E = np.array([np.dot(eps, s) + U * sum(s) * (sum(s) - 1) / 2 - Vg * sum(s) for s in states])
    n = len(states); W = np.zeros((n, n)); JL = np.zeros((n, n))
    for a, s in enumerate(states):
        for i in range(M):
            if s[i]:
                continue
            t = list(s); t[i] = 1; b = idx[tuple(t)]; dE = E[b] - E[a]
            for g, mu, left in ((gL[i], V / 2, True), (gR[i], -V / 2, False)):
                win, wout = g * fermi(dE, mu, kT), g * (1 - fermi(dE, mu, kT))
                W[b, a] += win; W[a, b] += wout
                if left:
                    JL[b, a] += win; JL[a, b] -= wout
    A = np.vstack([W - np.diag(W.sum(axis=0)), np.ones(n)])
    P = np.linalg.lstsq(A, np.r_[np.zeros(n), 1.0], rcond=None)[0]
    return np.sum(JL @ P)

eps = np.array([0.0, 0.0, 0.3, 0.3])            # two orbitals, each spin degenerate (spin-orbitals 0,1 and 2,3)
U, g = 1.0, np.full(4, 1e-3)
Vgs = np.linspace(-0.5, 2.5, 81); Vs = np.linspace(-1.5, 1.5, 81)
I = np.array([[dot_current(V, Vg, eps, U, g, g) for V in Vs] for Vg in Vgs])
G = np.gradient(I, Vs, axis=1)

G0 = G[:, len(Vs) // 2]
peaks = [Vgs[i] for i in range(1, len(Vgs) - 1) if G0[i] > G0[i - 1] and G0[i] > G0[i + 1] and G0[i] > 1e-5]
print("zero-bias conductance peaks at Vg =", np.round(peaks, 3))
Vf = np.linspace(0, 1.6, 641)                                # fine bias sweep through each diamond centre
for Vc, name in ((0.5, "N = 1"), (1.65, "N = 2")):
    If = np.array([dot_current(V, Vc, eps, U, g, g) for V in Vf])
    Vth = Vf[np.argmax(np.gradient(If, Vf))]
    print(f"{name} diamond (Vg = {Vc}): first dI/dV peak at V = {Vth:.3f} -> addition energy {Vth:.3f}")
print("blockaded fraction of the map: %.2f" % np.mean(abs(I) < 1e-6))
```

**States and energies.** The four spin-orbitals give 16 Fock states with $N = 0\ldots4$. The constant-interaction energy depends only on which orbitals are filled and on $N$.

**Rates.** Every transition adds or removes one electron in one spin-orbital. The in-rate from a lead is the bare rate times the lead's Fermi function at the transition energy $E_b - E_a$; the out-rate uses $1 - f$. The left-lead current matrix records electrons entering (+) and leaving (−) through the left lead.

**Stationary state.** The rate matrix has columns summing to zero; replacing the redundant equation by normalisation gives the probabilities, and the current is $\sum JP$.

**Results.** Zero-bias peaks appear at $V_g = -0.013$ (0 → 1 electron), 1.000 (1 → 2, same orbital: $\varepsilon_0 + U$) and 2.312 (2 → 3, new orbital: $\varepsilon_1 + 2U = 2.3$); the small offsets of about $\pm\frac12k_BT\ln2$ are the degeneracy shifts of challenge question 2. At the centre of the $N = 1$ diamond the first $dI/dV$ peak is at $V = 0.998\approx U$ (symmetric bias: each lead moves by $V/2$, so the diamond height equals the addition energy); in the $N = 2$ diamond it is at $V = 1.275$, close to $U + \Delta\varepsilon = 1.3$: the closed-shell diamond is larger by the level spacing, the shell-filling signature. Outside the diamonds the $dI/dV$ map shows extra lines running parallel to the diamond edges where the excited orbital enters the bias window.
:::

## The research frontier

- **Spin qubits at scale**: silicon and germanium quantum-dot arrays, shuttling, and readout via Pauli spin blockade at elevated temperatures (1 K and above); modelling charge noise and valley physics.
- **Molecular and nanocrystal single-electron devices**: room-temperature Coulomb blockade, vibrational (Franck–Condon) effects and thermoelectric single-electron heat engines (Josefsson et al., *Nature Nanotech.* 2018).
- **Beyond the master equation**: hierarchical equations of motion, tensor-network influence functionals and quantum Monte Carlo for transport at $\Gamma\sim k_BT$, and full counting statistics of single-electron transfer.
- **Coulomb blockade in topological devices**: charge-sensing and Coulomb-blockade spectroscopy of Majorana islands (teleportation signatures, $2e$–$1e$ periodicity transitions).

**Read next.** Beenakker, "Theory of Coulomb-blockade oscillations in the conductance of a quantum dot", *PRB* 44, 1646 (1991). Kouwenhoven et al., "Electron transport in quantum dots" (NATO ASI, 1997). Hanson, Kouwenhoven, Petta, Tarucha and Vandersypen, "Spins in few-electron quantum dots", *Rev. Mod. Phys.* 79, 1217 (2007). Ihn, *Semiconductor Nanostructures* (OUP, 2010).
