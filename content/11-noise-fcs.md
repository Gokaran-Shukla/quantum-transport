---
title: "Shot Noise and Full Counting Statistics"
part: Part II · Coherent Transport
focus: ★★ Important
time: 7 h
summary: The current fluctuates, and the fluctuations carry information the average does not. Thermal and shot noise; Schottky's formula and the Fano factor; the scattering-theory result S = 2eV G0 ΣT(1−T) and its finite-temperature form; Fano factors of tunnel junctions, double barriers, diffusive wires (1/3) and chaotic cavities (1/4); measuring fractional charge; full counting statistics and the Levitov–Lesovik formula; noise in sequential tunnelling; and noise as a probe of interactions and of the charge carriers. Project - from random-matrix-like disordered wires to the 1/3 Fano factor, and a Monte Carlo of electron counting compared with the binomial cumulants.
---

"The noise is the signal" (Landauer, 1998). The average current through a conductor is set by the sum of its transmission eigenvalues; its fluctuations depend on the distribution of the eigenvalues, on the charge of the carriers, and on correlations between them. Shot noise measured the fractional charge $e/3$ of Laughlin quasiparticles, the charge $2e$ of Cooper pairs in Andreev reflection, and the bimodal distribution of transmissions in disordered wires. This module develops the scattering theory of noise and its generalisation to all moments, the full counting statistics.

## 11.1 Thermal and shot noise

The current noise spectral density is the Fourier transform of the current–current correlation function,

$$S(\omega) = \int dt\,e^{i\omega t}\big\langle\{\delta\hat I(t), \delta\hat I(0)\}\big\rangle,\qquad \delta\hat I = \hat I - \langle\hat I\rangle,$$

(symmetrised, so that $S$ is real and even; many papers include a factor 2 for positive frequencies only). Two sources dominate at low frequency:

- **Thermal (Johnson–Nyquist) noise**, $S = 4k_BTG$, present in equilibrium and fixed by the fluctuation–dissipation theorem (Module 05).
- **Shot noise**, from the discreteness of charge. If electrons pass independently and rarely (Poisson process) the noise is $S = 2e\langle I\rangle$ (Schottky, 1918).

The **Fano factor** $F = S/2e\langle I\rangle$ measures the deviation from Poisson statistics: $F = 1$ for uncorrelated carriers, $F < 1$ (sub-Poissonian) when the Pauli principle regularises the flow, $F > 1$ for bunched transport.

## 11.2 Scattering theory of noise

For a two-terminal conductor with transmission eigenvalues $T_n$, scattering theory (Lesovik 1989; Büttiker 1990) gives the zero-frequency noise

$$S = \frac{4e^2}{h}\int dE\sum_n\Big\{T_n\big[f_L(1 - f_L) + f_R(1 - f_R)\big] + T_n(1 - T_n)(f_L - f_R)^2\Big\}$$

(spin degeneracy 2 included). The first term is thermal; the second is shot noise, from **partition** of the incoming electrons between transmission and reflection. At zero temperature only the second survives:

$$S = 2e|V|G_0\sum_nT_n(1 - T_n),\qquad F = \frac{\sum_nT_n(1 - T_n)}{\sum_nT_n}.$$

Open channels ($T = 1$) and closed channels ($T = 0$) are noiseless: an electron either always passes or never does, so there is no randomness. Maximum noise per channel is at $T = \frac12$. At finite temperature the full expression becomes

$$S = 4k_BTG_0\sum_nT_n^2 + 2eVG_0\coth\Big(\frac{eV}{2k_BT}\Big)\sum_nT_n(1 - T_n),$$

which crosses over from $4k_BTG$ at $eV\ll k_BT$ to pure shot noise at $eV\gg k_BT$. The crossover voltage $eV\approx2k_BT$ provides **primary noise thermometry** (Spietz et al., *Science* 2003): it measures temperature in terms of $e$ and $k_B$ only.

:::widget noise
:::

:::quiz single
A quantum point contact is tuned to the middle of the first step, $G = 0.5G_0$, so that one channel has $T = 0.5$. What is the Fano factor?
- [ ] 1
- [x] 0.5
- [ ] 0.25
- [ ] 0
> $F = T(1 - T)/T = 1 - T = 0.5$. On a plateau ($T = 1$) the shot noise vanishes, and between plateaus it peaks: the noise of a QPC versus gate voltage is a series of humps that vanish on every plateau (Reznikov et al., Kumar et al., 1995–1996).
:::

:::exercise Noise at finite temperature and the crossover
Write `noise(Ts, V, kT)` returning $S$ in units of $G_0$ times energy (set $e = 1$, with `V` and `kT` in the same energy units): $S = 4k_BT\sum T_n^2 + 2V\coth(V/2k_BT)\sum T_n(1 - T_n)$. Handle the limits `kT = 0` and `V = 0` explicitly. Then write `fano(Ts)`.

```python starter
import numpy as np

def noise(Ts, V, kT):
    return 0.0

def fano(Ts):
    return 1.0
```

```python solution
import numpy as np

def noise(Ts, V, kT):
    T = np.asarray(Ts, dtype=float)
    s2, s1 = np.sum(T ** 2), np.sum(T * (1 - T))
    if kT == 0:
        return 2 * abs(V) * s1
    if V == 0:
        return 4 * kT * np.sum(T)                    # pure thermal noise: 4 kT G (with G = sum T)
    x = V / (2 * kT)
    return 4 * kT * s2 + 2 * V / np.tanh(x) * s1

def fano(Ts):
    T = np.asarray(Ts, dtype=float)
    return float(np.sum(T * (1 - T)) / np.sum(T))
```

```python tests
import numpy as np
T = [1.0, 0.5, 0.2]
check_close(noise(T, 1.0, 0.0), 2 * (0.25 + 0.16), "T = 0: shot noise only")
check_close(noise(T, 0.0, 0.1), 4 * 0.1 * 1.7, "V = 0: Johnson noise 4 kT G")
check_close(noise(T, 1e-6, 0.1), 4 * 0.1 * 1.7, "V -> 0 limit is continuous", tol=1e-5)
check_close(noise(T, 10.0, 0.01), 2 * 10 * 0.41 + 4 * 0.01 * 1.29, "large bias: shot noise plus a thermal remainder", tol=1e-6)
check_close(fano([1, 1, 0]), 0.0, "open and closed channels are noiseless")
check_close(fano([0.01] * 50), 0.99, "tunnel junction: Poissonian")
```

**Line by line.** At $V\to0$, $V\coth(V/2k_BT)\to2k_BT$, so the total becomes $4k_BT[\sum T^2 + \sum T(1 - T)] = 4k_BT\sum T = 4k_BTG$: the Johnson–Nyquist result, as the fluctuation–dissipation theorem requires. The explicit branch avoids $0/0$. At $k_BT\to0$, $\coth\to1$ and only partition noise remains. The large-bias test shows that the "excess noise" $S(V) - S(0)$ is linear in $V$ with slope $2eF\cdot G$, which is how experiments extract $F$ without knowing the amplifier's background exactly.
:::

## 11.3 Fano factors of standard conductors

| Conductor | Distribution of $T_n$ | $F$ |
|---|---|---|
| Tunnel junction | all $T_n\ll1$ | 1 |
| Symmetric double barrier (resonant) | $T$ Lorentzian in energy | $\frac{\Gamma_L^2 + \Gamma_R^2}{(\Gamma_L + \Gamma_R)^2}\to\frac12$ |
| Diffusive wire | $\rho(T) = \frac{G}{2G_0}\frac{1}{T\sqrt{1 - T}}$ (Dorokhov 1984) | $\frac13$ |
| Chaotic cavity, symmetric openings | $\rho(T)\propto\frac{1}{\sqrt{T(1 - T)}}$ | $\frac14$ |
| Ballistic QPC on a plateau | $T_n\in\{0, 1\}$ | 0 |

The **diffusive 1/3** (Beenakker and Büttiker, 1992; Nagaev, 1992) is universal: it does not depend on the material, the length or the disorder strength, only on the bimodal distribution of transmission eigenvalues that random-matrix theory predicts for any diffusive wire. Most channels are closed, a few (about $G/G_0$) are nearly open; the partly open ones make the noise. The **chaotic-cavity 1/4** follows from random-matrix theory with $S$ drawn from the circular ensemble (Jalabert, Pichard and Beenakker, 1994).

:::quiz multi
Which measurements has shot noise made possible?
- [x] The fractional charge $e^* = e/3$ of quasiparticles at filling $\nu = 1/3$
- [x] The effective charge $2e$ transferred by Andreev reflection at a normal–superconductor interface
- [x] The number and transmission of channels in a single-atom contact
- [ ] The absolute value of the electron mass
> In the fractional quantum Hall regime, weak backscattering of quasiparticles gives $S = 2e^*I_B$ with $e^* = e/3$ (de Picciotto et al. and Saminadayar et al., 1997). Andreev reflection transfers Cooper pairs, doubling the noise charge (Jehl et al., 2000). In atomic contacts, $G$ and $F$ together constrain the $T_n$ (van den Brom and van Ruitenbeek, 1999).
:::

## 11.4 Full counting statistics

The noise is the second moment of the distribution $P(N)$ of the number of electrons $N$ transmitted in a long time $\tau$. **Full counting statistics** asks for all of it. Its **cumulant generating function** $\mathcal S(\chi) = \ln\sum_NP(N)e^{iN\chi}$ gives the cumulants $\langle\langle N^k\rangle\rangle = (-i\partial_\chi)^k\mathcal S|_{\chi=0}$: mean, variance (noise), skewness, and so on. For non-interacting electrons at zero temperature, Levitov and Lesovik (1993) found

$$\mathcal S(\chi) = M\sum_n\ln\big[1 + T_n(e^{i\chi} - 1)\big],\qquad M = \frac{2eV\tau}{h},$$

which is the generating function of a **binomial** distribution: in each of $M$ attempts per channel (one per energy interval $h/\tau$), an electron is transmitted with probability $T_n$. The first cumulants per attempt are $T$, $T(1 - T)$, $T(1 - T)(1 - 2T)$: the third cumulant changes sign at $T = \frac12$. Third and higher cumulants are insensitive to the environment's Gaussian noise and have been measured in tunnel junctions (Reulet et al., *PRL* 2003) and, by real-time counting of single electrons through a quantum dot with a charge detector, up to the 15th order (Flindt et al., *PNAS* 2009).

:::exercise Cumulants of the binomial distribution
For one channel with transmission $T$ and $M$ attempts, the cumulant generating function is $\mathcal S(\chi) = M\ln[1 + T(e^{i\chi} - 1)]$. Write `cumulants_numeric(T, M, kmax=3)` that evaluates $\mathcal S$ on a fine grid of $\chi$ near 0 and returns the first `kmax` cumulants by numerical differentiation of $\ln\langle e^{\lambda N}\rangle = M\ln[1 + T(e^\lambda - 1)]$ (use the real counting field $\lambda = i\chi$), and `cumulants_exact(T, M)` returning $M(T, T(1-T), T(1-T)(1-2T))$.

```python starter
import numpy as np

def cumulants_numeric(T, M, kmax=3):
    return np.zeros(kmax)

def cumulants_exact(T, M):
    return np.zeros(3)
```

```python solution
import numpy as np
from math import comb

def cumulants_numeric(T, M, kmax=3):
    h = 1e-2
    lam = h * np.arange(-4, 5)                          # 9-point stencil
    F = M * np.log(1 + T * (np.exp(lam) - 1))
    # finite-difference weights for derivatives at 0 from a polynomial fit
    coef = np.polyfit(lam, F, 8)[::-1]                  # F = sum c_k lam^k
    from math import factorial
    return np.array([coef[k] * factorial(k) for k in range(1, kmax + 1)])

def cumulants_exact(T, M):
    return M * np.array([T, T * (1 - T), T * (1 - T) * (1 - 2 * T)])
```

```python tests
import numpy as np
for T in (0.1, 0.5, 0.8):
    check_close(cumulants_numeric(T, 100), cumulants_exact(T, 100), f"T = {T}", tol=1e-4)
check_close(cumulants_exact(0.5, 10)[2], 0.0, "third cumulant vanishes at T = 1/2")
check(cumulants_exact(0.8, 10)[2] < 0, "third cumulant is negative above T = 1/2")
```

**Line by line.** With a real counting field $\lambda$, $\ln\langle e^{\lambda N}\rangle$ is the cumulant generating function in the usual statistical sense, and its Taylor coefficients times $k!$ are the cumulants. Fitting a degree-8 polynomial to nine samples near 0 is an accurate and simple way to take several derivatives at once. For the binomial distribution the exact cumulants are $MT$, $MT(1 - T)$ and $MT(1 - T)(1 - 2T)$: sub-Poissonian ($F = 1 - T$) and skewed in opposite directions below and above $T = \frac12$.
:::

## 11.5 Noise with interactions

In sequential tunnelling through a quantum dot with charging energy (Module 30), electrons pass one at a time: the next cannot enter until the previous one has left. This **anti-bunching** gives

$$F = \frac{\Gamma_L^2 + \Gamma_R^2}{(\Gamma_L + \Gamma_R)^2},$$

the same as the non-interacting resonant level, but for different reasons. Interactions can also produce **super-Poissonian** noise, $F > 1$: in dynamical channel blockade, a dot that occasionally gets stuck in a blocking state lets electrons out in bunches. The frequency dependence of noise reveals internal time scales (the dot's charge relaxation), and cross-correlations between two outputs reveal the statistics of the carriers: the fermionic Hanbury Brown–Twiss experiment shows negative (antibunched) correlations (Henny et al. and Oliver et al., *Science* 1999), the opposite of photons.

## Challenge questions

1. **Double-barrier Fano factor.** Using $T(E) = \frac{\Gamma_L\Gamma_R}{(E - E_r)^2 + \Gamma^2/4}$ and integrating $T(1 - T)$ over the whole resonance, show $F = (\Gamma_L^2 + \Gamma_R^2)/\Gamma^2$.

:::answer Answer
$\int T\,dE = 2\pi\Gamma_L\Gamma_R/\Gamma$ and $\int T^2dE = \Gamma_L^2\Gamma_R^2\cdot\frac{4\pi}{\Gamma^3}$ (using $\int\frac{dx}{(x^2 + a^2)^2} = \frac{\pi}{2a^3}$ with $a = \Gamma/2$). Then $F = 1 - \frac{\int T^2}{\int T} = 1 - \frac{2\Gamma_L\Gamma_R}{\Gamma^2} = \frac{\Gamma_L^2 + \Gamma_R^2}{\Gamma^2}$. Symmetric barriers give $F = \frac12$: a suppression observed in resonant-tunnelling diodes (Li et al., 1990).
:::

2. **Why is a perfect channel noiseless?** Explain using the Pauli principle why a ballistic channel at $T = 0$ carries a perfectly regular stream of electrons.

:::answer Answer
In a perfect channel, the incoming states from the left are all filled between $\mu_R$ and $\mu_L$, and all are transmitted. In the time-energy picture, the channel offers one state per energy interval $h/\tau$, each occupied with certainty and transmitted with certainty, so $N = 2eV\tau/h$ exactly, with no fluctuation. The Pauli principle forbids two electrons in the same state, so the stream cannot bunch, and $T = 1$ removes the only source of randomness.
:::

3. **The bimodal distribution.** Compute $\langle T\rangle$ and $\langle T^2\rangle$ for $\rho(T)\propto\frac{1}{T\sqrt{1 - T}}$ (cut off at small $T$) and show $F = 1/3$.

:::answer Answer
With $\rho = \frac{C}{T\sqrt{1-T}}$, $\int_0^1T\rho\,dT = C\int_0^1\frac{dT}{\sqrt{1-T}} = 2C$ and $\int_0^1T^2\rho\,dT = C\int_0^1\frac{T\,dT}{\sqrt{1-T}} = \frac43C$. The small-$T$ cutoff affects only the normalisation (the number of closed channels), not these moments. Then $F = 1 - \frac{\langle T^2\rangle}{\langle T\rangle} = 1 - \frac{4/3}{2} = \frac13$.
:::

## Plan your project: the 1/3 and the binomial

You will verify two central results numerically: the universal Fano factor 1/3 of a diffusive conductor, from the transmission eigenvalues of disordered tight-binding wires, and the binomial counting statistics of a single channel, from a Monte Carlo simulation of electrons arriving and being transmitted.

**What to build.**

1. A 2D strip ($W_y = 16$, $N_x = 60$) with Anderson disorder, leads from decimation, and the transmission eigenvalues $T_n$ from $\mathrm{eig}(\Gamma_LG\Gamma_RG^\dagger)$ (`qt.transmission_eigenvalues`).
2. $G$ and $F$ averaged over 10 realisations at $E = 0.5t$ for weak disorder (quasi-ballistic) and moderate disorder (diffusive), and the histogram of $T_n$ in the diffusive case.
3. A Monte Carlo of counting: in each of $M$ time slots an electron is transmitted with probability $T$; repeat for many windows; compute the first three cumulants of $N$ and compare with the binomial formulas.

**Plan before you code.** What disorder strength makes the wire diffusive but not localised ($\ell\ll L\ll\xi\approx M\ell$)? How many windows do you need for the third cumulant to be accurate to 10 %?

**Milestones.** (1) Clean strip: $T_n\in\{0,1\}$, $F = 0$. (2) Diffusive: $F\approx1/3$. (3) The bimodal histogram. (4) Counting statistics.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
from qt import chain, lead_self_energy, transmission_eigenvalues

Wy, Nx, E = 16, 60, 0.5
H00, H01 = chain(Wy, 0.0, 1.0), -np.eye(Wy)
sLb = lead_self_energy(H00, H01.T, H01, E)
sRb = lead_self_energy(H00, H01, H01.T, E)
n = Wy * Nx
sL = np.zeros((n, n), complex); sL[:Wy, :Wy] = sLb
sR = np.zeros((n, n), complex); sR[-Wy:, -Wy:] = sRb
Hclean = np.kron(np.eye(Nx), H00) + np.kron(np.eye(Nx, k=1), H01) + np.kron(np.eye(Nx, k=-1), H01.T)

def wire_T(W, seed):
    rng = np.random.default_rng(seed)
    H = Hclean + np.diag(rng.uniform(-W / 2, W / 2, n))
    return transmission_eigenvalues(H, E, sL, sR)

for W in (0.0, 0.3, 1.0):
    Gs, Fs, allT = [], [], []
    for seed in range(10 if W else 1):
        T = wire_T(W, seed)
        Gs.append(T.sum()); Fs.append(np.sum(T * (1 - T)) / T.sum()); allT.extend(T)
    print(f"W = {W}: <G> = {np.mean(Gs):.2f} G0, <F> = {np.mean(Fs):.3f}")
hist, edges = np.histogram(allT, bins=10, range=(0, 1))
print("histogram of T_n (W = 1):", hist)

# counting statistics of one channel
rng = np.random.default_rng(0)
T, M, windows = 0.3, 200, 20000
N = rng.binomial(M, T, size=windows)          # same as summing M Bernoulli trials per window
k1, k2 = N.mean(), N.var()
k3 = np.mean((N - k1) ** 3)
print(f"cumulants (MC):     {k1:.2f} {k2:.2f} {k3:.2f}")
print(f"cumulants (binomial): {M * T:.2f} {M * T * (1 - T):.2f} {M * T * (1 - T) * (1 - 2 * T):.2f}")
```

**Wire.** The strip Hamiltonian is assembled with Kronecker products (slices along the diagonal, $-I$ couplings off the diagonal), and the leads are clean strips. `transmission_eigenvalues` diagonalises $\Gamma_LG\Gamma_RG^\dagger$; its non-zero eigenvalues are the $T_n$. At $E = 0.5t$ the strip has 13 open channels.

**Results.** The clean strip gives $T_n = 1$ for every open channel, $G = 13G_0$ and $F = 0$. Weak disorder ($W = 0.3$, mean free path comparable to the wire length) keeps most channels nearly open: $G\approx10.7G_0$ and $F\approx0.13$. At $W = 1$ the wire is diffusive ($G\approx4.4G_0$, well above $G_0$, so not localised) and $F = 0.329$, the universal value $1/3$ within the sample-to-sample scatter. The histogram is bimodal: most eigenvalues near 0, a group near 1, few in between, as Dorokhov's distribution predicts.

**Counting.** A window of $M$ slots with transmission probability $T$ each produces a binomial count; `rng.binomial` draws it directly. With 20 000 windows the mean and variance agree with $MT$ and $MT(1 - T)$ to about 1 %, and the third cumulant $MT(1-T)(1-2T) = 16.8$ to within about 10 % (15.5 here). Higher cumulants need many more samples: their statistical error grows quickly with order, which is why measuring them took real-time single-electron detection with millions of events.
:::

## The research frontier

- **Anyon statistics from noise**: current cross-correlations in a "collider" geometry revealed the braiding phase of $\nu = 1/3$ anyons (Bartolomei et al., *Science* 2020).
- **Noise of strange metals**: shot noise in nanowires of the heavy-fermion strange metal YbRh₂Si₂ is strongly suppressed, suggesting the absence of well-defined quasiparticles (Chen et al., *Science* 2023).
- **Waiting-time distributions and quantum thermodynamics**: real-time detection gives the distribution of times between electron transfers and tests fluctuation theorems (Brandner and Saito, Esposito, Pekola).

**Read next.** Blanter and Büttiker, "Shot noise in mesoscopic conductors", *Physics Reports* 336, 1 (2000). Nazarov and Blanter, *Quantum Transport*, Chapter 1.6 and 2. Beenakker, "Random-matrix theory of quantum transport", *Rev. Mod. Phys.* 69, 731 (1997). Levitov, Lee and Lesovik, *J. Math. Phys.* 37, 4845 (1996).
