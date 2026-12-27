---
title: "Dephasing, Dissipation and Qubits"
part: Part IX · Coherence and Superconductivity
focus: ★★ Useful
time: 7 h
summary: How a quantum system loses its phase. Dephasing as information left in the environment, its rate in metals, the spin–boson model and the Bloch–Redfield picture with T1 and T2, noise spectra and echoes, and electrons in quantum dots as qubits. Project - decay of a qubit under slow noise, with and without an echo.
---

Earlier modules used a phase-coherence length $L_\varphi$ as a given number. Where does it come from? The same question decides whether a quantum computer works.

## 54.1 What dephasing is

An electron takes two paths, and the environment ends in the state $|\chi_1\rangle$ or $|\chi_2\rangle$ depending on the path. The interference term is multiplied by their overlap,

$$\psi_1^*\psi_2\;\to\;\psi_1^*\psi_2\,\langle\chi_1|\chi_2\rangle .$$

If the environment *could tell* which path was taken, the overlap is zero and the interference is gone. Nobody needs to look. There is an equivalent view: the environment exerts a fluctuating potential, and the electron collects a random phase $\delta\varphi$. For Gaussian fluctuations

$$\langle e^{i\delta\varphi}\rangle = e^{-\frac12\langle\delta\varphi^2\rangle}.$$

Both views give the same number (Stern, Aharonov and Imry). **Elastic** scattering from fixed impurities changes the phase too, but the same way each time, so it doesn't dephase. **Inelastic** scattering does, and so does a spin flip, even without energy exchange.

In transport theory, a **voltage probe** (7.2) imitates dephasing: it takes electrons out of the coherent flow and puts them back with a random phase, without changing the total current.

:::quiz multi
Which processes destroy the interference of electrons?
- [x] Emission of a phonon
- [ ] Scattering from a fixed impurity
- [x] A spin flip at a magnetic impurity
- [ ] Reflection at the edge of the sample
> A magnetic impurity remembers the flip. That is enough, though no energy is lost.
:::

## 54.2 How fast?

In metals at low temperature the main cause is the electric noise of all the other electrons. In a disordered wire of conductivity $\sigma$ (per length and area, cross-section $A$), the slow part of this noise gives (Altshuler, Aronov and Khmelnitsky)

$$\boxed{\frac1{\tau_\varphi}\sim\left(\frac{e^2k_BT\sqrt D}{\hbar^2\sigma A}\right)^{2/3}},\qquad L_\varphi = \sqrt{D\tau_\varphi}\propto T^{-1/3}.$$

In two dimensions the rate is proportional to $T$, up to a logarithm, and electron–phonon scattering with $T^3$ takes over at higher temperature. As $T\to0$ the rate must vanish. Experiments once saw it saturate, and most cases turned out to be tiny amounts of magnetic impurities or heating by stray radiation.

```python
import numpy as np

e, hbar, kB = 1.602e-19, 1.055e-34, 1.381e-23
D, rho, A = 0.02, 2.2e-8, 50e-9 * 100e-9                    # gold wire: m^2/s, ohm m, m^2
print("T (K)    1/tau (e-e)   1/tau (phonon)   L_phi (um)")
for T in (0.05, 0.3, 1.0, 4.0, 10.0):
    ee = (e ** 2 * kB * T * np.sqrt(D) * rho / (hbar ** 2 * A)) ** (2 / 3)
    ph = 3e8 * T ** 3                                       # order of magnitude for noble metals
    print(f"{T:5.2f} {ee:13.2e} {ph:14.2e} {np.sqrt(D / (ee + ph))*1e6:12.2f}")
```

:::quiz single
In a wire dephased by electron–electron interaction you cool from 1 K to 0.125 K. How does $L_\varphi$ change?
- [ ] It stays the same
- [x] It doubles
- [ ] It becomes eight times longer
- [ ] It halves
> $L_\varphi\propto T^{-1/3}$ and $8^{1/3} = 2$.
:::

## 54.3 A qubit and its environment

A two-level system with splitting $\hbar\omega_0$ and a fluctuating environment $\xi(t)$ is described by

$$H = -\tfrac12\hbar\omega_0\sigma_z-\tfrac12\hbar\,\xi(t)\,(\sigma_z\cos\theta+\sigma_x\sin\theta).$$

The part along $x$ causes transitions, the part along $z$ shakes the frequency. Second-order perturbation theory (**Bloch–Redfield**) needs only the noise spectrum $S(\omega) = \int\langle\xi(t)\xi(0)\rangle e^{i\omega t}dt$:

$$\frac1{T_1} = \tfrac12\sin^2\theta\;S(\omega_0),\qquad\boxed{\frac1{T_2} = \frac1{2T_1}+\frac1{T_\varphi}},\qquad\frac1{T_\varphi} = \tfrac12\cos^2\theta\;S(0)$$

(with the symmetrised spectrum). Energy relaxation asks for noise **at the qubit's frequency**, pure dephasing for noise at **zero** frequency. The best possible case is $T_2 = 2T_1$.

**Quantum dots.** One electron in a dot in a magnetic field is a spin qubit; two dots with one electron form a charge qubit. The spin couples to the world only weakly, through spin–orbit coupling and nuclear spins, so it lives long: milliseconds and more in purified silicon, against nanoseconds for charge. Read-out turns spin into charge: at the right voltage only one spin direction can leave the dot, and a nearby point contact notices it (Module 30).

**The spin–boson model.** If the environment is a set of oscillators with spectrum $J(\omega) = 2\pi\alpha\omega$, a system tunnelling between two states changes its character with the coupling: damped oscillations for $\alpha<\frac12$, slow decay for $\frac12<\alpha<1$, and for $\alpha>1$ at $T = 0$ it is stuck. The model maps onto the Kondo problem (Module 31).

:::exercise Rates from a spectrum
Write `t1_t2(S, w0, theta)` returning $(T_1, T_2)$ for a noise spectrum given as a function `S(w)`.

```python starter
import numpy as np

def t1_t2(S, w0, theta):
    return 1.0, 1.0
```

```python solution
import numpy as np

def t1_t2(S, w0, theta):
    g1 = 0.5 * np.sin(theta) ** 2 * S(w0)
    gphi = 0.5 * np.cos(theta) ** 2 * S(0.0)
    g2 = 0.5 * g1 + gphi
    return (1 / g1 if g1 > 0 else np.inf), (1 / g2 if g2 > 0 else np.inf)
```

```python tests
import numpy as np
S = lambda w: 0.04 / (1 + (w / 2.0) ** 2)
T1, T2 = t1_t2(S, 10.0, np.pi / 2)
check_close(T2 / T1, 2.0, "purely transverse noise: T2 = 2 T1", tol=1e-9)
T1, T2 = t1_t2(S, 10.0, 0.0)
check(T1 > 1e20 or np.isinf(T1), "purely longitudinal noise: no relaxation")
check_close(T2, 50.0, "dephasing from S(0)", tol=1e-9)
T1, T2 = t1_t2(S, 10.0, 0.7)
check(T2 <= 2 * T1, "T2 never exceeds 2 T1")
```

**Line by line.** The angle divides the noise into a part that flips the qubit and a part that shifts its frequency. Relaxation contributes only half to the decay of the phase, because the phase belongs to the amplitude and not to the probability.
:::

:::quiz single
A qubit has $T_1 = 100$ μs and $T_2 = 20$ μs. What limits it?
- [ ] Energy relaxation
- [x] Pure dephasing by slow noise, with $T_\varphi\approx22$ μs
- [ ] The read-out
- [ ] Nothing, this is the ideal ratio
> $1/T_\varphi = 1/20-1/200 = 0.045$ per μs.
:::

## 54.4 Slow noise and echoes

Real devices suffer from $1/f$ noise, which grows towards zero frequency. $S(0)$ would be infinite, and the simple formula fails. The coherence then decays as a Gaussian,

$$W(t) = \exp\left[-\tfrac12\int\frac{d\omega}{2\pi}S(\omega)\,|f(\omega,t)|^2\right],$$

where $f$ is the Fourier transform of a function that is $+1$ or $-1$, depending on the control pulses. Without pulses (Ramsey) $|f|^2 = 4\sin^2(\omega t/2)/\omega^2$: slow noise counts fully. One $\pi$ pulse in the middle (**Hahn echo**) gives $|f|^2 = 16\sin^4(\omega t/4)/\omega^2$, which vanishes at $\omega\to0$: whatever is constant during the experiment cancels. More pulses move the window to higher frequency. Used the other way round, the qubit is a spectrometer for its own noise.

:::quiz multi
Which statements about the echo are true?
- [x] It removes the effect of a frequency that differs from run to run but is constant within one run
- [ ] It removes energy relaxation
- [x] A longer echo time than Ramsey time shows that the noise is slow
- [ ] It works only for spins
> No pulse sequence brings back a decayed excitation. $T_1$ remains the limit.
:::

## Challenge questions

1. **Show that a qubit in a mixture of static frequencies decays as a Gaussian.** The detuning has the variance $\sigma^2$.

:::answer Answer
$\langle e^{i\delta t}\rangle = \int d\delta\,e^{i\delta t}e^{-\delta^2/2\sigma^2}/\sqrt{2\pi\sigma^2} = e^{-\sigma^2t^2/2}$. The time $T_2^* = \sqrt2/\sigma$ is a property of the ensemble of runs. An echo refocuses it completely.
:::

2. **Why can't temperature alone be read off from weak localisation?**

:::answer Answer
Weak localisation measures $L_\varphi$ (12.2). Turning it into a temperature needs the law $L_\varphi(T)$, which depends on the mechanism. With magnetic impurities or stray radiation the length saturates, although the sample goes on cooling.
:::

## Plan your project: free decay against echo

**Brief.** A qubit's frequency fluctuates with $1/f$ noise. Simulate many runs, measure the coherence after a free evolution and after an echo, and compare with the filter-function formula.

**Plan before you code.** How do you make noise with a given spectrum? How is the phase computed with a pulse in the middle? How many runs are needed?

:::answer Full solution with line-by-line explanation

```python
import numpy as np

rng = np.random.default_rng(0)
dt, n, runs, A = 0.01, 4096, 4000, 0.4                      # time step, length, number of runs, noise strength
w = 2 * np.pi * np.fft.rfftfreq(n, dt); dw = w[1]
S = np.zeros_like(w); S[1:] = A / w[1:]                     # S(w) = A / |w| above the lowest frequency

def noise():
    z = rng.normal(size=(runs, len(w))) + 1j * rng.normal(size=(runs, len(w)))
    amp = np.sqrt(S * dw / np.pi) * z                       # gives <xi^2> = integral of S over both signs of w / 2 pi
    return np.real(np.fft.irfft(amp, n, axis=1)) * n / 2

xi = noise()
phase = np.cumsum(xi, axis=1) * dt                          # accumulated phase

def theory(t, echo):
    f2 = 16 * np.sin(w[1:] * t / 4) ** 4 / w[1:] ** 2 if echo else 4 * np.sin(w[1:] * t / 2) ** 2 / w[1:] ** 2
    return np.exp(-0.5 * 2 * np.sum(S[1:] * f2) * dw / (2 * np.pi))

print("   t    free: simulated  theory    echo: simulated  theory")
for t in (0.5, 1.0, 2.0, 3.0, 4.0):
    k = int(round(t / dt)); h = k // 2
    free = phase[:, k - 1]
    echo = 2 * phase[:, h - 1] - phase[:, k - 1]            # sign reversed after the pulse
    print(f"{t:5.1f} {np.mean(np.cos(free)):14.3f} {theory(t, False):9.3f} {np.mean(np.cos(echo)):17.3f} {theory(t, True):9.3f}")
```

**Noise.** Random Fourier amplitudes with variance proportional to $S(\omega)$, transformed back to time. The lowest frequency is set by the length of the record, as in an experiment: it is the inverse of the total measuring time.

**Phase.** `cumsum` integrates the frequency. After the π pulse the sign of the phase changes: total = first half − second half = 2·(first half) − (whole).

**Average.** The coherence is $\langle e^{i\varphi}\rangle$, whose real part is the mean cosine. The statistical error is about $1/\sqrt{4000} = 0.016$.

**Result.** The echo lasts clearly longer than the free decay, since most of the noise power lies at low frequency.
:::

## The research frontier

- **Correlated noise** in arrays of qubits, which error correction finds harder than independent noise.
- **Spin qubits at 1 K and above**, where more cooling power is available.
- **Dephasing in strange metals and twisted layers**, where the usual electron–electron theory may not hold.

**Read next.** Stern, Aharonov and Imry, *Phys. Rev. A* 41, 3436 (1990). Hanson et al., *Rev. Mod. Phys.* 79, 1217 (2007). Clerk et al., *Rev. Mod. Phys.* 82, 1155 (2010). Pierre et al., *Phys. Rev. B* 68, 085413 (2003).
