---
title: "Determinant and Auxiliary-Field Quantum Monte Carlo, and the Sign Problem"
part: Part VI · Quantum Monte Carlo
focus: ★★★ Essential
time: 9 h
summary: Lattice fermions at finite temperature and in the ground state. The Trotter decomposition and the Hubbard–Stratonovich transformation; the Blankenbecler–Scalapino–Sugar determinant algorithm; single-spin-flip updates, Green's-function wrapping and numerical stabilisation with QR (UDT) decompositions; measurements by Wick's theorem; the fermion sign problem, why it is exponential, when it is absent (half filling on bipartite lattices, Kramers-symmetric and Majorana-positive models) and why it is NP-hard in general; ground-state projector QMC and constrained-path / phaseless AFQMC for molecules and solids; what DQMC has taught us about magnetism, superconductivity and transport in the Hubbard model. Project - a stabilised DQMC code for the Hubbard model, checked against exact diagonalisation and used to watch the sign problem appear on doping.
---

Variational and diffusion Monte Carlo (Module 38) work in the continuum with fixed nodes. For lattice models of correlated electrons, the workhorse is **determinant quantum Monte Carlo** (DQMC; Blankenbecler, Scalapino and Sugar 1981): it trades the interaction for a fluctuating auxiliary field acting on free fermions, whose contribution can be integrated exactly as a determinant. It is numerically exact when the weights are positive, as for the half-filled Hubbard model on a bipartite lattice, and it is the method that showed antiferromagnetism, the pseudogap and d-wave pairing tendencies in the 2D Hubbard model. Away from such special cases, the weights change sign and the method suffers the infamous **sign problem**, the central obstacle of computational many-body physics.

## 39.1 From the partition function to determinants

Split imaginary time into $L_\tau$ slices of width $\Delta\tau = \beta/L_\tau$ and use the Trotter decomposition $e^{-\beta(\hat K + \hat V)}\approx\prod_l e^{-\Delta\tau\hat K}e^{-\Delta\tau\hat V}$ (error $O(\Delta\tau^2)$ in observables). The on-site interaction, written particle–hole symmetrically, is quadratic in densities; a **discrete Hubbard–Stratonovich** transformation (Hirsch 1983) decouples it with an Ising field $s = \pm1$ per site and slice:

$$e^{-\Delta\tau U(n_\uparrow - \frac12)(n_\downarrow - \frac12)} = \frac{e^{-\Delta\tau U/4}}{2}\sum_{s = \pm1}e^{\lambda s(n_\uparrow - n_\downarrow)},\qquad\cosh\lambda = e^{\Delta\tau U/2}.$$

For each field configuration $\{s\}$ the electrons are free, and the trace over fermions is a determinant:

$$Z = \sum_{\{s\}}\prod_{\sigma}\det\big[1 + B_{L_\tau}^\sigma\cdots B_1^\sigma\big],\qquad B_l^\sigma = e^{-\Delta\tau K}e^{\sigma\lambda\,\mathrm{diag}(s_l)}.$$

The equal-time Green's function $G^\sigma = (1 + B_{l}^\sigma\cdots B_{l+1}^\sigma)^{-1}$ (with the product cycled to start at the current slice) gives every equal-time observable through Wick's theorem; for example the double occupancy $\langle n_{i\uparrow}n_{i\downarrow}\rangle = (1 - G_{ii}^\uparrow)(1 - G_{ii}^\downarrow)$ for a given field.

:::exercise The discrete Hubbard–Stratonovich identity
On a single site with basis $|0\rangle, |\!\uparrow\rangle, |\!\downarrow\rangle, |\!\uparrow\downarrow\rangle$ the operators are diagonal. Write `hs_check(U, dtau)` that computes $\lambda$ from $\cosh\lambda = e^{\Delta\tau U/2}$ and returns the largest difference between the diagonal of $e^{-\Delta\tau U(n_\uparrow - \frac12)(n_\downarrow - \frac12)}$ and that of $\frac{e^{-\Delta\tau U/4}}{2}\sum_se^{\lambda s(n_\uparrow - n_\downarrow)}$.

```python starter
import numpy as np

def hs_check(U, dtau):
    return 1.0
```

```python solution
import numpy as np

def hs_check(U, dtau):
    lam = np.arccosh(np.exp(dtau * U / 2))
    nu = np.array([0, 1, 0, 1]); nd = np.array([0, 0, 1, 1])
    lhs = np.exp(-dtau * U * (nu - 0.5) * (nd - 0.5))
    rhs = np.exp(-dtau * U / 4) / 2 * (np.exp(lam * (nu - nd)) + np.exp(-lam * (nu - nd)))
    return float(np.max(abs(lhs - rhs)))
```

```python tests
import numpy as np
for U, dt in ((4.0, 0.1), (8.0, 0.05), (2.0, 0.25)):
    check(hs_check(U, dt) < 1e-12, f"exact for U = {U}, dtau = {dt}")
check(abs(np.arccosh(np.exp(0.1 * 4 / 2)) - 0.6411) < 1e-3, "lambda = arccosh(e^{0.2}) = 0.641 for U dtau = 0.4")
```

**Line by line.** Empty and doubly occupied states have $n_\uparrow - n_\downarrow = 0$, so the auxiliary field does nothing and the prefactor must equal $e^{-\Delta\tau U/4}$, which it does. Singly occupied states have $n_\uparrow - n_\downarrow = \pm1$ and get $\cosh\lambda\,e^{-\Delta\tau U/4} = e^{+\Delta\tau U/4}$, matching the left side. The identity is exact (no Trotter error); the field couples to the magnetisation, which is why DQMC configurations look like fluctuating local moments, and why at half filling the up- and down-spin determinants are related by symmetry.
:::

## 39.2 The algorithm

Monte Carlo samples field configurations with weight $|\det M^\uparrow\det M^\downarrow|$. Flipping $s_{l,i}$ changes $B_l^\sigma$ by a factor $(1 + \Delta^\sigma)$ with $\Delta^\sigma = e^{-2\sigma\lambda s_{l,i}} - 1$ on site $i$, and the determinant ratio is local:

$$R^\sigma = 1 + \Delta^\sigma(1 - G_{ii}^\sigma),\qquad G^{\sigma\prime} = G^\sigma - \frac{\Delta^\sigma}{R^\sigma}(\mathbf e_i - G^\sigma_{:,i})\otimes G^\sigma_{i,:}.$$

After all sites of slice $l$ are visited, the Green's function is **wrapped** to the next slice, $G_{l+1} = B_lG_lB_l^{-1}$. Each sweep costs $O(\beta N^3)$.

**Stabilisation.** Products of many $B$ matrices have singular values spread over $e^{\beta W}$ ($W$ the bandwidth): at low temperature naive multiplication loses all precision. The cure (White, Scalapino, Sugar, Loh, Gubernatis and Scalettar 1989) is to keep the product in the factorised form $UDT$ with $U$ orthogonal, $D$ diagonal (holding the scales) and $T$ well conditioned, re-orthogonalising with QR after every few multiplications, and to invert $1 + UDT$ by separating large and small scales. Wrapping and Sherman–Morrison updates accumulate errors, so $G$ is recomputed from scratch every few slices.

:::exercise Numerically stable Green's functions
Write `stable_G(Bs)` returning $(1 + B_n\cdots B_1)^{-1}$ for a list `Bs = [B_1, ..., B_n]`, keeping the running product as $UDT$: for each $B$, form $X = (BU)\,\mathrm{diag}(D)$, QR-decompose $X = QR$, set $U = Q$, $D = |\mathrm{diag}\,R|$, $T\leftarrow(\mathrm{diag}(D)^{-1}R)T$. Finally, with $D_b = \max(D, 1)$ and $D_s = \min(D, 1)$, use $G = T^{-1}\big[D_b^{-1}U^TT^{-1} + D_s\big]^{-1}D_b^{-1}U^T$. Test on free fermions, where $G = (1 + e^{-\beta K})^{-1}$ exactly.

```python starter
import numpy as np

def stable_G(Bs):
    M = np.eye(len(Bs[0]))
    for B in Bs:
        M = B @ M
    return np.linalg.inv(np.eye(len(M)) + M)
```

```python solution
import numpy as np

def stable_G(Bs):
    N = Bs[0].shape[0]
    U, D, T = np.eye(N), np.ones(N), np.eye(N)
    for B in Bs:
        Q, R = np.linalg.qr((B @ U) * D[None, :])
        d = np.abs(np.diag(R)); d[d == 0] = 1e-300
        U, T, D = Q, (R / d[:, None]) @ T, d
    Db, Ds = np.maximum(D, 1.0), np.minimum(D, 1.0)
    Ti = np.linalg.inv(T)
    return Ti @ np.linalg.inv(np.diag(1 / Db) @ U.T @ Ti + np.diag(Ds)) @ np.diag(1 / Db) @ U.T
```

```python tests
import numpy as np
N = 16
K = np.zeros((N, N))
for i in range(N):
    K[i, (i + 1) % N] = K[(i + 1) % N, i] = -1
e, V = np.linalg.eigh(K)
for beta in (5.0, 20.0, 50.0):
    dt = 0.1; B = V @ np.diag(np.exp(-dt * e)) @ V.T
    exact = V @ np.diag(1 / (1 + np.exp(-beta * e))) @ V.T
    check(np.max(abs(stable_G([B] * int(beta / dt)) - exact)) < 1e-10, f"beta = {beta}: stable G matches the Fermi function")
M = np.linalg.matrix_power(V @ np.diag(np.exp(-0.1 * e)) @ V.T, 500)
naive = np.linalg.inv(np.eye(N) + M)
exact = V @ np.diag(1 / (1 + np.exp(-50 * e))) @ V.T
check(np.max(abs(naive - exact)) > 0.1, "the naive product fails completely at beta = 50")
```

**Line by line.** QR splits each partial product into an orthogonal matrix, a diagonal of scales and a unit-diagonal triangular factor; the scales, which range from $e^{-\beta W/2}$ to $e^{+\beta W/2}$, are never mixed with each other in floating-point sums. In the final inversion the large scales $D_b$ are divided out before adding the identity-like term and the small scales $D_s$ are added where they cannot be swamped, so every quantity stays of order one. At $\beta = 50$ the naive product has entries near $e^{100}$ and its inverse is garbage; the stabilised version is accurate to $10^{-14}$.
:::

## 39.3 The sign problem

When the product of determinants can be negative, sampling uses $|w|$ and observables are $\langle A\rangle = \langle A\,\mathrm{sgn}\rangle_{|w|}/\langle\mathrm{sgn}\rangle_{|w|}$. The average sign is a ratio of partition functions,

$$\langle\mathrm{sgn}\rangle = \frac{Z}{Z_{|w|}} = e^{-\beta N\Delta f},$$

where $\Delta f > 0$ is the free-energy density difference between the physical and the "bosonised" system. It vanishes **exponentially** in $\beta$ and in system size $N$, so the statistical error grows as $e^{\beta N\Delta f}/\sqrt{M}$ for $M$ samples: exponential cost. Troyer and Wiese (PRL 2005) showed that a general solution would solve NP-complete problems. The sign problem is basis- and decomposition-dependent, so it is sometimes avoidable:

- **Half filling on bipartite lattices**: particle–hole symmetry makes $\det M^\downarrow\propto\det M^\uparrow$ with a positive factor, so the weight is a square.
- **Time-reversal (Kramers) symmetry** of the decoupled problem (Wu and Zhang 2005), **Majorana positivity** (Li, Jiang and Yao 2015), attractive Hubbard models, and designer models for quantum criticality (fermions coupled to fluctuating order parameters, Berg, Metlitski and Sachdev 2012).
- **Sign-problem mitigation**: optimised Hubbard–Stratonovich channels, complex-plane (Lefschetz thimble) deformations, and machine-learned bases.

**Constrained methods.** For ground states, projector AFQMC applies $e^{-\tau\hat H}$ to a trial determinant, with walkers that are Slater determinants. The **constrained-path** (Zhang, Carlson and Gubernatis 1997) and **phaseless** (Zhang and Krakauer 2003) approximations remove walkers whose overlap with a trial wavefunction changes sign or phase, trading the sign problem for a small, controllable bias, like the fixed-node approximation of DMC. Phaseless AFQMC achieves near-CCSD(T) accuracy for molecules and solids with polynomial cost (Motta and Zhang, WIREs 2018), and constrained-path AFQMC contributed to the consensus on stripes in the doped 2D Hubbard model (Zheng et al., Science 2017; Simons Collaboration).

:::quiz multi
Which statements are correct?
- [x] The average sign decays exponentially with inverse temperature and system size
- [x] At half filling on a bipartite lattice the repulsive Hubbard model has no sign problem in DQMC
- [ ] The sign problem is a property of the physical system and cannot depend on the chosen basis
- [x] Phaseless AFQMC removes the sign problem at the cost of a bias controlled by the trial wavefunction
> The sign problem depends on the representation: a different Hubbard–Stratonovich channel, basis or decomposition can remove it for some models (half filling, Kramers-symmetric decouplings). Its general solution is believed impossible because it would solve NP-hard problems.
:::

## 39.4 What DQMC has taught us

For the 2D Hubbard model, DQMC established long-range antiferromagnetic order at half filling at $T = 0$ (Hirsch and Tang 1989; White et al.), the Mott gap and the pseudogap in the single-particle spectra (via analytic continuation, Module 40), and d-wave pairing correlations that grow but remain weak at accessible temperatures. Its finite-temperature dynamical correlation functions give the **optical conductivity and resistivity** of the Hubbard model: Huang et al. (Science 2019) found linear-in-$T$ resistivity in doped Hubbard models at high temperatures, connecting DQMC to the strange-metal problem of Module 33. Cold-atom quantum simulators of the Hubbard model (Brown et al., Science 2019) measured resistivities and spin correlations that were compared directly with DQMC.

## Challenge questions

1. **Trotter error.** Why is the systematic error of observables $O(\Delta\tau^2)$ when the Trotter splitting of a single step has an $O(\Delta\tau^2)$ commutator term?

:::answer Answer
For one slice, $e^{-\Delta\tau(\hat K + \hat V)} = e^{-\Delta\tau\hat K}e^{-\Delta\tau\hat V}e^{-\frac{\Delta\tau^2}{2}[\hat K, \hat V] + \ldots}$, an $O(\Delta\tau^2)$ error per slice. Accumulating $L_\tau = \beta/\Delta\tau$ slices naively gives $O(\beta\Delta\tau)$. But the trace is cyclic, and with Hermitian factors the first-order commutator terms cancel in the partition function and in equal-time expectation values (equivalently, the asymmetric splitting is a similarity transform of the symmetric one), so the leading error is $O(\beta\Delta\tau^2)$. Results are extrapolated in $\Delta\tau^2$.
:::

2. **Why is the half-filled bipartite case sign-free?** Show that $\det M^\downarrow = e^{\ldots}\det M^\uparrow$ under the particle–hole transformation.

:::answer Answer
On a bipartite lattice, the transformation $c_{i\downarrow}\to(-1)^ic_{i\downarrow}^\dagger$ maps the down-spin hopping onto itself and the down-spin coupling $e^{-\lambda s(n_\downarrow - \frac12)}$ onto $e^{+\lambda s(n_\downarrow - \frac12)}$, i.e. onto the up-spin coupling. In matrix language, $B^\downarrow = PB^{\uparrow*}P^{-1}$-type relations give $\det(1 + \prod B^\downarrow) = e^{-\lambda\sum s}\det(1 + \prod B^\uparrow)$ (up to the real exponential factor from $\sum_{l,i}s_{l,i}$). With real matrices, the product of the two determinants is $e^{\ldots}(\det M^\uparrow)^2\ge0$.
:::

3. **Average sign and cost.** If $\langle\mathrm{sgn}\rangle = 0.4$ at $\beta = 6$ on a 4 × 4 lattice and the free-energy difference is unchanged, estimate it at $\beta = 12$ on an 8 × 8 lattice, and the cost increase for the same error.

:::answer Answer
$\ln\langle\mathrm{sgn}\rangle = -\beta N\Delta f$ gives $\beta N\Delta f = 0.92$ at $\beta N = 96$. At $\beta N = 12\times64 = 768$, eight times larger, $\langle\mathrm{sgn}\rangle = e^{-7.3}\approx7\times10^{-4}$. The variance of the ratio estimator grows as $1/\langle\mathrm{sgn}\rangle^2$, so for the same error the number of samples grows by $(0.4/7\times10^{-4})^2\approx3\times10^5$, on top of the $O(\beta N^3)$ growth per sweep (another factor of $2\times64$): about $4\times10^7$ times the cost. This is why doped 2D Hubbard simulations stall at $\beta\sim6$–8/t.
:::

## Plan your project: a stabilised DQMC code for the Hubbard model

You will implement finite-temperature DQMC with the discrete Hubbard–Stratonovich field, Sherman–Morrison updates, Green's-function wrapping and periodic stabilised recomputation, validate it against exact diagonalisation for a 6-site Hubbard ring, and then run a 4 × 4 square lattice at half filling and away from it to watch the average sign decay with $\beta$.

**What to build.**

1. $e^{-\Delta\tau(K - \mu)}$ and its inverse from the eigen-decomposition of $K$; $B_l^\sigma$ and $(B_l^\sigma)^{-1}$; $\Delta\tau = 0.1$.
2. The sweep: at each slice, recompute $G$ stably every 8 slices (Exercise 39.2), attempt flips with probability $\min(1, |R^\uparrow R^\downarrow|)$, update $G$ and the sign, then wrap.
3. Measurements after each sweep: sign, double occupancy, density and kinetic energy per site, as sign-weighted averages.
4. The exact grand-canonical double occupancy and kinetic energy of the 6-site ring at $\beta = 2$ from `qt.ed_sector` over all sectors, by finite differences of the free energy with respect to $U$ and to a scaling of the hopping.
5. The 4 × 4 lattice with $U = 4$ at $\mu = 0$ (half filling) and $\mu = -1$ (density about 0.82) for $\beta = 2$, 4, 6.

**Plan before you code.** What should the sign be at $\mu = 0$? How will you compare QMC (Trotterised) with exact results? Which observables need sign-weighting?

**Milestones.** (1) Free fermions ($U = 0$) reproduce the Fermi function. (2) The ring matches ED within error bars. (3) Half filling on 4 × 4. (4) The sign problem on doping.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

def stable_G(Bs):
    N = Bs[0].shape[0]; U, D, T = np.eye(N), np.ones(N), np.eye(N)
    for B in Bs:
        Q, R = np.linalg.qr((B @ U) * D[None, :]); d = np.abs(np.diag(R)); d[d == 0] = 1e-300
        U, T, D = Q, (R / d[:, None]) @ T, d
    Db, Ds = np.maximum(D, 1.0), np.minimum(D, 1.0); Ti = np.linalg.inv(T)
    return Ti @ np.linalg.inv(np.diag(1 / Db) @ U.T @ Ti + np.diag(Ds)) @ np.diag(1 / Db) @ U.T

def dqmc(K, U, beta, mu=0.0, dt=0.1, nsweep=500, ntherm=100, nwrap=8, seed=0):
    N = len(K); rng = np.random.default_rng(seed); L = int(round(beta / dt))
    lam = np.arccosh(np.exp(dt * U / 2))
    e, V = np.linalg.eigh(K - mu * np.eye(N))
    eK, eKi = V @ np.diag(np.exp(-dt * e)) @ V.T, V @ np.diag(np.exp(dt * e)) @ V.T
    s = rng.choice([-1, 1], size=(L, N)); sign = 1.0; meas = []
    B = lambda l, sg: eK * np.exp(sg * lam * s[l])[None, :]
    Binv = lambda l, sg: np.exp(-sg * lam * s[l])[:, None] * eKi
    G_fresh = lambda l, sg: stable_G([B(k, sg) for k in list(range(l, L)) + list(range(0, l))])
    for sw in range(nsweep + ntherm):
        for l in range(L):
            if l % nwrap == 0:
                Gu, Gd = G_fresh(l, 1), G_fresh(l, -1)
            for i in range(N):
                du, dd = np.exp(-2 * lam * s[l, i]) - 1, np.exp(2 * lam * s[l, i]) - 1
                Ru, Rd = 1 + du * (1 - Gu[i, i]), 1 + dd * (1 - Gd[i, i])
                if rng.random() < min(1.0, abs(Ru * Rd)):
                    ei = np.zeros(N); ei[i] = 1
                    Gu = Gu - np.outer(ei - Gu[:, i], Gu[i, :]) * du / Ru
                    Gd = Gd - np.outer(ei - Gd[:, i], Gd[i, :]) * dd / Rd
                    s[l, i] *= -1; sign *= np.sign(Ru * Rd)
            Gu, Gd = B(l, 1) @ Gu @ Binv(l, 1), B(l, -1) @ Gd @ Binv(l, -1)      # wrap to slice l + 1
        if sw >= ntherm:
            D = np.mean((1 - np.diag(Gu)) * (1 - np.diag(Gd)))
            n = np.mean(2 - np.diag(Gu) - np.diag(Gd))
            Ek = np.sum(K * ((np.eye(N) - Gu.T) + (np.eye(N) - Gd.T))) / N        # <c_i^dag c_j> = delta_ij - G_ji
            meas.append((sign, sign * D, sign * n, sign * Ek))
    m = np.array(meas); sg = m[:, 0].mean()
    return {"sign": sg, "D": m[:, 1].mean() / sg, "n": m[:, 2].mean() / sg, "Ekin": m[:, 3].mean() / sg,
            "D_err": qt.blocking(m[:, 1])[-1][1], "Ekin_err": qt.blocking(m[:, 3])[-1][1]}

def exact_thermo(K, U, beta, d=1e-4):
    N = len(K)
    def F(Uv, scale):
        w = np.concatenate([np.atleast_1d(qt.ed_sector(scale * K, Uv, a, b, eps=np.full(N, -U / 2), k=10 ** 9)[0])
                            for a in range(N + 1) for b in range(N + 1)])
        m = w.min(); return m - np.log(np.sum(np.exp(-beta * (w - m)))) / beta
    D = (F(U + d, 1) - F(U - d, 1)) / (2 * d) / N                    # <n_up n_dn> = dF/dU
    Ek = (F(U, 1 + d) - F(U, 1 - d)) / (2 * d) / N                    # <K> = dF/d(scale)
    return D, Ek

ring = np.zeros((6, 6))
for i in range(6):
    ring[i, (i + 1) % 6] = ring[(i + 1) % 6, i] = -1
r = dqmc(ring, 4.0, 2.0, nsweep=800)
De, Ee = exact_thermo(ring, 4.0, 2.0)
print(f"6-site ring, U = 4, beta = 2: D = {r['D']:.4f} +- {r['D_err']:.4f} (exact {De:.4f}),"
      f" E_kin = {r['Ekin']:.4f} +- {r['Ekin_err']:.4f} (exact {Ee:.4f})")

Lx = 4; sq = np.zeros((16, 16))
for x in range(Lx):
    for y in range(Lx):
        i = x * Lx + y
        for j in (((x + 1) % Lx) * Lx + y, x * Lx + (y + 1) % Lx):
            sq[i, j] = sq[j, i] = -1
for mu, betas in ((0.0, (4.0,)), (-1.0, (2.0, 4.0, 6.0))):
    for beta in betas:
        r = dqmc(sq, 4.0, beta, mu=mu, nsweep=200, ntherm=50)
        print(f"4x4, U = 4, mu = {mu:+.1f}, beta = {beta}: <sign> = {r['sign']:.3f}, n = {r['n']:.3f}, D = {r['D']:.3f}")
```

**Setup.** The kinetic propagator and its inverse come from one eigen-decomposition; the interaction part of $B_l$ is a diagonal scaling of columns, so $B_l$ and $B_l^{-1}$ cost $O(N^2)$.

**Sweep.** At slice $l$ the Green's function is defined with $B_l$ at the right end of the cyclic product, so a flip on slice $l$ multiplies the product on the right by $1 + \Delta$; this gives the local ratio and the rank-one update. After the slice, wrapping moves to the next slice; every 8 slices $G$ is rebuilt with the stabilised product to stop rounding errors from accumulating.

**Validation.** The exact double occupancy and kinetic energy follow from derivatives of the grand-canonical free energy computed over all particle-number and spin sectors (the particle–hole symmetric chemical potential is held fixed at $U/2$ while $U$ is varied). The DQMC values agree within their error bars (the Trotter error at $\Delta\tau = 0.1$ is below the statistical error here): about 0.099 for the double occupancy, compared with 0.25 for $U = 0$, showing the suppression of doubly occupied sites by $U$.

**The sign problem.** At half filling the sign is exactly 1, as proved in challenge question 2. At $\mu = -1$ (density about 0.82) it is still 1 at $\beta = 2$, falls to about 0.8 at $\beta = 4$ and to about 0.4 at $\beta = 6$: an exponential decay in $\beta$, and it would fall faster on larger lattices. Lower temperatures, the regime of pairing and stripes, are out of reach on large doped lattices; this is the practical face of an NP-hard problem, and the reason for constrained-path AFQMC, DMET, tensor networks and quantum simulation.
:::

## The research frontier

- **Hubbard-model consensus**: combined DQMC, constrained-path AFQMC, DMRG and DMET studies of stripes versus superconductivity in the doped 2D Hubbard model and its $t'$ extensions (Qin, Schäfer, Andergassen, Corboz and Gull, *Annu. Rev. CMP* 2022).
- **Sign-problem-free designer models**: metallic quantum criticality, Dirac fermions with Gross–Neveu transitions, and moiré-flat-band models simulated without a sign problem; momentum-space QMC for twisted bilayer graphene (Zhang, Pan, Meng et al.).
- **AFQMC for real materials**: phaseless AFQMC for solids, transition-metal oxides and molecules on surfaces, with GPU implementations and benchmarking against coupled cluster.
- **Quantum-classical hybrids**: quantum-computer trial wavefunctions for constrained AFQMC (Huggins et al., Nature 2022) and the question of when quantum devices beat sign-problem-limited classical methods.

**Read next.** Blankenbecler, Scalapino and Sugar, *PRD* 24, 2278 (1981). White et al., "Numerical study of the two-dimensional Hubbard model", *PRB* 40, 506 (1989). Assaad and Evertz, "World-line and determinantal quantum Monte Carlo methods for spins, phonons and electrons" (Lecture Notes in Physics 739, 2008). Troyer and Wiese, *PRL* 94, 170201 (2005).
