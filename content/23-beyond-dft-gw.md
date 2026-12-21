---
title: "Beyond DFT: Quasiparticles, GW, DFT+Σ and Constrained RPA"
part: Part III · Density Functional Theory
focus: ★★ Important
time: 8 h
summary: Why Kohn–Sham eigenvalues are not addition and removal energies, and how many-body perturbation theory fixes it. Quasiparticles and the spectral function; Hedin's equations; the random-phase approximation for screening; the GW approximation and its practical forms (G0W0, eigenvalue self-consistency, QSGW); vertex corrections and the Bethe–Salpeter equation for optics; GW and DFT+Σ for level alignment in molecular junctions with image-charge renormalisation; constrained RPA for Hubbard U and Hund J in correlated materials. Project - G0W0 for a Hubbard ring against exact diagonalisation, showing where GW works and where it fails.
---

Module 22 ended with DFT's biggest problem for transport: frontier levels in the wrong place. The cure is the **self-energy** $\Sigma(\mathbf r, \mathbf r', \omega)$ of many-body perturbation theory, whose poles and branch cuts describe what really happens when an electron is added to or removed from an interacting system. This module develops the GW approximation, its simplified versions for junctions (DFT+Σ), and the constrained RPA, which turns the same screening machinery into the interaction parameters ($U$, $J$) for the strongly correlated methods of Part V.

## 23.1 Quasiparticles

The one-particle Green's function of an interacting system (Module 08) has the Lehmann representation

$$G_{ij}(\omega) = \sum_s\frac{\langle N|c_i|N + 1, s\rangle\langle N + 1, s|c_j^\dagger|N\rangle}{\omega - (E_s^{N+1} - E_0^N) + i\eta} + \sum_s\frac{\langle N|c_j^\dagger|N - 1, s\rangle\langle N - 1, s|c_i|N\rangle}{\omega - (E_0^N - E_s^{N-1}) - i\eta}.$$

Its poles are exact **addition and removal energies**: the electron affinity and ionisation potential, the energies measured by inverse photoemission and photoemission, and the energies at which a molecule in a weakly coupled junction conducts. The spectral function $A(\omega) = -\frac1\pi\mathrm{Im}\,\mathrm{Tr}\,G(\omega)$ shows them as peaks. In a solid, one peak per $\mathbf k$ carries most of the weight: the **quasiparticle**, with weight $Z < 1$ and lifetime set by $\mathrm{Im}\,\Sigma$; the remaining weight goes into satellites (plasmons, Hubbard bands). The Dyson equation

$$G^{-1}(\omega) = G_0^{-1}(\omega) - \Sigma(\omega),\qquad E_n^{QP} = \varepsilon_n^0 + \mathrm{Re}\,\Sigma_{nn}(E_n^{QP}) - v_{xc,nn}$$

(the second form for a DFT reference) gives the quasiparticle energies.

The Kohn–Sham gap differs from the fundamental gap $E_g = IP - EA$ by the **derivative discontinuity** $\Delta_{xc}$ (Module 17), which no local or semilocal functional has. For silicon, LDA gives 0.5 eV against 1.17 eV; for molecules, KS HOMO–LUMO gaps are often half the fundamental gap.

## 23.2 Hedin's equations and the GW approximation

Hedin (1965) wrote the exact self-energy as a closed set of equations for $G$, the screened interaction $W$, the polarisability $P$ and a vertex $\Gamma$:

$$\Sigma = iGW\Gamma,\qquad W = v + vPW,\qquad P = -iGG\Gamma,\qquad \Gamma = 1 + \frac{\delta\Sigma}{\delta G}GG\Gamma.$$

Setting $\Gamma = 1$ gives the **GW approximation**: $P$ becomes the **random-phase approximation** (RPA) polarisability, $W = (1 - vP)^{-1}v = \varepsilon^{-1}v$ is the dynamically screened Coulomb interaction, and

$$\Sigma(\mathbf r, \mathbf r', \omega) = \frac{i}{2\pi}\int d\omega'\,e^{i\omega'\eta}G(\mathbf r, \mathbf r', \omega + \omega')W(\mathbf r, \mathbf r', \omega').$$

GW is Hartree–Fock with the bare exchange $v$ replaced by the screened $W$. In a metal, screening is strong and HF's catastrophic exchange (zero density of states at $E_F$ in the electron gas) is cured; in a molecule, screening is weak and GW is close to HF with a correlation correction. Physically, the extra electron or hole polarises its surroundings, and the polarisation cloud lowers its energy: removal energies rise, addition energies fall, gaps close relative to HF.

**In practice.**

- **G₀W₀@PBE** builds $G$ and $W$ from DFT orbitals and energies and computes first-order corrections. It is the workhorse for semiconductors (gaps typically within 10–20 %), but depends on the starting point.
- **evGW** iterates the eigenvalues in $G$ and $W$; **QSGW** (quasiparticle self-consistent GW; Kotani, van Schilfgaarde) finds the best static non-local potential and is starting-point independent, usually overestimating gaps slightly because the RPA $W$ lacks electron–hole attraction.
- **Vertex corrections** (in $W$ via the BSE kernel, and in $\Sigma$) fix much of the residual error; the **Bethe–Salpeter equation** with the GW $W$ gives optical absorption with excitons.
- Codes: BerkeleyGW, Yambo, WEST, GPAW, VASP, FHI-aims, MOLGW, Questaal. Convergence in empty states and in the dielectric-matrix cutoff is expensive and must be checked.

:::quiz multi
Which statements about GW are correct?
- [x] It replaces the bare exchange interaction of Hartree–Fock by the dynamically screened interaction $W$
- [x] G₀W₀ results depend on the DFT functional used as a starting point
- [ ] GW is exact for the Hubbard model at any interaction strength
- [x] Its polarisability is the RPA, which neglects electron–hole attraction (vertex corrections)
> GW is a weak-coupling expansion in $W$: excellent for semiconductors and small molecules, unreliable near a Mott transition, where the physics is local and non-perturbative (Modules 32–34). The project shows this directly.
:::

## 23.3 Level alignment in junctions: GW and DFT+Σ

At a metal surface, the screened interaction contains the **image charge**: an electron at distance $z$ from the image plane of a metal sees its image, which lowers the addition energy and raises the removal energy (in absolute value: shifts the HOMO up and the LUMO down) by

$$P(z) = \frac{e^2}{16\pi\varepsilon_0 z}\approx\frac{3.6\ \text{eV·Å}}{z}.$$

GW captures this automatically, because $W$ includes the metal's response (Neaton, Hybertsen and Louie, PRL 2006); DFT does not. The **DFT+Σ** scheme (Quek et al. 2007) applies a scissor correction to the projected molecular orbitals in the junction:

$$\Sigma_0 = \sum_{occ}\big(-IP - \varepsilon_{HOMO}^{DFT} + P\big)|\phi_i\rangle\langle\phi_i| + \sum_{unocc}\big(-EA - \varepsilon_{LUMO}^{DFT} - P\big)|\phi_a\rangle\langle\phi_a|,$$

with $IP$ and $EA$ from gas-phase calculations ($\Delta$SCF or GW) and $P$ from the image-charge model. It costs nothing extra and fixes most of the conductance overestimate.

:::exercise DFT+Σ level correction
Write `dft_sigma(e_homo, e_lumo, IP, EA, z)` returning the corrected HOMO and LUMO energies (in eV) of a molecule at distance `z` (Å) from the image plane: occupied levels move to $-IP + P$ and unoccupied to $-EA - P$ with $P = 3.6/z$ eV, and also return the two scissor shifts $\Delta_{occ}$ and $\Delta_{unocc}$ applied to the DFT levels. Return `(homo, lumo, d_occ, d_unocc)`.

```python starter
def dft_sigma(e_homo, e_lumo, IP, EA, z):
    return e_homo, e_lumo, 0.0, 0.0
```

```python solution
def dft_sigma(e_homo, e_lumo, IP, EA, z):
    P = 3.6 / z                        # image-charge stabilisation e^2 / (16 pi eps0 z) in eV
    homo = -IP + P                     # removal energy, reduced by the image of the hole
    lumo = -EA - P                     # addition energy, lowered by the image of the electron
    return homo, lumo, homo - e_homo, lumo - e_lumo
```

```python tests
# benzenediamine on gold: PBE HOMO -4.2 eV, LUMO -0.2 eV (vacuum aligned), gas-phase IP 6.9 eV, EA -1.0 eV, image plane at 1.9 A
h, l, do, du = dft_sigma(-4.2, -0.2, 6.9, -1.0, 1.9)
check(abs(h - (-6.9 + 3.6 / 1.9)) < 1e-12 and abs(l - (1.0 - 3.6 / 1.9)) < 1e-12, "corrected levels")
check(abs(do - (-0.805)) < 1e-3, "the HOMO moves 0.8 eV down from its DFT position")
check(abs((l - h) - (7.9 - 2 * 3.6 / 1.9)) < 1e-12, "junction gap = gas-phase gap minus twice the image-charge term")
check(dft_sigma(-4.2, -0.2, 6.9, -1.0, 100.0)[0] < h, "far from the surface the image-charge correction vanishes")
```

**Line by line.** The gas-phase addition and removal energies set the correct gap ($IP - EA = 7.9$ eV here, against DFT's 4 eV). Near the metal, the image of the added charge reduces both by $P\approx1.9$ eV, so the gap in the junction is about 4.1 eV: by coincidence close to DFT's, but with both levels shifted (the HOMO 0.8 eV and the LUMO 0.7 eV lower), which moves the HOMO resonance away from $E_F$ and reduces the transmission at $E_F$ by an order of magnitude for a HOMO-conducting molecule. The shifts $\Delta_{occ}$ and $\Delta_{unocc}$ are what a DFT+Σ code adds to the Hamiltonian through projectors on the molecular orbitals.
:::

## 23.4 Constrained RPA: interaction parameters from first principles

Models of correlated materials (Hubbard, Kanamori; Part V) need the interaction $U$ and Hund's coupling $J$ within a **correlated subspace**, typically the Wannier $d$ or $f$ orbitals (Module 21). The bare Coulomb integrals are 15–25 eV for $3d$ orbitals; the effective values are 2–8 eV because the other electrons screen. The screening by the correlated electrons themselves must **not** be included in $U$, since the model solver (DMFT) will treat it explicitly. The constrained RPA (Aryasetiawan et al., 2004) splits the polarisability,

$$P = P_d + P_r,\qquad W_r = (1 - vP_r)^{-1}v,\qquad U_{mm'} = \langle mm'|W_r(\omega = 0)|mm'\rangle,$$

where $P_d$ contains only transitions within the correlated subspace and $P_r$ all the rest. $W_r$ is the partially screened interaction: fully screened by everything except the target electrons, so that $W = (1 - W_rP_d)^{-1}W_r$ recovers the fully screened interaction. Entangled bands require care: disentanglement or projector-weighted schemes (Şaşıoğlu, Friedrich and Blügel 2011; Kaltak 2015). Typical cRPA results: $U\approx2.5$–4 eV for SrVO₃ $t_{2g}$, 7–9 eV for NiO $e_g$ in a $d$-$dp$ model.

:::exercise Full RPA and constrained RPA screening in a ring
In a ring of $L$ sites with hopping $-t$ and an on-site bare interaction $v_{ij} = U\delta_{ij}$, the static independent-particle polarisability built from orbitals $\phi_n$ and energies $\varepsilon_n$ (spin summed, $N_{occ}$ doubly occupied orbitals) is

$$\chi^0_{ij} = -4\sum_{a\in occ}\sum_{b\in unocc}\frac{\phi_a(i)\phi_b(i)\phi_a(j)\phi_b(j)}{\varepsilon_b - \varepsilon_a}.$$

Write `screened_U(L, t, U, n_occ, exclude=())` that returns the on-site static screened interaction $W_{00}$ with $W = (1 - v\chi^0)^{-1}v$, where transitions $(a, b)$ with both $a$ and $b$ in the orbital index set `exclude` are left out of $\chi^0$ (the constrained RPA; use `exclude=()` for the full RPA). Use real orbitals from `np.linalg.eigh` of the real hopping matrix.

```python starter
import numpy as np

def screened_U(L, t, U, n_occ, exclude=()):
    return U
```

```python solution
import numpy as np

def screened_U(L, t, U, n_occ, exclude=()):
    h = np.zeros((L, L))
    for i in range(L):
        h[i, (i + 1) % L] = h[(i + 1) % L, i] = -t
    e, C = np.linalg.eigh(h)
    ex = set(exclude)
    chi0 = np.zeros((L, L))
    for a in range(n_occ):
        for b in range(n_occ, L):
            if a in ex and b in ex:                 # transition inside the target space: leave it out (cRPA)
                continue
            r = C[:, a] * C[:, b]
            chi0 += -4 * np.outer(r, r) / (e[b] - e[a])
    v = U * np.eye(L)
    W = np.linalg.solve(np.eye(L) - v @ chi0, v)
    return W[0, 0]
```

```python tests
import numpy as np
Wfull = screened_U(8, 1.0, 3.0, 4)
Wc = screened_U(8, 1.0, 3.0, 4, exclude=(2, 3, 4, 5))    # target: the four orbitals closest to E_F
check(0 < Wfull < 3.0, f"full RPA screens the interaction: W = {Wfull:.3f} < U = 3")
check(Wfull < Wc < 3.0, f"cRPA (target transitions removed) gives a partially screened U = {Wc:.3f}, between W and the bare U")
check(abs(screened_U(8, 1.0, 3.0, 4, exclude=tuple(range(8))) - 3.0) < 1e-12, "excluding every transition gives back the bare interaction")
```

**Line by line.** $\chi^0$ collects virtual particle–hole excitations, each weighted by the overlap density $\phi_a\phi_b$ and inversely by its energy; it is negative definite (adding potential pushes density away). The RPA sums the bubble series, $W = v + v\chi^0v + v\chi^0v\chi^0v + \ldots$, and because $v\chi^0 < 0$ it reduces $W$. Low-energy transitions near $E_F$ screen most. Removing the transitions among the four target orbitals (the cRPA) leaves the screening by the remaining, higher-energy transitions only, so $U_{cRPA}$ lies between the fully screened $W$ and the bare $U$. In a real material the remaining transitions (to $s$, $p$ and other bands) are numerous and reduce the bare 20 eV to a few eV.
:::

## Challenge questions

1. **Why GW gaps close relative to HF.** Using the picture of a polarisation cloud, explain why the GW quasiparticle gap is smaller than the HF gap for a molecule.

:::answer Answer
In HF the added electron or hole sees the other electrons frozen. In reality the other electrons respond: they move away from an added electron and toward a hole, creating a polarisation cloud that lowers the energy of the charged state. This polarisation energy $P$ lowers the addition energy (electron affinity becomes larger) and raises the removal energy (IP becomes smaller), each by roughly $P$, so the gap shrinks by about $2P$ relative to the frozen (Koopmans) HF gap. GW's correlation self-energy is exactly this dynamical polarisation at the RPA level; the image charge of Section 23.3 is the same effect produced by a nearby metal.
:::

2. **Starting-point dependence.** G₀W₀@PBE underestimates the gap of a molecule; G₀W₀@HF overestimates it. Why, and what are the remedies?

:::answer Answer
G₀W₀ is first-order in the difference between the self-energy and the starting potential. PBE orbital energies have too small a gap, so $W$ built from them is over-screened (small energy denominators) and the correction is too small. HF gaps are too large, $W$ is under-screened and the correction undershoots. Remedies: eigenvalue self-consistency (evGW) or QSGW, which remove the dependence; or a tuned hybrid start (G₀W₀@PBE0 or optimally tuned range-separated hybrids), which typically gives molecular IPs within 0.1–0.2 eV.
:::

3. **cRPA and double counting.** In DFT+DMFT, why must $U$ be partially screened and not fully screened?

:::answer Answer
DMFT solves the local many-body problem within the correlated orbitals exactly, including the screening those orbitals provide to each other. If $U$ were already the fully screened $W$, that screening would be counted twice and the effective interaction would be too weak. Conversely, the bare $U$ would ignore the screening by all other bands, which DMFT does not include. The cRPA $U$ is the interaction "seen" by the correlated electrons after all other electrons have screened it, consistent with what the solver adds.
:::

## Plan your project: G0W0 for a Hubbard ring against the exact answer

You will compute the fundamental gap $E_g = E(N + 1) + E(N - 1) - 2E(N)$ of a 6-site Hubbard ring at half filling exactly (by exact diagonalisation with `qt.ed_sector`), in Hartree–Fock and in G₀W₀@HF, for $U/t = 1, 2, 4$.

**What to build.**

1. Exact ground-state energies for $N = 5, 6, 7$ (sum over spin sectors; take the lowest).
2. Restricted Hartree–Fock orbitals (for the Hubbard model at half filling, the HF Hamiltonian is the hopping matrix plus a uniform $U/2$).
3. The RPA in pole form: the particle–hole space $(i\in occ, a\in unocc)$, the matrices $A = D + 2K$, $B = 2K$ with $D$ the HF energy differences and $K_{ia,jb} = \sum_r\phi_i\phi_a(r)\,U\,\phi_j\phi_b(r)$; the excitation energies $\Omega_s$ from $(A - B)^{1/2}(A + B)(A - B)^{1/2}Z = \Omega^2Z$; and the transition densities $\rho_s(r) = \sqrt2\sum_{ia}\phi_i\phi_a(r)(X + Y)_{ia}^s$ with $(X + Y)^s = (A - B)^{1/2}Z^s/\sqrt{\Omega_s}$.
4. Check: the static response $-2\sum_s\rho_s\rho_s^T/\Omega_s$ equals $(1 - U\chi^0)^{-1}\chi^0$.
5. The correlation self-energy $\Sigma^c_{nn}(\omega) = \sum_{m,s}|w_{nm}^s|^2\big[\frac{f_m}{\omega - \varepsilon_m + \Omega_s - i\eta} + \frac{1 - f_m}{\omega - \varepsilon_m - \Omega_s + i\eta}\big]$, $w_{nm}^s = \sum_r\phi_n\phi_m(r)U\rho_s(r)$, and the quasiparticle equation for HOMO and LUMO.

**Plan before you code.** Which part of the HF gap comes from exchange? What does the static check validate? Why should GW fail as $U$ grows?

**Milestones.** (1) Exact gaps. (2) HF. (3) RPA poles with the static check. (4) Quasiparticle energies and gaps.

:::answer Full solution with line-by-line explanation
```python
import numpy as np
import qt

L, t = 6, 1.0
h = np.zeros((L, L))
for i in range(L):
    h[i, (i + 1) % L] = h[(i + 1) % L, i] = -t

def exact_energy(N, U):
    return min(qt.ed_sector(h, U, nu, N - nu)[0] for nu in range(max(0, N - L), min(L, N) + 1))

def g0w0(U, eta=1e-3):
    e, C = np.linalg.eigh(h + U / 2 * np.eye(L))            # restricted HF at half filling
    no = L // 2
    pairs = [(i, a) for i in range(no) for a in range(no, L)]
    rho = np.array([C[:, i] * C[:, a] for i, a in pairs])
    K = U * rho @ rho.T
    D = np.array([e[a] - e[i] for i, a in pairs])
    sq = np.diag(np.sqrt(D))                                # (A - B)^(1/2), since A - B = D
    Om2, Z = np.linalg.eigh(sq @ (np.diag(D) + 4 * K) @ sq) # A + B = D + 4K
    Om = np.sqrt(Om2)
    XpY = sq @ Z / np.sqrt(Om)
    rho_s = np.sqrt(2) * rho.T @ XpY                        # transition densities, one column per excitation
    chi0 = sum(-4 * np.outer(r, r) / d for r, d in zip(rho, D))
    chi = np.linalg.solve(np.eye(L) - U * chi0, chi0)
    check_static = np.max(abs(chi - (-2 * (rho_s / Om) @ rho_s.T)))
    w = np.einsum("rm,rn,rs->mns", C, C, U * rho_s)
    def sigma_c(n, om):
        tot = 0.0
        for m in range(L):
            if m < no:
                tot += np.sum(w[n, m] ** 2 / (om - e[m] + Om - 1j * eta))
            else:
                tot += np.sum(w[n, m] ** 2 / (om - e[m] - Om + 1j * eta))
        return tot.real
    qp = []
    for n in (no - 1, no):                                  # HOMO and LUMO
        E = e[n]
        for _ in range(500):
            En = e[n] + sigma_c(n, E)
            if abs(En - E) < 1e-10:
                break
            E = 0.5 * E + 0.5 * En
        qp.append(E)
    return e[no] - e[no - 1], qp[1] - qp[0], check_static

for U in (1.0, 2.0, 4.0):
    Eg = exact_energy(L + 1, U) + exact_energy(L - 1, U) - 2 * exact_energy(L, U)
    hf_gap, gw_gap, chk = g0w0(U)
    print(f"U/t = {U}: exact gap {Eg:.4f}, HF {hf_gap:.4f}, G0W0@HF {gw_gap:.4f}"
          f"  (GW recovers {100 * (gw_gap - hf_gap) / (Eg - hf_gap):.0f}% of the correlation correction; static check {chk:.1e})")
```

**Exact gaps.** `qt.ed_sector` diagonalises the Hubbard Hamiltonian in each $(N_\uparrow, N_\downarrow)$ sector with bit-string determinants; the sectors have at most 400 states here. The gap is the second difference of the ground-state energy in $N$: the true charge gap of the ring.

**Hartree–Fock.** For on-site $U$ at half filling, the restricted HF potential is a uniform $U/2$: the HF gap equals the tight-binding gap $2t$ of the finite ring at every $U$. Mean field misses all of the correlation contribution to the charge gap.

**RPA.** The particle–hole problem is solved in the symmetric form $(A - B)^{1/2}(A + B)(A - B)^{1/2}$, which is Hermitian and gives $\Omega_s^2$. The static check compares the pole representation with the direct Dyson solution and agrees to machine precision, which validates the normalisation of the transition densities.

**Self-energy.** Each RPA excitation $s$ couples the state $n$ to the intermediate state $m$ with strength $w_{nm}^s$: an occupied $m$ gives a hole plus a neutral excitation, an empty $m$ an electron plus an excitation. The quasiparticle equation is solved by damped fixed-point iteration.

**Results.** At $U/t = 1$ the exact gap is 2.0161, HF 2.0000, G₀W₀ 2.0159: GW captures 99 % of the correlation correction. At $U/t = 2$ the exact gap is 2.0887 and GW gives 2.0467 (about half). At $U/t = 4$ the exact gap is 2.6275 and GW gives 2.1288 (about 20 %). The ring is approaching the Mott regime, where the gap is set by local charge fluctuations ($\sim U$) rather than by screening of delocalised quasiparticles. GW, a perturbation series in the screened interaction, cannot generate a gap of order $U$ from a metallic-like reference: this is why strongly correlated materials need DMFT and related methods (Part V).
:::

## The research frontier

- **Vertex corrections in GW** for accurate band gaps and satellites without empirical tuning (Kutepov 2022; Cunningham et al., QSGŴ with ladder diagrams, PRB 2023), and GW for large heterostructures via dielectric embedding (Qiu, da Jornada and Louie).
- **GW for transport**: self-consistent GW inside NEGF for molecular junctions (Thygesen and Rubio, PRB 2008; Strange et al.), and GW-corrected level alignment for 2D-material contacts.
- **cRPA beyond the standard model**: frequency-dependent $U(\omega)$ and its effect in DMFT (Werner and Casula), cRPA for kagome metals, nickelates and moiré materials; machine-learning predictions of $U$ and $J$ to screen correlated-material candidates.
- **Embedding**: self-energy embedding theory, GW+DMFT and quantum-chemistry embedding for correlated solids (Zgid, Biermann, Chan).

**Read next.** Hedin, *Phys. Rev.* 139, A796 (1965). Aryasetiawan and Gunnarsson, "The GW method", *Rep. Prog. Phys.* 61, 237 (1998). Golze, Dvorak and Rinke, "The GW compendium", *Front. Chem.* 7, 377 (2019). Neaton, Hybertsen and Louie, *PRL* 97, 216405 (2006). Aryasetiawan, Imada, Georges, Kotliar, Biermann and Lichtenstein, *PRB* 70, 195104 (2004).
