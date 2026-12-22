# Cheat sheet

The key formulas of the course on one page, grouped by part. Numbers in brackets are module numbers.

## Constants and units

| Quantity | Value |
|---|---|
| Conductance quantum (spin degenerate) | $G_0 = 2e^2/h = 77.48\ \mu\mathrm S = 1/(12.906\ \mathrm{k\Omega})$ |
| Current per eV of open window | $I = G_0\int T\,dE$: 77.48 μA per eV |
| Resistance quantum | $h/e^2 = 25.813\ \mathrm{k\Omega}$ |
| Flux quantum | $\Phi_0 = h/e = 4.136\times10^{-15}$ Wb |
| Energy units | 1 Ha = 27.2114 eV = 2 Ry; $k_B = 86.17\ \mu$eV/K; $k_BT(300\,\mathrm K) = 25.85$ meV |
| Length | 1 bohr = 0.529177 Å |

## Part I · Foundations

- **Length scales** [01]: ballistic $L\ll\ell$; diffusive $\ell\ll L\ll L_\phi$; localised $L\gg\xi$; Drude $\sigma = ne^2\tau/m$; Einstein $\sigma = e^2N(E_F)D$.
- **Current density** [02]: $j = \frac{\hbar}{m}\mathrm{Im}(\psi^*\partial_x\psi)$; rectangular barrier $T\approx16\frac{E(V_0 - E)}{V_0^2}e^{-2\kappa a}$, $\kappa = \sqrt{2m(V_0 - E)}/\hbar$.
- **Second quantisation** [03]: $\{c_i, c_j^\dagger\} = \delta_{ij}$; $\hat H = \sum h_{ij}c_i^\dagger c_j + \frac12\sum V_{ijkl}c_i^\dagger c_j^\dagger c_lc_k$.
- **Tight binding** [04]: chain $\varepsilon(k) = \varepsilon_0 - 2t\cos ka$; $v = \frac1\hbar\partial_k\varepsilon$; DOS of 1D chain $\rho(E) = \frac{1}{\pi\sqrt{4t^2 - E^2}}$ per site.
- **Kubo** [05]: $\sigma_{\alpha\beta}(\omega) = \frac{i}{\omega}\big[\Pi_{\alpha\beta}(\omega) + \frac{ne^2}{m}\delta_{\alpha\beta}\big]$; Kubo–Greenwood $\sigma = \frac{\pi\hbar e^2}{V}\sum|\langle m|v|n\rangle|^2(-\partial f)\delta(E_m - E_n)$.

## Part II · Coherent transport

- **Landauer** [06]: $G = G_0\sum_nT_n$; $I = \frac{2e}{h}\int T(E)[f_L - f_R]dE$.
- **Büttiker** [07]: $I_p = \frac{e}{h}\sum_q[T_{qp}\mu_p - T_{pq}\mu_q]$; quantum Hall $R_{xy} = h/(\nu e^2)$, $R_{xx} = 0$.
- **Green's functions** [08]: $G^r = [E + i\eta - H - \Sigma_L - \Sigma_R]^{-1}$; $\Sigma = \tau^\dagger g_s\tau$; $\Gamma = i(\Sigma - \Sigma^\dagger)$; Caroli $T = \mathrm{Tr}[\Gamma_LG\Gamma_RG^\dagger]$; 1D surface $g = \frac{E - \sqrt{E^2 - 4t^2}}{2t^2}$.
- **Keldysh** [09]: $G^< = G^r\Sigma^<G^a$; $\Sigma_\alpha^< = if_\alpha\Gamma_\alpha$; $n = \int\frac{dE}{2\pi}G\Gamma_LG^\dagger f_L + (L\to R)$; Meir–Wingreen $I = \frac{ie}{h}\int\mathrm{Tr}[\Gamma_L(G^< + f_L(G^r - G^a))]$.
- **Devices** [10]: RGF $O(N_xN_y^3)$; Poisson–NEGF loop; subthreshold swing $\ge(k_BT/e)\ln10 = 60$ mV/dec.
- **Noise** [11]: $S = 2eG_0V\sum T_n(1 - T_n)$; Fano $F = \frac{\sum T_n(1 - T_n)}{\sum T_n}$: 1/3 diffusive, 1/4 chaotic cavity, 1/2 double barrier symmetric.
- **Localisation** [12]: weak localisation $\delta G\approx-\frac{e^2}{\pi h}\ln(L_\phi/\ell)$ (2D); 1D $\xi\approx2\ell$; Anderson 1D $\xi\approx96t^2/W^2$ at band centre; Thouless $g = E_{Th}/\Delta$.
- **Topology** [13]: Chern $C = \frac{1}{2\pi}\int\Omega\,d^2k$; $\sigma_{xy} = C e^2/h$; SSH winding; bulk–boundary correspondence.
- **Spin** [14]: Jullière TMR $= \frac{2P_1P_2}{1 - P_1P_2}$; spin diffusion $\lambda = \sqrt{D\tau_s}$; spin Hall angle $\theta = J_s/J_c$; Slonczewski torque $\propto\mathbf m\times(\mathbf m\times\mathbf p)$.
- **Thermoelectrics** [15]: $L_n = \int(E - \mu)^nT(E)(-\partial_Ef)dE$; $G = G_0L_0$, $S = -\frac{L_1}{eTL_0}$, $\kappa_e = \frac{2}{hT}(L_2 - L_1^2/L_0)$; Mott $S = -\frac{\pi^2k_B^2T}{3e}\partial_E\ln T$; $ZT = S^2GT/\kappa$; Wiedemann–Franz $L_0 = \pi^2k_B^2/3e^2$; phonon quantum $\kappa_0 = \pi^2k_B^2T/3h$.

## Part III · Density functional theory

- **Kohn–Sham** [17]: $[-\frac12\nabla^2 + v_{ext} + v_H + v_{xc}]\phi_i = \varepsilon_i\phi_i$; $E = \sum f_i\varepsilon_i - E_H + E_{xc} - \int v_{xc}n$; IP theorem $\varepsilon_{HOMO} = -I$ (exact functional).
- **Functionals** [18]: LDA $\varepsilon_x = -\frac34(3/\pi)^{1/3}n^{1/3}$; Jacob's ladder LDA → GGA → meta-GGA → hybrid → RPA; DFT+U (Dudarev) $E_U = \frac{U - J}{2}\sum\mathrm{Tr}[\rho(1 - \rho)]$.
- **Basis** [19]: plane waves $E_{cut} = \frac12|\mathbf k + \mathbf G|^2_{max}$; generalised eigenproblem $Hc = ESc$; Monkhorst–Pack grids.
- **SCF** [20]: linear mixing converges for $\alpha < 2/\epsilon_{max}$; metals $\epsilon(q)\approx1 + q_{TF}^2/q^2$ (sloshing); Kerker $P = q^2/(q^2 + q_0^2)$; Pulay/Anderson mixing; $E_0\approx\frac12(E + F)$ with smearing.
- **Wannier** [21]: $w_n(\mathbf r - \mathbf R) = \frac{V}{(2\pi)^3}\int e^{-i\mathbf k\cdot\mathbf R}\psi_{n\mathbf k}$; Berry phase $\gamma = -\mathrm{Im}\ln\prod\langle u_k|u_{k+b}\rangle$, centre $\bar x = a\gamma/2\pi$; interpolation $H(\mathbf k) = \sum_{\mathbf R}e^{i\mathbf k\cdot\mathbf R}H(\mathbf R)$.
- **DFT+NEGF** [22]: $\rho = \rho_{eq}(\mu_R)$ (contour) $+\int_{\mu_R}^{\mu_L}\frac{dE}{2\pi}G\Gamma_LG^\dagger$; level occupation $n = \sum_\alpha\frac{\Gamma_\alpha}{\Gamma}[\frac12 + \frac1\pi\arctan\frac{2(\mu_\alpha - \varepsilon)}{\Gamma}]$.
- **GW** [23]: $\Sigma = iGW$, $W = (1 - vP)^{-1}v$; QP equation $E = \varepsilon + \langle\Sigma(E) - v_{xc}\rangle$; image charge $P = 3.6\ \mathrm{eV\,Å}/z$; cRPA $W_r = (1 - vP_r)^{-1}v$.
- **Electron–phonon** [24]: Bloch–Grüneisen $\rho\propto(T/\Theta)^5\int_0^{\Theta/T}\frac{x^5}{(e^x - 1)(1 - e^{-x})}$; $\lambda = 2\int\alpha^2F/\omega$; SCBA $\Sigma^< = M^2[(N + 1)G^<(E + \omega) + NG^<(E - \omega)]$; IETS step up off resonance, down on resonance.
- **TDDFT** [25]: Casida $\begin{pmatrix}A & B\\ B & A\end{pmatrix}$; Crank–Nicolson $(1 + iHdt/2)\psi' = (1 - iHdt/2)\psi$; Tien–Gordon $I_{dc} = \sum J_n^2(\alpha)I_0(V + n\hbar\Omega/e)$.

## Part IV · Quantum chemistry

- **Hartree–Fock** [26]: Roothaan $FC = SC\varepsilon$, $F = h + J - \frac12K$ (closed shell); Koopmans $-\varepsilon_{HOMO}\approx IP$; UHF $\langle S^2\rangle = S_z(S_z + 1) + N_\beta - \sum|\langle\phi_i^\alpha|\phi_j^\beta\rangle|^2$.
- **Correlation** [27]: $E^{(2)} = \frac14\sum\frac{|\langle ij||ab\rangle|^2}{\varepsilon_i + \varepsilon_j - \varepsilon_a - \varepsilon_b}$; CC $|\Psi\rangle = e^{\hat T}|\Phi_0\rangle$; CID error grows as $\sqrt N$; costs MP2 $N^5$, CCSD $N^6$, CCSD(T) $N^7$.
- **Multireference** [28]: natural occupations near 1 ⇒ static correlation; CASCI core $E_c = \sum_i2h_{ii} + \sum_{ij}[2(ii|jj) - (ij|ji)]$; Hubbard dimer $E_0 = \frac U2 - \sqrt{\frac{U^2}{4} + 4t^2}$, $J = 4t^2/U$.
- **Molecular junctions** [29]: $G\approx G_0\frac{\Gamma_L\Gamma_R}{(E_F - \varepsilon_0)^2}$; $G\propto e^{-\beta N}$; DQI when $G_{ij}(E_F) = 0$ (same sublattice of an alternant molecule); magic ratio $M_{ij} = (G_{ij}|\beta|)^2$.

## Part V · Strongly correlated transport

- **Coulomb blockade** [30]: $E_C = e^2/C_\Sigma$; addition energy $U$ (same shell) or $U + \Delta\varepsilon$; $U\to\infty$ spin-degenerate level $I_\pm = \frac{2\Gamma_L\Gamma_R}{2\Gamma_{in} + \Gamma_{out}}$; degeneracy peak shift $\frac{k_BT}{2}\ln2$.
- **Kondo** [31]: $\rho J = \frac{8\Gamma}{\pi U}$ (symmetric); scaling $\frac{dg}{d\ln D} = -2g^2$; $T_K\approx\sqrt{\frac{U\Gamma}{2}}e^{\pi\varepsilon_d(\varepsilon_d + U)/2\Gamma U}$; $G(0) = G_0\frac{4\Gamma_L\Gamma_R}{\Gamma^2}\sin^2\frac{\pi n_d}{2}$; $G(T) = G_0[1 + (2^{1/s} - 1)(T/T_K)^2]^{-s}$, $s = 0.22$.
- **DMFT** [32]: $G_{loc} = \sum_k[i\omega_n + \mu - \varepsilon_k - \Sigma]^{-1}$; Bethe $\mathcal G_0^{-1} = i\omega_n + \mu - t^2G$; $Z = [1 - \partial\mathrm{Re}\Sigma/\partial\omega]^{-1}$; IPT $\Sigma(\tau) = U^2\mathcal G_0(\tau)^3$; IPT Bethe ($D = 1$): $U_{c1}\approx2.6$, $U_{c2}\approx3.3$.
- **Correlated metals** [33]: $\rho = AT^2$, $A/\gamma^2\approx10^{-5}$; Planckian $\hbar/\tau = \alpha k_BT$, $\alpha = \frac{e^2n\hbar}{m^*k_B}\frac{d\rho}{dT}$; Gurzhi length $\sqrt{\nu\tau}$, $\nu = v_F\ell_{ee}/4$ (2D).
- **Gutzwiller** [34]: half filling $q = 8d(1 - 2d)$, $Z = 1 - (U/U_c)^2$, $U_c = 8|\bar\varepsilon_{kin}|$; $U\to\infty$: $q = 2\delta/(1 + \delta)$.
- **Luttinger liquids** [35]: $K = \frac{\pi}{2(\pi - \arccos\Delta)}$ (t–V/XXZ); $\alpha_{end} = (K^{-1} - 1)/N$, $\alpha_{bulk} = (K + K^{-1} - 2)/2N$; Kane–Fisher $d\lambda/dl = (1 - K)\lambda$.
- **Tensor networks** [36]: $S = \frac c6\ln[\frac{2L}{\pi}\sin\frac{\pi l}{L}]$ (open chain); truncation error = discarded weight; quench entanglement $\propto vt$.

## Part VI · Quantum Monte Carlo

- **Statistics** [37]: $\sigma_{\bar A}^2 = \frac{\sigma^2}{N}2\tau_{int}$; Metropolis $A = \min[1, \frac{\pi'T'}{\pi T}]$; Wolff $p = 1 - e^{-2\beta J}$; Binder $U_4 = 1 - \frac{\langle m^4\rangle}{3\langle m^2\rangle^2}$, $U^*\approx0.611$ (2D Ising).
- **VMC/DMC** [38]: $E_L = \hat H\Psi_T/\Psi_T$; cusps $\partial_r\ln\Psi = -Z$ (nucleus), $+\frac12$ (e–e antiparallel); DMC drift $\nabla\ln\Psi_T$, branching $e^{-\tau(E_L - E_T)}$; fixed node is variational.
- **DQMC** [39]: $\cosh\lambda = e^{\Delta\tau U/2}$; $R = 1 + \Delta(1 - G_{ii})$; $G' = G - \frac\Delta R(e_i - G_{:,i})G_{i,:}$; wrap $G_{l+1} = B_lG_lB_l^{-1}$; $\langle\mathrm{sgn}\rangle = e^{-\beta N\Delta f}$.
- **CT-QMC and continuation** [40]: segment trace $e^{\mu L - UO}$; insertion ratio $\frac{\beta l_{max}}{k + 1}\frac{\det F'}{\det F}$; $G(\tau) = -\int\frac{e^{-\tau\omega}}{1 + e^{-\beta\omega}}A(\omega)$; MaxEnt $Q = \alpha S - \chi^2/2$; $A(0)\approx-\beta G(\beta/2)/\pi$.
- **DiagMC** [41]: add-arch acceptance $\frac{g^2\tau}{(n + 1)\omega}$ (length drawn from $D$); single-site polaron $E_p = \varepsilon - g^2/\omega$, $Z = e^{-g^2/\omega^2}$; dynamical sign: relative error $\propto(1 + t^2)^{N/4}$.

## Part VII · Practice

- **GP regression** [42]: $\mu = \mathbf k_*^T(K + \sigma_n^2)^{-1}\mathbf y$, $\sigma^2 = k_{**} - \mathbf k_*^T(K + \sigma_n^2)^{-1}\mathbf k_*$; expected improvement $(\mu - f^*)\Phi(z) + \sigma\phi(z)$.
- **Workflow** [43]: converge the reported quantity; record provenance; symmetric bias puts a resonance at $\varepsilon$ in the window at $V = 2\varepsilon$.

## Part VIII · Advanced quantum chemistry

- **Excited states** [44]: CIS singlet $A = \Delta\varepsilon + 2(ia|jb) - (ij|ab)$, triplet $\Delta\varepsilon - (ij|ab)$; TDHF $(A - B)^{1/2}(A + B)(A - B)^{1/2}Z = \omega^2Z$; $f = \frac23\omega|\langle0|\mathbf r|n\rangle|^2$, $\sum f = N$.
- **PES** [45]: Hessian $\to$ mass-weighted $\omega$ (1 a.u. = 219474.63 cm⁻¹); ZPE $= \frac12\sum\hbar\omega$; TS has one imaginary mode; Eyring $k = \frac{k_BT}{h}e^{-\Delta G^\ddagger/k_BT}$; Wigner $\kappa = 1 + \frac1{24}(\hbar|\omega^\ddagger|/k_BT)^2$.
- **Properties** [46]: $\mu = -\partial E/\partial F$, $\alpha = -\partial^2E/\partial F^2$; CPHF $\alpha = 4\mu^T(A + B)^{-1}\mu$; $\alpha(\omega) = \sum_n\frac{f_n}{\omega_n^2 - \omega^2}$; charged-molecule dipole depends on origin.
- **Relativity** [47]: Dirac $E_{n\kappa} = c^2[1 + (\frac{Z\alpha}{n - |\kappa| + \sqrt{\kappa^2 - Z^2\alpha^2}})^2]^{-1/2}$; mass-velocity + Darwin + SO $\propto Z^4\alpha^2/n^3$; X2C one-step decoupling; $s$, $p_{1/2}$ contract, $d$, $f$ expand.
- **Solvation and embedding** [48]: Born $\Delta G = -\frac{Q^2}{2a}(1 - \frac1\varepsilon)$; COSMO $q = -f A^{-1}V$, $f = \frac{\varepsilon - 1}{\varepsilon}$; DMET bath from SVD of $P_{env,imp}$ (at most $n_{imp}$ bath orbitals).
- **Semi-empirical** [49]: Hückel ring $\varepsilon_k = \alpha + 2\beta\cos\frac{2\pi k}{N}$, $4n + 2$ aromatic; Ohno $\gamma = U/\sqrt{1 + (UR/14.397)^2}$; SCC $H_{ii} = \varepsilon_i + U\Delta q_i$.
- **Symmetry** [50]: $n_i = \frac1h\sum_cg_c\chi^{(i)}(c)^*\chi(c)$; $\hat P^{(i)} = \frac{d_i}{h}\sum_R\chi^{(i)}(R)^*\hat R$; allowed if $\Gamma_a\otimes\Gamma_O\otimes\Gamma_b\ni A_1$.
- **Dynamics** [51]: velocity Verlet (symplectic, error $\propto\Delta t^2$); $d_{kl} = \frac{\langle k|\nabla H|l\rangle}{E_l - E_k}$; Landau–Zener $P = e^{-2\pi V_{12}^2/\hbar v\alpha}$; FSSH $g_{k\to l} = \max(0, -2\Delta t\,\mathrm{Re}(c_k^*c_l\dot R d_{kl})/|c_k|^2)$.
- **Large systems** [52]: Cholesky $V\approx L^TL$, error $\le\tau$; DF $(\mu\nu|\lambda\sigma)\approx\sum_PB^P_{\mu\nu}B^P_{\lambda\sigma}$; Boys $\max\sum_i|\langle i|\mathbf r|i\rangle|^2$; pairs $\propto R^{-6}$; CBS $E_X = E_{CBS} + AX^{-3}$.
