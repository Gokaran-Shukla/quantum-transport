"""qt — the course library for Quantum Transport Mastery.

Small, readable implementations of the methods taught in the course. Everything uses NumPy only (SciPy is optional and
imported lazily), so it runs in the browser (Pyodide) and on any computer.  Units: energies in units of the hopping t
(or eV where stated), e = hbar = k_B = 1 unless stated; conductance in units of the conductance quantum G0 = 2e^2/h
when spin degeneracy is included.

Sections
  1. Constants and distributions            fermi, bose, dfermi
  2. Tight-binding models                   chain, ssh, graphene_ribbon, square_lattice, bands_1d, bloch_h
  3. Green's functions and self-energies    green, lead_self_energy_1d, surface_green, lead_self_energy, decimation
  4. Coherent transport                     caroli, transmission_1d, transmission_device, rgf_transmission, ldos, dos
  5. Landauer-Buttiker and noise            landauer_current, conductance, onsager, multiterminal, fano_factor
  6. Single-level and resonant models       breit_wigner, single_level_current
  7. Disorder and topology                  anderson_chain, localization_length, chern_number, haldane
  8. Second quantisation and exact diag     fock_ops, hubbard_hamiltonian, ground_state, lanczos
  9. Density functional theory (1D)         ks1d, lda_exchange_1d, hartree_1d
 10. Quantum chemistry                      sto3g_h2, rhf, mp2, fci_h2
 11. Strong correlation                     master_equation_dot, anderson_atomic, ipt_bethe, gutzwiller_z
 12. Monte Carlo                            metropolis, blocking, vmc_harmonic, dmc_harmonic, ising_mc
 13. Tensor networks                        mps_from_state, entanglement_entropy
"""
from __future__ import annotations

import numpy as np

# ======================================================================================== 1. constants and distributions
E_CHARGE = 1.602176634e-19       # C
H_PLANCK = 6.62607015e-34        # J s
HBAR = H_PLANCK / (2 * np.pi)
K_B = 1.380649e-23               # J/K
G0 = 2 * E_CHARGE ** 2 / H_PLANCK  # conductance quantum 2e^2/h in siemens (7.748e-5 S)
R_K = H_PLANCK / E_CHARGE ** 2     # von Klitzing constant h/e^2 (25812.8 ohm)
KB_EV = 8.617333262e-5           # Boltzmann constant in eV/K


def fermi(E, mu=0.0, kT=0.025):
    """Fermi-Dirac occupation f(E) = 1/(exp((E-mu)/kT)+1); kT = 0 gives a step (1/2 at E = mu)."""
    E = np.asarray(E, dtype=float)
    if kT == 0:
        return np.where(E < mu, 1.0, np.where(E > mu, 0.0, 0.5))
    x = np.clip((E - mu) / kT, -700, 700)
    return 1.0 / (np.exp(x) + 1.0)


def dfermi(E, mu=0.0, kT=0.025):
    """-df/dE, the thermal broadening function (integrates to 1, width ~ 3.5 kT)."""
    f = fermi(E, mu, kT)
    return f * (1 - f) / kT


def bose(E, kT=0.025):
    """Bose-Einstein occupation 1/(exp(E/kT)-1)."""
    E = np.asarray(E, dtype=float)
    return 1.0 / np.expm1(np.clip(E / kT, 1e-12, 700))


# ======================================================================================== 2. tight-binding models
def chain(N, eps=0.0, t=1.0, periodic=False):
    """Hamiltonian of an N-site chain with on-site energies eps (scalar or array) and hopping -t."""
    eps = np.broadcast_to(np.asarray(eps, dtype=float), (N,))
    H = np.diag(eps).astype(complex)
    for i in range(N - 1):
        H[i, i + 1] = H[i + 1, i] = -t
    if periodic and N > 2:
        H[0, N - 1] = H[N - 1, 0] = -t
    return H


def ssh(N_cells, v=1.0, w=0.5, periodic=False):
    """Su-Schrieffer-Heeger chain: intracell hopping v, intercell w (2 N_cells sites). Topological when w > v."""
    n = 2 * N_cells
    H = np.zeros((n, n), dtype=complex)
    for c in range(N_cells):
        H[2 * c, 2 * c + 1] = H[2 * c + 1, 2 * c] = -v
        if c < N_cells - 1:
            H[2 * c + 1, 2 * c + 2] = H[2 * c + 2, 2 * c + 1] = -w
    if periodic:
        H[n - 1, 0] = H[0, n - 1] = -w
    return H


def bands_1d(H0, H1, k):
    """Bands of a 1D crystal H(k) = H0 + H1 e^{ik} + H1^dag e^{-ik}; returns array (len(k), n_orbitals)."""
    H0, H1 = np.atleast_2d(H0).astype(complex), np.atleast_2d(H1).astype(complex)
    return np.array([np.linalg.eigvalsh(H0 + H1 * np.exp(1j * kk) + H1.conj().T * np.exp(-1j * kk)) for kk in np.atleast_1d(k)])


def bloch_h(hoppings, k):
    """Bloch Hamiltonian H(k) = sum_R h(R) e^{i k.R} from a dict {R tuple: matrix}. Include both R and -R."""
    k = np.asarray(k, dtype=float)
    Hk = None
    for R, h in hoppings.items():
        term = np.asarray(h, dtype=complex) * np.exp(1j * np.dot(k, np.asarray(R, dtype=float)))
        Hk = term if Hk is None else Hk + term
    return Hk


def graphene_ribbon(W, kind="zigzag", t=1.0):
    """Unit-cell blocks (H0, H1) of a graphene nanoribbon of width W (zigzag chains or armchair dimer lines).

    H(k) = H0 + H1 e^{ik} + h.c.  Zigzag ribbons have flat edge bands at E = 0; armchair ribbons are metallic
    when W = 3p + 2."""
    if kind == "zigzag":
        n = 2 * W                       # two atoms (A, B) per zigzag chain
        H0 = np.zeros((n, n)); H1 = np.zeros((n, n))
        for j in range(W):
            a, b = 2 * j, 2 * j + 1
            H0[a, b] = H0[b, a] = -t            # vertical A-B bond inside the chain
            if j < W - 1:
                H0[b, a + 2] = H0[a + 2, b] = -t  # B of chain j to A of chain j+1
            H1[a, b] = -t                         # A(cell) to B(next cell)  -> zigzag along x
        return H0, H1
    if kind == "armchair":
        # cell = two vertical dimer lines of W sites each (sites 0..W-1 and W..2W-1);
        # bonds along each line, alternating horizontal bonds inside the cell and to the next cell
        n = 2 * W
        H0 = np.zeros((n, n)); H1 = np.zeros((n, n))
        for j in range(W - 1):
            H0[j, j + 1] = H0[j + 1, j] = -t
            H0[W + j, W + j + 1] = H0[W + j + 1, W + j] = -t
        for j in range(W):
            if j % 2 == 0:
                H0[j, W + j] = H0[W + j, j] = -t     # bond inside the cell
            else:
                H1[W + j, j] = -t                    # bond from line 2 to line 1 of the next cell
        return H0, H1
    raise ValueError("kind must be 'zigzag' or 'armchair'")


def square_lattice(Nx, Ny, t=1.0, eps=0.0, phi=0.0):
    """Nx x Ny square-lattice Hamiltonian (site index x*Ny + y) with an optional flux phi per plaquette (Landau gauge)."""
    n = Nx * Ny
    eps = np.broadcast_to(np.asarray(eps, dtype=float), (n,))
    H = np.diag(eps).astype(complex)
    idx = lambda x, y: x * Ny + y
    for x in range(Nx):
        for y in range(Ny):
            if x + 1 < Nx:
                H[idx(x + 1, y), idx(x, y)] = -t
                H[idx(x, y), idx(x + 1, y)] = -t
            if y + 1 < Ny:
                ph = np.exp(2j * np.pi * phi * x)
                H[idx(x, y + 1), idx(x, y)] = -t * ph
                H[idx(x, y), idx(x, y + 1)] = -t * np.conj(ph)
    return H


# ======================================================================================== 3. Green's functions
def green(H, E, eta=1e-6, sigma=None):
    """Retarded Green's function G(E) = [(E + i eta) I - H - Sigma]^{-1}."""
    H = np.atleast_2d(H)
    A = (E + 1j * eta) * np.eye(H.shape[0]) - H
    if sigma is not None:
        A = A - sigma
    return np.linalg.inv(A)


def surface_g_1d(E, eps=0.0, t=1.0, eta=1e-12):
    """Analytic surface Green's function of a semi-infinite chain: g = (z - sqrt(z^2 - 4t^2)) / (2 t^2), z = E - eps.

    The branch is chosen so that Im g <= 0 (retarded) and |g| < 1/t outside the band."""
    z = np.asarray(E, dtype=complex) + 1j * eta - eps
    s = np.sqrt(z * z - 4 * t * t)
    g1 = (z - s) / (2 * t * t)
    g2 = (z + s) / (2 * t * t)
    return np.where(np.imag(g1) <= 0, np.where(np.abs(np.imag(g1)) > 1e-14, g1, np.where(np.abs(g1) <= np.abs(g2), g1, g2)), g2)


def lead_self_energy_1d(E, N, eps_lead=0.0, t=1.0, tc=None, side="left"):
    """N x N self-energy of a semi-infinite 1D lead attached to site 0 (left) or N-1 (right) with coupling tc."""
    tc = t if tc is None else tc
    S = np.zeros((N, N), dtype=complex)
    s = tc * tc * surface_g_1d(E, eps_lead, t)
    S[0 if side == "left" else N - 1, 0 if side == "left" else N - 1] = s
    return S


def decimation(H00, H01, E, eta=1e-8, tol=1e-12, maxit=200):
    """Lopez Sancho-Rubio decimation: surface Green's function of a semi-infinite lead with principal-layer blocks.

    The lead is ... H00 -H01- H00 -H01- H00 (surface), extending to the right of the surface. Returns g_s."""
    H00 = np.atleast_2d(H00).astype(complex)
    H01 = np.atleast_2d(H01).astype(complex)
    n = H00.shape[0]
    # The first step inverts (E - H00); if E sits on an eigenvalue of H00 the doubling loses precision. Nudge E slightly.
    if np.allclose(H00, H00.conj().T) and np.min(np.abs(np.linalg.eigvalsh(H00) - E)) < 1e-6:
        E = E + 1e-6
    z = (E + 1j * eta) * np.eye(n)
    a, b = H01.copy(), H01.conj().T.copy()
    es, e = H00.copy(), H00.copy()
    for _ in range(maxit):
        g = np.linalg.inv(z - e)
        agb, bga = a @ g @ b, b @ g @ a
        es = es + agb
        e = e + agb + bga
        a, b = a @ g @ a, b @ g @ b
        if np.abs(a).max() < tol and np.abs(b).max() < tol:
            break
    return np.linalg.inv(z - es)


def lead_self_energy(H00, H01, Hc, E, eta=1e-8):
    """Self-energy Sigma = Hc^dag g_s Hc of a lead (blocks H00, H01) coupled to the device by Hc (lead x device)."""
    gs = decimation(H00, H01, E, eta)
    Hc = np.atleast_2d(Hc).astype(complex)
    return Hc.conj().T @ gs @ Hc


def broadening(sigma):
    """Gamma = i (Sigma - Sigma^dag)."""
    return 1j * (sigma - sigma.conj().T)


# ======================================================================================== 4. coherent transport
def caroli(H, E, sigL, sigR, eta=1e-10):
    """Caroli formula T(E) = Tr[Gamma_L G Gamma_R G^dag]."""
    G = green(H, E, eta, sigL + sigR)
    gL, gR = broadening(sigL), broadening(sigR)
    return float(np.real(np.trace(gL @ G @ gR @ G.conj().T)))


def transmission_1d(E, eps, t=1.0, tc=None, eps_lead=0.0):
    """Transmission through a 1D device with on-site energies eps between two ideal 1D leads (hopping t)."""
    eps = np.atleast_1d(np.asarray(eps, dtype=float))
    N = len(eps)
    H = chain(N, eps, t)
    out = []
    for e in np.atleast_1d(E):
        sL = lead_self_energy_1d(e, N, eps_lead, t, tc, "left")
        sR = lead_self_energy_1d(e, N, eps_lead, t, tc, "right")
        out.append(caroli(H, e, sL, sR))
    out = np.array(out)
    return out if np.ndim(E) else float(out[0])


def transmission_device(H, sigmaL, sigmaR, E):
    """T(E) for a device H with callables sigmaL(E), sigmaR(E) returning device-sized self-energies."""
    return np.array([caroli(H, e, sigmaL(e), sigmaR(e)) for e in np.atleast_1d(E)])


def rgf_transmission(blocks, couplings, sigL, sigR, E, eta=1e-10):
    """Recursive Green's function transmission for a block-tridiagonal device.

    blocks[i]: on-site block of slice i; couplings[i]: coupling from slice i to i+1; sigL (first slice), sigR (last)
    are self-energy blocks at energy E. Cost O(n_slices * m^3) instead of O((n m)^3)."""
    n = len(blocks)
    I = [np.eye(b.shape[0]) for b in blocks]
    z = E + 1j * eta
    # left-connected Green's functions
    gl = [None] * n
    A = z * I[0] - blocks[0] - sigL
    if n == 1:
        A = A - sigR
    gl[0] = np.linalg.inv(A)
    G1n = gl[0]
    for i in range(1, n):
        V = couplings[i - 1]
        A = z * I[i] - blocks[i] - V.conj().T @ gl[i - 1] @ V
        if i == n - 1:
            A = A - sigR
        gl[i] = np.linalg.inv(A)
        G1n = G1n @ V @ gl[i]
    gL, gR = broadening(sigL), broadening(sigR)
    return float(np.real(np.trace(gL @ G1n @ gR @ G1n.conj().T)))


def ldos(H, E, eta=0.05, sigma=None):
    """Local density of states -Im G_ii(E)/pi for each site."""
    G = green(H, E, eta, sigma)
    return -np.imag(np.diag(G)) / np.pi


def dos(eigs, E, eta=0.05):
    """Lorentzian-broadened density of states from a list of eigenvalues."""
    eigs = np.asarray(eigs).ravel()
    E = np.atleast_1d(E)
    return (eta / np.pi / ((E[:, None] - eigs[None, :]) ** 2 + eta * eta)).sum(axis=1)


# ======================================================================================== 5. Landauer-Buttiker, noise, thermoelectrics
def landauer_current(T_of_E, V, kT=0.025, mu=0.0, Emin=None, Emax=None, n=2001, symmetric=True):
    """Current I = int T(E) [f_L - f_R] dE in units of (2e/h) x energy (multiply by 2e/h for amperes).

    Bias V shifts mu_L = mu + V/2, mu_R = mu - V/2 (symmetric) or mu_L = mu + V, mu_R = mu."""
    muL, muR = (mu + V / 2, mu - V / 2) if symmetric else (mu + V, mu)
    lo = min(muL, muR) - 12 * max(kT, 1e-3) if Emin is None else Emin
    hi = max(muL, muR) + 12 * max(kT, 1e-3) if Emax is None else Emax
    E = np.linspace(lo, hi, n)
    T = np.asarray(T_of_E(E), dtype=float) if callable(T_of_E) else np.asarray(T_of_E, dtype=float)
    return float(np.trapezoid(T * (fermi(E, muL, kT) - fermi(E, muR, kT)), E)) if hasattr(np, "trapezoid") else \
        float(np.trapz(T * (fermi(E, muL, kT) - fermi(E, muR, kT)), E))


def _trapz(y, x):
    return np.trapezoid(y, x) if hasattr(np, "trapezoid") else np.trapz(y, x)


def conductance(T_of_E, mu=0.0, kT=0.025, n=2001):
    """Linear-response conductance G/G0 = int T(E) (-df/dE) dE."""
    E = np.linspace(mu - 15 * kT, mu + 15 * kT, n)
    return float(_trapz(np.asarray(T_of_E(E)) * dfermi(E, mu, kT), E))


def onsager(T_of_E, mu=0.0, kT=0.025, n=4001):
    """Thermoelectric coefficients from T(E) (e = h = k_B = 1, spin included as in G0).

    Returns dict with G (units of G0), S (Seebeck, units of k_B/e), kappa_e (electronic heat conductance, units of
    G0 k_B^2 T / e^2 ... dimensionless form), ZT_el (electronic figure of merit without phonons)."""
    E = np.linspace(mu - 20 * kT, mu + 20 * kT, n)
    T = np.asarray(T_of_E(E), dtype=float)
    w = dfermi(E, mu, kT)
    L0 = _trapz(T * w, E)
    L1 = _trapz(T * w * (E - mu), E)
    L2 = _trapz(T * w * (E - mu) ** 2, E)
    G = L0
    S = -L1 / (kT * L0)                 # in units of k_B/e (sign: electrons)
    kap = (L2 - L1 ** 2 / L0) / kT      # in units of G0 * (k_B/e)^2 * T ... (dimensionless with e=k_B=1)
    ZT = S ** 2 * G * kT / kap if kap > 0 else np.inf
    return {"G": G, "S": S, "kappa_e": kap, "ZT_el": ZT, "L0": L0, "L1": L1, "L2": L2}


def multiterminal(Tmat, mu):
    """Landauer-Buttiker currents I_p = sum_q T_pq (mu_p - mu_q) for a transmission matrix T_pq (p != q)."""
    Tmat = np.asarray(Tmat, dtype=float)
    mu = np.asarray(mu, dtype=float)
    I = np.zeros(len(mu))
    for p in range(len(mu)):
        for q in range(len(mu)):
            if p != q:
                I[p] += Tmat[p, q] * mu[p] - Tmat[q, p] * mu[q]
    return I


def fano_factor(transmissions):
    """Shot-noise Fano factor F = sum T(1-T) / sum T over transmission eigenvalues (zero temperature)."""
    T = np.asarray(transmissions, dtype=float)
    return float(np.sum(T * (1 - T)) / np.sum(T))


def transmission_eigenvalues(H, E, sigL, sigR, eta=1e-10):
    """Eigenvalues of t^dag t = Gamma_L^{1/2} G Gamma_R G^dag Gamma_L^{1/2} (the transmission channels)."""
    G = green(H, E, eta, sigL + sigR)
    gL, gR = broadening(sigL), broadening(sigR)
    M = gL @ G @ gR @ G.conj().T
    ev = np.linalg.eigvals(M)
    ev = np.sort(np.real(ev))[::-1]
    return ev[ev > 1e-10]


# ======================================================================================== 6. single-level models
def breit_wigner(E, eps0=0.0, gL=0.1, gR=0.1):
    """Single-level transmission T(E) = gL gR / ((E-eps0)^2 + ((gL+gR)/2)^2)."""
    E = np.asarray(E, dtype=float)
    return gL * gR / ((E - eps0) ** 2 + ((gL + gR) / 2) ** 2)


def single_level_current(V, eps0=0.0, gL=0.1, gR=0.1, kT=0.025, eta_div=0.5):
    """Current through one level (units of e/h x energy, spin included as 2e/h) with mu_L,R = +-V/2, level not shifted."""
    return landauer_current(lambda E: breit_wigner(E, eps0, gL, gR), V, kT, Emin=-5 + min(eps0, -abs(V)), Emax=5 + max(eps0, abs(V)), n=8001)


# ======================================================================================== 7. disorder and topology
def anderson_chain(N, W, t=1.0, seed=None):
    """On-site energies of an Anderson-disordered chain, uniform in [-W/2, W/2]."""
    rng = np.random.default_rng(seed)
    return rng.uniform(-W / 2, W / 2, N)


def localization_length(E, W, N=400, samples=50, t=1.0, seed=0):
    """Localisation length from <ln T> = -2 N / xi for a disordered 1D chain (transfer-free Caroli evaluation)."""
    rng = np.random.default_rng(seed)
    lnT = []
    for _ in range(samples):
        eps = rng.uniform(-W / 2, W / 2, N)
        lnT.append(np.log(transmission_1d(E, eps, t) + 1e-300))
    return -2 * N / np.mean(lnT)


def haldane(k, t1=1.0, t2=0.1, phi=np.pi / 2, M=0.0):
    """Haldane-model Bloch Hamiltonian (2x2) at k = (kx, ky) on the honeycomb lattice with unit bond length."""
    a = [np.array([1.0, 0.0]), np.array([-0.5, np.sqrt(3) / 2]), np.array([-0.5, -np.sqrt(3) / 2])]
    b = [a[1] - a[2], a[2] - a[0], a[0] - a[1]]
    k = np.asarray(k, dtype=float)
    d0 = 2 * t2 * np.cos(phi) * sum(np.cos(k @ bi) for bi in b)
    dx = t1 * sum(np.cos(k @ ai) for ai in a)
    dy = t1 * sum(np.sin(k @ ai) for ai in a)
    dz = M - 2 * t2 * np.sin(phi) * sum(np.sin(k @ bi) for bi in b)
    return np.array([[d0 + dz, dx - 1j * dy], [dx + 1j * dy, d0 - dz]])


def chern_number(Hk, b1, b2, n_occ=1, N=30):
    """Chern number of the lowest n_occ bands by the Fukui-Hatsugai-Suzuki lattice method.

    Hk(k) returns the Bloch Hamiltonian; b1, b2 are reciprocal lattice vectors."""
    b1, b2 = np.asarray(b1, float), np.asarray(b2, float)
    U = np.empty((N, N), dtype=object)
    for i in range(N):
        for j in range(N):
            k = i / N * b1 + j / N * b2
            w, v = np.linalg.eigh(Hk(k))
            U[i, j] = v[:, :n_occ]
    def link(A, B):
        d = np.linalg.det(A.conj().T @ B)
        return d / abs(d)
    F = 0.0
    for i in range(N):
        for j in range(N):
            ip, jp = (i + 1) % N, (j + 1) % N
            F += np.angle(link(U[i, j], U[ip, j]) * link(U[ip, j], U[ip, jp]) * link(U[ip, jp], U[i, jp]) * link(U[i, jp], U[i, j]))
    return int(round(F / (2 * np.pi)))


def winding_number_ssh(v, w, N=400):
    """Winding number of h(k) = v + w e^{ik} around the origin (1 if w > v, 0 if w < v)."""
    k = np.linspace(0, 2 * np.pi, N + 1)
    h = v + w * np.exp(1j * k)
    return int(round(np.sum(np.diff(np.unwrap(np.angle(h)))) / (2 * np.pi)))


# ======================================================================================== 8. second quantisation and exact diagonalisation
def fock_ops(n_modes):
    """Fermionic annihilation operators c_j (Jordan-Wigner, dense 2^n matrices), j = 0..n_modes-1."""
    a = np.array([[0, 1], [0, 0]], dtype=float)      # |0> = occupied? No: basis (|0>, |1>) = (empty, filled); a|1> = |0>
    Z = np.diag([1.0, -1.0])
    I = np.eye(2)
    ops = []
    for j in range(n_modes):
        m = np.array([[1.0]])
        for k in range(n_modes):
            m = np.kron(m, Z if k < j else a if k == j else I)
        ops.append(m)
    return ops


def hubbard_hamiltonian(L, t=1.0, U=4.0, mu=None, periodic=True):
    """Fock-space Hubbard Hamiltonian on an L-site ring (modes ordered site-up, site-down). Returns (H, ops, N_op).

    mu = U/2 (default) gives particle-hole symmetry at half filling."""
    mu = U / 2 if mu is None else mu
    c = fock_ops(2 * L)
    up = lambda i: c[2 * i]
    dn = lambda i: c[2 * i + 1]
    dim = 2 ** (2 * L)
    H = np.zeros((dim, dim))
    bonds = [(i, i + 1) for i in range(L - 1)] + ([(L - 1, 0)] if periodic and L > 2 else [])
    for i, j in bonds:
        for s in (up, dn):
            H += -t * (s(i).T @ s(j) + s(j).T @ s(i))
    Nop = np.zeros((dim, dim))
    for i in range(L):
        nu, nd = up(i).T @ up(i), dn(i).T @ dn(i)
        H += U * nu @ nd - mu * (nu + nd)
        Nop += nu + nd
    return H, c, Nop


def ground_state(H, sector_op=None, value=None):
    """Lowest eigenpair of H, optionally restricted to the subspace where diagonal sector_op == value."""
    if sector_op is not None:
        d = np.real(np.diag(sector_op))
        idx = np.where(np.abs(d - value) < 1e-9)[0]
        w, v = np.linalg.eigh(H[np.ix_(idx, idx)])
        psi = np.zeros(H.shape[0], dtype=v.dtype)
        psi[idx] = v[:, 0]
        return w[0], psi
    w, v = np.linalg.eigh(H)
    return w[0], v[:, 0]


def ed_sector(h, U, n_up, n_dn, eps=None, k=1):
    """Exact diagonalisation of a Hubbard-type model in one (N_up, N_dn) sector, using bit-string determinants.

    H = sum_{ij,s} h_ij c+_is c_js + sum_i U_i n_iu n_id (+ sum_i eps_i n_i). h: L x L hopping matrix (real symmetric),
    U: scalar or length-L array. Returns the k lowest eigenvalues (and the sector dimension).
    Fast enough for L <= 12 or so; the sector dimension is C(L, n_up) C(L, n_dn)."""
    from itertools import combinations
    h = np.asarray(np.real(h), dtype=float)
    L = h.shape[0]
    Uv = np.full(L, float(U)) if np.isscalar(U) else np.asarray(U, dtype=float)
    ev = np.zeros(L) if eps is None else np.asarray(eps, dtype=float)
    def states(n):
        return [sum(1 << i for i in c) for c in combinations(range(L), n)]
    su, sd = states(n_up), states(n_dn)
    iu = {s: i for i, s in enumerate(su)}
    idn = {s: i for i, s in enumerate(sd)}
    def hops(st, index):
        out = []                                  # (j_index, amplitude) for the one-spin hopping part
        for i in range(L):
            for j in range(L):
                if i == j or h[i, j] == 0 or not (st >> j) & 1 or (st >> i) & 1:
                    continue
                s2 = st & ~(1 << j)               # annihilate j
                sign = (-1) ** bin(st & ((1 << j) - 1)).count("1")
                sign *= (-1) ** bin(s2 & ((1 << i) - 1)).count("1")
                out.append((index[s2 | (1 << i)], sign * h[i, j]))
        return out
    hu = [hops(s, iu) for s in su]
    hd = [hops(s, idn) for s in sd]
    nu_, nd_ = len(su), len(sd)
    dim = nu_ * nd_
    H = np.zeros((dim, dim))
    occ = lambda st: np.array([(st >> i) & 1 for i in range(L)], dtype=float)
    ou = [occ(s) for s in su]
    od = [occ(s) for s in sd]
    for a in range(nu_):
        for b in range(nd_):
            r = a * nd_ + b
            H[r, r] = np.sum(Uv * ou[a] * od[b]) + np.sum(h.diagonal() * (ou[a] + od[b])) + np.sum(ev * (ou[a] + od[b]))
            for a2, amp in hu[a]:
                H[a2 * nd_ + b, r] += amp
            for b2, amp in hd[b]:
                # moving a down electron past all up electrons gives no extra sign when ordering is (all up) then (all down)
                H[a * nd_ + b2, r] += amp
    w = np.linalg.eigvalsh(H)
    return (w[0] if k == 1 else w[:k]), dim


def hubbard_spinorbital(L, U, t=1.0, periodic=True):
    """Hubbard ring in the spin-orbital basis of its Hartree-Fock (= tight-binding) orbitals.

    Spin orbital p = 2k + s (k: spatial MO in ascending energy, s = 0 up, 1 down). Returns (h, g, C):
    h[p, q] one-electron MO integrals, g[p, q, r, s] = <pq||rs> antisymmetrised physicists' integrals for on-site U,
    C the spatial MO coefficients. At half filling the occupied spin orbitals are 0 .. L-1."""
    hs = np.zeros((L, L))
    for i in range(L - 1 + (1 if periodic and L > 2 else 0)):
        hs[i, (i + 1) % L] = hs[(i + 1) % L, i] = -t
    _, C = np.linalg.eigh(hs)
    n = 2 * L
    sp, k = np.arange(n) % 2, np.arange(n) // 2
    hmo = C.T @ hs @ C
    h = hmo[np.ix_(k, k)] * (sp[:, None] == sp[None, :])
    chem = U * np.einsum("ip,iq,ir,is->pqrs", C, C, C, C)          # (pq|rs) over spatial MOs
    chem = chem[np.ix_(k, k, k, k)]                                 # spin-orbital labels, spin not yet imposed
    phys = np.einsum("prqs->pqrs", chem) * (sp[:, None, None, None] == sp[None, None, :, None]) * (sp[None, :, None, None] == sp[None, None, None, :])
    return h, phys - phys.transpose(0, 1, 3, 2), C


def sto3g_hydrogens(coords, zeta=1.24):
    """STO-3G integrals for any number of hydrogen atoms at the given positions (bohr), shape (n, 3) or (n,) on a line.

    Returns S, Hcore, eri (chemists' notation, AO basis) and the nuclear repulsion energy."""
    X = np.asarray(coords, dtype=float)
    if X.ndim == 1:
        X = np.c_[X, np.zeros(len(X)), np.zeros(len(X))]
    n = len(X)
    a = _STO3G_A * zeta ** 2
    d = _STO3G_D * (2 * a / np.pi) ** 0.75
    S = np.zeros((n, n)); T = np.zeros((n, n)); V = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            for p in range(3):
                for q in range(3):
                    g = a[p] + a[q]; ab2 = np.sum((X[i] - X[j]) ** 2); K = np.exp(-a[p] * a[q] / g * ab2)
                    P = (a[p] * X[i] + a[q] * X[j]) / g; s = (np.pi / g) ** 1.5 * K; dd = d[p] * d[q]
                    S[i, j] += dd * s
                    T[i, j] += dd * a[p] * a[q] / g * (3 - 2 * a[p] * a[q] / g * ab2) * s
                    for C in X:
                        V[i, j] += dd * (-2 * np.pi / g * K * _boys0(g * np.sum((P - C) ** 2)))
    # primitive-pair data for the two-electron integrals
    pairs = {}
    for i in range(n):
        for j in range(n):
            lst = []
            for p in range(3):
                for q in range(3):
                    g = a[p] + a[q]
                    lst.append((g, (a[p] * X[i] + a[q] * X[j]) / g, d[p] * d[q] * np.exp(-a[p] * a[q] / g * np.sum((X[i] - X[j]) ** 2))))
            pairs[i, j] = lst
    eri = np.zeros((n, n, n, n))
    for i in range(n):
        for j in range(i + 1):
            for k in range(n):
                for l in range(k + 1):
                    if i * (i + 1) // 2 + j < k * (k + 1) // 2 + l:
                        continue
                    tot = 0.0
                    for g1, P, c1 in pairs[i, j]:
                        for g2, Q, c2 in pairs[k, l]:
                            tot += c1 * c2 * 2 * np.pi ** 2.5 / (g1 * g2 * np.sqrt(g1 + g2)) * _boys0(g1 * g2 / (g1 + g2) * np.sum((P - Q) ** 2))
                    for (p, q, r, s_) in ((i, j, k, l), (j, i, k, l), (i, j, l, k), (j, i, l, k), (k, l, i, j), (l, k, i, j), (k, l, j, i), (l, k, j, i)):
                        eri[p, q, r, s_] = tot
    Enuc = sum(1.0 / np.linalg.norm(X[i] - X[j]) for i in range(n) for j in range(i))
    return S, T + V, eri, Enuc


STO3G_ZETA = {1: 1.24, 2: 2.0925}


def sto3g_molecule(coords, Z, zeta=None):
    """STO-3G integrals for molecules made of H and He atoms (one 1s function per atom).

    coords: (n, 3) array in bohr (or (n,) along x); Z: nuclear charges (1 or 2); zeta: optional Slater exponents.
    Returns dict(S, H, eri, Enuc, dip) with dip = (x, y, z) dipole integrals <mu|r|nu> (origin at 0)."""
    X = np.asarray(coords, dtype=float)
    if X.ndim == 1:
        X = np.c_[X, np.zeros(len(X)), np.zeros(len(X))]
    Z = np.asarray(Z, dtype=float)
    n = len(X)
    zt = [STO3G_ZETA[int(z)] for z in Z] if zeta is None else list(zeta)
    al = [_STO3G_A * zz ** 2 for zz in zt]
    dc = [_STO3G_D * (2 * a / np.pi) ** 0.75 for a in al]
    S = np.zeros((n, n)); T = np.zeros((n, n)); V = np.zeros((n, n)); D = np.zeros((3, n, n))
    for i in range(n):
        for j in range(n):
            for p in range(3):
                for q in range(3):
                    a, b = al[i][p], al[j][q]; g = a + b
                    ab2 = np.sum((X[i] - X[j]) ** 2); K = np.exp(-a * b / g * ab2)
                    P = (a * X[i] + b * X[j]) / g; s = (np.pi / g) ** 1.5 * K; dd = dc[i][p] * dc[j][q]
                    S[i, j] += dd * s
                    D[:, i, j] += dd * s * P
                    T[i, j] += dd * a * b / g * (3 - 2 * a * b / g * ab2) * s
                    for C, zc in zip(X, Z):
                        V[i, j] += dd * (-2 * np.pi / g * zc * K * _boys0(g * np.sum((P - C) ** 2)))
    pairs = {}
    for i in range(n):
        for j in range(n):
            lst = []
            for p in range(3):
                for q in range(3):
                    a, b = al[i][p], al[j][q]; g = a + b
                    lst.append((g, (a * X[i] + b * X[j]) / g, dc[i][p] * dc[j][q] * np.exp(-a * b / g * np.sum((X[i] - X[j]) ** 2))))
            pairs[i, j] = lst
    eri = np.zeros((n, n, n, n))
    for i in range(n):
        for j in range(i + 1):
            for k in range(n):
                for l in range(k + 1):
                    if i * (i + 1) // 2 + j < k * (k + 1) // 2 + l:
                        continue
                    tot = 0.0
                    for g1, P, c1 in pairs[i, j]:
                        for g2, Q, c2 in pairs[k, l]:
                            tot += c1 * c2 * 2 * np.pi ** 2.5 / (g1 * g2 * np.sqrt(g1 + g2)) * _boys0(g1 * g2 / (g1 + g2) * np.sum((P - Q) ** 2))
                    for (p, q, r, s_) in ((i, j, k, l), (j, i, k, l), (i, j, l, k), (j, i, l, k), (k, l, i, j), (l, k, i, j), (k, l, j, i), (l, k, j, i)):
                        eri[p, q, r, s_] = tot
    Enuc = sum(Z[i] * Z[j] / np.linalg.norm(X[i] - X[j]) for i in range(n) for j in range(i))
    return {"S": S, "H": T + V, "eri": eri, "Enuc": float(Enuc), "dip": D, "coords": X, "Z": Z}


def fci(h, eri, n_up, n_dn, nroots=1):
    """Determinant full CI for a spin-free Hamiltonian H = sum h_pq E_pq + 1/2 sum (pq|rs) (E_pq E_rs - delta_qr E_ps).

    h (n x n) and eri (chemists' notation) in an orthonormal orbital basis. Returns (energies, vectors, dets), where
    dets is a list of (alpha bit string, beta bit string). Practical up to about 10 orbitals."""
    from itertools import combinations
    n = len(h)
    sa = [sum(1 << i for i in c) for c in combinations(range(n), n_up)]
    sb = [sum(1 << i for i in c) for c in combinations(range(n), n_dn)]
    dets = [(x, y) for x in sa for y in sb]
    index = {dd: i for i, dd in enumerate(dets)}
    def apply(op_list, det):
        """apply a product of (orbital, spin, create?) operators (rightmost first) to a determinant; return (sign, det) or None"""
        a_, b_ = det; sign = 1
        for orb, spin, cr in reversed(op_list):
            pos = orb + (0 if spin == 0 else n)
            full = a_ | (b_ << n)
            occ = (full >> pos) & 1
            if cr == occ:
                return None
            sign *= (-1) ** bin(full & ((1 << pos) - 1)).count("1")
            full ^= (1 << pos)
            a_, b_ = full & ((1 << n) - 1), full >> n
        return sign, (a_, b_)
    dim = len(dets)
    H = np.zeros((dim, dim))
    for c, det in enumerate(dets):
        for p in range(n):
            for q in range(n):
                if abs(h[p, q]) > 1e-14:
                    for sg in (0, 1):
                        r = apply([(p, sg, 1), (q, sg, 0)], det)
                        if r: H[index[r[1]], c] += r[0] * h[p, q]
        for p in range(n):
            for q in range(n):
                for r_ in range(n):
                    for s_ in range(n):
                        v = eri[p, q, r_, s_]
                        if abs(v) < 1e-14:
                            continue
                        for sg in (0, 1):
                            for tg in (0, 1):
                                res = apply([(p, sg, 1), (r_, tg, 1), (s_, tg, 0), (q, sg, 0)], det)
                                if res: H[index[res[1]], c] += 0.5 * res[0] * v
    w, U = np.linalg.eigh(H)
    return w[:nroots], U[:, :nroots], dets


def fci_rdm1(vec, dets, n):
    """Spin-summed one-particle density matrix gamma_pq = <a+_p a_q> from an FCI vector (see fci)."""
    index = {dd: i for i, dd in enumerate(dets)}
    g = np.zeros((n, n))
    for c, (a_, b_) in enumerate(dets):
        if abs(vec[c]) < 1e-14:
            continue
        for sg, st in ((0, a_), (1, b_)):
            for q in range(n):
                if not (st >> q) & 1:
                    continue
                s1 = (-1) ** bin(st & ((1 << q) - 1)).count("1"); st2 = st ^ (1 << q)
                for p in range(n):
                    if (st2 >> p) & 1:
                        continue
                    s2 = (-1) ** bin(st2 & ((1 << p) - 1)).count("1"); st3 = st2 | (1 << p)
                    new = (st3, b_) if sg == 0 else (a_, st3)
                    # the sign from the alpha string when acting on beta is (-1)^(N_alpha) twice: cancels
                    g[p, q] += vec[index[new]] * vec[c] * s1 * s2
    return g


def lanczos(H, v0=None, m=60, seed=0):
    """Lanczos ground-state energy with m Krylov vectors (full reorthogonalisation). H: matrix or matvec callable."""
    mv = H if callable(H) else (lambda x: H @ x)
    n = (v0.size if v0 is not None else H.shape[0])
    rng = np.random.default_rng(seed)
    v = rng.standard_normal(n) if v0 is None else np.asarray(v0, dtype=float).copy()
    v /= np.linalg.norm(v)
    V = [v]
    a, b = [], []
    for j in range(min(m, n)):
        w = mv(V[-1])
        aj = float(np.dot(V[-1], w))
        a.append(aj)
        w = w - aj * V[-1] - (b[-1] * V[-2] if b else 0)
        for u in V:                       # reorthogonalise
            w = w - np.dot(u, w) * u
        bj = np.linalg.norm(w)
        if bj < 1e-12 or j == min(m, n) - 1:
            break
        b.append(bj)
        V.append(w / bj)
    T = np.diag(a) + np.diag(b[:len(a) - 1], 1) + np.diag(b[:len(a) - 1], -1)
    return float(np.linalg.eigvalsh(T)[0])


# ======================================================================================== 9. density functional theory in 1D
def lda_exchange_1d(n, b=1.0):
    """A simple local exchange functional for the soft-Coulomb 1D model: energy per particle e_x(n) = -A n with
    A = 1/(2b), so E_x = int n e_x dx and v_x = dE_x/dn = -2 A n. (A teaching functional, not the exact 1D LDA.)"""
    A = 0.5 / b
    ex = -A * n
    vx = -2 * A * n
    return ex, vx


def hartree_1d(n, x, b=1.0):
    """Hartree potential with the soft-Coulomb interaction 1/sqrt((x-x')^2 + b^2)."""
    dx = x[1] - x[0]
    K = 1.0 / np.sqrt((x[:, None] - x[None, :]) ** 2 + b * b)
    return K @ n * dx


def ks1d(vext, x, N_el, b=1.0, mix=0.3, tol=1e-8, maxit=500, xc=True, verbose=False):
    """Self-consistent Kohn-Sham (spin-unpolarised, N_el even) on a 1D grid with soft-Coulomb Hartree and the local
    exchange functional above. Returns dict(E, n, eps, phi, iterations)."""
    dx = x[1] - x[0]
    M = len(x)
    T = (np.diag(np.full(M, 1.0)) - 0.5 * np.diag(np.ones(M - 1), 1) - 0.5 * np.diag(np.ones(M - 1), -1)) / dx ** 2
    n = np.full(M, N_el / (M * dx))
    nocc = N_el // 2
    for it in range(maxit):
        vh = hartree_1d(n, x, b)
        ex, vx = lda_exchange_1d(n, b) if xc else (0 * n, 0 * n)
        H = T + np.diag(vext + vh + vx)
        eps, phi = np.linalg.eigh(H)
        phi = phi / np.sqrt(dx)
        n_new = 2 * np.sum(np.abs(phi[:, :nocc]) ** 2, axis=1)
        err = np.sqrt(np.sum((n_new - n) ** 2) * dx)
        n = (1 - mix) * n + mix * n_new
        if verbose:
            print(it, err)
        if err < tol:
            break
    vh = hartree_1d(n, x, b)
    ex, vx = lda_exchange_1d(n, b) if xc else (0 * n, 0 * n)
    Ekin = 2 * sum(eps[:nocc]) - np.sum((vext + vh + vx) * n) * dx
    E = Ekin + np.sum(vext * n) * dx + 0.5 * np.sum(vh * n) * dx + np.sum(ex * n) * dx
    return {"E": float(E), "n": n, "eps": eps, "phi": phi, "iterations": it + 1}


# ======================================================================================== 10. quantum chemistry: H2 in STO-3G
_STO3G_D = np.array([0.444635, 0.535328, 0.154329])
_STO3G_A = np.array([0.109818, 0.405771, 2.227660])     # zeta = 1 exponents


def _boys0(t):
    """Boys function F0(t) = (1/2) sqrt(pi/t) erf(sqrt t), F0(0) = 1."""
    from math import erf, sqrt, pi
    t = float(t)
    return 1.0 - t / 3.0 if t < 1e-8 else 0.5 * sqrt(pi / t) * erf(sqrt(t))


def sto3g_integrals(R, zeta=(1.24, 1.24), Z=(1.0, 1.0)):
    """One- and two-electron integrals of a two-centre STO-3G minimal basis (H2 for zeta = 1.24) at distance R (bohr).

    Returns S, Hcore (2x2) and the two-electron tensor eri[p,q,r,s] = (pq|rs) in chemists' notation, plus E_nuc."""
    centres = np.array([[0.0, 0, 0], [R, 0, 0]])
    prims = []
    for c, zt in zip(centres, zeta):
        a = _STO3G_A * zt ** 2
        d = _STO3G_D * (2 * a / np.pi) ** 0.75
        prims.append((a, d, c))
    n = 2
    S = np.zeros((n, n)); Tm = np.zeros((n, n)); Vm = np.zeros((n, n)); eri = np.zeros((n, n, n, n))
    for i in range(n):
        for j in range(n):
            ai, di, A = prims[i]; aj, dj, B = prims[j]
            for p in range(3):
                for q in range(3):
                    a, b = ai[p], aj[q]
                    g, ab2 = a + b, np.sum((A - B) ** 2)
                    K = np.exp(-a * b / g * ab2)
                    Pc = (a * A + b * B) / g
                    s = (np.pi / g) ** 1.5 * K
                    dd = di[p] * dj[q]
                    S[i, j] += dd * s
                    Tm[i, j] += dd * a * b / g * (3 - 2 * a * b / g * ab2) * s
                    for C, Zc in zip(centres, Z):
                        Vm[i, j] += dd * (-2 * np.pi / g * Zc * K * _boys0(g * np.sum((Pc - C) ** 2)))
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    ai, di, A = prims[i]; aj, dj, B = prims[j]; ak, dk, C = prims[k]; al, dl, D = prims[l]
                    tot = 0.0
                    for p in range(3):
                        for q in range(3):
                            for r in range(3):
                                for s_ in range(3):
                                    a, b, c, d = ai[p], aj[q], ak[r], al[s_]
                                    g1, g2 = a + b, c + d
                                    P = (a * A + b * B) / g1
                                    Q = (c * C + d * D) / g2
                                    val = (2 * np.pi ** 2.5 / (g1 * g2 * np.sqrt(g1 + g2))
                                           * np.exp(-a * b / g1 * np.sum((A - B) ** 2) - c * d / g2 * np.sum((C - D) ** 2))
                                           * _boys0(g1 * g2 / (g1 + g2) * np.sum((P - Q) ** 2)))
                                    tot += di[p] * dj[q] * dk[r] * dl[s_] * val
                    eri[i, j, k, l] = tot
    Enuc = Z[0] * Z[1] / R
    return S, Tm + Vm, eri, Enuc


def rhf(S, Hcore, eri, n_el, maxit=300, tol=1e-10, diis=8):
    """Restricted Hartree-Fock (Roothaan-Hall) with symmetric orthogonalisation and DIIS on the commutator FPS - SPF.

    Returns dict(E_el, eps, C, P, F, iterations, converged). E_el is consistent with the returned density."""
    s, U = np.linalg.eigh(S)
    X = U @ np.diag(s ** -0.5) @ U.T
    nocc = n_el // 2
    eps, Cp = np.linalg.eigh(X.T @ Hcore @ X)
    C = X @ Cp
    P = 2 * C[:, :nocc] @ C[:, :nocc].T
    Fs, Es = [], []
    E_old, conv = 0.0, False
    for it in range(maxit):
        J = np.einsum("pqrs,rs->pq", eri, P)
        K = np.einsum("prqs,rs->pq", eri, P)
        F = Hcore + J - 0.5 * K
        E = 0.5 * np.sum(P * (Hcore + F))
        err = X.T @ (F @ P @ S - S @ P @ F) @ X
        if abs(E - E_old) < tol and np.max(abs(err)) < 1e-7:
            conv = True
            break
        E_old = E
        Fs.append(F); Es.append(err); Fs, Es = Fs[-diis:], Es[-diis:]
        if diis and len(Fs) > 1:
            m = len(Fs)
            B = -np.ones((m + 1, m + 1)); B[m, m] = 0
            for i in range(m):
                for j in range(m):
                    B[i, j] = np.sum(Es[i] * Es[j])
            rhs = np.zeros(m + 1); rhs[m] = -1
            c = np.linalg.lstsq(B, rhs, rcond=None)[0][:m]
            Fd = sum(ci * Fi for ci, Fi in zip(c, Fs))
        else:
            Fd = F
        eps, Cp = np.linalg.eigh(X.T @ Fd @ X)
        C = X @ Cp
        P = 2 * C[:, :nocc] @ C[:, :nocc].T
    eps, Cp = np.linalg.eigh(X.T @ F @ X)
    C = X @ Cp
    return {"E_el": float(E), "eps": eps, "C": C, "P": P, "F": F, "iterations": it + 1, "converged": conv}


def mo_eri(eri, C):
    """Transform (pq|rs) to the molecular-orbital basis."""
    return np.einsum("pi,qj,rk,sl,pqrs->ijkl", C, C, C, C, eri, optimize=True)


def mp2(eri_mo, eps, n_occ):
    """Closed-shell MP2 correlation energy from MO integrals (ia|jb)."""
    E = 0.0
    nmo = len(eps)
    for i in range(n_occ):
        for j in range(n_occ):
            for a in range(n_occ, nmo):
                for b in range(n_occ, nmo):
                    iajb, ibja = eri_mo[i, a, j, b], eri_mo[i, b, j, a]
                    E += iajb * (2 * iajb - ibja) / (eps[i] + eps[j] - eps[a] - eps[b])
    return float(E)


def fci_h2(Hcore_mo, eri_mo):
    """Full CI for 2 electrons in 2 spatial orbitals (singlet sector): basis |1 1bar|, |2 2bar| and the open-shell singlet.

    Returns the lowest electronic energy (exact within the basis)."""
    h, g = Hcore_mo, eri_mo
    E11 = 2 * h[0, 0] + g[0, 0, 0, 0]
    E22 = 2 * h[1, 1] + g[1, 1, 1, 1]
    K12 = g[0, 1, 0, 1]
    # open-shell singlet (1/sqrt2)(|1 2bar| + |2 1bar|)
    Eos = h[0, 0] + h[1, 1] + g[0, 0, 1, 1] + K12
    c1os = np.sqrt(2) * (h[0, 1] + g[0, 0, 0, 1])
    c2os = np.sqrt(2) * (h[0, 1] + g[1, 1, 1, 0])
    M = np.array([[E11, K12, c1os], [K12, E22, c2os], [c1os, c2os, Eos]])
    return float(np.linalg.eigvalsh(M)[0])


# ======================================================================================== 11. strong correlation
def anderson_atomic(eps_d, U, mu=0.0, kT=0.025):
    """Atomic limit of the Anderson impurity: occupation probabilities of |0>, |up>, |dn>, |updn> and <n>."""
    E = np.array([0.0, eps_d - mu, eps_d - mu, 2 * (eps_d - mu) + U])
    w = np.exp(-(E - E.min()) / kT)
    p = w / w.sum()
    return p, float(p[1] + p[2] + 2 * p[3])


def master_equation_dot(V, eps_d, U, gL=0.01, gR=0.01, kT=0.025, Vg=0.0, alpha=0.5):
    """Sequential-tunnelling current through an interacting level (states 0, up, dn, 2) from rate equations.

    mu_L = +V/2, mu_R = -V/2; the level is eps_d - alpha_g*Vg. Returns current in units of e/hbar x energy (gamma units)."""
    e1 = eps_d - Vg
    fL = lambda E: fermi(E, V / 2, kT)
    fR = lambda E: fermi(E, -V / 2, kT)
    # addition energies: 0->1: e1 ; 1->2: e1 + U
    a1, a2 = e1, e1 + U
    G = np.zeros((4, 4))   # G[j,i] rate i->j ; states 0, up, dn, 2
    for s in (1, 2):
        G[s, 0] = gL * fL(a1) + gR * fR(a1)
        G[0, s] = gL * (1 - fL(a1)) + gR * (1 - fR(a1))
        G[3, s] = gL * fL(a2) + gR * fR(a2)
        G[s, 3] = gL * (1 - fL(a2)) + gR * (1 - fR(a2))
    M = G - np.diag(G.sum(axis=0))
    A = np.vstack([M, np.ones(4)])
    b = np.zeros(5); b[-1] = 1
    P = np.linalg.lstsq(A, b, rcond=None)[0]
    # current from the left lead into the dot
    IL = 0.0
    for s in (1, 2):
        IL += gL * fL(a1) * P[0] - gL * (1 - fL(a1)) * P[s]
        IL += gL * fL(a2) * P[s] - gL * (1 - fL(a2)) * P[3]
    return float(IL), P


def bethe_dos(E, D=1.0):
    """Semicircular density of states of the infinite-coordination Bethe lattice (half-bandwidth D)."""
    E = np.asarray(E, dtype=float)
    return np.where(np.abs(E) < D, 2 / (np.pi * D * D) * np.sqrt(np.clip(D * D - E * E, 0, None)), 0.0)


def matsubara_to_tau(Giw, wn, beta, tau):
    """G(tau) = (2/beta) sum_{n>=0} Re[e^{-i wn tau} (G(iwn) - 1/(iwn))] - 1/2, for 0 < tau < beta (fermions, 1/iw tail)."""
    return (2 / beta) * np.real(np.exp(-1j * np.outer(tau, wn)) @ (Giw - 1 / (1j * wn))) - 0.5


def ipt_bethe(U, beta=50.0, D=1.0, n_iw=512, mix=0.5, maxit=2000, tol=1e-9, G_init=None):
    """Half-filled single-band DMFT on the Bethe lattice (half-bandwidth D) with the IPT impurity solver.

    Self-consistency G0^{-1} = iwn - (D/2)^2 G; second-order self-energy Sigma(tau) = U^2 G0(tau)^3.
    Returns dict(iw, G, Sigma, Z, iterations); Z = 1/(1 - Im Sigma(iw0)/w0). Pass G_init to follow a branch."""
    wn = (2 * np.arange(n_iw) + 1) * np.pi / beta
    tau = np.linspace(0, beta, 4 * n_iw + 1)
    Eph = np.exp(-1j * np.outer(tau, wn))
    G = 2 * (1j * wn - 1j * np.sqrt(wn ** 2 + D ** 2)) / D ** 2 if G_init is None else np.asarray(G_init).copy()
    for it in range(maxit):
        G0 = 1 / (1j * wn - (D * D / 4) * G)
        g0t = (2 / beta) * np.real(Eph @ (G0 - 1 / (1j * wn))) - 0.5
        Sig = _trapz_axis0((U * U * g0t ** 3)[:, None] * np.conj(Eph), tau)
        Sig = 1j * Sig.imag                      # particle-hole symmetry: Re Sigma(iw) = 0 at half filling.
        # (Without this, the O(dtau) real part produced by the quadrature acts as a spurious chemical potential
        #  and drives the metallic solution into the insulator.)
        Gnew = 1j * (1 / (1 / G0 - Sig)).imag
        err = np.max(np.abs(Gnew - G))
        G = mix * Gnew + (1 - mix) * G
        if err < tol:
            break
    Z = 1 / (1 - np.imag(Sig[0]) / wn[0])
    return {"iw": wn, "G": G, "Sigma": Sig, "Z": float(Z), "iterations": it + 1}


def _trapz_axis0(y, x):
    return np.trapezoid(y, x, axis=0) if hasattr(np, "trapezoid") else np.trapz(y, x, axis=0)


def gutzwiller_z(U, Uc=None, D=1.0):
    """Brinkman-Rice quasiparticle weight Z = 1 - (U/Uc)^2 of the half-filled Gutzwiller approximation (Uc = 8|e0|).

    For the semicircular DOS |e0| = 4D/(3 pi) per spin x 2 spins -> Uc = 32 D / (3 pi)."""
    Uc = 32 * D / (3 * np.pi) if Uc is None else Uc
    return np.clip(1 - (np.asarray(U, dtype=float) / Uc) ** 2, 0, 1)


# ======================================================================================== 12. Monte Carlo
def metropolis(logp, x0, step, n, seed=0):
    """Random-walk Metropolis sampler for a log-density logp(x). Returns (samples, acceptance rate)."""
    rng = np.random.default_rng(seed)
    x = np.atleast_1d(np.asarray(x0, dtype=float)).copy()
    lp = logp(x)
    out = np.empty((n, x.size))
    acc = 0
    for i in range(n):
        y = x + step * rng.standard_normal(x.size)
        ly = logp(y)
        if np.log(rng.random()) < ly - lp:
            x, lp = y, ly
            acc += 1
        out[i] = x
    return out, acc / n


def blocking(data, min_blocks=16):
    """Flyvbjerg-Petersen blocking: returns list of (block size, standard error) as the data are binned in pairs."""
    x = np.asarray(data, dtype=float).copy()
    res, size = [], 1
    while len(x) >= min_blocks:
        res.append((size, float(np.std(x, ddof=1) / np.sqrt(len(x)))))
        if len(x) % 2:
            x = x[:-1]
        x = 0.5 * (x[0::2] + x[1::2])
        size *= 2
    return res


def autocorrelation_time(data, cmax=None):
    """Integrated autocorrelation time tau_int = 1/2 + sum_t rho(t) with automatic windowing (Sokal, c = 6)."""
    x = np.asarray(data, dtype=float) - np.mean(data)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    tau = 0.5
    for t in range(1, n):
        tau += acf[t]
        if t >= 6 * tau:
            break
    return float(tau)


def vmc_harmonic(alpha, n=20000, step=1.0, seed=0):
    """VMC for the 1D harmonic oscillator H = -1/2 d^2 + x^2/2 with trial psi = exp(-alpha x^2).

    Returns (mean local energy, standard error, acceptance). Exact ground state: alpha = 1/2, E = 1/2, zero variance."""
    logp = lambda x: -2 * alpha * float(x[0] ** 2)
    xs, acc = metropolis(logp, [0.0], step, n, seed)
    x = xs[n // 10:, 0]
    EL = alpha + x ** 2 * (0.5 - 2 * alpha ** 2)
    err = blocking(EL)[-1][1] if len(EL) > 64 else np.std(EL) / np.sqrt(len(EL))
    return float(np.mean(EL)), float(err), acc


def dmc_harmonic(n_walkers=500, dt=0.01, n_steps=2000, seed=0, alpha=None):
    """Diffusion Monte Carlo for the 1D harmonic oscillator H = -1/2 d^2 + x^2/2 (exact E0 = 1/2).

    alpha=None: plain DMC (diffusion + branching on V). alpha given: importance sampling with psi_T = exp(-alpha x^2),
    drift -2 alpha x and branching on the local energy. Returns (E_T time series, mixed-estimator energies, walkers)."""
    rng = np.random.default_rng(seed)
    x = rng.standard_normal(n_walkers) * 0.7
    ET, hist, mixed = 0.5, [], []
    for s in range(n_steps):
        if alpha is None:
            x = x + np.sqrt(dt) * rng.standard_normal(x.size)
            EL = 0.5 * x * x
        else:
            x = x - 2 * alpha * x * dt + np.sqrt(dt) * rng.standard_normal(x.size)
            EL = alpha + x * x * (0.5 - 2 * alpha * alpha)
        w = np.exp(-dt * (EL - ET))
        mixed.append(float(np.sum(w * EL) / np.sum(w)))
        m = (w + rng.random(x.size)).astype(int)
        x = np.repeat(x, m)
        ET = float(np.mean(mixed[-50:])) - 0.5 * np.log(max(len(x), 1) / n_walkers)   # population control
        hist.append(ET)
    return np.array(hist), np.array(mixed), x


def ising_mc(L, T, n_sweeps=2000, seed=0, J=1.0):
    """Metropolis simulation of the 2D Ising model on an L x L torus. Returns (energies per spin, |m| per spin)."""
    rng = np.random.default_rng(seed)
    s = rng.choice([-1, 1], size=(L, L))
    beta = 1.0 / T
    E_hist, M_hist = [], []
    acc_table = {dE: np.exp(-beta * dE) for dE in (4 * J, 8 * J)}
    for sweep in range(n_sweeps):
        for _ in range(L * L):
            i, j = rng.integers(L), rng.integers(L)
            nb = s[(i + 1) % L, j] + s[(i - 1) % L, j] + s[i, (j + 1) % L] + s[i, (j - 1) % L]
            dE = 2 * J * s[i, j] * nb
            if dE <= 0 or rng.random() < acc_table.get(dE, np.exp(-beta * dE)):
                s[i, j] = -s[i, j]
        E = -J * np.sum(s * (np.roll(s, 1, 0) + np.roll(s, 1, 1)))
        E_hist.append(E / (L * L))
        M_hist.append(abs(s.sum()) / (L * L))
    return np.array(E_hist), np.array(M_hist)


# ======================================================================================== 13. tensor networks
def mps_from_state(psi, n_sites, d=2, chi=None):
    """Exact (or chi-truncated) MPS of a state vector by successive SVDs. Returns list of tensors A[s] (Dl, d, Dr)."""
    psi = np.asarray(psi, dtype=complex).reshape([d] * n_sites)
    tensors = []
    rest = psi.reshape(1, -1)
    Dl = 1
    for i in range(n_sites - 1):
        rest = rest.reshape(Dl * d, -1)
        U, S, Vh = np.linalg.svd(rest, full_matrices=False)
        keep = len(S) if chi is None else min(chi, len(S))
        U, S, Vh = U[:, :keep], S[:keep], Vh[:keep]
        tensors.append(U.reshape(Dl, d, keep))
        rest = np.diag(S) @ Vh
        Dl = keep
    tensors.append(rest.reshape(Dl, d, 1))
    return tensors


def mps_to_state(tensors):
    psi = tensors[0]
    for A in tensors[1:]:
        psi = np.tensordot(psi, A, axes=([-1], [0]))
    return psi.reshape(-1)


def entanglement_entropy(psi, n_left, n_sites, d=2):
    """Von Neumann entanglement entropy (natural log) of the first n_left sites."""
    M = np.asarray(psi).reshape(d ** n_left, d ** (n_sites - n_left))
    s = np.linalg.svd(M, compute_uv=False)
    p = s ** 2
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))
