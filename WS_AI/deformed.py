#!/usr/bin/env python3
"""Axially deformed Woods-Saxon single-particle levels by coupled-channel finite differences.

  R(theta) = c R0 [1 + beta2 Y20 + beta4 Y40],  c from volume conservation.
  Good quantum numbers: Omega (= j_z) and parity.  For each (Omega, pi) block the
  wave function is  psi = sum_c u_c(r)/r |(l 1/2) j Omega>,  c = (l, j), l <= lmax.
  V(r, theta) = sum_lam V_lam(r) P_lam(cos theta)  (even lam, Gauss-Legendre in theta),
  <c|P_lam|c'> from Gaunt x Clebsch-Gordan.
  Radial grid x channels -> one real symmetric BANDED matrix (bandwidth = #channels):
  eigenvalues by eig_banded (band storage only), eigenvectors by sparse shift-invert.
"""
import argparse
from functools import lru_cache
import numpy as np
from scipy.linalg import eig_banded
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.special import eval_legendre, sph_harm_y
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan, gaunt
from ws import AMU, M_N, HBARC, woods_saxon, spin_orbit, coulomb, ls

ORB = "spdfghijklmno"


def channels(omega2, parity, lmax):
    """[(l, j)] with (-1)^l = parity, j >= Omega.  omega2 = 2*Omega (odd int)."""
    return [(l, j) for l in range(lmax + 1) if (-1) ** l == parity
            for j in (l - 0.5, l + 0.5) if j > 0 and 2 * j >= omega2]


@lru_cache(maxsize=None)
def p_lam(l, j, lp, jp, lam, omega2):
    """<(l 1/2) j Omega | P_lam(cos theta) | (l' 1/2) j' Omega>."""
    half, om = Rational(1, 2), Rational(omega2, 2)
    s = 0.0
    for ms in (half, -half):
        m = om - ms
        if abs(m) > l or abs(m) > lp:
            continue
        cg = clebsch_gordan(l, half, Rational(2 * j, 2), m, ms, om) * \
             clebsch_gordan(lp, half, Rational(2 * jp, 2), m, ms, om)
        if cg != 0:   # <l m|P_lam|l' m> = sqrt(4pi/(2lam+1)) (-1)^m Gaunt(l, lam, l'; -m, 0, m)
            s += float(cg * (-1) ** m * gaunt(l, lam, lp, -m, 0, m)) * np.sqrt(4 * np.pi / (2 * lam + 1))
    return s


def radius_theta(beta2, beta4, mu):
    """R(theta)/R0 with volume conservation, mu = cos(theta)."""
    shape = 1 + beta2 * np.real(sph_harm_y(2, 0, np.arccos(mu), 0)) \
              + beta4 * np.real(sph_harm_y(4, 0, np.arccos(mu), 0))
    x, w = np.polynomial.legendre.leggauss(64)
    s = 1 + beta2 * np.real(sph_harm_y(2, 0, np.arccos(x), 0)) \
          + beta4 * np.real(sph_harm_y(4, 0, np.arccos(x), 0))
    c = (2.0 / np.sum(w * s ** 3)) ** (1 / 3)
    return c * shape


def multipoles(V0, R0, a0, beta2, beta4, r, lammax):
    """V_lam(r) = (2lam+1)/2 int V(r, theta) P_lam dmu, lam = 0, 2, ..., lammax."""
    x, w = np.polynomial.legendre.leggauss(max(2 * lammax, 48))
    Rt = R0 * radius_theta(beta2, beta4, x)                      # (nq,)
    V = woods_saxon(r[:, None], V0, Rt[None, :], a0)            # (N, nq)
    return {lam: (2 * lam + 1) / 2 * V @ (w * eval_legendre(lam, x)) for lam in range(0, lammax + 1, 2)}


def banded_H(F, h, Vcc):
    """Upper band storage of -u''/F + V u for M coupled channels, index k = i*M + c (radial-major).
    Vcc[c][cp] (cp >= c): coupling potential arrays on the grid, diagonal includes centrifugal."""
    M, N = len(Vcc), len(Vcc[0][0])
    ab = np.zeros((M + 1, M * N))
    for c in range(M):
        for cp in range(c, M):
            v = Vcc[c][cp - c] + (2.0 / (F * h * h) if cp == c else 0.0)
            ab[M - (cp - c), np.arange(N) * M + cp] = v
        ab[0, np.arange(1, N) * M + c] = -1.0 / (F * h * h)     # kinetic coupling r_i <-> r_{i+1}
    return ab


def block_matrix(F, r, h, chans, omega2, Vlam, vdiag):
    """Deformed-WS couplings <c|sum V_lam P_lam|c'> + spherical terms vdiag[c]."""
    M = len(chans)
    Vcc = [[sum(p_lam(*chans[c], *chans[cp], lam, omega2) * Vl for lam, Vl in Vlam.items())
            + (vdiag[c] if cp == c else 0.0) for cp in range(c, M)] for c in range(M)]
    return banded_H(F, h, Vcc)


def band_to_sparse(ab):
    M = ab.shape[0] - 1
    n = ab.shape[1]
    offs = range(M + 1)
    up = [ab[M - o, o:] for o in offs]
    return diags(up + up[1:], list(offs) + [-o for o in offs[1:]], shape=(n, n), format="csc")


def solve_banded_H(F, h, ab, M, N, vecs=True):
    """All E < 0 eigenstates of a banded coupled-channel H. Returns (E, U[i, c, n]) with int sum u^2 = 1."""
    # Gershgorin bound on the potential part (kinetic part is positive semi-definite)
    pot_diag = ab[M] - 2.0 / (F * h * h)
    off = np.zeros(ab.shape[1])
    for o in range(1, M):            # offset M holds only the kinetic coupling (PSD, skipped)
        off[o:] += np.abs(ab[M - o, o:])
        off[:-o] += np.abs(ab[M - o, o:])
    vmin = np.min(pot_diag - off) - 1
    if vmin >= 0:
        return np.array([]), None
    E = eig_banded(ab, eigvals_only=True, select="v", select_range=(vmin, 0.0))
    if not vecs or len(E) == 0:
        return np.sort(E), None
    # shift-invert below the spectrum -> exactly the len(E) lowest states; sparse LU stays banded
    E2, U = eigsh(band_to_sparse(ab), k=len(E), sigma=vmin)
    order = np.argsort(E2)
    return E2[order], U[:, order].reshape(N, M, -1) / np.sqrt(h)


def solve_block(F, rmax, h, chans, omega2, pot, vecs=True):
    r = np.arange(1, int(round(rmax / h))) * h
    Vlam, vdiag = pot(r)
    E, U = solve_banded_H(F, h, block_matrix(F, r, h, chans, omega2, Vlam, vdiag), len(chans), len(r), vecs)
    return E, r, U


def deformed_levels(A, Z, nucleon_Z, beta2, beta4, V0, r0, a0, Vso=0.0, rso=1.1, aso=0.65,
                    rc=1.3, lmax=10, omega2_max=None, rmax=20.0, h=0.1):
    """All bound levels. Returns [(E, Omega2, parity, weights{(l,j): w})] sorted by E."""
    m_core = A * AMU                       # shortcut: core mass = A*amu, as in ws.py
    mu = m_core * M_N[nucleon_Z] / (m_core + M_N[nucleon_Z])
    F = 2 * mu / HBARC ** 2
    A3 = A ** (1 / 3)
    out = []
    for parity in (1, -1):
        for omega2 in range(1, (omega2_max or 2 * lmax + 1) + 1, 2):
            chans = channels(omega2, parity, lmax)
            if not chans:
                continue

            def pot(r):
                Vlam = multipoles(V0, r0 * A3, a0, beta2, beta4, r, 2 * lmax)
                # shortcut: spin-orbit and Coulomb kept spherical; deform them for precision Nilsson work
                vd = []
                for l, j in chans:
                    v = l * (l + 1) / (F * r * r)
                    if Vso and l > 0:
                        v = v + ls(l, j) * spin_orbit(r, Vso, rso * A3, aso)
                    if nucleon_Z:
                        v = v + coulomb(r, nucleon_Z * Z, rc * A3)
                    vd.append(v)
                return Vlam, vd

            Ec, _, _ = solve_block(F, rmax, h, chans, omega2, pot, vecs=False)
            Ef, r, U = solve_block(F, rmax, h / 2, chans, omega2, pot)
            n = min(len(Ec), len(Ef))
            for k in range(n):
                wts = np.sum(U[:, :, k] ** 2, axis=0) * (h / 2)
                out.append(((4 * Ef[k] - Ec[k]) / 3, omega2, parity, dict(zip(chans, wts))))
    return sorted(out, key=lambda x: x[0])


def label(omega2, parity, wts):
    (l, j), w = max(wts.items(), key=lambda kv: kv[1])
    return f"{omega2}/2{'+' if parity > 0 else '-'} [{ORB[l]}{int(2 * j)}/2 {w:4.0%}]"


def main():
    p = argparse.ArgumentParser(description="Deformed Woods-Saxon (axial) single-particle levels.")
    p.add_argument("--A", type=int, default=40)
    p.add_argument("--Z", type=int, default=20)
    p.add_argument("--proton", action="store_true")
    p.add_argument("--beta2", type=float, default=0.2)
    p.add_argument("--beta4", type=float, default=0.0)
    p.add_argument("--V0", type=float, default=-50.0)
    p.add_argument("--r0", type=float, default=1.25)
    p.add_argument("--a0", type=float, default=0.65)
    p.add_argument("--Vso", type=float, default=-6.0)
    p.add_argument("--rso", type=float, default=1.10)
    p.add_argument("--aso", type=float, default=0.65)
    p.add_argument("--rc", type=float, default=1.30)
    p.add_argument("--lmax", type=int, default=8)
    p.add_argument("--rmax", type=float, default=20.0)
    p.add_argument("--h", type=float, default=0.1)
    p.add_argument("--scan", type=float, nargs=3, metavar=("B0", "B1", "STEPS"),
                   help="Nilsson diagram: beta2 from B0 to B1 (plots, needs matplotlib)")
    a = p.parse_args()
    args = lambda b2: (a.A, a.Z, int(a.proton), b2, a.beta4, a.V0, a.r0, a.a0, a.Vso, a.rso,
                       a.aso, a.rc, a.lmax, None, a.rmax, a.h)

    if a.scan:
        import matplotlib.pyplot as plt
        betas = np.linspace(a.scan[0], a.scan[1], int(a.scan[2]))
        lines = {}   # (Omega2, parity, index in block) -> [(beta, E)]; same-symmetry levels never cross
        for b in betas:
            seen = {}
            for E, o2, par, _ in deformed_levels(*args(b)):
                k = seen[(o2, par)] = seen.get((o2, par), -1) + 1
                lines.setdefault((o2, par, k), []).append((b, E))
        for (o2, par, _), pts in lines.items():
            x, y = zip(*pts)
            plt.plot(x, y, "-" if par > 0 else "--", color=f"C{(o2 // 2) % 10}", lw=1)
        plt.xlabel("beta2"); plt.ylabel("E (MeV)"); plt.title("Nilsson diagram (deformed WS)")
        plt.grid(); plt.show()
        return

    print(f"{'proton' if a.proton else 'neutron'} + A={a.A} Z={a.Z}: beta2={a.beta2} beta4={a.beta4} "
          f"V0={a.V0} r0={a.r0} a0={a.a0} Vso={a.Vso} lmax={a.lmax}")
    print(f"{'E (MeV)':>10}  Omega^pi [main component]")
    for E, o2, par, w in deformed_levels(*args(a.beta2)):
        print(f"{E:10.4f}  {label(o2, par, w)}")


if __name__ == "__main__":
    main()
