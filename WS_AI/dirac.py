#!/usr/bin/env python3
"""Dirac equation in a Woods-Saxon scalar S(r) and vector V(r) potential (RMF-style).

  H = alpha.p + beta (M + S) + V,  psi = ( G/r Y_kappa,  i F/r Y_-kappa )
  G' = -kappa/r G + B F / hbarc,       B(r) = eps + 2M - V + S
  F' = +kappa/r F - (eps - V - S) G / hbarc
  kappa = -(l+1) for j = l+1/2,  +l for j = l-1/2.

No spin-orbit term is put in: it comes out of S - V.

Matrix method without the Dirac sea: eliminating F gives, exactly,
  hbarc^2  D^T (1/B) D G + (V + S) G = eps G,   D = d/dr + kappa/r,
which is symmetric. On a staggered grid D is bidiagonal, so H is tridiagonal, as in ws.py.
B depends on eps, so it is iterated as a fixed point (B ~ 2M, converges in a few steps).
"""
import argparse
import numpy as np
from scipy.linalg import eigh_tridiagonal
from ws import HBARC, woods_saxon, coulomb, solve as ws_solve

M_NUC = 938.918   # average nucleon mass (MeV); RMF convention, no recoil correction
ORB = "spdfghijk"


def kappa_of(l, j):
    return -(l + 1) if j > l else l


def solve_fd(VpS, VmS, M, kappa, n, rmax, h, tol=1e-12):
    """State n (n nodes in G) of the given kappa. VpS = V+S, VmS = V-S (callables). Returns (eps, r, G, F)."""
    r = np.arange(1, int(round(rmax / h))) * h              # G_1..G_{N-1}; G_0 = G_N = 0
    rm = (np.arange(len(r) + 1) + 0.5) * h                   # midpoints r_{1/2}..r_{N-1/2}
    vps, vmm = VpS(r), VmS(rm)
    # (D G)_{i+1/2} = (G_{i+1} - G_i)/h + kappa/r_{i+1/2} (G_{i+1} + G_i)/2
    a = -1 / h + kappa / (2 * rm)    # coefficient of G_i   (left end of the midpoint)
    b = 1 / h + kappa / (2 * rm)     # coefficient of G_{i+1}
    eps = 0.0
    for _ in range(50):
        w = HBARC ** 2 / (eps + 2 * M - vmm)                  # hbarc^2 / B at midpoints
        if np.any(w <= 0):
            raise ValueError("B <= 0: potential too deep for this treatment")
        d = w[:-1] * b[:-1] ** 2 + w[1:] * a[1:] ** 2 + vps     # (D^T W D)_ii + V+S
        e = w[1:-1] * a[1:-1] * b[1:-1]
        E, U = eigh_tridiagonal(d, e, select="i", select_range=(n, n))
        if abs(E[0] - eps) < tol:
            break
        eps = E[0]
    if eps >= 0:
        return None
    G = U[:, 0]
    DG = np.concatenate([[b[0] * G[0]], a[1:-1] * G[:-1] + b[1:-1] * G[1:], [a[-1] * G[-1]]])
    Fm = HBARC * DG / (eps + 2 * M - vmm)                     # F at midpoints
    norm = h * (G @ G + Fm @ Fm)
    s = np.sign(G[np.argmax(np.abs(G))]) / np.sqrt(norm)
    return eps, r, G * s, 0.5 * (Fm[:-1] + Fm[1:]) * s


def solve(VpS, VmS, M, kappa, n, rmax=30.0, h=0.05):
    """Richardson-extrapolated eps; wave functions on the h/2 grid."""
    c = solve_fd(VpS, VmS, M, kappa, n, rmax, h)
    f = solve_fd(VpS, VmS, M, kappa, n, rmax, h / 2)
    if c is None or f is None:
        return None
    return ((4 * f[0] - c[0]) / 3,) + f[1:]


def ws_dirac(A, Z, nucleon_Z, S0, V0, r0, a0, rc=1.3):
    """(V+S, V-S) callables for Woods-Saxon S and V of equal geometry (+ Coulomb in V for protons)."""
    R = r0 * A ** (1 / 3)
    vc = (lambda r: coulomb(r, Z, rc * A ** (1 / 3))) if nucleon_Z else (lambda r: 0.0)
    return (lambda r: woods_saxon(r, V0 + S0, R, a0) + vc(r),
            lambda r: woods_saxon(r, V0 - S0, R, a0) + vc(r))


def main():
    p = argparse.ArgumentParser(description="Dirac Woods-Saxon single-particle levels (spin-orbit emerges).")
    p.add_argument("--A", type=int, default=40)
    p.add_argument("--Z", type=int, default=20)
    p.add_argument("--proton", action="store_true")
    p.add_argument("--S0", type=float, default=-400.0, help="scalar depth (MeV)")
    p.add_argument("--V0", type=float, default=350.0, help="vector depth (MeV)")
    p.add_argument("--r0", type=float, default=1.25)
    p.add_argument("--a0", type=float, default=0.65)
    p.add_argument("--rc", type=float, default=1.3)
    p.add_argument("--lmax", type=int, default=4)
    p.add_argument("--rmax", type=float, default=30.0)
    p.add_argument("--h", type=float, default=0.05)
    a = p.parse_args()

    VpS, VmS = ws_dirac(a.A, a.Z, int(a.proton), a.S0, a.V0, a.r0, a.a0, a.rc)
    # Schrodinger comparison: same central depth V+S, no spin-orbit, mass M
    F = 2 * M_NUC / HBARC ** 2
    levels = []
    for l in range(a.lmax + 1):
        Es, *_ = ws_solve(lambda r, l=l: VpS(r) + l * (l + 1) / (F * r * r), F, a.rmax, a.h)
        for j in ([l + 0.5] if l == 0 else [l - 0.5, l + 0.5]):
            for n in range(20):
                s = solve(VpS, VmS, M_NUC, kappa_of(l, j), n, a.rmax, a.h)
                if s is None:
                    break
                eps, r, G, Fs = s
                pF = (r[1] - r[0]) * Fs @ Fs
                levels.append((eps, f"{n}{ORB[l]}{int(2 * j)}/2", kappa_of(l, j), pF,
                               Es[n] if n < len(Es) else np.nan))
    levels.sort()
    print(f"{'proton' if a.proton else 'neutron'} + A={a.A} Z={a.Z}: S0={a.S0} V0={a.V0} "
          f"(V+S={a.S0 + a.V0:g}, V-S={a.V0 - a.S0:g}) r0={a.r0} a0={a.a0}, no spin-orbit term input")
    print(f"{'state':>7} {'kappa':>5} {'E_Dirac':>10} {'E_Schr(V+S)':>12} {'small comp.':>11}")
    for eps, name, k, pF, es in levels:
        print(f"{name:>7} {k:5d} {eps:10.4f} {es:12.4f} {100 * pF:10.3f}%")


if __name__ == "__main__":
    main()
