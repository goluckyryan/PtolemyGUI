#!/usr/bin/env python3
"""Woods-Saxon bound and scattering states of a nucleon by finite differences. See PLAN.md."""
import argparse
import mpmath
import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_banded

HBARC = 197.326979   # MeV fm
AMU = 931.494        # MeV
M_N = {0: 939.56539, 1: 938.27209}   # neutron, proton (by charge)
E2 = 1.43996         # e^2, MeV fm


def woods_saxon(r, V, R, a):
    return V / (1.0 + np.exp((r - R) / a))


def spin_orbit(r, V, R, a):
    """Vso * 4 * (-1/r) df/dr; multiply by <l.s>. Same form as Raphael/solveSE.py."""
    e = np.exp(-np.abs((r - R) / a))   # e/(1+e)^2 is even in the exponent; no overflow
    return 4.0 * V * e / (a * (1.0 + e) ** 2) / r


def coulomb(r, Z, Rc):
    return np.where(r > Rc, Z * E2 / r, Z * E2 / (2 * Rc) * (3 - (r / Rc) ** 2))


def ls(l, j):
    return (j * (j + 1) - l * (l + 1) - 0.75) / 2.0


def solve_fd(veff, F, rmax, h):
    """All E<0 eigenstates of -u''/F + veff(r) u = E u. Returns (E, r, u[:, n])."""
    r = np.arange(1, int(round(rmax / h))) * h
    v = veff(r)
    d = 2.0 / (F * h * h) + v
    e = np.full(len(r) - 1, -1.0 / (F * h * h))
    if v.min() >= 0:   # no well -> no bound state
        return np.array([]), r, np.zeros((len(r), 0))
    E, u = eigh_tridiagonal(d, e, select="v", select_range=(v.min() - 1.0, 0.0))
    return E, r, u / np.sqrt(h)          # int u^2 dr = 1


def solve(veff, F, rmax=30.0, h=0.05):
    """Richardson-extrapolated energies (O(h^4)); wave functions on the h/2 grid."""
    E1, _, _ = solve_fd(veff, F, rmax, h)
    E2_, r, u = solve_fd(veff, F, rmax, h / 2)
    n = min(len(E1), len(E2_))
    E = (4 * E2_[:n] - E1[:n]) / 3
    return E, r, u[:, :n]


def make_veff(A, Z, nucleon_Z, l, j, V0, r0, a0, Vso=0.0, rso=1.1, aso=0.65, rc=1.3):
    """Returns (F = 2mu/hbar^2, veff(r), Z1*Z2) for a nucleon (nucleon_Z = 0 n, 1 p) on core (A, Z)."""
    # shortcut: core mass = A*amu (no binding/excess), ~0.1% in mu; use real mass table if needed
    m_core = A * AMU
    mu = m_core * M_N[nucleon_Z] / (m_core + M_N[nucleon_Z])
    F = 2 * mu / HBARC ** 2
    A3 = A ** (1 / 3)

    def veff(r):
        v = woods_saxon(r, V0, r0 * A3, a0) + l * (l + 1) / (F * r * r)
        if Vso and l > 0:
            v = v + ls(l, j) * spin_orbit(r, Vso, rso * A3, aso)
        if nucleon_Z:
            v = v + coulomb(r, nucleon_Z * Z, rc * A3)
        return v

    return F, veff, nucleon_Z * Z


def ws_states(A, Z, nucleon_Z, l, j, V0, r0, a0, Vso=0.0, rso=1.1, aso=0.65, rc=1.3,
              rmax=30.0, h=0.05):
    """Bound states for fixed l, j: (E[n], r, u[:, n])."""
    F, veff, _ = make_veff(A, Z, nucleon_Z, l, j, V0, r0, a0, Vso, rso, aso, rc)
    return solve(veff, F, rmax, h)


def scatter(veff, F, E, l, ZZ, rmax=30.0, h=0.02):
    """Scattering state at CM energy E > 0. Numerov FD with u(0) = 0, u(rmax) = 1 (sets the
    scale only), then matched to Coulomb F_l, G_l at rmax-5 and rmax-2.5 fm, which must lie
    outside the nuclear potential. Returns (delta_deg, S, r, u), u -> F cos(d) + G sin(d)."""
    N = int(round(rmax / h))
    r = np.arange(1, N + 1) * h
    q = F * (E - veff(r))                      # u'' = -q u
    w = 1 + h * h * q / 12                     # Numerov: w u_{i-1} - 2(1 - 5h^2 q/12) u_i + w u_{i+1} = 0
    n = N - 1                                  # unknowns u_1..u_{N-1}; u_N = 1
    ab = np.zeros((3, n), dtype=np.result_type(q, float))
    ab[0, 1:] = w[1:n]
    ab[1] = -2 * (1 - 5 * h * h * q[:n] / 12)
    ab[2, :-1] = w[:n - 1]
    b = np.zeros(n, dtype=ab.dtype)
    b[-1] = -w[n]
    u = np.append(solve_banded((1, 1), ab, b), 1.0)

    k = np.sqrt(F * E)
    eta = ZZ * E2 * F / (2 * k)
    i1, i2 = int(round((rmax - 5) / h)) - 1, int(round((rmax - 2.5) / h)) - 1
    Fc = [float(mpmath.coulombf(l, eta, k * r[i])) for i in (i1, i2)]
    Gc = [float(mpmath.coulombg(l, eta, k * r[i])) for i in (i1, i2)]
    Hp = [g + 1j * f for f, g in zip(Fc, Gc)]
    Hm = [g - 1j * f for f, g in zip(Fc, Gc)]
    # u = C (H- - S H+): eliminate C between the two matching points
    S = (u[i2] * Hm[0] - u[i1] * Hm[1]) / (u[i2] * Hp[0] - u[i1] * Hp[1])
    delta = np.angle(S) / 2                    # real for real potentials (|S| = 1)
    asym = [f * np.cos(delta) + g * np.sin(delta) for f, g in zip(Fc, Gc)]
    C = (u[i1] * asym[0] + u[i2] * asym[1]) / (asym[0] ** 2 + asym[1] ** 2)
    return np.degrees(delta), S, r, u / C


def main():
    p = argparse.ArgumentParser(description="Woods-Saxon bound states, or phase shifts with --E.")
    p.add_argument("--A", type=int, default=40, help="core mass number")
    p.add_argument("--Z", type=int, default=20, help="core charge")
    p.add_argument("--proton", action="store_true", help="bound nucleon is a proton")
    p.add_argument("--V0", type=float, default=-50.0)
    p.add_argument("--r0", type=float, default=1.25)
    p.add_argument("--a0", type=float, default=0.65)
    p.add_argument("--Vso", type=float, default=-6.0)
    p.add_argument("--rso", type=float, default=1.10)
    p.add_argument("--aso", type=float, default=0.65)
    p.add_argument("--rc", type=float, default=1.30)
    p.add_argument("--lmax", type=int, default=5)
    p.add_argument("--rmax", type=float, default=30.0)
    p.add_argument("--h", type=float, default=0.05)
    p.add_argument("--E", type=float, nargs="+", help="CM energies (MeV) -> scattering mode")
    p.add_argument("--plot", action="store_true")
    a = p.parse_args()
    if a.E:
        return scatter_table(a)

    orb = "spdfghijk"
    levels = []
    for l in range(a.lmax + 1):
        for j in ([l + 0.5] if l == 0 else [l - 0.5, l + 0.5]):
            E, r, u = ws_states(a.A, a.Z, int(a.proton), l, j, a.V0, a.r0, a.a0,
                                a.Vso, a.rso, a.aso, a.rc, a.rmax, a.h)
            for n, e in enumerate(E):
                rms = np.sqrt(np.sum(r * r * u[:, n] ** 2) * (r[1] - r[0]))
                levels.append((e, f"{n}{orb[l]}{int(2 * j)}/2", r, u[:, n], rms))
    levels.sort(key=lambda x: x[0])
    print(f"{'proton' if a.proton else 'neutron'} + A={a.A} Z={a.Z}: "
          f"V0={a.V0} r0={a.r0} a0={a.a0} Vso={a.Vso} rso={a.rso} aso={a.aso} rc={a.rc}")
    print(f"{'state':>8} {'E (MeV)':>12} {'rms (fm)':>9}")
    for e, name, *_, rms in levels:
        print(f"{name:>8} {e:12.5f} {rms:9.4f}")

    if a.plot:
        import matplotlib.pyplot as plt
        for e, name, r, u, _ in levels:
            plt.plot(r, u, label=f"{name} {e:.2f} MeV")
        plt.xlabel("r (fm)"); plt.ylabel("u(r)"); plt.xlim(0, 15); plt.legend(); plt.grid()
        plt.show()


def scatter_table(a):
    orb = "spdfghijk"
    print(f"{'proton' if a.proton else 'neutron'} + A={a.A} Z={a.Z} scattering, "
          f"V0={a.V0} r0={a.r0} a0={a.a0} Vso={a.Vso} rso={a.rso} aso={a.aso} rc={a.rc}")
    print("phase shifts delta (deg, relative to point Coulomb, mod 180)")
    waves = [(l, j) for l in range(a.lmax + 1) for j in ([l + 0.5] if l == 0 else [l - 0.5, l + 0.5])]
    print(f"{'E (MeV)':>8} " + " ".join(f"{orb[l]}{int(2 * j)}/2".rjust(9) for l, j in waves))
    h = min(a.h, 0.02)   # Numerov wants kh small; bound-state default h is too coarse for oscillating waves
    curves = []
    for E in a.E:
        row = []
        for l, j in waves:
            F, veff, ZZ = make_veff(a.A, a.Z, int(a.proton), l, j, a.V0, a.r0, a.a0,
                                    a.Vso, a.rso, a.aso, a.rc)
            d, _, r, u = scatter(veff, F, E, l, ZZ, a.rmax, h)
            row.append(d)
            curves.append((r, u, f"E={E} {orb[l]}{int(2 * j)}/2"))
        print(f"{E:8.3f} " + " ".join(f"{d:9.3f}" for d in row))
    if a.plot:
        import matplotlib.pyplot as plt
        for r, u, name in curves:
            plt.plot(r, u, label=name)
        plt.xlabel("r (fm)"); plt.ylabel("u(r)"); plt.legend(fontsize=6); plt.grid()
        plt.show()


if __name__ == "__main__":
    main()
