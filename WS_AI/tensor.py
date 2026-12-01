#!/usr/bin/env python3
"""Two spin-1/2 particles (default n + p) in a Woods-Saxon potential with spin forces:

  V = V_C f_C + V_SS f_SS (s1.s2 -> sigma1.sigma2) + V_LS f_LS L.S + V_T f_T S12
  S12 = 3 (sigma1.r^)(sigma2.r^) - sigma1.sigma2,  all f = 1/(1+exp((r-R)/a)), R in fm.

A tensor force needs two spins, so a nucleon on a spin-0 core has none; this is the
nucleon-nucleon (or nucleon + spin-1/2 core) problem.  Channels |(l S) J>: S = 0 or 1;
the tensor couples l = J-1 and J+1 (S = 1) -> a 2-channel banded FD matrix (deformed.banded_H).
Deuteron: J = 1+, 3S1-3D1.  Observables: E, P_D, Q, rms radius, asymptotic D/S ratio eta.

--ope adds one-pion exchange (the long-range, chiral-EFT leading-order force):
  V_pi = f^2/(4pi) m_pi/3 (tau1.tau2) [ sigma1.sigma2 Y(x) + S12 T(x) ],  x = m_pi r / hbarc
  Y = e^-x/x,  T = (1 + 3/x + 3/x^2) e^-x/x,  AV18-style short-range cutoff (1-e^{-c r^2}).
Then the tensor force is no longer a fitted Woods-Saxon: it comes from the pion.
"""
import argparse
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from ws import HBARC, M_N, woods_saxon
from deformed import banded_H, band_to_sparse, solve_banded_H

ORB = "SPDFGHIK"


def s12(l, lp, S, J):
    """<(l S) J | S12 | (l' S) J>, standard closed forms (S = 1 only)."""
    if S == 0:
        return 0.0
    if l == lp == J:
        return 2.0
    if l == lp == J - 1:
        return -2.0 * (J - 1) / (2 * J + 1)
    if l == lp == J + 1:
        return -2.0 * (J + 2) / (2 * J + 1)
    if {l, lp} == {J - 1, J + 1}:
        return 6.0 * np.sqrt(J * (J + 1)) / (2 * J + 1)
    return 0.0


def channels(J, parity):
    """Coupled channel sets [(l, S)] for given J^pi (each set is one block)."""
    sets = []
    for S in (0, 1):
        ls_ = [l for l in range(abs(J - S), J + S + 1) if (-1) ** l == parity]
        if S == 1 and len(ls_) == 2:
            sets.append([(ls_[0], 1), (ls_[1], 1)])     # tensor-coupled pair
        else:
            sets += [[(l, S)] for l in ls_]
    return sets


F2PI, M_PI, C_CUT = 0.075, 138.039, 2.1     # f^2/4pi, average pion mass (MeV), cutoff c (fm^-2) as in AV18


def ope(r):
    """One-pion exchange radial functions (MeV) multiplying (tau.tau) sigma.sigma and (tau.tau) S12."""
    x = M_PI * r / HBARC
    cut = 1 - np.exp(-C_CUT * r * r)
    Y = np.exp(-x) / x * cut
    T = (1 + 3 / x + 3 / x ** 2) * np.exp(-x) / x * cut ** 2
    pre = F2PI * M_PI / 3
    return pre * Y, pre * T


def couplings(r, F, J, chans, p, V0=None):
    """Vcc[c][cp-c] arrays; V0 overrides the central depth (None -> p['VC'])."""
    f = lambda V, R, a: woods_saxon(r, V, R, a)
    fC = f(p["VC"] if V0 is None else V0, p["RC"], p["aC"])
    fSS, fLS, fT = f(p["VSS"], p["RSS"], p["aSS"]), f(p["VLS"], p["RLS"], p["aLS"]), f(p["VT"], p["RT"], p["aT"])
    if p.get("OPE"):
        l0, S0 = chans[0]
        T_iso = (l0 + S0 + 1) % 2                     # antisymmetry: (-1)^(l+S+T) = -1
        tt = 2 * T_iso * (T_iso + 1) - 3              # tau1.tau2 = -3 (T=0), +1 (T=1)
        Ypi, Tpi = ope(r)
        fSS = fSS + tt * Ypi                          # sigma.sigma coefficient
        fT = fT + tt * Tpi
    M = len(chans)
    out = []
    for c in range(M):
        l, S = chans[c]
        row = []
        for cp in range(c, M):
            lp, _ = chans[cp]
            v = s12(l, lp, S, J) * fT
            if cp == c:
                v = v + fC + (2 * S * (S + 1) - 3) * fSS \
                      + (J * (J + 1) - l * (l + 1) - S * (S + 1)) / 2 * fLS + l * (l + 1) / (F * r * r)
            row.append(v)
        out.append(row)
    return out


def observables(r, h, U, E, F):
    """For one state U[i, c] of the 3S1-3D1 type (c=0 l=J-1, c=1 l=J+1): P_D, Q, rms, eta."""
    u, w = U[:, 0], U[:, 1]
    if u[np.argmax(np.abs(u))] < 0:
        u, w = -u, -w
    PD = h * np.sum(w * w)
    Q = h * np.sum(r * r * (np.sqrt(8) * u * w - w * w)) / 20     # deuteron convention, fm^2
    rms = 0.5 * np.sqrt(h * np.sum(r * r * (u * u + w * w)))     # matter radius (half the n-p distance)
    k = np.sqrt(F * abs(E))
    i = slice(np.searchsorted(r, 12.0), np.searchsorted(r, 16.0))   # tails, outside the force range
    AS = np.median(u[i] * np.exp(k * r[i]))
    AD = np.median(w[i] * np.exp(k * r[i]) / (1 + 3 / (k * r[i]) + 3 / (k * r[i]) ** 2))
    return dict(PD=PD, Q=Q, rms=rms, eta=AD / AS)


def states(p, J, parity, mu, rmax=40.0, h=0.05):
    """All bound states of J^pi: [(E, chans, r, U)] with Richardson-extrapolated E."""
    F = 2 * mu / HBARC ** 2
    out = []
    for chans in channels(J, parity):
        res = []
        for hh in (h, h / 2):
            r = np.arange(1, int(round(rmax / hh))) * hh
            E, U = solve_banded_H(F, hh, banded_H(F, hh, couplings(r, F, J, chans, p)), len(chans), len(r))
            res.append((E, r, U))
        n = min(len(res[0][0]), len(res[1][0]))
        for k in range(n):
            out.append(((4 * res[1][0][k] - res[0][0][k]) / 3, chans, res[1][1], res[1][2][:, :, k]))
    return sorted(out, key=lambda x: x[0])


def depth(p, J, parity, E, mu, rmax=40.0, h=0.05):
    """Central depth V_C putting the lowest tensor-coupled J^pi state at E (Sturmian, no search).
    If the rest of the force already binds below E, V_C comes out repulsive (> 0)."""
    F = 2 * mu / HBARC ** 2
    chans = channels(J, parity)[0]
    lowest = [s[0] for s in states(dict(p, VC=0.0), J, parity, mu, rmax, h) if s[1] == chans]
    repulsive = bool(lowest) and lowest[0] < E
    vals = []
    for hh in (h, h / 2):
        r = np.arange(1, int(round(rmax / hh))) * hh
        K = band_to_sparse(banded_H(F, hh, couplings(r, F, J, chans, p, V0=0.0))) \
            - E * diags(np.ones(len(r) * len(chans)), format="csc")
        fC = np.repeat(woods_saxon(r, 1.0, p["RC"], p["aC"]), len(chans))   # radial-major ordering
        lam = eigsh(K, k=6, M=diags(fC, format="csc"), sigma=0.0, return_eigenvectors=False)
        vals.append(-np.max(lam[lam < 0]) if repulsive else -np.min(lam[lam > 0]))
    return (4 * vals[1] - vals[0]) / 3


DEFAULT = dict(VC=-50.0, RC=1.6, aC=0.5, VSS=0.0, RSS=1.6, aSS=0.5,
               VLS=0.0, RLS=1.6, aLS=0.5, VT=-25.0, RT=1.6, aT=0.5)


def main():
    p = argparse.ArgumentParser(description="n-p (two spin-1/2) WS with central, spin-spin, L.S and tensor.")
    for k, v in DEFAULT.items():
        p.add_argument(f"--{k}", type=float, default=v)
    p.add_argument("--Jmax", type=int, default=2)
    p.add_argument("--ope", action="store_true", help="add one-pion exchange (use with --VT 0 to let the pion make the tensor)")
    p.add_argument("--Ebind", type=float, help="fix VC so the lowest 1+ state is at this E (e.g. -2.224575)")
    p.add_argument("--rmax", type=float, default=40.0)
    p.add_argument("--h", type=float, default=0.05)
    a = p.parse_args()
    par = {k: getattr(a, k) for k in DEFAULT}
    par["OPE"] = a.ope
    mu = M_N[0] * M_N[1] / (M_N[0] + M_N[1])
    F = 2 * mu / HBARC ** 2
    if a.Ebind is not None:
        par["VC"] = depth(par, 1, 1, a.Ebind, mu, a.rmax, a.h)
        print(f"Sturmian: VC = {par['VC']:.5f} MeV puts 1+ at {a.Ebind} MeV")
    print("n + p: " + " ".join(f"{k}={v:g}" for k, v in par.items() if k != "OPE") + (" + OPE" if a.ope else ""))
    print(f"{'J^pi':>5} {'channels':>12} {'E (MeV)':>11}   P_D(%)   Q(fm^2)  rms(fm)   eta")
    for J in range(a.Jmax + 1):
        for parity in (1, -1):
            for E, chans, r, U in states(par, J, parity, mu, a.rmax, a.h):
                name = "-".join(f"{2 * S + 1}{ORB[l]}{J}" for l, S in chans)
                line = f"{J}{'+' if parity > 0 else '-':1s}".rjust(5) + f" {name:>12} {E:11.5f}"
                if len(chans) == 2:
                    o = observables(r, a.h / 2, U, E, F)
                    line += f"  {100 * o['PD']:7.3f}  {o['Q']:8.4f} {o['rms']:7.4f}  {o['eta']:.4f}"
                print(line)


if __name__ == "__main__":
    main()
