#!/usr/bin/env python3
"""Inverse problem: Woods-Saxon parameters from single-particle energies, without a search.

1) Depth only (V0), one level: Sturmian eigenproblem.  At fixed E the depth is the
   eigenvalue:  (T + V_rest - E) u = lam f u,  V0 = -lam_n   (f = WS form factor).
   One generalised eigen-solve, no bracketing; the n-th eigenvalue has n nodes.
2) Several parameters / levels: Gauss-Newton with an analytic Jacobian
   (Hellmann-Feynman: dE/dp = <u| dV/dp |u>, no extra solves) and an SVD step.
   Singular values / vectors show which parameter combinations the data fix.
"""
import argparse
import re
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from ws import make_veff, solve, woods_saxon

PARAMS = ["V0", "r0", "a0", "Vso", "rso", "aso"]
ORB = "spdfghijk"


def parse_level(s):
    """'0f7/2:-8.36' or '0f7/2:-8.36:0.1' -> (n, l, j, E, sigma)."""
    m = re.fullmatch(r"(\d+)([spdfghijk])(\d+)/2:([-+.\deE]+)(?::([.\deE]+))?", s.strip())
    if not m:
        raise ValueError(f"bad level '{s}', expected like 0f7/2:-8.36[:sigma]")
    n, l, j2, E, sig = m.groups()
    return int(n), ORB.index(l), int(j2) / 2, float(E), float(sig) if sig else 0.1


def _veff(p, A, Z, nz, l, j, rc):
    return make_veff(A, Z, nz, l, j, p["V0"], p["r0"], p["a0"], p["Vso"], p["rso"], p["aso"], rc)


def depth(A, Z, nz, n, l, j, E, p, rc=1.3, rmax=30.0, h=0.05):
    """V0 that puts state (n, l, j) exactly at E < 0, other parameters from p. Sturmian, Richardson."""
    def one(h):
        F, veff, _ = _veff(dict(p, V0=0.0), A, Z, nz, l, j, rc)     # everything except the central well
        r = np.arange(1, int(round(rmax / h))) * h
        o = np.full(len(r) - 1, -1.0 / (F * h * h))
        K = diags([o, 2.0 / (F * h * h) + veff(r) - E, o], [-1, 0, 1], format="csc")
        f = diags(woods_saxon(r, 1.0, p["r0"] * A ** (1 / 3), p["a0"]), format="csc")
        lam = eigsh(K, k=n + 3, M=f, sigma=0.0, return_eigenvectors=False)   # smallest |lam|
        lam = np.sort(lam[lam > 0])
        if len(lam) <= n:
            raise ValueError(f"no depth found for n={n}")
        return -lam[n]
    return (4 * one(h / 2) - one(h)) / 3


def energies_and_jacobian(p, levels, A, Z, nz, free, rc=1.3):
    """E_i and J_ik = dE_i/dp_k by Hellmann-Feynman (dV/dp by differencing the potential only)."""
    E, J = [], []
    for n, l, j, *_ in levels:
        F, veff, _ = _veff(p, A, Z, nz, l, j, rc)
        e, r, u = solve(veff, F)
        if n >= len(e):
            raise ValueError(f"level {n}{ORB[l]}{int(2 * j)}/2 unbound at {p}")
        w = u[:, n] ** 2 * (r[1] - r[0])
        row = []
        for k in free:
            d = 1e-5 * max(1.0, abs(p[k]))
            vp = _veff(dict(p, **{k: p[k] + d}), A, Z, nz, l, j, rc)[1](r)
            vm = _veff(dict(p, **{k: p[k] - d}), A, Z, nz, l, j, rc)[1](r)
            row.append(w @ (vp - vm) / (2 * d))
        E.append(e[n]); J.append(row)
    return np.array(E), np.array(J)


def fit_ws(levels, A, Z, nucleon_Z, start, free, rc=1.3, rcond=1e-6, maxit=30):
    """levels: [(n, l, j, E, sigma)]. Returns (best, err, corr, chi2/dof, singular values, V)."""
    if len(free) > len(levels):
        raise ValueError(f"{len(free)} free parameters but only {len(levels)} levels")
    p = dict(start)
    if "V0" in free:   # direct start: mean Sturmian depth of the levels -> every level bound
        p["V0"] = float(np.mean([depth(A, Z, nucleon_Z, n, l, j, E, p, rc) for n, l, j, E, _ in levels]))
    sig = np.array([lv[4] for lv in levels])
    Eexp = np.array([lv[3] for lv in levels])

    E, J = energies_and_jacobian(p, levels, A, Z, nucleon_Z, free, rc)
    for _ in range(maxit):
        res = (Eexp - E) / sig
        U, s, Vt = np.linalg.svd(J / sig[:, None], full_matrices=False)
        keep = s > rcond * s[0]                       # drop directions the data cannot fix
        dx = Vt[keep].T @ ((U[:, keep].T @ res) / s[keep])
        for t in (1.0, 0.5, 0.25, 0.125):             # step halving if the full step overshoots
            q = dict(p, **{k: p[k] + t * d for k, d in zip(free, dx)})
            try:
                Eq, Jq = energies_and_jacobian(q, levels, A, Z, nucleon_Z, free, rc)
            except ValueError:
                continue
            if np.sum(((Eexp - Eq) / sig) ** 2) <= np.sum(res ** 2) + 1e-12:
                break
        else:
            break
        p, E, J = q, Eq, Jq
        if np.max(np.abs(t * dx)) < 1e-9:
            break

    res = (Eexp - E) / sig
    U, s, Vt = np.linalg.svd(J / sig[:, None], full_matrices=False)
    dof = max(len(levels) - len(free), 1)
    chi2 = float(res @ res) / dof
    keep = s > rcond * s[0]
    cov = (Vt[keep].T / s[keep] ** 2) @ Vt[keep]
    err = np.sqrt(np.diag(cov))
    corr = cov / np.outer(err, err)
    return p, dict(zip(free, err)), corr, chi2, s, Vt


def main():
    p = argparse.ArgumentParser(description="WS parameters from single-particle energies (no search).")
    p.add_argument("levels", nargs="+", help="e.g. 0f7/2:-8.36 1p3/2:-6.42:0.05  (default sigma 0.1 MeV)")
    p.add_argument("--A", type=int, default=40)
    p.add_argument("--Z", type=int, default=20)
    p.add_argument("--proton", action="store_true")
    p.add_argument("--free", nargs="+", default=["V0"], choices=PARAMS)
    p.add_argument("--rc", type=float, default=1.3)
    for k, v in zip(PARAMS, [-50.0, 1.25, 0.65, -6.0, 1.10, 0.65]):
        p.add_argument(f"--{k}", type=float, default=v, help=f"start/fixed value (default {v})")
    a = p.parse_args()

    levels = [parse_level(s) for s in a.levels]
    start = {k: getattr(a, k) for k in PARAMS}
    nz = int(a.proton)
    print(f"{'proton' if a.proton else 'neutron'} + A={a.A} Z={a.Z}")

    if a.free == ["V0"] and len(levels) == 1:      # exact, one eigen-solve
        n, l, j, E, _ = levels[0]
        print(f"  Sturmian depth for {n}{ORB[l]}{int(2 * j)}/2 at {E} MeV: "
              f"V0 = {depth(a.A, a.Z, nz, n, l, j, E, start, a.rc):.5f} MeV")
        return

    best, err, corr, chi2, s, Vt = fit_ws(levels, a.A, a.Z, nz, start, a.free, a.rc)
    print(f"  chi2/dof = {chi2:.3g}")
    for k in PARAMS:
        print(f"  {k:4s} = {best[k]:9.4f}" + (f" +- {err[k]:.4f}" if k in err else "   (fixed)"))
    if len(a.free) > 1:
        print("correlation:\n      " + " ".join(f"{k:>6s}" for k in a.free))
        for k, row in zip(a.free, corr):
            print(f"{k:>6s}" + " ".join(f"{c:6.2f}" for c in row))
        print("SVD of the weighted Jacobian (large s = well determined combination):")
        for si, v in zip(s, Vt):
            print(f"  s = {si:9.3g}  " + " ".join(f"{c:+.2f} {k}" for k, c in zip(a.free, v)))
    E, _ = energies_and_jacobian(best, levels, a.A, a.Z, nz, a.free, a.rc)
    print(f"{'level':>7} {'E_in':>9} {'E_fit':>9}")
    for (n, l, j, Ein, _), Ef in zip(levels, E):
        print(f"{n}{ORB[l]}{int(2 * j)}/2".rjust(7) + f" {Ein:9.3f} {Ef:9.3f}")


if __name__ == "__main__":
    main()
