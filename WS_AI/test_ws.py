#!/usr/bin/env python3
"""Self-checks for ws.py. Run: python3 test_ws.py"""
import numpy as np
from ws import solve, ws_states

# 1) 3D harmonic oscillator: E = hw (2n + l + 3/2), units hbar = 2mu = 1 -> F = 1, hw = 2w... use F=1, V = r^2
#    -u'' + (r^2 + l(l+1)/r^2) u = E u  ->  E = 4n + 2l + 3
for l in (0, 1, 2):
    E, r, u = solve(lambda r, l=l: r * r + l * (l + 1) / (r * r) - 40.0, 1.0, rmax=10.0, h=0.02)
    exact = 4 * np.arange(4) + 2 * l + 3 - 40.0
    assert np.allclose(E[:4], exact, atol=1e-5), (l, E[:4], exact)
    assert abs(np.sum(u[:, 0] ** 2) * (r[1] - r[0]) - 1) < 1e-10

# 2) spin-orbit (attractive Vso<0) puts j = l+1/2 below j = l-1/2
Ep, *_ = ws_states(40, 20, 0, 3, 3.5, -50, 1.25, 0.65, Vso=-6)
Em, *_ = ws_states(40, 20, 0, 3, 2.5, -50, 1.25, 0.65, Vso=-6)
assert Ep[0] < Em[0], (Ep, Em)

# 3) Coulomb makes the proton less bound than the neutron
En, *_ = ws_states(40, 20, 0, 0, 0.5, -50, 1.25, 0.65)
Epr, *_ = ws_states(40, 20, 1, 0, 0.5, -50, 1.25, 0.65)
assert Epr[0] > En[0] + 5, (En, Epr)

# 4) scattering: point Coulomb alone -> delta = 0 (proton, l = 2, E = 20 MeV)
from ws import scatter, make_veff, E2
F, *_ = make_veff(40, 20, 1, 2, 2.5, 0, 1.25, 0.65)
d, S, r, u = scatter(lambda r: 20 * E2 / r + 6 / (F * r * r), F, 20.0, 2, 20)
assert abs(d) < 1e-3 and abs(abs(S) - 1) < 1e-8, (d, S)

# 5) neutron s-wave square well (edge on a grid point): delta = atan(k/K tan(K a)) - k a
Fn, *_ = make_veff(40, 20, 0, 0, 0.5, 0, 1.25, 0.65)
E, V, a = 10.0, -40.0, 4.0
k, K = np.sqrt(Fn * E), np.sqrt(Fn * (E - V))
exact = np.degrees(np.arctan(k / K * np.tan(K * a)) - k * a)
d, *_ = scatter(lambda r: np.where(r < a, V, 0.0) + np.where(r == a, -V / 2, 0.0), Fn, E, 0, 0, h=0.01)
assert abs((d - exact + 90) % 180 - 90) < 0.01, (d, exact)

# 6) phase shift independent of the outer boundary; absorption gives |S| < 1
F, veff, ZZ = make_veff(40, 20, 1, 2, 2.5, -50, 1.25, 0.65, Vso=-6)
d20, *_ = scatter(veff, F, 20.0, 2, ZZ, rmax=20)
d40, *_ = scatter(veff, F, 20.0, 2, ZZ, rmax=40)
assert abs(d20 - d40) < 1e-4, (d20, d40)
F, veff, ZZ = make_veff(40, 20, 1, 2, 2.5, -50 - 10j, 1.25, 0.65)
_, S, *_ = scatter(veff, F, 20.0, 2, ZZ)
assert abs(S) < 0.99, S

# 7) inverse problem: recover V0, r0, a0, Vso from 7 exact levels, starting off by ~10%
from fit import fit_ws, depth
# 7a) Sturmian depth: one eigen-solve gives back V0 = -50 for each n of the same l
for n, E in enumerate(ws_states(40, 20, 0, 0, .5, -50, 1.25, 0.65, -6)[0]):
    V = depth(40, 20, 0, n, 0, .5, E, dict(V0=0, r0=1.25, a0=0.65, Vso=-6, rso=1.1, aso=0.65))
    assert abs(V + 50) < 1e-4, (n, V)
true = dict(V0=-50, r0=1.25, a0=0.65, Vso=-6, rso=1.1, aso=0.65)
lv = [(n, l, j, ws_states(40, 20, 0, l, j, -50, 1.25, 0.65, -6)[0][n], 0.1)
      for n, l, j in ((0, 0, .5), (0, 1, 1.5), (0, 1, .5), (0, 2, 2.5), (1, 0, .5), (0, 2, 1.5), (0, 3, 3.5))]
best, *_ = fit_ws(lv, 40, 20, 0, dict(true, V0=-45, r0=1.2, a0=0.6, Vso=-4), ["V0", "r0", "a0", "Vso"])
assert all(abs(best[k] - true[k]) < 1e-4 for k in true), best

# 8) deformed: anisotropic oscillator V = x^2+y^2 + 1.44 z^2 (F = 1) is exact:
#    E = 2(n_perp+1) + 2.4(nz+1/2)  -> 3.2, 5.2, 5.6, 7.2, 7.6, 8.0 ...
from deformed import channels, solve_block, deformed_levels
for omega2, par, exact in ((1, 1, [3.2, 7.2, 7.6, 8.0]), (1, -1, [5.2, 5.6]), (3, -1, [5.2])):
    ch = channels(omega2, par, 8)
    pot = lambda r, ch=ch: ({0: (2 + 1.44) / 3 * r * r - 40, 2: (2 * 1.44 - 2) / 3 * r * r},
                            [l * (l + 1) / (r * r) for l, j in ch])
    E1, *_ = solve_block(1.0, 9, 0.04, ch, omega2, pot, vecs=False)
    E2, *_ = solve_block(1.0, 9, 0.02, ch, omega2, pot, vecs=False)
    E = (4 * E2[:len(exact)] - E1[:len(exact)]) / 3 + 40
    assert np.allclose(E, exact, atol=1e-3), (omega2, par, E)

# 9) deformed WS at beta2 = 0 reproduces the spherical solver
Ed = [x[0] for x in deformed_levels(40, 20, 0, 0.0, 0.0, -50, 1.25, 0.65, -6, lmax=3, rmax=20, h=0.1)
      if x[1] == 1 and x[2] == -1][:2]                         # 1/2-: 0p3/2, 0p1/2
Es = [ws_states(40, 20, 0, 1, j, -50, 1.25, 0.65, -6, rmax=20, h=0.1)[0][0] for j in (1.5, 0.5)]
assert np.allclose(Ed, Es, atol=1e-6), (Ed, Es)

# 10) tensor: S12 matrix obeys the operator identity S12^2 = 8 - 2 S12 in S = 1 (J = 1..3)
import tensor as T
for J in (1, 2, 3):
    ls_ = [J - 1, J + 1]
    S = np.array([[T.s12(l, lp, 1, J) for lp in ls_] for l in ls_])
    assert np.allclose(S @ S, 8 * np.eye(2) - 2 * S), (J, S)
    assert T.s12(J, J, 1, J) ** 2 == 8 - 2 * T.s12(J, J, 1, J)

# 11) tensor: VT = 0 decouples; spin-spin splits 1S0 (VC - 3VSS) from 3S1 (VC + VSS) exactly;
#     Sturmian depth round-trips through the coupled 3S1-3D1 problem
mu = T.M_N[0] * T.M_N[1] / (T.M_N[0] + T.M_N[1])
p0 = dict(T.DEFAULT, VT=0.0, VSS=-2.0)
E1S0 = T.states(p0, 0, 1, mu)[0][0]                      # S = 0: VC - 3 VSS = VC + 6
assert abs(E1S0 - T.states(dict(T.DEFAULT, VT=0.0, VSS=0.0, VC=p0["VC"] + 6.0), 0, 1, mu)[0][0]) < 1e-8
assert abs(T.states(dict(p0), 1, 1, mu)[0][0] - T.states(dict(T.DEFAULT, VT=0.0, VSS=0.0, VC=p0["VC"] - 2.0), 1, 1, mu)[0][0]) < 1e-8
VC = T.depth(T.DEFAULT, 1, 1, -2.224575, mu)
Ed, chans, r, U = T.states(dict(T.DEFAULT, VC=VC), 1, 1, mu)[-1]
assert len(chans) == 2 and abs(Ed + 2.224575) < 1e-5, (VC, Ed)

# 11b) one-pion exchange makes the tensor force (VT = 0): binding fixed by a short-range core,
#      long-range observables (eta, Q) nearly independent of the core radius
res = []
for RC in (0.5, 0.7):
    pp = dict(T.DEFAULT, VT=0.0, OPE=True, RC=RC, aC=0.2)
    pp["VC"] = T.depth(pp, 1, 1, -2.224575, mu, rmax=60)
    E, chans, r, U = T.states(pp, 1, 1, mu, rmax=60)[0]
    assert abs(E + 2.224575) < 1e-4 and pp["VC"] > 0, (E, pp["VC"])     # repulsive core
    res.append(T.observables(r, 0.025, U, E, 2 * mu / T.HBARC ** 2))
assert abs(res[0]["eta"] - res[1]["eta"]) < 2e-4 and abs(res[0]["Q"] - res[1]["Q"]) < 3e-3, res
assert 0.024 < res[0]["eta"] < 0.028 and res[0]["PD"] > 0.03, res

# 12) Dirac: exact Dirac-Coulomb levels (Z alpha = 0.3), incl. 2s1/2 = 2p1/2 degeneracy
import dirac as D
Za, M = 0.3, D.M_NUC
rB = D.HBARC / (Za * M)
Vc = lambda r: -Za * D.HBARC / r
exact = lambda n, k: M / np.sqrt(1 + (Za / (n - abs(k) + np.sqrt(k * k - Za * Za))) ** 2) - M
for nr, k, n in ((0, -1, 1), (1, -1, 2), (0, 1, 2), (0, -2, 2)):
    e = D.solve(Vc, Vc, M, k, nr, rmax=40 * rB, h=rB / 100)[0]
    assert abs(e / exact(n, k) - 1) < 1e-6, (nr, k, e, exact(n, k))

# 13) Dirac WS: spin-orbit emerges from V - S; it vanishes when V = S (spin symmetry)
VpS, VmS = D.ws_dirac(40, 20, 0, -400, 350, 1.25, 0.65)
e = {j: D.solve(VpS, VmS, M, D.kappa_of(1, j), 0)[0] for j in (1.5, 0.5)}
assert e[0.5] - e[1.5] > 2.0, e                           # p3/2 below p1/2 by MeV, none put in
VpS, VmS = D.ws_dirac(40, 20, 0, -25, -25, 1.25, 0.65)
e = [D.solve(VpS, VmS, M, D.kappa_of(1, j), 0)[0] for j in (1.5, 0.5)]
assert abs(e[0] - e[1]) < 1e-4, e        # grid artifact ~h^3 (8e-6 MeV at h=0.05), -> 0

print("all tests passed")
