# WS_AI — Woods–Saxon bound- and scattering-state solver (from scratch)

## Goal
Bound states (energies + radial wave functions) of a nucleon in a
Woods–Saxon well: central + spin-orbit + Coulomb (protons).

## Physics
Radial equation for u(r) = r R(r):

    -(hbar^2 / 2mu) u'' + [ V(r) + hbar^2 l(l+1) / (2 mu r^2) ] u = E u,
    u(0) = 0,  u(rmax) = 0  (rmax far outside the well)

    V(r)   = V0 f(r, R0, a0)
           + Vso * 4 * [-(1/r) d/dr f(r, Rso, aso)] * <l.s>     (Ptolemy-style, same as Raphael/solveSE.py)
           + V_C(r)                                              (uniform sphere, protons only)
    f      = 1 / (1 + exp((r - R)/a)),   R = r * A^(1/3)   (core mass number only)
    <l.s>  = [j(j+1) - l(l+1) - 3/4] / 2
    Sign convention: negative depth = attractive (V0 = -50, Vso = -6).

## Method
1. Uniform grid r_i = i h, i = 1..N (Dirichlet at both ends).
2. 3-point finite difference -> symmetric tridiagonal H.
3. `scipy.linalg.eigh_tridiagonal`: all eigenvalues E < 0 at once
   (no shooting, no bracketing, node n = index in sorted list).
4. Solve on h and h/2, Richardson-extrapolate E = (4 E_{h/2} - E_h) / 3
   -> O(h^4) accuracy.
5. Wave function from the fine grid, normalised to int u^2 dr = 1; rms radius.

## Scattering states (E > 0)
1. Same grid, Numerov 3-point scheme (O(h^4), still tridiagonal), complex V allowed.
2. u(0) = 0, u(rmax) = 1 — only sets the scale; E is given, so it is a linear
   solve (`solve_banded`), not an eigenproblem.
3. Match to u = C (H- - S H+) at rmax-5 and rmax-2.5 fm (outside the nucleus)
   -> S_l, delta_l (relative to point Coulomb); u normalised to F cos d + G sin d.
4. CLI: `python3 ws.py --proton --E 5 20 50` prints delta for each l, j.

## Inverse problem (`fit.py`), no parameter search
1. V0 for one level at given E: Sturmian eigenproblem (T + V_rest - E) u = lam f u,
   V0 = -lam_n. E is fixed, the depth is the eigenvalue; one sparse shift-invert solve.
2. Several parameters/levels: Gauss-Newton. Jacobian analytic by Hellmann-Feynman,
   dE/dp = <u|dV/dp|u> (no extra eigen-solves); step = pseudo-inverse via SVD
   (small singular values truncated). Start V0 from the Sturmian depths.
   SVD vectors show which parameter combinations the levels determine.

## Deformed WS (`deformed.py`)
Axial R(theta) = c R0 (1 + beta2 Y20 + beta4 Y40). Omega and parity are good.
psi = sum_c u_c(r)/r |(l 1/2) j Omega>, V(r,theta) -> multipoles V_lam(r),
couplings <c|P_lam|c'> from Gaunt x CG. Radial FD x channels = banded symmetric
matrix (bandwidth = #channels): eigenvalues by `eig_banded`, vectors by sparse
shift-invert. Spin-orbit and Coulomb kept spherical (shortcut).

## Spin forces / tensor (`tensor.py`)
A tensor force needs two spins (S12 = 3 s1.r s2.r - s1.s2), so it is a two-nucleon
(or nucleon + spin-1/2 core) problem; a nucleon on a spin-0 core has only L.S.
V = VC f + VSS f s1.s2 + VLS f L.S + VT f S12 in |(l S) J> channels. The tensor couples
l = J-1, J+1 (S = 1): 2-channel banded FD matrix, same solver as deformed.py
(`banded_H`, `solve_banded_H`). Deuteron 3S1-3D1: E, P_D, Q, rms, eta = A_D/A_S.
Sturmian depth (`--Ebind`) fixes VC to the binding energy without search
(repulsive VC if the rest already overbinds).
`--ope` adds one-pion exchange (f^2/4pi = 0.075, AV18-style cutoff): with `--VT 0` the
tensor force comes from the pion; a short-range core fixes E, and eta, Q, P_D are then
nearly independent of the core (the long-range pion determines them).

## Files
- `ws.py`       — solver + CLI (`python3 ws.py --help`)
- `fit.py`      — WS parameters from levels: Sturmian depth (1 level, no search) or SVD Gauss-Newton
- `deformed.py` — deformed WS levels / Nilsson diagram (`--beta2`, `--scan`)
- `tensor.py`   — n-p with central, spin-spin, L.S, tensor, one-pion exchange (`--ope --VT 0 --Ebind -2.224575 --RC 0.6 --aC 0.2`)
- `HIERARCHY.md` — discussion: levels of nuclear structure calculations, from WS to reactions
- `test_ws.py`  — assert self-checks: 3D harmonic oscillator analytic levels,
                  spin-orbit ordering, Coulomb shift; point Coulomb delta = 0,
                  square-well analytic delta, rmax independence, |S| < 1 with absorption;
                  fit recovers 4 WS parameters; deformed: anisotropic oscillator
                  exact levels, beta2 = 0 equals the spherical solver; S12 identity,
                  spin-spin splitting, Sturmian depth for coupled 3S1-3D1.

## Not in scope (yet)
- Depth search for a given binding energy (needed for DWBA form factors).
- Whittaker / ANC tail matching for bound states.
- Cross sections (needs the Coulomb amplitude and sigma_l), spin-orbit for complex potentials is supported but untested.
