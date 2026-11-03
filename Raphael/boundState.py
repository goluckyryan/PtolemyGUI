#!/usr/bin/env python3

from solveSE import WoodsSaxonPot, CoulombPotential, SpinOrbit_Pot,  SolvingSE

from scipy.optimize import curve_fit
from scipy.interpolate import interp1d
from scipy.integrate import simpson
import numpy as np
import matplotlib.pyplot as plt
from mpmath import whitw
import mpmath
import time

mpmath.mp.dps = 15  # Decimal places of precision

class BoundState(SolvingSE):
  def __init__(self, A, ZA, a, Za, node,  L, J, BE):
    super().__init__(A, ZA, a, Za, BE)
    self.CalCMConstants( True)
    self.SetRange(0, 0.1, 300) # default range
    self.SetLJ(L, J)
    self.PrintInput()
    self.node = node # number of nodes of the wave function r > 0
    self.FoundBounfState = False
    self.wf = None

  def SetPotential(self, r0, a0, Vso, rso, aso, rc = 0.0):
    self.r0 = r0
    self.a0 = a0
    self.Vso = Vso
    self.rso = rso
    self.aso = aso
    self.rc = rc
    self.ClearPotential()
    self.AddPotential(WoodsSaxonPot(-60, r0, a0), False) # not use mass number of a
    self.AddPotential(SpinOrbit_Pot(Vso, rso, aso), False) # not use mass number of a
    if rc > 0 and self.Z_a > 0:
      self.AddPotential(CoulombPotential(rc), False) # not use mass number of a

  def FindPotentialDepth(self, Vmin, Vmax, Vstep=1, isPathWhittaker = True):
    start_time = time.time()  # Start the timer
    print(f"=============== Potential Depth Search from {Vmin:.2f} to {Vmax:.2f} MeV, step {Vstep:.2f}")
    V0List = np.arange(Vmin, Vmax, Vstep)
    lastSolU = []
    minLastSolU = 0
    maxLastSolU = 0
    for V0 in V0List:
      self.ClearPotential()
      self.AddPotential(WoodsSaxonPot(V0, self.r0, self.a0), False)
      self.AddPotential(SpinOrbit_Pot(self.Vso, self.rso, self.aso), False) # not use mass number of a
      if self.rc > 0 and self.Z_a > 0:
        self.AddPotential(CoulombPotential(self.rc), False)
      wf = self.SolveByRK4()
      lastSolU.append(np.real(wf[-1]))
      if lastSolU[-1] < minLastSolU:
        minLastSolU = lastSolU[-1]
      if lastSolU[-1] > maxLastSolU:
        maxLastSolU = lastSolU[-1]

    if minLastSolU >= 0 or maxLastSolU <= 0:
      print("No bound state found in the range")
      print("min Last SolU = ", minLastSolU)
      print("max Last SolU = ", maxLastSolU)
      plt.plot(V0List, lastSolU, marker="x")
      plt.grid()
      plt.xlabel('V0 (MeV)')
      plt.show(block=False)
      input("Press Enter to exit.")

      return

    # A wide window can contain several zero crossings (one per bound state of
    # this L).  Pick the one whose node count matches the requested level, then
    # refine V_BS by inverting the tail over that single bracketing interval.
    crossings = [i for i in range(len(V0List)-1) if lastSolU[i]*lastSolU[i+1] < 0]
    rCut = self.r0 * (pow(self.A_A, 1/3) + pow(self.A_a, 1/3)) + 5 * self.a0
    def _nodesAt(V0):
      self.ClearPotential()
      self.AddPotential(WoodsSaxonPot(V0, self.r0, self.a0), False)
      self.AddPotential(SpinOrbit_Pot(self.Vso, self.rso, self.aso), False)
      if self.rc > 0 and self.Z_a > 0:
        self.AddPotential(CoulombPotential(self.rc), False)
      self.SolveByRK4()
      s = np.real(self.solU)
      return sum(1 for i, r in enumerate(self.rpos)
                 if r <= rCut and s[i]*s[i-1] < 0)
    chosen = next((i for i in crossings if _nodesAt(0.5*(V0List[i]+V0List[i+1])) == self.node), None)
    if chosen is None:
      print(f"\033[91mNo bound state with node={self.node} in the range\033[91m")
      return
    f = interp1d([lastSolU[chosen], lastSolU[chosen+1]],
                 [V0List[chosen], V0List[chosen+1]], kind='linear')
    self.V_BS = float(f(0))
    print(f"Potential Depth = {self.V_BS:15.11f} MeV")

    # recaluclate the wave function for V_BS
    self.ClearPotential()
    self.AddPotential(WoodsSaxonPot(self.V_BS, self.r0, self.a0), False)
    self.AddPotential(SpinOrbit_Pot(self.Vso, self.rso, self.aso), False) # not use mass number of a
    if self.rc > 0 and self.Z_a > 0:
      self.AddPotential(CoulombPotential(self.rc), False)

    self.SolveByRK4()
    self.solU = np.real(self.solU)

    # find number of node in self.SolU with in to potenital range
    # find how many time self.SolU change sign
    detNode = 0
    for i, r  in enumerate(self.rpos):
      if r > self.r0 * (pow(self.A_A, 1/3) + pow(self.A_a, 1/3)) + 5 * self.a0:
        break
      if self.solU[i] * self.solU[i-1] < 0:
        detNode += 1

    if detNode != self.node:
      print(f"\033[91mNumber of node is not matched, expected : {self.node}, found : {detNode}\033[0m")
      return

    self.FoundBounfState = True

    # normalize the wave function
    norm = simpson(self.solU**2) * self.dr
    self.solU /= np.sqrt(norm)
    self.wf = np.zeros_like(self.solU)
    self.wf[1:] = self.solU[1:] / self.rpos[1:]
    self.wf[0] = self.solU[0]  # Handle the first element separately if needed

    #extrapolate wf with quadrotic from 0.2, 0.1 to 0.0
    def func(x, a, b, c):
        return a * x**2 + b * x + c
    popt, pcov = curve_fit(func, self.rpos[1:6], self.wf[1:6])
    self.wf[0] = func(0, *popt)
    
    if isPathWhittaker:
      # patch the long range function to Whittaker function
      R = min(self.r0 * (pow(self.A_A, 1/3) + pow(self.A_a, 1/3)) + 5 * self.a0, max(self.rpos))
      rIndex = self.NearestPosIndex(R)
      print(f"replacing wave function with Whittaker after R : {R:5.1f}, index : {rIndex}")
      if rIndex < len(self.rpos):
        R = self.rpos[rIndex]
        # Bound-state Coulomb tail: W_{-eta_phys, L+1/2}(2kr).  self.eta = Z*ee*k/(2*E_cm)
        # = -eta_phys for E_cm<0, so the Whittaker parameter is kappa = self.eta (real, negative).
        W_values = [np.real(whitw(self.eta, self.L + 0.5,  2*self.k * r))/(self.k * r) for r in self.rpos[1:]]
        W_values.insert(0, 0)

        self.ANC = float(self.wf[rIndex] / W_values[rIndex])
        self.wf[rIndex:] = self.ANC * np.array(W_values[rIndex:])
        # The tail replacement changes the norm.  The bound state must satisfy
        # int u^2 dr = 1, so re-normalize the patched wavefunction and scale the
        # ANC (the coefficient of W in the normalized tail) by the same factor.
        u = np.asarray(self.wf) * self.rpos
        nrm = simpson(u**2) * self.dr
        self.wf = np.asarray(self.wf) / np.sqrt(nrm)
        self.ANC = float(self.ANC / np.sqrt(nrm))
        print(f"ANC : {self.ANC:10.6e}   (bound state normalized to int u^2 dr = 1)")

    end_time = time.time()  # End the timer
    print(f"Finding Potential Depth and Bound state took {(end_time - start_time) * 1000:.2f} milliseconds")

  def GetBoundStateWF(self):
    return self.wf

  def PlotBoundState(self, maker=None):
    if not self.FoundBounfState:
      plt.plot(self.rpos[1:], self.solU[1:]/self.rpos[1:])
    else:
      if maker is None:
        plt.plot(self.rpos, self.wf)
      else:
        plt.plot(self.rpos, self.wf, marker=maker)
    plt.grid()
    plt.xlabel('r (fm)')
    plt.ylabel('u(r)/r')
    plt.show(block=False)
    input("Press Enter to exit.")

  def PrintWF(self, func = None):
    if func is None:
      for r, wf in zip(self.rpos, self.wf):
        print(f"{r:5.1f}, {wf:10.6e}")
    else:
      for r, wf in zip(self.rpos, func):
        print(f"{r:5.1f}, {wf:10.6e})")
    
