# -*- coding: utf-8 -*-
"""
mechanics/scalar.py

Definition of the class `scalar`, moved out of mechanics.py.

This file is not a standalone module. It is executed by
    scalar = include_class("scalar.py", globals())
at the place where the class used to be defined, in the global namespace of
mechanics/mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""


class scalar(branch):
    """
    Sub Class for Scalar Mechanics and Green's Function Methods.
    """

    def __init__(self):
        super().__init__()
        self.name = "scalar"

####---->   Green's Function Methods
        self.G  = self.Greens_function  = _G     # Green's function.
        self.Gw = self.Greensw_function = _Gw    # Green's tilde function.
        self.IFT_Gw = Eq(self.G, 1/sqrt(2*pi)*Integral(self.Gw*exp(I*w*(t-tau)), (w)))
        self.IFT_Dirac_delta = Eq(DiracDelta(t-tau), 1/(2*pi)*Integral(exp(I*w*(t-tau)), (w)))
        self.inverse_Fourier_transform_Gw = self.IFT_Gw
        self.inverse_Fourier_transform_Dirac_delta = self.IFT_Dirac_delta

####---->   Mechanics Methods
        self.x = self.position = x
        self.v = self.velocity = Eq(S('v'), diff(self.x, t, evaluate=False))
        self.a = self.acceleration = Eq(S('a'), diff(self.x, t, 2, evaluate=False))
        self.p = self.momentum = Eq(S('p'), m*self.v.rhs)
        self.F = self.force = self.NewtonsLaw2 = Eq(S('F'), m*self.a.rhs)
        self.W = self.work = Eq(S('W'), Integral(self.F.rhs, (x, xi, xf)))
        self.T = self.kinetic_energy = Eq(S('T'), S(1)/2*m*self.v.rhs**2)
        self.U = self.potential_energy = Eq(S('U'), Integral(k*self.x, (x, 0, self.x)))
        self.H = self.energy = self.Hamiltonian = Eq(S('H'), self.T.rhs + self.U.rhs)
        self.HookesLaw = Eq(S('F'), -k*self.x)

    @staticmethod
    def __doc__():
        return "Sub Class for Scalar Mechanics and Green's Function Methods."
