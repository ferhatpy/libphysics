# -*- coding: utf-8 -*-
"""
mechanics/vectorial.py

Definition of the class `vectorial`, moved out of mechanics.py.

This file is not a standalone module. It is executed by
    vectorial = include_class("vectorial.py", globals())
at the place where the class used to be defined, in the global namespace of
mechanics/mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""
from libreflection import *

class vectorial(branch):
    """
    Sub Class for Vectorial Mechanics.

    Example:
    omech.vectorial.r -> Eq(r_x*C.i + r_y*C.j + r_z*C.k, x(t)*C.i + y(t)*C.j + z(t)*C.k)
    omech.vectorial.r.rhs.subs({x: r*cos(theta)})
    diff(omech.vectorial.r.rhs.subs({x: r*cos(theta)}), t)
    """

    def __init__(self):
        super().__init__()
        self.name = "vectorial"

        self.x, self.y, self.z = [x, y, z]
        self.r = self.position = Eq(S('r_x')*C.i + S('r_y')*C.j + S('r_z')*C.k,
                                    self.x*C.i + self.y*C.j + self.z*C.k)
        self.v = self.velocity = Eq(S('v_x')*C.i + S('v_y')*C.j + S('v_z')*C.k,
                                    diff(self.r.rhs, t, evaluate=False))
        self.a = self.acceleration = Eq(S('a_x')*C.i + S('a_y')*C.j + S('a_z')*C.k,
                                        diff(self.v.rhs, t, evaluate=False))
        self.p = self.momentum = Eq(S('p_x')*C.i + S('p_y')*C.j + S('p_z')*C.k, m*self.v.rhs)
        self.L = self.angular_momentum = Eq(S('L_x')*C.i + S('L_y')*C.j + S('L_z')*C.k,
                                            self.r.rhs.cross(self.p.rhs))
        self.F = self.force = self.NewtonsLaw2 = Eq(S('F_x')*C.i + S('F_y')*C.j + S('F_z')*C.k,
                                                    m*self.a.rhs)
        self.Tr1 = self.Torque1 = Eq(S('tau_x')*C.i + S('tau_y')*C.j + S('tau_z')*C.k,
                                     self.r.rhs.cross(diff(self.p.rhs, t, evaluate=False)))  # Torque = r x dp/dt
        self.Tr2 = self.Torque2 = Eq(S('tau_x')*C.i + S('tau_y')*C.j + S('tau_z')*C.k,
                                     self.r.rhs.cross(self.F.rhs))                           # Torque = r x F
        self.W = self.work = Eq(S('W'), Integral(self.F.rhs.dot(dr), (z, zi, zf), (y, yi, yf), (x, xi, xf)))
        self.T = self.kinetic_energy = Eq(S('T'), S(1)/2*m*self.v.rhs.dot(self.v.rhs))
        self.U = self.potential_energy = Eq(S('U'), Integral(k*self.r.rhs.dot(dr), (z, zi, zf), (y, yi, yf), (x, xi, xf)))
        self.H = self.energy = self.Hamiltonian = Eq(S('H'), self.T.rhs + self.U.rhs)
        self.HookesLaw = Eq(S('F_x')*C.i + S('F_y')*C.j + S('F_z')*C.k, -k*self.r.rhs)

    @staticmethod
    def __doc__():
        return "Sub Class for Vectorial Mechanics."
