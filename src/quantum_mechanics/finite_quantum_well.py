# -*- coding: utf-8 -*-
"""
quantum_mechanics/finite_quantum_well.py

This file is not a standalone module. It is executed by
    finite_quantum_well = include_class("finite_quantum_well.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class finite_quantum_well(branch):
    """
    Sub class for Finite Square Quantum Well
    
    class finite_square_well(branch):
            2.145  use piecewise
            2.157
            2.171
            2.169
    """
    def __init__(self, parent):
        super().__init__()
        self.name = "Finite Square Quantum Well"
        self.psix =lambda n=n: Eq(S(f'psi_{n}'), sqrt(2/a)*sin(n*pi*x/a))
#                    self.V = Piecewise((r'-V_0' , -a <= x <= a), (0, abs(x) > a)) todo
#                    self.H = Eq(H, simplify(self.p2op.rhs/(2*m) + self.V.rhs)) todo
        self.En = lambda n=n:Eq(S(f'E_{n}'), (n**2*pi**2*hbar**2)/(2*m*a**2))
#                    2.157
#                    E_bwd = E_n + V_0 for wide deep well todo
#                    self.E_bwd = Eq(var(r'E_n + V_0'), (n**2 * pi**2 * hbar**2)/(2*m*(2*a)**2)) todo
#                    2.171
#                    E_bsn = E_n + V_0 for shallow narrow well
#                    self.E_bsn = Eq(var(r'E_n + V_0'), (n**2 * pi**2 * hbar**2)/(2*m*(2*a)**2))
#                    2.169
        self.T = self.transmission_coefficient = Eq(var(r'T^{-1}'), 1 + ((V0**2)/(4*En()*(En()+V0)) * (sin((2*a)/(hbar) * sqrt(2*m*(En()+V0))))**2)) # todo look desai
