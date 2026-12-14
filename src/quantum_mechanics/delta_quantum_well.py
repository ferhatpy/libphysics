# -*- coding: utf-8 -*-
"""
quantum_mechanics/delta_quantum_well.py

This file is not a standalone module. It is executed by
    delta_quantum_well = include_class("delta_quantum_well.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class delta_quantum_well(branch):
    """
    Sub class for Delta Function Quantum Well. todo check
    
    2.114 use sympy delta function
    2.129
    2.141
    """
    def __init__(self, parent):
        super().__init__()
        self.name = "Delta Function Quantum Well"
#                    2.114 use sympy delta function
        self.V = Eq(var(r'V(x)'), -alpha*DiracDelta(x))
#                    2.129
        self.psi= Eq(var(r'psi(x)'), sqrt(m*alpha)/hbar * exp(-m*alpha*abs(x)/hbar**2) )
        self.En = Eq(var('E'), -(m*alpha**2)/(2*hbar**2))
#                    2.141
        E = symbols('E', positive=True)  # scattering energy
        self.R = self.reflection_coefficient   = Eq(var('R'), 1/(1 + ((2*hbar**2*E) / (m*alpha**2))))
        self.T = self.transmission_coefficient = Eq(var('T'), 1/(1 + ((m*alpha**2)/(2*hbar**2*E))))