# -*- coding: utf-8 -*-
"""
quantum_mechanics/infinite_quantum_well.py

This file is not a standalone module. It is executed by
    infinite_quantum_well = include_class("infinite_quantum_well.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class infinite_quantum_well(branch):
    """
    Sub class for Infinite Square Quantum Well
    """
    def __init__(self, parent):
        super().__init__()
        self.name = "Infinite Square Quantum Well"
        self.psix =lambda n=n: Eq(var(rf'psi_{n}(x)'), sqrt(2/a)*sin(n*pi*x/a))
#                    self.V = Eq(V, S(1)/2*m*w**2*self.x2op.rhs)
#                    self.H = Eq(H, simplify(self.p2op.rhs/(2*m) + self.V.rhs))
        self.En = lambda n=n:Eq(var(f'E_{n}'), (n**2*pi**2*hbar**2)/(2*m*a**2))
