# -*- coding: utf-8 -*-
"""
quantum_mechanics/Hamiltonians.py

This file is not a standalone module. It is executed by
    Hamiltonians = include_class("Hamiltonians.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class Hamiltonians(branch):
    """
    Sub class for Hamiltonians that are used in quantum mechanics.
    
    Examples:
    ---------    
    oqmec.Hamiltonian.B = B0*C.k
    oqmec.Hamiltonian.Sp = Sx*C.i + Sy*C.j + Sz*C.k
    
    substitutions = {oqmec.Hamiltonian.B:B0*C.k, oqmec.Hamiltonian.Sp:Sx*C.i + Sy*C.j + Sz*C.k}
    oqmec.Hamiltonian.e_in_B.xreplace(substitutions).doit()
    """
    global Sx,Sy,Sz,Sp
    Sx,Sy,Sz,Sp = symbols('S_x S_y S_z Sp')
    
    def __init__(self, parent):
        super().__init__()
        self.name = "Hamiltonians"
        self.gamma = var('gamma', real=True)
        self.B  = Bx*C.i + By*C.j + Bz*C.k
        self.Sp = Sx*C.i + Sy*C.j + Sz*C.k
        self.e_in_B = self.e_in_magnetic_field = lambda B=self.B, Sp=self.Sp: Eq(S('H'), -self.gamma*B.dot(Sp))
