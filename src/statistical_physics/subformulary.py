# -*- coding: utf-8 -*-
"""
statistical_physics/subformulary.py

Definition of the class `subformulary`, moved out of statistical_physics.py.

This file is not a standalone module. It is executed by
    subformulary = include_class("subformulary.py", globals())
at the place where the class used to be defined, in the global namespace of
statistical_physics/statistical_physics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class subformulary:
    """
    Sub formulary class.
    
    Define global symbols in the outer class.
    """
    def __init__(self):
        self.Z_Ideal_Gas = V**N/factorial(N)*(2*pi*m*kB*T/h**2)**(3*N/2)
        self.Z_Ideal_Gas_beta = V**N/(factorial(N)*h**(3*N))*(2*m*pi/beta)**(3*N/2)
