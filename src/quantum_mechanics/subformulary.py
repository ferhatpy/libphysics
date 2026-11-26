# -*- coding: utf-8 -*-
"""
quantum_mechanics/subformulary.py

Definition of the class `subformulary`, moved out of quantum_mechanics.py.

This file is not a standalone module. It is executed by
    subformulary = include_class("subformulary.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class subformulary:
    """
    Sub formulary class.
    
    Define global symbols in the outer class.
    """
    def __init__(self, class_type):
        if class_type in ["position_space"]:
            self.Icm_sphere = S(2)/5*M*r**2
