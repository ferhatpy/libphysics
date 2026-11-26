# -*- coding: utf-8 -*-
"""
optics/subformulary.py

Definition of the class `subformulary`, moved out of optics.py.

This file is not a standalone module. It is executed by
    subformulary = include_class("subformulary.py", globals())
at the place where the class used to be defined, in the global namespace of
optics/optics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class subformulary:
    """
    Sub formulary class.
    
    Define global symbols in the outer class.
    """
    def __init__(self):
        self.rect = Lambda(x, Piecewise( (1, abs(x)<=0.5), (0, True) ))
