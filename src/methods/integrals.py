# -*- coding: utf-8 -*-
"""
methods/integrals.py

Definition of the class `integrals`, moved out of methods.py.

This file is not a standalone module. It is executed by
    integrals = include_class("integrals.py", globals())
at the place where the class used to be defined, in the global namespace of
methods/methods.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class integrals:
    """
    Sub Formulary Class for Integrals.
    """
    def __init__(self):
        self.name   = "Indefinite Integrals"
        # Trigonometric Functions.
        self.sin   = Eq(Integral(sin(x),x), integrate(sin(x),x))
        self.cos   = Eq(Integral(cos(x),x), integrate(cos(x),x))
        self.tan   = Eq(Integral(tan(x),x), integrate(tan(x),x))
        self.cot   = Eq(Integral(cot(x),x), integrate(cot(x),x))
        self.sec   = Eq(Integral(sec(x),x), integrate(sec(x),x))
        self.csc   = Eq(Integral(csc(x),x), integrate(sin(x),x))
        
        # Hyperbolic Functions.
        self.sinh  = Eq(Integral(sinh(x),x), integrate(sinh(x),x))
        self.cosh  = Eq(Integral(cosh(x),x), integrate(cosh(x),x))
        self.tanh  = Eq(Integral(tanh(x),x), integrate(tanh(x),x))
        self.coth  = Eq(Integral(coth(x),x), integrate(coth(x),x))
        self.sech  = Eq(Integral(sech(x),x), integrate(sech(x),x))
        self.csch  = Eq(Integral(csch(x),x), integrate(sinh(x),x))
        
        # Exponential Functions.
        self.exp   = Eq(Integral(exp(x),x), integrate(exp(x),x))
