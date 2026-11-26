# -*- coding: utf-8 -*-
"""
methods/derivatives.py

Definition of the class `derivatives`, moved out of methods.py.

This file is not a standalone module. It is executed by
    derivatives = include_class("derivatives.py", globals())
at the place where the class used to be defined, in the global namespace of
methods/methods.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class derivatives:
    """
    Sub Formulary Class for Derivatives.
    
    ometh.cderivatives.cosh.replace(u,x**2).rhs.doit()
    """
    global u 
    u = Function('u')(x)
    
    def __init__(self):
        self.name   = "Derivatives"
        
        # Trigonometric Functions.
        self.sin   = Eq(Derivative(sin(u),x), sin(u).diff(x))
        self.cos   = Eq(Derivative(cos(u),x), cos(u).diff(x))
        self.tan   = Eq(Derivative(tan(u),x), tan(u).diff(x))
        self.cot   = Eq(Derivative(cot(u),x), cot(u).diff(x))
        self.sec   = Eq(Derivative(sec(u),x), sec(u).diff(x))
        self.csc   = Eq(Derivative(csc(u),x), csc(u).diff(x))
        
        # Hyperbolic Functions.
        self.sinh  = Eq(Derivative(sinh(u),x), sinh(u).diff(x))
        self.cosh  = Eq(Derivative(cosh(u),x), cosh(u).diff(x))
        self.tanh  = Eq(Derivative(tanh(u),x), tanh(u).diff(x))
        self.coth  = Eq(Derivative(coth(u),x), coth(u).diff(x))
        self.sech  = Eq(Derivative(sech(u),x), sech(u).diff(x))
        self.csch  = Eq(Derivative(csch(u),x), csch(u).diff(x))
