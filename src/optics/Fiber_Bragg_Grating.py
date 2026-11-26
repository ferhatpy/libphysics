# -*- coding: utf-8 -*-
"""
optics/Fiber_Bragg_Grating.py

Definition of the class `Fiber_Bragg_Grating`, moved out of optics.py.

This file is not a standalone module. It is executed by
    Fiber_Bragg_Grating = include_class("Fiber_Bragg_Grating.py", globals())
at the place where the class used to be defined, in the global namespace of
optics/optics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class Fiber_Bragg_Grating(branch):
    """
    Fiber Bragg Grating formulas from Ajoy Ghatak's Optics (Appendix C)
    """
    global Gamma, lambda_B, lambda_0, lambda_, n0, Delta_n
    Gamma, lambda_B, lambda_0, lambda_, n0, Delta_n = symbols('Gamma lambda_B lambda_0 Lambda n_0 Delta_n')           
    
    def __init__(self):
        super().__init__()
        self.name = "Fiber Bragg Grating"
        
        # Fundamental parameters
        self.lambda_B = self.Bragg_wavelength = Eq(lambda_B, 2*lambda_*n0)
        self.kappa = self.coupling_coefficient = Eq(kappa, (pi*Delta_n)/lambda_0)
        self.Gamma = Eq(Gamma, 4*pi*n0*(1/lambda_0 - 1/lambda_B))
        self.alpha = Eq(alpha, sqrt(kappa**2 - Gamma**2/4))
        # Ajoy Ghatak uses the word reflectivity instead of reflectance. Hecht uses reflectance.
        self.R = self.Reflectance = Eq( S('R'), kappa**2*sinh(alpha*L)**2 / (kappa**2*cosh(alpha*L)**2 - Gamma**2/4) ) # Ghatak2009 Appendix C Eq.3
        self.R_peak = Eq(S('R_peak'), tanh(pi*Delta_n*L/lambda_B)**2)
            
    @staticmethod
    def __doc__():
        return "Sub class with Fiber Bragg Grating formulas from Ajoy Ghatak's Optics"
