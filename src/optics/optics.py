# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
optics.py
Created on Fri Mar 11 12:53:36 2022

"""
from sympy.abc import*
from sympy import*
# Make the library modules (libsympy, libreflection, libinclude, ...) in the
# parent directory importable when this file is run directly.
import os as _os, sys as _sys
try:
    _libdir = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
    if _libdir not in _sys.path:
        _sys.path.append(_libdir)
except NameError:
    pass

from libsympy import *
from libreflection import *
import mpmath as mp
import numpy as np
import scipy as sp
import libphyscon as pc
from libinclude import include_class

class optics(branch):
    """

    """
    _name = "optics"
    
    def define_symbols(self):
        """
        Common global symbols, functions.
        a: 
        F: 
        """
        global k,m
        global x,y,z,x0,y0,z0
        global x0min,x0max,y0min,y0max
        global l,t
        global _El, Eli, _I, Uapr
        global g
        
        k,m = symbols('k m', real=True, positive=True)
        x,y,z,x0,y0,z0 = symbols('x y z x_0 y_0 z_0', nonzero=True)
        x0min,x0max,y0min,y0max = symbols('x_0min x_0max y_0min y_0max', nonzero=True)
        l,t = symbols('lambda t', real=True, positive=True)
        g = symbols('g')
        
        _El   = Function('E')(x,y,z)
        _I    = Function('I')(x,y,z)
        Eli   = Function('E_i')(x0,y0)
        Uapr  = Function('U_apr')(x0,y0)
    
    def __init__(self, class_type='default'):
        """
        a: 
        F:
            
        integrate(exp(I*k*y0**2/(2*z))*exp(-I*k*y*y0/z), y0)
        
        Fraunhofer_Diff_Int:    Fraunhofer diffraction integral.
        Fresnel_Diff_IntEx:     Fraunhofer diffraction integral expanded version.
        Fresnel_Diff_Int:       Fresnel diffraction integral.
        Fresnel_Diff_intgd:     Integrand of Fresnel diffraction integral.
        """
        super().__init__()
        self.class_type = class_type
        self.define_symbols()
        
        # File settings
        self.input_dir  = "input/optics"
        self.output_dir = "output/optics"
        
        
        subformulary = include_class("subformulary.py", globals()) # Class definition: optics/subformulary.py
        self.subformulary = subformulary() 


#### --- CLASSES ---

#### ABCD
        ABCD = include_class("ABCD.py", globals()) # Class definition: optics/ABCD.py
        self.ABCD = ABCD()
#### ABCD Ghatak
        ABCD_Ghatak = include_class("ABCD_Ghatak.py", globals()) # Class definition: optics/ABCD_Ghatak.py
        self.ABCD_Ghatak = ABCD_Ghatak() 
#### Fiber Bragg Grating
        Fiber_Bragg_Grating = include_class("Fiber_Bragg_Grating.py", globals()) # Class definition: optics/Fiber_Bragg_Grating.py
        self.Fiber_Bragg_Grating = self.FBG = Fiber_Bragg_Grating()        
#### Diffraction (Fraunhofer, Fresnel, Rayleigh-Sommerfeld)
        diffraction = include_class("diffraction.py", globals()) # Class definition: optics/diffraction.py
        self.diffraction = diffraction()
        # Short aliases kept for backward compatibility, e.g. oopti.Fresnel is oopti.diffraction.Fresnel.
        self.Fraunhofer          = self.diffraction.Fraunhofer
        self.Fresnel             = self.diffraction.Fresnel
        self.Rayleigh_Sommerfeld = self.diffraction.Rayleigh_Sommerfeld

        
    @staticmethod
    def __doc__():
        references = ["Gerhard2007, Kloos Gerhard Matrix methods for optical layout SPIE, 2007.",
                      ""]
        return("Document of optics class.")
        
oopti = optics()