# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
electromagnetic.py
Created on Fri Mar 11 12:53:36 2022

"""

# Make the library modules (libsympy, libreflection, libinclude, ...) in the
# parent directory importable when this file is run directly.
import os as _os, sys as _sys
try:
    _libdir = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
    if _libdir not in _sys.path:
        _sys.path.append(_libdir)
except NameError:
    pass

import libphyscon as pc
from sympy.abc import *
from sympy import*
from sympy.integrals.transforms import inverse_fourier_transform
from sympy.assumptions.assume import global_assumptions
from sympy.assumptions import assuming, Q, ask
from sympy.diffgeom import *
from sympy.diffgeom.rn import *
from sympy.vector import CoordSys3D
from sympy import latex

from libsympy import *
from libreflection import *
from libinclude import include_class

class electromagnetics(branch):
    """

    """
    _name = "electromagnetics"
    
    def define_symbols(self, class_type):
        """
        Common global symbols, functions.
        """
        
        global eps0,mu0,w,theta
        global vE,vB,vA,vS
        vE,vB,vA,vS = symbols('Ebold Bbold Abold Sbold', vector=True)
        [eps0,mu0,w,theta]   = symbols('epsilon_0 mu_0 w theta', positive=True, real=True)
        
        """
        class_type specific global symbols, functions, objects.
        """ 
        if self.class_type in ["cartesian"]:
            global C
            global Ex,Bx,Ax,Sx, Ey,By,Ay,Sy, Ez,Bz,Az,Sz
            
            C           = CoordSys3D('C')
            Ex,Bx,Ax,Sx = symbols('E_x B_x A_x S_x', real=True)
            Ey,By,Ay,Sy = symbols('E_y B_y A_y S_y', real=True)
            Ez,Bz,Az,Sz = symbols('E_z B_z A_z S_z', real=True)
        
        
    def __init__(self, class_type='cartesian', medium={1:"vacuum", 2:"material"}[1]):
        super().__init__()
        self.class_type = class_type
        self.medium = medium
        self.define_symbols(class_type)
                
        subformulary = include_class("subformulary.py", globals()) # Class definition: electromagnetic/subformulary.py
        self.subformulary = subformulary()
        
        if self.medium == "vacuum":
            self.vE = Ex*C.i + Ey*C.j + Ez*C.k
            self.vB = Bx*C.i + By*C.j + Bz*C.k
            self.vA = Ax*C.i + Ay*C.j + Az*C.k
            self.vS = Sx*C.i + Sy*C.j + Sz*C.k

            self.Maxwell_rotE = Eq(UnevaluatedExpr(Del().cross(self.vE)), -Derivative(self.vB, t))
            self.Maxwell_rotB = Eq(UnevaluatedExpr(Del().cross(self.vB)), mu0*eps0*Derivative(self.vE, t))
            self.Maxwell_divE = Eq(UnevaluatedExpr(Del().dot(self.vE)), 0)
            self.Maxwell_divB = Eq(UnevaluatedExpr(Del().dot(self.vB)), 0)

            self.Maxwell_rotE2 = Eq(UnevaluatedExpr(curl(self.vE, doit=False)), -Derivative(self.vB, t))
            self.Maxwell_rotB2 = Eq(UnevaluatedExpr(curl(self.vB, doit=False)), mu0*eps0*Derivative(self.vE, t))
            self.Maxwell_divE2 = Eq(UnevaluatedExpr(gradient(self.vE, doit=False)), 0)
            self.Maxwell_divB2 = Eq(UnevaluatedExpr(gradient(self.vB, doit=False)), 0)

            self.Maxwell_Faraday_Law = self.Maxwell_rotE
            self.Ampere_Law          = self.Maxwell_rotB
            self.GaussLaw            = self.Maxwell_divE
            self.GaussLaw_for_B      = self.Maxwell_divB     
    
    @staticmethod
    def __doc__():
        return("Document of <template> class.")
        
oemt = electromagnetics()