# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
methods.py
Created on Fri Mar 11 12:53:36 2022

Find and replace template with desired class name.

SymPy 1.10.1 documentation » Reference Documentation » Matrices » Vector

"""
from sympy import *
from sympy.abc import *
from sympy.diffgeom import *
from sympy.diffgeom.rn import *
from sympy.diffgeom.rn import R3_r, R3_s
from sympy.vector import CoordSys3D

# Make the library modules (libsympy, libreflection, libinclude, ...) in the
# parent directory importable when this file is run directly.
import os as _os, sys as _sys
# try:
#     _libdir = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
#     if _libdir not in _sys.path:
#         _sys.path.append(_libdir)
# except NameError:
#     pass

import copy, sys, os
lstPaths = ["../../src"]
for ipath in lstPaths:
    if ipath not in sys.path:
        sys.path.append(ipath)

from libsympy import *
from libreflection import *
import libphyscon as pc
from libinclude import include_class

class methods(branch):
    """
    Displaying Tables: display(*ometh.Ynm.Table())
    """
    _name = "methods"
    
    def define_symbols(self):
        """
        Common global symbols, functions.
        a: 
        F: 
        """
        global Gw
        global C
        
        global vA,vB,vC,vD
        vA,vB,vC,vD = symbols('Abold Bbold Cbold Dbold', vector=True)
        global Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,Dx,Dy,Dz
        Ax,Bx,Cx,Dx = symbols('A_x B_x C_x D_x', real=True)
        Ay,By,Cy,Dy = symbols('A_y B_y C_y D_y', real=True)
        Az,Bz,Cz,Dz = symbols('A_z B_z C_z D_z', real=True)
        
        C         = CoordSys3D('C')
#        G         = Lambda((t,tau), Function('G')(t,tau)) # Callable Green's function.
#        Gw        = Lambda((w), Function('Gtilde')(w))    # Callable Green's tilde function.
        G         = Function('G')(t,tau)    # Incallable Green's function.
        Gw        = Function('Gtilde')(w)   # Incallable Green's tilde function.
        
        global dl
        dl = 1*C.i + 1*C.j + 1*C.k  # Differential position element.
    
    def __init__(self, class_type='default'):
        super().__init__()
        self.class_type = class_type
        self.define_symbols()
        
        # File settings
        self.input_dir  = "input/methods"
        self.output_dir = "output/methods"

        derivatives = include_class("derivatives.py", globals()) # Class definition: methods/derivatives.py
        integrals = include_class("integrals.py", globals()) # Class definition: methods/integrals.py
        defintegrals = include_class("defintegrals.py", globals()) # Class definition: methods/defintegrals.py
        Ynms = include_class("Ynms.py", globals()) # Class definition: methods/Ynms.py
                
        self.derivatives    = derivatives()        
        self.integrals      = integrals()
        self.defintegrals   = defintegrals()
        self.Ynms = self.spherical_harmonics = Ynms()
        
        subformulary = include_class("subformulary.py", globals()) # Class definition: methods/subformulary.py
        self.subformulary = subformulary()
        
        if self.class_type == "default":
            #----Green's Function Methods
            self.G  = G     # Green's function.
            self.Gw = Gw    # Green's tilde function.
            self.IFT_Gw = 1/sqrt(2*pi)*Integral(Gw*exp(I*w*(t-tau)), (w))
            # IFT_Gw = 1/sqrt(2*pi)*Integral(Gw*exp(I*w*(t-tau)), (w))
            self.IFT_Dirac_delta = 1/(2*pi)*Integral(exp(I*w*(t-tau)), (w))

            # Common text definitions.
            self.Greens_function  = self.G
            self.Greensw_function = self.Gw
            self.inverse_Fourier_transform_Gw = self.IFT_Gw
            self.inverse_Fourier_transform_Dirac_delta = self.IFT_Dirac_delta
            
            
            #----Integral Transforms
            #----> Fourier Transform
            # todo
            
            #----> Laplace Transform
            f = symbols('f')
            f = symbols('f')
            self.L = self.Laplace_transform = Lambda( (f,s,t), Integral(f*exp(-s*t), (t, S.Zero, S.Infinity)) )
            # ometh.L(exp(-a*t),s,t).doit().args[0][0]

            
            #----Vector Algebra
            self.vA = Ax*C.i + Ay*C.j + Az*C.k
            self.vB = Bx*C.i + By*C.j + Bz*C.k
            self.vC = Cx*C.i + Cy*C.j + Cz*C.k
            self.vD = Dx*C.i + Dy*C.j + Dz*C.k
        
            self.dot_product = Eq(S('C'), self.vA.dot(self.vB))
            self.dot_product_theta = Eq(S('C'), self.vA.magnitude()*self.vB.magnitude()*cos(theta))
            self.cross_product = Eq(self.vC, self.vA.cross(self.vB))
            self.cross_product_theta = Eq(S('C'), self.vA.magnitude()*self.vB.magnitude()*sin(theta))
            self.triple_scalar_product = Eq(S('D'), self.vA.dot(self.vB.cross(self.vC)))
            self.triple_vector_product = Eq(self.vD, self.vA.cross(self.vB.cross(self.vC)))
#            self.triple_vector_product = Eq(self.vD, self.vA^(self.vB^(self.vC)))
        

            []
        
    @staticmethod
    def __doc__():
        return("Document of methods class.")
        
ometh = methods()
