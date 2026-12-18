# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
quantum_optics.py
Created on Fri Mar 11 12:53:36 2022

"""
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

import libphyscon as pc
from sympy.abc import *
from sympy import*

from libsympy import *
from libreflection import *
from libinclude import include_class
from electromagnetic import *
from quantum_mechanics import *

class quantum_optics(branch):
    """

    """
    _name = "quantum_optics"
    
    def define_symbols(self):
        """
        Common global symbols, functions.
        """
        
        # Scalar Symbols
        global x,y,z,t,w,theta,V,k
        global eps0,mu0
        global E0,B0
        x,y,z = symbols('x y z', real=True)
        t = symbols('t', real=True, positive=True)
        V = symbols('V', real=True, positive=True)
        k = symbols('k', real=True, nonzero=True)
        [eps0,mu0,w,theta]   = symbols('epsilon_0 mu_0 w theta', positive=True, real=True)
        E0, B0 = symbols('E_0 B_0', real=True)
        
        
        # Vector Symbols
        global vr,vE,vB,vA,vS
        vr = symbols('rbold', vector=True)
        vE,vB,vA,vS = symbols('Ebold Bbold Abold Sbold', vector=True)
        
        
        # Function Symbols
        global q,p
        q,p       = [Function('q')(t), Function('p')(t)]  # Generalized coordinates
        
        
        """
        class_type specific global symbols, functions, objects.
        """ 
        if self.class_type in ["cartesian"]:
            global C
            global Ex,Bx,Ax,Sx, Ey,By,Ay,Sy, Ez,Bz,Az,Sz
            
            C  = CoordSys3D('C')
            vr = Eq(S('r_x')*C.i + S('r_y')*C.j + S('r_z')*C.k, x*C.i + y*C.j + z*C.k)
            
            Ex,Bx,Ax,Sx = symbols('E_x B_x A_x S_x', real=True)
            Ey,By,Ay,Sy = symbols('E_y B_y A_y S_y', real=True)
            Ez,Bz,Az,Sz = symbols('E_z B_z A_z S_z', real=True)
            vE = Ex*C.i + Ey*C.j + Ez*C.k
            vB = Bx*C.i + By*C.j + Bz*C.k
            vA = Ax*C.i + Ay*C.j + Az*C.k
            vS = Sx*C.i + Sy*C.j + Sz*C.k
        
        x = Function('x')(t)
        U  = Function('U')(T)  # Function is accesible out of the module.
        _U = Function('U')(T)  # Function is not accesible out of the module.
    
    def __init__(self, class_type='cartesian'):
        super().__init__()
        self.class_type = class_type
        self.define_symbols()
        
        subformulary = include_class("subformulary.py", globals()) # Class definition: quantum_optics/subformulary.py
        self.subformulary = subformulary()
        
        self.q = q
        self.p = p
        
        if self.class_type == "cartesian":
            self.Esingle_mode = Eq(Symbol(r'E_{x}(z,t)'), sqrt(2*w**2/(V*eps0))*q*sin(k*z))
            self.Bsingle_mode = Eq(Symbol(r'B_{y}(z,t)'), mu0*eps0/k*sqrt(2*w**2/(V*eps0))*Derivative(q,t)*cos(k*z))
            self.Hsingle_mode = Eq(Symbol('H'), S(1)/2*Integral(eps0*self.Esingle_mode.rhs**2 + self.Bsingle_mode.rhs**2/mu0, (x,0,L), (y,0,L), (z,0,L)))
            self.H            = Eq(Symbol('H'), S(1)/2*Integral(eps0*vE.dot(vE) + vB.dot(vB)/mu0, (x), (y), (z)))
            self.aop          = oqmec.qho.a
            self.adop         = oqmec.qho.ad
            self.aop_t        = lambda t=t:Eq(Operator(r'\hat{a}(t)'), self.aop*exp(-I*w*t))        # (2.21)
            self.adop_t       = lambda t=t:Eq(Operator(r'\hat{a}^\dagger(t)'), self.adop*exp(I*w*t))  # (2.21)
            self.Esingle_modeOp = Eq(Symbol(r'\hat{E}_x(z,t)'), E0*(self.aop + self.adop)*sin(k*z))
            self.Bsingle_modeOp = Eq(Symbol(r'\hat{B}_y(z,t)'), B0*1/I*(self.aop - self.adop)*cos(k*z))
            self.Esingle_modeOp_t = Eq(Symbol(r'\hat{E}_x(z,t)'), E0*(self.aop_t(t).rhs + self.adop_t(t).rhs)*sin(k*z))
            self.X1          = Eq(Symbol('Xhat_1'), S(1)/2*(self.aop + self.adop))
            self.X2          = Eq(Symbol('Xhat_2'), S(1)/(2*I)*(self.aop - self.adop))
            
            
    @staticmethod
    def __doc__():
        return("Document of <template> class.")
        
oqopt = quantum_optics()
