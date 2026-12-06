# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
mechanics.py
Created on Fri Mar 11 12:48:37 2022

Important Points:
    Use diff not Derivative
    self.v = self.velocity = Eq(S('v'), diff(self.x, t, evaluate=False))
"""
from itertools import combinations_with_replacement
import matplotlib.pyplot as plt
import mpl_toolkits.mplot3d.axes3d as axes3d
from sympy import*
from sympy.abc import*
from sympy.diffgeom import *
from sympy.diffgeom.rn import *
from sympy.diffgeom.rn import R3_r, R3_s
from sympy.plotting import plot_parametric
from sympy.plotting import plot3d_parametric_line
from sympy.vector import CoordSys3D
from sympy.physics import mechanics
from sympy.physics.quantum.operator import *
from sympy.physics.quantum.qapply import *
from sympy.physics.vector import *
from sympy.utilities.iterables import iterable

from sympy import Derivative as D

# Make the library modules (libsympy, libreflection, libinclude, ...) in the
# parent directory importable when this file is run directly.
import os as _os, sys as _sys
try:
    _libdir = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
    if _libdir not in _sys.path:
        _sys.path.append(_libdir)
except NameError:
    pass

from libreflection import *
import libphyscon as pc
from libinclude import include_class

#exec(open("../src/libreflection.py").read())

class mechanics(branch):
    """

    """
    _name = "mechanics"
        
    def define_symbols(self):
        """
        Common global symbols, functions, objects.
        """
        # Integer symbols
        global i,j,n
        i,j,n     = symbols('i j n', integer=True)
        
        # Real symbols
        global C1,C2,C3 # Integration constants.
        C1,C2,C3  = symbols('C1 C2 C3')
        global alpha,beta,gamma,tau
        alpha,beta,gamma,tau = symbols('alpha beta gamma tau', real=True, positive=True)
        global g,t
        g,t = symbols('g t', real=True, positive=True)
        global p
        p = symbols('p')
        global k,m,w,w0,w1,w2,A,M 
        k,m,w,w0,w1,w2,A,M = symbols('k m w w0 w1 w2 A M', real=True, positive=True)
        global F0,m1,m2,m3,m4,m5
        F0,m1,m2,m3,m4,m5 = symbols('F0 m1 m2 m3 m4 m5', real=True, positive=True)
        global xi,xf,yi,yf,zi,zf
        xi,xf,yi,yf,zi,zf = symbols('x_i x_f y_i y_f z_i z_f', real=True)
        global x0,y0,z0,v0
        x0,y0,z0,v0 = symbols('x0 y0 z0 v0', real=True)
        
        # Function symbols
        global theta,phi
        theta,phi = [Function('theta')(t), Function('phi')(t)]
        global q,u,v
        [q,u,v] = [Function('q')(t), Function('u')(t), Function('v')(t)]
        global r,x,y,z
        r,x,y,z  = [Function('r')(t),
                    Function('x')(t), Function('y')(t), Function('z')(t)]
        global px,py,pz
        px,py,pz = [Function('p_x')(t), Function('p_y')(t), Function('p_z')(t)]
        
        # Object symbols
        global C
        C = CoordSys3D('C') # Cartesian coordinate system.
        global dr
        dr = 1*C.i + 1*C.j + 1*C.k      # Differential position element.
        global _G, _Gw
        _G  = Function('G')(t,tau)    # Incallable Green's function.
        _Gw = Function('Gtilde')(w)   # Incallable Green's tilde function.

        # Generalized / Euler-Lagrange symbols (exported on import for wildcard imports)
        global x1,x2,x3,x4,x5,  y1,y2,y3,y4,y5,  z1,z2,z3,z4,z5
        lst_funcs = ['x1','x2','x3','x4','x5',
                     'y1','y2','y3','y4','y5',
                     'z1','z2','z3','z4','z5']
        [x1,x2,x3,x4,x5,
         y1,y2,y3,y4,y5,
         z1,z2,z3,z4,z5] = [Function(ifun)(t) for ifun in lst_funcs]
        global xdot, ydot, zdot
        global pxdot, pydot, pzdot
        global q_i,p_i,q_idot,p_idot
        xdot, ydot, zdot = [Function('xdot')(t), Function('ydot')(t), Function('zdot')(t)]
        pxdot, pydot, pzdot = [Function('pdot_x')(t), Function('pdot_y')(t), Function('pdot_z')(t)]
        q_i,p_i       = [Function('q_i')(t), Function('p_i')(t)]  # Generalized coordinates
        q_idot,p_idot = [Function('qdot_i')(t), Function('pdot_i')(t)] 
        
        """
        class_type specific global symbols, functions, objects.
        """ 
        if self.class_type in ["scalar"]:
            pass
            
        if self.class_type in ["vectorial"]:
            # rx   = Function('r_x', real=True)(t) # Possible time dependent definition.
            pass
        
        # Common definitions.
        if self.class_type in ["scalar", "vectorial"]:
            # G         = Lambda((t,tau), Function('G')(t,tau)) # Callable Green's function.
            # Gw        = Lambda((w), Function('Gtilde')(w))    # Callable Green's tilde function.
            pass
        
        if self.class_type in ["analytical"]:
#           u = IndexedBase('u')     # Generates an error.
#           f = Function('f')(u[n],x)
            global f,H,L,T,V
            f       = Function('f')(u,t)
            H,L,T,V = [Function('H')(q_i,p_i,t),    # Hamiltonian
                       Function('L')(q_i,q_idot,t), # Lagrangian
                       Function('T')(q_i,q_idot,t), # Kinetic energy
                       Function('V')(q_i)]          # Potential enerhy
        

    def __init__(self, class_type='scalar'):
        super().__init__()
        self.class_type = class_type
        self.define_symbols()
        
        # File settings
        self.input_dir  = "input/mechanics"
        self.output_dir = "output/mechanics"
        
        subformulary = include_class("subformulary.py", globals()) # Class definition: mechanics/subformulary.py
                
        self.subformulary = subformulary()
        
        moment_of_inertia = include_class("moment_of_inertia.py", globals()) # Class definition: mechanics/moment_of_inertia.py
        self.moment_of_inertia = moment_of_inertia()

####    1) scalar        
        if self.class_type in ["scalar"]:
            scalar = include_class("scalar.py", globals()) # Class definition: mechanics/scalar.py
            self.scalar = self.sca = scalar()
            
####    2) vectorial            
        if self.class_type in ["vectorial"]:
            vectorial = include_class("vectorial.py", globals()) # Class definition: mechanics/vectorial.py
            self.vectorial = self.vec = vectorial()
        
####    3) analytical
        if self.class_type in ["analytical"]:
            analytical = include_class("analytical.py", globals()) # Class definition: mechanics/analytical.py
            self.analytical = self.ana = analytical()
        
        
        
#### --- CLASSES ---



#### Harmonic Oscillator
        oscillator = include_class("oscillator.py", globals()) # Class definition: mechanics/oscillator.py
        self.oscillator = self.osc = oscillator()
        
    @staticmethod
    def __doc__():
        return("Document of mechanics class.")
        
omech = mechanics("scalar") # Create an omech object from mechanics class.
# omech = mechanics("scalar")
