# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
quantum_mechanics.py
Created on Fri Mar 11 12:53:36 2022

"""
# from abc import ABC, abstractmethod
import mpmath as mp

from sympy.abc import *
from sympy import *
from sympy import Derivative as D
from sympy.assumptions import assuming, Q, ask
from sympy.assumptions.assume import global_assumptions
from sympy.diffgeom import *
from sympy.diffgeom.rn import *
from sympy.integrals.manualintegrate import manualintegrate, integral_steps
#from sympy.integrals.rubi.utility_function import Simplify
from sympy.integrals.transforms import inverse_fourier_transform
from sympy.physics.hydrogen import * # Hydrogen Atom
from sympy.physics.quantum import *
from sympy.physics.quantum.cartesian import *
from sympy.physics.quantum.constants import * # hbar etc.
from sympy.physics.quantum.cg import *
from sympy.physics.quantum.dagger import Dagger
from sympy.physics.quantum.operator import *
from sympy.physics.quantum.qapply import *
from sympy.physics.quantum.represent import *
from sympy.physics.quantum.sho1d import *
from sympy.physics.quantum.spin import *
from sympy.physics.quantum.state import *
from sympy.physics.paulialgebra import *
from sympy.physics.paulialgebra import Pauli, evaluate_pauli_product
from sympy.vector import CoordSys3D

# Make the library modules (libsympy, libreflection, libinclude, ...) in the
# parent directory importable when this file is run directly.
import copy, os as _os, sys as _sys
try:
    _libdir = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
    if _libdir not in _sys.path:
        _sys.path.append(_libdir)
except NameError:
    pass

from libsympy import *
from libreflection import *
from libinclude import include_class
# import libphyscon as pc

class quantum_mechanics(branch):
    """
    solve(oqmec.expX, _expX)
    """

    _name = "quantum_mechanics"

    def define_symbols(self):
        """
        Common global symbols, functions.
        a: 
        F: 
        """
        global _U
        
        # Integer symbols
        global k,k1,k2,k3,n,m
        k,k1,k2,k3 = symbols('k k1 k2 k3', integer=True)
        m,n = symbols('m n ', positive=True, integer=True)
        
        # Real symbols
        global qA,qB,xA,xB,yA,yB,pA,pB
        qA, qB = symbols('q_A q_B', real=True)
        xA, xB = symbols('x_A x_B', real=True)
        yA, yB = symbols('y_A y_B', real=True)
        pA, pB = symbols('p_A p_B', real=True)
        
        # Real symbols
        global eps0
        eps0 = symbols('varepsilon_0', real=True, positive=True)
        global A,a,b
        A,a,b = symbols('A a b', real=True, positive=True)
        global m_,r,w,t
        m_,r,w,t = symbols('m r w t', real=True, positive=True, nonzero=True) # m_: mass, r: radial coordinate
        # Mass of electron, proton, neutron, nucleus.
        global m_e,m_p,m_n,m_N
        m_e,m_p,m_n,m_N = symbols('m_e m_p m_n m_N', real=True, positive=True)
        global x,y,z, xmin, xmax, xAmin, xBmin, xAmax, xBmax
        x,y,z = symbols('x y z', real=True)
        xmin, xmax = symbols('x_{min} x_{max}', real=True)
        xAmin, xAmax = symbols('x_{Amin} x_{Amax}', real=True)
        xBmin, xBmax = symbols('x_{Bmin} x_{Bmax}', real=True)
        global pmin, pmax
        pmin, pmax = symbols('p_{min} p_{max}', real=True)
        global B0,V0
        B0,V0 = symbols('B_0 V_0', real=True)
        global vA,vB,vC,vDD
        vA,vB,vC,vDD = symbols('A B C D', vector=True)
        global Ax,Ay,Az,Bx,By,Bz,Cx,Cy,Cz,Dx,Dy,Dz
        Ax,Bx,Cx,Dx = symbols('A_x B_x C_x D_x', real=True)
        Ay,By,Cy,Dy = symbols('A_y B_y C_y D_y', real=True)
        Az,Bz,Cz,Dz = symbols('A_z B_z C_z D_z', real=True)
        
        # Numerical values
        global total
        
        # Function symbols
        global f
        f = Function('f')
        U = Function('U')(T)  # Function is accesible out of the module.
        _U = Function('U')(T) # Function is not accesible out of the module.
        global En, En0,  psi0b, psi0k
        psi0b, psi0k = [lambda n=n:Bra(f"psi_{n}^0"), lambda n=n:Ket(f"psi_{n}^0")]
        En  = lambda n=n: Function(var(f'E_{n}'))(n) # A callable function.
        En0 = lambda n=n: Eq(S(f'E_{n}'), Function(var(f'E_{n}^0'))(n)) # A callable function.
        # En0 = lambda n=n: Eq(S(f'E_{n}'), Function(var('E_n^0'))(n)) # A callable function.

        # Object symbols
        global C
        C = CoordSys3D('C') # Cartesian coordinate system.
        
        # Operators.
        global OOp, HOp
        OOp    = Operator('Ohat')
        HOp    = Operator('Hhat')

        """
        class_type specific global symbols, functions, objects.
        """ 
        if self.class_type in ["position_space"]:
            # Operators
            global Hp, XA, XB
            Hp = Operator('Hprime') # Perturbation onto Hamiltonian
            XA, XB = (XOp('X_A'), XOp('X_B'))
            
            global psib, psik, nb, nk, phi
            global Psi, psi, psix, psixt, PsiSph, psiSph
            global phik
            global V
            psib, psik, nb, nk = [Bra('psi'), Ket('psi'), Bra('n'), Ket('n')]
            Psi    = Function('Psi')(x,y,z,t)
            psi    = Function('psi')
            psix   = Function('psi')(x)
            psixt  = Function('psi')(x,t)
            phik   = Function('phi')(k)
            PsiSph = Function('Psi')(r,theta,phi,t)
            psiSph = Function('psi')(r,theta,phi)
            V      = Function('V')(x,y,z)
            
        if self.class_type in ["momentum_space"]:
            phi  = Function('phi')(k)

    def __init__(self, class_type='position_space'):
        """
        class_type = \
        {1:"position_space",
         2:"momentum_space"}
        """
        super().__init__()
        self.class_type = class_type
        self.define_symbols()
        
        # File settings
        self.input_dir  = "input/quantum_mechanics"
        self.output_dir = "output/quantum_mechanics"
        
        subformulary = include_class("subformulary.py", globals()) # Class definition: quantum_mechanics/subformulary.py
        self.subformulary = subformulary(self.class_type)
        
        
#### POSITION SPACE
        if self.class_type in ["position_space"]:
            """
            Examples:
            =========
            Do not use Lambda of sympy it requires definifion of fx. (NameError: name 'fx' is not defined)
            
            oqmec.Psi = oqmec.hydrogen.psi_sy(1,0,0).rhs
            oqmec.exp_fxSph(1/r).doit()
            """
            self.psib, self.psik = [psib, psik] 
            self.Psi = Psi
            self.psi = psi
            self.psix = psix
            self.V = V
            self.normalization   = Eq(Integral(conjugate(self.Psi)*self.Psi, (x,xmin,xmax)), 1)
            self.normalizationXP = Eq(Integral(conjugate(self.Psi)*self.Psi, (x,xmin,xmax), (p,pmin,pmax)), 1)
            self.cn = Eq(var(r'c_n'), Integral(conjugate(self.psix)*f(x), (x,xmin,xmax)))
            self.psicn = Eq(S(r'psi(x,t)'), Sum(self.cn.rhs*f(x)*exp(-I*En()*t), (n,1,oo)))

#### Operator Definitions
            """
            Examples:
            ========
            [x, px] = i*hbar          -> Commutator(oqmec.XOp.rhs, oqmec.PxOp.rhs).doit()
            [x, px^2] = 2*i*hbar*px   -> Commutator(XOp(), PxOp()**2).expand(commutator=True).doit()
                                      -> Commutator(oqmec.XOp.rhs, oqmec.PxOp.rhs**2).expand(commutator=True).doit()
                                      -> Commutator(oqmec.XOp.rhs, oqmec.Px2Op.rhs).expand(commutator=True).doit()
            [x, px^5] = 5*i*hbar*px^4 -> Commutator(oqmec.XOp.rhs, oqmec.PxnOp(5).rhs).expand(commutator=True).doit()
                                    
            oqmec.px.subs(Psi, x**2).doit()
            oqmec.px.subs({oqmec.Psi:x**2}).doit()
            oqmec.px.replace(Psi, x**2).doit()
            oqmec.px.xreplace({oqmec.Psi:x**2}).doit()  psi=x**2 --> px=-2*hb*I*x
            
            oqmec.pxop.xreplace({oqmec.Psi:x**2}).doit()
            oqmec.pxop.subs({oqmec.Psi:x**2}).doit()
            oqmec.pxop.rhs.subs({Psi:x**2}).doit()
            qapply(oqmec.pxop).subs({Psi:x**2}).doit()
            
            oqmec.JxSph.replace(psiSph, Ynm(1,1,theta,phi)).doit().expand(func=True)
            """
####----> Position operator.
            self.xop    = Eq(var(r'\hat{x}'), Operator('x'))
            self.XOp    = Eq(var(r'\hat{x}'), XOp())
            self.YOp    = YOp()
            self.ZOp    = ZOp()
            
####----> Momentum operator.       
            self.px     = Eq(var(r'\hat{p}_x'),  -I*hbar*D(self.Psi, x)) 
            self.py     = Eq(var(r'\hat{p}_y'),  -I*hbar*D(self.Psi, y))
            self.pz     = Eq(var(r'\hat{p}_z'),  -I*hbar*Derivative(self.Psi, z))
            self.px2    = Eq(var(r'\hat{p}_x^2'), (-I*hbar)**2*D(self.Psi, x, 2))
            self.pxop   = Eq(var(r'\hat{p}_x'),   DifferentialOperator(-I*hbar*D(self.Psi, x), self.Psi).expr)
            self.px2op  = Eq(var(r'\hat{p}^2_x'), DifferentialOperator(-I*hbar*D(self.pxop.rhs, x), self.Psi).expr)
            # todo ERROR in DifferantialOperator application

####----> Various operators.
            self.OOp    = Operator('Ohat')
            self.HOp    = Operator('Hhat')
            
####----> Translation operator.
            """
            todo
            >>> f = Function('f')
            >>> x = Symbol('x')
            >>> d = DifferentialOperator(1/x*Derivative(f(x), x), f(x))
            >>> w = Wavefunction(x**2, x)
            >>> d.function
            f(x)
            >>> d.variables
            (x,)
            >>> qapply(d*w)
            Wavefunction(2, x)
            """
            self.TOp2   = lambda f=psix: DifferentialOperator(1/x*Derivative(f, x), f) # oqmec.TOp(x**2).doit().expr
            self.TOp    = lambda f=psix: DifferentialOperator(exp(Derivative(f, x)), f) # oqmec.TOp(x**2).doit().expr
            self.TOp22  = exp(diff(self.psix, x))
            self.TOp3   = DifferentialOperator(exp(DifferentialOperator(Derivative(self.psix, x), self.psix).expr))
            

#### Operator Definitions via SymPy sympy.physics.quantum.operator
            """
            operators_to_state(XOp())
            state_to_operators(PxKet)
            """
            self.PxOp  = Eq(var(r'\hat{p}_x'), PxOp())
            self.Px2Op = Eq(var(r'\hat{p}^2_x'), PxOp()**2)
            self.PxnOp = lambda n=n: Eq(var(rf'\hat{p}^{n}_x'), PxOp()**n)


#### Expectation Values
####----> 1D Generic expectation value calculation routine for a given operator fx.
            self.exp_fx    = lambda fx: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx*self.Psi, (x,xmin,xmax)))
            self.exp_fx2   = lambda fx: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx**2*self.Psi, (x,xmin,xmax)))
            self.exp_fxSph = lambda fx: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx*self.Psi*r**2*sin(theta), (r,0,oo), (phi,0,2*pi), (theta,0,pi)))
            self.exp_fxSphR= lambda fx: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx*self.Psi*r**2*4*pi, (r,0,oo))) # 4*pi comes from solid angle.
            self.delta_fx  = lambda fx: Eq(var(r'\Delta{'+str(fx)+'}='+str(fx)+r'-\langle{'+str(fx)+r'}\rangle'), \
                                           sqrt(self.exp_fx2(fx).rhs - self.exp_fx(fx).rhs**2), evaluate=False)
            self.delta_fx2 = lambda fx: Eq(var(r'(\Delta{'+str(fx)+'})^2=('+str(fx)+r'-\langle{'+str(fx)+r'}\rangle)^2'), \
                                           (self.exp_fx2(fx).rhs - self.exp_fx(fx).rhs**2), evaluate=False)
####----> 2D Generic expectation value calculation routine for a given operator fx.
            self.exp_fx_2D = lambda fx, xA, xB: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx*self.Psi, (xA,xAmin,xAmax), (xB,xBmin,xBmax)), evaluate=False)
            self.exp_fx2_2D= lambda fx, xA, xB: Eq(var(r'\langle{'+str(fx)+r'}\rangle'), Integral(conjugate(self.Psi)*fx**2*self.Psi, (xA,xAmin,xAmax), (xB,xBmin,xBmax)), evaluate=False)
            self.delta_fx2_2D_commuting= lambda fxA, fxB:\
                Eq( var(r'\langle(\Delta{X_{AB}})^2\rangle'),\
                   S(1)/2*( self.exp_fx2_2D(fxA, xA, xB).rhs - self.exp_fx_2D(fxA, xA, xB).rhs**2 + self.exp_fx2_2D(fxB, xA, xB).rhs - self.exp_fx_2D(fxB, xA, xB).rhs**2 ) + self.exp_fx_2D(fxA*fxB, xA, xB).rhs - (self.exp_fx_2D(fxA, xA, xB).rhs*self.exp_fx_2D(fxB, xA, xB).rhs) )
            self.ibrahim_delta_fx2_2D_commuting= lambda fxA, fxB:\
                Eq( var(r'\langle(\Delta{X_{AB}})^2\rangle'),\
                   S(1)/2*( self.exp_fx2_2D(fxA, xA, xB).rhs + self.exp_fx2_2D(fxB, xA, xB).rhs) - self.exp_fx_2D(fxA*fxB, xA, xB).rhs + (self.exp_fx_2D(fxA, xA, xB).rhs*self.exp_fx_2D(fxB, xA, xB).rhs) )
####----> 1D Expectation value of position.   
            self.exp_x    = Eq(var(r'\langle{x}\rangle'),   integrate(conjugate(self.Psi)*x*self.Psi, (x,xmin,xmax)))
            self.exp_x2   = Eq(var(r'\langle{x^2}\rangle'), Integral(conjugate(self.Psi)*x**2*self.Psi, (x,xmin,xmax)))
            self.delta_x  = Eq(var(r'\Delta{x}=x-\langle{x}\rangle'), sqrt(self.exp_x2.rhs - self.exp_x.rhs**2))
            self.delta_x2 = Eq(var(r'(\Delta{x})^2=\langle{x^2}\rangle-\langle{x}\rangle^2'), self.exp_x2.rhs - self.exp_x.rhs**2)
####----> 1D Expectation value of position in operator notation.
            self.exp_xop   = Eq(var(r'\langle{x}\rangle'),   Integral(conjugate(self.Psi)*qapply(x*self.Psi), (x,xmin,xmax)))
            self.exp_x2op  = Eq(var(r'\langle{x^2}\rangle'), Integral(conjugate(self.Psi)*qapply(x**2*self.Psi), (x,xmin,xmax)))
            self.delta_xop = Eq(var(r'\Delta{x}'), sqrt(self.exp_x2op.rhs - self.exp_xop.rhs**2))
            self.delta_x2op= Eq(var(r'(\Delta{x})^2'), self.exp_x2op.rhs - self.exp_xop.rhs**2)
####----> 1D Expectation value of momentum.        
            self.exp_px  = Eq(var(r'\langle{p_x}\rangle'),   Integral(conjugate(self.Psi)*self.px.rhs,  (x,xmin,xmax)))
            self.exp_px2 = Eq(var(r'\langle{p_x^2}\rangle'), Integral(conjugate(self.Psi)*self.px2.rhs, (x,xmin,xmax)))
            self.delta_px  = Eq(var(r'\Delta{p_x}'), sqrt(self.exp_px2.rhs - self.exp_px.rhs**2))
            self.delta_px2 = Eq(var(r'(\Delta{p_x})^2'), self.exp_px2.rhs - self.exp_px.rhs**2)
            self.delta_xp  = self.uncertainity_xp = Eq(var(r'\Delta{x}\Delta{p_x}'), self.delta_x.rhs*self.delta_px.rhs)
####----> 1D Expectation value of momentum in operator notation.
            self.exp_pxop  = Eq(var(r'\langle{\hat{p}_x}\rangle'),   Integral(conjugate(self.Psi)*self.pxop.rhs,  (x,xmin,xmax)))
            self.exp_px2op = Eq(var(r'\langle{\hat{p}_x^2}\rangle'), Integral(conjugate(self.Psi)*self.px2op.rhs, (x,xmin,xmax)))
            self.delta_pxop  = Eq(var(r'\Delta{p_x}'), sqrt(self.exp_px2op.rhs - self.exp_pxop.rhs**2))
            self.delta_px2op = Eq(var(r'(\Delta{p_x})^2'), self.exp_px2op.rhs - self.exp_pxop.rhs**2)
####----> Covariance of operators.
            # todo write general definition from wikipedia
            self.cov_Op_general_re_bk = lambda OpA=Operator('X_{A}'), OpB=Operator('X_{B}'): \
                Eq( var(rf'cov({str(OpA)}\,{str(OpB)})'), S(1)/2*qapply(psib*(OpA*OpB + OpB*OpA)*psik) - qapply(psib*OpA*psik)*qapply(psib*OpB*psik) )
            self.cov_Op_commuting_re_bk = lambda OpA=Operator('X_{A}'), OpB=Operator('X_{B}'): \
                Eq( var(rf'cov({str(OpA)}\,{str(OpB)})'), qapply(psib*(OpA*OpB)*psik) - qapply(psib*OpA*psik)*qapply(psib*OpB*psik) )
####----> Generic expectation value calculation routine for a given operator Op in <bra|ket> notation.
            self.exp_Op_bk = lambda Op=Operator('Ohat'), name=Symbol('Ohat'), bra=psib, ket=psik: \
                Eq(Symbol(rf'\langle{latex(name)}\rangle'), qapply(bra*Op*ket))
            self.delta_Op2_bk = lambda Op=Operator('Ohat'), name=Symbol('Ohat'), bra=psib, ket=psik: \
                Eq(Symbol(rf'\langle (\Delta{latex(name)})^2 \rangle'), self.exp_Op_bk(qapply(Op*Op), name, bra, ket).rhs - self.exp_Op_bk(Op, name, bra, ket).rhs**2)
            self.delta_XAB2_bk = lambda OpA=XA, OpB=XB: \
                Eq( var(r'\langle(\Delta{X_{AB}})^2\rangle'), \
                   S(1)/2*(self.delta_Op2_bk(OpA).rhs + self.delta_Op2_bk(OpB).rhs) + self.cov_Op_commuting_re_bk(OpA, OpB).rhs )
            # represent(oqmec.delta_XAB2_bk().rhs, basis=XKet())
####----> Uncertainities.
            self.delta_xop_pxop = self.uncertainity_xop_pxop  = Eq(var(r'\Delta{x}\Delta{p_x}'), self.delta_xop.rhs*self.delta_px2op.rhs)


#### ANGULAR MOMENTUM
#### ----> Orbital Angular Momentum in Cartesian Coordinates
            """
            
            """
#            self.Lx      = Eq(var('L_x'), var('L_x'))
#            self.Ly      = Eq(var('L_y'), var('L_y'))
            self.Lx,self.Ly,self.Lz = [Operator(r'\hat{L}_x'), Operator(r'\hat{L}_y'), Operator(r'\hat{L}_z')]
            self.L2      = Eq(Operator(r'\hat{L}^2'), self.Lx**2 + self.Ly**2 + self.Lz**2)
            self.Lplus   = Eq(Operator(r'\hat{L}_+'), self.Lx + I*self.Ly)
            self.Lminus  = Eq(Operator(r'\hat{L}_-'), self.Ly - I*self.Ly)
            self.J2ket   = Eq(J2*JzKet(j,m), simplify(qapply(J2*JzKet(j,m))))
            self.Jzket   = Eq(Jz*JzKet(j,m), simplify(qapply(Jz*JzKet(j,m))))
            self.Jpket   = Eq(Jplus*JzKet(j,m), simplify(qapply(Jplus*JzKet(j,m))))
            self.Jmket   = Eq(Jminus*JzKet(j,m), simplify(qapply(Jminus*JzKet(j,m))))
#### ----> Total Angular Momentum in Spherical Coordinates.
            self.JxSph    = Eq(Operator(r'\hat{J}_x'),  hbar/I*(-sin(phi)*D(psiSph, theta) - cos(phi)*cot(theta)*D(psiSph, phi)) )
            self.JySph    = Eq(Operator(r'\hat{J}_y'),  hbar/I*( cos(phi)*D(psiSph, theta) - sin(phi)*cot(theta)*D(psiSph, phi)) )
            self.JzSph    = Eq(Operator(r'\hat{J}_z'),  hbar/I*(Derivative(psiSph, phi)) )
            self.JpSph    = Eq(Operator(r'\hat{J}_+'),  hbar*exp( I*phi)*( D(psiSph, theta) + I*cot(theta)*D(psiSph, phi)) )
            self.JmSph    = Eq(Operator(r'\hat{J}_-'),  hbar*exp(-I*phi)*(-D(psiSph, theta) + I*cot(theta)*D(psiSph, phi)) )
            self.J2Sph    = Eq(Operator(r'\hat{J}^2'), -hbar**2*(1/sin(theta)*D(sin(theta)*D(psiSph, theta), theta) + 1/(sin(theta))**2*D(psiSph, phi, 2)) ) # Schwabl2007 (5.18e)
            self.L2Sph    = self.J2Sph
#### ----> Orbital Angular Momentum in Spherical Coordinates
            # Define the Laplacian in spherical coordinates todo copy to omethod
            self.laplacian_spherical = Eq(Operator(r'\nabla^2'), \
                                       (1/r**2)*D(r**2*D(psiSph, r), r) + \
                                       (1/(r**2*sin(theta)))*D(sin(theta)*D(psiSph, theta), theta) + \
                                       (1/(r**2*sin(theta)**2))*D(psiSph, phi, phi))
            self.nabla2Sph = self.laplacian_spherical

            self.prSph    = Eq(Operator(r'\hat{p}_r'), hbar/I*(1/r)*D(r*psiSph,r)) # Schwabl2007 (6.6)
            self.pr2Sph   = Eq(Operator(r'\hat{p}_r^2'), qapply(self.prSph.rhs * qapply(self.prSph.rhs*psiSph)) )
            self.p2Sph    = Eq(Operator(r'\hat{p^2}'), self.pr2Sph.rhs + (1/r**2)*self.L2Sph.rhs ) # Schwabl2007 (6.4')
            self.p2Sph2   = Eq(Operator(r'\hat{p^2}'), -hbar**2*self.nabla2Sph.rhs)
            
            '''
            def expFspherical(psi, op): todo
                    """
                    <psi|r|psi>, <psi|r^n|psi>, etc.
                    Returns expectation value of the operator, op(r,theta,phi) for given wavefunction 
                    expressed in spherical coordinates.
                    """
                    jacobi = r**2*sin(theta)
                    res = integrate(conjugate(psi)*op*psi*jacobi, (r,0,oo), (phi,0,2*pi), (theta,0,pi))
                    return(res)
            '''
            
            
            
#### ----> Spin Angular Momentum
            """
            oqmec.Sr.rhs.doit().eigenvals()
            oqmec.Sr.rhs.doit().eigenvects()
            """
            # self.sigmax   = Eq(var(r'\sigma_x'), UnevaluatedExpr(Matrix([[0,1], [1,0]])))
            self.sigmax   = Eq(var(r'\sigma_x'), UnevaluatedExpr(Matrix([[0,1], [1,0]])))
            self.sigmay   = Eq(var(r'\sigma_y'), UnevaluatedExpr(Matrix([[0,-I], [I,0]])))
            self.sigmaz   = Eq(var(r'\sigma_z'), UnevaluatedExpr(Matrix([[1,0], [0,-1]])))
#            self.Sx       = Eq(Operator(r'\hat{S}_x'), Operator(UnevaluatedExpr(Matrix([[0,1], [1,0]]))))
            self.Sx       = Eq(Operator(r'\hat{S}_x'), hbar/2*self.sigmax.rhs)
            self.Sy       = Eq(Operator(r'\hat{S}_y'), hbar/2*self.sigmay.rhs)
            self.Sz       = Eq(Operator(r'\hat{S}_z'), hbar/2*self.sigmaz.rhs)
            self.Sr       = Eq(Operator(r'\hat{S}_r'), 
                               UnevaluatedExpr(hbar/2*Matrix(
                                   [[cos(theta),            exp(-I*phi)*sin(theta)],
                                    [exp(I*phi)*sin(theta), -cos(theta)]])))
            
            
            # Spin 1/2 particle eigenvectors.
            self.sx_up    = Eq(var(r'|+x\rangle'), 1/sqrt(2)*UnevaluatedExpr(Matrix([[1],[1]])))
            self.sx_down  = Eq(var(r'|-x\rangle'), 1/sqrt(2)*UnevaluatedExpr(Matrix([[1],[-1]])))
            self.sy_up    = Eq(var(r'|+y\rangle'), 1/sqrt(2)*UnevaluatedExpr(Matrix([[1],[I]])))
            self.sy_down  = Eq(var(r'|-y\rangle'), 1/sqrt(2)*UnevaluatedExpr(Matrix([[1],[-I]])))
            self.sz_up    = Eq(var(r'|+z\rangle'), UnevaluatedExpr(Matrix([[1],[0]])))
            self.sz_down  = Eq(var(r'|-z\rangle'), UnevaluatedExpr(Matrix([[0],[1]])))

            
#### SCHRÖDINGER EQUATION
            # self.V = self.potential_energy = Function('V')(x) todo erase after tests
            self.H = Eq(S('H'), -(hbar**2)/(2*m_)*diff(self.Psi, x, 2) + self.V*self.Psi)
            self.exp_V = Eq(var(r'\langle{V}\rangle'), Integral(conjugate(self.Psi)*qapply(self.V*self.Psi), (x,xmin,xmax)))
            self.exp_T = Eq(var(r'\langle{T}\rangle'), self.exp_px2.rhs/(2*m_))
            self.exp_H = Eq(var(r'\langle{H}\rangle'), Integral(conjugate(self.Psi)*self.H.rhs, (x,xmin,xmax)))
            self.HOp_Psi = Eq(S('H'), hbar**2/(2*m_)*(DifferentialOperator(diff(self.Psi, x), self.Psi))**2 + Operator(self.V*self.Psi))
            self.SchrodingerEq = Eq(-(hbar**2)/(2*m_)*diff(self.Psi, x, 2) + self.V*self.Psi, I*hbar*diff(self.Psi, t, 1))
            self.SchrodingerEq_TI = self.SchrodingerEq_Time_Independent = Eq(-(hbar**2)/(2*m_)*diff(self.Psi,x,2) + self.V*self.Psi , En()*self.Psi)

            
#### FOURIER TRANSFORMS
            # todo look Schwabl not Griffiths
            """
            #===========================================================================
            # # todo use in Fourier Transform
            # x = XKet()
            # pprints("|x>=",x,
            #         "|x> in x-space=",rep_innerproduct(XKet(), basis = XOp()),
            #         "|x> in p-space=",rep_innerproduct(XKet(), basis = PxOp()),
            #         )
            #===========================================================================
            """
            self.FourierTransform_phi_t0 = Eq( Psi.subs(t,0), 1/(sqrt(2*pi))*Integral(phi*exp(I*k*x) , (k,-oo,oo)) )
            self.FourierTransform_Psi_t0 = Eq( phi, 1/(sqrt(2*pi))*Integral(Psi.subs(t,0)*exp(-I*k*x) , (k,-oo,oo)) )
            # fourier_transform(1/sqrt(2*pi)*npsi.expr, x, k).subs({k:k/(2*pi)})
            self.fourier_transform_psix         = Eq( phik, fourier_transform(1/sqrt(2*pi)*psix, x, k).subs({k:k/(2*pi)}))
            self.inverse_fourier_transform_phik = Eq( psix, inverse_fourier_transform(1/sqrt(2*pi)*phik*exp(-I*hbar*(k**2)*t/(2*m_)), k, x).subs({x:x/(2*pi)}))


#### COMMUTATORS
            self.commutator = lambda opA=Operator('A'), opB=Operator('B'): Eq(var(rf'[{opA}, {opB}]'), Commutator(opA, opB), evaluate=False)
            self.comxpx  = Eq(Commutator(self.XOp.rhs, self.PxOp.rhs), i*hbar)
            self.comLxLy = Eq(Commutator(self.Lx, self.Ly), i*hbar*self.Lz)
            self.comLzLx = Eq(Commutator(self.Lz, self.Lx), i*hbar*self.Ly)
            self.comLyLz = Eq(Commutator(self.Ly, self.Lz), i*hbar*self.Lx)
            self.comJxJy = Eq(Commutator(Jx, Jy), i*hbar*Jz)
            self.comJzJx = Eq(Commutator(Jz, Jx), i*hbar*Jy)
            self.comJyJz = Eq(Commutator(Jy, Jz), i*hbar*Jx)
            self.comJ2Ji = lambda i=x:Eq(Commutator(J2, {x:Jx, y:Jy, z:Jz}[i]), 0)
            self.comJzJp = Eq(Commutator(Jz, Jplus),   hbar*Jplus)
            self.comJzJm = Eq(Commutator(Jz, Jminus), -hbar*Jminus)
            self.comJpJm = Eq(Commutator(Jplus, Jminus), 2*hbar*Jz)


#### HEISENBERG EQUATION            
            self.HeisenbergEq_tindep = Eq(D(OOp, t), I/hbar*Commutator(HOp, OOp))

#### TIME EVOLUTION
            self.time_evolution_psixt_from_phik = Eq(psixt, 1/(sqrt(2*pi))*Integral(phik*exp(I*(k*x-hbar*k**2/(2*m_))) , (k,-oo,oo)))
            self.time_evolution_psixt_from_psix = Eq(psixt, 1/(sqrt(2*pi))*Integral( fourier_transform(1/sqrt(2*pi)*psix, x, k).subs({k:k/(2*pi)})*exp(I*(k*x-hbar*k**2/(2*m_))) , (k,-oo,oo) ))

            
#### PERTURBATION THEORY
#### ----> Time-independent Perturbation Theory
            """
            ND: Nondegenerate perturbation
            PT: Perturbation Theory
            
            qapply(Bra(i)*A*Ket(j))
            """
            self.Hp = Hp


#### PHASE SPACE
#### ----> Wigner Quasi-Probability Distribution Function
            """
            oqmec.Wigner1D(x**2)
            oqmec.Wigner2D(xA**2+xB**3)
            """
            self.Wigner1D = lambda psi = psi(x): \
                Eq( S(r'W(x,p)'),
                   1/(2*pi*hbar)*Integral( conjugate(psi.subs({x:x+y/2}))*psi.subs({x:x-y/2})*exp(I*p*y/hbar), (y,-oo,oo) ) ) # Agarwal2004, Eq.3
            self.Wigner2D = lambda psi = psi(xA,xB): \
                Eq( S(r'W(x_A,p_A,x_B,p_B)'),
                   1/(2*pi*hbar)**2*Integral( conjugate(psi.subs({xA:xA+yA/2, xB:xB+yB/2}))*psi.subs({xA:xA-yA/2, xB:xB-yB/2})*exp(I*(pA*yA+pB*yB)/hbar), (yA,-oo,oo), (yB,-oo,oo) ) ) # Bhatt2008, Eq.7
#### ----> 1D Squeezing Coefficients
            self.SqX = self.squeezing_coefficient_X = Eq( var(r'S_X'),\
                    (self.delta_x2.rhs -  S(1)/2*abs( Integral(conjugate(self.Psi)*self.comxpx.lhs*self.Psi, (x, xmin, xmax)) )) / (S(1)/2*abs( Integral(conjugate(self.Psi)*self.comxpx.lhs*self.Psi, (x, xmin, xmax)) )) ) 
            self.SqP = self.squeezing_coefficient_P = Eq( var(r'S_P'),\
                    (self.delta_px2.rhs - S(1)/2*abs( Integral(conjugate(self.Psi)*self.comxpx.lhs*self.Psi, (x, xmin, xmax)) )) / (S(1)/2*abs( Integral(conjugate(self.Psi)*self.comxpx.lhs*self.Psi, (x, xmin, xmax)) )) ) 
#### ----> 2D Squeezing Coefficients
            self.SqXAB = self.squeezing_coefficient_X = Eq( var(r'S_X^{AB}'),\
                    (self.delta_fx2_2D_commuting(xA, -xB).rhs / ((S(1)/4)*hbar*Abs(I*qA**n - I*qB**m)) - 1))
            
            # self.SqXAB = self.squeezing_coefficient_X = Eq( var(r'S_X^{AB}'),\
            #         (self.delta_fx2_2D_commuting(xA, -xB).rhs / ((S(1)/4)*1) - 1))
                
            # self.SqXAB = self.squeezing_coefficient_X = Eq( var(r'S_X^{AB}'),\
            #         ( (S(1)/2*\
            #            (self.exp_fx2_2D(xA,xA,xB).rhs - self.exp_fx_2D(xA,xA,xB).rhs**2 +\
            #             self.exp_fx2_2D(xB,xA,xB).rhs - self.exp_fx_2D(xB,xA,xB).rhs**2) -\
            #                self.exp_fx_2D(xA*xB,xA,xB).rhs + self.exp_fx_2D(xA,xA,xB).rhs*self.exp_fx_2D(xB,xA,xB).rhs
            #         ) \
            #          / ((S(1)/4)*hbar*Abs(I*qA**n - I*qB**m) ) - 1))

            # self.SqXAB = Eq( var(r'S_X^{AB}'),\
            #                 4*self.delta_fx2_2D_commuting(xA, xB).rhs - 1)
                
            self.ibrahim_SqXAB = self.squeezing_coefficient_X = Eq( var(r'S_X^{AB}'),\
                    (self.ibrahim_delta_fx2_2D_commuting(xA,xB).rhs/((S(1)/4)*hbar*abs(qA**n - qB**m)) - 1))

#### --- CLASSES ---

#### Hamiltonians
            Hamiltonians = include_class("Hamiltonians.py", globals()) # Class definition: quantum_mechanics/Hamiltonians.py
            self.Hamiltonians = Hamiltonians(self)
#### Bell States
            Bell = include_class("Bell.py", globals()) # Class definition: quantum_mechanics/Bell.py
            self.Bell = Bell(self)
#### Quantum Harmonic Oscillator
            quantum_harmonic_oscillator = include_class("quantum_harmonic_oscillator.py", globals()) # Class definition: quantum_mechanics/qho.py
            self.qho = self.quantum_harmonic_oscillator = quantum_harmonic_oscillator(self)
#### q-Deformed Quantum Harmonic Oscillator
            qdeformed_oscillator = include_class("qdeformed_oscillator.py", globals()) # Class definition: quantum_mechanics/qdefho.py
            self.qdefho = self.qdeformed_oscillator = qdeformed_oscillator(self)
#### Delta Function Quantum Well
            delta_quantum_well = include_class("delta_quantum_well.py", globals()) # Class definition: quantum_mechanics/dqw.py
            self.dqw = self.delta_quantum_well = delta_quantum_well(self)
#### Infinite Square Quantum Well
            infinite_quantum_well = include_class("infinite_quantum_well.py", globals()) # Class definition: quantum_mechanics/iqw.py
            self.iqw = self.infinite_quantum_well = infinite_quantum_well(self)
#### Finite Square Quantum Well            
            finite_quantum_well = include_class("finite_quantum_well.py", globals()) # Class definition: quantum_mechanics/fqw.py
            self.fqw = self.finite_quantum_well = finite_quantum_well(self)
#### Hydrogen Atom
            hydrogen = include_class("hydrogen.py", globals()) # Class definition: quantum_mechanics/hydrogen.py
            self.hydrogen = hydrogen(self)
#### Perturbation Theory
            perturbation = include_class("perturbation.py", globals()) # Class definition: quantum_mechanics/perturbation.py
            self.perturbation = perturbation(self)
            self.En_ND_PT1 = self.perturbation.En_ND_PT1
            self.psin_ND_PT1 = self.perturbation.psi1n



#### MOMENTUM SPACE
        if self.class_type in ["momentum_space"]:
            pass
        
        # Common text definitions.
        

#### GLOBAL METHODS

#### Wavefunction Methods

#### ----> Ket state to wave function convertion.
    def ket_to_wavefunction(self, n_, j_, psi0, wfpsi0, psipert):
        """
        Replaces |kets> with wavefunctions.
        
        USAGE
        =====
        wfpsi1 = lambda n: oqmec.ket_to_wavefunction(n, j, psi0, wfpsi0, psi1n.rhs)
        wfpsi1 = lambda n,j: oqmec.ket_to_wavefunction(n, j, psi0, wfpsi0, psi1n.rhs.xreplace(substitutions))
        
        n_:          Integer state quantum number.
        j_:          Integer cutoff number. For example in x^4 potential j=4.   
        psi0(n):     Unperturbed ket state with quantum number n, |n>.
        wfpsi0(n,x): Unperturbed wavefunction with quantum number n, psi(n,x),
                     exp(-x**2/2)*hermite(n, x)/(2**(n/2)*pi**(1/4)*sqrt(factorial(n)))
        psipert:     Perturbed ket state psi1n, psi2n, etc.        
        Returns:
            Perturbed wave function for given perturbed ket state.
        """
        substitutions = [(psi0(i), wfpsi0(i)) for i in Range(n_+j_+1)]
        res = simplify(psipert.xreplace({n:n_}).subs(substitutions))
        
        if self.verbose:
            libsympy.pprints(rf"|ket> <-> Wave Function Substitutions", substitutions, 
                             self.output_style)
        return res
    

#### Phase Space Methods
    """
    def Wigner2D_num(psi, xA_val, pA, xB_val, pB, hbar=1):
        prefactor = 1 / (2 * mp.pi * hbar)**2
        # Explicitly capture xA_val and xB_val to avoid symbol/function conflicts
        integrand = lambda yA, yB: (
            mp.conj(psi(xA_val + yA/2, xB_val + yB/2)) *
            psi(xA_val - yA/2, xB_val - yB/2) *
            mp.exp(1j * (pA * yA + pB * yB) / hbar)
        )
        integral = mp.quad(integrand, [-mp.inf, mp.inf], [-mp.inf, mp.inf]) # todo double quadrature gerekiyor.
        return prefactor * integral
    """

    @staticmethod
    def Wigner2D_num(psi_num, xA_val, pA, xB_val, pB, hbar=1):
        """
        Numerical 2D Wigner function:
        W(xA,pA,xB,pB)
        
        self.Wigner2D_num = lambda psi, xA, pA, xB, pB, hbar=1: (
            (1 / (2 * mp.pi * hbar)**2) * 
            mp.quad(lambda yA, yB: (
                mp.conj(psi(xA + yA / 2, xB + yB / 2)) * 
                psi(xA - yA / 2, xB - yB / 2) * 
                mp.exp(mp.j * (pA * yA + pB * yB) / hbar) ), # todo mp.expj maybe.
                [-mp.inf, mp.inf], 
                [-mp.inf, mp.inf])) # Bhatt2008, Eq.7
        """
    
        prefactor = 1 / (2 * mp.pi * hbar)**2
    
        def integrand(yA, yB):
            return (
                mp.conj(psi_num(xA_val + yA/2, xB_val + yB/2)) *
                psi_num(xA_val - yA/2, xB_val - yB/2) *
                mp.exp(1j * (pA*yA + pB*yB) / hbar)
            )
    
        integral = mp.quad(
            lambda yA: mp.quad(
                lambda yB: integrand(yA, yB),
                [-mp.inf, mp.inf]
            ),
            [-mp.inf, mp.inf]
        )
    
        return prefactor * integral


    @staticmethod
    def __doc__():
        return("Document of quantum_mechanics class.")
        
oqmec = quantum_mechanics()
oqmec.verbose = True
