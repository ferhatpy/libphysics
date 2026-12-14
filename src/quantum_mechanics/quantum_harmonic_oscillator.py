# -*- coding: utf-8 -*-
"""
quantum_mechanics/quantum_harmonic_oscillator.py

This file is not a standalone module. It is executed by
    quantum_harmonic_oscillator = include_class("quantum_harmonic_oscillator.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""
from libreflection import*
from sympy.physics.quantum import *

class quantum_harmonic_oscillator(branch):
    """
    Sub class for 1D quantum simple harmonic oscillator.
    """
    def __init__(self, parent):
        super().__init__()
        self.name = "Quantum Harmonic Oscillator"
        self.xi = Eq(S('xi'), sqrt(m_*w/hbar)*x)
        self.psi = lambda n=n: Eq(S(f'psi_{n}'), (m_*w/(pi*hbar))**(S(1)/4)*(1/sqrt((2**n)*factorial(n)))*hermite(n, xi)*exp(-xi**2/2))
        self.psix= lambda n=n: Eq(S(f'psi_{n}'), self.psi(n).rhs.subs({xi:self.xi.rhs}))
        self.ad = RaisingOp('a') # Raising ladder operator.  Creation operator.     # qapply(oqmec.qho.ad*oqmec.qho.nk())
        self.a  = LoweringOp('a')# Lowering ladder operator. Annihilation operator. # qapply(oqmec.qho.a*oqmec.qho.nk())
        self.com_a_ad = Eq(Commutator(self.a, self.ad), 1)
        self.nk = lambda n=n:SHOKet(n) # qapply(oqmec.qho.nb(n)*oqmec.qho.nk(n)).doit() -> 1
        self.nb = lambda n=n:SHOBra(n) # simplify(qapply(oqmec.qho.nb(j)*oqmec.qho.x2op.rhs*oqmec.qho.nk(k)))
        self.N = Eq(Operator('Nhat'), self.ad*self.a)
        self.px = Eq(var(r'\hat{p}_x'), DifferentialOperator(-I*hbar*D(f(x), x, 1), f(x)) )
        self.xop = Eq(S('xhat'), sqrt(hbar/(2*m_*w))*(self.ad+self.a))
        self.pop = Eq(S('phat'), I*sqrt(hbar*m_*w/2)*(self.ad-self.a))
        self.x2op = Eq(S('xhat^2'), simplify(self.xop.rhs*self.xop.rhs))
        self.p2op = Eq(S('phat^2'), simplify(self.pop.rhs*self.pop.rhs))
        self.V  = Eq(V, S(1)/2*m_*w**2*self.x2op.rhs)
        self.Vx = Eq(V, S(1)/2*m_*w**2*x**2)
        self.H = Eq(H, simplify(self.p2op.rhs/(2*m_) + self.V.rhs))
        self.Hx = Eq(H, DifferentialOperator(-hbar**2/(2*m_)*Derivative(f(x),x,2) + S(1)/2*m_*w**2*x**2*f(x), f(x)))
        self.Hop= Eq(Symbol('Hhat'), hbar*w*(self.ad*self.a + S(1)/2))
        self.En = lambda n=n:Eq(S(f'E_{n}'), (n+S(1)/2)*hbar*w)
        # todo 2.51
    
    """
    def psi(self, n=n):
        # Same as self.psix
        xi = sqrt(m_*w/hbar)*x
        return Eq(S(f'psi_{n}'), Wavefunction((m_*w/(pi*hbar))**(1/4)*(1/sqrt((2**n)*factorial(n)))*hermite(n, xi)*exp(-xi**2/2), (x,-oo, oo)).expr)
    """
