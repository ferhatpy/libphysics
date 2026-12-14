# -*- coding: utf-8 -*-
"""
quantum_mechanics/hydrogen.py

This file is not a standalone module. It is executed by
    hydrogen = include_class("hydrogen.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class hydrogen(branch):
    """
    Sub class for Hydrogen-like atom.
    References:
    - Wikipedia Hydrogen-like atom.
    """
    global e
    e = symbols('e', positive=True, real=True)
    
    def __init__(self, parent):
        super().__init__()
        self.name = "Hydrogen-like atom"
        Z = symbols('Z', positive=True)  # atomic number; the global Z is sympy's quantum ZOp
        self.a0 = self.bohr_radius = S('a_0')
        self.mu = m_N*m_e/(m_N+m_e)
        self.a_mu = Eq(S('a_mu'), Eq(4*pi*eps0*hbar**2/(self.mu*e**2), m_e/self.mu*self.a0))
        self.Rnl = lambda n=n, l=l, r=r, Z=1:Eq( S(f'R_{n}{l}(r)'), sqrt((2*Z/(n*self.a_mu.lhs))**3*factorial(n-l-1)/(2*n*factorial(n+l)))*exp(-Z*r/(n*self.a_mu.lhs))*(2*Z*r/(n*self.a_mu.lhs))**l*assoc_laguerre(n-l-1, 2*l+1, 2*Z*r/(n*self.a_mu.lhs)) )
        self.psi = lambda n=n, l=l, m=m, r=r, Z=1, phi=phi, theta=theta:Eq(S(f'psi_{n}{l}{m}({r},{phi},{theta})'), self.Rnl(n,l,r,Z).rhs*Ynm(l,m,theta,phi))
        self.V  = Eq(S('V(r)'), -1/(4*pi*eps0)*Z*e**2/r)
        self.En = lambda n=n, Z=Z:Eq(S(f'E_{n}'), -(Z**2*self.mu*e**4/(32*pi**2*eps0**2*hbar**2))/n**2)
        """
        todo write from Griffiths
        self.exp_invr 
        self.exp_invr2
        self.KramersRelation
        """
        
        # todo make a table Rnl functions.
        """
        def table_func(func, kwargs*=[]):
            # table_func(oqmec.hydrogen.Rnl, kwargs*=[]):
            res = []
            return res
        """
        
        # SymPy based properties.
        self.psi_sy = lambda n=n, l=l, m=m, r=r, phi=phi, theta=theta:Eq(S(f'psi_{n}{l}{m}({r},{phi},{theta})'), Psi_nlm(n,l,m,r,phi,theta))
#                    self.V = Eq(V, S(1)/2*m*w**2*self.x2op.rhs) todo
#                    self.H = Eq(H, simplify(self.p2op.rhs/(2*m) + self.V.rhs)) todo
        self.R_nl_sy = lambda n=n, l=l, r=r, Z=1:Eq(S(f'R_{n}{l}(r)'), R_nl(n, l, r, Z))
        self.E_nZ_sy = lambda n=n, Z=Z:Eq(S(f'En({n},{Z})'), E_nl(n,Z))
        self.E_nl_dirac_sy = lambda n=n, l=l, s=True, Z=1:Eq(S(f'En_dirac({n},{l},{s},{Z})'), E_nl_dirac(n, l, spin_up=s, Z=Z, c=137.035999037000))
