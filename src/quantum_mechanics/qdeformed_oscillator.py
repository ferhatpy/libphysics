# -*- coding: utf-8 -*-
"""
quantum_mechanics/qdeformed_oscillator.py

This file is not a standalone module. It is executed by
    qdeformed_oscillator = include_class("qdeformed_oscillator.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class qdeformed_oscillator(branch):
    """
    Sub class for 1D q-deformed quantum harmonic oscillator.

    oqmec.qdefho.__init__(numeric=False)
    plot_sympfunc([abs(1/sqrt(2)*oqmec.qdefho.psix(x,2,0.001,1/2).doit().n().rhs + 1/sqrt(2)*oqmec.qdefho.psix(x,6,0.001,1/2).doit().n().rhs),], (-4,4,2000) )
    plot_sympfunc([re(oqmec.qdefho.psix(x,6,0.001,1/2).doit().n().rhs),], (-4,4,400) )
    
    oqmec.qdefho.__init__(numeric=True)
    mp.plot(lambda x: mp.re(oqmec.qdefho.psix(x,6,0.001,1/2)), [-4, 4], points=400)
    
    References:
        Jafarov2010
    """
    def __init__(self, parent, numeric=False, ref={1:"Jafarov", 2:"Eremin"}[1]):
        super().__init__()
        self.name = "q-Deformed Quantum Harmonic Oscillator"
        self.reference = ref
        self.numeric = numeric
        self.qPochhammer = lambda a=a, q=q, n=n: Eq( var(f'({a};{q})_{n}'), Product(1-a*q**k, (k, 0, n-1)) )
        self.qfactorial  = lambda q=q, n=n: Eq( var(f'[{n}]!'), Product((1-q**k)/(1-q), (k, 1, n)), evaluate=False)
        self.SqX = self.squeezing_coefficient_X = Eq( S('S_X'), (2*q**(-n)/hbar)*parent.delta_x2.rhs - 1 )
        
        match self.reference:
            case "Jafarov":
                if not self.numeric:
                    self.cn = lambda n=n, q=q, l=l: Eq( var(f'c_{n}'), (2*l/pi)**(S(1)/4)*(-I)**n*q**(n/2)*self.qPochhammer(q,q,n).rhs**(-S(1)/2) )
                    self.psix = lambda x=x, n=n, q=q, l=l: (
                        Eq( var(f'psi_{n}'), self.cn(n,q,l).rhs*exp(-l*x**2)*
                           Sum( ( self.qPochhammer(q**(-n),q,k).rhs/self.qPochhammer(q,q,k).rhs )*q**(n*k-(k**2)/2)*exp(-2*I*l*(sqrt(-ln(q)/l))*x*k), (k,0,n)) ) )
                    self.En = lambda n=n, q=q: Eq( S(f'En(n, q)'), hbar*omega/2*sinh(log(q)*(n + S(1)/2)) / sinh(log(q)/2) )
                else:
                    self.cn = lambda n=1, q=0.001, l=1/2: ( (2*l/mp.pi)**(1/4)*(-mp.j)**n*q**(n/2)*mp.qp(q,q,n)**(-1/2) )
                    self.psix = lambda x, n=1, q=0.001, l=1/2: (self.cn(n,q,l) * mp.exp(-l*x**2) * 
                        mp.nsum( lambda k: ( mp.qp(q**(-n),q,k) / mp.qp(q,q,k) )*mp.power(q, n*k-(k**2)/2)*mp.expj(-2*l*(mp.sqrt(-mp.ln(q)/l))*x*k), [0,n]) )
            
            case "Eremin":
                if not self.numeric:
                    self.alpha = lambda q=q: Eq( var(rf'\alpha'), sqrt(-log(q)/2) )
                    #kaldik
                    # exp(a*Dx)f(x) = f(x+a) is used.
                    self.a = lambda q=q, f=lambda _:_ : Eq( a, (exp(-2*I*self.alpha(q).rhs*x) - exp(I*self.alpha(q).rhs*D(psix, x))*exp(-I*self.alpha(q).rhs*x)) / \
                                            (-I*sqrt(1-exp(-2*self.alpha(q).rhs**2))) ) # Lowering ladder operator. Annihilation operator.
                    self.ad= lambda q=q, f=lambda _:_ : Eq(ad, (exp( 2*I*self.alpha(q).rhs*x) - exp(I*self.alpha(q).rhs*D(psix, x))*exp( I*self.alpha(q).rhs*x)) / \
                                            ( I*sqrt(1-exp(-2*self.alpha(q).rhs**2))) ) #  # Raising ladder operator.  Creation operator.
                    self.xop  = lambda q=q, f=lambda _:_ : Eq(S('xhat'), (self.a(q).rhs + self.ad(q).rhs) /     sqrt(2))
                    self.pxop = lambda q=q, f=lambda _:_ : Eq(S('phat'), (self.a(q).rhs - self.ad(q).rhs) / (I*sqrt(2)))
                    self.prefactor = lambda x=x, n=n, q=q: exp(-x**2/2 + S(3)/2*I*self.alpha(q).rhs*x/2) / \
                        ( pi**(S(1)/4)*I**n*(1-exp(-2*self.alpha(q).rhs**2))**(n/2)*sqrt(self.qfactorial(q,n).rhs) )
                    self.sum = lambda x=x, n=n, q=q: Sum ( ( (-1)**k*self.qfactorial(q,n).rhs*exp((n-k)*2*I*self.alpha(q).rhs*x - k*self.alpha(q).rhs**2) / \
                                (self.qfactorial(q,k).rhs * self.qfactorial(q,n-k).rhs) ), (k,0,n))
                    self.psix = lambda x=x, n=n, q=q: Eq( var(f'psi_{n}'), self.prefactor(x,n,q)*self.sum(x,n,q) )
                else:
                    pass # todo
