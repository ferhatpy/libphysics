# -*- coding: utf-8 -*-
"""
optics/ABCD_Ghatak/ABCD_Ghatak.py

Definition of the class `ABCD_Ghatak`, moved out of optics.py.

This file is not a standalone module. It is executed by
at the place where the class used to be defined, in the global namespace of
optics/optics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""
from libreflection import *

class ABCD_Ghatak(branch):
    """
    Ghatak2009 Chapter5. The Matrix Method in Paraxial Optics.
    
    O = Object.
    I = Image.
    
    D1 = u  Distance between object O and optical element.
    D2 = v  Distance between optical element and image I.
    
    Usage:
    ======    
        det(oopti.ABCD.T().rhs.doit()) = 1
    """
    global n1, n2, R1, R2                       # Material specific parameters.
    global x1, x2, alpha1, alpha2, D1, D2       # Optic configuration parameters.
    global lambda1, lambda2
    n1, n2, R1, R2 = symbols('n_1, n_2, R_1, R_2')
    x1, x2, alpha1, alpha2, D1, D2 = symbols('x_1, x_2, alpha_1, alpha_2, D_1 D_2')
    lambda1, lambda2 = symbols('lambda_1, lambda_2')
    
    def __init__(self):
        super().__init__()
        f = symbols('f')
        self.name = "ABCD Matrix Method"
        self.lambda1 = Eq(S('lambda_1'), n1*alpha1)
        self.lambda2 = Eq(S('lambda_2'), n2*alpha2)
        self.P       = Eq(S('P'), (n2-n1)/R1)             # (29)
        self.P1      = Eq(S('P_1'), (n-1)/R1)             # ~(50)
        self.P2      = Eq(S('P_2'), (1-n)/R2)             # ~(50)
        
        self.T = lambda D1=D1, n1=n1: Eq(S('T'), 
                    UnevaluatedExpr(Matrix(((1,    0),
                                            (D1/n1, 1)))))  # (21)
        self.R = lambda n2=n2, n1=n1, R1=R1: Eq(S('R'), 
                    UnevaluatedExpr(Matrix(((1, -(n2-n1)/R1),
                                            (0,  1)))))     # (31)
        self.SM = Eq(S('SM'), 
                    UnevaluatedExpr(Matrix((( b, -a),
                                            (-d,  c)))))
        self.focal_length = self.f = Eq(1/f, a)
        self.refraction_matrix  = self.R
        self.translation_matrix = self.T
        self.system_matrix      = self.SM


        #### ----> Thick Lens
        class thick_lens(branch):
            """
            Thick Lens formulas.
            Transverse Matrix = Refraction2 * Translation * Refraction1
            """
            def __init__(self, parent):
                super().__init__()
                f = symbols('f')
                self.name = "Thick Lens"
                self.a = parent.P1.rhs + parent.P2.rhs*(1-t*parent.P1.rhs/n)
                self.b = 1 - parent.P2.rhs*t/n
                self.c = 1 - t/n
                self.d = -t/n
        
                self.transverse_matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(parent.R(1,n,R2).rhs.doit(), parent.T(t,n).rhs.doit(), parent.R(n,1,R1).rhs.doit(),
                       Matrix(((lambda1),   
                               (x1))))
                       ) # (49)
        
                self.system_matrixP1P2 = Eq(S('SM'),
                    MatMul(parent.R(1,n,R2).rhs.doit(), parent.T(t,n).rhs.doit(), parent.R(n,1,R1).rhs.doit())
                    ) # (51)
        
                self.focal_lengthP1P2 = Eq(f, parent.P1.rhs + parent.P2.rhs*(1-t*parent.P1.rhs/n) )        # (73)
                self.focal_length = Eq(f, ((n-1)*(1/R1-1/R2) + (n-1)**2*t/(n*R1*R2))**(-1) ) # (74)
                self.f = self.focal_length
        
            @staticmethod
            def __doc__():
                return "Sub class for Thick Lens."
            
        self.thick_lens = thick_lens(self)

        
        #### ----> Thin Lens
        class thin_lens(branch):
            """
            Thin Lens formulas.
            Transverse Matrix = Refraction2 * Translation * Refraction1
            """
            def __init__(self, parent):
                super().__init__()
                f = symbols('f')
                self.name = "Thin Lens"
                self.a = parent.P1.rhs + parent.P2.rhs
                self.b = 1
                self.c = 1
                self.d = 0
        
                self.transverse_matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(parent.R(1,n,R2).rhs.doit(), parent.T(t,n).rhs.doit(), parent.R(n,1,R1).rhs.doit(),
                       Matrix(((lambda1),
                               (x1))))
                       ) # (49)
        
                self.system_matrixP1P2 = Eq(S('SM'),
                    UnevaluatedExpr(Matrix(((1, -parent.P1.rhs-parent.P2.rhs), (0, 1))))
                    ) # (52)
        
                self.focal_length = Eq(f, 1/((n-1)*(1/R1 - 1/R2))) # (56)
                self.f = self.focal_length
                self.system_matrix = Eq(S('SM'),
                    UnevaluatedExpr(Matrix(((1, -1/f), (0, 1))))) # (57)
        
            @staticmethod
            def __doc__():
                return "Sub class for Thin Lens."
        
        self.thin_lens = thin_lens(self)
        
        #### ----> single_spherical_refracting_surface
        class single_spherical_refracting_surface(branch):
            """
            Single Spherical Refracting Surface.
            Image = Transverse Matrix * Object
            Transverse Matrix = Translation * Refraction * Translation
            """
            def __init__(self, parent):
                super().__init__()
                self.name = "Single Spherical Refracting Surface"
        
                self.transverse_matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(parent.T(D2,n2).rhs.doit(), parent.R().rhs.doit(), parent.T(-D1,n1).rhs.doit(), 
                              Matrix(((lambda1),
                                      (x1))))
                       ) # (37)

                self.matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(Matrix(((1 + parent.P.rhs*D1/n1, -parent.P.rhs),
                               (0                   ,  1 - parent.P.rhs*D2/n2 ))),
                       Matrix(((lambda1),
                               (x1))))                    
                       ) # (40)
                self.M = Eq(S('m'), n1*D2/(n2*D1))

                self.magnification = self.M
            @staticmethod
            def __doc__():
                return "Single Spherical Refracting Surface."
            
        self.single_spherical_refracting_surface = single_spherical_refracting_surface(self)
        

        #### ----> coaxial_optical_system
        class coaxial_optical_system(branch):
            """
            Coaxial Optical System.
            Transverse Matrix = Translation * abcd matrix * Translation
            """
            def __init__(self, parent):
                super().__init__()
                self.name = "Coaxial Optical System"
        
                self.transverse_matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(parent.T(D2,n2).rhs.doit(), parent.SM.rhs.doit(), parent.T(-D1,n1).rhs.doit(), 
                              Matrix(((lambda1),
                                      (x1))))
                       ) # (41)
        
                self.M = Eq(S('M'), c - a*D2) # (45) Magnification
                self.matrix = \
                    Eq(Matrix(((lambda2),
                               (x2))),
                       MatMul(UnevaluatedExpr(Matrix(((1/self.M.rhs, -a),
                                                      (0,    self.M.rhs)))),
                              Matrix(((lambda1),
                                      (x1))))
                       ) # (47)
            @staticmethod
            def __doc__():
                return "Sub class for Coaxial Optical System."

        self.coaxial_optical_system = coaxial_optical_system(self)
        
        
        
        
        


        
    @staticmethod
    def __doc__():
        return "Sub class with ABCD  matrix method in paraxial optics formulas from Ajoy Ghatak's Optics."
