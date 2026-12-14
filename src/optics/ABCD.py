# -*- coding: utf-8 -*-
"""
optics/ABCD.py

Definition of the class `ABCD`, moved out of optics.py, together with its
sub classes `thick_lens`, `thin_lens`, `telescope` and `microscope`, which are
defined inside ABCD.__init__.

This file is not a standalone module. It is executed by
    ABCD = include_class("ABCD.py", globals())
at the place where the class used to be defined, in the global namespace of
optics/optics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""
from libreflection import *

class ABCD(branch):
    """
    References:
        Kloos2007, 
    
    Usage:
    ======    
        det(oopti.ABCD.T().rhs.doit()) = 1
    """
    # Material specific parameters.
    global n1, n2, n3, n4, n5
    global R1, R2, R3, R4, R5
    global f1, f2, f3, f4, f5
    f1, f2, f3, f4, f5 = symbols('f1, f2, f3, f4, f5')
    n1, n2, n3, n4, n5 = symbols('n1, n2, n3, n4, n5')
    R1, R2, R3, R4, R5 = symbols('R1, R2, R3, R4, R5')
    
    # Optic configuration parameters                 
    global a11, a12, a21, a22
    global s11, s12, s21, s22
    global h1, h2, h3, h4, h5
    global yin, yout, betain, betaout
    global x1, x2, beta1, beta2
    a11, a12, a21, a22, = symbols('a11 a12 a21 a22')
    s11, s12, s21, s22, = symbols('s11 s12 s21 s22')
    h1, h2, h3, h4, h5 = symbols('h1, h2, h3, h4, h5')
    x1, x2, y1, y2, beta1, beta2 = symbols('x1, x2, y1, y2, beta1, beta2')
    yin, yout, betain, betaout = symbols('y_in y_out beta_in beta_out')
    lambda1, lambda2 = symbols('lambda1, lambda2')
    
    def __init__(self):
        super().__init__()
        self.name = "ABCD Matrix Method"
        self.P1   = Eq(S('P1'), (n-1)/R1)             # (1.24)
        self.P2   = Eq(S('P2'), (1-n)/R2)             # (1.25)
        
        
        self.abcd = self.A = Eq(A, UnevaluatedExpr(Matrix(((a11, a12),
                                                           (a21, a22))))) # Kloos2007 1.28
        self.B = Eq(S('B'), UnevaluatedExpr(Matrix(((1, b),
                                               (0, 1))))) # Spacing between optic element to image.
        self.G = Eq(S('G'), UnevaluatedExpr(Matrix(((1, symbols('g')),
                                               (0, 1))))) # Spacing between object to optic element.
        self.SM = Eq(S('SM'), UnevaluatedExpr(MatMul(self.B.rhs.doit(), self.A.rhs.doit(), self.G.rhs.doit()))) # S = BAG, Kloos2007 1.47
        self.SS = Eq(S('SS'), UnevaluatedExpr(Matrix(((s11, s12),
                                                      (s21, s22))))) # Kloos2007 1.45, abstract system matrix.
        self.IO = Eq(Matrix(((yout),
                             (betaout))),
                     MatMul(self.SS.rhs,
                     Matrix(((yin),
                             (betain))))
                     ) # Kloos2007 1.39
        
        self.imaging_condition = Eq(s12, 0)
        
        self.T = lambda t=t: Eq(S('T'), 
                    UnevaluatedExpr(Matrix(((1, t),
                                            (0, 1))))) # (1.7)
        self.R = lambda n1=n1, n2=n2, R=R: Eq(S('R'), 
                    UnevaluatedExpr(Matrix(((1,               0),
                                            ((n1-n2)/(n2*R),  n1/n2)))))     # (1.17)
        self.h1 = Eq(h1, (1 - a11)/a21) # Kloos2007 1.38
        self.h2 = Eq(h2, (1 - a22)/a21) # Kloos2007 1.39
        
        
        
        # self.SM = Eq(S('SM'), 
        #             UnevaluatedExpr(Matrix((( b, -a),
        #                                     (-d,  c))))) # cop
        # self.focal_length = self.f = Eq(1/f, a) #cop
        
        
        #### ----> Thick Lens
        class thick_lens(branch):
            """
            Thick Lens formulas.
            Transverse Matrix = Refraction2 * Translation * Refraction1
            """
            def __init__(self, parent, inair=True):
                """
                oopti.ABCD.thick_lens.__init__(oopti.ABCD, inair=False)
                oopti.ABCD.thick_lens.system_matrix.rhs
                """
                super().__init__()
                f = symbols('f')
                self.name = "Thick Lens"
                self.inair = inair
                self.t = t # Thickness
                if not self.inair:
                    self.SM = Eq(S('SM'),
                        UnevaluatedExpr(MatMul(parent.R(n2,n3,R2).rhs.doit(), 
                                               parent.T(t).rhs.doit(), 
                                               parent.R(n1,n2,R1).rhs.doit())
                        )) # Kloos2007 1.22
                else:
                    self.SM = Eq(S('SM'),
                        UnevaluatedExpr(MatMul(parent.R(n2,n3,R2).rhs.doit(), 
                                               parent.T(t).rhs.doit(), 
                                               parent.R(n1,n2,R1).rhs.doit())
                        ).xreplace({n1:1, n2:n, n3:1}))

                    self.abcd = lambda f=f: Eq(S('F'), UnevaluatedExpr(Matrix(((1, 0),
                                                                               (-1/f, 1)))))    # Kloos2007 1.34
                    self.f = Eq(1/f, (n-1)/R1 + (1-n)/R2 - ((n-1)*(1-n)*t)/(n*R1*R2))           # Kloos2007 1.40
                    self.h1 = Eq(h1, -f * (n-1)/R1 * t/n)
                    self.h2 = Eq(h2, -f * (1-n)/R2 * t/n)

                self.system_matrix = self.SM
                # self.transfer_matrix = self.TM

            @staticmethod
            def __doc__():
                return "Sub class for Thick Lens."
        
        self.thick_lens = thick_lens(self)
        
        
        #### ----> Thin Lens
        class thin_lens(branch):
            """
            Thin Lens formulas.
            Transverse Matrix = Refraction2 * Translation * Refraction1

            todo inherit from thick_lens the only difference is thickness t = 0.
            """
            def __init__(self, parent, inair=True):
                """
                oopti.ABCD.thin_lens.__init__(oopti.ABCD, inair=False)
                oopti.ABCD.thin_lens.system_matrix.rhs
                """
                super().__init__()
                f = symbols('f')
                self.name = "Thin Lens"
                self.inair = inair
                if not self.inair:
                    self.SM = Eq(S('SM'),
                        UnevaluatedExpr(MatMul(parent.R(n2,n3,R2).rhs.doit(), 
                                               parent.T(0).rhs.doit(), 
                                               parent.R(n1,n2,R1).rhs.doit())
                        )) # Kloos2007 1.27
                else:
                    self.SM = Eq(S('SM'),
                        UnevaluatedExpr(MatMul(parent.R(n2,n3,R2).rhs.doit(),
                                               parent.T(0).rhs.doit(), 
                                               parent.R(n1,n2,R1).rhs.doit())
                        ).xreplace({n1:1, n2:n, n3:1}))
                    self.f  = Eq(1/f, (n-1)/R1 + (1-n)/R2) # Kloos2007 1.40
                    self.h1 = Eq(h1, 0)  # thick-lens h1, h2 with t -> 0
                    self.h2 = Eq(h2, 0)

                    # Matrices
                    self.abcd = lambda f=f: Eq(S('F'), UnevaluatedExpr(Matrix(((1, 0),
                                                                               (-1/f, 1))))) # Kloos2007 1.34
                    # S = BAG 1.47
                    self.TM = Eq(S('TM'), UnevaluatedExpr(MatMul(parent.B.rhs.doit(), 
                                                                 self.abcd().rhs.doit(), 
                                                                 parent.G.rhs.doit())))      # Kloos2007 1.49, 1.47
                    self.imaging_condition = Eq(1/f, expand(solve(self.TM.rhs.doit()[0,1], 1/f)[0])) # s12 = 0 1.50
                    self.transfer_matrix = self.TM

                self.system_matrix = self.SM

            @staticmethod
            def __doc__():
                return "Sub class for Thin Lens."
        
        self.thin_lens = thin_lens(self)
        
        
        #### ----> Telescope
        class telescope(branch):
            """
            Telescope formulas.
            Transverse Matrix = Refraction2 * Translation * Refraction1
            """
            def __init__(self, parent, inair=True):
                """
                oopti.ABCD.telescope.__init__(oopti.ABCD, inair=False)
                oopti.ABCD.telescope.system_matrix.rhs

                oopti.ABCD.telescope.TM.rhs.doit() # Kloos2007 1.55
                """
                super().__init__()
                f = symbols('f')
                self.name = "Telescope"
                self.inair = inair
                if not self.inair:
                    raise NotImplementedError("telescope outside air")  # TODO: lenses in a medium
                else:
                    self.f  = Eq(1/f, 1/f1 + 1/f2 - d/(f1*f2)) # Kloos2007 1.56 # kaldik. do a microscope
                    # Matrices
                    self.abcd = lambda f=f: Eq(S('F'), UnevaluatedExpr(Matrix(((-f2/f1, f1+f2),
                                                                               (     0, -f1/f2))))) # Kloos2007 1.54
                    self.SM = Eq(S('SM'), UnevaluatedExpr(MatMul(parent.thin_lens.abcd(f2).rhs.doit(), 
                                                                 parent.T(d).rhs.doit(), 
                                                                 parent.thin_lens.abcd(f1).rhs.doit())))     # Kloos2007 1.52

                    self.imaging_condition = Eq(d, expand(solve(self.SM.rhs.doit()[1,0], d)[0])) # s21 = 0 1.53
                    self.imaging_condition2 = Eq(d, expand(solve(self.SM.rhs.doit()[0,1], d)[0])) # s21 = 0 1.53 ?? microscope
                self.system_matrix = self.SM
                # self.transfer_matrix = self.TM

            @staticmethod
            def __doc__():
                return "Sub class for Telescope."
        
        self.telescope = telescope(self)
        
        
        #### ----> Microscope
        class microscope(branch):
            """
            Compound Microscope formulas (Kloos2007 Sec. 1.7, Lens Doublet).

            A compound microscope is modelled as a *divergent* lens doublet:
                f1 > 0  (objective  focal length)
                f2 > 0  (eyepiece   focal length)
                E  > 0  (optical interval / tube length)

            Physical lens separation (Kloos2007 Eq. 1.57):
                d = f1 + E + f2

            Doublet system matrix (Kloos2007 Eq. 1.55):
                S = L2 · T(d) · L1

            Effective focal length (Kloos2007 Eq. 1.58):
                1/f_eff = 1/f1 + 1/f2 - d/(f1*f2)
                      => f_eff = -f1*f2/E   (divergent, f < 0)

            Full imaging chain (Kloos2007 Eq. 1.47 / 1.49):
                S_total = T(b) · L2 · T(d) · L1 · T(g)
                Imaging condition: s12 = 0  =>  1/g + 1/b = 1/f_eff
                where b represents the image plane distance (b < 0 for a virtual image).

            Total magnification (near-point d_n ≈ 250 mm):
                M_total = -(E * d_n) / (f1 * f2)

            Principal planes (Kloos2007 Eq. 1.38 / 1.39):
                h1 = (1 - s11) / s21
                h2 = (1 - s22) / s21

            Usage
            -----
                oopti.ABCD.microscope.SM.rhs.doit()         # doublet matrix
                oopti.ABCD.microscope.f.rhs                 # effective focal length
                oopti.ABCD.microscope.imaging_condition     # s12 = 0 solved for b
                oopti.ABCD.microscope.magnification         # M_total symbolic
                oopti.ABCD.microscope.h1                    # first  principal plane
                oopti.ABCD.microscope.h2                    # second principal plane

                oopti.ABCD.microscope.magnification.rhs.xreplace({d:f1+var('E')+f2})
                oopti.ABCD.microscope.magnification.rhs.xreplace({d:oopti.ABCD.microscope.d.rhs})
            """
            def __init__(self, parent):
                """
                Initialise the microscope sub-class.

                Parameters
                ----------
                parent : ABCD instance
                    Provides T(), thin_lens.abcd(), B, G symbols.
                """
                super().__init__()
                f = symbols('f')
                self.name = "Compound Microscope"


                # ── symbols ────────────────────────────────────────────
                # E_ : optical interval between two focal points of lens 1 and lens 2,
                #      positive for microscope
                # d_n : near-point viewing distance (~250 mm)
                global E_
                E_, d_n = symbols('E d_n', positive=True)

                # ── d = f1 + E_ + f2   (Kloos2007 Eq. 1.57) ────────────
                self.d = Eq(d, f1 + E_ + f2)                      # 1.57

                # ── doublet system matrix  S = L2·T(d)·L1  (1.55) ───
                self.SM = Eq(S('SM'),
                    UnevaluatedExpr(
                        MatMul(parent.thin_lens.abcd(f2).rhs.doit(),
                               parent.T(d).rhs.doit(),
                               parent.thin_lens.abcd(f1).rhs.doit())
                    ))                                           # 1.55

                # Evaluated system matrix (general d)
                _SM = self.SM.rhs.doit()

                # ── effective focal length  1/f_eff = -s21 = -C  (Kloos2007 1.56 / 1.58) ──
                _s21 = expand(_SM[1, 0])
                self.f = Eq(1/f, -_s21)          # 1.56
                # Shorthand explicit form:  f_eff = -f1*f2/E_
                self.f_eff = Eq(S('f_eff'), -f1*f2/E_)            # 1.58

                # ── imaging condition  s12 = 0  (full chain) ──────────
                # Full chain: TM = T(b) · L2 · T(d) · L1 · T(g)
                self.TM = Eq(S('TM'),
                    UnevaluatedExpr(
                        MatMul(parent.B.rhs.doit(),
                               parent.thin_lens.abcd(f2).rhs.doit(),
                               parent.T(d).rhs.doit(),
                               parent.thin_lens.abcd(f1).rhs.doit(),
                               parent.G.rhs.doit())
                    ))                                      # 1.47/1.49
                # Evaluated transfer matrix (general d)
                _TM = self.TM.rhs.doit()
                self.imaging_condition = Eq(b,
                    simplify(solve(_TM[0, 1].subs(d, f1 + E_ + f2), b)[0])
                )                                                     # 1.50

                # ── lateral magnification  M = s11 (with s12=0) ───────
                # Classical formula: M_total = -(E_ * d_n) / (f1 * f2)
                self.magnification_classical = Eq(S('M_total'),
                    -(E_ * d_n) / (f1 * f2))                          # Kloos2007 Sec.1.7
                self.magnification = Eq(S('M'), simplify(1/_TM[1,1])) # M = 1/D of ABCD matrix.

                # ── principal planes  (1.38 / 1.39) ──────────────────
                _SM = _SM.subs(d, f1 + E_ + f2)   # doublet matrix at d=f1+E_+f2
                _s11 = _SM[0, 0]
                _s21 = _SM[1, 0]
                _s22 = _SM[1, 1]
                self.h1 = Eq(h1, simplify((1 - _s11) / _s21))        # 1.38
                self.h2 = Eq(h2, simplify((1 - _s22) / _s21))        # 1.39

                self.principal_plane1 = self.h1
                self.principal_plane2 = self.h2
                self.system_matrix   = self.SM                        
                self.transfer_matrix = self.TM

            @staticmethod
            def __doc__():
                return "Sub class for Compound Microscope (Kloos2007 Sec. 1.7)."
        
        self.microscope = microscope(self)


        self.refraction_matrix   = self.R
        self.translation_matrix  = self.T
        self.system_matrix       = self.SM
        # self.transverse_matrix   = self.TM todo
        self.input_output_matrix = self.IO

    @staticmethod
    def __doc__():
        return "Sub class with ABCD  matrix method in paraxial optics formulas from todo."
