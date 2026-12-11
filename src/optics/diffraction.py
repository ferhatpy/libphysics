# -*- coding: utf-8 -*-
"""
optics/diffraction.py

Definition of the class `diffraction`, together with its sub classes
`Fraunhofer`, `Fresnel`, `Rayleigh_Sommerfeld` and `Kirchhoff`, which are
defined inside diffraction.__init__ (the first three were previously in
optics/Fraunhofer.py, optics/Fresnel.py and optics/Rayleigh_Sommerfeld.py).

This file is not a standalone module. It is executed by
    diffraction = include_class("diffraction.py", globals())
in the global namespace of optics/optics.py. Hence all imports, global symbols
(k, x, y, z, x0, y0, l, _El, _I, Eli, Uapr, ...) and functions of that module
are available here (see libinclude.py).

Usage:
======
    oopti.diffraction.Fraunhofer.integral
    oopti.diffraction.Fresnel.intensity
    oopti.diffraction.Rayleigh_Sommerfeld.EField
    oopti.diffraction.Kirchhoff.integral
    oopti.diffraction.Kirchhoff.integral_point_source
    commands = ["xreplace", "oopti.diffraction.Fresnel.integral", xreplaces]
"""
from libreflection import *

class diffraction(branch):
    """
    Sub class for scalar diffraction integrals.
    
    x0: x coordinate at the aperture at z=0.
    y0: y coordinate at the aperture at z=0.
    
    Sub classes:
        Fraunhofer:          Fraunhofer diffraction.
        Fresnel:             Fresnel diffraction.
        Rayleigh_Sommerfeld: Rayleigh-Sommerfeld diffraction integral.
        Kirchhoff:           Kirchhoff (Fresnel-Kirchhoff) diffraction formula.
    """
    def __init__(self):
        super().__init__()
        self.name = "Diffraction"
        self.class_type = "diffraction"


#### Fraunhofer Diffraction
        class Fraunhofer(branch):
            """
            Sub class for Fraunhofer Diffraction.
            
            x0: x coordinate at the aperture at z=0.
            y0: y coordinate at the aperture at z=0.
            
            Reference: Degiorgio, Photonics a Short Course. (Eq.1.61)
            """
            def __init__(self):
                super().__init__()
                self.name = "Fraunhofer Diffraction"
                self.class_type = "Fraunhofer"
                self.integrand  = Uapr*Eli*exp(-I*2*pi/(l*z)*(x*x0+y*y0))
                self.integral   = Eq(_El, ( exp(I*k*z)/(I*l*z))*(exp(I*k/(2*z)*(x**2 + y**2)))*Integral(self.integrand, (y0, y0min, y0max), (x0,x0min,x0max)) )
                self.EField     = Eq(_El, self.integral.rhs)
                self.intensity  = Eq(_I, self.EField.rhs*conjugate(self.EField.rhs))
                # self.intensity= Eq(_I, abs(self.EField.rhs)**2)
        self.Fraunhofer = Fraunhofer()


#### Fresnel Diffraction
        class Fresnel(branch):
            """
            Sub class for Fresnel Diffraction.
            """
            def __init__(self):
                super().__init__()
                self.name = "Fresnel Diffraction"
                self.class_type = "Fresnel"
                self.integrand  = Uapr*Eli*exp( I*k/(2*z)*((x-x0)**2+(y-y0)**2) )
                self.integral   = Eq(_El, (exp(I*k*z)/(I*l*z))*Integral(self.integrand, (y0, y0min, y0max), (x0, x0min, x0max)) )
                # Fresnel Diffraction Expanded Integral
                self.Fresnel_Diff_IntEx  = Eq(_El, ( exp(I*k*z)/(I*l*z))*(exp(I*k/(2*z)*(x**2 + y**2)))*Integral(Uapr*Eli*exp( I*k/(2*z)*(x0**2+y0**2))*exp(-I*2*pi/(l*z)*(x*x0+y*y0)), (y0, y0min, y0max), (x0,x0min,x0max)) )
                self.EField     = Eq(_El, self.integral.rhs)
                self.intensity  = Eq(_I, exp(I*k*z)/(I*l*z)*conjugate(exp(I*k*z)/(I*l*z))* \
                                     (Integral(re(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2+ \
                                      Integral(im(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2 ))
        self.Fresnel = Fresnel()


#### Rayleigh-Sommerfeld Diffraction Integral
        class Rayleigh_Sommerfeld(branch):
            """
            Sub class for Rayleigh-Sommerfeld Diffraction Integral.
            """
            def __init__(self):
                super().__init__()
                self.class_type = "Rayleigh_Sommerfeld"
                self.name = "Rayleigh-Sommerfeld Diffraction Integral"
                self.integrand  = Uapr*Eli*z*exp(I*k*sqrt((x-x0)**2+(y-y0)**2+z**2))/((x-x0)**2+(y-y0)**2+z**2)
                self.integral   = Eq(_El, 1/(I*l)*Integral(self.integrand, (y0, y0min, y0max), (x0, x0min, x0max)) )
                self.EField     = Eq(_El, self.integral.rhs)
                self.intensity  = Eq(_I, 1/(I*l)*conjugate(1/(I*l))* \
                                    (Integral(re(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2+ \
                                     Integral(im(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2 ))
        self.Rayleigh_Sommerfeld = Rayleigh_Sommerfeld()


#### Kirchhoff (Fresnel-Kirchhoff) Diffraction Formula
        class Kirchhoff(branch):
            """
            Sub class for Kirchhoff's (Fresnel-Kirchhoff) diffraction formula.
            
            The aperture lies in the plane z=0, the observation point P=(x,y,z)
            is at z>0 and the aperture point is Q=(x0,y0,0).
            
            r:         Distance from the aperture point Q to the observation point P,
                       r = sqrt((x-x0)**2 + (y-y0)**2 + z**2).
            cos_theta: Cosine of the angle between the aperture normal (+z) and
                       the vector from Q to P, cos_theta = z/r.
            obliquity: Kirchhoff obliquity (inclination) factor for an incident
                       wave travelling along +z (normal incidence),
                       (1 + cos_theta)/2.
            integrand, integral, EField, intensity:
                       Kirchhoff diffraction formula for the field Eli incident
                       on the aperture with transmission function Uapr,
                       E(P) = 1/(i*lambda) * Int Int Uapr*Eli*exp(i*k*r)/r * (1+cos_theta)/2 dx0 dy0.
                       Same form as the other sub classes, so it can be used with
                       commands = ["xreplace", "oopti.diffraction.Kirchhoff.integral", xreplaces].
            
            Point source (general Fresnel-Kirchhoff formula):
            xs, ys, zs:  Coordinates of a point source P0=(xs,ys,zs) with zs<0.
            As:          Amplitude of the spherical wave As*exp(i*k*s)/s emitted by P0.
            s:           Distance from the point source P0 to the aperture point Q,
                         s = sqrt((x0-xs)**2 + (y0-ys)**2 + zs**2).
            obliquity_point_source: (cos(n,r) - cos(n,s))/2 = (z/r - zs/s)/2.
            integrand_point_source, integral_point_source, EField_point_source:
                         E(P) = 1/(i*lambda) * Int Int Uapr*As*exp(i*k*(r+s))/(r*s) * (z/r - zs/s)/2 dx0 dy0.
            For a distant on axis source (s -> infinity, zs/s -> -1) the
            obliquity factor reduces to (1 + cos_theta)/2 and As*exp(i*k*s)/s
            plays the role of the incident field Eli.
            
            Relation to the other sub classes: replacing the obliquity factor
            (1+cos_theta)/2 by cos_theta gives the Rayleigh-Sommerfeld integral
            (Rayleigh_Sommerfeld); the paraxial approximation r ~ z in the
            amplitude and the binomial expansion of r in the phase give the
            Fresnel integral (Fresnel).
            
            References: 
                Born, Wolf, Principles of Optics, Sec. 8.3 (Fresnel-Kirchhoff diffraction formula).
                Goodman, Introduction to Fourier Optics, Sec. 3.4-3.5.
            """
            def __init__(self):
                super().__init__()
                self.name = "Kirchhoff Diffraction Formula"
                self.class_type = "Kirchhoff"
                
                # Plane wave incident on the aperture (normal incidence).
                self.r          = sqrt((x-x0)**2+(y-y0)**2+z**2)
                self.cos_theta  = z/self.r
                self.obliquity  = (1+self.cos_theta)/2
                self.integrand  = Uapr*Eli*exp(I*k*self.r)/self.r*self.obliquity
                self.integral   = Eq(_El, 1/(I*l)*Integral(self.integrand, (y0, y0min, y0max), (x0,x0min,x0max)) )
                self.EField     = Eq(_El, self.integral.rhs)
                self.intensity  = Eq(_I, 1/(I*l)*conjugate(1/(I*l))* \
                                    (Integral(re(self.integrand), (y0, y0min, y0max), (x0,x0min,x0max))**2+ \
                                     Integral(im(self.integrand), (y0, y0min, y0max), (x0,x0min,x0max))**2 ))
                
                # Point source at P0=(xs,ys,zs), zs<0 (general Fresnel-Kirchhoff formula).
                self.xs, self.ys, self.zs = symbols('x_s y_s z_s', real=True)
                self.As = symbols('A_s')
                self.s  = sqrt((x0-self.xs)**2+(y0-self.ys)**2+self.zs**2)
                self.obliquity_point_source = (z/self.r - self.zs/self.s)/2
                self.integrand_point_source = Uapr*self.As*exp(I*k*(self.r+self.s))/(self.r*self.s)*self.obliquity_point_source
                self.integral_point_source  = Eq(_El, 1/(I*l)*Integral(self.integrand_point_source, (y0, y0min, y0max), (x0,x0min,x0max)) )
                self.EField_point_source    = Eq(_El, self.integral_point_source.rhs)
        self.Kirchhoff = Kirchhoff()
        
        
#### Kirchhoff Diffraction Formula
        class Kirchhoff_hermes(branch):
            """
            Sub class for Kirchhoff's diffraction formula.

            Kirchhoff's (Fresnel-Kirchhoff) diffraction integral, i.e. the
            Huygens-Fresnel integral with the obliquity (inclination) factor
            (1 + cos theta)/2.  For a plane aperture at z = 0 with normal
            incidence this reduces to the same form as the Rayleigh-Sommerfeld
            integral but weighted by the obliquity factor.

            Reference: Goodman, Introduction to Fourier Optics.
            """
            def __init__(self):
                super().__init__()
                self.class_type = "Kirchhoff"
                self.name = "Kirchhoff Diffraction Formula"
                self.r = sqrt((x - x0)**2 + (y - y0)**2 + z**2)
                self.obliquity = (1 + z/self.r)/2
                self.integrand = Uapr*Eli*self.obliquity*exp(I*k*self.r)/self.r
                self.integral = Eq(_El, 1/(I*l)*Integral(self.integrand, (y0, y0min, y0max), (x0, x0min, x0max)))
                self.EField = Eq(_El, self.integral.rhs)
                self.intensity = Eq(_I, 1/(I*l)*conjugate(1/(I*l)) *
                                    (Integral(re(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2 +
                                     Integral(im(self.integrand), (y0, y0min, y0max), (x0, x0min, x0max))**2))
        self.Kirchhoff_hermes = Kirchhoff_hermes()
