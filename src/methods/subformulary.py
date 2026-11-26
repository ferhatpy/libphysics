# -*- coding: utf-8 -*-
"""
methods/subformulary.py

Definition of the class `subformulary`, moved out of methods.py.

This file is not a standalone module. It is executed by
    subformulary = include_class("subformulary.py", globals())
at the place where the class used to be defined, in the global namespace of
methods/methods.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class subformulary:
    """
    Sub formulary class.
    
    Define global symbols in the outer class.
    """
    def __init__(self):
        # Transformations from Polar to Cartesian Coordinates.
        self.pol_to_cart_x = r*cos(theta)*C.i
        self.pol_to_cart_y = r*sin(theta)*C.j
        
        # Transformations from Cylindrical to Cartesian Coordinates.
        self.cyl_to_cart_x = r*sin(phi)*C.i
        self.cyl_to_cart_y = r*sin(phi)*C.j
        self.cyl_to_cart_z = z*C.k
        
        # Transformations from Spherical to Cartesian Coordinates.
        self.sph_to_cart_x = r*sin(theta)*cos(phi)*C.i
        self.sph_to_cart_y = r*sin(theta)*sin(phi)*C.j
        self.sph_to_cart_z = r*cos(theta)*C.k
