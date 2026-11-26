# -*- coding: utf-8 -*-
"""
mechanics/subformulary.py

Definition of the class `subformulary`, moved out of mechanics.py.

This file is not a standalone module. It is executed by
    subformulary = include_class("subformulary.py", globals())
at the place where the class used to be defined, in the global namespace of
mechanics/mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class subformulary:
    """
    Sub formulary class.
    
    Define global symbols in the outer class.
    """
    def __init__(self):
        # Transformations from Polar to Cartesian Coordinates.
        self.pol_to_cart_x = r*cos(theta)
        self.pol_to_cart_y = r*sin(theta)
        
        # Transformations from Cylindrical to Cartesian Coordinates.
        self.cyl_to_cart_x = r*sin(phi)
        self.cyl_to_cart_y = r*sin(phi)
        self.cyl_to_cart_z = z
        
        # Transformations from Spherical to Cartesian Coordinates.
        self.sph_to_cart_x = r*sin(theta)*cos(phi)
        self.sph_to_cart_y = r*sin(theta)*sin(phi)
        self.sph_to_cart_z = r*cos(theta)
