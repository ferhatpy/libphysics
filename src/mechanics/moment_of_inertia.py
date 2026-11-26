# -*- coding: utf-8 -*-
"""
mechanics/moment_of_inertia.py

Definition of the class `moment_of_inertia`, moved out of mechanics.py.

This file is not a standalone module. It is executed by
    moment_of_inertia = include_class("moment_of_inertia.py", globals())
at the place where the class used to be defined, in the global namespace of
mechanics/mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class moment_of_inertia(branch):
    """
    List of Moment of Inertia
    """
    def __init__(self):
        super().__init__()
        self.name = "moment_of_inertia"
        
        # Define common symbols
        M, r, a, b, L, R1, R2 = symbols('M r a b L R1 R2')
        
        # Solid objects (about center of mass unless specified)
        self.I_sphere_cm = S(2)/5 * M * r**2          # Solid sphere
        self.I_cylinder_cm = S(1)/2 * M * r**2        # Solid cylinder (central axis)
        self.I_rod_cm = S(1)/12 * M * L**2            # Thin rod (center)
        self.I_rod_end = S(1)/3 * M * L**2            # Thin rod (one end)
        self.I_rect_plate_cm = S(1)/12 * M * (a**2 + b**2)  # Rectangular plate (center)
        self.I_rect_plate_edge = S(1)/3 * M * a**2    # Rectangular plate (edge)
        self.I_cube_cm = S(1)/6 * M * a**2            # Cube (center)
        self.I_cube_edge = S(2)/3 * M * a**2          # Cube (edge)
        self.I_cone_axis_cm = S(3)/10 * M * r**2      # Solid cone (central axis)
        self.I_cone_perpendicular_cm = S(3)/20 * M * (r**2 + 4*L**2)  # Solid cone (perpendicular axis)
        
        # Hollow objects (thin shells or composite)
        self.I_hollow_sphere_cm = S(2)/3 * M * r**2  # Thin spherical shell (center)
        self.I_hollow_cylinder_cm = M * r**2          # Thin cylindrical shell (central axis)
        self.I_hollow_ring_cm = M * r**2              # Thin ring/hoop (central axis)
        self.I_hollow_rect_frame_cm = S(1)/12 * M * (a**2 + b**2)  # Rectangular frame (center)
        self.I_hollow_rect_frame_edge = S(1)/3 * M * a**2  # Rectangular frame (edge)
        self.I_hollow_cylinder_annulus_cm = M * (R1**2 + R2**2)/2  # Hollow cylinder (R1=inner, R2=outer)
        self.I_hollow_sphere_annulus_cm = S(2)/5 * M * (R2**5 - R1**5)/(R2**3 - R1**3)  # Hollow sphere (R1=inner, R2=outer)
        
    def __doc__(self):
        print("List of Moment of Inertia")
