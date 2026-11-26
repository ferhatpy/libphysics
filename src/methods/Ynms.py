# -*- coding: utf-8 -*-
"""
methods/Ynms.py

Definition of the class `Ynms`, moved out of methods.py.

This file is not a standalone module. It is executed by
    Ynms = include_class("Ynms.py", globals())
at the place where the class used to be defined, in the global namespace of
methods/methods.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class Ynms:
    """
    Sub Formulary Class for Spherical Harmonics.
    
    display(*ometh.Ynms.Table())
    """
    def __init__(self):
        self.name   = "Spherical Harmonics"
        self.expand = Eq(Ynm(n,m,theta,phi), Ynm(n,m,theta,phi).expand(func=True))
    def Table(self, ns=Range(3), ms=Range(3)):
        self.table = []
        for i in ms:
            for j in ns:
                if j>=i:self.table.append( Eq(Ynm(j,i,theta,phi), simplify(Ynm(j,i,theta,phi).expand(func=True))) )
        return self.table                               
