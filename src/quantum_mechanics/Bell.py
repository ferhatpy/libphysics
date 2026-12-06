# -*- coding: utf-8 -*-
"""
quantum_mechanics/Bell.py

This file is not a standalone module. It is executed by
    Bell = include_class("Bell.py", globals())
at the place where the class used to be defined, in the global namespace of
quantum_mechanics/quantum_mechanics.py. Hence all imports, global symbols and functions of that
module are available here exactly as before the split (see libinclude.py).
"""

class Bell(branch):
    """
    The Bell's states or EPR pairs are specific quantum states of 
    two qubits that represent the simplest examples of quantum entanglement. 
    The Bell's states are a form of entangled and normalized basis vectors.
    """
    def __init__(self, parent):
        super().__init__()
        self.name = "Bell States"
        self.psi_p = Eq( var(r'Psi^+'), 1/sqrt(2)*(TensorProduct(Ket(0,A), Ket(1,B)) + TensorProduct(Ket(1,A), Ket(0,B))) )
        self.psi_m = Eq( var(r'Psi^-'), 1/sqrt(2)*(TensorProduct(Ket(0,A), Ket(1,B)) - TensorProduct(Ket(1,A), Ket(0,B))) )
        self.phi_p = Eq( var(r'Phi^+'), 1/sqrt(2)*(TensorProduct(Ket(0,A), Ket(0,B)) + TensorProduct(Ket(1,A), Ket(1,B))) )
        self.phi_m = Eq( var(r'Phi^+'), 1/sqrt(2)*(TensorProduct(Ket(0,A), Ket(0,B)) - TensorProduct(Ket(1,A), Ket(1,B))) )

        """
        oqmec.Bell.psi_p_func(x,y,x**2,y**2)
        oqmec.Bell.psi_p_func(Ket(0,A), Ket(0,B), Ket(1,A), Ket(1,B))
        """
        self.psi_p_func = lambda func_0A=lambda _:_, func_0B=lambda _:_, func_1A=lambda _:_, func_1B=lambda _:_ : (1 / sqrt(2)) * (func_0A * func_1B + func_1A * func_0B)
