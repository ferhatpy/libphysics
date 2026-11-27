# -*- coding: utf-8 -*-
#!/usr/bin/env python3
# ## test_quantum_optics.py

"""
test_quantum_optics.py connected to test_quantum_optics.ipynb via "jupytext".
In ipynb notebook select File->Jupytext->Pair Notebook with Light Format.

Tests of the quantum_optics branch (src/quantum_optics/quantum_optics.py).

Installation:
=============
sudo apt install pandoc             # Converts a *.ipynb file to a *.pdf file via latex.

Converting from .py to .ipynb format
====================================
In a notebook, do the following in a cell:
%pip install jupytext
!jupytext --to notebook <name_of_script_file>.py
"""

import copy, sys, os
# Import path for library functions.
lstPaths = ["../../src"]
for ipath in lstPaths:
    if ipath not in sys.path:
        sys.path.append(ipath)
# The following is not compatible with jupyter-notebook.
# for ipath in lstPaths:
#    if os.path.join(os.path.dirname(__file__), ipath) not in sys.path:
#        sys.path.append(os.path.join(os.path.dirname(__file__), ipath))
from libsympy import *
import quantum_optics as qom
from quantum_optics import *
# `copy` is shadowed by a numpy dispatcher imported via the wildcard imports.
from copy import deepcopy

# Make sure the module-level instance exists for all class types.
# quantum_optics.py defines `oqopt = quantum_optics()` at import time.

# ### Settings

### Settings
class sets:
    """
    Setttings class.

    Instead of settings class, settings nametuple might be used.
    Settings = namedtuple("Settings", "type dropinf delta")
    sets = Settings(type="symbolic", dropinf=True, delta=0.1)
    print(set.type)
    """
    global dictflow, test_all

    def __init__(self):
        pass

    # File settings
    input_dir  = "input/quantum_optics"
    output_dir = "output/quantum_optics"

    # Plotting settings
    plot_time_scale = {1:"xy", 2:"xz", 3:"yz"}[3]

    # Execution settings.
    test_all = {0:False, 1:True}[0]
    dictflow = {100:"get_formulary", 150:"get_subformulary",
                200:"single_mode", 300:"cartesian"}
    flow = [dictflow[i] for i in [200]]
    if test_all: flow = [dictflow[i] for i in dictflow.keys()]

print("Test of the {0}.".format(sets.flow))

# ### get_formulary

### get_formulary
if "get_formulary" in sets.flow:
    oqopt.__init__()
    oqopt.get_formulary()
    oqopt.get_formulary(style="eq")

# ### get_subformulary

### get_subformulary
if "get_subformulary" in sets.flow:
    oqopt.__init__()
    oqopt.get_subformulary()

# ### Single mode of the electromagnetic field

### Single mode of the electromagnetic field (class_type = 'default')
if "single_mode" in sets.flow:
    print("Single mode of the electromagnetic field (default class_type)")
    oqopt.__init__(class_type="default")

    # Eq. (2.5) and Eq. (2.6) as defined in quantum_optics.py.
    display("Eq (2.5) E field:", oqopt.Esingle_mode,
            "Eq (2.6) B field:", oqopt.Bsingle_mode)

    # ------------------------------------------------------------------
    # Derive Eq. (2.6) from Eq. (2.5) with Faraday's law of electromagnetic.py
    # ------------------------------------------------------------------
    E_expr = oqopt.Esingle_mode.rhs

    # `V` (volume) and `q` (oscillator coordinate) are module-level function
    # objects, so grab the applied functions from the expression itself.
    Vfun = next(f for f in E_expr.atoms(Function) if str(f).startswith("V("))
    qfun = next(f for f in E_expr.atoms(Function) if str(f).startswith("q("))
    V0 = symbols("V", positive=True)  # the quantization volume is a constant

    # electromagnetic.py writes Maxwell's equations in its coordinate system C.
    E = E_expr.subs(Vfun, V0).subs(z, C.z)

    # Faraday's law (electromagnetic.py): curl(E) = -dB/dt.
    # Substituting the single-mode E into the left side gives (curl E)_y.
    faraday = oemt.Maxwell_rotE.xreplace({Ex: E, Ey: 0, Ez: 0})
    curl_E_y = faraday.lhs.doit().components[C.j]   # (curl E)_y
    # Hence dB_y/dt = -(curl E)_y, read directly from faraday.rhs.
    dBy_dt = -curl_E_y

    # Oscillator equation of motion: q'' = -w**2 q. With this, q = -q''/w**2
    # turns the integral of dB_y/dt into a total time derivative.
    q2 = Derivative(qfun, (t, 2))
    dB_y = dBy_dt.subs(qfun, -q2 / w**2)
    B_y = integrate(dB_y, t)
    B_from_maxwell = Eq(Symbol(r"B_{y}(z,t)"), B_y)

    # Vacuum dispersion k**2 = mu0*eps0*w**2 (k = w/c) gives Eq. (2.6).
    B_expected = oqopt.Bsingle_mode.rhs.subs(Vfun, V0).subs(z, C.z)
    assert simplify(simplify(B_y - B_expected).subs(k**2, mu0*eps0*w**2)) == 0

    display("B derived from Faraday's law:", B_from_maxwell,
            "Eq (2.6):", oqopt.Bsingle_mode)

    # Deep copy creates an independent instance of the branch class.
    oqopt2 = deepcopy(oqopt)
    assert oqopt2 is not oqopt

# ### Cartesian representation

### Cartesian representation (class_type = 'cartesian')
if "cartesian" in sets.flow:
    print("Cartesian representation (class_type = 'cartesian')")
    oq = quantum_optics("cartesian")
    assert oq.class_type == "cartesian"

    # define_symbols() stores these symbols in the module's global namespace.
    display(qom.C,
            qom.Ex, qom.Ey, qom.Ez,
            qom.Bx, qom.By, qom.Bz,
            qom.Ax, qom.Ay, qom.Az)

    assert qom.Ex == Symbol('E_x', real=True)
    assert qom.By == Symbol('B_y', real=True)
    assert qom.Ez == Symbol('E_z', real=True)

    pprints("subformulary:", oq.get_subformulary(verbose=False))
