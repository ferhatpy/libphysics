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
from electromagnetic import *
from quantum_mechanics import *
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
    dictflow = {1:"get_formulary", 2:"get_subformulary",
                201:"single_mode", 220:"Eq2.20", 242:"Eq2.42-2.56",
                256:"Eq2.56"}
    flow = [dictflow[i] for i in [242]]
    if test_all: flow = [dictflow[i] for i in dictflow.keys()]

print("Test of the {0}.".format(sets.flow))

# ### get_formulary

### get_formulary
if "get_formulary" in sets.flow:
    oqopt.__init__()
    oqopt.get_formulary(style="eq")

# ### get_subformulary

### get_subformulary
if "get_subformulary" in sets.flow:
    oqopt.__init__()
    oqopt.get_subformulary()

# ### Single mode of the electromagnetic field

### Single mode of the electromagnetic field (class_type = 'default')
if "Eq2.5->2.6" in sets.flow:
    print("Single mode of the electromagnetic field (default class_type)")
    oqopt.__init__(class_type="default")

    # Eq. (2.5) and Eq. (2.6) as defined in quantum_optics.py.
    display("Eq (2.5) E field:", oqopt.Esingle_mode,
            "Eq (2.6) B field:", oqopt.Bsingle_mode)

    # ------------------------------------------------------------------
    # Derive Eq. (2.6) from Eq. (2.5) with Faraday's law of electromagnetic.py
    # ------------------------------------------------------------------
    E_expr = oqopt.Esingle_mode.rhs

    # 1. Way
    step1 = oemt.Maxwell_rotB2.xreplace({Ex:oqopt.Esingle_mode.rhs, Ey:0, Ez:0})
    t_target = symbols('t', real=True)
    t_map = {s: t_target for s in step1.rhs.atoms(Symbol) if s.name == 't'}
    
    rhs = step1.rhs.xreplace(t_map)
    lhs = step1.lhs
    
    [rhsx, rhsy, rhsz] =  [rhs.components[C.i], rhs.components[C.j], rhs.components[C.k]]
        
    eqns = [eq(lhs.components[i], rhs.components[i]) for i in [C.i, C.j, C.k]]
    eq_i = eqns[0]
    solBy1 = integrate(-eq_i.rhs, z).doit()
        
    display("B derived from Faraday's law:", solBy1,
            "Eq (2.6):", oqopt.Bsingle_mode)
    
    # kaldik
    dicBy = solve(eq_i, D(By, C.z), dict=True)[0]
    solBy = integrate(next(iter(dicBy.values())), z).doit()
    

    # Deep copy creates an independent instance of the branch class.
    oqopt2 = deepcopy(oqopt)
    assert oqopt2 is not oqopt
    
if "Eq2.8" in sets.flow:
    """
    todo HW
    """
    pass

if "Eq2.20" in sets.flow:
    a  = oqopt.aop
    ad = oqopt.adop
    
    subs = {oqmec.OOp:a, oqmec.HOp:oqmec.qho.Hop.rhs}
    step1 = oqmec.HeisenbergEq_tindep.xreplace(subs)
    # step2 = simplify(step1.rhs.doit()) # Cannot evaluate commutator.
    step2 = qapply(step1.rhs).doit()
    com = oqmec.qho.com_a_ad
    pprints("step1=", step1,
            "step2=", step2)
    
if "Eq2.42-2.56" in sets.flow:
    a  = oqopt.aop
    ad = oqopt.adop
    eq2_42_1 = oqmec.qho.nb(n-1)*a*oqmec.qho.nk(n)
    eq2_42_2 = qapply(eq2_42_1)
    
    eq2_44_1 = oqmec.qho.nb(n)*oqopt.Esingle_modeOp.rhs*oqmec.qho.nk(n)
    eq2_44_2 = qapply(eq2_44_1)
    
    eq2_45_1 = oqmec.qho.nb(n)*oqopt.Esingle_modeOp.rhs*oqopt.Esingle_modeOp.rhs*oqmec.qho.nk(n)
    eq2_45_2 = simplify(qapply(eq2_45_1))
    
    eq2_48_1 = Commutator(oqmec.qho.N.rhs, oqopt.Esingle_modeOp.rhs)
    eq2_48_2 = qapply(eq2_48_1).doit().simplify()
    
    eq2_55   = qapply(Commutator(oqopt.X1.rhs, oqopt.X2.rhs)).doit()
    
    # 1. Way: pass QHO Fock states SHOBra(n)/SHOKet(n) directly to delta_Op2_bk
    eq2_56_1   = oqmec.exp_Op_bk(oqopt.X1.rhs, oqopt.X1.lhs, oqmec.qho.nb(n), oqmec.qho.nk(n))
    eq2_56_2   = oqmec.exp_Op_bk(oqopt.X2.rhs, oqopt.X2.lhs, oqmec.qho.nb(n), oqmec.qho.nk(n))
    eq2_56_3   = oqmec.delta_Op2_bk(oqopt.X1.rhs, oqopt.X1.lhs, oqmec.qho.nb(n), oqmec.qho.nk(n))
    eq2_56_4   = oqmec.delta_Op2_bk(oqopt.X2.rhs, oqopt.X2.lhs, oqmec.qho.nb(n), oqmec.qho.nk(n))
    # 2. Way: xreplace on .rhs (SymPy qapply does not recurse into Eq, and nb/nk are generic Bra/Ket)
    eq2_56_5 = qapply(oqmec.delta_Op2_bk(oqopt.X1.rhs).rhs.xreplace({psib:oqmec.qho.nb(n), psik:oqmec.qho.nk(n)})).doit()
    eq2_56_6 = Eq(eq2_56_3.lhs * eq2_56_4.lhs, eq2_56_3.rhs * eq2_56_4.rhs)
    
    pprints("eq2_42=", eq2_42_2,
            "eq2_44=", eq2_44_2,
            "eq2_45=", eq2_45_2,
            "eq2_48=", eq2_48_2,
            "eq2_55=", eq2_55,
            "eq2_56_1=", eq2_56_1,
            "eq2_56_2=", eq2_56_2,
            "eq2_56_3=", eq2_56_3,
            "eq2_56_4=", eq2_56_4,
            "eq2_56_5=", eq2_56_5,
            "eq2_56_6=", eq2_56_6)
    
    
if "Eq2.56" in sets.flow:  
    # todo HW
    pass
    
  
    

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
