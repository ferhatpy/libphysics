# coding: utf-8
"""
Solutions of Selected Problems Related to Quantum Mechanics

griffiths_introduction_to_qm.py connected to griffiths_introduction_to_qm.ipynb via "jupytext" extensition.
In ipynb notebook select File->Jupytext->Pair Notebook with Light Format.

References:
===========
Griffiths, David J. 2005. Introduction to Quantum Mechanics. 2nd ed. Upper Saddle River, Nj: Pearson Prentice Hall.

"""
import copy
import os
import sys
# Import path for library functions.
lstPaths = ["../../src"]
if "__file__" in globals():
    _base_dir = os.path.dirname(os.path.abspath(__file__))
    for ipath in lstPaths:
        _abs_path = os.path.abspath(os.path.join(_base_dir, ipath))
        if _abs_path not in sys.path:
            sys.path.append(_abs_path)
for ipath in lstPaths:
    if ipath not in sys.path:
        sys.path.append(ipath)
# The following is not compatible with jupyter-notebook.
# for ipath in lstPaths:
#    if os.path.join(os.path.dirname(__file__), ipath) not in sys.path:
#        sys.path.append(os.path.join(os.path.dirname(__file__), ipath))
from libsympy import *
from sympy.abc import*
from quantum_mechanics import *

# import scienceplots
# plt.style.use(['science', 'notebook'])

####--->  Settings
class sets:
    """
    Setttings class.
        
    Instead of settings class, settings nametuble might be used.
    Settings = namedtuple("Settings", "type dropinf delta")
    sets = Settings(type="symbolic", dropinf=True, delta=0.1)
    """
    global dictflow, test_all
    
    def __init__(self):
        pass

    # File settings
    input_dir  = "input/quantum_mechanics"
    output_dir = "output/quantum_mechanics"
    
    # Plotting settings
    plot_time_scale = {1:"xy", 2:"xz", 3:"yz"}[3]
    
    # Execution settings.
    use_libphysics = {0:False, 1:True}[1]
    test_all = {0:False, 1:True}[1]
    dictflow = dict(
        ch1 = {13:"p1.3",15:"p1.5",19:"p1.9",17:"p1.17"},
        ch2 = {24:"p2.4",27:"p2.7",29:"p2.9",25:"e2.5",211:"p2.11",212:"p2.12",
               232:"ch2.3.2",260:"e2.6",222:"p2.22",261:"ch2.6",233:"p2.33",241:"p2.41"},
        ch3 = {322:"p3.22", 330:"p3.30"},
        ch4 = {401:"p4.1",402:"e4.1",403:"e4.3",420:"ch4.2",421:"ch4.2.1",411:"p4.11",
               412:"p4.12",404:"fig4.4",
               413:"p4.13",414:"p4.14",415:"p4.15",9:"ch4.3.1",
               430:"e4.3",
               440:"ch4.4",441:"ch4.4.1",
               11:"e4.2",427:"p4.27",449:"p4.49",16:"p4.55 todo"},
        ch5 = {1:"p5.1 todo"},
        ch6 = {61:"p6.1",62:"p6.2",6310:"ch6.3.1"},
        ch7 = {701:"e7.1",702:"e7.2"})
    flow = [dictflow["ch4"][i] for i in [430]]
    if test_all: flow = flatten([list(dictflow[i].values()) for i in dictflow.keys()])

print("Test of the {0}.".format(sets.flow))

####--->  get_formulary

if "get_formulary" in sets.flow:
    oqmec.__init__()
    oqmec.get_formulary()
    oqmec.get_formulary(style="eq")

####--->  get_subformulary

if "get_subformulary" in sets.flow:
    oqmec.__init__()
    oqmec.get_subformulary()

#### Chapter 1 The Wave Function

####--->  1.1 The Schrodinger Equation deneme

####--->  1.2 The Statistical Interpretation

####--->  1.3 Probability
if "p1.3" in sets.flow:
    oqmec.__init__("position_space")
    oqmec.verbose = True
    
    [A_s,a_s,l_s] = symbols('A a lambda', real=True, positive=True)
    psi = Wavefunction(sqrt(A_s*exp(-l_s*(x-a_s)**2)), x)
    npsi = psi.normalize()
    normconst = psi.norm
    
    substitutions = {oqmec.Psi:npsi.expr, xmin:-oo, xmax:oo}
    expX_1 = oqmec.exp_x.evalf(subs=substitutions)
    expX_2 = oqmec.exp_x.evalf(subs=substitutions).doit()
    expX2_1 = oqmec.exp_x2.evalf(subs=substitutions)
    expX2_2 = oqmec.exp_x2.evalf(subs=substitutions).doit()
    deltaX2 = oqmec.delta_x2.evalf(subs=substitutions).doit()
    
    pprints("~p1.3:",
            "Probability distribution",
            "a)",
            "psi=", psi,
            "normalised psi=", npsi.expr,
            "normalization constant=", simplify(normconst),
            "normconst**2=", normconst**2,
            "|A|^2=", solve(normconst**2-1, A_s**2),
            
            "b)",
            "<x>",   oqmec.exp_x, expX_1,  expX_2,
            "<x^2>", oqmec.exp_x2, expX2_1, expX2_2,
            
            "c)",
            "sigmaX2 = DeltaX2=", oqmec.delta_x2, deltaX2,
            "sigmaX=", sqrt(deltaX2.rhs),
            
            output_style="display")

####--->  1.4 Normalization

#######---> p1.5
if "p1.5" in sets.flow:
    if sets.use_libphysics:
        oqmec.__init__("position_space")
        oqmec.verbose = True
        
    else:
        [A,l,w] = symbols('A lambda w', real=True, positive=True)
        psi = A*exp(-l*abs(x))*exp(-I*w*t)
        Ipsi = integrate(psi*conjugate(psi),(x,-oo, oo))
        solA = solve(Ipsi-1, A)
        npsi = psi.subs({A:solA[0]})
        expX = integrate(conjugate(npsi)*x*npsi,(x,-oo, oo))
        expX2 = integrate(conjugate(npsi)*x**2*npsi,(x,-oo, oo))
        sigmaX = sqrt(expX2-expX**2)
        
        pprints("p1.5: 1. Way:",
                "a)",
                "psi=", psi,
                "psi*=", conjugate(psi),
                "Ipsi=", Ipsi,
                "A=", solA,
                "Normalized psi=", npsi,
                
                "b)",
                "<x>=<psi|x|psi>=", expX,
                "<x^2>=<psi|x^2|psi>", expX2,
                
                "c)",
                "sigma=", sigmaX,
                "|psi(sigma)|^2=", (conjugate(npsi)*npsi).subs({x:sigmaX}),
                "plot of |psi|^2=", plot((conjugate(npsi)*npsi).subs({w:1, l:1})),
                output_style="display"
                )
        
        print("\r\n","p1.5: 2. Way:")
        psi = Wavefunction(A*exp(-l*abs(x))*exp(-I*w*t), x)
        npsi = psi.normalize()
        expX = integrate(conjugate(npsi.expr)*x*npsi.expr, (x,-oo, oo))
        expX2 = integrate(conjugate(npsi.expr)*x**2*npsi.expr, (x,-oo, oo))
        pprints("a)",
                "psi=",psi,
                "psi*=",conjugate(psi),
                "psi.variables=",npsi.variables,
                "Normalized psi=",npsi,
                "Normalized psi.expr=",npsi.expr,
                
                "b)",
                "<x>=",expX,
                "<x^2>=",expX2,
                
                "c)",
                "sigma=",sigmaX,
                "|psi(sigma)|^2=",(npsi.prob().subs({x:sigmaX})).expr,
                output_style="display")

####--->  1.5 Momentum

####--->  1.6 The Uncertainty Principle

#######---> p1.9
if "p1.9" in sets.flow:
    if sets.use_libphysics:
        oqmec.__init__("position_space")
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        psi = Wavefunction(A_s*exp(-a_s*((m_s*x**2/hbar)+I*t)), x)
        npsi = psi.normalize()
        solA = solve(psi.norm-1, A_s)
        substitutions = {oqmec.Psi:npsi.expr, xmin:-oo, xmax:oo}
        
        schrodingerEq = oqmec.SchrodingerEq.subs(substitutions).doit()
        solV = solve(schrodingerEq, oqmec.V)
        expX_1 = oqmec.exp_x.xreplace(substitutions)
        expX_2 = oqmec.exp_x.xreplace(substitutions).doit()
        expX2_1 = oqmec.exp_x2.xreplace(substitutions)
        expX2_2 = oqmec.exp_x2.xreplace(substitutions).doit()
        expP_1  = oqmec.exp_px.xreplace(substitutions)
        expP_2  = oqmec.exp_px.xreplace(substitutions).doit()
        expP2_2  = oqmec.exp_px2.xreplace(substitutions).doit()
        sigmaX = oqmec.delta_x.xreplace(substitutions).doit().rhs
        sigmaP = oqmec.delta_px.xreplace(substitutions).doit().rhs
        
        expX  = expX_2
        expX2 = expX2_2
        expP  = expP_2
        expP2 = expP2_2
    
    else:
        [A,a,m] = symbols('A a m', real=True, positive=True)
        psi = A*exp(-a*((m*x**2/hbar)+I*t))
        Ipsi = integrate(psi*conjugate(psi),(x,-oo, oo))
        solA = solve(Ipsi-1, A)
        
        print("p1.9: 1. Way:")
        pprints("a)",
                "psi=", psi,
                "psi*=", conjugate(psi),
                "Ipsi=", Ipsi,
                "A=", solA,
                output_style="display")
        
        print("p1.9: 2. Way:")
        psi = A*exp(-a*(m*x**2/hbar+I*t))
        psi = Wavefunction(psi, x)
        npsi = psi.normalize()
        solA = solve(psi.expr-npsi.expr, A)
        
        #V=symbols('V', cls=Function)
        V = Function('V')
        schrodingerEq = Eq(-(hbar**2)/(2*m)*diff(npsi.expr, x, 2) + V(x)*npsi.expr, I*hbar*diff(npsi.expr, t, 1))
        solV = solve(schrodingerEq, V(x))
        
        expX   = integrate(conjugate(npsi.expr)*x*npsi.expr,(x,-oo, oo))
        expX2  = integrate(conjugate(npsi.expr)*x**2*npsi.expr,(x,-oo, oo))
        expP   = integrate(conjugate(npsi.expr)*(hbar/I)*diff(npsi.expr, x, 1),(x,-oo, oo))
        expP2  = integrate(conjugate(npsi.expr)*(hbar/I)*diff((hbar/I*diff(npsi.expr, x, 1)),x, 1),(x,-oo, oo))
        sigmaX = sqrt(expX2-expX**2)
        sigmaP = sqrt(expP2-expP**2)
    
    pprints("a)",
            "psi=", psi,
            "psi*=", conjugate(psi),
            "psi.variables=", npsi.variables,
            "Normalized psi=", npsi,
            "Normalized psi.expr=", npsi.expr.simplify(),
            "Normalization=", npsi.norm,
            "A=", solA,
                        
            "b)",
            "Schrödinger Equation=", schrodingerEq,
            "V(x)=", solV,
            
            "c)",
            "<x>=", expX,
            "<x^2>=", expX2,
            "<p>=",
            "<psi|-I*hb d/dx()|psi>=",
            "<psi|hb/I d/dx()|psi>=", expP,
            "<p^2>=", expP2,
            
            "d)",
            "sigmaX=", sigmaX,
            "sigmaP=", sigmaP,
            "sigmaX*sigmaP=", sigmaX*sigmaP,
            output_style="display")

#######---> p1.17
if "p1.17" in sets.flow:

    if sets.use_libphysics:
        oqmec.__init__("position_space")
        oqmec.verbose = True
        
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        f_pw = Piecewise((0, x < -a_s), (0, x > a_s), (A_s*(a_s**2-x**2), True))
        psi = Wavefunction(f_pw, x)
        npsi = psi.normalize()
        solA = solve(psi.norm-1, A_s)[0]
        
        substitutions = {oqmec.Psi:npsi.expr, xmin:-a_s, xmax:a_s}
        expX_1 = oqmec.exp_x.evalf(subs=substitutions)
        expX_2 = oqmec.exp_x.evalf(subs=substitutions).doit()
        expX2_1 = oqmec.exp_x2.evalf(subs=substitutions)
        expX2_2 = oqmec.exp_x2.evalf(subs=substitutions).doit()
        
        exp_px_1 = oqmec.exp_px.evalf(subs=substitutions)
        exp_px_2 = oqmec.exp_px.evalf(subs=substitutions).doit()
        exp_px2_1 = oqmec.exp_px2.evalf(subs=substitutions)
        exp_px2_2 = oqmec.exp_px2.evalf(subs=substitutions).doit()
        exp_px2_3= oqmec.exp_px2.xreplace(substitutions).doit()
        
        commands = ["xreplace", "oqmec.exp_px2", substitutions]
        exp_px2_4 = oqmec.process(commands).doit()
        
        sigmaX = sqrt(expX2_2.rhs-expX_2.rhs**2)
        sigmaP = sqrt(exp_px2_2.rhs-exp_px_2.rhs**2)
        
        pprints("p1.17",
                "a)",
                "psi=", psi,
                "npsi=", npsi,
                "Normalization constant, A=", solA,
                "b)",
                "<x>=<psi|x|psi>=", oqmec.exp_x, expX_1, expX_2,
                "c)",
                "<p>=", oqmec.exp_px, exp_px_1, exp_px_2,
                "d)",
                "<x^2>=<psi|x^2|psi>=", oqmec.exp_x2, expX2_1, expX2_2,
                "e)",
                "<p^2>=", oqmec.exp_px2, exp_px2_1, exp_px2_3,
                "f)",
                "sigma_X=<x^2>-<x>^2=", sigmaX,
                "g)",
                "sigma_p_x=", sigmaP,
                "h)",
                "sigma_X*sigma_P=", sigmaX*sigmaP,
                output_style="display")   
        
    else:
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        f_pw = Piecewise((0, x < -a_s), (0, x > a_s), (A_s*(a_s**2-x**2), True))
        psi = Wavefunction(f_pw, x)
        npsi = psi.normalize()
        solA = solve(psi.norm-1, A_s)[0]
        expX = integrate(conjugate(npsi.expr)*x*npsi.expr,(x,-a_s, a_s))
        expX2 = integrate(conjugate(npsi.expr)*x**2*npsi.expr,(x,-a_s, a_s))
        expP = integrate(conjugate(npsi.expr)*(hbar/I)*diff(npsi.expr, x, 1),(x,-a_s, a_s))
        expP2 = integrate(conjugate(npsi.expr)*(hbar/I)*diff((hbar/I*diff(npsi.expr, x, 1)),x, 1),(x,-a_s, a_s))
        sigmaX = sqrt(expX2-expX**2)
        sigmaP = sqrt(expP2-expP**2)
        
        pprints("p1.17",
                "a)",
                "psi=", psi,
                "npsi=", npsi,
                "Normalization constant, A=", solA,
    
                "b)",
                "<x>=", expX,
                
                "c)",
                "<p>=", expP,
                
                "d)",
                "<x^2>=", expX2,
                
                "e)",
                "<p^2>=", expP2,
                
                "f)",
                r"\sigma_X=<x^2>-<x>^2=", sigmaX,
                
                "g)",
                r"\sigma_p=", sigmaP,
                
                "h)",
                r"\sigma_X \sigma_P=", sigmaX*sigmaP,
                output_style="display")


#### Chapter 2 Time-Independent Schrodinger Equation

####--->  2.1 Stationary States
####--->  2.2 The Infinite Square Well
####--->  2.3 The Harmonic Oscillator
####--->  2.3.1 Algebraic Method
####--->  2.3.2 Analytic Method
####--->  2.4 The Free Particle
####--->  2.5 The Delta-Function Potential
####--->  2.5.1 Bound States and Scattering States
####--->  2.5.2 The Delta-Function Well
####--->  2.6 The Finite Square Well

#######---> p2.4
if "p2.4" in sets.flow:

    if sets.use_libphysics:
        oqmec.__init__("position_space")
        oqmec.verbose = True
        
        psi = {1:Wavefunction(oqmec.iqw.psix().rhs, x).expr,
               2:oqmec.iqw.psix().rhs}[2]
        substitutions = {oqmec.Psi:psi, xmin:0, xmax:a}
        
        # 1. Way: SymPy derivative function used in operator definitions.
        exp_x  = oqmec.exp_x.xreplace(substitutions)
        exp_x2 = oqmec.exp_x2.xreplace(substitutions)
        exp_px = oqmec.exp_px.xreplace(substitutions)
        exp_px2= oqmec.exp_px2.xreplace(substitutions)
        delta_x = oqmec.delta_x.xreplace(substitutions)
        delta_px = oqmec.delta_px.xreplace(substitutions)
        delta_XP = oqmec.delta_xp.xreplace(substitutions)
        min_deltaXP = simplify(delta_XP.doit()).subs({n:1})
        
        pprints(
            "p2.4",
            "===============================================================",
            "1. Way: SymPy derivative function used in operator definitions.",
            "===============================================================",
            "psi=", psi,
            "psi*=", conjugate(psi),
            "<x>=",     exp_x,  exp_x.doit(),  simplify(exp_x.doit()),
            "<x^2>=",   exp_x2, exp_x2.doit(), simplify(exp_x2.doit()),
            "<p_x>=",   exp_px, exp_px.doit(), simplify(exp_px.doit()),
            "<p_x^2>=", exp_px2, exp_px2.doit(), simplify(exp_px2.doit()),
            Math(r"\sigma_x="), delta_x, delta_x.doit(), simplify(delta_x.doit()), 
            Math(r"\sigma_p="), delta_px, delta_px.doit(), simplify(delta_px.doit()), 
            Math(r"\sigma_x \sigma_p="), delta_XP, delta_XP.doit(), simplify(delta_XP.doit()),
            "At n=1, uncertaninty becomes minimum=", min_deltaXP, simplify(min_deltaXP),
            output_style="display")
        
        
        # 2. Way: DifferentialOperator used from sympy.physics.quantum.operator in operator definitions.
        exp_x  = oqmec.exp_xop.xreplace(substitutions)
        exp_x2 = oqmec.exp_x2op.xreplace(substitutions)
        exp_fx = oqmec.exp_fx(x**2).xreplace(substitutions) # Calculate by function call.
        exp_px = oqmec.exp_pxop.xreplace(substitutions)
        exp_px2= oqmec.exp_px2op.xreplace(substitutions)
        delta_x = oqmec.delta_xop.xreplace(substitutions)
        delta_px = oqmec.delta_pxop.xreplace(substitutions)
        delta_XP = oqmec.delta_xop_pxop.xreplace(substitutions)
        min_deltaXP = delta_XP.doit().subs({n:1})
        
        pprints("==============================================================================================",
                "2. Way: DifferentialOperator used from sympy.physics.quantum.operator in operator definitions.",
                "==============================================================================================",
                "psi=", psi,
                "psi*=", conjugate(psi),
                "<x>=",     exp_x,  exp_x.doit(),  simplify(exp_x.doit()),
                "<x^2>=",   exp_x2, exp_x2.doit(), simplify(exp_x2.doit()),
                "<x^2>=",   exp_fx, exp_fx.doit(), simplify(exp_fx.doit()),
                "<p_x>=",   exp_px, exp_px.doit(), simplify(exp_px.doit()),
                "<p_x^2>=", exp_px2, exp_px2.doit(), simplify(exp_px2.doit()),
                "delta x=",  delta_x, delta_x.doit(), simplify(delta_x.doit()), 
                "delta p_x=",delta_px, delta_px.doit(), simplify(delta_px.doit()), 
                "deltaX*deltaP=", delta_XP, delta_XP.doit(),
                "At n=1, uncertaninty becomes minimum=", min_deltaXP, simplify(min_deltaXP),
                output_style="display")
    else:
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        n_s = symbols('n', positive = True, integer = True)
        #global_assumptions.add(Q.is_true(n>0))
        psi = sqrt(2/a_s)*sin(n_s*pi*x/a_s)
        expX = integrate(conjugate(psi)*x*psi, (x, 0, a_s))
        expX2 = integrate(conjugate(psi)*x**2*psi, (x, 0, a_s))
        expP = integrate(conjugate(psi)*(hbar/I)*diff(psi, x, 1), (x, 0, a_s))
        expP2 = integrate(conjugate(psi)*(-hbar**2)*diff(psi, x, 2), (x, 0, a_s))
        sigmaX = simplify(sqrt(expX2 - expX**2))
        sigmaP = simplify(sqrt(expP2 - expP**2))
        uncert = simplify(sigmaX*sigmaP)
        minUncert = simplify(uncert).subs({n_s:1})
        pprints("p2.4 (without libphysics):",
                "<x>=", expX,
                "<x^2>=", expX2,
                "<p>=", expP,
                "<p^2>=", expP2,
                r"\sigma_X=", sigmaX,
                r"\sigma_P=", sigmaP,
                r"\sigma_X \sigma_P=", uncert,
                "min=", minUncert,
                output_style="display")

#######---> p2.7
if "p2.7" in sets.flow:
    [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
    n_s = symbols('n', positive = True, integer = True)
    # Wavefuncition at t=0.
    f_pw = Piecewise( (A_s*x, ((x >= 0) & (x<=a_s/2)) ),
                      (A_s*(a_s-x), ((x >= a_s/2) & (x<=a_s)) ) )
    psi = Wavefunction(f_pw, (x, 0, a_s))
    npsi0 = simplify(psi.normalize())
    # solve(Eq(psi.norm, 1), dic=True)
    solA = solve(psi.norm-1, A_s)[0]
    
    # Time dependent normalized wavefunction.
    cn = simplify(integrate( conjugate(sqrt(2/a_s)*sin(n_s*pi*x/a_s)) * npsi0.expr, (x,0,a_s) ))
    Psi_xt = Sum(cn*sqrt(2/a_s)*sin(n_s*pi*x/a_s)*exp(-I*n_s**2*pi**2*hbar*t/(2*m_s*a_s**2)), (n_s, 1, oo))
    pn = conjugate(cn)*cn
    En_s = pi**2*hbar**2*n_s**2/(2*m_s*a_s**2)
    # 1. way <H>
    expH1 = summation(conjugate(cn)*cn*En_s, (n_s,1,oo)).doit()
    
    # 2. way <H> via integration by parts (avoids missing Dirac delta at x = a/2)
    expP2 = hbar**2 * integrate(conjugate(diff(npsi0.expr, x))*diff(npsi0.expr, x), (x, 0, a_s))
    expH2 = simplify(expP2/(2*m_s))

    pprints("p2.7",
            "a)",
            "solve(Eq(psi.norm, 1), dic=True)",
            "solA = solve(psi.norm-1, A)[0]",
            "A=", solA,
            r"\psi(x,0)=", npsi0.expr,
            r"Plot of \psi(x,0)(a=1)=", "todo", "",
            
            "b)",
            "c_n=", cn,
            r"\Psi(x,t)=", Psi_xt, "",
            
            "c)",
            "P_1=|c_1|^2=", pn.subs({n_s:1}),
            
            "d)",
            "1. way <H>",
            "<H>=sum(|c_n|^2 E_n, (n,1,oo))=", expH1,
            "2. way <H> (integration by parts)",
            "<H>=<psi|H|psi>=<p^2>/(2m)=", expH2,
            output_style="display")

#######---> p2.9
if "p2.9" in sets.flow:
    if sets.use_libphysics:
        oqmec.__init__("position_space")
        oqmec.verbose = True
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        psi = Wavefunction(A_s*x*(a_s-x), (x, 0, a_s))
        npsi= psi.normalize()
        substitutions = {oqmec.Psi:npsi.expr, xmin:0, xmax:a_s, oqmec.V:0}
        
        H = oqmec.H.xreplace(substitutions)
        exp_H = oqmec.exp_H.xreplace(substitutions)
        pprints("p2.9",
                "psi=", psi,
                "npsi=", npsi,
                "H=", H, H.doit(),
                "<npsi|H|npsi>=<npsi|p^2>/(2m)|npsi>=", exp_H, exp_H.doit())
    
    else:
        [A_s,a_s,m_s] = symbols('A a m', real=True, positive=True)
        print("p2.9: 1. Way: (old fashion)")
        psi = Wavefunction(A_s*x*(a_s-x), (x, 0, a_s))
        npsi= psi.normalize()
        expP2 = integrate(conjugate(npsi.expr)*(-hbar**2)*diff(npsi.expr, x, 2), (x, 0, a_s))
        expH = expP2/(2*m_s)
        pprints("psi=", psi,
                "npsi=", npsi,
                "<H>=<p^2>/(2m)=", simplify(expH))
        
        print("p2.9: 2. Way:")
        H = DifferentialOperator(-hbar**2/(2*m_s)*Derivative(f(x),x, 2), f(x))
        cnpsi_H_npsi = conjugate(npsi.expr)*(qapply(H*npsi)).expr
        expH = integrate(cnpsi_H_npsi, (x, 0, a_s))
        pprints("p2.9",
                "psi=", psi,
                "npsi=", npsi,
                "H=", H,
                "cnpi*H*npsi=", cnpsi_H_npsi,
                "<npsi|H|npsi>=<npsi|p^2>/(2m)|npsi>=", expH)

####--->  2.3 The Harmonic Oscillator

####--->  2.3.1 Algebraic Method

#######---> e2.5
if "e2.5" in sets.flow:
    ad = RaisingOp('a')
    aop = LoweringOp('a')
    nk = SHOKet('n')
    nb = SHOBra('n')
    xop = sqrt(hbar/(2*m*w))*(ad+aop)
    pop = I*sqrt(hbar*m*w/2)*(ad-aop)
    x2op = xop*xop
    p2op = pop*pop
    V_op = S(1)/2*m*w**2*x2op
    H_op = p2op/(2*m) + V_op
    
    pprints("e2.5",
            "1. Way: Using SymPy functions",
            "ad=", ad,
            "a=", aop,
            "|n>=", nk,
            "<n|=", nb,
            "<n|=", nk.dual, 
            "x=", xop,
            "x2=", x2op,
            "p=", pop,
            "a+|n>=qapply(ad*n)=", qapply(ad*nk),
            "a-|n>=qapply(a*m)=", qapply(aop*nk),
            "a+a-|n>=", qapply(ad*qapply(aop*nk)),
            "a-a+|n>=", qapply(aop*qapply(ad*nk)),
            "<x>=<n|x|n>=", qapply(nb*qapply(xop*nk)),
            "<p>=<n|p|n>=", qapply(nb*pop*nk),
            "<V>=<n|V|n>=", qapply(nb*qapply(V_op*nk)),
            "<H>=<n|H|n>=", qapply(nb*qapply(H_op*nk)),
            output_style="display")

    pprints("e2.5",
            "2. Way: Using oqmec.qho",
            "<x>=<n|x|n>=", qapply(oqmec.qho.nb()*oqmec.qho.xop.rhs*oqmec.qho.nk()),
            "<p>=<n|p|n>=", qapply(oqmec.qho.nb()*oqmec.qho.pop.rhs*oqmec.qho.nk()),
            "<V>=<n|V|n>=", qapply(oqmec.qho.nb()*oqmec.qho.V.rhs*oqmec.qho.nk()),
            "<H>=<n|H|n>=", qapply(oqmec.qho.nb()*oqmec.qho.H.rhs*oqmec.qho.nk()),
            output_style="display")                        


#######---> p2.10
if "p2.10" in sets.flow:
    oqmec.__init__("position_space")
    oqmec.verbose = True
    n_idx = 0
    psi_0 = oqmec.qho.psix(n_idx).rhs
    # kaldik1 find psi2

####---> p2.11
if "p2.11" in sets.flow:
    oqmec.__init__("position_space")
    oqmec.verbose = True
    psi_ho = lambda n_val=n:oqmec.qho.psix(n_val).rhs
    V_ho = S(1)/2*m*w**2*x**2
    
    # n=0
    exp_x_psi0 = oqmec.exp_x.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    exp_x2_psi0 = oqmec.exp_x2.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    exp_px_psi0 = oqmec.exp_px.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    exp_px2_psi0 = oqmec.exp_px2.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    delta_x0 = oqmec.delta_x.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    delta_p0 = oqmec.delta_px.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    delta_xp0= oqmec.delta_xp.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    exp_T0 = oqmec.exp_T.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    exp_V0 = oqmec.exp_V.xreplace({oqmec.Psi:psi_ho(0), oqmec.V:V_ho, xmin:-oo, xmax:oo})
    exp_H0 = oqmec.exp_H.xreplace({oqmec.Psi:psi_ho(0), oqmec.V:V_ho, xmin:-oo, xmax:oo})
    
    # n=1
    exp_x_psi1 = oqmec.exp_x.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    exp_x2_psi1 = oqmec.exp_x2.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    exp_px_psi1 = oqmec.exp_px.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    exp_px2_psi1 = oqmec.exp_px2.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    delta_x1 = oqmec.delta_x.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    delta_p1 = oqmec.delta_px.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    delta_xp1= oqmec.delta_xp.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    exp_T1 = oqmec.exp_T.xreplace({oqmec.Psi:psi_ho(1), xmin:-oo, xmax:oo})
    exp_V1 = oqmec.exp_V.xreplace({oqmec.Psi:psi_ho(1), oqmec.V:V_ho, xmin:-oo, xmax:oo})
    exp_H1 = oqmec.exp_H.xreplace({oqmec.Psi:psi_ho(1), oqmec.V:V_ho, xmin:-oo, xmax:oo})
    
    # Similar methods.
    exp_x  = oqmec.exp_xop.xreplace({oqmec.Psi:psi_ho(0), xmin:-oo, xmax:oo})
    
    pprints("1. Way: Using oqmec",
            "p2.11: (Harmonic Oscillator)",
            "psi(0)=", psi_ho(0),
            "psi(1)=", psi_ho(1),
            
            "a)",
            "For n = 0, psi(0):",
            "<x>=",     exp_x_psi0,   exp_x_psi0.doit(),
            "<x^2>=",   exp_x2_psi0,  exp_x2_psi0.doit(),
            "<p>=",     exp_px_psi0,  exp_px_psi0.doit(),
            "<p^2>=",   exp_px2_psi0, exp_px2_psi0.doit(),
            
            "For n = 1, psi(1):",
            "<x>=",     exp_x_psi1,   exp_x_psi1.doit(),
            "<x^2>=",   exp_x2_psi1,  exp_x2_psi1.doit(),
            "<p>=",     exp_px_psi1,  exp_px_psi1.doit(),
            "<p^2>=",   exp_px2_psi1, exp_px2_psi1.doit(),
            
            "b)",
            "For n = 0, psi(0)",
            Math(r"\sigma_x \sigma_p="), delta_xp0, delta_xp0.doit(),
            "For n = 1, psi(1):",
            Math(r"\sigma_x \sigma_p="), delta_xp1, delta_xp1.doit(),

            "c)",
            
            "For n = 0, psi(0)",
            "<T>=1/2m<p^2>=", exp_T0, exp_T0.doit(),
            "<V>=1/2mw^2<x^2>=", exp_V0, exp_V0.doit(),
            "<H>=<T>+<V>=", exp_H0, exp_H0.doit(),
            
            "For n = 1, psi(1)",
            "<T>=1/2m<p^2>=", exp_T1, exp_T1.doit(),
            "<V>=1/2mw^2<x^2>=", exp_V1, exp_V1.doit(),
            "<H>=<T>+<V>=", exp_H1, exp_H1.doit(),            
            output_style="display")


####---> p2.12

####---> p2.12
if "p2.12" in sets.flow:
    ad = RaisingOp('a')
    aop = LoweringOp('a')
    nk = SHOKet('n')
    nb = SHOBra('n')
    xop = sqrt(hbar/(2*m*w))*(ad+aop)
    pop = I*sqrt(hbar*m*w/2)*(ad-aop)
    x2op = xop*xop
    p2op = pop*pop
    V_op = S(1)/2*m*w**2*x2op
    H_op = p2op/(2*m) + V_op
    
    expX = qapply(nb*xop*nk)
    expX2 = qapply(nb*qapply(x2op*nk))
    expP = qapply(nb*qapply(pop*nk))
    expP2 = qapply(nb*qapply(p2op*nk))
    sigmaX = sqrt(expX2-expX**2)
    sigmaP = sqrt(expP2-expP**2)
    
    pprints("p2.12: (Harmonic Oscillator)",
            "Algebraic Method:",
            "<x>=<n|x|n>=", expX,
            "<p>=<n|p|n>=", expP,
            "<x^2>=<n|x^2|n>=", expX2,
            "<p^2>=<n|x^2|n>=", expP2,
            "<V>=<n|V|n>=qapply(nb*V*nk)=", qapply(nb*V_op*nk),
            "<H>=<n|H|n>=qapply(nb*H*nk)=", qapply(nb*H_op*nk),
            
            Math(r"\sigma_x="), sigmaX,
            Math(r"\sigma_p="), sigmaP,
            Math(r"\sigma_x \sigma_p="), simplify(sigmaX*sigmaP),
            output_style="display")

####--->  2.4 The Free Particle

####---> e2.6

####---> e2.6 execute below in jupyter
if "e2.6" in sets.flow:
    print("""
          ex2.6: Free Particle, Wavefunction as a piecewise step function
                 Fourier transform, Inverse Fourier transform
          """)
    
    [A_s,a_s] = symbols('A a', real=True, positive=True)
    facts = Q.nonzero(A_s), Q.nonzero(a_s)
    with assuming(*facts):
        f_pw = Piecewise((0, x < -a_s), (0, x > a_s), (A_s, True))
        psi = Wavefunction(f_pw, x)
        npsi = psi.normalize()
        solA = solve(psi.norm-1, A_s)[0]
        # Eq. 2.103
        # Multiply with 
        psi_k1 = fourier_transform(1/sqrt(2*pi)*npsi.expr, x, k).subs({k:k/(2*pi)})
        psi_k = psi_k1.args[0][0]
        psixt_ = oqmec.time_evolution_psixt_from_phik.subs({phik:psi_k})
    
        pprints("psi=",psi,
            "a)",
            "npsi=", npsi,
            "Norm of npsi = npsi.norm=", npsi.norm,
            "A=", solA,
            
            "Use npsi->2.103->2.100",
            "Fourier transform of the normalized wavefunction=", psi_k1,
            "Fourier transform of the normalized wavefunction=", psi_k,
            
            "Time evolution of psi=","There is no exact symbolic solution!. Eq.2.104", psixt_,
            output_style="display"
            )
    
    # Eq. 2.100 There is no exact symbolic solution!
    # psi_t = inverse_fourier_transform(1/sqrt(2*pi)*psi_k*exp(-I*hbar*(k**2)*t/(2*m)), k, x).subs({x:x/(2*pi)})


####---> p2.14
if "p2.14" in sets.flow:
    [m_s,w_s] = symbols('m omega', real=True, positive=True)
    
    w_new = 2*w_s
    ad = RaisingOp('a')
    aop = LoweringOp('a')
    nk = SHOKet('n')
    nb = SHOBra('n')
    xop = sqrt(hbar/(2*m_s*w_s))*(ad+aop)
    x2op = xop*xop
    xop_new = sqrt(hbar/(2*m_s*w_new))*(ad+aop)
    x2op_new = xop_new*xop_new
    pop = I*sqrt(hbar*m_s*w_s/2)*(ad-aop)
    p2op = pop*pop
    pop_new = I*sqrt(hbar*m_s*w_new/2)*(ad-aop)
    p2op_new = pop_new*pop_new
    V_op = S(1)/2*m_s*w_s**2*x2op
    V_new = S(1)/2*m_s*w_new**2*x2op_new
    H_op = p2op/(2*m_s) + V_op
    H_new = p2op_new/(2*m_s) + V_new
    
    psi0 = (((m_s*w_s)/(pi*hbar))**Rational(1,4)) * exp(-m_s*w_s*x**2/(2*hbar))
    psi0_new = (((m_s*w_new)/(pi*hbar))**Rational(1,4)) * exp(-m_s*w_new*x**2/(2*hbar))
    
    c0 = integrate(psi0*psi0_new, (x, -oo, oo))
    p0 = c0**2
    
    pprints("p2.14",
            "<E> = <H>",
            "<E> = <n|E|n> = ", qapply(nb*H_op*nk).simplify(),
            "<E_new> = <n|E_new|n> =", qapply(nb*H_new*nk).simplify(),
            "Since n starts from 0 the probability of getting hw/2 is impossible P=0, at n=0 E=hw",
            "But getting the energy of E=hw is possible and it is new ground state and we can calculate it with using P_0 = |C_0|^2",
            "C_0 = ", c0,
            "P_0 = |C_0|^2 = ", p0, 
            "P_0 = {}".format(p0.evalf()),
            output_style="display")


####---> p2.19
if "p2.19" in sets.flow:
    [A_s,m_s,w_s,x_s,k_s,t_s] = symbols('A m omega x k t', real=True, positive=True)
    
    psi = A_s * exp(I * (k_s*x_s - ((hbar*t_s*k_s**2)/(2*m_s))))
    psic = conjugate(psi)
    
    J = (I*hbar/(2*m_s)) * (psi*diff(psic,x_s) - psic*diff(psi,x_s))
    
    pprints("p2.19",
           "Equation 2.94 says PSI = ", psi,
            "so PSI* = ", psic,
            "AND J = ", J,
            "it flows in the +x direction",
            output_style="display")


####---> p2.22

####---> p2.22 The Gausssian Wave Packet todo
if "p2.22" in sets.flow:
    [A_g,a_g,m_g,t_g] = symbols('A a m t', real=True, positive=True)
    k_g = Symbol('k', real=True)
    # a)
    psi = A_g*exp(-a_g*x**2)
    psi = Wavefunction(psi, x)
    #psi = Wavefunction(psi,(x,-oo, oo))
    npsi = psi.normalize()
    
    # b)
    # Eq. 2.103
    """
    .subs({k:k/(2*pi)} is necessary because sympy's Fourier transformation 
    is formally different than the Fourier transformation given in the book.
    """
    psi_k  = fourier_transform(1/sqrt(2*pi)*npsi.expr, x, k_g).subs({k_g:k_g/(2*pi)})
    psi_k2 = simplify(1/sqrt(2*pi)*integrate(npsi.expr*exp(-I*k_g*x),(x,-oo, oo)))
    psi_k3 = oqmec.fourier_transform_psix.subs({psix:npsi.expr}).doit()
    
    # Eq. 2.100
    psi_xt = inverse_fourier_transform(1/sqrt(2*pi)*psi_k*exp(-I*hbar*(k_g**2)*t_g/(2*m_g)), k_g, x).subs({x:x/(2*pi)})
    psi_xt = simplify(psi_xt)
    psi_xt_clean = simplify(psi_xt.replace(exp_polar(I*pi/2), I))
    psi_xt3 = oqmec.inverse_fourier_transform_phik.subs({phik:psi_k}).doit()
    
    # c)
    w_denom = 1 + (2*hbar*a_g*t_g/m_g)**2
    prob_real = sqrt(2*a_g/(pi*w_denom))*exp(-2*a_g*x**2/w_denom)
        
    # d)
    dln_psi = simplify(diff(psi_xt_clean, x)/psi_xt_clean)
    expX = integrate(x*prob_real, (x, -oo, oo))
    expP = simplify(integrate(-I*hbar*dln_psi*prob_real, (x, -oo, oo)))
    expX2 = simplify(integrate(x**2*prob_real, (x, -oo, oo)))
    
    # e)
    pprints("p2.22: The Gausssian Wave Packet",
            "psi=", psi,
            "a)",
            "Normalized wavefunction npsi=", npsi.expr,
            
            "b)",
            "Use npsi->2.103->2.100",
            "npsi->2.103",
            "psi_k=",psi_k,
            "psi_k2=",psi_k2,
            "npsi->2.103->2.100",
            "psi_xt=",psi_xt_clean,
            
            "c)",
            "|psi_xt|^2=",prob_real,
            "Plotting graphics: todo",
            
            "d)",
            "<x>=", expX,
            "<p>=", expP,
            "<x^2>=", expX2,
            "<p^2>=", "oqmec.expP2(psi_xt) difficult",
            
            "e)","todo",
            output_style="display")

####--->  2.5 The Delta-Function Potential
####--->  2.5.1 Bound States and Scattering States
####--->  2.5.2 The Delta-Function Well
####--->  2.6 The Finite Square Well

####--->  2.6 The Finite Square Well

####---> ch2.6 todo

####---> ch2.6 todo
if "ch2.6" in sets.flow:
    # --- ch2.6 2.6 The Finite Square Well ---
    way_no = 1
    a_s = symbols('a', real=True, positive=True)
    m_s = Symbol('m', real=True, positive=True)
    pprint("""
          ch2.6: The Finite Square Well
          E>0 case; through 2.158 to 2.171 was coded
          E<0 case; through 2.145 to 2.157 was OMITTED !!!
          """)
    print("{}.way".format(way_no))
    
    # Symbols
    En_s = Symbol('En', real=True, positive=True)
    l_s  = Symbol('l', real=True, positive=True)
    k_s  = Symbol('k', real=True, positive=True)
    [A_, B_, C_, D_, F_] = symbols('A B C D F', real=True)
    c1, c2 = symbols('C1 C2')
    
    # Potential & energy expressions
    fV = Piecewise((0, x > a_s), (0, x < -a_s), (-V0, True))
    fE = lambda _x: En_s
    
    # -- Solution of Schrödinger equations --
    # Schrodinger equations: d^2 psi/dx^2 + 2m(E - V)/hbar^2 * psi = 0
    eq_bar1 = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[0][0])/hbar**2 * psix, 0)
    eq_well = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[1][0])/hbar**2 * psix, 0)
    eq_bar2 = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[0][0])/hbar**2 * psix, 0)
    
    # E>0 case:
    # Substitutions.
    sub_l = {En_s: -V0 + hbar**2*l_s**2/(2*m_s)}
    sub_k = {En_s: hbar**2*k_s**2/(2*m_s)}
    sub_l_rev = {l_s: sqrt(2*m_s*(En_s+V0))/hbar}
    sub_k_rev = {k_s: sqrt(2*m_s*En_s)/hbar}
    sub_num = [(a_s, 4), (hbar, 1), (m_s, 1), (V0, 1), (En_s, x)]
    
    eq_bar1_sub = simplify(eq_bar1.subs(sub_k))
    eq_well_sub = simplify(eq_well.subs(sub_l))
    eq_bar2_sub = simplify(eq_bar2.subs(sub_k))

    # Solutions of Schrodinger equations (plane waves in barriers, standing waves in well).
    sol_bar1 = A_*exp(I*k_s*x) + B_*exp(-I*k_s*x)
    sol_well = dsolve(eq_well_sub, psix).subs({c1: C_, c2: D_}).rhs
    sol_bar2 = F_*exp(I*k_s*x)
    
    # Derivatives of solutions.
    dsol_bar1 = diff(sol_bar1, x)
    dsol_well = diff(sol_well, x)
    dsol_bar2 = diff(sol_bar2, x)
    
    # Boundary conditions.
    eq_bc1 = Eq(sol_bar1.subs(x, -a_s), sol_well.subs(x, -a_s))
    eq_bc2 = Eq(sol_well.subs(x, a_s), sol_bar2.subs(x, a_s))
    eq_bc_diff1 = Eq(dsol_bar1.subs(x, -a_s), dsol_well.subs(x, -a_s))
    eq_bc_diff2 = Eq(dsol_well.subs(x, a_s), dsol_bar2.subs(x, a_s))
    
    # -- Matrix Methods --
    # 1. Way, Matrix Method.
    if way_no == 1:
        M1 = linear_eq_to_matrix([eq_bc1.lhs, eq_bc_diff1.lhs], [A_, B_])[0]
        M2 = linear_eq_to_matrix([eq_bc1.rhs, eq_bc_diff1.rhs], [C_, D_])[0]
        M3 = linear_eq_to_matrix([eq_bc2.lhs, eq_bc_diff2.lhs], [C_, D_])[0]
        M4 = linear_eq_to_matrix([eq_bc2.rhs, eq_bc_diff2.rhs], [F_])[0]
        
        (mA, mB, mC) = (Matrix([[A_], [B_]]),
                        Matrix([[C_], [D_]]),
                        Matrix([F_]))
    
    # 2. Way, Matrix Method.
    elif way_no == 2: 
        M1 = linear_eq_to_matrix([eq_bc1.lhs, eq_bc_diff1.lhs], [A_*exp(-I*k_s*a_s), B_*exp(I*k_s*a_s)])[0]
        M2 = linear_eq_to_matrix([eq_bc1.rhs, eq_bc_diff1.rhs], [C_, D_])[0]
        M3 = linear_eq_to_matrix([eq_bc2.lhs, eq_bc_diff2.lhs], [C_, D_])[0]
        M4 = linear_eq_to_matrix([eq_bc2.rhs, eq_bc_diff2.rhs], [F_*exp(I*k_s*a_s)])[0]
        
        (mA, mB, mC) = (Matrix([[A_*exp(-I*k_s*a_s)], [B_*exp(I*k_s*a_s)]]),
                        Matrix([[C_], [D_]]),
                        Matrix([F_*exp(I*k_s*a_s)]))
        
    # 3. Way, Nonlinear solution method.    
    elif way_no == 3:
        sol = nonlinsolve([eq_bc1.lhs-eq_bc1.rhs,
                           eq_bc_diff1.lhs-eq_bc_diff1.rhs,
                           eq_bc2.lhs-eq_bc2.rhs,
                           eq_bc_diff2.lhs-eq_bc_diff2.rhs], [A_, B_, C_, D_, F_])
        A_ = simplify(sol.args[0][0])
        B_ = simplify(sol.args[0][1])
    
    if way_no in [1, 2]:
        solA = simplify(simplify((M1**-1))*M2*simplify((M3**-1))*M4*mC)
        A_ = solA[0]
        B_ = solA[1]
    
    # -- Reflection and Transmission --
    divB_A = simplify(B_/A_)
    divB_A2 = rcollect(divB_A, exp(2*I*a_s*k_s))
    divF_A = simplify(F_/A_)
    R_coeff = simplify(divB_A*conjugate(divB_A).subs(conjugate(k_s), k_s)) # R=|B/A|^2
    T_coeff = simplify(divF_A*conjugate(divF_A).subs(conjugate(k_s), k_s)) # T=|F/A|^2
    R_coeff = collect(R_coeff, cos(4*a_s*l_s))
    T_coeff = collect(T_coeff, cos(4*a_s*l_s))
    
    R_vs_En = simplify(R_coeff.subs(sub_k_rev).subs(sub_l_rev))
    T_vs_En = simplify(T_coeff.subs(sub_k_rev).subs(sub_l_rev))
    NR_vs_En = simplify(R_vs_En.subs(sub_num))
    NT_vs_En = simplify(T_vs_En.subs(sub_num))
    
    # Maximum transmission values
    maxE = solve(T_vs_En-1, En_s)
    
    pprints("The Finite Square Well",
            "--- Solution of Schrödinger equations ---",
            "Left barrier", eq_bar1,
            "Quantum well", eq_well,
            "Right barrier", eq_bar2,
            "Substitutions", sub_l, sub_k,
            "After substitutions", eq_bar1_sub, eq_well_sub, eq_bar2_sub,
            
            "Solutions of differential equations",
            "sol_bar1", sol_bar1,
            "sol_well", sol_well, 
            "sol_bar2", sol_bar2,
                
            "Continuity Conditions",
            "psi(x) @ x=-a (2.163, 2.164)", eq_bc1, eq_bc_diff1,
            "psi(x) @ x= a (2.165, 2.166)", eq_bc2, eq_bc_diff2, 
            output_style="display")
    
    if way_no in [1, 2]:
        pprints(
            "--- Matrix Methods ---",
            "Continuity Conditions; eq_bc1, eq_bc_diff1 -> M1*A = M2*B",
            "{0}*{1}={2}*{3}".format(M1, mA, M2, mB),
            "Continuity Conditions; eq_bc2, eq_bc_diff2 -> M3*B = M4*F",
            "{0}*{1}={2}*{3}".format(M3, mB, M4, mC),
            
            "A=", mA, "B=", mB, "C=", mC,
            "M1=", M1, "M2=", M2, "M3=", M3, "M4=", M4,
            "A = M1^-1*M2*B",
            "B = M3^-1*M4*F",
            "=> A = M1^-1*M2*M3^-1*M4*F",
            "B= (2.167)", B_,
            "F= (2.168)", F_,
            output_style="display")
        
    pprints("--- Reflection and Transmission ---",
             "B/A", divB_A, "or", divB_A2,
             "F/A", divF_A,
             "R=|B/A|^2=", R_coeff,
             "T=|F/A|^2=", T_coeff,
             "R(E)=", R_vs_En,
             "T(E)=", T_vs_En,
             "hbar=1, V0=1 case:",
             "R(E)=", NR_vs_En,
             "T(E)=", NT_vs_En,
             
             "Maximum transmission values:",
             "E=", maxE,
              output_style="display")
    
    print("Fig. 2.19, Transmissin, reflection coefficients as a function of energy.")
    plot_sympfunc([NT_vs_En, NR_vs_En], (0.01, 5, 301), plabels=["T","R"], xlabel="$E$", ylabel="$T,R$")


####---> p2.23 todo
if "p2.33" in sets.flow:
    # --- p2.33 The Finite Barrier ---
    way_no = 1
    print(
    """
    Refer to ch2.6
    The Finite Barrier
    A general solution to such sets.flow needs some other methods like in
    Transmission and Reflection of Electrons from an Arbitrary Potential
    - Shun Lien Chuang-Physics of Photonic Devices-Wiley (2009) p144.
    - Giuseppe Grosso, Giuseppe Pastori Parravicini Solid State Physics, Second Edition (2013) p13.
    """)
    print("{}.way".format(way_no))
    
    # Symbols
    a_s  = Symbol('a', real=True, positive=True)
    En_s = Symbol('En', real=True, positive=True)
    l_s  = Symbol('l', real=True, positive=True)
    k_s  = Symbol('k', real=True, positive=True)
    m_s  = Symbol('m', real=True, positive=True)
    [A_, B_, C_, D_, F_] = symbols('A B C D F', real=True)
    c1, c2 = symbols('C1 C2')
    
    # Potential & energy expressions
    fV = Piecewise((0, x > a_s), (0, x < -a_s), (+V0, True))
    fE = lambda _x: En_s
    
    # -- Solution of Schrödinger equations --
    # Schrodinger equations: d^2 psi/dx^2 + 2m(E - V)/hbar^2 * psi = 0
    eq_bar1 = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[0][0])/hbar**2 * psix, 0)
    eq_well = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[1][0])/hbar**2 * psix, 0)
    eq_bar2 = Eq(diff(psix, x, 2) + 2*m_s*(fE(x) - fV.args[0][0])/hbar**2 * psix, 0)
    
    # E < V0 case:
    # Substitutions.
    sub_l = {En_s: V0 - hbar**2*l_s**2/(2*m_s)}
    sub_k = {En_s: hbar**2*k_s**2/(2*m_s)}
    sub_l_rev = {l_s: sqrt(2*m_s*(V0 - En_s))/hbar}
    sub_k_rev = {k_s: sqrt(2*m_s*En_s)/hbar}
    sub_num = [(a_s, 1), (hbar, 1), (m_s, 1), (V0, 1), (En_s, x)]
    
    eq_bar1_sub = simplify(eq_bar1.subs(sub_k))
    eq_well_sub = simplify(eq_well.subs(sub_l))
    eq_bar2_sub = simplify(eq_bar2.subs(sub_k))

    # Solutions of Schrodinger equations (plane waves outside, exponentials inside barrier).
    sol_bar1 = A_*exp(I*k_s*x) + B_*exp(-I*k_s*x)
    sol_well = dsolve(eq_well_sub, psix).subs({c1: D_, c2: C_}).rhs
    sol_bar2 = F_*exp(I*k_s*x)
    
    # Derivatives of solutions.
    dsol_bar1 = diff(sol_bar1, x)
    dsol_well = diff(sol_well, x)
    dsol_bar2 = diff(sol_bar2, x)
    
    # Boundary conditions.
    eq_bc1 = Eq(sol_bar1.subs(x, -a_s), sol_well.subs(x, -a_s))
    eq_bc2 = Eq(sol_well.subs(x, a_s), sol_bar2.subs(x, a_s))
    eq_bc_diff1 = Eq(dsol_bar1.subs(x, -a_s), dsol_well.subs(x, -a_s))
    eq_bc_diff2 = Eq(dsol_well.subs(x, a_s), dsol_bar2.subs(x, a_s))
    
    # -- Matrix Methods --
    # 1. Way, Matrix Method.
    if way_no == 1:
        M1 = linear_eq_to_matrix([eq_bc1.lhs, eq_bc_diff1.lhs], [A_, B_])[0]
        M2 = linear_eq_to_matrix([eq_bc1.rhs, eq_bc_diff1.rhs], [C_, D_])[0]
        M3 = linear_eq_to_matrix([eq_bc2.lhs, eq_bc_diff2.lhs], [C_, D_])[0]
        M4 = linear_eq_to_matrix([eq_bc2.rhs, eq_bc_diff2.rhs], [F_])[0]
        
        (mA, mB, mC) = (Matrix([[A_], [B_]]),
                        Matrix([[C_], [D_]]),
                        Matrix([F_]))
    
    # 2. Way, Matrix Method.
    elif way_no == 2: 
        M1 = linear_eq_to_matrix([eq_bc1.lhs, eq_bc_diff1.lhs], [A_*exp(-I*k_s*a_s), B_*exp(I*k_s*a_s)])[0]
        M2 = linear_eq_to_matrix([eq_bc1.rhs, eq_bc_diff1.rhs], [C_, D_])[0]
        M3 = linear_eq_to_matrix([eq_bc2.lhs, eq_bc_diff2.lhs], [C_, D_])[0]
        M4 = linear_eq_to_matrix([eq_bc2.rhs, eq_bc_diff2.rhs], [F_*exp(I*k_s*a_s)])[0]
        
        (mA, mB, mC) = (Matrix([[A_*exp(-I*k_s*a_s)], [B_*exp(I*k_s*a_s)]]),
                        Matrix([[C_], [D_]]),
                        Matrix([F_*exp(I*k_s*a_s)]))
        
    # 3. Way, Nonlinear solution method.    
    elif way_no == 3:
        sol = nonlinsolve([eq_bc1.lhs-eq_bc1.rhs,
                           eq_bc_diff1.lhs-eq_bc_diff1.rhs,
                           eq_bc2.lhs-eq_bc2.rhs,
                           eq_bc_diff2.lhs-eq_bc_diff2.rhs], [A_, B_, C_, D_, F_])
        A_ = simplify(sol.args[0][0])
        B_ = simplify(sol.args[0][1])
    
    if way_no in [1, 2]:
        solA = simplify(simplify((M1**-1))*M2*simplify((M3**-1))*M4*mC)
        A_ = solA[0]
        B_ = solA[1]
    
    # -- Reflection and Transmission --
    divB_A = simplify(B_/A_)
    divB_A2 = rcollect(divB_A, exp(-2*I*a_s*k_s))
    divF_A = simplify(F_/A_)
    R_coeff = simplify(divB_A*conjugate(divB_A).subs(conjugate(k_s), k_s)) # R=|B/A|^2
    T_coeff = simplify(divF_A*conjugate(divF_A).subs(conjugate(k_s), k_s)) # T=|F/A|^2
    R_coeff = simplify(R_coeff.rewrite(cosh))
    T_coeff = simplify(T_coeff.rewrite(cosh))
    
    R_vs_En = simplify(R_coeff.subs(sub_k_rev).subs(sub_l_rev))
    T_vs_En = simplify(T_coeff.subs(sub_k_rev).subs(sub_l_rev))
    NR_vs_En = simplify(R_vs_En.subs(sub_num))
    NT_vs_En = simplify(T_vs_En.subs(sub_num))
    
    pprints("The Finite Barrier",
            "--- Solution of Schrödinger equations ---",
            "Left region", eq_bar1,
            "Barrier region", eq_well,
            "Right region", eq_bar2,
            "Substitutions", sub_l, sub_k,
            "After substitutions", eq_bar1_sub, eq_well_sub, eq_bar2_sub,
            
            "Solutions of differential equations",
            "sol_bar1", sol_bar1,
            "sol_well", sol_well, 
            "sol_bar2", sol_bar2,
                
            "Continuity Conditions",
            "psi(x) @ x=-a", eq_bc1, eq_bc_diff1,
            "psi(x) @ x= a", eq_bc2, eq_bc_diff2, 
            output_style="display")
    
    if way_no in [1, 2]:
        pprints(
            "--- Matrix Methods ---",
            "Continuity Conditions; eq_bc1, eq_bc_diff1 -> M1*A = M2*B",
            "{0}*{1}={2}*{3}".format(M1, mA, M2, mB),
            "Continuity Conditions; eq_bc2, eq_bc_diff2 -> M3*B = M4*F",
            "{0}*{1}={2}*{3}".format(M3, mB, M4, mC),
            
            "A=", mA, "B=", mB, "C=", mC,
            "M1=", M1, "M2=", M2, "M3=", M3, "M4=", M4,
            "A = M1^-1*M2*B",
            "B = M3^-1*M4*F",
            "=> A = M1^-1*M2*M3^-1*M4*F",
            output_style="display")
        
    pprints("--- Reflection and Transmission ---",
             "B/A", divB_A, "or", divB_A2,
             "F/A", divF_A,
             "R=|B/A|^2=", R_coeff,
             "T=|F/A|^2=", T_coeff,
             "R(E)=", R_vs_En,
             "T(E)=", T_vs_En,
             "hbar=1, V0=1 case:",
             "R(E)=", NR_vs_En,
             "T(E)=", NT_vs_En,
             
             "Maximum transmission values:",
             "E=", "maxE",
              output_style="display")
    
    print("Fig. 2.19, Transmission, reflection coefficients as a function of energy.")
    plot_sympfunc([NT_vs_En, NR_vs_En], (0.01, 0.99, 301), plabels=["T","R"], 
                  xlabel="$E$", ylabel="$T,R$")


####---> p2.38
if "p2.38" in sets.flow:
    [n_s,m_s,w_s,a_s] = symbols('n m omega a', real=True, positive=True)
    pm = Symbol(u'±')
    
    a_new = 2*a_s
    E_n_fn = lambda n_val: (n_val**2 * pi**2 * hbar**2)/(2*m_s*a_new**2)
    Psi_orig = lambda n_val: sqrt(2/a_s) * sin(n_val*pi*x/a_s)
    Psi_new = lambda n_val: sqrt(2/a_new) * sin(n_val*pi*x/a_new)
    C_n = lambda n_val: (sqrt(2)/a_s) * integrate((sin(pi*x/a_s) * sin(n_val*pi*x/a_new)), (x, 0, a_s))
    codd = pm*(4*sqrt(2)/(pi*(n_s**2-4)))
    integral = sin(pi*x/a_s) * (-hbar**2 / (2*m_s)) * diff((sin(pi*x/a_s)),x,2)
    H_exp = (2/a_s) * integrate(integral, (x,0,a_s))
    
    pprints("p2.38",
            "a)",
            "C_n = ",
            "if n is even except 2 ---> C_n = 0",
            "if n is odd:", codd, 
            "if n is 2:", C_n(2), 
            "And probability of getting E_n is P_n = (C_n)^2",
            "Most probable is E_2 = ", E_n_fn(2),
            "Probability is P_2 = ", C_n(2)**2,
            "b)",
            "The next most probable is E_1 = ", E_n_fn(1),
            "Probability is P_1 = ", C_n(1)**2, (C_n(1)**2).evalf(),
            "c)",
            "<H> = ", H_exp,
            "Same as before",
            output_style="display")


####---> p2.41

####---> p2.41
if "p2.41" in sets.flow:
    # --- 2.41 ---
    # a)
    [A_s, m_s, w_s] = symbols('A m omega', real=True, positive=True)
    psi_expr = A_s*(1-2*sqrt(m_s*w_s/hbar)*x)**2*exp(-m_s*w_s*x**2/(2*hbar))
    psi = Wavefunction(psi_expr, x)
    norm2 = simplify(integrate(expand(conjugate(psi_expr)*psi_expr), (x, -oo, oo)))
    normconst = solve(Eq(norm2, 1), A_s)[0]
    npsi = Wavefunction(psi_expr.subs({A_s:normconst}), (x, -oo, oo))
    H_op = DifferentialOperator(-hbar**2/(2*m_s)*Derivative(f(x),x,2) + S(1)/2*m_s*w_s**2*x**2*f(x), f(x))
    H_npsi = qapply(H_op*npsi)
    cnpsi_H_npsi = expand(conjugate(npsi.expr)*H_npsi.expr)
    expH = simplify(integrate(cnpsi_H_npsi, (x,-oo,oo)))

    pprints("\n p2.41: Time evolution of harmonic oscillator.",
            "psi=", psi,
            "a)",
            "npsi=", npsi,
            "npsi.expr=", npsi.expr,
            "normalization constant=", normconst,
            "H=", H_op,
            "H.function=", H_op.function,
            "H.variables=", H_op.variables,
            "qapply(H*npsi)=", H_npsi,
            "<psi|H|psi>=", expH,
            "expH.evalf()=", expH.evalf(),
            "b) todo",
            output_style="display"           
            )

####---> ch2.3.2

####---> ch2.3.2
if "ch2.3.2" in sets.flow:
    # --- ch2.3.2 solve diff eq.
    [En_s,m_s,w_s] = symbols('En m w', real=True, positive=True)
    fV = Rational(1,2)*m_s*w_s**2*x**2
    schEq = oqmec.SchrodingerEq_Time_Independent.xreplace({oqmec.Psi:psix, oqmec.V:fV, En():En_s})
    solschEq = dsolve(schEq, psix, hint='2nd_power_series_ordinary', n=6)
    pprints(
        "p2.3.2: Analytic Method (Harmonic Oscillator)",
        "Schrödinger Equation=", schEq,
        "Solution=", solschEq,
        output_style="display")


#### Chapter 3 Formalism

####--->  3.1 Hilbert Space
####--->  3.2 Observables
####--->  3.2.1 Hermitian Operators
####--->  3.2.2 Determinate States
####--->  3.3 Eigenfunctions of A Hermitian Operator
####--->  3.3.1 Discrete Spectra
####--->  3.3.2 Continuous Spectra
####--->  3.4 Generalized Statistical Interpretation
####--->  3.5 The Uncertainty Principle
####--->  3.5.1 Proof of the Generalized Uncertainty Principle
####--->  3.5.2 The Minimum-Uncertainty Wave Packet
####--->  3.5.3 The Energy-Time Uncertainty Principle
####--->  3.6 Dirac Notation

####---> p3.22

####---> p3.22
if "p3.22" in sets.flow:
    (one, two, three) = (Ket(1), Ket(2), Ket(3))
    ket_a = I*one - 2*two - I*three    
    ket_b = I*one + 2*three
    # op_A = Operator(qapply(ket_a*Dagger(ket_b))) alternative
    # op_A = |a><b|
    op_A = OuterProduct(ket_a, Dagger(ket_b))
    
    MA =[]
    strMA=[]
    for i in range(1,4): # Iteration over rows.
        row = []
        strrow = []
        for j in range(1,4): # Iteration over columns
            strrow.append("<{0}|A|{1}>".format(i,j))
            row.append(qapply(Bra(i)*op_A*Ket(j))) # <i|A|j>
        MA.append(row)
        strMA.append(strrow)
    
    mA = Matrix(MA)
        
    pprints("p3.22:","",
            "[i  for i in range(1,4)]=", [i  for i in range(1,4)],
            "|a>=", ket_a,
            "<b|=", ket_b,
            "a)",
            "<a|=", Dagger(ket_a),
            "<b|=", Dagger(ket_b),
            
            "b)",
            "<a|b>=", qapply(Dagger(ket_a)*ket_b),
            "<b|a>=", qapply(Dagger(ket_b)*ket_a),
            "<b|a>=<a|b>*", Dagger(qapply(Dagger(ket_a)*ket_b)),
            
            "b)",
            "A=|a><b|=", op_A,
            
            "c)",
            "MA", MA,
            "Qmn=Amn=<m|A|n>=", strMA,
            "MA=Matrix(MA)=", Matrix(MA),
            
            "Is MA Hermitian?",
            "mA == simplify(mA.conjugate().T)", mA == simplify(mA.conjugate().T),
            
            output_style="display"        
            )    

#######---> p3.30
if "p3.30" in sets.flow:
    [A_s,a_s] = symbols('A a', real=True, positive=True)
    p_s = symbols('p', real=True)
    p_pos = Symbol('p_pos', real=True, positive=True)
    
    # Position space calculations.
    f_expr = A_s/(x**2+a_s**2)
    psi = Wavefunction(f_expr, (x, -oo, oo))
    npsi = psi.normalize()
    solA = solve(psi.norm**2-1, A_s)
    expX = integrate(conjugate(npsi.expr)*x*npsi.expr, (x, -oo, oo))
    expX2 = integrate(conjugate(npsi.expr)*x**2*npsi.expr, (x, -oo, oo))
    sigmaX = simplify(sqrt(expX2 - expX**2))
    
    # Momentum space calculations (even cosine transform preserves Abs(p)).
    phi = simplify(sqrt(2/(pi*hbar)) * integrate(cos(p_pos*x/hbar)*npsi.expr, (x, 0, oo))).subs(p_pos, Abs(p_s))
    wfphi = Wavefunction(phi, (p_s, -oo, oo))
    phi_pos = phi.subs(Abs(p_s), p_pos)
    phi_norm = simplify(sqrt(2 * integrate(conjugate(phi_pos)*phi_pos, (p_pos, 0, oo))))
    expP = simplify(integrate(conjugate(phi_pos)*p_pos*phi_pos, (p_pos, 0, oo)) -
                    integrate(conjugate(phi_pos)*p_pos*phi_pos, (p_pos, 0, oo)))
    expP2 = simplify(2 * integrate(conjugate(phi_pos)*p_pos**2*phi_pos, (p_pos, 0, oo)))
    sigmaP = simplify(sqrt(expP2 - expP**2))
    sigmaXsigmaP = simplify(sigmaX * sigmaP)
    
    pprints("p3.30:","",
            "Fourier Transforms, Change of Basis from Position Space to Momentum Space",
            "a)",
            "Wavefunction in position space=",
            r"\psi(x,0)=", psi,
            "A=", solA,
            r"normalized \psi(x,0)=", npsi,
            
            "b)",
            "<x>=", expX,
            "<x^2>=", expX2,
            r"sigmaX=\Delta x=", sigmaX,
            
            "c)",
            "Wavefunction in momentum space",
            r"\phi(p,0)=", phi,
            r"Norm of \phi(p,0)=", phi_norm,
            
            "d)",
            "at t=0,",
            "<p>=", expP,
            "<p^2>=", expP2, 
            r"<sigmaP>=\Delta p=", sigmaP,
            
            "e)",
            "Checking the Heisenberg uncertainty principle for this state.",
            r"\Delta x \Delta p=", sigmaXsigmaP,
            
            output_style="display"        
            ) 


#### Chapter 4 Quantum Mechanics in Three Dimensions

#######---> 4.1 Schrodinger Equation in Spherical Coordinates
if "p4.1" in sets.flow:
    [xop, yop, zop] = [XOp(), YOp(), ZOp()]
    pxop = PxOp()
    pyop = HermitianOperator('Py')
    
    com_xy = Commutator(xop, yop)
    com_xop_pxop = Commutator(xop, pxop)
    com_xop_pyop = Commutator(xop, pyop)
    com_yop_pxop = Commutator(yop, pxop)
    com_pxop_xop = Commutator(pxop, xop)
    com_pxop_pyop = Commutator(pxop, pyop)
        
    pprints("p4.1 Operators",
            "Overview of operators, basis and representations in QM."
            
            "a)",
            "represent(XOp(), basis=X)", represent(XOp(), basis=X),
            "represent(Px, basis=X)", represent(Px, basis=X),
            "[x, y]=", com_xy, com_xy.doit(),
            "[x, px]=", com_xop_pxop, com_xop_pxop.doit(),
            ".doit != .expand(commutator=True)",
            "[y, px]=", com_yop_pxop, com_yop_pxop.doit(),
            "[px, x]=", com_pxop_xop, com_pxop_xop.doit(),
            
            "[x, py]=", com_xop_pyop, com_xop_pyop.doit(),
            
            "[px, py]=", com_pxop_pyop, com_pxop_pyop.doit(),
            
            "b) todo",
            
            "c) todo",
            output_style="display")

####--->  4.1.1 Sepatation of Variables

####--->  4.1.2 The Angular Equation

####--->  4.1.3 The Radial Equation

####---> e4.1

####---> e4.1 Infinite Spherical Well
if "e4.1" in sets.flow:
    [l_s,k_s,r_s,m_s,C1_s] = symbols('l k r m C1', real=True, positive=True)
    En_s = Symbol('E_n', real = True, positive = True)
    u = Function('u')(r_s)
    
    sub_k = {k_s:sqrt(2*m_s*En_s)/hbar}
    diffEq = Eq(u.diff(r_s,2), (l_s*(l_s+1)/r_s**2 - k_s**2)*u)
    sol_u = dsolve(diffEq, u, check=True)
    sol_u2 = sol_u.rewrite(jn)
    
    u3 = lambdify((r_s, l_s), sol_u2.rhs, modules='sympy')
    u4 = sqrt(r_s)*(sqrt(2)*C1_s*sqrt(k_s)*sqrt(r_s)*jn(sqrt(l_s*(l_s + 1) + 0.25) - 0.5, k_s*r_s)/sqrt(pi))
    u4 = lambdify((r_s, l_s), u4, modules='sympy')
    
    def fEn(l_val,n_val):
        """
        l_val = l number,
        n_val = # of zeros
        """
        res = []
        zeros = jn_zeros(l_val,n_val)
        for i in range(n_val):
            res.append(hbar**2*zeros[i]/(2*m_s*a**2))
        return(res)
    
    print("Spherical Bessel Function of order l, jn_l(l,x)")
    for i in range(4):
        pprints("j_l={0}(x)=".format(i),
                expand_func(jn(i,x)),
                output_style="display")
        
    print("Spherical Neumann Function of order l, yn_l(l,x)")
    for i in range(4):
        pprints("y_l={0}(x)=".format(i),
                expand_func(yn(i,x)),
                output_style="display")
                  
    pprints("e4.1 Infinite Spherical Well",
            diffEq,
            "u(r,l)=", sol_u,
            "u(r,l)=", sol_u2,
            "u(r,l)=", u3,
            "After appying r=a => u(a,l)=0 boundary condition, in the solution Neumann function part must vanish",  u4(r_s,l_s),
            "Energy eigenvalues= E(0,3)=", fEn(0,3),
            output_style="display")
    
    plot(jn(0,x), jn(1,x), jn(2,x), (x,0,14))

####--->  4.2 The Hydrogen Atom

####---> ch4.2

####---> p4.2
if "ch4.2" in sets.flow:
    oqmec.Psi = oqmec.hydrogen.psi_sy(3,0,0).rhs
    exp_invr = oqmec.exp_fxSph(1/r)
    exp_invr2 = oqmec.exp_fxSph(1/r**2)
    
    pprints("ch4.2 The Hydrogen Atom",
            "oqmec.exp_fxSph(1/r)=", exp_invr,
            "oqmec.exp_fxSph(1/r).doit()", exp_invr.doit(),
            "oqmec.exp_fxSph(1/r^2)=", exp_invr2,
            "oqmec.exp_fxSph(1/r^2).doit()", exp_invr2.doit())

    # Mathematica Client
    try:
        from wolframclient.evaluation import WolframLanguageSession
        from wolframclient.language import wl, wlexpr
        from sympy.parsing.mathematica import parse_mathematica
        
        oqmec.Psi = oqmec.hydrogen.psi_sy(n,0,0).rhs
        expinvr = oqmec.exp_fxSphR(1/r).rhs
        session = WolframLanguageSession()
        math_expr = wlexpr(mathematica_code(expinvr))
        pprints("<1/r>", math_expr)
    except ImportError:
        print("wolframclient is not installed; skipping Mathematica evaluation.")

####--->  4.2.1 The Radial Wave Function

####---> ch4.2.1

####---> chp4.2.1
if "ch4.2.1" in sets.flow:
    [a0, c0, epsilon_0, m_e, e] = symbols("a0 c0 epsilon_0 m_e e")
    n_sym, l_sym, m_sym = symbols("n l m")
    a0 = 4*pi*epsilon_0*hbar**2/(m_e*e**2)    # Bohr radius
    
    for i in range(5):
        for j in range(i):
            pprints("R_{}{}=".format(i,j),
                    R_nl(i, j, r, Z=1/a),
                    output_style="display")
            
    pprints("ch4.2.1",
            "R_nl=", R_nl(n_sym, l_sym, r, Z=1/a),
            "R_10=", R_nl(1, 0, r, Z=1/a),
            "R_n0=", [R_nl(i, 0, r, Z=1/a) for i in range(1,4)],
            "R_nl=",
            [[R_nl(i, j, r, Z=1/a) for j in range(i)] for i in range(5)],
            
            "(4.89)",
            "psi_nlm=", Psi_nlm(n_sym, l_sym, m_sym, r, phi, theta, Z=1/a),
            "psi_200=", Psi_nlm(2, 0, 0, r, phi, theta, Z=1/a),
            "psi_200=", simplify(Psi_nlm(2, 0, 0, r, phi, theta, Z=1/a)),
            output_style="display")   

####---> fig4.4

####---> fig4.4
if "fig4.4" in sets.flow:
    # --- fig4.4 Graphs of the first few hydrogen radial wave functions
    r_labels = [f"$R_{{{i}{j}}}$" for i in range(1, 4) for j in range(i)]
    plot_sympfunc(
        [R_nl(i, j, b*a, Z=1/a).subs({a:1, b:x}) for i in range(1, 4) for j in range(i)],
        (0, 18, 100), plabels=r_labels, xlabel=r"$r/a$", ylabel=r"$a^{3/2} R_{nl}(r)$")
    plt.axis([0, 18, -0.2, 0.9])
    annotate = [['10', (1.1, 0.75)],
                 ['20', (0.5, 0.5)],
                 ['30', (0.10, 0.25)],
                 ['21', (0.10, 0.05)],
                 ['31', (2.3, 0.25)]]
    [plt.annotate(annotate[i][0], xy=annotate[i][1]) for i in range(len(annotate))]
    
    plot_sympfunc(
        [R_nl(i, j, r, Z=1/a).subs({a:1, r:x}) for i in range(1, 4) for j in range(i)],
        (0, 18, 100), plabels=r_labels, xlabel=r"$r/a$", ylabel=r"$a^{3/2} R_{nl}(r)$")
    plt.axis([0, 18, -0.2, 0.9])
    annotate = [['10', (1.1, 0.75)],
                 ['20', (0.5, 0.5)],
                 ['30', (0.10, 0.25)],
                 ['21', (0.10, 0.05)],
                 ['31', (2.3, 0.25)]]
    [plt.annotate(annotate[i][0], xy=annotate[i][1]) for i in range(len(annotate))]

####---> p4.11

####---> p4.11
if "p4.11" in sets.flow:
    # --- 4.11 todo plot psi_nlm
    n_sym, l_sym, m_sym = symbols("n l m")
    pprints("p4.11",
        "a)",
        "psi_nlm=", Psi_nlm(n_sym, l_sym, m_sym, r, phi, theta, Z=1/a),
        "psi_200=", Psi_nlm(2, 0, 0, r, phi, theta, Z=1/a),
        "psi_200=", simplify(Psi_nlm(2, 0, 0, r, phi, theta, Z=1/a)),
        
        "b)",
        "psi_211=", Psi_nlm(2, 1, 1, r, phi, theta, Z=1/a),
        "psi_210=", Psi_nlm(2, 1, 0, r, phi, theta, Z=1/a),
        "psi_21-1=", Psi_nlm(2, 1, -1, r, phi, theta, Z=1/a),
        output_style="display")   

####---> p4.12

####---> p4.12
if "p4.12" in sets.flow:
    # --- 4.12 Laguerre polynomials
    pprints(
        "a)", [laguerre(i, x) for i in range(4)],
        "todo b)",
        "todo c)",
        output_style="display")

####---> p4.13

####---> p4.13
if "p4.13" in sets.flow:
    # --- 4.13 <psi|r|psi> etc.
    a_s = symbols('a', real=True, positive=True)
    psi100 = Psi_nlm(1, 0, 0, r, phi, theta, Z=1/a_s)
    psi211 = Psi_nlm(2, 1, 1, r, phi, theta, Z=1/a_s)
    x_sph = r*sin(theta)*cos(phi)
    
    if sets.use_libphysics:
        oqmec.Psi = psi100
        pprints(
            "p4.13",
            "a)",
            "psi_100=", psi100,
            "<r>=",   oqmec.exp_fxSph(r), oqmec.exp_fxSph(r).doit(),
            "<r^2>=", oqmec.exp_fxSph(r**2), oqmec.exp_fxSph(r**2).doit(),
            "<r^n>=", oqmec.exp_fxSph(r**n), oqmec.exp_fxSph(r**n).doit(),
            
            "b)",
            "<x>=",   oqmec.exp_fxSph(x_sph), oqmec.exp_fxSph(x_sph).doit(),
            "<x^2>=", oqmec.exp_fxSph(x_sph**2), oqmec.exp_fxSph(x_sph**2).doit(),
            output_style="display")
        
        oqmec.Psi = psi211
        pprints(
            "c)",
            "psi_211=", psi211,
            "<x>=",   oqmec.exp_fxSph(x_sph), oqmec.exp_fxSph(x_sph).doit(),
            "<x^2>=", oqmec.exp_fxSph(x_sph**2), oqmec.exp_fxSph(x_sph**2).doit(),
            output_style="display")
        
        
    else:
        def _exp_sph(psi_fn, expr):
            return integrate(conjugate(psi_fn)*expr*psi_fn*r**2*sin(theta), (r, 0, oo), (theta, 0, pi), (phi, 0, 2*pi))
        pprints(
            "p4.13",
            "a)",
            "psi_100=", psi100,
            "<r>=", _exp_sph(psi100, r),
            "<r^2>=", _exp_sph(psi100, r**2),
            
            "b)",
            "<x>=", _exp_sph(psi100, x_sph),
            "<x^2>=", _exp_sph(psi100, x_sph**2),
            
            "c)",
            "psi_211=", psi211,
            "<x>=", _exp_sph(psi211, x_sph),
            "<x^2>=", _exp_sph(psi211, x_sph**2),
            output_style="display")

####---> p4.14

####---> p4.14
if "p4.14" in sets.flow:
    # --- 4.14 todo
    psi100 = Psi_nlm(1, 0, 0, r, phi, theta, Z=1/a)
    p_r = abs(psi100)**2 * 4 * pi * r**2
    
    pprints("p4.14",
        "psi_100=", psi100,
        "p(r)=", p_r,
        "dp(r)/dr=", simplify(diff(p_r, r)),
        "r=", solve(diff(p_r, r), r),
        output_style="display")

####---> p4.15

####---> p4.15
if "p4.15" in sets.flow:
    [a_s, ee, E_2] = symbols('a ee E_2', real=True, positive=True)
    eps0 = symbols("epsilon_0", real=True)
    sub_a = {a_s:(4*pi*eps0*hbar**2)/(m*ee**2)}
    sub_exp = {1 - exp(2*I*phi):-2*I*sin(phi)*exp(I*phi)}
    sub_E_2 = {(4*a_s*hbar*r - I*t)/(8*a_s**2*hbar):(I*t*E_2/hbar + hbar*r /(hbar*2*a_s))}
    V_c = -ee**2/(4*pi*eps0*r)
    
    psi211  = Psi_nlm(2, 1, 1, r, phi, theta, Z=1/a_s)
    psi21_1 = Psi_nlm(2, 1, -1, r, phi, theta, Z=1/a_s)
    psi = 1/sqrt(2)*(psi211 + psi21_1)
    psi_rt = psi*exp(-I * E_nl(2 , Z=1/a_s) * t / hbar)
    oqmec.Psi = psi
    expV = oqmec.exp_fxSph(V_c).doit()
    
    pprints(
        "\n p4.15",
        "a)",
        "psi(r,t)=", simplify(simplify(psi_rt).subs(sub_exp)).subs(sub_E_2),
        
        "b)",
        "V=", V_c,
        "psi=", psi,
        "<V>=", expV,
        "<V>=", expV.rhs.subs(sub_a),
        output_style="display")

####--->  4.2.2 The Spectrum of Hydrogen

####--->  4.3 Angular Momentum

####--->  4.3.1 Eigenvalues

####---> ch4.3.1

####---> p4.3.1
if "ch4.3.1" in sets.flow:
    """
    Angular momentum Lx, Ly, Lz etc.
    Angular momentum commutation relations.
    Overview of operators, basis and representations in QM.
    todo: [Lx, Ly] = i*hbar*Lz could not be completed.
    """
    C_coord = CoordSys3D('C')    
    [p_x, p_y, p_z] = symbols('p_x p_y p_z')
    
    psiX = Wavefunction(x, x)
    psiY = Wavefunction(y, x)
    psiZ = Wavefunction(z, x)

    P_x = DifferentialOperator(-I*hbar*Derivative(f(x), x, 1, evaluate=True), f(x))
    P_y = DifferentialOperator(-I*hbar*Derivative(f(y), y, 1, evaluate=True), f(y))
    P_z = DifferentialOperator(-I*hbar*Derivative(f(z), z, 1, evaluate=True), f(z))
    
    r_vec = C_coord.x*C_coord.i + C_coord.y*C_coord.j + C_coord.z*C_coord.k
    p_vec = p_x*C_coord.i + p_y*C_coord.j + p_z*C_coord.k
    L_vec = r_vec.cross(p_vec)  
    L_x = (L_vec.dot(C_coord.i)).subs({p_y:P_y, p_z:P_z})
    L_y = (L_vec.dot(C_coord.j)).subs({p_z:P_z, p_x:P_x})
    L_z = (L_vec.dot(C_coord.k)).subs({p_x:P_x, p_y:P_y})
    L2 = qapply(L_x*L_x).doit() + qapply(L_y*L_y).doit() + qapply(L_z*L_z).doit()
    Lplus = L_x + I*L_y
    Lmin = L_x - I*L_y
    
    def comm(pop1, pop2):
        res = qapply(pop1*pop2) - qapply(pop2*pop1)
        return(res)
    
    pprints("ch4.3.1",
            "Overview of operators, basis and representations in QM.",
            "represent(P_x, basis=X)", represent(P_x, basis=X),
            "qapply(P_x*psiX).doit().expr=", qapply(P_x*psiX).doit().expr,
            "L_x=", L_x,
            "L_y=", L_y,
            "L_z=", L_z,
            "4.99",
            "[Lx, Ly]=", Commutator(L_x, L_y).doit(),
            "[Ly, Lz]=", Commutator(L_y, L_z).doit(),
            "[Lz, Lx]=", Commutator(L_z, L_x).doit(),
            "[L2, Lx]=", Commutator(L2, L_x).expand(commutator=True).doit(),
            
            "todo",
            "qapply(P_y*psiX).doit().expr gives -i*hbar must be 0",
            
            output_style="display")    

####--->  4.3.2 Eigenfunctions

####--->  4.4 Spin

# $S=S_x\hat{i}+S_y\hat{j}+S_z\hat{k}$
#
# $n=n_x\hat{i}+n_y\hat{j}+n_z\hat{k}$
#
# $S_n = S.n$

####---> ch4.4

####---> ch4.4
if "ch4.4" in sets.flow:
    n_vec = sin(theta)*cos(phi)*C.i + sin(theta)*sin(phi)*C.j + cos(theta)*C.k
    nx, ny, nz = [n_vec.components[C.i], n_vec.components[C.j], n_vec.components[C.k]] 
    display(Math(r"n_x="), nx)
    pprints(Eq(Symbol('n_x'), nx),
            Eq(Symbol('n_y'), ny),
            Eq(Symbol('n_z'), nz))
    
    Sv = oqmec.Sx.rhs*C.i + oqmec.Sy.rhs*C.j + oqmec.Sz.rhs*C.k
    Sn1 = Sv.dot(n_vec)
    Sn = trigsimp(Sv.dot(n_vec).doit())
    display(n_vec, Sv, Sn1, Sn)

    lam_eig = Symbol('lambda')
    Sn.eigenvals()
    det(Sn-lam_eig*eye(2))
    solve(det(Sn-lam_eig*eye(2)), lam_eig)

    l1 = ((oqmec.Sx.rhs.doit()*nx)**2).eigenvals()
    l2 = ((oqmec.Sy.rhs.doit()*ny)**2).eigenvals()
    l3 = ((oqmec.Sz.rhs.doit()*nz)**2).eigenvals()
    lam_sum = sqrt(simplify(list(l1.keys())[0] + list(l2.keys())[0] + list(l3.keys())[0]))
    display(l1, l2, l3, lam_sum)

    display((oqmec.Sx.rhs.doit()*nx)**2,
            (oqmec.Sy.rhs.doit()*ny)**2,
            (oqmec.Sz.rhs.doit()*nz)**2)

    l1 = solve(det((oqmec.Sx.rhs.doit()*nx)**2 - S('l1')*eye(2)), S('l1'))
    l2 = solve(det((oqmec.Sy.rhs.doit()*ny)**2 - S('l2')*eye(2)), S('l2'))
    l3 = solve(det((oqmec.Sz.rhs.doit()*nz)**2 - S('l3')*eye(2)), S('l3'))
    lam_sum2 = sqrt(l1[0] + l2[0] + l3[0])
    ls = simplify(lam_sum2)
    display(l1, l2, l3, lam_sum2, ls)

    Sn2 = (oqmec.Sx.rhs.doit()*nx)**2 + (oqmec.Sy.rhs.doit()*ny)**2 + (oqmec.Sz.rhs.doit()*nz)**2
    display("Output with display",
            Math(r'S_n^2='), Sn2, 
            Eq(Symbol('S_n^2'), UnevaluatedExpr(Sn2)), 
            "Eigenvalues of Sn^2=", Sn2.eigenvals(),
            "Root of Eigenvalues of Sn^2=", sqrt(Sn2.eigenvals().popitem()[0]))
    pprints("Output with pprints",
            Math(r'S_n^2='), Sn2, 
            Eq(Symbol('S_n^2'), UnevaluatedExpr(Sn2)), 
            "Eigenvalues of Sn^2=", Sn2.eigenvals(),
            "Root of Eigenvalues of Sn^2=", sqrt(Sn2.eigenvals().popitem()[0]))

####--->  4.4.1 Spin 1/2

####---> ch4.4.1

####---> ch4.4.1 Spin 1/2
if "ch4.4.1" in sets.flow:
    class SzUpKet(Ket):
        def _represent_SzOp(self, basis, **options):
            return Matrix([1,0])
    class SzDownKet(Ket):
        def _represent_SzOp(self, basis, **options):
            return Matrix([0,1])
    class SzOp(Operator):
        pass
    
    Sz_op = SzOp('Sz')
    up = SzUpKet('up')
    down = SzDownKet('down')
    
    pprints("ch4.4.1",
            "Spin 1/2",
            "SymPy codes by using J",
            "Sz -> Jz, S^2 -> J^2 correspondence",
            "4.134",
            "[Jx, Jy]=", Commutator(Jx, Jy), Commutator(Jx, Jy).doit(),
            "[Jy, Jz]=", Commutator(Jy, Jz).doit(),
            "[Jz, Jx]=", Commutator(Jz, Jx).doit(),
            
            "4.135",
            "Jz|s,m> = hbar|s,m>",
            "qapply(Jz*JzKet(s,m))=", Jz*JzKet(s,m), qapply(Jz*JzKet(s,m)),
            "qapply(Jz*JzKet(1,1))=", Jz*JzKet(1,1), qapply(Jz*JzKet(1,1)),
            "J2|s,m> = hbar|s,m>",
            "qapply(J2*JzKet(s,m))=", J2*JzKet(s,m), simplify(qapply(J2*JzKet(s,m))),
            "qapply(J2*JzKet(1,1))=", J2*JzKet(1,1), qapply(J2*JzKet(1,1)),
            
            "4.136",
            "J+|s,m> = hbar*sqrt(s(s+1)-m(m+1))|s,(m+1)>",
            "qapply(Jplus*JzKet(s,m))=", Jplus*JzKet(s,m), qapply(Jplus*JzKet(s,m)),
            
            "4.143",
            "J^2", J2, represent(J2),
            
            "4.145",
            "J_z", Jz, represent(Jz),
            
            "4.146",
            "J+", Jplus, represent(Jplus),
            "J-", Jminus, represent(Jminus),
            
            "4.147",
            "Jx", Jx, represent(Jx),
            "Jy", Jy, represent(Jy),
            
            "4.148",
            "sigma_x", Pauli(1), oqmec.sigmax,
            "sigma_y", Pauli(2), oqmec.sigmay,
            "sigma_z", Pauli(3), oqmec.sigmaz,
            
            "Hand-made codes",
            "Sz = SzOp('Sz')=", Sz_op,
            "up = SzUpKet('up')=", up,
            "down = SzDownKet('down')=", down,
            "represent(up, basis=Sz)=",   represent(up, basis=Sz_op),
            "represent(down, basis=Sz)=", represent(down, basis=Sz_op),
            output_style = "display")

####---> e4.2

####---> e4.2 Spin 1/2 particle
if "e4.2" in sets.flow:
    """
    Spin 1/2 particle
    
    Sz*X = eigenvals(Sz)*eigenvecs(Sz)*[a b]
    represent(Jz)*X == eigvalSz*eigvecSz*coeffs
    
    todo put into library.
    """
    X_state = 1/sqrt(6)*Matrix([1+I,2])
    coeffs = Matrix([a,b])
    
    (eigvecSx, eigvalSx) = represent(Jx).diagonalize(normalize=True)
    (eigvecSy, eigvalSy) = represent(Jy).diagonalize(normalize=True)
    (eigvecSz, eigvalSz) = represent(Jz).diagonalize(normalize=True)
    
    probampX = eigvalSx.inv()*eigvecSx.inv()*represent(Jx)*X_state
    probampY = eigvalSy.inv()*eigvecSy.inv()*represent(Jy)*X_state
    probampZ = eigvalSz.inv()*eigvecSz.inv()*represent(Jz)*X_state
    
    (probSx, probSy, probSz)  = (Matrix([Abs(probampX[0])**2,
                                         Abs(probampX[1])**2]),
                                 Matrix([Abs(probampY[0])**2,
                                         Abs(probampY[1])**2]),
                                 Matrix([Abs(probampZ[0])**2,
                                         Abs(probampZ[1])**2]))
    
    pprints("e4.2 Spin 1/2 particle",
            "X=", X_state,
            
            "<Sx>=<Xdagger Sx X>=", simplify(Dagger(X_state)*represent(Jx)*X_state),
            "<Sy>=<Xdagger Sy X>=", simplify(Dagger(X_state)*represent(Jy)*X_state),
            "<Sz>=<Xdagger Sz X>=", simplify(Dagger(X_state)*represent(Jz)*X_state),
            
            "Eigenvalues -> Probability Amplitudes",
            "{0}->{1}={2}".format(eigvalSz, coeffs, probampZ),
            
            "Sx Eigenvalues", eigvalSx, 
            "Sx Probability Amplitudes", coeffs, probampX,
            "Sx Probabilities [|a|^2 |b|^2]", probSx, 
            
            "Sy Eigenvalues", eigvalSy, 
            "Sy Probability Amplitudes", coeffs, probampY,
            "Sy Probabilities [|a|^2 |b|^2]", probSy, 
            
            "Sz Eigenvalues", eigvalSz, 
            "Sz Probability Amplitudes", coeffs, probampZ,
            "Sz Probabilities [|a|^2 |b|^2]", probSz, 
            
            output_style = "display")

####---> p4.27

####---> p4.27 Electron spin todo
if "p4.27" in sets.flow:
    """
    Electron spin
    """
    # a)
    A_s = Symbol('A', real=True)
    X_state = A_s*Matrix([3*I,4])
    prod = Dagger(X_state)*X_state
    solA = solve(Eq(prod[0], 1), A_s)[1]
    normX = X_state.subs({A_s:solA})
    
    # b)
    jx_rep = represent(Jx)
    with evaluate(False):
        display(x/x)
    display(MatMul(Dagger(normX), jx_rep, normX, evaluate=False))
        
    expSx  = simplify(Dagger(normX)*represent(Jx)*normX)[0]
    expSx2 = simplify(Dagger(normX)*represent(Jx*Jx)*normX)[0]
    expSy  = simplify(Dagger(normX)*represent(Jy)*normX)[0]
    expSy2 = simplify(Dagger(normX)*represent(Jy*Jy)*normX)[0]
    expSz  = simplify(Dagger(normX)*represent(Jz)*normX)[0]
    expSz2 = simplify(Dagger(normX)*represent(Jz*Jz)*normX)[0]
        # --- p2.11
    # c)
    sigma_Sx = sqrt(expSx2 - expSx**2)
    sigma_Sy = sqrt(expSy2 - expSy**2)
    sigma_Sz = sqrt(expSz2 - expSz**2)
    
    pprints("p4.27 Electron spin",
            "Electron",
            "X=", X_state,
            "a)",
            "Xdagger*X", prod,
            "A=", solA,
            
            "b)",
            "<Sx>=<Xdagger Sx X>=", simplify(Dagger(normX)*represent(Jx)*normX),
            "<Sy>=<Xdagger Sy X>=", simplify(Dagger(normX)*represent(Jy)*normX),
            "<Sz>=<Xdagger Sz X>=", simplify(Dagger(normX)*represent(Jz)*normX),
            
            "c)",
            "<Sx^2>=<Xdagger Sx^2 X>=", simplify(Dagger(normX)*represent(Jx*Jx)*normX),
            "<Sy^2>=<Xdagger Sy^2 X>=", simplify(Dagger(normX)*represent(Jy*Jy)*normX),
            "<Sz^2>=<Xdagger Sz^2 X>=", simplify(Dagger(normX)*represent(Jz*Jz)*normX),
            "sigma_Sx=", sigma_Sx,
            "sigma_Sy=", sigma_Sy,
            "sigma_Sz=", sigma_Sz,
            
            "d)",
            "sigma_Sx*sigma_Sy >=? hb/2|<Sz>|", 
            [sigma_Sx*sigma_Sy, ">=?", hbar/2*abs(expSz)],
            [sigma_Sy*sigma_Sz, ">=?", hbar/2*abs(expSx)],
            [sigma_Sz*sigma_Sx, ">=?", hbar/2*abs(expSy)],
            output_style = "display")

    if (sigma_Sx*sigma_Sy >= hbar/2*abs(expSz)):print("True")
    if (sigma_Sy*sigma_Sz >= hbar/2*abs(expSx)):print("True")
    if (sigma_Sz*sigma_Sx >= hbar/2*abs(expSy)):print("True")

####--->  4.4.2 Electron in a Magnetic Field

####---> e4.3

####---> e4.3
if "e4.3" in sets.flow:
    B0 = symbols('B_0', real=True)
    alpha = symbols('alpha', real=True)
    
    B  = B0*C.k
    Sp = oqmec.Hamiltonians.Sp
    H1 = oqmec.Hamiltonians.e_in_B(B)
    H2 = H1.xreplace({Sz:oqmec.Sz.rhs})
    H = H2.rhs.doit()
    Evecs = H.eigenvects()
    E1,E2 = [H.eigenvects()[0][0], H.eigenvects()[1][0]]
    
    pprints("e4.3",
            Math(r"\bf{B}="), Symbol(r'\bf{B}='), B,
            Math(r"\bf{S}="), Sp,
            H1, H2, "H=", H, 
            "Eigenvectors=", Evecs,
            "Energy spectrum=", [E1, E2])

    Xi1 = a*oqmec.sz_up.rhs*exp(-I*E1*t/hbar) + b*oqmec.sz_down.rhs*exp(-I*E2*t/hbar)
    Xi2 = Xi1.doit()
    substitutions = {a:cos(alpha/2), b:sin(alpha/2)}
    Xi = Xi2.xreplace(substitutions)
    expSx1 = Xi.adjoint()*oqmec.Sx.rhs.doit()*Xi
    # expSx = expSx1.rewrite(sin)
    expSx = simplify(expSx1)
    expSy = simplify(Xi.adjoint()*oqmec.Sy.rhs.doit()*Xi)
    expSz = simplify(Xi.adjoint()*oqmec.Sz.rhs.doit()*Xi)
    
    pprints("Xi", Xi1, "Xi", Xi2, "Xi", Xi, 
            "<Sx>=<Xi|Sx|Xi>", expSx1,
            "<Sx>", expSx,
            "<Sy>", expSy,
            "<Sz>", expSz)

####--->  4.4.3 Addition of Angular Momenta

####---> p4.49

####---> p4.49 Electron spin
if "p4.49" in sets.flow:
    A_s = Symbol('A', real=True)
    X_state = A_s*Matrix([1-2*I,2])
    prod = Dagger(X_state)*X_state
    solA = solve(Eq(prod[0], 1), A_s)[1]
    normX = X_state.subs({A_s:solA})
    
    pprints("p4.49",
            "Electron spin",
            "X=", X_state,
            
            "a)",
            "Xdagger*X", prod,
            "A=", solA,
            "normX=", normX,
            output_style = "display")
    
    X_state = normX
    coeffs = Matrix([a,b])
    
    (eigvecSx, eigvalSx) = represent(Jx).diagonalize(normalize=True)
    (eigvecSy, eigvalSy) = represent(Jy).diagonalize(normalize=True)
    (eigvecSz, eigvalSz) = represent(Jz).diagonalize(normalize=True)
    
    probampX = eigvalSx.inv()*eigvecSx.inv()*represent(Jx)*X_state
    probampY = eigvalSy.inv()*eigvecSy.inv()*represent(Jy)*X_state
    probampZ = eigvalSz.inv()*eigvecSz.inv()*represent(Jz)*X_state
    
    (probSx, probSy, probSz)  = (Matrix([Abs(probampX[0])**2,
                                         Abs(probampX[1])**2]),
                                 Matrix([Abs(probampY[0])**2,
                                         Abs(probampY[1])**2]),
                                 Matrix([Abs(probampZ[0])**2,
                                         Abs(probampZ[1])**2]))    

    pprints("b)",
            "Eigenvalues -> Probability Amplitudes",
            "{0}->{1}={2}".format(eigvalSz, coeffs, probampZ),
            "Sz Eigenvalues", eigvalSz, 
            "Sz Probability Amplitudes", coeffs, probampZ,
            "Sz Probabilities [|a|^2 |b|^2]", probSz, 
            "<Sz>=<Xdagger Sz X>=", simplify(Dagger(X_state)*represent(Jz)*X_state),
            
            "c)",
            "Sx Eigenvalues", eigvalSx, 
            "Sx Probability Amplitudes", coeffs, probampX,
            "Sx Probabilities [|a|^2 |b|^2]", probSx,
            "<Sx>=<Xdagger Sx X>=", simplify(Dagger(X_state)*represent(Jx)*X_state),
            
            "d)",
            "Sy Eigenvalues", eigvalSy,
            "Sy Probability Amplitudes", coeffs, probampY,
            "Sy Probabilities [|a|^2 |b|^2]", probSy, 
            "<Sy>=<Xdagger Sy X>=", simplify(Dagger(X_state)*represent(Jy)*X_state),
            output_style = "display")

#### Chapter 5 Identical Particles


####--->  5.1 Two-Particle Systems
####--->  5.1.1 Bosons and Fermions
####--->  5.1.2 Exchange Forces
####--->  5.2 Atoms
####--->  5.2.1 Helium
####--->  5.2.2 The Periodic Table
####--->  5.3 Solids
####--->  5.3.1 The Free Electron Gas
####--->  5.3.2 Band Structure
####--->  5.4 Quantum Statistical Mechanics
####--->  5.4.1 An Example
####--->  5.4.2 The General Case
####--->  5.4.3 The Most Probable Configuration
####--->  5.4.4 Physical Significance of α and β
####--->  5.4.5 The Blackbody Spectrum

#### Chapter 6 Time-Independent Perturbation Theory

####--->  6.1 Nondegenerate Perturbation Theory

####--->  6.1.1 General Formulation

####--->  6.1.2 First-Order Theory

####---> p6.2

####---> 6.2
if "p6.2" in sets.flow:
    
    if sets.use_libphysics:
        print("p6.2 Deformed Harmonic Oscillator")
        oqmec.__init__("position_space")
        oqmec.verbose = True
        A_p,m_p,w_p,k_p,eps_p = symbols('A m w k epsilon', real=True)
        psi0c = oqmec.qho.nb
        psi0  = oqmec.qho.nk
        En0   = oqmec.qho.En
        Hp = S(1)/2*k_p*oqmec.qho.xop.rhs**2*eps_p
        En1 = oqmec.perturbation.En_ND_PT(1, psi0c, psi0, Hp, En0)
        En2 = oqmec.perturbation.En_ND_PT(2, psi0c, psi0, Hp, En0, k2min=n-2, k2max=n+2)
        En3full = oqmec.perturbation.En_ND_PT(3, psi0c, psi0, Hp, En0)
        En3 = oqmec.perturbation.En_ND_PT(3, psi0c, psi0, Hp, En0, k2min=n-3, k2max=n+3)
        
        pprints("Hp", Hp,
                "En1=", En1, simplify(En1),
                "En2=", En2, simplify(En2),
                "En3=", En3, simplify(En3full),
                "En3=", En3, simplify(En3),
                output_style = "display")
        
    else:
        m_p, w_p, eps_p = symbols('m omega epsilon', real=True, positive=True)
        def npsi(n_val):
            """
            Normalized wavefunction for harmonic oscillator
            """
            ksi = sqrt(m_p*w_p/hbar)*x
            res = Wavefunction((m_p*w_p/(pi*hbar))**(S(1)/4)*(1/sqrt((2**n_val)*factorial(n_val)))*hermite(n_val, ksi)*exp(-ksi**2/2), (x,-oo, oo))
            return res
        def _expT(wf):
            return simplify(integrate(conjugate(wf.expr)*(-hbar**2/(2*m_p)*diff(wf.expr, x, 2)), (x, -oo, oo)))
        def _expX2(wf):
            return simplify(integrate(conjugate(wf.expr)*x**2*wf.expr, (x, -oo, oo)))
        
        n_val = 3
        psi = npsi(n_val)
        T_exp = _expT(psi)
        V_exp = (S(1)/2*m_p*w_p**2)*_expX2(psi)
        H0 = T_exp + V_exp
        H_tot = H0 + S(1)/2*eps_p*m_p*w_p**2*_expX2(psi)
        pertH = H_tot - H0
        
        E0n = simplify(_expT(npsi(0))+(S(1)/2*m_p*w_p**2)*_expX2(npsi(0)))
        E1n = integrate(conjugate(psi.expr)*pertH*psi.expr,(x,-oo,oo))
        En_tot = simplify(E0n + E1n)
        
        # Perturbation results
        pprints("H0=", simplify(H0),
                "E0n=", E0n,
                "E1n=", E1n,
                "En=", En_tot,
                output_style = "display")

####--->  6.1.3 Second-Order Energies

####--->  6.2 Degenerate Pertubation Theory

####--->  6.2.1 Two-Fold Degeneracy

####--->  6.2.2 Higher-Order Degeneracy

####--->  6.3 The Fine Structure of Hydrogen

####--->  6.3.1 The Relativistic Correction

####---> ch6.3.1

####---> ch6.3.1
if "ch6.3.1" in sets.flow:
    print("exp_fxSph")
    psi100 = Psi_nlm(1, 0, 0, r, phi, theta, Z=1/a)
    oqmec.Psi = psi100
    
    pprints(
        "psi_100=", psi100,
        "<r>=",   oqmec.exp_fxSph(r), oqmec.exp_fxSph(r).doit(),
        "<1/r>=", oqmec.exp_fxSph(1/r), oqmec.exp_fxSph(1/r).doit(),
        output_style="display")

####--->  6.3.2 Spin-Orbit Coupling

####--->  6.4 The Zeeman Effect

####--->  6.4.1 Weak-Field Zeeman Effect

####--->  6.4.2 Strong-Field Zeeman Effect

####--->  6.4.3 Intermediate-Field Zeeman Effect

####--->  6.5 Hyperfine Splitting

#### Chapter 7 The Variational Principle


####--->  7.1 Theory

####---> e7.1

####---> 7.1
if "e7.1" in sets.flow:
    # todo write a variationH function
    print("Griffiths2005 e7.1")
    oqmec.__init__("position_space")
    oqmec.verbose = True
    
    varfx = Wavefunction(A*exp(-b*x**2), x)
    nvarfx = varfx.normalize().simplify()
    Vx = S(1)/2*m_*w**2*x**2
    xreplaces = {xmin:-oo, xmax:oo, oqmec.Psi:nvarfx.expr, oqmec.V:Vx}
    expH = oqmec.exp_H.xreplace(xreplaces)
    expHs = expH.doit()
    solb = solve(diff(expHs.rhs, b), b)[0]
    expHmin = expHs.subs({b:solb})
    
    pprints(
        "V(x)=", Vx,
        "<H>=", expH,
        "<H>=", expH.doit(),
        "b=", solb,
        "<H>min=", expHmin,
        output_style="display")

####---> e7.2

####---> 7.2 todo write a variation function
if "e7.2" in sets.flow:
    print("Griffiths2005 e7.2")
    oqmec.__init__("position_space")
    oqmec.verbose = True
    
    varfx = Wavefunction(A*exp(-b*x**2), x)
    nvarfx = varfx.normalize().simplify()
    Vx = -alpha*DiracDelta(x)
    xreplaces = {xmin:-oo, xmax:oo, oqmec.Psi:nvarfx.expr, oqmec.V:Vx}
    expH = oqmec.exp_H.xreplace(xreplaces)

    pprints(
        "V(x)=", Vx,
        "<H>=", expH,
        "<H>=", expH.doit(),
        output_style="display")    

####--->  7.2 The Ground State of Helium

####--->  7.3 The Hydrogen Molecule Ion

#### Chapter 8 The WKB Approximation


####--->  8.1 The "Classical" Region

####--->  8.2 Tunneling

####--->  8.3 The Connection Formulas

#### Chapter 9 Time-Dependent Perturbation Theory


####--->  9.1 Two-Level Systems

####--->  9.1.1 The Perturbed System

####--->  9.1.2 Time-Dependent Perturbation Theory

####--->  9.1.3 Sinusoidal Perturbations

####--->  9.2 Emission and Absorption of Radiation

####--->  9.2.1 Electromagnetic Waves

####--->  9.2.2 Absorption, Stimulated Emission, and Spontaneous Emission

####--->  9.2.3 Incoherent Perturbations

####--->  9.3 Spontaneous Emission

####--->  9.3.1 Einstein's A and B Coefficients

####--->  9.3.2 The Lifetime of an Excited State

####--->  9.3.3 Selection Rules

#### Chapter 10 The Adiabatic Approximation


####--->  10.1 The Adiabatic Theorem

####--->  10.1.1 Adiabatic Processes

####--->  10.1.2 Proof of the Adiabatic Theorem

####--->  10.2 Berry's Phase

####--->  10.2.1 Nonholonomic Processes

####--->  10.2.2 Geometric Phase

####--->  10.2.3 The Aharonov-Bohm Effect

#### Chapter 11 Scattering


####--->  11.1 Introduction

####--->  11.1.1 Classical Scattering Theory

####--->  11.1.2 Quantum Scattering Theory

####--->  11.2 Partial Wave Analysis

####--->  11.2.1 Formalism

####--->  11.2.2 Strategy

####--->  11.3 Phase Shifts

####--->  11.4 The Born Approximation

####--->  11.4.1 Integral Form of the Schrodinger Equation

####--->  11.4.2 The First Born Approximation

####--->  11.4.3 The Born Series

#### Chapter 12 Aferword

####--->  12.1 The EPR Paradox

####--->  12.2 Bell's Theorem

####--->  12.3 The No-Clone Theorem

####--->  12.4 Schrodinger's Cat

####--->  12.5 The Quantum Zeno Paradox


