#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
_1_classical_mechanics.py
baumann_classical_mechanics.py connected to baumann_classical_mechanics.ipynb via "jupytext".
In ipynb notebook select File->Jupytext->Pair Notebook with Light Format.

Installation in a Local Computer
==============================
sudo apt install sagemath
sudo pip3 install nbextensions, wolframclient

Intallation in a Cloud
======================
!pip install scipy, wolframclient

Functions:
========== 
sympy.calculus.euler.euler_equations

References:
===========    
    Books:
    ======    
    Gerd Baumann, Mathematica for Theoretical Physics I, Classical Mechanics and Nonlinear Dynamics, (Springer, 2nd Ed., 2005)(ISBN 0387016740)
    Armin Wachter, Henning Hoeber, Compendium of Theoretical Physics, Springer, 2006 (ISBN-10: 0-387-25799-3).
    Douglas Cline, Variational Principles In Classical Mechanics, https://LibreTexts.org
    Christopher W. Kulp, Vasilis Pagonis, Classical Mechanics A Computational Approach with Examples Using Mathematica and Python
    Gerald Jay Sussman, Jack Wisdom - Structure and Interpretation of Classical Mechanics, MIT Press (2014)
    
    Python Books:
    =============    
    Python Programming And Numerical Methods: A Guide For Engineers And Scientists
        https://pythonnumericalmethods.berkeley.edu/notebooks/Index.html
    R. Johansson, Numerical Python A Practical Techniques Approach for Industry, Berkeley, CA, APress, 2015.
        https://jrjohansson.github.io/numericalpython.html
        https://github.com/jrjohansson
    
    Problem Books:
    ==============    
    Vladimir Pletser - Lagrangian and Hamiltonian Analytical Mechanics Forty Exercises Resolved and Explained-Springer Singapore (2018)
    
    Web Sites:
    ==========
    1. The Full Python Tutorial, Luke Polson
       https://www.youtube.com/playlist?list=PLkdGijFCNuVnGxo-1fSNcdHh5gZc17oRM
       https://github.com/lukepolson/youtube_channel/tree/main/Python%20Tutorial%20Series
    2. Physics Problems, Luke Polson
       https://www.youtube.com/playlist?list=PLkdGijFCNuVnMsuC4uFncWusSA9aUzzIp
       https://github.com/lukepolson/youtube_channel/tree/main/Python%20Metaphysics%20Series

Homeworks
=========
    2341:"motion_on_a_helix"
    2342:"motion_of_a_projectile"
    
    p129- U ?, Eng, 
    p130 2483 The Phase Diagram
    
    p156, 157 apply Laplace transform to driven oscillator ODE and obtain p157.

"""
import copy
import sys
import os
lstPaths = ["../../src"]
if "__file__" in globals():
    lstPaths.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../../src")))
for ipath in lstPaths:
    if ipath not in sys.path:
        sys.path.append(ipath)
import scipy as sp        
from libsympy import *
from mechanics import *
from sympy.physics import mechanics as mech
mech.mechanics_printing()

# Mathematica Client
# from wolframclient.evaluation import WolframLanguageSession
# from wolframclient.language import wl, wlexpr


# print(sys.version); print(sys.path)

# ### Settings

### Settings
#----Settings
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
    input_dir  = "input/mechanics"
    output_dir = "output/mechanics"
    
    # Plotting settings
    plot_time_scale = {1:"xy", 2:"xz", 3:"yz"}[3]

    # Execution settings.
    test_all = {0:False, 1:True}[1]
    dictflow = {100:"get_formulary", 150:"get_subformulary",
               200:"simple_harmonic_oscillator_scalar", 201:"simple_harmonic_oscillator_vectorial", 
               2321:"Coordinate_Systems", 2322:"Moving_Particle",
               2341:"motion_on_a_helix", 2342:"motion_of_a_projectile",
               
               2484:"Damped_Harmonic_Oscillator",
               2485:"Driven_Oscillations",
               24861:"Driven_Oscillations_The_Laplace_Transform_Method",
               24862:"Driven_Oscillations_Greens_Function_Method",
               
               263:"Eulers_Equation", 2651:"Brachystochrone_Baumann",
               2652:"Brachystochrone_Wachter", 266:"Euler_Operator",
               267:"2.6.7 Euler Operator for q + p Dimensions",
               272:"2.7.2 Hamiltons Principle Historical Remarks",
               2731:"2.7.3.1 Example 1: Harmonic Oscillator",
               2732:"2.7.3.2 Example 2: Rolling Wheel on an Inclined Plane",
               2733:"2.7.3.3 Example 3: Sliding Mass Connected to a Pendulum",
               2820:"2.8.2.0 Motion in a uniform gravitational field",
               2821:"2.8.2.1 Example 1: Moving Beat on a String",
               2841:"2.8.4.1 Example 1: Motion on a Cylinder",
               
               91:"9.1 Double Springed Pendulum"}
    flow = [dictflow[i] for i in [2821]]
    if test_all: flow = [dictflow[i] for i in dictflow.keys()]
print(sets.flow)

### Formulary
print("Test of the {0}.".format(sets.flow))
if "get_formulary" in sets.flow:
    omech.__init__("scalar")
    omech.get_formulary()
    omech.get_formulary(style="eq")
    
    omech.__init__("vectorial")
    omech.get_formulary()    

    omech.__init__("analytical")
    omech.get_formulary()    

if "get_subformulary" in sets.flow:
    omech.__init__()
    omech.get_subformulary()

# ## 2.4 Newtonian Mechanics

# ---- 2.4 Newtonian Mechanics

# ### simple_harmonic_oscillator_scalar

#----> simple_harmonic_oscillator_scalar
if "simple_harmonic_oscillator_scalar" in sets.flow: # simple_harmonic_oscillator_scalar
    """       
    Example: Solve a from F = ma
    """
#    omech = mechanics() # DO NOT create any instance.
    print("2.4.8.2 Harmonic Oscillator, p126.")
    omech.__init__("scalar")
    omech.verbose = True
    commands = ["solve", "omech.scalar.NewtonsLaw2", omech.scalar.a.rhs]
    omech.process(commands)

    """
    Example: Solve position of a spring mass system.
    F = ma, F = -kx
    -kx = ma
    -kx = m d^2 x/dt^2
    w = sqrt(k/m)
    x(t) = C1*sin(wt) + C2*sin(wt)
    """
    # Scalar Way.
    omech.__init__("scalar")
    omech.verbose = True
    display("Newton's 2nd Law", omech.scalar.NewtonsLaw2, 
            "Hooke's Law", omech.scalar.HookesLaw)
    
    commands = ["Eq", "omech.scalar.NewtonsLaw2", "omech.scalar.HookesLaw"]
#    commands = ["subs", "omech.result", [(a, diff(x, t, 2, evaluate=False))]]
    res = omech.process(commands)
    omech.result = Eq(simplify(res.lhs/m), simplify(res.rhs/m)) 
    commands = ["subs", "omech.result", [(k/m, w**2)]]
    omech.process(commands)
#    omech.result = Eq(omech.result.lhs.coeff(C.i), omech.result.rhs)
    commands = ["dsolve", "omech.result", omech.scalar.x]
    sol_x = omech.process(commands)
    print("Codes:\n", *omech.get_codes())
       
    x_func = omech.scalar.x
    omech.scalar.x = sol_x.rhs
    v_eq = omech.scalar.v.evalf(subs={x_func:omech.scalar.x}).doit()
    a_eq = omech.scalar.a.evalf(subs={x_func:omech.scalar.x}).doit()
    T_eq = omech.scalar.T.evalf(subs={x_func:omech.scalar.x}).doit()
    U_eq = omech.scalar.U.doit().evalf(subs={x_func:omech.scalar.x})
    display(omech.result, v_eq, a_eq, T_eq, U_eq)
    
    # Numerical calculations
    [C1,C2] = symbols('C1 C2')
    numvals = {C1:1, C2:1, w:2}
#    commands = ["xreplace", "omech.scalar.x", numvals]
#    omech.process(commands)
    x_num = omech.scalar.x.evalf(subs=numvals).doit()
    v_num = v_eq.evalf(subs=numvals).rhs
    a_num = a_eq.evalf(subs=numvals).rhs
    plot(x_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$")
    plot(v_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$v(t)$")
    plot(a_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$a(t)$")
    plot_sympfunc([x_num.subs({t:Symbol('x', real=True)}),], (0, float(4*pi), 200), 
                   xlabel="$t$", ylabel="$x(t)$")

    #--- 2.4.8.3 The Phase Diagram
    plot_parametric((x_num, v_num),(t,1,5), xlabel="x", ylabel="x'")

# ### simple_harmonic_oscillator_vectorial   

#----> simple_harmonic_oscillator_vectorial    
if "simple_harmonic_oscillator_vectorial" in sets.flow:   
    # Vectorial Way.
    # omech.class_type = "vectorial"
    omech.__init__("vectorial")
    omech.verbose = True
    
    commands = ["Eq", "omech.vectorial.NewtonsLaw2", "omech.vectorial.HookesLaw"]
#    commands = ["subs", "omech.result", [(a, diff(x, t, 2, evaluate=False))]]
    res = omech.process(commands)
    omech.result = Eq(simplify(res.lhs/m), simplify(res.rhs/m)) 
    commands = ["subs", "omech.result", [(k/m, w**2)]]
    omech.process(commands)
    omech.result = Eq(omech.result.lhs.coeff(C.i), omech.result.rhs.coeff(C.i))
    commands = ["dsolve", "omech.result", omech.vectorial.x]
    sol_x = omech.process(commands)
    print("Codes:\n", *omech.get_codes())
    
    x_func = omech.vectorial.x
    omech.vectorial.x = sol_x.rhs
    v_eq = omech.vectorial.v.evalf(subs={x_func:omech.vectorial.x}).doit()
    a_eq = omech.vectorial.a.evalf(subs={x_func:omech.vectorial.x}).doit()
    display(omech.result, v_eq, a_eq)
    
    # Numerical calculations
    [C1,C2] = symbols('C1 C2')
    numvals = {C1:1, C2:1, w:2}
#    commands = ["xreplace", "omech.vectorial.x", numvals]
#    omech.process(commands)
    x_num = omech.vectorial.x.evalf(subs=numvals).doit()
    v_num = v_eq.evalf(subs=numvals).rhs.components[C.i]
    # a = a.evalf(subs=numvals).rhs.components[C.i]
    a_num = a_eq.xreplace(numvals).rhs.components[C.i]
    
    plot(x_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$")
    plot(v_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$v(t)$")
    plot(a_num, (t,0,4*pi), nb_of_points=200, xlabel="$t$", ylabel="$a(t)$")
    plot_sympfunc([x_num.subs({t:Symbol('x', real=True)}),], (0, float(4*pi), 200), 
                   xlabel="$t$", ylabel="$x(t)$")
    
    # The Phase Diagram
    plot_parametric((x_num, v_num),(t,1,5), xlabel="x", ylabel="x'")

# ## Coordinate_Systems

#----> Coordinate_Systems
if "Coordinate_Systems" in sets.flow:
    print("Example 1. Coordinate Systems, p78.")
    print("Polar Coordinates")
    omech.__init__("vectorial")
    omech.verbose = False

    xreplaces = {x:r*cos(theta)*C.i,
                 y:r*sin(theta)*C.j,
                 z:0}
    xreplaces = {x:omech.subformulary.pol_to_cart_x,
                 y:omech.subformulary.pol_to_cart_y,
                 z:0} # C.k
    display(omech.vectorial.r, omech.vectorial.v, omech.vectorial.a)
    display(xreplaces)

    commands = ["xreplace", "omech.vectorial.r", xreplaces]
    r_pol = omech.process(commands).doit()
    commands = ["xreplace", "omech.vectorial.v", xreplaces]
    v_pol = omech.process(commands).doit()
    commands = ["xreplace", "omech.vectorial.a", xreplaces]
    a_pol = omech.process(commands).doit()
    display(x, y, z, r_pol, v_pol, a_pol)
    
    print("Components of r")
    [display(r_pol.rhs.args[i]) for i in range(2)]
    print("Components of v")
    [display(v_pol.rhs.args[i]) for i in range(2)]
    print("Components of a")
    [display(a_pol.rhs.args[i]) for i in range(2)]

# ## Moving_Particle

#----> Moving_Particle
if "Moving_Particle" in sets.flow:
    print("Example 2. Moving Particle, p80.")
    print("Spherical Coordinates")
    omech.__init__("vectorial")
    omech.verbose = False
    xreplaces = {x:omech.subformulary.sph_to_cart_x,
                 y:omech.subformulary.sph_to_cart_y,
                 z:omech.subformulary.sph_to_cart_z}
    x_sph = omech.vectorial.x.evalf(subs=xreplaces).doit()
    y_sph = omech.vectorial.y.evalf(subs=xreplaces).doit()
    z_sph = omech.vectorial.z.evalf(subs=xreplaces).doit()
    commands = ["xreplace", "omech.vectorial.r", xreplaces]
    r_sph = omech.process(commands).doit()
    commands = ["xreplace", "omech.vectorial.v", xreplaces]
    v_sph = omech.process(commands).doit()
    commands = ["xreplace", "omech.vectorial.a", xreplaces]
    a_sph = omech.process(commands).doit()
#    a = simplify( omech.vectorial.a.rhs.evalf(subs=xreplaces).doit()) # Does not work.
    pprints("x=", x_sph,
            "y=", y_sph,
            "z=", z_sph,
            "r=", r_sph,
            "v=", v_sph,
            "a=", a_sph)

# ## 2.4.8.4 Damped_Harmonic_Oscillator

#----> Damped_Harmonic_Oscillator
if "Damped_Harmonic_Oscillator" in sets.flow:
    pprints("2.4.8.4 Damped Harmonic Oscillator, p133.",
            "General Solution")
    
    # General Solution.
    case = {1:"underdamped", 2:"critical_damped", 3:"overdamped"}[3]

    if case == "underdamped":   
        omech.__init__("scalar")
        omech.verbose = True
        pprints("Underdamped Motion, p134.",
                omech.osc.underdamping_criteria)
        commands = ["dsolve", "omech.osc.damped_harmonic_oscillator1", omech.scalar.x]
        omech.process(commands)
        commands = ["dsolve", "omech.osc.damped_harmonic_oscillator2", omech.scalar.x]
        x_func = omech.scalar.x
        omech.scalar.x = omech.process(commands).rhs
        v_eq = omech.scalar.v.evalf(subs={x_func:omech.scalar.x}).doit()
        T_eq = omech.scalar.T.evalf(subs={x_func:omech.scalar.x}).doit()
        _U = Function('U')(t)          # Potential energy.
        _H = Function('H')(t)          # Total energy.
        U_eq = Eq(_U, S(1)/2*k*(omech.scalar.x)**2)
        H_eq = Eq(_H, T_eq.rhs + U_eq.rhs)
        display(v_eq, T_eq, U_eq, H_eq)
        
        # Numerical calculations.
        [C1,C2] = symbols('C1 C2')
        numvals = {C1:1, C2:1, beta:S(1)/7, w0:sqrt(1+(S(1)/7)**2), k:1, m:1} # Exact solution's numerical values.
        envvals = {C1:1, C2:1, beta:S(1)/7, w0:S(1)/7} # Envelope function's numerical values. w1->0.
        
    #    commands = ["xreplace", "omech.scalar.x", numvals]
    #    omech.process(commands)
        x_num = omech.scalar.x.evalf(subs=numvals)
        x_env = omech.scalar.x.evalf(subs=envvals)
        v_num = v_eq.evalf(subs=numvals).rhs
        H_num = H_eq.evalf(subs=numvals).rhs
        # Plot x(t) and envelope functions.
        plot(x_num, x_env, -x_env, (t,0,5*pi), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$")
        # Plot H and dH/dt.
        plt_obj = plot(H_num, diff(H_num,t), (t,0,5*pi), nb_of_points=200, xlabel="$t$", ylabel="$H$, $dH/dt$",
                   legend=True)
        plt_obj[0].label = 'H'
        plt_obj[1].label = 'dH/dt'
        plt_obj.show()
        # Plot phase diagram, x' versus x.
        plot_parametric((x_num, v_num), (t,0,25), xlabel="x", ylabel="x'")
    
    if case == "critical_damped":
        """
        Critical Damped Motion
        dsolve(omech.osc.damped_harmonic_oscillator2.subs({w0:beta}), omech.scalar.x, ics={omech.scalar.x.subs({t:0}):x0, diff(omech.scalar.x, t).subs({t:0}):v0})
        """
        omech.__init__("scalar")
        omech.verbose = True
        pprints("Critical Damped Motion",
                omech.oscillator.critical_damping_criteria)
        omech.scalar.x = dsolve(omech.osc.damped_harmonic_oscillator2.subs(omech.osc.critical_damping_criteria), 
                         omech.scalar.x, 
                         ics={omech.scalar.x.subs({t:0}):x0, 
                              diff(omech.scalar.x, t).subs({t:0}):v0}) 
        display(omech.scalar.x)
        
        # Numerical calculations.
        numvals = {beta:S(1)/5, x0:1, v0:0}
        x_t = omech.scalar.x.evalf(subs=numvals).rhs
        # Plot x(t).
        plot(x_t, (t,0,25), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$")
        
    if case == "overdamped":
        """
        Overdamped Motion
        
        f = lambda i:x.rhs.subs(v0,i)
        list(map(f,[1,2]))
        """
        omech.__init__("scalar")
        omech.verbose = True
        pprints("Overdamped Motion",
               omech.osc.overdamping_criteria)
        omech.scalar.x = dsolve(omech.osc.damped_harmonic_oscillator2.subs(omech.osc.overdamping_criteria), omech.scalar.x, ics={omech.scalar.x.subs({t:0}):x0, diff(omech.scalar.x, t).subs({t:0}):v0}) 
        v_eq = diff(omech.scalar.x, t)
        display(omech.scalar.x, v_eq)
        
        # Numerical calculations.
        # Plot x(t).
        numvals = {beta:S(1)/5, w2:S(1)/10, x0:1, v0:0}
        x_t = omech.scalar.x.evalf(subs=numvals).rhs
        plot(x_t, (t,0,25), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$", ylim=(-1,1))        

        # Plot x(t) for various v0.
        fvals = {beta:S(1)/5, w2:S(1)/10, x0:1}
        x_t = omech.scalar.x.evalf(subs=fvals).rhs
        v_t = diff(x_t, t)
        fx = lambda i:x_t.subs(v0,i) # Lambda function
        fv = lambda i:v_t.subs(v0,i)
        x_funcs = list(map(fx, np.arange(-1,1,.25)))
        plt_obj = plot(*x_funcs, (t,0,25), nb_of_points=200, xlabel="$t$", ylabel="$x(t)$", legend=True)
        for i_idx, ival in enumerate(np.arange(-1,1,.25)): plt_obj[i_idx].label = "v0="+str(ival) # Prepare legend texts.
        plt_obj.show()
        
        # Plot phase diagram, x' versus x.
        x_funcs = list(map(fx, np.arange(-2,2.25,.25)))
        v_funcs = list(map(fv, np.arange(-2,2.25,.25)))
        plt_obj = plot_parametric(*list(zip(x_funcs, v_funcs)), (t,0,25), xlabel="x", ylabel="x'", legend=True)
        for i_idx, ival in enumerate(np.arange(-2,2.25,.25)): plt_obj[i_idx].label = f"v0={ival}" # Prepare legend texts.
        plt_obj.show()

# ## Driven_Oscillations

#----> Driven_Oscillations
if "Driven_Oscillations" in sets.flow: 
    # simple_harmonic_oscillator_scalar
    # General Solution
    pprints("2.4.8.5 Driven Oscillations, p145",
           "General Solution")
    omech.__init__("scalar")
    omech.verbose = False
    pprints("Differential Equation",
            omech.osc.driven_oscillator1,
            omech.osc.driven_oscillator2)
    commands = ["dsolve", "omech.osc.driven_oscillator1", omech.scalar.x]
    omech.process(commands)
    commands = ["dsolve", "omech.osc.driven_oscillator2", omech.scalar.x]
    x_func = omech.scalar.x
    omech.scalar.x = omech.process(commands).rhs
    v_eq = omech.scalar.v.evalf(subs={x_func:omech.scalar.x}).doit()
    display(omech.scalar.x, v_eq)
    
    # General Solution
    sol_particular = simplify(omech.scalar.x.subs({C1:0,C2:0}))
    sol_complementary = together(simplify(omech.scalar.x-sol_particular))
    amplitude = sol_particular.subs({t:0})
    omech.scaled_amplitude = scaled_amplitude = sol_particular.subs({t:0})/A
    omech.phase = numer(omech.scaled_amplitude)/sqrt(denom(omech.scaled_amplitude))
    omech.amplitude = 1/sqrt(denom(omech.scaled_amplitude))
    
    pprints(
            """The solution consists of two parts. The first part represents \
            the complementary solution containing initial conditions denoted by the \
            constants of integration C1 and C2. The second part is the particular \
            solution free of any constant of integration. This part is present in any case \
            independent of the initial conditions.""",
            "General Solution",
            "x(t)=", omech.scalar.x,
            "Particular Solution",
            "C1->0, C2->0",
            "x_p(t)=", sol_particular,
            "Complementary Solution",
            "x_c(t)=", sol_complementary,
            "Amplitude", amplitude,
            "Scaled amplitude= delta = Delta/A", scaled_amplitude,
            "Phase=", omech.phase,
            "Amplitude=", omech.amplitude)
    
    # Numerical calculations.
    # Plot scaled amplitude versus w.
    fixed_vals = {A:1, w0:1}
    param_vals = np.arange(0.1,1.2,0.1)
    A_w_funcs = get_iterated_functions(omech.scaled_amplitude, fixed_vals, beta, param_vals)
    plt_obj = plot(*A_w_funcs, (w,0,3), nb_of_points=200, xlabel=r"$\omega$", ylabel=r"$\Delta /A$", legend=True)
    for i_idx, ival in enumerate(np.arange(0.1,1.2,0.1)): plt_obj[i_idx].label = "beta="+str(ival) # Prepare legend texts.
    plt_obj.show()
    
    # Plot amplitude versus w.
    A_w_funcs = get_iterated_functions(omech.amplitude, fixed_vals, beta, param_vals)
    plt_obj = plot(*A_w_funcs, (w,0,4), xlabel=r"$\omega$", ylabel=r"$\Delta /A$", legend=True)
    for i_idx, ival in enumerate(np.arange(0.1,1.2,0.1)): plt_obj[i_idx].label = "beta="+f"{ival:.1f}" # Prepare legend texts.
    plt_obj.show()
        
    # Solve Driven Oscillator Differential Equation
    omech.__init__("scalar")
    omech.verbose = True    
    initial_conds = {omech.scalar.x.subs({t:0}):0,
                     diff(omech.scalar.x, t).subs({t:0}):0}
    
    """
    OR todo fix errros.
    commands = ["dsolve", "omech.osc.driven_oscillator2", omech.scalar.x, initial_conds]
    omech.scalar.x = omech.process(commands).rhs
    """
    omech.scalar.x = dsolve(omech.osc.driven_oscillator2, 
                     omech.scalar.x, 
                     ics = initial_conds)
    
    pprints("Solution of Driven Oscillator Differential Equation",
            "x(t)", omech.scalar.x,
            "simplified solution x(t)", simplify(omech.scalar.x),
            "with initial conditions",
            initial_conds)
        
    # Plot x(t).
    numvals = {A:1, beta:0.1, w0:2, w:1}
    x_t = omech.scalar.x.rhs.evalf(subs=numvals)
    plot(x_t, (t,0,25), nb_of_points=300, xlabel="$t$", ylabel="$x(t)$", ylim=(-0.75,0.75))

# ## Driven_Oscillations_The_Laplace_Transform_Method

#----> Driven_Oscillations_The_Laplace_Transform_Method
if "Driven_Oscillations_The_Laplace_Transform_Method" in sets.flow:
    pprints("2.4.8.6a Solution Procedures of Linear Differential Equations, p154",
           "The Laplace Transform Method")
    
    """
    sympy <= 1.11.1
    sudo pip3 install wolframclient
    from wolframclient.evaluation import WolframLanguageSession
    from wolframclient.language import wl, wlexpr
    session = WolframLanguageSession()
    
    math_expr = "InverseLaplaceTransform[{0}, p, t]".format(mathematica_code(sol_IC_lap_trans))
    math_result = session.evaluate(wlexpr(math_expr))
    convert_str = 'ExportString[{0}, "PythonExpression"]'.format(math_result)
    session.evaluate(wlexpr(convert_str))
    """
    omech.__init__("scalar")
    omech.verbose = True
    
    pprints("Differential Equation of The Driven Oscillator",
            omech.osc.driven_oscillator1,
            omech.osc.driven_oscillator2,
            "laplace_transform(exp(-alpha*t), t, p)=",
            laplace_transform(exp(-alpha*t), t, p, noconds=True))
    
    # Laplace Transform Method
    # 1. Way: By using sympy.
    lap_trans = Eq(laplace_transform(omech.osc.driven_oscillator2.lhs, t, p, noconds=True),
                   laplace_transform(omech.osc.driven_oscillator2.rhs, t, p, noconds=True))
    IC_lap_trans = lap_trans.subs({omech.scalar.x.subs({t:0}):0, diff(omech.scalar.x, t).subs({t:0}):0})  # Set initial conditions.
    sol_IC_lap_trans = factor(solve(IC_lap_trans, LaplaceTransform(omech.scalar.x, t, p))[0])      # Solve for L(x(t))

    pprints("Laplace transform of the differential equation",
            lap_trans,
            "Apply initial conditions to Laplace transform",
            IC_lap_trans,
            "Solve algebraic equation for L(x(t))",
            sol_IC_lap_trans)

    # 2. Way: By using libphysics.
    substitutions = {omech.scalar.x.subs({t:0}):0, diff(omech.scalar.x, t).subs({t:0}):0}
    commands = ["laplace_transform", "omech.osc.driven_oscillator2", (t,p)]
    omech.process(commands)
    commands = ["subs", "omech.result", substitutions]
    omech.process(commands)
    commands = ["solve", "omech.result", LaplaceTransform(omech.scalar.x, t, p)]
    display(factor(omech.process(commands)[0]))
    
    sol_diffeq = inverse_laplace_transform(sol_IC_lap_trans, p, t)
    pprints("Inverse Laplace transform (SymPy):", sol_diffeq)
    
    # Plot x(t) graph.
    fixed_vals = {A:1, w0:2, beta:4, w:1}
    x_t = simplify(sol_diffeq.subs(fixed_vals))
    plot(x_t, (t,0,25), nb_of_points=500, xlabel="$t$", ylabel="$x(t)$")
    
    # Optional Mathematica backend if wolframclient is installed.
    try:
        from wolframclient.evaluation import WolframLanguageSession
        from wolframclient.language import wlexpr
        session = WolframLanguageSession()
        math_expr = wlexpr(mathematica_code(sol_IC_lap_trans))
        math_expr = str(math_expr).replace("w_0","w0")
        math_expr = f"InverseLaplaceTransform[{math_expr}, p, t]"
        math_result = session.evaluate(session.normalize_input(math_expr))
        math_result = str(math_result).replace("<<","").replace(">>", "")
        print(math_result)
    except ImportError:
        pass

# ## Driven_Oscillations_Greens_Function_Method

#----> Driven_Oscillations_Greens_Function_Method
if "Driven_Oscillations_Greens_Function_Method" in sets.flow:
    pprints("2.4.8.6b Solution Procedures of Linear Differential Equations, p158",
           "Green's Function Method",
           "FAILED at Green's Function Implementation !!!")
    """
    G_conds = {omech.scalar.G.subs({t:0}):omech.scalar.G_t_tau.subs({t:tau, tau:tau}),
               diff(omech.scalar.G, t).subs({t:0}):diff(omech.scalar.G_t_tau.subs({t:tau, tau:tau}),t)}
    
    References:
        Dean G. Duffy, Greens Functions with Applications, 2nd Edition, CRC Press, 2015.
    """
    omech.__init__("scalar")
    omech.verbose = True
    
    substitutions = {omech.scalar.x:omech.scalar.G, omech.osc.driven_oscillator3.rhs:DiracDelta(t-tau)}
    commands = ["subs", "omech.osc.driven_oscillator3", substitutions]
    omech.process(commands)
    eq_green_func = omech.result
    
    method = {1:"Laplace_transform", 2:"Fourier_transform"}[2]
    if method == "Laplace_transform":
        # Laplace Transform Method
        """
        Laplace transform in sympy cannot handle functions with more than 1 variable.
        """
    #    lap_trans = Eq(laplace_transform(green_func_eq.lhs, t, p, noconds=True),
    #                   laplace_transform(green_func_eq.rhs, t, p, noconds=True))
    #    IC_lap_trans = lap_trans.subs({omech.scalar.G(t,tau):omech.scalar.G(0,tau), diff(omech.scalar.G(t,tau), t):diff(omech.scalar.G(0,tau), t)})  # Set initial conditions.
        # sol_IC_lap_trans = factor(solve(IC_lap_trans, LaplaceTransform(omech.scalar.G(t,tau), t, p)))[0]      # Solve for L(x(t))
    
        # Intial conditions
        # IC1 = Eq(G, 0)
        # IC2 = Eq(diff(G, t), 1)
        # sol1 = solve([IC1, IC2], [omech.scalar.G.subs({t:0}), diff(omech.scalar.G, t).subs({t:0})])
        # display(sol1)
    
    elif method == "Fourier_transform":
        # Fourier Transform Method
        """
        fourier_trans = Eq(fourier_transform(eq_green_func.lhs, t, k, noconds=True),
                           fourier_transform(DiracDelta(t-tau), t, k, noconds=True))
        sol_fourier_trans = solve(expand(fourier_trans), fourier_transform(omech.scalar.G, t, k))[0]
        sol_G = inverse_fourier_transform(sol_fourier_trans, k, t)
        """
        substitutions = {omech.scalar.G:omech.scalar.IFT_Gw.rhs}
        commands = ["subs", "omech.result", substitutions]
        omech.process(commands)
        omech.result = omech.result.doit()
        substitutions = {DiracDelta(t-tau):omech.scalar.IFT_Dirac_delta.rhs}
        commands = ["subs", "omech.result", substitutions]
        omech.process(commands)
        display(omech.result)
        eq_IFT_green_func1 = Eq(diff(omech.result.lhs, w), diff(omech.result.rhs, w))
        eq_IFT_green_func2 = simplify(eq_IFT_green_func1)
        display(eq_IFT_green_func1, eq_IFT_green_func2)    
        
        # eq_diff_green_func = Eq(diff(eq_green_func.lhs, w), diff(eq_green_func.rhs, w))
        sol_Gw = solve(eq_IFT_green_func2, omech.scalar.Gw)[0]   
        sol_Gt = omech.scalar.IFT_Gw.subs(omech.scalar.Gw, sol_Gw)

        # Sympy cannot solve the integral.
        # sol = integrate(sol_Gt.args[-1].args[0], w)
        # sol = integrate(sol_Gt.args[-1].args[0], (w, -inf, inf))
        
        # todo check below.
        # x(t) = x_homogeneous(t) + integrate(f(t)*G(t,tau), (tau,0,t))
        sol_complementary = simplify(integrate(omech.osc.G_driven_oscillator_critical_damping*omech.osc.driven_oscillator3.rhs, (tau, 0, t)))
        sol_complementary = simplify(integrate(omech.osc.G_driven_oscillator_weak_damping*omech.osc.driven_oscillator3.rhs, (tau, 0, t)))
        sol_complementary = simplify(integrate(omech.osc.G_driven_oscillator_strong_damping*omech.osc.driven_oscillator3.rhs, (tau, 0, t)))
        
        omech.scalar.x = dsolve(Eq(omech.osc.driven_oscillator2.lhs, 0), omech.scalar.x)
        omech.scalar.x = omech.scalar.x.rhs + sol_complementary
    
        # Plot x(t).
        numvals = {A:1, beta:0.1, w0:2, w:1, m:1, F0:1, gamma:0.2, C1:1, C2:1}
        x_t = omech.scalar.x.evalf(subs=numvals)
        plot(x_t, (t,0,25), nb_of_points=300, xlabel="$t$", ylabel="$x(t)$", ylim=(-1,1))
            
        pprints("G(t,tau)=", sol_Gt,
                "Take integral and get G(t,tau).",
                "x(t) = x_homogeneous + integrate(G(t,tau)*f(t), t)",
                "Complementary Solution",
                "x_c(t)=", sol_complementary
                )

# ## 2.6 Calculus of Variations

# ----2.6 Calculus of Variations

# ### 2.6.3 Euler's Equation   

#----> Euler's Equation
if "Eulers_Equation" in sets.flow:
    pprints("2.6.3 Euler’s Equation")
    """
    References:
        https://github.com/cnkndmr/brachistochrone-problem/blob/master/shortest_path.ipynb
    """
    omech.__init__("analytical")
    omech.verbose = True
    pprints("Euler Equation",
            omech.analytical.Eulers_equation)

# ### 2.6.5 Algorithm Used in the Calculus of Variations

# ### 2.6.5.1 Brachystochrone

#----> 2.6.5.1 Brachystochrone_Baumann
if "Brachystochrone_Baumann" in sets.flow:
    pprints("2.6.5.1 Brachystochrone")
    pprints("Baumann's Approach")
    pprints("Includes ERROR !!!. Check It !!!")
    omech.__init__("analytical")
    omech.verbose = True
    
    u_b = Function('u')(t)
    a_b, g_b, theta_b = symbols('a g theta', real=True, positive=True)
    f_b = Eq(omech.analytical.f, sqrt((1 + diff(u_b, t, evaluate=False)**2)/(2*g_b*t)))
    brachystochrone_eq = simplify(omech.analytical.Eulers_equation_1D(f_b.rhs, [u_b, diff(u_b, t, evaluate=False)], t)[0].doit())
    steps = omech.analytical.Eulers_equation_1D(f_b.rhs, [u_b, diff(u_b, t, evaluate=False)], t)[1]
    
    num_brachystochrone_eq = Eq(numer(brachystochrone_eq.lhs), 0)
    diffeq_inner = simplify(Eq(steps[1].rhs**2, (1/(2*sqrt(a_b*g_b)))**2))
    du_dx = solve(diffeq_inner, u_b.diff(t))[1]
    subs_int = {t:a_b*(1-cos(theta_b))}
    dtheta = diff(a_b*(1-cos(theta_b)), theta_b)
    du_dx_transformed = simplify(du_dx.xreplace(subs_int))
    sol_int = du_dx_transformed*dtheta
    
    # Simplify and integrate using half-angle tangent substitution in pure SymPy.
    t_half = symbols('t_half', real=True, positive=True)
    sol_int_clean = trigsimp(simplify(sol_int.rewrite(tan).subs(tan(theta_b/2), t_half)).subs(t_half, tan(theta_b/2)))
    sol_x = trigsimp(integrate(sol_int_clean, theta_b))
    
    pprints(f_b,
        "Euler equation calculation steps",
        *steps,
        "Brachystochrone Equation",
        brachystochrone_eq,
        "Numerator of the Brachystochrone equation",
        num_brachystochrone_eq,
        "A simple differential equation obtained from Euler equation calculation",
        diffeq_inner,
        du_dx_transformed,
        "u'(x)=", du_dx,
        "u(x)=", sol_x,
        )
    
    # Plot u(x).
    numvals = {a_b:2}
    u_x = sol_x.evalf(subs=numvals)
    x_funcs  = [-a_b.subs(numvals)*(1-cos(theta_b)), -a_b.subs(numvals)*(1-cos(theta_b))]
    ux_funcs = [-u_x, u_x]
    plt_obj = plot_parametric(*list(zip(x_funcs, ux_funcs)),
                              (theta_b, 0, 2*pi), nb_of_points=200,
                              xlabel="x", ylabel="u(x)")

# ### 2.6.5.1 Brachystochrone_Wachter

#----> 2.6.5.1 Brachystochrone_Wachter
if "Brachystochrone_Wachter" in sets.flow:
    pprints("2.6.5.1 Brachystochrone")
    pprints("Wachter's Approach")
    pprints("Includes ERROR !!!. Check It !!!")
    omech.__init__("analytical")
    omech.verbose = True
    
    x_w = Symbol('x', real=True)
    y_w = Function('y')(x_w)
    r_w = Matrix([[x_w], [y_w]])
    h_w, g_w, a_w, theta_w = symbols('h g a theta', real=True, positive=True)
    f_w = Eq(omech.analytical.f, 1/sqrt(2*g_w)*sqrt((1+y_w.diff(x_w)**2)/(h_w-y_w)))
    brachystochrone_eq, steps_w = omech.analytical.Eulers_equation_1D(f_w.rhs, [y_w, diff(y_w, x_w, evaluate=False)], x_w)
    brachystochrone_eq = simplify(brachystochrone_eq.doit())
    num_brachystochrone_eq = Eq(numer(brachystochrone_eq.lhs), 0)
    sol_ypp = solve(num_brachystochrone_eq, y_w.diff(x_w,2))[0]

    # Solve via Beltrami first integral f - y' * (df/dy') = 1/(2*sqrt(a*g)) and cycloid parameterization.
    beltrami_eq = simplify(Eq((f_w.rhs - y_w.diff(x_w)*steps_w[1].rhs)**2, (1/(2*sqrt(a_w*g_w)))**2))
    dy_dx_w = solve(beltrami_eq, y_w.diff(x_w))[1]
    y_cycloid = h_w - a_w*(1 - cos(theta_w))
    dy_dtheta = diff(y_cycloid, theta_w)
    dx_expr = dy_dtheta / dy_dx_w.xreplace({y_w: y_cycloid})
    t_half = symbols('t_half', real=True, positive=True)
    dx_clean = trigsimp(simplify(dx_expr.rewrite(tan).subs(tan(theta_w/2), t_half)).subs(t_half, tan(theta_w/2)))
    x_cycloid = trigsimp(integrate(dx_clean, theta_w))
    pprints("Second-order ODE y''=", Eq(y_w.diff(x_w, 2), sol_ypp),
            "Beltrami first integral dy/dx=", Eq(y_w.diff(x_w), dy_dx_w),
            "Parametric Solution (x(theta), y(theta))=", (x_cycloid, y_cycloid))

# ### 2.6.6 Euler Operator for q Dependent Variables

#----> 2.6.6 Euler Operator for q Dependent Variables
if "Euler_Operator" in sets.flow:
    pprints("2.6.6 Euler Operator for q Dependent Variables")
    omech.__init__("analytical")
    omech.verbose = True    
    q,u,v = [Function('q')(t), Function('u')(t), Function('v')(t)]
    
    #----> Lagrangian Density
    """
    l = t + q + q.diff(t)
    eu_eq_q = simplify(omech.analytical.Eulers_equation_1D(l, [q, q.diff(t)], [t])[0])
    pprints("2.6.6 Euler Operator for q Dependent Variables",
            "l=", l,
            eu_eq_q)
    """
    
    
    #----> Two-Dimensional Oscillator System
    l_op = u*v + (u.diff(t))**2 + (v.diff(t))**2 - u**2 - v**2
    eu_eq_u,steps_u = simplify(omech.analytical.Eulers_equation_1D(l_op, [u, u.diff(t)], t))
    eu_eq_v,steps_v = simplify(omech.analytical.Eulers_equation_1D(l_op, [v, v.diff(t)], t))
    pprints("2.6.6.1 Two-Dimensional Oscillator System by libphysics",
            "l=", l_op,
            "The corresponding system of second-order equations follows by",
            eu_eq_u,
            eu_eq_v)
    
    # Correct Way.
    eu_eqs = euler_equations(l_op, [u,v], t)
    pprints("2.6.6.1 Two-Dimensional Oscillator System by SymPy",
            "l=", l_op,
            "The corresponding system of second-order equations follows by",
            *eu_eqs)
    

    #----> Two-Dimensional Lagrangian
    l_op = u*v + (u.diff(t))**2 + (v.diff(t))**2 + 2*u.diff(t)*v.diff(t)
    eu_eq_u, steps_u = simplify(omech.analytical.Eulers_equation_1D(l_op, [u, u.diff(t)], t))
    eu_eq_v, steps_v = simplify(omech.analytical.Eulers_equation_1D(l_op, [v, v.diff(t)], t))
    pprints("2.6.6.2 Two-Dimensional Lagrangian by libphysics",
            "l=", l_op,
            "The corresponding Euler–Lagrange equations read",
            eu_eq_u,
            eu_eq_v)

# ### 2.6.7 Euler Operator for q + p Dimensions

#----> 2.6.7 Euler Operator for q + p Dimensions
if "2.6.7 Euler Operator for q + p Dimensions" in sets.flow:
    pprints("2.6.7 Euler Operator for q + p Dimensions",
            "Example1: Quadratic Density",
            "Euler Operator for q + p Dimensions is Not Impelemented in mechanics.py")
    omech.__init__("analytical")
    omech.verbose = True    
    
#    Example 1: Quadratic Density
    x_idx = IndexedBase('x', shape=(3))
    u_idx = Function('u')(x_idx[1], x_idx[2], x_idx[3])
    f_q1 = S(1)/2*(u_idx.diff(x_idx[1])**2 - u_idx.diff(x_idx[2])**2 - u_idx.diff(x_idx[3])**2)
    eu_eq_ux1 = simplify(omech.analytical.Eulers_equation_1D(f_q1, [u_idx, u_idx.diff(x_idx[1])], x_idx[1])[0])
    eu_eq_ux2 = simplify(omech.analytical.Eulers_equation_1D(f_q1, [u_idx, u_idx.diff(x_idx[2])], x_idx[2])[0])
    eu_eq_ux3 = simplify(omech.analytical.Eulers_equation_1D(f_q1, [u_idx, u_idx.diff(x_idx[3])], x_idx[3])[0])
    res1 = simplify( eu_eq_ux1.lhs + eu_eq_ux2.lhs + eu_eq_ux3.lhs )
    pprints("Example 1: Quadratic Density",
            "f=", f_q1,
            "eu_eq_ux1=", eu_eq_ux1,
            "eu_eq_ux2=", eu_eq_ux2,
            "eu_eq_ux3=", eu_eq_ux3,
            "res=", res1)


    # Example 1: Quadratic Density
    x_1,x_2,x_3 = symbols('x_1,x_2,x_3', real=True)
    u_q2 = Function('u')(x_1, x_2, x_3)
    f_q2 = S(1)/2*(u_q2.diff(x_1)**2 - u_q2.diff(x_2)**2 - u_q2.diff(x_3)**2)
    eu_eqs, steps = simplify(omech.analytical.Eulers_equation_1D(f_q2, [u_q2,u_q2.diff(x_1),u_q2.diff(x_2)], x_1))
    pprints("Example 1: Quadratic Density, todo last sign is wrong",
            "f=", f_q2,
            "eu_eqs=", eu_eqs)
    
    # Correct Way.
    eu_eqs = euler_equations(f_q2, [u_q2], [x_1,x_2,x_3])
    pprints("Example 1: Quadratic Density",
            "f=", f_q2,
            "The corresponding system of second-order equations follows by",
            *eu_eqs)
    
    
    # Example 2: Diffusion of Two Components
    t_d,x_d = symbols('t x', real=True)
    u_d,v_d = [Function('u')(x_d,t_d), Function('v')(x_d,t_d)]
    l_d = v_d*u_d.diff(t_d) + u_d.diff(x_d)*v_d.diff(x_d) + u_d**2*v_d**2
    eu_eq_ux = simplify(omech.analytical.Eulers_equation_1D(l_d, [u_d,u_d.diff(x_d)], x_d)[0])
    eu_eq_ut = simplify(omech.analytical.Eulers_equation_1D(l_d, [u_d,u_d.diff(t_d)], t_d)[0])
    eu_eq_vx = simplify(omech.analytical.Eulers_equation_1D(l_d, [v_d,v_d.diff(x_d)], x_d)[0])
    eu_eq_vt = simplify(omech.analytical.Eulers_equation_1D(l_d, [v_d,v_d.diff(t_d)], t_d)[0])
    res_u = eu_eq_ux.lhs + eu_eq_ut.lhs
    res_v = eu_eq_vx.lhs + eu_eq_vt.lhs
    pprints("Example 2: Diffusion of Two Components",
        "Lagrangian density = l=", l_d,
        "eu_eq_ux=", eu_eq_ux,
        "eu_eq_ut=", eu_eq_ut,
        "eu_eq_vx=", eu_eq_vx,
        "eu_eq_vt=", eu_eq_vt,
        "res_u=", res_u,
        "res_v=", res_v,
        "Baumann found  = 2*u(x, t)*v(x, t)**2 - Derivative(v(x, t), t) - Derivative(v(x, t), (x, 2))",
        "We found WRONG = 4*u(x, t)*v(x, t)**2 - Derivative(v(x, t), t) - Derivative(v(x, t), (x, 2))"
        )
    
    # Correct Way.
    #    eu_eqs = euler_equations(l_d, [u_d,v_d], [x_d,t_d])
    eu_eqs,steps = omech.analytical.Eulers_equation_sympy(l_d, [u_d,v_d], [x_d,t_d])
    pprints("Example 2: Diffusion of Two Components",
            "Lagrangian density = l=", l_d,
            "Steps=", *steps,
            "The corresponding system of differential equations follows by",
            *eu_eqs)

# ### 2.7.2 Hamiltons Principle Historical Remarks

#----> 2.7.2 Hamiltons Principle Historical Remarks
if "2.7.2 Hamiltons Principle Historical Remarks" in sets.flow:
    pprints("2.7.2 Hamilton's Principle Historical Remarks")
    omech.__init__("analytical")
    omech.verbose = True
    
    # Lagrangian L = T - V
    V_q = Function('V')(q)
    L_hp = S(1)/2*m*q.diff(t)**2 - V_q
    eu_eqs,steps = omech.analytical.Eulers_equation_sympy(L_hp, [q], [t])
    pprints("Lagrangian L = T - V",
            "For velocity-independent potentials, Lagrange's equations become",
            "Lagrangian= L=", L_hp,
            "Steps=", *steps,
            "The corresponding differential equation follows by",
            *eu_eqs,
            "which, in the case of cartesian coordinates, are just Newton's equations.")

# ### 2.7.3 Hamiltons Principle

#----> 2.7.3 Hamiltons Principle
if "2.7.3.1 Example 1: Harmonic Oscillator" in sets.flow:    
    pprints("2.7.3 Hamiltons Principle")
    pprints("2.7.3.1 Example 1: Harmonic Oscillator")
    omech.__init__("analytical")
    omech.verbose = True
    
    # Example 1: Harmonic Oscillator
    T_sho = S(1)/2*m*D(q, t)**2
    V_sho = S(1)/2*k*q**2
    L_sho = T_sho - V_sho
#    eu_eqs,steps = omech.analytical.Eulers_equation_sympy(L_sho, [q], [t]); eq_SHO = eu_eqs[0]
    eu_eqs,steps = omech.analytical.Eulers_equation_1D(L_sho, [q, D(q, t)], t); eq_SHO = eu_eqs
    omech.result = eq_SHO
    commands = ["dsolve", "omech.result", q]
    omech.analytical.q = omech.process(commands)
    pprints("Example 1: Harmonic Oscillator",
            "T=", T_sho, "V=", V_sho,
            "Lagrangian= L=", L_sho,
            "Steps=", *steps,
            "The corresponding differential equation follows by", eu_eqs,
            "Solution of differential equation", omech.analytical.q)

# ### 2.7.3.2 Example 2: Rolling Wheel on an Inclined Plane

#----> 2.7.3.2 Example 2: Rolling Wheel on an Inclined Plane
if "2.7.3.2 Example 2: Rolling Wheel on an Inclined Plane" in sets.flow:
    # Prepare Lagrangian
    pprints("2.7.3.2 Example 2: Rolling Wheel on an Inclined Plane")
    pprints("1. Way: Eulers_equation_1D")
    omech.__init__("analytical")
    omech.verbose = True
    calc_type = {1:"1. Way: Eulers_equation_1D",
                 2:"2. Way: Eulers_equation_sympy",
                 3:"3. Way: euler_equations",
                 4:"4. Way: Lagrange_equations_I"}[1] # 4) todo solve bug
    
    l_rw, R_rw = symbols('l R', real=True, positive=True)
    I_cm = Symbol('I_cm', real=True, positive=True)
    Icm = Eq(I_cm, S(1)/2*m*R_rw**2)
    T_rw = Eq(S('T'), S(1)/2*m*D(y,t)**2 + S(1)/2*I_cm*D(theta,t)**2)
    T_rw = T_rw.xreplace({I_cm:Icm.rhs})
    V_rw = Eq(S('V'), m*g*(l_rw-y)*sin(alpha))
    L_rw = Eq(S('L'), T_rw.rhs-V_rw.rhs)
    const_g = Eq(y-R_rw*theta, 0)
    
    sol_theta = solve(const_g,theta)[0]
    Ly = ratsimp(simplify(L_rw.rhs.subs({theta:sol_theta})))
    Ltheta = ratsimp(simplify(L_rw.rhs.subs({y:R_rw*theta})))
    
    eu_eq_y     = euler_equations(Ly, y, t)[0]
    eu_eq_theta = euler_equations(Ltheta, theta, t)[0]
    
    pprints(T_rw, V_rw,
            "Lagrangian=", L_rw,
            "Constraint equation=", const_g,
            Ly, Ltheta, eu_eq_y, eu_eq_theta)

# ### 2.7.3.3 Example 3: Sliding Mass Connected to a Pendulum

#----> 2.7.3.3 Example 3: Sliding Mass Connected to a Pendulum
if "2.7.3.3 Example 3: Sliding Mass Connected to a Pendulum" in sets.flow:
    # Prepare Lagrangian
    pprints("Example 3: Sliding Mass Connected to a Pendulum")
    omech.__init__("analytical")
    omech.verbose = True
    calc_type = {1:"1. Way: Eulers_equation_1D",
                 2:"2. Way: Eulers_equation_sympy",
                 3:"3. Way: euler_equations",
                 4:"4. Way: Lagrange_equations_I"}[3]
    
    l_sm = symbols('l')
    T1 = Eq(symbols('T1'), S(1)/2*m1*(D(x1)**2 + D(z1)**2))
    T2 = Eq(symbols('T2'), S(1)/2*m2*(D(x2)**2 + D(z2)**2))
    V1 = Eq(symbols('V1'), 0)
    V2 = Eq(symbols('V2'), m2*g*z2)
    omech.analytical.T = Eq(symbols('T'), T1.rhs + T2.rhs)
    omech.analytical.V = Eq(symbols('V'), V1.rhs + V2.rhs)
    L_sm = omech.analytical.L = Eq(symbols('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    display(T1,T2,V1,V2,omech.analytical.T,omech.analytical.V,omech.analytical.L)
    
    # Transform to generalized coordinates
    generalized_coordinates = {x1:x, z1:0,
                               x2:x+l_sm*sin(phi), z2:-l_sm*cos(phi)}
    T_sm = omech.analytical.T = omech.analytical.T.xreplace(generalized_coordinates)
    V_sm = omech.analytical.V = omech.analytical.V.xreplace(generalized_coordinates)
    L_sm = omech.analytical.L = Eq(symbols('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    Lag = simplify(omech.analytical.L.doit())
    
    # Apply Euler-Lagrange operator
    if calc_type == "1. Way: Eulers_equation_1D":
        eu_eq_x, steps = omech.analytical.Eulers_equation_1D(Lag.rhs, [x,D(x)], t)
        eu_eq_phi, steps = omech.analytical.Eulers_equation_1D(Lag.rhs, [phi,D(phi)], t)
        sim_eu_eq_x = expand(simplify(eu_eq_x))
        sim_eu_eq_phi = expand(simplify(eu_eq_phi))
        eu_eq_x, eu_eq_phi = [sim_eu_eq_x, sim_eu_eq_phi] # simplification is necessary in order to prevent error.
        pprints("1. Way: Eulers_equation_1D",
                "generalized_coordinates=", generalized_coordinates,
                T_sm, T_sm.doit(), V_sm, V_sm.doit(), L_sm, L_sm.doit(),
                "Lagrangian= L=", Lag,
                "Steps=", *steps,
                "Differential equation for x(t)", eu_eq_x, sim_eu_eq_x,
                "Differential equation for phi(t)", eu_eq_phi, sim_eu_eq_phi
                )
        
    if calc_type == "2. Way: Eulers_equation_sympy":   
        eu_eqs,steps = omech.analytical.Eulers_equation_sympy(Lag.rhs, [x,phi], t)
        eu_eq_x, eu_eq_phi = [eu_eqs[0], eu_eqs[1]]
        pprints("2. Way: Eulers_equation_sympy",
                "Steps=", *steps,
                "Differential equation for x(t)", expand(simplify(eu_eqs[0])),
                "Differential equation for phi(t)", expand(simplify(eu_eqs[1]))
                )
        
    if calc_type == "3. Way: euler_equations":   
        eu_eqs = euler_equations(Lag.rhs, [x,phi], t)
        eu_eq_x, eu_eq_phi = [eu_eqs[0], eu_eqs[1]]
        pprints("3. Way: euler_equations",
                "Differential equation for x(t)", expand(simplify(eu_eqs[0])),
                "Differential equation for phi(t)", expand(simplify(eu_eqs[1]))
                )
        
    if calc_type == "4. Way: Lagrange_equations_I":   
        substitutions  = {q_i:x, q_idot:D(x,t), omech.analytical.Lag.lhs:Lag.rhs}
        eu_eq_x = expand(simplify(omech.analytical.Lagrange_equations_I.xreplace(substitutions).doit()))
        substitutions  = {q_i:phi, q_idot:D(phi,t), omech.analytical.Lag.lhs:Lag.rhs}
        eu_eq_phi = expand(simplify(omech.analytical.Lagrange_equations_I.xreplace(substitutions).doit()))
        pprints("4. Way: Lagrange_equations_I",
                "Differential equation for x(t)",   eu_eq_x,
                "Differential equation for phi(t)", eu_eq_phi)
    
    if calc_type == "SymPy: A rolling disc using Lagrange's Method":
        print("todo")
    
    if calc_type == "SymPy: A rolling disc, with Kane’s method":
        print("todo")        
    
    # Solution of ODEs
    sol_ode = {0:False, 1:True}[1]
    if sol_ode:
        # Reduce 2nd order derivatives to 1st order derivatives.
        y1_f, y2_f, y3_f, y4_f = symbols("y_1, y_2, y_3, y_4", cls=Function)
        varchange = {x.diff(t,t):y2_f(t).diff(t), 
                     x:y1_f(t),
                     phi.diff(t,t):y4_f(t).diff(t), 
                     phi:y3_f(t)}
        ode1, ode2 = [eu_eq_x.lhs.subs(varchange),
                      eu_eq_phi.lhs.subs(varchange)]
        ode3 = y1_f(t).diff(t) - y2_f(t)
        ode4 = y3_f(t).diff(t) - y4_f(t)
        
        y_vec = Matrix([y1_f(t), y2_f(t), y3_f(t), y4_f(t)])
        vcsol = solve((ode1, ode2, ode3, ode4), y_vec.diff(t), dict=True)
        f_ode = y_vec.diff(t).subs(vcsol[0])
        eq_S = Eq(y_vec.diff(t), f_ode)
        jac = Matrix([[fj.diff(yi) for yi in y_vec] for fj in f_ode])
        
        # Numerical calculations
        params = {m1:1, m2:0.5, l_sm:0.7, g:9.81}
        f_np = lambdify((t, list(y_vec)), list(f_ode.subs(params)), 'numpy')
        jac_np = lambdify((t, list(y_vec)), jac.subs(params), 'numpy')
        
        # y0 = [x(0), x'(0), phi(0), phi'(0)]
        y0 = [0.1, 0.01, 0.1, 0.01]
        # y0 = [0.1, 0.1, 0.5, 0.9]
        t_vals = np.linspace(0, 20, 1000)
        r_ode = sp.integrate.ode(f_np, jac_np).set_initial_value(y0, t_vals[0])
        dt = t_vals[1] - t_vals[0]
        y_sol = np.zeros((len(t_vals), len(y0)))
        idx = 0
        while r_ode.successful() and idx < len(t_vals):
            y_sol[idx, :] = r_ode.y
            r_ode.integrate(r_ode.t + dt)
            idx += 1
            
        fig = plt.figure(figsize=(10, 4))
        ax1 = plt.subplot2grid((2, 5), (0, 0), colspan=3)
        ax2 = plt.subplot2grid((2, 5), (1, 0), colspan=3)
        ax3 = plt.subplot2grid((2, 5), (0, 3), colspan=2, rowspan=2)
        
        ax1.plot(t_vals, y_sol[:, 0], 'r')
        ax1.set_ylabel(r'$x(t)$', fontsize=18)
        
        ax2.plot(t_vals, y_sol[:, 2], 'b')
        ax2.set_xlabel('$t$', fontsize=18)
        ax2.set_ylabel(r'$\phi(t)$', fontsize=18)
        
        ax3.plot(y_sol[:, 0], y_sol[:, 2], 'k')
        ax3.set_xlabel(r'$x(t)$', fontsize=18)
        ax3.set_ylabel(r'$\phi(t)$', fontsize=18)
        
        fig.tight_layout()
        
        pprints("Solution of ODEs:",
                "Reduction of derivatives:", varchange,
                "ODEs:", *[ode1,ode2,ode3,ode4],
                "New ODEs:", eq_S,
                "Jacobian Matrix of the System:", jac)

#----> 9.1 Double Springed Pendulum
if "9.1 Double Springed Pendulum" in sets.flow:
    # Prepare Lagrangian
    pprints("9.1 Double Springed Pendulum")
    omech.__init__("analytical")
    omech.verbose = True
    
    theta1, theta2= [Function('theta1')(t), Function('theta2')(t)]
    r1, r2, w1_f, w2_f, v1, v2 = [Function('r1')(t), Function('r2')(t),
                                  Function('w1')(t), Function('w2')(t),
                                  Function('v1')(t), Function('v2')(t)]
    T_dsp = S(1)/2*m*(D(x1)**2 + D(y1)**2 + D(x2)**2 + D(y2)**2)
    V_dsp = m*g*y1 + m*g*y2 + S(1)/2*k*r1**2 + S(1)/2*k*r2**2
    omech.analytical.T = Eq(symbols('T'), T_dsp)
    omech.analytical.V = Eq(symbols('V'), V_dsp)
    L_dsp = omech.analytical.L = Eq(symbols('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    display(omech.analytical.T, omech.analytical.V, omech.analytical.L)
    
    # Transform to generalized coordinates
    generalized_coordinates = {x1:(1+r1)*cos(theta1),
                               y1:-(1+r1)*sin(theta1),
                               x2:(1+r1)*cos(theta1) + (1+r2)*cos(theta2),
                               y2:-(1+r1)*sin(theta1)-(1+r2)*sin(theta2)}
    T_dsp = omech.analytical.T = omech.analytical.T.xreplace(generalized_coordinates)
    V_dsp = omech.analytical.V = omech.analytical.V.xreplace(generalized_coordinates)
    L_dsp = omech.analytical.L = Eq(symbols('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    Lag = simplify(omech.analytical.L.doit())
    
    # Apply Euler-Lagrange operator
    eu_eqs, steps = omech.analytical.Eulers_equation_sympy(Lag.rhs, [theta1,theta2,r1,r2], t)
    
    pprints("generalized_coordinates=", generalized_coordinates,
            T_dsp, T_dsp.doit(), V_dsp, V_dsp.doit(), L_dsp, L_dsp.doit(),
            "Lagrangian= L=", Lag,
            "Differential equation for theta1(t)", eu_eqs[0],
            "Differential equation for theta2(t)", eu_eqs[1],
            "Differential equation for r1(t)", eu_eqs[2],
            "Differential equation for r2(t)", eu_eqs[3]
            )
    
    # Solve Euler-Lagrange equations for obtaining 2nd derivatives of variables.
    theta1_d2 = solve(simplify(eu_eqs[0]), theta1.diff(t,2))[0]
    theta2_d2 = solve(simplify(eu_eqs[1]), theta2.diff(t,2))[0]
    r1_d2     = solve(simplify(eu_eqs[2]), r1.diff(t,2))[0]
    r2_d2     = solve(simplify(eu_eqs[3]), r2.diff(t,2))[0]
        
    # Numerical Part Taken from Luke Polson


# ### 2.8 Hamiltonian Dynamics

#----> 2.8.2.0 Motion in a uniform gravitational field
if "2.8.2.0 Motion in a uniform gravitational field" in sets.flow:
    # Prepare Lagrangian
    pprints("2.8.2.0 Motion in a uniform gravitational field")
    omech.__init__("analytical")
    omech.verbose = True
    omech.analytical.T = Eq(S('T'), S(1)/2*m*(D(x)**2 + D(y)**2 + D(z)**2))
    omech.analytical.T = Eq(S('T'), S(1)/2*m*(xdot**2 + ydot**2 + zdot**2))
    omech.analytical.V = Eq(S('V'), m*g*z)
    omech.analytical.L = Eq(S('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)

    calc_type = {1:"1. Way",
                 2:"2. Way"}[2]

    if calc_type == "1. Way":
        # 1. Way: Implementation step by step.    
        """
        1. Calculate generalize momenta by taking derivative of Lagrangian with respect to q_idot.
        2. Solve q_idots from generalize momenta equations.
        3. Replace q_idots in Lagrangian with corresponding generalize momenta.
        4. Replace pi*qidot in Hamiltonian with expressions written in terms of generalize momenta.
        5. Calculate qidot, p_idot, p_idot by Hamilton's equations. 
        """
        L_func = omech.analytical.Lag.lhs
        H_func = Function('H')(q_i, p_i, t)
    #    1. Calculate generalize momenta by taking derivative of Lagrangian with respect to q_idot.
        eq_px = omech.analytical.p_i.xreplace({L_func:omech.analytical.L.rhs, q_idot:xdot, p_i:px}).doit()
        eq_py = omech.analytical.p_i.xreplace({L_func:omech.analytical.L.rhs, q_idot:ydot, p_i:py}).doit()
        eq_pz = omech.analytical.p_i.xreplace({L_func:omech.analytical.L.rhs, q_idot:zdot, p_i:pz}).doit()
    #    2. Solve q_idots from generalize momenta equations.
        sol_xdot = solve(eq_px, xdot)[0]
        sol_ydot = solve(eq_py, ydot)[0]
        sol_zdot = solve(eq_pz, zdot)[0]
    #    3. Replace q_idots in Lagrangian with corresponding generalize momenta.
        sub_qidots = {xdot:sol_xdot, ydot:sol_ydot, zdot:sol_zdot}
        omech.analytical.L = omech.analytical.L.subs(sub_qidots)
    #    4. Replace pi*qidot in Hamiltonian with expressions written in terms of generalize momenta.
        piqidot = Matrix([[px,py,pz]]).dot(Matrix([[sol_xdot,sol_ydot,sol_zdot]]))
        substitutions = {n:1, L_func:omech.analytical.L.rhs, p_i*q_idot:piqidot}
        omech.analytical.H = simplify(omech.analytical.H.xreplace(substitutions).doit())
    #    5. Calculate qidot, p_idot by Hamilton's equations. 
        res_xdot  = omech.analytical.q_idot.xreplace({H_func:omech.analytical.H.rhs, p_i:px, q_idot:xdot}).doit()
        res_ydot  = omech.analytical.q_idot.xreplace({H_func:omech.analytical.H.rhs, p_i:py, q_idot:ydot}).doit()
        res_zdot  = omech.analytical.q_idot.xreplace({H_func:omech.analytical.H.rhs, p_i:pz, q_idot:zdot}).doit()
        res_pxdot = omech.analytical.p_idot.xreplace({H_func:omech.analytical.H.rhs, q_i:x, p_idot:pxdot}).doit()
        res_pydot = omech.analytical.p_idot.xreplace({H_func:omech.analytical.H.rhs, q_i:y, p_idot:pydot}).doit()
        res_pzdot = omech.analytical.p_idot.xreplace({H_func:omech.analytical.H.rhs, q_i:z, p_idot:pzdot}).doit()
    
    elif calc_type == "2. Way":
        # 2. Way: Implementation step by step.
        lst_qi    = [x,y,z]
        lst_qidot = [xdot, ydot, zdot]
        lst_pi    = [px,py,pz]
        lst_pidot = [pxdot, pydot, pzdot]
        [[res_xdot, res_ydot, res_zdot], [res_pxdot, res_pydot, res_pzdot]] = omech.analytical.Hamiltons_equations(
            omech.analytical.L, lst_qi, lst_qidot, lst_pi, lst_pidot)
        
    pprints("Example 8.5.1 : Motion in a uniform gravitational field [Cline]")
    display(f"calc_type={calc_type}",
            omech.analytical.L,
            omech.analytical.H, 
            omech.analytical.Hamiltons_equations_I, 
            omech.analytical.Hamiltons_equations_II,
            res_xdot, res_ydot, res_zdot,
            res_pxdot, res_pydot, res_pzdot)

# ### 2.8.2.1 Example 1: Moving Beat on a String

#----> 2.8.2.1 Example 1: Moving Beat on a String
if "2.8.2.1 Example 1: Moving Beat on a String" in sets.flow:
    # todo check
    pprints("2.8.2.1 Example 1: Moving Beat on a String")
    omech.__init__("analytical")
    omech.verbose = True
    omech.analytical.T = Eq(S('T'), S(1)/2*m*(D(x)**2 + D(y)**2))
    omech.analytical.T = Eq(S('T'), S(1)/2*m*(xdot**2 + ydot**2))
    omech.analytical.V = Eq(S('V'), m*g*y)
    omech.analytical.L = Eq(S('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    f_wire = Function('f')(x) 
    omech.analytical.L = omech.analytical.L.xreplace({y:f_wire, ydot:D(f_wire, x)*xdot})
    [lst_qidot, lst_pidot] = omech.analytical.Hamiltons_equations(omech.analytical.L, [x], [xdot],
                            [px], [pxdot])
    display(lst_qidot, lst_pidot)

# ### 2.8.4.1 Example 1: Motion on a Cylinder

#----> 2.8.4.1 Example 1: Motion on a Cylinder
if "2.8.4.1 Example 1: Motion on a Cylinder" in sets.flow:
    pprints("2.8.4.1 Example 1: Motion on a Cylinder")
    omech.__init__("analytical")
    omech.verbose = True
    omech.analytical.verbose = True
    omech.output_style = {1:"latex", 2:"display"}[2]
    omech.analytical.output_style = omech.output_style
    R,kappa = symbols('R kappa', real=True)
    theta_cyl = Function('theta')(t)
    thetadot = Function('thetadot')(t)
    p_theta, p_thetadot = symbols('p_theta pdot_theta', real=True)
    
    omech.analytical.T = Eq(S('T'), S(1)/2*m*(zdot**2 + R**2*thetadot**2))
    omech.analytical.V = Eq(S('V'), k/2*(R**2 + z**2))
    omech.analytical.L = Eq(S('L'), omech.analytical.T.rhs - omech.analytical.V.rhs)
    lst_qi    = [z, theta_cyl]
    lst_pi    = [pz, p_theta]
    lst_qidot = [zdot, thetadot]
    lst_pidot = [pzdot, p_thetadot]
    [res_qidot, res_pidot] = omech.analytical.Hamiltons_equations(omech.analytical.L, lst_qi, 
                            lst_qidot, lst_pi, lst_pidot)
    # pprints(lst_qidot, lst_pidot)
    
    eq1 = Eq(diff(res_qidot[0].lhs,t), diff(res_qidot[0].rhs,t))
    eq1 = eq1.subs({lst_qidot[0]:diff(lst_qi[0]),
                    diff(lst_pi[0]):res_pidot[0].rhs})
    omech.analytical.z = dsolve(eq1, lst_qi[0])
    omech.analytical.theta = dsolve(Eq(m*R**2*diff(theta_cyl), kappa), theta_cyl)
    
    
    # Numerical calculations 1. Way, sympy
    [C1,C2] = symbols('C1 C2')
    numvals = {C1:0, C2:1, R:1, m:1, k:0.1, kappa:2}
    z_cyl = omech.analytical.z.rhs   
    th_cyl = omech.analytical.theta.rhs
    x_cyl = (R*sin(th_cyl)).xreplace(numvals)
    y_cyl = (R*cos(th_cyl)).xreplace(numvals)
    z_cyl = z_cyl.xreplace(numvals)
    plot3d_parametric_line(x_cyl, y_cyl, z_cyl, (t, 0, 6*pi))
    
    # Numerical calculations 2. Way, matplotlib
    # https://stackoverflow.com/questions/45627187/plot-a-curve-in-3d-with-sympy
    t_sym = symbols('t')
    coords_cyl = [x_cyl, y_cyl, z_cyl]
    f_cyl = lambdify(t_sym, coords_cyl)
    T_vals = np.linspace(0, 6*np.pi, 100)
    F_vals = [f_cyl(tv) for tv in T_vals]

    fig1, ax1 = plt.subplots(subplot_kw=dict(projection='3d'))
    ax1.plot(*zip(*F_vals))
    ax1.set_aspect('auto')
    plt.show()
    
    # todo: matplotlib animate

# HW todo:
    # Example 4: Sliding Mass on a Curve p335 (Baumann)
    
    """
    # todo: Future Work,
    2.8.6 Poisson Brackets
    2.8.7 Manifolds and Classes      
    2.8.8 Canonical Transformations
    2.8.9 Generating Functions
    2.8.10 Action Variables
    
    FINAL
    """
