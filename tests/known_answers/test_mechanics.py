"""Known-answer tests for the mechanics module."""

import sympy as sp

from mechanics.mechanics import mechanics


def _fresh_mech(class_type="scalar"):
    m = mechanics(class_type=class_type)
    m.verbose = False
    return m


def test_sho_general_solution_and_period():
    # Cline, Variational Principles in Classical Mechanics, Sec. 2.4; Kulp & Pagonis Ch. 2
    # m x'' = -k x => w0 = sqrt(k/m), T = 2*pi*sqrt(m/k), x(t) = C1*sin(w0*t) + C2*cos(w0*t)
    mech = _fresh_mech("scalar")
    x_func = mech.scalar.x
    t_sym = x_func.args[0]
    m_sym = [s for s in mech.scalar.NewtonsLaw2.free_symbols if s.name == "m"][0]
    k_sym = [s for s in mech.scalar.HookesLaw.free_symbols if s.name == "k"][0]

    # Natural frequency and period from oscillator sub-module
    w0_expr = mech.oscillator.w0
    m_osc = [s for s in w0_expr.free_symbols if s.name == "m"][0]
    k_osc = [s for s in w0_expr.free_symbols if s.name == "k"][0]
    period_got = 2 * sp.pi / w0_expr
    period_expected = 2 * sp.pi * sp.sqrt(m_osc / k_osc)
    assert sp.simplify(period_got - period_expected) == 0

    # Solve Newton's 2nd law = Hooke's law with positive w = sqrt(k/m)
    w_pos = sp.Symbol("w_pos", positive=True)
    ode = sp.Eq(
        mech.scalar.NewtonsLaw2.rhs / m_sym,
        mech.scalar.HookesLaw.rhs / m_sym,
    ).subs(k_sym / m_sym, w_pos**2)
    sol = sp.dsolve(ode, x_func)
    # Apply initial conditions x(0) = A, x'(0) = 0 => x(t) = A*cos(w_pos*t)
    A = sp.Symbol("A", real=True)
    sol_ivp = sp.dsolve(ode, x_func, ics={x_func.subs(t_sym, 0): A, x_func.diff(t_sym).subs(t_sym, 0): 0})
    assert sp.simplify(sol_ivp.rhs - A * sp.cos(w_pos * t_sym)) == 0
    assert sol.lhs == x_func


def test_sho_total_energy_constant():
    # Cline, Sec. 2.4: for x(t) = A cos(w t) with w^2 = k/m, H = T + U = (1/2) k A^2
    mech = _fresh_mech("scalar")
    x_func = mech.scalar.x
    t_sym = x_func.args[0]
    m_sym = [s for s in mech.scalar.T.free_symbols if s.name == "m"][0]
    k_sym = [s for s in mech.scalar.U.free_symbols if s.name == "k"][0]

    A = sp.Symbol("A", real=True, positive=True)
    w = sp.sqrt(k_sym / m_sym)
    x_sol = A * sp.cos(w * t_sym)

    T_val = mech.scalar.T.rhs.subs(x_func, x_sol).doit()
    U_val = mech.scalar.U.rhs.doit().subs(x_func, x_sol)
    H_val = sp.trigsimp(sp.simplify(T_val + U_val))
    expected = sp.Rational(1, 2) * k_sym * A**2
    assert sp.simplify(H_val - expected) == 0


def test_critically_damped_oscillator_solution():
    # Kulp & Pagonis, Classical Mechanics, Ch. 2: x'' + 2*beta*x' + beta^2*x = 0 => (C1 + C2*t)*exp(-beta*t)
    mech = _fresh_mech("scalar")
    ode = mech.oscillator.damped_harmonic_oscillator2.subs(
        mech.oscillator.critical_damping_criteria
    )
    x_func = mech.scalar.x
    t_sym = x_func.args[0]
    beta_sym = [s for s in ode.free_symbols if s.name == "beta"][0]

    # Solve with x(0) = x0, x'(0) = 0 => x(t) = x0*(1 + beta*t)*exp(-beta*t)
    x0 = sp.Symbol("x0", real=True)
    sol = sp.dsolve(
        ode,
        x_func,
        ics={x_func.subs(t_sym, 0): x0, x_func.diff(t_sym).subs(t_sym, 0): 0},
    )
    expected = x0 * (1 + beta_sym * t_sym) * sp.exp(-beta_sym * t_sym)
    assert sp.simplify(sol.rhs - expected) == 0


def test_critical_damping_greens_function_boundary_conditions():
    # Thornton & Marion, Classical Dynamics 5e, Sec. 3.9: G(tau, tau) = 0, dG/dt|_{t=tau} = 1/m
    mech = _fresh_mech("scalar")
    G = mech.oscillator.G_driven_oscillator_critical_damping
    syms = {s.name: s for s in G.free_symbols}
    t_sym, tau_sym, m_sym = syms["t"], syms["tau"], syms["m"]

    assert sp.simplify(G.subs(t_sym, tau_sym)) == 0
    assert sp.simplify(sp.diff(G, t_sym).subs(t_sym, tau_sym) - 1 / m_sym) == 0


def test_euler_lagrange_sho():
    # Cline, Variational Principles in Classical Mechanics, Ch. 6: E-L for L = m/2 xdot^2 - k/2 x^2
    mech = _fresh_mech("analytical")
    t = sp.Symbol("t", real=True)
    m, k = sp.symbols("m k", positive=True)
    x = sp.Function("x")(t)
    L = sp.Rational(1, 2) * m * sp.diff(x, t) ** 2 - sp.Rational(1, 2) * k * x**2

    eqns, _ = mech.analytical.Eulers_equation_sympy(L, [x], t)
    assert len(eqns) == 1
    got_lhs = sp.simplify(eqns[0].lhs)
    # E-L gives -k*x - m*x'' = 0 (up to overall sign)
    expected_lhs = -(m * sp.diff(x, t, 2) + k * x)
    assert sp.simplify(got_lhs - expected_lhs) == 0


def test_euler_lagrange_simple_pendulum():
    # Cline, Variational Principles in Classical Mechanics, Ch. 6: theta'' + (g/l)*sin(theta) = 0
    mech = _fresh_mech("analytical")
    t = sp.Symbol("t", real=True)
    m, l, g = sp.symbols("m l g", positive=True)
    theta = sp.Function("theta")(t)
    L = sp.Rational(1, 2) * m * l**2 * sp.diff(theta, t) ** 2 + m * g * l * sp.cos(theta)

    eqns, _ = mech.analytical.Eulers_equation_sympy(L, [theta], t)
    assert len(eqns) == 1
    got_div = sp.simplify(eqns[0].lhs / (-m * l**2))
    expected = sp.diff(theta, t, 2) + (g / l) * sp.sin(theta)
    assert sp.simplify(got_div - expected) == 0


def test_hamiltons_equations_1d_sho():
    # Cline, Variational Principles in Classical Mechanics, Ch. 8: H = p^2/(2m) + k*x^2/2, xdot = p/m, pdot = -k*x
    mech = _fresh_mech("analytical")
    m, k = sp.symbols("m k", positive=True)
    x, xdot, px, pxdot = sp.symbols("x xdot p_x pxdot", real=True)
    pL = sp.Eq(sp.Symbol("L"), sp.Rational(1, 2) * m * xdot**2 - sp.Rational(1, 2) * k * x**2)

    res_qidots, res_pidots = mech.analytical.Hamiltons_equations(
        pL, [x], [xdot], [px], [pxdot]
    )
    expected_H = px**2 / (2 * m) + sp.Rational(1, 2) * k * x**2
    assert sp.simplify(mech.analytical.H.rhs - expected_H) == 0
    assert sp.simplify(res_qidots[0].rhs - px / m) == 0
    assert sp.simplify(res_pidots[0].rhs - (-k * x)) == 0
