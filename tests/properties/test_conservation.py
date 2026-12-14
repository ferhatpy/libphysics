"""Property tests for conservation laws (energy via solve_ivp, ABCD determinant)."""

import numpy as np
import sympy as sp
from hypothesis import given, settings, strategies as st
from scipy.integrate import solve_ivp

from mechanics.mechanics import mechanics
from optics.optics import optics


@settings(max_examples=12, deadline=None)
@given(
    m_val=st.floats(min_value=0.2, max_value=5.0),
    k_val=st.floats(min_value=0.2, max_value=10.0),
    x0=st.floats(min_value=0.1, max_value=3.0),
    v0=st.floats(min_value=-3.0, max_value=3.0),
)
def test_sho_energy_conservation_solve_ivp(m_val, k_val, x0, v0):
    # Conservation: integrate library E-L equation for SHO; relative energy drift < 1e-8
    mech = mechanics(class_type="analytical")
    mech.verbose = False
    t = sp.Symbol("t", real=True)
    m, k = sp.symbols("m k", positive=True)
    x = sp.Function("x")(t)
    L = sp.Rational(1, 2) * m * sp.diff(x, t) ** 2 - sp.Rational(1, 2) * k * x**2
    eqns, _ = mech.analytical.Eulers_equation_sympy(L, [x], t)
    x_dd = sp.solve(eqns[0], sp.diff(x, t, 2))[0]
    accel_fn = sp.lambdify((x, m, k), x_dd, "numpy")

    sol = solve_ivp(
        lambda _t, y: [y[1], float(accel_fn(y[0], m_val, k_val))],
        (0.0, 10.0),
        [x0, v0],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        t_eval=np.linspace(0.0, 10.0, 200),
    )
    assert sol.success
    E = 0.5 * m_val * sol.y[1] ** 2 + 0.5 * k_val * sol.y[0] ** 2
    rel_drift = float(np.max(np.abs(E - E[0])) / E[0])
    assert rel_drift < 1e-8


@settings(max_examples=10, deadline=None)
@given(
    m_val=st.floats(min_value=0.5, max_value=5.0),
    l_val=st.floats(min_value=0.5, max_value=3.0),
    g_val=st.floats(min_value=1.0, max_value=15.0),
    theta0=st.floats(min_value=0.1, max_value=2.0),
    omega0=st.floats(min_value=-1.5, max_value=1.5),
)
def test_simple_pendulum_energy_conservation_solve_ivp(m_val, l_val, g_val, theta0, omega0):
    # Conservation: integrate library E-L equation for nonlinear pendulum; relative energy drift < 1e-8
    mech = mechanics(class_type="analytical")
    mech.verbose = False
    t = sp.Symbol("t", real=True)
    m, l, g = sp.symbols("m l g", positive=True)
    theta = sp.Function("theta")(t)
    L = sp.Rational(1, 2) * m * l**2 * sp.diff(theta, t) ** 2 + m * g * l * sp.cos(theta)
    eqns, _ = mech.analytical.Eulers_equation_sympy(L, [theta], t)
    th_dd = sp.solve(eqns[0], sp.diff(theta, t, 2))[0]
    accel_fn = sp.lambdify((theta, g, l), th_dd, "numpy")

    sol = solve_ivp(
        lambda _t, y: [y[1], float(accel_fn(y[0], g_val, l_val))],
        (0.0, 10.0),
        [theta0, omega0],
        method="DOP853",
        rtol=1e-11,
        atol=1e-13,
        t_eval=np.linspace(0.0, 10.0, 200),
    )
    assert sol.success
    # Total mechanical energy E = T + V with V = m*g*l*(1 - cos(theta)) >= 0
    E = 0.5 * m_val * (l_val * sol.y[1]) ** 2 + m_val * g_val * l_val * (1.0 - np.cos(sol.y[0]))
    rel_drift = float(np.max(np.abs(E - E[0])) / E[0])
    assert rel_drift < 1e-8


@settings(max_examples=20, deadline=None)
@given(
    f1=st.floats(min_value=0.05, max_value=5.0),
    f2=st.floats(min_value=0.05, max_value=5.0),
    d1=st.floats(min_value=0.0, max_value=5.0),
    d2=st.floats(min_value=0.0, max_value=5.0),
    d3=st.floats(min_value=0.0, max_value=5.0),
)
def test_abcd_paraxial_chain_determinant_conservation(f1, f2, d1, d2, d3):
    # Conservation (Lagrange invariant / symplectic structure): det(M) = 1 for any lens/free-space chain in air
    opt = optics()
    opt.verbose = False
    rf1, rf2 = sp.Rational(f1), sp.Rational(f2)
    rd1, rd2, rd3 = sp.Rational(d1), sp.Rational(d2), sp.Rational(d3)
    M = (
        opt.ABCD.T(rd3).rhs.doit()
        * opt.ABCD.thin_lens.abcd(rf2).rhs.doit()
        * opt.ABCD.T(rd2).rhs.doit()
        * opt.ABCD.thin_lens.abcd(rf1).rhs.doit()
        * opt.ABCD.T(rd1).rhs.doit()
    )
    assert sp.simplify(M.det() - 1) == 0
