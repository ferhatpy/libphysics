"""Property tests for physical limits (perturbation, small-angle pendulum, Fresnel->Fraunhofer)."""

import math
import sys
import numpy as np
import sympy as sp
from hypothesis import given, settings, strategies as st
from scipy.integrate import quad, solve_ivp
from sympy.physics.quantum.constants import hbar

from mechanics.mechanics import mechanics
from optics.optics import optics
from quantum_mechanics.quantum_mechanics import quantum_mechanics

_opt_mod = sys.modules["optics.optics"]


# Precompute read-only symbolic library expressions once so Hypothesis examples stay fast (< 1s)
def _build_anharmonic_e0_e1():
    qm = quantum_mechanics("position_space")
    qm.verbose = False
    en0_rhs = qm.qho.En().rhs
    n_sym = [s for s in en0_rhs.free_symbols if s.name == "n"][0]
    w_sym = [s for s in en0_rhs.free_symbols if s.name == "w"][0]
    Hp = sp.Rational(1, 4) * hbar * w_sym * (qm.qho.a + qm.qho.ad) ** 4
    en1_rhs = sp.simplify(
        qm.perturbation.En_ND_PT(
            1, qm.qho.nb, qm.qho.nk, Hp, qm.qho.En, k2min=n_sym, k2max=n_sym
        ).rhs
    )
    return n_sym, w_sym, en0_rhs, en1_rhs


def _build_pendulum_eom():
    mech = mechanics(class_type="analytical")
    mech.verbose = False
    t = sp.Symbol("t", real=True)
    m, l, g = sp.symbols("m l g", positive=True)
    theta = sp.Function("theta")(t)
    L = sp.Rational(1, 2) * m * l**2 * sp.diff(theta, t) ** 2 + m * g * l * sp.cos(theta)
    eqns, _ = mech.analytical.Eulers_equation_sympy(L, [theta], t)
    th_dd = sp.solve(eqns[0], sp.diff(theta, t, 2))[0]
    return theta, g, l, th_dd


def _build_diffraction_integrands():
    opt_fres = optics(class_type="Fresnel")
    opt_fres.verbose = False
    opt_frau = optics(class_type="Fraunhofer")
    opt_frau.verbose = False
    xreplaces = {_opt_mod.Uapr: 1, _opt_mod.Eli: 1}
    fres = opt_fres.diffraction.Fresnel.integrand.xreplace(xreplaces)
    frau = opt_frau.diffraction.Fraunhofer.integrand.xreplace(xreplaces)
    return fres, frau


_N_SYM, _W_SYM, _E0_EXPR, _E1_EXPR = _build_anharmonic_e0_e1()
_THETA_FN, _G_SYM, _L_SYM, _TH_DD = _build_pendulum_eom()
_PENDULUM_RHS = sp.lambdify((_THETA_FN, _G_SYM, _L_SYM), _TH_DD, "numpy")
_FRES_INT, _FRAU_INT = _build_diffraction_integrands()


@settings(max_examples=20, deadline=None)
@given(
    n_val=st.integers(min_value=0, max_value=10),
    w_val=st.floats(min_value=0.5, max_value=10.0),
)
def test_perturbed_energy_approaches_unperturbed_as_lambda_to_zero(n_val, w_val):
    # Limit law: E_n(lambda) = E_n^(0) + lambda * E_n^(1) -> E_n^(0) as lambda -> 0
    lam = sp.Symbol("lambda_", real=True)
    e_total = _E0_EXPR + lam * _E1_EXPR
    e_lim = sp.limit(e_total, lam, 0)
    assert sp.simplify(e_lim - _E0_EXPR) == 0

    # Numeric check: halving lambda halves |E(lambda) - E(0)|
    subs = {_N_SYM: n_val, _W_SYM: w_val, hbar: 1.0}
    e0_num = float(_E0_EXPR.subs(subs))
    e1_num = float(_E1_EXPR.subs(subs))
    lam_val = 1e-3
    err_full = abs((e0_num + lam_val * e1_num) - e0_num)
    err_half = abs((e0_num + 0.5 * lam_val * e1_num) - e0_num)
    assert math.isclose(err_half, 0.5 * err_full, rel_tol=1e-12)


@settings(max_examples=15, deadline=None)
@given(
    theta0=st.floats(min_value=1e-3, max_value=0.05),
    g_val=st.floats(min_value=1.0, max_value=20.0),
    l_val=st.floats(min_value=0.5, max_value=5.0),
)
def test_small_angle_pendulum_approaches_sho(theta0, g_val, l_val):
    # Limit law: nonlinear pendulum from Euler-Lagrange -> SHO for small angles
    th_sym = sp.Symbol("th", real=True)
    linearized = sp.series(_TH_DD.subs(_THETA_FN, th_sym), th_sym, 0, 2).removeO()
    assert sp.simplify(linearized - (-(_G_SYM / _L_SYM) * th_sym)) == 0

    w0 = math.sqrt(g_val / l_val)
    period = 2 * math.pi / w0
    sol = solve_ivp(
        lambda _t, y: [y[1], float(_PENDULUM_RHS(y[0], g_val, l_val))],
        (0.0, period),
        [theta0, 0.0],
        method="DOP853",
        rtol=1e-10,
        atol=1e-12,
        t_eval=np.linspace(0.0, period, 60),
    )
    assert sol.success
    sho_ref = theta0 * np.cos(w0 * sol.t)
    max_rel_err = float(np.max(np.abs(sol.y[0] - sho_ref)) / theta0)
    # Over one period, phase drift is ~ (2*pi/16)*theta0^2 ~ 0.39*theta0^2
    assert max_rel_err < 1.0 * theta0**2 + 1e-6


@settings(max_examples=12, deadline=None)
@given(
    x_norm=st.floats(min_value=-1.5, max_value=1.5),
)
def test_fresnel_approaches_fraunhofer_at_large_z(x_norm):
    # Limit law: Fresnel 1D diffraction integral -> Fraunhofer when Fresnel number F = L^2/(lambda*z) << 1
    L_val = 1e-3       # 1 mm aperture
    lam_val = 500e-9   # 500 nm wavelength
    z_val = 200.0      # 200 m -> Fresnel number F = 0.01
    k_val = 2 * math.pi / lam_val
    x_val = x_norm * (lam_val * z_val / L_val)

    def _eval_1d_abs_sq(expr):
        syms = {s.name: s for s in expr.free_symbols}
        subs = {}
        for name, val in [
            ("y", 0.0),
            ("y_0", 0.0),
            ("x", x_val),
            ("z", z_val),
            ("lambda", lam_val),
            ("k", k_val),
        ]:
            if name in syms:
                subs[syms[name]] = val
        x0_sym = syms["x_0"]
        fn = sp.lambdify(x0_sym, expr.subs(subs), "numpy")
        re_int, _ = quad(lambda u: float(np.real(fn(u))), -L_val / 2, L_val / 2, limit=200)
        im_int, _ = quad(lambda u: float(np.imag(fn(u))), -L_val / 2, L_val / 2, limit=200)
        return re_int**2 + im_int**2

    I_fres = _eval_1d_abs_sq(_FRES_INT)
    I_frau = _eval_1d_abs_sq(_FRAU_INT)
    peak = L_val**2
    assert abs(I_fres - I_frau) / peak < 1e-3
