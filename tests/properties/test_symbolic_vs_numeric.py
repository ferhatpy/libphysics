"""Property tests comparing lambdified symbolic library results against SciPy/mpmath."""

import math
import sys
import mpmath as mp
import numpy as np
import sympy as sp
from hypothesis import given, settings, strategies as st
from sympy.physics.quantum.constants import hbar

from optics.optics import optics
from quantum_mechanics.quantum_mechanics import quantum_mechanics
from statistical_physics.statistical_physics import statistical_mechanics

_stat_mod = sys.modules["statistical_physics.statistical_physics"]


@settings(max_examples=15, deadline=None)
@given(
    n_val=st.integers(min_value=0, max_value=5),
    x_val=st.floats(min_value=-3.0, max_value=3.0),
    m_val=st.floats(min_value=0.5, max_value=3.0),
    w_val=st.floats(min_value=0.5, max_value=3.0),
)
def test_qho_wavefunction_lambdify_vs_mpmath(n_val, x_val, m_val, w_val):
    # Symbolic vs numeric: lambdify(qm.qho.psix) matches independent mpmath Hermite evaluation
    qm = quantum_mechanics("position_space")
    qm.verbose = False
    psi_expr = qm.qho.psix(n_val).rhs.subs(hbar, 1.0)
    syms = {s.name: s for s in psi_expr.free_symbols}
    fn = sp.lambdify((syms["x"], syms["m"], syms["w"]), psi_expr, "numpy")
    got = float(fn(x_val, m_val, w_val))

    # Independent mpmath reference: (m*w/pi)^(1/4) / sqrt(2^n n!) * H_n(xi) * exp(-xi^2/2)
    xi = mp.sqrt(m_val * w_val) * x_val
    ref = float(
        (m_val * w_val / mp.pi) ** 0.25
        / mp.sqrt((2**n_val) * mp.factorial(n_val))
        * mp.hermite(n_val, xi)
        * mp.exp(-(xi**2) / 2)
    )
    assert math.isclose(got, ref, rel_tol=1e-11, abs_tol=1e-12)


@settings(max_examples=15, deadline=None)
@given(
    mu_val=st.floats(min_value=0.2, max_value=3.0),
    B_val=st.floats(min_value=0.2, max_value=3.0),
    T_val=st.floats(min_value=0.5, max_value=10.0),
)
def test_two_level_thermodynamics_symbolic_vs_numeric(mu_val, B_val, T_val):
    # Symbolic vs numeric: lambdified symbolic Zsp & U match numeric mpmath engine
    st_sym = statistical_mechanics("micro_canonical_discrete_distinguihable", numeric=False)
    st_sym.verbose = False
    mu, B = sp.symbols("mu B", real=True, positive=True)
    subs = {
        _stat_mod.g: 1,
        _stat_mod.engF: mu * B * (2 * _stat_mod.i - 3),
        _stat_mod.j: 1,
        _stat_mod.n: 2,
    }
    z_sym_expr = st_sym.Zsp.xreplace(subs).rhs.doit().subs({_stat_mod.kB: 1})
    u_sym_expr = st_sym.U.xreplace(subs).rhs.doit().subs({_stat_mod.kB: 1, _stat_mod.N: 1})

    z_fn = sp.lambdify((mu, B, _stat_mod.T), z_sym_expr, "numpy")
    u_fn = sp.lambdify((mu, B, _stat_mod.T), u_sym_expr, "numpy")

    st_num = statistical_mechanics("micro_canonical_discrete_distinguihable", numeric=True)
    st_num.verbose = False
    eng_fn = lambda i: mu_val * B_val * (2 * i - 3)
    z_num = float(st_num.Zsp(engF=eng_fn, g=lambda i: 1, T=T_val, j=1, n=2, kB=1.0))
    u_num = float(st_num.U(engF=eng_fn, g=lambda i: 1, T=T_val, j=1, n=2, kB=1.0, N=1, point=T_val))

    assert math.isclose(float(z_fn(mu_val, B_val, T_val)), z_num, rel_tol=1e-10)
    assert math.isclose(float(u_fn(mu_val, B_val, T_val)), u_num, rel_tol=1e-8)


@settings(max_examples=15, deadline=None)
@given(
    delta_n=st.floats(min_value=1e-4, max_value=1e-2),
    period_um=st.floats(min_value=0.3, max_value=0.8),
    n0_val=st.floats(min_value=1.4, max_value=3.5),
    detuning_frac=st.floats(min_value=-0.05, max_value=0.05),
)
def test_fbg_reflectance_lambdify_vs_mpmath(delta_n, period_um, n0_val, detuning_frac):
    # Symbolic vs numeric: lambdified FBG reflectance R matches direct complex mpmath calculation
    opt = optics()
    opt.verbose = False
    fbg = opt.FBG
    R_expr = fbg.R.rhs
    sym_replaces = {
        fbg.lambda_B.lhs: fbg.lambda_B.rhs,
        fbg.kappa.lhs: fbg.kappa.rhs,
        fbg.Gamma.lhs: fbg.Gamma.rhs,
        fbg.alpha.lhs: fbg.alpha.rhs,
    }
    for _ in range(3):
        R_expr = R_expr.subs(sym_replaces)

    syms = {s.name: s for s in R_expr.free_symbols}
    L_val = 200.0 * period_um * 1e-6
    lam_period = period_um * 1e-6
    lam_B = 2.0 * lam_period * n0_val
    lam_0 = lam_B * (1.0 + detuning_frac)

    R_fn = sp.lambdify(
        (syms["Delta_n"], syms["Lambda"], syms["n_0"], syms["L"], syms["lambda_0"]),
        R_expr,
        [{"sqrt": np.lib.scimath.sqrt}, "numpy"],
    )
    got = complex(R_fn(delta_n, lam_period, n0_val, L_val, lam_0))

    # Independent mpmath evaluation
    kappa_m = mp.pi * delta_n / lam_0
    gamma_m = 4 * mp.pi * n0_val * (1 / lam_0 - 1 / lam_B)
    alpha_m = mp.sqrt(kappa_m**2 - gamma_m**2 / 4)
    ref = complex(
        kappa_m**2 * mp.sinh(alpha_m * L_val) ** 2
        / (kappa_m**2 * mp.cosh(alpha_m * L_val) ** 2 - gamma_m**2 / 4)
    )

    assert abs(got.imag) < 1e-10
    assert math.isclose(got.real, ref.real, rel_tol=1e-9, abs_tol=1e-12)
    assert 0.0 <= got.real <= 1.0 + 1e-12
