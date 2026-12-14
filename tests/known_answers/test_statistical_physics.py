"""Known-answer tests for the statistical_physics module."""

import sys
import sympy as sp

from statistical_physics.statistical_physics import statistical_mechanics

_stat_mod = sys.modules["statistical_physics.statistical_physics"]


def _fresh_stat(class_type="micro_canonical_discrete_distinguihable"):
    st = statistical_mechanics(class_type=class_type)
    st.verbose = False
    return st


# ---- Two-level system (spin-1/2 paramagnet) ----

def _two_level_subs():
    mu, B = sp.symbols("mu B", real=True, positive=True)
    # Energies: i=1 -> -mu*B, i=2 -> +mu*B
    return mu, B, {
        _stat_mod.g: 1,
        _stat_mod.engF: mu * B * (2 * _stat_mod.i - 3),
        _stat_mod.j: 1,
        _stat_mod.n: 2,
    }


def test_two_level_partition_function():
    # Schroeder, Thermal Physics, Sec. 6.1: Z = 2*cosh(mu*B / (k_B*T))
    st = _fresh_stat("micro_canonical_discrete_distinguihable")
    mu, B, subs = _two_level_subs()
    got = sp.simplify(st.Zsp.xreplace(subs).rhs.doit())
    expected = 2 * sp.cosh(mu * B / (_stat_mod.kB * _stat_mod.T))
    assert sp.simplify(got.rewrite(sp.exp) - expected.rewrite(sp.exp)) == 0


def test_two_level_mean_energy():
    # Schroeder, Thermal Physics, Sec. 6.2: U = -N*mu*B*tanh(mu*B / (k_B*T))
    st = _fresh_stat("micro_canonical_discrete_distinguihable")
    mu, B, subs = _two_level_subs()
    got = sp.simplify(st.U.xreplace(subs).rhs.doit())
    expected = -_stat_mod.N * mu * B * sp.tanh(mu * B / (_stat_mod.kB * _stat_mod.T))
    assert sp.simplify(got.rewrite(sp.exp) - expected.rewrite(sp.exp)) == 0


def test_two_level_helmholtz_free_energy():
    # Schroeder, Thermal Physics, Sec. 6.5: F = -N*k_B*T*ln(2*cosh(mu*B / (k_B*T)))
    st = _fresh_stat("micro_canonical_discrete_distinguihable")
    mu, B, subs = _two_level_subs()
    got = sp.simplify(st.F.xreplace(subs).rhs.doit())
    expected = -_stat_mod.N * _stat_mod.kB * _stat_mod.T * sp.log(
        2 * sp.cosh(mu * B / (_stat_mod.kB * _stat_mod.T))
    )
    assert sp.simplify(got.rewrite(sp.exp) - expected.rewrite(sp.exp)) == 0


def test_two_level_heat_capacity():
    # Schroeder, Thermal Physics, Sec. 6.2: C_v = N*k_B*(mu*B/(k_B*T))^2 * sech^2(mu*B/(k_B*T))
    st = _fresh_stat("micro_canonical_discrete_distinguihable")
    mu, B, subs = _two_level_subs()
    got = sp.simplify(st.Cv.xreplace(subs).rhs.doit())
    x = mu * B / (_stat_mod.kB * _stat_mod.T)
    expected = _stat_mod.N * _stat_mod.kB * x**2 / sp.cosh(x) ** 2
    assert sp.simplify(got.rewrite(sp.exp) - expected.rewrite(sp.exp)) == 0


def test_two_level_magnetization():
    # Schroeder, Thermal Physics, Sec. 6.2: M = N*mu*tanh(mu*B / (k_B*T))
    st = _fresh_stat("micro_canonical_discrete_distinguihable")
    mu = sp.Symbol("mu", real=True, positive=True)
    subs_libB = {
        _stat_mod.g: 1,
        _stat_mod.engF: mu * _stat_mod.B * (2 * _stat_mod.i - 3),
        _stat_mod.j: 1,
        _stat_mod.n: 2,
    }
    got = sp.simplify(st.M.xreplace(subs_libB).rhs.doit())
    expected = _stat_mod.N * mu * sp.tanh(mu * _stat_mod.B / (_stat_mod.kB * _stat_mod.T))
    assert sp.simplify(got.rewrite(sp.exp) - expected.rewrite(sp.exp)) == 0


# ---- 1D Quantum harmonic oscillator array ----

def test_1d_qho_array_partition_function():
    # Schroeder, Thermal Physics, Sec. 6.2 (Einstein solid): Z_1 = 1 / (2*sinh(h*nu/(2*k_B*T)))
    import math
    import mpmath as mp

    st = statistical_mechanics(
        class_type="micro_canonical_discrete_distinguihable", numeric=True
    )
    st.verbose = False
    h_nu = 1.5
    T_val = 2.3
    got = float(st.Zsp(engF=lambda i: (i + 0.5) * h_nu, g=lambda i: 1, T=T_val, j=0, n=mp.inf, kB=1.0))
    expected = 1.0 / (2.0 * math.sinh(h_nu / (2.0 * T_val)))
    assert math.isclose(got, expected, rel_tol=1e-10)


def test_1d_qho_array_mean_energy():
    # Schroeder, Thermal Physics, Sec. 6.2: U = N*h*nu*(1/2 + 1/(exp(h*nu/(k_B*T)) - 1))
    import math
    import mpmath as mp

    st = statistical_mechanics(
        class_type="micro_canonical_discrete_distinguihable", numeric=True
    )
    st.verbose = False
    h_nu = 1.5
    T_val = 2.3
    N_val = 5
    got = float(
        st.U(
            engF=lambda i: (i + 0.5) * h_nu,
            g=lambda i: 1,
            T=T_val,
            j=0,
            n=mp.inf,
            kB=1.0,
            N=N_val,
            point=T_val,
        )
    )
    expected = N_val * h_nu * (0.5 + 1.0 / (math.exp(h_nu / T_val) - 1.0))
    assert math.isclose(got, expected, rel_tol=1e-9)


# ---- Monatomic ideal gas ----

def test_monatomic_ideal_gas_partition_function_and_energy():
    # Schroeder, Thermal Physics, Sec. 6.7: Z_1 = V*(2*pi*m*k_B*T/h^2)^(3/2), U = (3/2)*N*k_B*T
    st = _fresh_stat("micro_canonical_continuous_indistinguihable")
    V_pos = sp.Symbol("V", real=True, positive=True)
    dos = (
        4
        * _stat_mod.m
        * sp.pi
        * V_pos
        * (2 * _stat_mod.m * _stat_mod.eng) ** sp.Rational(1, 2)
        / _stat_mod.h**3
    )
    subs = {_stat_mod.g: dos, _stat_mod.engF: _stat_mod.eng}

    z_got = sp.simplify(st.Zsp.xreplace(subs).rhs.doit())
    z_expected = V_pos * (2 * sp.pi * _stat_mod.m * _stat_mod.kB * _stat_mod.T / _stat_mod.h**2) ** sp.Rational(3, 2)
    assert sp.simplify(z_got / z_expected - 1) == 0

    u_got = sp.simplify(st.U.xreplace(subs).rhs.doit())
    u_expected = sp.Rational(3, 2) * _stat_mod.N * _stat_mod.kB * _stat_mod.T
    assert sp.simplify(u_got - u_expected) == 0
