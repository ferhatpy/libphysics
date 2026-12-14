"""Known-answer tests for the methods module."""

import sys
import pytest
import sympy as sp

from methods.methods import methods

_meth_mod = sys.modules["methods.methods"]


def _fresh_meth():
    m = methods()
    m.verbose = False
    return m


def test_definite_integral_x_exp_neg_x():
    # Gradshteyn & Ryzhik, 3.351.3: integral_0^oo x * exp(-x) dx = Gamma(2) = 1
    m = _fresh_meth()
    got = m.defintegrals.xexp.rhs.doit()
    assert sp.simplify(got - 1) == 0


@pytest.mark.parametrize(
    "attr, integrand_fn",
    [
        ("sin", sp.sin),
        ("cos", sp.cos),
        ("tan", sp.tan),
        ("sinh", sp.sinh),
        ("cosh", sp.cosh),
        ("exp", sp.exp),
    ],
)
def test_indefinite_integrals_differentiate_back(attr, integrand_fn):
    # CRC Standard Mathematical Tables: d/dx (integral f(x) dx) = f(x)
    m = _fresh_meth()
    expr = getattr(m.integrals, attr).rhs
    x_sym = list(expr.free_symbols)[0]
    assert sp.simplify(sp.diff(expr, x_sym) - integrand_fn(x_sym)) == 0


def test_indefinite_integral_csc():
    # CRC Standard Mathematical Tables: d/dx (integral csc(x) dx) = csc(x)
    m = _fresh_meth()
    expr = m.integrals.csc.rhs
    x_sym = list(expr.free_symbols)[0]
    assert sp.simplify(sp.diff(expr, x_sym) - sp.csc(x_sym)) == 0


def test_defintegrals_csch():
    # CRC Standard Mathematical Tables: d/dx (integral csch(x) dx) = csch(x)
    m = _fresh_meth()
    expr = m.defintegrals.csch.rhs
    x_sym = list(expr.free_symbols)[0]
    assert sp.simplify((sp.diff(expr, x_sym) - sp.csch(x_sym)).rewrite(sp.exp)) == 0


def test_derivatives_chain_rule():
    # Arfken, Mathematical Methods for Physicists, Ch. 1: chain rule for sin(x^2), cosh(x^2)
    m = _fresh_meth()
    x_sym = _meth_mod.x
    u_func = _meth_mod.u

    got_sin = m.derivatives.sin.rhs.replace(u_func, x_sym**2).doit()
    assert sp.simplify(got_sin - 2 * x_sym * sp.cos(x_sym**2)) == 0

    got_cosh = m.derivatives.cosh.rhs.replace(u_func, x_sym**2).doit()
    assert sp.simplify(got_cosh - 2 * x_sym * sp.sinh(x_sym**2)) == 0


def test_laplace_transform_exponential():
    # Arfken, Mathematical Methods for Physicists, Ch. 20: L{exp(-a*t)} = 1 / (s + a) for Re(s) > -a
    m = _fresh_meth()
    a, s, t = sp.symbols("a s t", positive=True)
    got = m.Laplace_transform(sp.exp(-a * t), s, t).doit()
    if isinstance(got, sp.Piecewise):
        got = got.args[0][0]
    assert sp.simplify(got - 1 / (s + a)) == 0


def test_vector_bac_cab_identity():
    # Griffiths, Introduction to Electrodynamics, Eq. 1.17: A x (B x C) = B(A.C) - C(A.B)
    m = _fresh_meth()
    got = m.triple_vector_product.rhs
    expected = m.vB * m.vA.dot(m.vC) - m.vC * m.vA.dot(m.vB)
    assert sp.simplify(got - expected) == sp.vector.Vector.zero


def test_spherical_harmonics_low_orders():
    # Griffiths QM 2e, Table 4.3: Y_0^0 = 1/(2*sqrt(pi)), Y_1^0 = sqrt(3/(4*pi))*cos(theta)
    m = _fresh_meth()
    table = m.Ynms.Table(ns=range(2), ms=range(2))
    by_lhs = {eq.lhs: eq.rhs for eq in table}

    y00_key = [k for k in by_lhs if k.args[:2] == (0, 0)][0]
    assert sp.simplify(by_lhs[y00_key] - 1 / (2 * sp.sqrt(sp.pi))) == 0

    y10_key = [k for k in by_lhs if k.args[:2] == (1, 0)][0]
    theta_sym = y10_key.args[2]
    expected_y10 = sp.sqrt(3 / (4 * sp.pi)) * sp.cos(theta_sym)
    assert sp.simplify(by_lhs[y10_key] - expected_y10) == 0
