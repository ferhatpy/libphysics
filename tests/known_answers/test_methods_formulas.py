"""Known answers for methods formulas that mutation testing showed were untested."""
import contextlib
import io

import sympy as sp

from methods.methods import methods


def test_definite_integral_x_exp_shown_matches_computed():
    # Gradshteyn & Ryzhik 3.351.3: integral_0^oo x e^(-x) dx = 1; the displayed
    # integral (left side) must be the one that was computed (right side)
    with contextlib.redirect_stdout(io.StringIO()):
        eq = methods().defintegrals.xexp
    assert eq.rhs.doit() == 1
    assert eq.lhs.doit() == eq.rhs.doit()
