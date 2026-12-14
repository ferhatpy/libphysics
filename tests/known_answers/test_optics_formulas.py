"""Known answers for ABCD-matrix formulas that mutation testing showed were untested.

Convention (Kloos 2007): ray vector (height, angle), system matrix
[[A, B], [C, D]] with 1/f = -C, principal planes h1 = (1-A)/C, h2 = (1-D)/C.
"""
import contextlib
import io

import sympy as sp

from optics.optics import optics


def abcd():
    with contextlib.redirect_stdout(io.StringIO()):
        return optics().ABCD


def sym(expr, name):
    return next(s for s in expr.free_symbols if s.name == name)


def system(eq):
    """Evaluated 2x2 system matrix of an ``Eq(SM, UnevaluatedExpr(MatMul(...)))``."""
    return sp.Matrix(eq.rhs.doit())


def inverse_f(eq):
    """The right side of an ``Eq(1/f, ...)``."""
    assert eq.lhs == 1 / sym(eq.lhs, "f")
    return eq.rhs


def test_surface_powers():
    # Kloos 2007, Eqs. 1.24-1.25
    A = abcd()
    n, R1, R2 = sym(A.P1.rhs, "n"), sym(A.P1.rhs, "R1"), sym(A.P2.rhs, "R2")
    assert sp.simplify(A.P1.rhs - (n - 1) / R1) == 0
    assert sp.simplify(A.P2.rhs - (1 - n) / R2) == 0


def test_refraction_matrix():
    # Kloos 2007, Eq. 1.17: refraction at a spherical surface of radius R
    n1, n2, R = sp.symbols("n1 n2 R", positive=True)
    M = sp.Matrix(abcd().R(n1, n2, R).rhs.doit())
    assert M == sp.Matrix([[1, 0], [(n1 - n2) / (n2 * R), n1 / n2]])


def test_translation_matrices_to_object_and_image():
    # Free propagation over b (to the image) and g (from the object)
    A = abcd()
    for eq, name in ((A.B, "b"), (A.G, "g")):
        M = sp.Matrix(eq.rhs.doit())
        assert M == sp.Matrix([[1, sym(M, name)], [0, 1]])


def test_imaging_condition_is_zero_B_element():
    # Imaging: the B element of the object-to-image matrix vanishes
    assert abcd().imaging_condition.rhs == 0


def test_generic_principal_planes():
    # Kloos 2007, Eqs. 1.38-1.39
    A = abcd()
    a11, a21, a22 = (sym(A.h1.rhs, "a11"), sym(A.h1.rhs, "a21"), sym(A.h2.rhs, "a22"))
    assert sp.simplify(A.h1.rhs - (1 - a11) / a21) == 0
    assert sp.simplify(A.h2.rhs - (1 - a22) / a21) == 0


def test_thick_lens_focal_length():
    # Lensmaker's equation with thickness (Kloos 2007, Eq. 1.40), and 1/f = -C
    lens = abcd().thick_lens
    inv = inverse_f(lens.f)
    n, R1, R2, t = (sym(inv, s) for s in ("n", "R1", "R2", "t"))
    lensmaker = (n - 1) * (1 / R1 - 1 / R2 + (n - 1) * t / (n * R1 * R2))
    assert sp.simplify(inv - lensmaker) == 0
    assert sp.simplify(inv + system(lens.SM)[1, 0]) == 0


def test_thick_lens_principal_planes_match_system_matrix():
    # h1 = (1-A)/C, h2 = (1-D)/C of the thick-lens matrix (Kloos 2007, Eqs. 1.38-1.39)
    A = abcd()
    lens = A.thick_lens
    M = system(lens.SM)
    f = sym(lens.h1.rhs, "f")
    on_f = {f: -1 / M[1, 0]}
    assert sp.simplify(lens.h1.rhs.subs(on_f) - (1 - M[0, 0]) / M[1, 0]) == 0
    assert sp.simplify(lens.h2.rhs.subs(on_f) - (1 - M[1, 1]) / M[1, 0]) == 0


def test_thin_lens_focal_length():
    # Kloos 2007, Eq. 1.40 with t = 0; also 1/f = -C of the thin-lens matrix
    lens = abcd().thin_lens
    inv = inverse_f(lens.f)
    n, R1, R2 = (sym(inv, s) for s in ("n", "R1", "R2"))
    assert sp.simplify(inv - (n - 1) * (1 / R1 - 1 / R2)) == 0
    M = system(lens.SM)
    assert sp.simplify(inv + M[1, 0]) == 0
    assert M[0, 1] == 0 and sp.simplify(M.det() - 1) == 0  # zero thickness, in air


def test_thin_lens_matrix_power():
    # Kloos 2007, Eq. 1.34: [[1, 0], [-1/f, 1]]
    f = sp.Symbol("f", positive=True)
    assert sp.Matrix(abcd().thin_lens.abcd(f).rhs.doit()) == sp.Matrix([[1, 0], [-1 / f, 1]])


def test_two_lens_system_focal_length():
    # Kloos 2007, Eq. 1.56: 1/f = 1/f1 + 1/f2 - d/(f1 f2), equal to -C of L2 T(d) L1
    tel = abcd().telescope
    inv = inverse_f(tel.f)
    f1, f2, d = (sym(inv, s) for s in ("f1", "f2", "d"))
    assert sp.simplify(inv - (1 / f1 + 1 / f2 - d / (f1 * f2))) == 0
    assert sp.simplify(inv + system(tel.SM)[1, 0]) == 0


def test_telescope_matrix():
    # Kloos 2007, Eq. 1.54: afocal (d = f1 + f2) telescope [[-f2/f1, f1+f2], [0, -f1/f2]]
    f1, f2 = sp.symbols("f1 f2", positive=True)
    M = sp.Matrix(abcd().telescope.abcd().rhs.doit())
    M = M.subs({sym(M, "f1"): f1, sym(M, "f2"): f2})
    assert M == sp.Matrix([[-f2 / f1, f1 + f2], [0, -f1 / f2]])


# ---- compound microscope (Kloos 2007, Sec. 1.7) ----

def test_microscope_tube_length_and_focal_length():
    mic = abcd().microscope
    f1, f2, E = (sym(mic.d.rhs, s) for s in ("f1", "f2", "E"))
    d = sym(mic.d.lhs, "d")
    assert sp.simplify(mic.d.rhs - (f1 + E + f2)) == 0                      # Eq. 1.57
    f_eff = 1 / inverse_f(mic.f).subs(d, mic.d.rhs)                          # Eq. 1.56
    assert sp.simplify(f_eff - (-f1 * f2 / E)) == 0
    assert sp.simplify(mic.f_eff.rhs - (-f1 * f2 / E)) == 0                  # Eq. 1.58


def test_microscope_principal_planes():
    # Doublet: h1 = -f d / f1, h2 = -f d / f2 with d = f1 + E + f2
    mic = abcd().microscope
    f1, f2, E = (sym(mic.d.rhs, s) for s in ("f1", "f2", "E"))
    f, d = -f1 * f2 / E, f1 + E + f2
    assert sp.simplify(mic.h1.rhs - (-f * d / f1)) == 0
    assert sp.simplify(mic.h2.rhs - (-f * d / f2)) == 0


def test_microscope_imaging_condition_and_magnification():
    # With b from the imaging condition, B = 0 and M = A = 1/D (det = 1)
    mic = abcd().microscope
    TM = system(mic.TM)
    b = sym(mic.imaging_condition.lhs, "b")
    d = sym(mic.d.lhs, "d")
    on_image = {d: mic.d.rhs, b: mic.imaging_condition.rhs}
    assert sp.simplify(TM[0, 1].subs(on_image)) == 0
    assert sp.simplify(mic.magnification.rhs - 1 / TM[1, 1]) == 0
    assert sp.simplify((mic.magnification.rhs - TM[0, 0]).subs(on_image)) == 0


def test_microscope_classical_magnification():
    # Kloos 2007, Sec. 1.7: M = -E d_n / (f1 f2)
    M = abcd().microscope.magnification_classical.rhs
    E, d_n, f1, f2 = (sym(M, s) for s in ("E", "d_n", "f1", "f2"))
    assert sp.simplify(M + E * d_n / (f1 * f2)) == 0


def test_thick_lens_matrix_between_principal_planes():
    # Kloos 2007, Eq. 1.34: between its principal planes a thick lens acts as [[1, 0], [-1/f, 1]]
    f = sp.Symbol("f", positive=True)
    assert sp.Matrix(abcd().thick_lens.abcd(f).rhs.doit()) == sp.Matrix([[1, 0], [-1 / f, 1]])


def test_thin_lens_not_in_air_has_no_gap():
    # Kloos 2007, Eq. 1.27: R2 * T(0) * R1, so B = 0, det = n1/n3 and
    # C = -[(n2 - n1)/R1 + (n3 - n2)/R2] / n3
    A = abcd()
    with contextlib.redirect_stdout(io.StringIO()):
        lens = type(A.thin_lens)(A, inair=False)
    M = system(lens.SM)
    n1, n2, n3, R1, R2 = (sym(M, s) for s in ("n_1", "n_2", "n3", "R_1", "R_2"))
    assert M[0, 1] == 0
    assert sp.simplify(M.det() - n1 / n3) == 0
    assert sp.simplify(M[1, 0] + ((n2 - n1) / R1 + (n3 - n2) / R2) / n3) == 0


def test_thin_lens_imaging_equation():
    # Kloos 2007, Eq. 1.50: B = 0 of T(b) L T(g) gives 1/f = 1/g + 1/b
    cond = abcd().thin_lens.imaging_condition
    b, g = sym(cond.rhs, "b"), sym(cond.rhs, "g")
    assert sp.simplify(inverse_f(cond) - (1 / g + 1 / b)) == 0


def test_two_lens_conditions():
    # Kloos 2007, Eq. 1.53: C = 0 (afocal) at d = f1 + f2; B = 0 only at d = 0
    tel = abcd().telescope
    f1, f2 = sym(tel.imaging_condition.rhs, "f1"), sym(tel.imaging_condition.rhs, "f2")
    assert sp.simplify(tel.imaging_condition.rhs - (f1 + f2)) == 0
    assert tel.imaging_condition2.rhs == 0


def test_telescope_outside_air_is_reported_as_not_implemented():
    import pytest
    A = abcd()
    with pytest.raises(NotImplementedError):
        type(A.telescope)(A, inair=False)
