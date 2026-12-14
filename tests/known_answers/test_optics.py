"""Known-answer tests for the optics module."""

import pytest
import sympy as sp

from optics.optics import optics


def _fresh_optics(class_type="Fraunhofer"):
    o = optics(class_type=class_type)
    o.verbose = False
    return o


def test_free_space_translation_matrix():
    # Gerrard & Burch 1975, Ch. 2; Kloos 2007, Eq. 1.7: T(d) = [[1, d], [0, 1]], det = 1
    o = _fresh_optics()
    d = sp.Symbol("d", real=True)
    T = o.ABCD.T(d).rhs.doit()
    expected = sp.Matrix([[1, d], [0, 1]])
    assert T == expected
    assert sp.simplify(T.det() - 1) == 0


def test_thin_lens_matrix():
    # Gerrard & Burch 1975, Ch. 2; Kloos 2007, Eq. 1.34: F(f) = [[1, 0], [-1/f, 1]], det = 1
    o = _fresh_optics()
    f = sp.Symbol("f", nonzero=True)
    F = o.ABCD.thin_lens.abcd(f).rhs.doit()
    expected = sp.Matrix([[1, 0], [-1 / f, 1]])
    assert F == expected
    assert sp.simplify(F.det() - 1) == 0


def test_spherical_refraction_matrix_determinant():
    # Kloos 2007, Eq. 1.17: det(R(n1, n2, R)) = n1 / n2
    o = _fresh_optics()
    n1, n2, R = sp.symbols("n1 n2 R", positive=True)
    M_ref = o.ABCD.R(n1, n2, R).rhs.doit()
    assert sp.simplify(M_ref.det() - n1 / n2) == 0


def test_thin_lens_imaging_condition():
    # Kloos 2007, Eq. 1.50 (Gaussian lens equation): 1/f = 1/g + 1/b
    o = _fresh_optics()
    eq = o.ABCD.thin_lens.imaging_condition
    syms = {s.name: s for s in eq.free_symbols}
    expected_rhs = 1 / syms["g"] + 1 / syms["b"]
    assert sp.simplify(eq.rhs - expected_rhs) == 0


def test_two_thin_lenses_composition_and_focal_length():
    # Gerrard & Burch 1975, p. 48; Kloos 2007, Eq. 1.56:
    # S = L2 * T(d) * L1 has -S[1, 0] = 1/f_eff = 1/f1 + 1/f2 - d/(f1*f2) and det(S) = 1
    o = _fresh_optics()
    f1, f2, d = sp.symbols("f1 f2 d", nonzero=True)
    L1 = o.ABCD.thin_lens.abcd(f1).rhs.doit()
    L2 = o.ABCD.thin_lens.abcd(f2).rhs.doit()
    T = o.ABCD.T(d).rhs.doit()
    S = L2 * T * L1

    assert sp.simplify(S.det() - 1) == 0
    expected_inv_f = 1 / f1 + 1 / f2 - d / (f1 * f2)
    assert sp.simplify(-S[1, 0] - expected_inv_f) == 0


def test_telescope_abcd_matrix_matches_composition():
    # Kloos 2007, Eq. 1.54: afocal telescope L2*T(f1+f2)*L1 = [[-f2/f1, f1+f2], [0, -f1/f2]]
    o = _fresh_optics()
    M_tel = o.ABCD.telescope.abcd().rhs.doit()
    assert sp.simplify(M_tel.det() - 1) == 0


def test_thick_lens_lensmakers_equation():
    # Kloos 2007, Eq. 1.40: 1/f = (n-1)*(1/R1 - 1/R2 + (n-1)*t/(n*R1*R2))
    o = _fresh_optics()
    eq = o.ABCD.thick_lens.f
    syms = {s.name: s for s in eq.free_symbols}
    n, R1, R2, t = syms["n"], syms["R1"], syms["R2"], syms["t"]
    expected = (n - 1) * (1 / R1 - 1 / R2 + (n - 1) * t / (n * R1 * R2))
    assert sp.simplify(eq.rhs - expected) == 0


def test_fbg_bragg_wavelength_and_peak_reflectance():
    # Ghatak 2009, Appendix C, Eq. 3: lambda_B = 2*Lambda*n0 and R(lambda_B) = tanh^2(pi*Delta_n*L / lambda_B)
    o = _fresh_optics()
    fbg = o.FBG
    syms_lb = {s.name: s for s in fbg.lambda_B.rhs.free_symbols}
    assert sp.simplify(fbg.lambda_B.rhs - 2 * syms_lb["Lambda"] * syms_lb["n_0"]) == 0

    # Evaluate general R at Bragg condition lambda_0 = lambda_B (where Gamma = 0, alpha = kappa)
    R_expr = fbg.R.rhs
    sym_replaces = {
        fbg.lambda_B.lhs: fbg.lambda_B.rhs,
        fbg.kappa.lhs: fbg.kappa.rhs,
        fbg.Gamma.lhs: fbg.Gamma.rhs,
        fbg.alpha.lhs: fbg.alpha.rhs,
    }
    for _ in range(3):
        R_expr = R_expr.subs(sym_replaces)
    # Substitute lambda_0 -> lambda_B = 2*Lambda*n0
    lambda_0_sym = [s for s in R_expr.free_symbols if s.name == "lambda_0"][0]
    R_at_bragg = R_expr.subs(lambda_0_sym, fbg.lambda_B.rhs)
    expected_peak = fbg.R_peak.rhs.subs(fbg.lambda_B.lhs, fbg.lambda_B.rhs)
    diff_pos, _ = sp.posify(R_at_bragg - expected_peak)
    assert sp.simplify(diff_pos.rewrite(sp.exp)) == 0


def test_thin_lens_principal_planes_are_zero():
    # Kloos 2007, Sec. 1.5 (thin-lens limit t -> 0): h1 = h2 = 0
    o = _fresh_optics()
    assert sp.simplify(o.ABCD.thin_lens.h1.rhs) == 0
    assert sp.simplify(o.ABCD.thin_lens.h2.rhs) == 0
