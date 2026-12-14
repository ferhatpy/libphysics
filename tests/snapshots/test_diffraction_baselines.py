"""Phase 5 diffraction intensity regression baselines (Abedin 2005 Fig 6a, 41x41 grid)."""

import math
import os
import pathlib
import sys
import numpy as np
import sympy as sp
from scipy.integrate import quad

from optics.optics import optics

_opt_mod = sys.modules["optics.optics"]
_BASELINES_DIR = pathlib.Path(__file__).parent / "baselines"

# Abedin 2005 Fig 6a parameters (all lengths in mm)
_LX = 2.0
_LY = 2.0
_LAMBDA = 632e-6
_Z = 400.0
_SCREEN_FACTOR = 2.5
_GRID_N = 41


def _screen_axes():
    xs = np.linspace(-_LX * _SCREEN_FACTOR, _LX * _SCREEN_FACTOR, _GRID_N)
    ys = np.linspace(-_LY * _SCREEN_FACTOR, _LY * _SCREEN_FACTOR, _GRID_N)
    return xs, ys


def _efield_prefactor_sq(efield_rhs, x_val=0.0, y_val=0.0):
    # Replace the library's 2D Integral with 1 to isolate the complex prefactor from EField
    pref_expr = efield_rhs.replace(lambda e: isinstance(e, sp.Integral), lambda _: sp.Integer(1))
    syms = {s.name: s for s in pref_expr.free_symbols}
    k_val = 2.0 * math.pi / _LAMBDA
    subs = {}
    for name, val in [
        ("x", x_val),
        ("y", y_val),
        ("z", _Z),
        ("lambda", _LAMBDA),
        ("k", k_val),
    ]:
        if name in syms:
            subs[syms[name]] = val
    pref_val = complex(pref_expr.subs(subs).evalf())
    return abs(pref_val) ** 2


def _compute_fraunhofer_grid():
    # Abedin et al. (2007) Fig 6a setup evaluated via optics("Fraunhofer").diffraction.Fraunhofer
    opt = optics(class_type="Fraunhofer")
    opt.verbose = False
    frau = opt.diffraction.Fraunhofer
    expr = frau.integrand.xreplace({_opt_mod.Uapr: 1, _opt_mod.Eli: 1})
    syms = {s.name: s for s in expr.free_symbols}

    expr_1d = expr.subs({syms["y"]: 0.0, syms["y_0"]: 0.0, syms["lambda"]: _LAMBDA, syms["z"]: _Z})
    x_sym, x0_sym = syms["x"], syms["x_0"]
    integrand_1d = sp.lambdify((x0_sym, x_sym), expr_1d, "numpy")

    xs, ys = _screen_axes()

    def _int_1d(coords, half_L):
        vals = np.empty(len(coords), dtype=np.complex128)
        for idx, c in enumerate(coords):
            re_v, _ = quad(lambda u: float(np.real(integrand_1d(u, c))), -half_L, half_L, limit=200)
            im_v, _ = quad(lambda u: float(np.imag(integrand_1d(u, c))), -half_L, half_L, limit=200)
            vals[idx] = re_v + 1j * im_v
        return vals

    ix = _int_1d(xs, _LX / 2.0)
    iy = _int_1d(ys, _LY / 2.0)
    prefactor_sq = _efield_prefactor_sq(frau.EField.rhs)
    return prefactor_sq * np.outer(np.abs(iy) ** 2, np.abs(ix) ** 2)


def _compute_fresnel_grid():
    # Abedin et al. (2007) Fig 6a setup evaluated via optics("Fresnel").diffraction.Fresnel
    opt = optics(class_type="Fresnel")
    opt.verbose = False
    fres = opt.diffraction.Fresnel
    expr = fres.integrand.xreplace({_opt_mod.Uapr: 1, _opt_mod.Eli: 1})
    syms = {s.name: s for s in expr.free_symbols}

    k_val = 2.0 * math.pi / _LAMBDA
    expr_1d = expr.subs({syms["y"]: 0.0, syms["y_0"]: 0.0, syms["k"]: k_val, syms["z"]: _Z})
    x_sym, x0_sym = syms["x"], syms["x_0"]
    integrand_1d = sp.lambdify((x0_sym, x_sym), expr_1d, "numpy")

    xs, ys = _screen_axes()

    def _int_1d(coords, half_L):
        vals = np.empty(len(coords), dtype=np.complex128)
        for idx, c in enumerate(coords):
            re_v, _ = quad(lambda u: float(np.real(integrand_1d(u, c))), -half_L, half_L, limit=300)
            im_v, _ = quad(lambda u: float(np.imag(integrand_1d(u, c))), -half_L, half_L, limit=300)
            vals[idx] = re_v + 1j * im_v
        return vals

    ix = _int_1d(xs, _LX / 2.0)
    iy = _int_1d(ys, _LY / 2.0)
    prefactor_sq = _efield_prefactor_sq(fres.EField.rhs)
    return prefactor_sq * np.outer(np.abs(iy) ** 2, np.abs(ix) ** 2)


def _check_or_update_baseline(name, data):
    path = _BASELINES_DIR / name
    if os.environ.get("UPDATE_BASELINES") == "1":
        _BASELINES_DIR.mkdir(parents=True, exist_ok=True)
        np.save(path, data)
    expected = np.load(path)
    np.testing.assert_allclose(data, expected, rtol=1e-6, atol=1e-12)


def test_fraunhofer_abedin2005_fig6a_baseline():
    # Regression baseline for Fraunhofer diffraction intensity on 41x41 screen
    grid = _compute_fraunhofer_grid()
    _check_or_update_baseline("fraunhofer_abedin2005_fig6a_41x41.npy", grid)


def test_fresnel_abedin2005_fig6a_baseline():
    # Regression baseline for Fresnel diffraction intensity on 41x41 screen
    grid = _compute_fresnel_grid()
    _check_or_update_baseline("fresnel_abedin2005_fig6a_41x41.npy", grid)
