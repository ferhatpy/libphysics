"""Dimensional analysis of the formularies.

Every formula (an ``Eq`` attribute, or a lambda returning one, anywhere inside a
branch object) whose symbols all have a known dimension below is checked: both
sides, every term of a sum, and every exponent / function argument must be
consistent. Formulas that use an unmapped symbol (operators, kets, generic
functions, ...) are skipped, and each test asserts a minimum number of checked
formulas so coverage cannot silently drop to zero.
"""
import contextlib
import importlib
import io

import pytest
import sympy as sp
from sympy.core.function import AppliedUndef
from sympy.physics.quantum import Operator

# Base dimensions: mass, length, time, charge, temperature.
M, L, T, Q, K = sp.symbols("M L T Q K", positive=True)
ENERGY = M * L**2 / T**2
FORCE = M * L / T**2
ACTION = ENERGY * T
EPS0 = Q**2 * T**2 / (M * L**3)
BASE = {M, L, T, Q, K}


class Unmapped(Exception):
    """The expression contains something we have no dimension for."""


class DimensionMismatch(Exception):
    pass


def same(d1, d2):
    return sp.simplify(sp.S(d1) / d2) == 1


def dim(expr, table):
    """Dimension of ``expr`` as a product of powers of M, L, T, Q, K."""
    if isinstance(expr, sp.Number) or expr in (sp.pi, sp.E, sp.I, sp.oo, -sp.oo):
        return sp.S.One
    if isinstance(expr, sp.Symbol):
        if expr.name not in table:
            raise Unmapped(expr.name)
        return sp.S(table[expr.name])
    if type(expr).__name__ == "HBar":  # sympy.physics.quantum.constants.hbar
        return sp.S(table["hbar"])
    if isinstance(expr, AppliedUndef):
        name = expr.func.__name__
        if name not in table:
            raise Unmapped(name)
        return sp.S(table[name])
    if isinstance(expr, sp.Eq):  # chained definition, e.g. Eq(a_mu, Eq(formula, a_0*...))
        dl, dr = dim(expr.lhs, table), dim(expr.rhs, table)
        if not same(dl, dr):
            raise DimensionMismatch(f"[{dl}] != [{dr}] in {expr}")
        return dl
    if isinstance(expr, sp.Add):
        dims = [dim(a, table) for a in expr.args]
        for d in dims[1:]:
            if not same(d, dims[0]):
                raise DimensionMismatch(f"sum of [{dims[0]}] and [{d}] in {expr}")
        return dims[0]
    if isinstance(expr, sp.Mul):
        out = sp.S.One
        for a in expr.args:
            out *= dim(a, table)
        return out
    if isinstance(expr, sp.Pow):
        base, exp = expr.args
        dexp = dim(exp, table)
        if not same(dexp, 1):
            raise DimensionMismatch(f"exponent with dimension [{dexp}] in {expr}")
        dbase = dim(base, table)
        if same(dbase, 1):
            return sp.S.One
        if not exp.is_number:
            raise Unmapped(f"symbolic power of a dimensional base: {expr}")
        return dbase**exp
    if isinstance(expr, sp.Derivative):
        out = dim(expr.expr, table)
        for var, count in expr.variable_count:
            out /= dim(var, table) ** count
        return out
    if isinstance(expr, sp.Integral):
        out = dim(expr.function, table)
        for lim in expr.limits:
            var = lim[0]
            for bound in lim[1:]:
                if bound != 0 and not bound.has(sp.oo) and not same(dim(bound, table), dim(var, table)):
                    raise DimensionMismatch(f"integration limit {bound} vs variable {var}")
            out *= dim(var, table)
        return out
    if isinstance(expr, sp.Sum):
        for lim in expr.limits:
            for part in lim:
                if not part.has(sp.oo) and not same(dim(part, table), 1):
                    raise DimensionMismatch(f"summation index/limit {part} is not dimensionless")
        return dim(expr.function, table)
    if isinstance(expr, (sp.Abs, sp.conjugate, sp.re, sp.im)):
        return dim(expr.args[0], table)
    if isinstance(expr, sp.DiracDelta):
        return 1 / dim(expr.args[0], table)
    if isinstance(expr, sp.Function):  # exp, sin, log, cosh, factorial, laguerre, ...
        for a in expr.args:
            d = dim(a, table)
            if not same(d, 1):
                raise DimensionMismatch(f"argument with dimension [{d}] in {expr}")
        return sp.S.One
    raise Unmapped(type(expr).__name__)


def check_eq(eq, table):
    """Raise DimensionMismatch if the two sides of ``eq`` disagree."""
    lhs, rhs = eq.lhs, eq.rhs
    if isinstance(rhs, sp.MatrixBase) or isinstance(lhs, sp.MatrixBase):
        raise Unmapped("matrix")  # ray matrices are checked separately
    dl, dr = dim(lhs, table), dim(rhs, table)
    if lhs != 0 and rhs != 0 and not same(dl, dr):  # 0 fits any dimension
        raise DimensionMismatch(f"lhs [{dl}] != rhs [{dr}]")


RAY_PATTERN = sp.Matrix([[1, L], [1 / L, 1]])  # ray vector (height, angle)
GHATAK_PATTERN = sp.Matrix([[1, 1 / L], [L, 1]])  # Ghatak orders it (angle, height)


def check_ray_matrix(eq, table, pattern=RAY_PATTERN):
    """A 2x2 ray-transfer matrix must have the dimensions of ``pattern``."""
    mat = eq.rhs
    if isinstance(mat, sp.UnevaluatedExpr):
        mat = mat.args[0]
    if not (isinstance(mat, sp.MatrixBase) and mat.shape == (2, 2)):
        raise Unmapped("not a 2x2 matrix")
    for entry, want in zip(mat, pattern):
        if entry != 0 and not same(dim(entry, table), want):
            raise DimensionMismatch(f"entry {entry} has [{dim(entry, table)}], want [{want}]")


PKGS = ("mechanics", "quantum_mechanics", "statistical_physics", "optics",
        "nuclear_physics", "libreflection")


def formulas(obj, path="", seen=None, depth=0):
    """Yield (path, Eq) for every formula reachable from a branch object."""
    seen = set() if seen is None else seen
    if id(obj) in seen or depth > 3:
        return
    seen.add(id(obj))
    for key, val in list(vars(obj).items()):
        if key.startswith("_"):
            continue
        if callable(val) and getattr(val, "__name__", "") == "<lambda>":
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    val = val()
            except Exception:  # lambdas without usable defaults
                continue
        if isinstance(val, sp.Eq):
            yield f"{path}.{key}", val
        elif hasattr(val, "__dict__") and (type(val).__module__ or "").split(".")[0] in PKGS:
            yield from formulas(val, f"{path}.{key}", seen, depth + 1)


def make(modname, cls, *args):
    with contextlib.redirect_stdout(io.StringIO()):
        return getattr(importlib.import_module(modname), cls)(*args)


def run_checks(obj, table, overrides=None, check=check_eq):
    """Return (checked paths, {path: mismatch message}).

    ``overrides`` maps a formula path to extra table entries, for a symbol that
    means something else in that one formula.
    """
    checked, bad = [], {}
    for path, eq in formulas(obj):
        try:
            check(eq, {**table, **(overrides or {}).get(path, {})})
        except Unmapped:
            continue
        except DimensionMismatch as err:
            bad[path] = str(err)
        checked.append(path)
    return checked, bad


# ---------------------------------------------------------------- tables
SI = dict(hbar=ACTION, m=M, t=T, x=L, y=L, z=L, r=L, w=1 / T, omega=1 / T)
PSI1, PSI3 = L ** sp.Rational(-1, 2), L ** sp.Rational(-3, 2)  # 1D and 3D wavefunctions

MECHANICS = {**SI, "A": L / T**2, "F": FORCE, "F0": FORCE, "H": ENERGY, "T": ENERGY,
             "U": ENERGY, "W": ENERGY, "V": ENERGY, "a": L / T**2, "beta": 1 / T,
             "gamma": M / T, "k": M / T**2, "p": M * L / T, "tau": T, "v": L / T,
             "w0": 1 / T, "x_f": L, "x_i": L}
MECHANICS_OVERRIDES = {".oscillator.driven_oscillator3": {"gamma": 1 / T}}

QM = {**SI, "m_e": M, "m_N": M, "e": Q, "varepsilon_0": EPS0, "Z": 1, "n": 1, "l": 1,
      "j": 1, "i": 1, "a": L, "E": ENERGY, "E_n": ENERGY, "En": ENERGY, "V_0": ENERGY,
      "V": ENERGY, "V(x)": ENERGY, "V(r)": ENERGY, "alpha": ENERGY * L, "k": 1 / L,
      "p": M * L / T, "Px": M * L / T, "a_0": L, "a_mu": L, "theta": 1, "phi": 1,
      "c_n": 1, "xi": 1, "q": 1, "gamma": 1, "psi_n": PSI1, "psi_n(x)": PSI1,
      "psi(x)": PSI1, "R_nl": PSI3, "psi_nlm": PSI3}
QM_OVERRIDES = {".hydrogen.psi": {"m": 1},              # m is the magnetic quantum number
                ".hydrogen.R_nl_sy": {"r": 1, "R_nl": 1},  # atomic units
                ".hydrogen.E_nZ_sy": {"En": 1}}

STAT = {"k_B": ENERGY / K, "T": K, "N": 1, "n": 1, "i": 1, "j": 1, "g": 1,
        "varepsilon": ENERGY, "Z_sp": 1, "Z_N": 1, "U": ENERGY, "F": ENERGY,
        "S": ENERGY / K, "C_v": ENERGY / K, "M": 1, "h": ACTION, "m": M, "V": L**3}

OPTICS = {"f": L, "f1": L, "f2": L, "f_eff": L, "d": L, "t": L, "L": L, "R1": L, "R2": L,
          "R_1": L, "R_2": L, "R": L, "n": 1, "n1": 1, "n2": 1, "n_0": 1, "n_1": 1, "n_2": 1,
          "P": 1 / L, "P1": 1 / L, "P2": 1 / L, "P_1": 1 / L, "P_2": 1 / L, "h1": L, "h2": L,
          "lambda": L, "lambda_0": L, "lambda_B": L, "lambda_1": L, "lambda_2": L,
          "Lambda": L, "kappa": 1 / L, "Delta_n": 1, "k": 1 / L, "x": L, "y": L, "z": L,
          "x_0max": L, "x_0min": L, "y_0max": L, "y_0min": L, "x_1": L, "x_2": L, "x_s": L,
          "y_s": L, "z_s": L, "y_in": L, "y_out": L, "alpha_1": 1, "alpha_2": 1,
          "beta_in": 1, "beta_out": 1, "m": 1, "R_peak": 1, "Gamma": 1 / L, "d_n": L}
OPTICS_OVERRIDES = {  # Ghatak's lambda is the ray's optical direction cosine, not a wavelength
    ".ABCD_Ghatak.lambda1": {"lambda_1": 1}, ".ABCD_Ghatak.lambda2": {"lambda_2": 1}}


# ---------------------------------------------------------------- tests
CASES = [  # (id, module, class, class_type, table, overrides, minimum checked)
    ("mechanics-scalar", "mechanics.mechanics", "mechanics", "scalar", MECHANICS, MECHANICS_OVERRIDES, 25),
    ("mechanics-analytical", "mechanics.mechanics", "mechanics", "analytical", MECHANICS, MECHANICS_OVERRIDES, 9),
    ("quantum-mechanics", "quantum_mechanics.quantum_mechanics", "quantum_mechanics", "position_space", QM, QM_OVERRIDES, 18),
    ("stat-discrete-dist", "statistical_physics.statistical_physics", "statistical_mechanics",
     "micro_canonical_discrete_distinguihable", STAT, {}, 8),
    ("stat-discrete-indist", "statistical_physics.statistical_physics", "statistical_mechanics",
     "micro_canonical_discrete_indistinguihable", STAT, {}, 8),
    # g is a density of states (per unit energy) in the continuous case.
    ("stat-continuous", "statistical_physics.statistical_physics", "statistical_mechanics",
     "micro_canonical_continuous_indistinguihable", {**STAT, "g": 1 / ENERGY}, {}, 6),
    ("optics", "optics.optics", "optics", None, OPTICS, OPTICS_OVERRIDES, 28),
]


@pytest.mark.parametrize("modname, cls, class_type, table, overrides, minimum",
                         [pytest.param(*c[1:], id=c[0]) for c in CASES])
def test_formula_dimensions(modname, cls, class_type, table, overrides, minimum):
    obj = make(modname, cls, *([class_type] if class_type else []))
    checked, bad = run_checks(obj, table, overrides)
    assert not bad, "dimension mismatches:\n" + "\n".join(f"{p}: {m}" for p, m in bad.items())
    assert len(checked) >= minimum, f"only {len(checked)} formulas checked: {checked}"


def test_ray_matrix_dimensions():
    obj = make("optics.optics", "optics")
    checked, bad = [], {}
    for path, eq in formulas(obj):
        pattern = GHATAK_PATTERN if path.startswith(".ABCD_Ghatak") else RAY_PATTERN
        try:
            check_ray_matrix(eq, OPTICS, pattern)
        except Unmapped:
            continue
        except DimensionMismatch as err:
            bad[path] = str(err)
        checked.append(path)
    assert not bad, "\n".join(f"{p}: {m}" for p, m in bad.items())
    assert len(checked) >= 11, checked


def test_hydrogen_uses_atomic_number_symbol():
    # A star import used to replace Z with sympy's quantum position operator ZOp.
    qm = make("quantum_mechanics.quantum_mechanics", "quantum_mechanics", "position_space")
    for formula in (qm.hydrogen.En().rhs, qm.hydrogen.V.rhs):
        assert not formula.atoms(Operator), formula
