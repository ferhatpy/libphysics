"""Known answers for statistical-physics formulas that mutation testing showed were untested.

The two-level system here uses the uneven levels 0 and eps: with symmetric
levels (+-mu B) the partition function is even in the energy, so a wrong sign
in exp(-E/kT) would go unnoticed.
"""
import contextlib
import io
import sys

import mpmath as mp
import pytest
import sympy as sp

from statistical_physics.statistical_physics import statistical_mechanics

eps = sp.Symbol("epsilon", positive=True)


def stat(class_type, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        obj = statistical_mechanics(class_type, **kw)
    return obj, sys.modules["statistical_physics.statistical_physics"]


def evaluate(eq, subs):
    return sp.simplify(eq.rhs.xreplace(subs).doit())


def same(a, b):
    return sp.simplify((a - b).rewrite(sp.exp)) == 0


def two_level(mod):
    """Levels 0 (i = 1) and eps (i = 2), no degeneracy."""
    return {mod.g: 1, mod.engF: eps * (mod.i - 1), mod.j: 1, mod.n: 2}


@pytest.mark.parametrize("class_type, indistinguishable", [
    ("micro_canonical_discrete_distinguihable", False),
    ("micro_canonical_discrete_indistinguihable", True),
])
def test_uneven_two_level_system(class_type, indistinguishable):
    # Schroeder, Thermal Physics, Sec. 6.1-6.2; N! for indistinguishable particles
    st, mod = stat(class_type)
    kT, N, T = mod.kB * mod.T, mod.N, mod.T
    subs = two_level(mod)
    Z1 = 1 + sp.exp(-eps / kT)
    assert same(evaluate(st.Zsp, subs), Z1)
    nfact = sp.factorial(N) if indistinguishable else 1
    assert same(evaluate(st.ZN, subs), Z1**N / nfact)
    U = evaluate(st.U, subs)
    assert same(U, N * eps / (sp.exp(eps / kT) + 1))
    F = evaluate(st.F, subs)
    assert same(F, -N * kT * sp.log(Z1) + (kT * sp.log(sp.factorial(N)) if indistinguishable else 0))
    assert same(evaluate(st.S, subs), (U - F) / T)  # F = U - TS
    assert same(evaluate(st.Cv, subs), sp.diff(U, T))


def test_continuous_spectrum():
    # Integral over a continuous energy with g = 1: Z_sp = kT, U = N kT (Schroeder Sec. 6.7)
    st, mod = stat("micro_canonical_continuous_indistinguihable")
    kT, N, T = mod.kB * mod.T, mod.N, mod.T
    subs = {mod.g: 1, mod.engF: mod.eng}
    assert same(evaluate(st.Zsp, subs), kT)
    assert same(evaluate(st.ZN, subs), kT**N / sp.factorial(N))
    U = evaluate(st.U, subs)
    assert same(U, N * kT)
    F = evaluate(st.F, subs)
    assert same(F, -N * kT * sp.log(kT) + kT * sp.log(sp.factorial(N)))
    assert same(evaluate(st.S, subs), (U - F) / T)
    assert same(evaluate(st.Cv, subs), N * mod.kB)


def test_canonical_ideal_gas_partition_function():
    # Classical canonical ensemble: Z_N = 1/(N! h^(3N)) * Integral exp(-H/kT) dp dq, F = -kT ln Z_N
    st, mod = stat("canonical")
    N, h, kT = mod.N, mod.h, mod.kB * mod.T
    expected = sp.Integral(sp.exp(-mod.engF / kT), (mod.p_i, -sp.oo, sp.oo), (mod.q_i, -sp.oo, sp.oo))
    assert sp.simplify(st.ZN_ideal_gas.rhs * sp.factorial(N) * h ** (3 * N) - expected) == 0
    assert sp.simplify(st.F.rhs + kT * sp.log(st.ZN.rhs)) == 0


# ---- numeric (mpmath) formulary --------------------------------------------
# Einstein oscillator, levels E_i = i for i = 0, 1, 2, ... with k_B = 1:
#   Z = 1/(1 - e^(-1/T)), U = 1/(e^(1/T) - 1), Cv = e^(1/T) / (T^2 (e^(1/T) - 1)^2)

def einstein(T):
    x = mp.mpf(1) / T
    Z = 1 / (1 - mp.exp(-x))
    U = 1 / (mp.exp(x) - 1)
    F = -T * mp.log(Z)
    return {"Z": Z, "U": U, "F": F, "S": (U - F) / T, "Cv": mp.exp(x) / (T**2 * (mp.exp(x) - 1) ** 2)}


@pytest.mark.parametrize("T", [0.5, 1.0, 2.0])
def test_numeric_formulary_einstein_oscillator(T):
    st, _ = stat("micro_canonical_discrete_distinguihable", numeric=True)
    T = mp.mpf(T)
    level, g = (lambda i: i), (lambda i: 1)
    want = einstein(T)
    got = {
        "Z": st.Zsp(level, g, T, 0, mp.inf, 1),
        "U": st.U(level, g, T, 0, mp.inf, 1, 1, T),
        "F": st.F(level, g, T, 0, mp.inf, 1, 1),
        "S": st.S(level, g, T, 0, mp.inf, 1, 1, T),
        "Cv": st.Cv(level, g, T, 0, mp.inf, 1, 1, T),
    }
    for key in want:
        assert float(got[key]) == pytest.approx(float(want[key]), rel=1e-8), key


def test_numeric_formulary_defaults():
    # Documented defaults: E_i = i for i = 1, 2, ..., g = 1, T = kB = 1, N = 1 (ZN: N = 2),
    # derivatives at T = 1; so Z_sp = 1/(e - 1) and the rest follow from Z_1 = e^(-1) Z_Einstein
    st, _ = stat("micro_canonical_discrete_distinguihable", numeric=True)
    want = einstein(mp.mpf(1))
    Z = want["Z"] * mp.exp(-1)              # levels shifted up by one
    U = want["U"] + 1
    F = -mp.log(Z)
    assert float(st.Zsp()) == pytest.approx(float(1 / (mp.e - 1)), rel=1e-10)
    assert float(st.ZN()) == pytest.approx(float(Z**2), rel=1e-10)
    assert float(st.U()) == pytest.approx(float(U), rel=1e-8)
    assert float(st.F()) == pytest.approx(float(F), rel=1e-8)
    assert float(st.S()) == pytest.approx(float(U - F), rel=1e-8)
    assert float(st.Cv()) == pytest.approx(float(want["Cv"]), rel=1e-8)


def test_numeric_formulary_scales_with_N_and_kB():
    # Extensive quantities carry N; kB sets the temperature scale: U(N, kB, T) = N kB U_1(kB T)
    st, _ = stat("micro_canonical_discrete_distinguihable", numeric=True)
    N, kB, T = 3, mp.mpf(2), mp.mpf("0.75")
    level, g = (lambda i: i), (lambda i: 1)
    want = einstein(kB * T)
    assert float(st.U(level, g, T, 0, mp.inf, kB, N, T)) == pytest.approx(float(N * want["U"]), rel=1e-8)
    assert float(st.F(level, g, T, 0, mp.inf, kB, N)) == pytest.approx(float(N * want["F"]), rel=1e-8)
    assert float(st.S(level, g, T, 0, mp.inf, kB, N, T)) == pytest.approx(float(N * kB * want["S"]), rel=1e-8)


def test_numeric_two_particles_partition_function():
    # Distinguishable particles: Z_N = Z_1^N
    st, _ = stat("micro_canonical_discrete_distinguihable", numeric=True)
    T = mp.mpf(1)
    Z1 = einstein(T)["Z"]
    assert float(st.ZN(lambda i: i, lambda i: 1, T, 0, mp.inf, 1, 3)) == pytest.approx(float(Z1**3), rel=1e-10)


@pytest.mark.xfail(strict=True, reason="Library bug: numeric M differentiates F with respect to B, "
                   "but F has no B dependence (author TODO in statistical_physics.py)")
def test_numeric_magnetization_of_paramagnet():
    # TODO: numeric M needs B-dependent levels; levels -+mu*B give M = N mu tanh(mu B / kT)
    st, _ = stat("micro_canonical_discrete_distinguihable", numeric=True)
    B, T = mp.mpf("0.5"), mp.mpf(1)
    got = st.M(lambda i: (2 * i - 3) * B, lambda i: 1, T, 1, 2, 1, 1, B)
    assert float(got) == pytest.approx(float(mp.tanh(B / T)), rel=1e-8)
