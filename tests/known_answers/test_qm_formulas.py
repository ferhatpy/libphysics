"""Known answers for quantum-mechanics formulas that mutation testing showed were untested."""
import contextlib
import io

import pytest
import scipy.constants as pc
import sympy as sp
from sympy.physics.hydrogen import E_nl_dirac
from sympy.physics.quantum import qapply
from sympy.physics.quantum.sho1d import SHOKet
from sympy.physics.quantum.state import Wavefunction

from quantum_mechanics.quantum_mechanics import quantum_mechanics

a = sp.Symbol("a", positive=True)  # Bohr radius stand-in for a_mu
r = sp.Symbol("r", positive=True)


def qm():
    with contextlib.redirect_stdout(io.StringIO()):
        return quantum_mechanics("position_space")


def sym(expr, name):
    return next(s for s in expr.free_symbols if s.name == name)


def bohr(expr):
    """Replace the library's a_mu symbol with a positive one."""
    return expr.subs(sym(expr, "a_mu"), a) if any(s.name == "a_mu" for s in expr.free_symbols) else expr


# ---- hydrogen ---------------------------------------------------------------

A32 = a ** sp.Rational(-3, 2)
RADIAL = {  # Griffiths 2e, Table 4.7
    (1, 0): 2 * A32 * sp.exp(-r / a),
    (2, 0): A32 / sp.sqrt(2) * (1 - r / (2 * a)) * sp.exp(-r / (2 * a)),
    (2, 1): A32 / sp.sqrt(24) * (r / a) * sp.exp(-r / (2 * a)),
    (3, 0): 2 * A32 / sp.sqrt(27) * (1 - 2 * r / (3 * a) + 2 * r**2 / (27 * a**2)) * sp.exp(-r / (3 * a)),
    (3, 1): 8 * A32 / (27 * sp.sqrt(6)) * (1 - r / (6 * a)) * (r / a) * sp.exp(-r / (3 * a)),
    (3, 2): 4 * A32 / (81 * sp.sqrt(30)) * (r / a) ** 2 * sp.exp(-r / (3 * a)),
}


@pytest.mark.parametrize("n, l", sorted(RADIAL))
def test_hydrogen_radial_functions(n, l):
    # Griffiths 2e, Table 4.7 (default Z = 1)
    got = bohr(qm().hydrogen.Rnl(n, l, r).rhs)
    assert sp.simplify(got - RADIAL[(n, l)]) == 0


@pytest.mark.parametrize("n, l", [(1, 0), (2, 1), (3, 2)])
def test_hydrogen_radial_function_scales_with_Z(n, l):
    # Hydrogen-like ion: replace a with a/Z in Griffiths 2e, Table 4.7
    Z = 2
    got = bohr(qm().hydrogen.Rnl(n, l, r, Z).rhs)
    assert sp.simplify(got - RADIAL[(n, l)].subs(a, a / Z)) == 0


def test_hydrogen_ground_state_wavefunction():
    # Griffiths 2e, Eq. 4.80: psi_100 = exp(-r/a) / sqrt(pi a^3) (default Z = 1)
    got = bohr(qm().hydrogen.psi(1, 0, 0, r).rhs)
    assert sp.simplify(got - sp.exp(-r / a) / sp.sqrt(sp.pi * a**3)) == 0


def test_hydrogen_coulomb_potential():
    # Griffiths 2e, Eq. 4.52: V = -Z e^2 / (4 pi eps0 r)
    V = qm().hydrogen.V.rhs
    Z, e, eps0, rr = (sym(V, s) for s in ("Z", "e", "varepsilon_0", "r"))
    assert sp.simplify(V + Z * e**2 / (4 * sp.pi * eps0 * rr)) == 0


def test_hydrogen_reduced_mass():
    # mu = m_e m_N / (m_e + m_N) -> m_e for an infinitely heavy nucleus
    mu = qm().hydrogen.mu
    m_e, m_N = sym(mu, "m_e"), sym(mu, "m_N")
    assert sp.simplify(mu - m_e * m_N / (m_e + m_N)) == 0
    assert sp.limit(mu, m_N, sp.oo) == m_e


def test_hydrogen_energy_scaling():
    # Griffiths 2e, Eq. 4.70 and hydrogen-like ions: E_n ~ Z^2 / n^2
    h = qm().hydrogen
    n = sp.Symbol("n", positive=True, integer=True)
    assert sp.simplify(h.En(n, 1).rhs / h.En(1, 1).rhs - 1 / n**2) == 0
    assert sp.simplify(h.En(1, 2).rhs / h.En(1, 1).rhs) == 4


def test_hydrogen_radial_function_sympy_default_Z():
    # Atomic units (a = 1): R_10 = 2 exp(-r)
    assert sp.simplify(qm().hydrogen.R_nl_sy(1, 0, r).rhs - 2 * sp.exp(-r)) == 0


@pytest.mark.parametrize("n, l", [(1, 0), (2, 0), (2, 1)])
def test_hydrogen_dirac_energy_uses_codata_alpha(n, l):
    # Dirac fine structure with c = 1/alpha in atomic units (CODATA alpha)
    got = float(qm().hydrogen.E_nl_dirac_sy(n, l).rhs)
    ref = float(E_nl_dirac(n, l, True, 1, c=1 / pc.fine_structure))
    assert got == pytest.approx(ref, rel=1e-7)


# ---- harmonic oscillator ----------------------------------------------------

@pytest.mark.parametrize("k", range(5))
def test_qho_number_operator(k):
    # N = a†a, N|n> = n|n>  (Griffiths 2e, Eq. 2.76)
    assert qapply(qm().qho.N.rhs * SHOKet(k)) == k * SHOKet(k)


@pytest.mark.parametrize("k", range(4))
def test_qho_ladder_hamiltonians(k):
    # H = hbar w (a†a + 1/2): H|n> = hbar w (n + 1/2)|n>  (Griffiths 2e, Eq. 2.61)
    qho = qm().qho
    hbar_w = qho.En(k).rhs / (k + sp.Rational(1, 2))
    for H in (qho.Hop.rhs, qho.H.rhs):
        got = qapply(sp.expand(H * SHOKet(k)))
        assert sp.simplify(got - hbar_w * (k + sp.Rational(1, 2)) * SHOKet(k)) == 0


def test_qho_canonical_commutator():
    # [a, a†] = 1  (Griffiths 2e, Eq. 2.68)
    com = qm().qho.com_a_ad
    assert com.rhs == 1
    assert com.lhs.doit() == com.rhs


def test_qho_potential():
    # V = m w^2 x^2 / 2
    Vx = qm().qho.Vx.rhs
    m, w, x = sym(Vx, "m"), sym(Vx, "w"), sym(Vx, "x")
    assert sp.simplify(Vx - m * w**2 * x**2 / 2) == 0


@pytest.mark.parametrize("k", range(4))
def test_qho_position_hamiltonian_eigenvalue_equation(k):
    # H psi_n = E_n psi_n with H = -hbar^2/(2m) d^2/dx^2 + m w^2 x^2/2 (Griffiths 2e, Eq. 2.44)
    qho = qm().qho
    psi = qho.psix(k).rhs
    x = sym(psi, "x")
    applied = qapply(qho.Hx.rhs * Wavefunction(psi, x)).expr
    assert sp.simplify(applied - qho.En(k).rhs * psi) == 0


def test_qho_momentum_operator_on_plane_wave():
    # p = -i hbar d/dx, p exp(ikx) = hbar k exp(ikx)
    op = qm().qho.px.rhs
    x = op.variables[0]
    k = sp.Symbol("k", real=True)
    hbar = next(s for s in op.expr.atoms() if type(s).__name__ == "HBar")
    wave = sp.exp(sp.I * k * x)
    applied = qapply(op * Wavefunction(wave, x)).expr
    assert sp.simplify(applied - hbar * k * wave) == 0


# ---- delta well ------------------------------------------------------------

def test_delta_well_potential_is_attractive():
    # Griffiths 2e, Eq. 2.114: V(x) = -alpha delta(x)
    V = qm().dqw.V.rhs
    alpha, x = sym(V, "alpha"), sym(V, "x")
    assert V == -alpha * sp.DiracDelta(x)
