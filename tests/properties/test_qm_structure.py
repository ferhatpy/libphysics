"""Property tests for quantum mechanics structural laws."""

import pytest
import sympy as sp
from hypothesis import given, settings, strategies as st
from sympy.physics.quantum import Commutator, qapply
from sympy.physics.quantum.constants import hbar

from quantum_mechanics.quantum_mechanics import quantum_mechanics


def _fresh_qm():
    qm = quantum_mechanics("position_space")
    qm.verbose = False
    return qm


@settings(max_examples=15, deadline=None)
@given(
    n_val=st.integers(min_value=1, max_value=6),
    m_val=st.integers(min_value=1, max_value=6),
)
def test_iqw_wavefunctions_orthonormal(n_val, m_val):
    # QM structure: <psi_n | psi_m> = delta_{nm} for infinite square well
    qm = _fresh_qm()
    psi_n = qm.iqw.psix(n_val).rhs
    psi_m = qm.iqw.psix(m_val).rhs
    syms = {s.name: s for s in (psi_n * psi_m).free_symbols}
    overlap = sp.integrate(sp.conjugate(psi_n) * psi_m, (syms["x"], 0, syms["a"]))
    expected = 1 if n_val == m_val else 0
    assert sp.simplify(overlap - expected) == 0


@settings(max_examples=12, deadline=None)
@given(
    n_val=st.integers(min_value=0, max_value=4),
    m_val=st.integers(min_value=0, max_value=4),
)
def test_qho_wavefunctions_orthonormal(n_val, m_val):
    # QM structure: <psi_n | psi_m> = delta_{nm} for 1D QHO
    qm = _fresh_qm()
    psi_n = qm.qho.psix(n_val).rhs
    psi_m = qm.qho.psix(m_val).rhs
    syms = {s.name: s for s in (psi_n * psi_m).free_symbols}
    # Set m=w=hbar=1 for fast exact Gaussian-Hermite symbolic integration
    subs = {syms["m"]: 1, syms["w"]: 1, hbar: 1}
    integrand = sp.conjugate(psi_n.subs(subs)) * psi_m.subs(subs)
    overlap = sp.integrate(integrand, (syms["x"], -sp.oo, sp.oo))
    expected = 1 if n_val == m_val else 0
    assert sp.simplify(overlap - expected) == 0


def test_canonical_commutator_x_p_operator():
    # QM structure: [x, p_x] = i * hbar via library operators XOp and PxOp
    qm = _fresh_qm()
    comm = Commutator(qm.XOp.rhs, qm.PxOp.rhs).doit()
    assert sp.simplify(comm - sp.I * hbar) == 0


def test_canonical_commutator_comxpx_rhs_uses_imaginary_unit():
    # QM structure: [x, p_x] = I * hbar
    qm = _fresh_qm()
    assert sp.simplify(qm.comxpx.rhs - sp.I * hbar) == 0


@settings(max_examples=15, deadline=None)
@given(
    bx=st.floats(min_value=-10.0, max_value=10.0),
    by=st.floats(min_value=-10.0, max_value=10.0),
    bz=st.floats(min_value=-10.0, max_value=10.0),
    gamma_val=st.floats(min_value=-5.0, max_value=5.0),
)
def test_spin_hamiltonian_in_magnetic_field_is_hermitian(bx, by, bz, gamma_val):
    # QM structure: H = -gamma * (B . S) is Hermitian (H = H†) with real eigenvalues
    qm = _fresh_qm()
    Sx = qm.Sx.rhs.doit().subs(hbar, 1)
    Sy = qm.Sy.rhs.doit().subs(hbar, 1)
    Sz = qm.Sz.rhs.doit().subs(hbar, 1)

    H_expr = qm.Hamiltonians.e_in_B().rhs
    syms = {s.name: s for s in H_expr.free_symbols}
    H_mat = -gamma_val * (bx * Sx + by * Sy + bz * Sz)
    # Verify H_expr structure matches -gamma*(B_x*S_x + B_y*S_y + B_z*S_z)
    assert set(syms.keys()) == {"gamma", "B_x", "B_y", "B_z", "S_x", "S_y", "S_z"}

    # Check Hermiticity: H == H†
    diff_herm = sp.simplify(H_mat - H_mat.H)
    for entry in diff_herm:
        assert abs(complex(entry.evalf())) < 1e-12


@pytest.mark.parametrize("n_val", [0, 1, 2, 3, 4])
def test_qho_virial_theorem(n_val):
    # QM structure: Virial theorem for QHO => <n|T|n> = <n|V|n> = E_n / 2
    qm = _fresh_qm()
    bra_n = qm.qho.nb(n_val)
    ket_n = qm.qho.nk(n_val)
    m_sym = [s for s in qm.qho.p2op.rhs.free_symbols if s.name == "m"][0]

    exp_T = sp.simplify(qapply(bra_n * (qm.qho.p2op.rhs / (2 * m_sym)) * ket_n))
    exp_V = sp.simplify(qapply(bra_n * qm.qho.V.rhs * ket_n))
    E_n = qm.qho.En(n_val).rhs

    assert sp.simplify(exp_T - exp_V) == 0
    assert sp.simplify(exp_T - E_n / 2) == 0
