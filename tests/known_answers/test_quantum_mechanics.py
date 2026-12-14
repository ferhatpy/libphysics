"""Known-answer tests for the quantum_mechanics module."""

import math
import pytest
import scipy.constants as pc
import sympy as sp
from sympy.physics.quantum.constants import hbar

from quantum_mechanics.quantum_mechanics import quantum_mechanics


def _fresh_qm():
    qm = quantum_mechanics("position_space")
    qm.verbose = False
    return qm


# ---- Worked target: Anharmonic oscillator (Zwiebach 25.3) ----

def test_anharmonic_oscillator_first_order_energy():
    # Zwiebach, MIT 8.05 Fall 2013, Sec. 25.3 (x^4 anharmonic oscillator)
    qm = _fresh_qm()
    en0_rhs = qm.qho.En().rhs
    n_sym = [s for s in en0_rhs.free_symbols if s.name == "n"][0]
    w_sym = [s for s in en0_rhs.free_symbols if s.name == "w"][0]

    Hp = sp.Rational(1, 4) * hbar * w_sym * (qm.qho.a + qm.qho.ad) ** 4
    en1_eq = qm.perturbation.En_ND_PT(
        1, qm.qho.nb, qm.qho.nk, Hp, qm.qho.En, k2min=n_sym, k2max=n_sym
    )
    got = sp.simplify(en1_eq.rhs)
    expected = sp.Rational(3, 4) * hbar * w_sym * (2 * n_sym**2 + 2 * n_sym + 1)
    assert sp.simplify(got - expected) == 0


def test_anharmonic_oscillator_second_order_ground_state():
    # Zwiebach, MIT 8.05 Fall 2013, Sec. 25.3:
    # For Hp = (hbar*w/4)(a+a†)^4, <2|Hp|0> = (3*sqrt(2)/2)hbar*w and <4|Hp|0> = (sqrt(6)/2)hbar*w,
    # giving E_0^(2) = (-9/4 - 3/8) hbar*w = -(21/8) hbar*w
    qm = _fresh_qm()
    en0_rhs = qm.qho.En().rhs
    n_sym = [s for s in en0_rhs.free_symbols if s.name == "n"][0]
    w_sym = [s for s in en0_rhs.free_symbols if s.name == "w"][0]

    Hp = sp.Rational(1, 4) * hbar * w_sym * (qm.qho.a + qm.qho.ad) ** 4
    en2_eq = qm.perturbation.En_ND_PT(
        2, qm.qho.nb, qm.qho.nk, Hp, qm.qho.En, k2min=n_sym - 4, k2max=n_sym + 4
    )
    got_ground = sp.simplify(en2_eq.rhs.subs(n_sym, 0))
    expected_ground = -sp.Rational(21, 8) * hbar * w_sym
    assert sp.simplify(got_ground - expected_ground) == 0


# ---- Infinite square well ----

def test_infinite_square_well_energy_levels():
    # Griffiths 2e, Eq. 2.27: E_n = n^2 pi^2 hbar^2 / (2 m a^2)
    qm = _fresh_qm()
    en_rhs = qm.iqw.En().rhs
    syms = {s.name: s for s in en_rhs.free_symbols}
    expected = (
        syms["n"] ** 2 * sp.pi**2 * hbar**2 / (2 * syms["m"] * syms["a"] ** 2)
    )
    assert sp.simplify(en_rhs - expected) == 0


@pytest.mark.parametrize("n_val", [1, 2, 3])
def test_infinite_square_well_wavefunction_normalization(n_val):
    # Griffiths 2e, Eq. 2.28: integral_0^a |psi_n(x)|^2 dx = 1
    qm = _fresh_qm()
    psi_n = qm.iqw.psix(n_val).rhs
    syms = {s.name: s for s in psi_n.free_symbols}
    norm = sp.integrate(sp.conjugate(psi_n) * psi_n, (syms["x"], 0, syms["a"]))
    assert sp.simplify(norm - 1) == 0


# ---- Quantum harmonic oscillator ----

def test_qho_energy_levels():
    # Griffiths 2e, Eq. 2.61: E_n = hbar * w * (n + 1/2)
    qm = _fresh_qm()
    en_rhs = qm.qho.En().rhs
    syms = {s.name: s for s in en_rhs.free_symbols}
    expected = hbar * syms["w"] * (syms["n"] + sp.Rational(1, 2))
    assert sp.simplify(en_rhs - expected) == 0


@pytest.mark.parametrize("n_val", [0, 1, 2])
def test_qho_wavefunction_normalization(n_val):
    # Griffiths 2e, Eq. 2.85: integral_{-oo}^{oo} |psi_n(x)|^2 dx = 1
    qm = _fresh_qm()
    psi_n = qm.qho.psix(n_val).rhs
    syms = {s.name: s for s in psi_n.free_symbols}
    norm = sp.integrate(sp.conjugate(psi_n) * psi_n, (syms["x"], -sp.oo, sp.oo))
    assert sp.simplify(norm - 1) == 0


# ---- Hydrogen atom ----

@pytest.mark.parametrize("n_val", [1, 2, 3])
def test_hydrogen_energy_numeric_ev(n_val):
    # Griffiths 2e, Eq. 4.70: E_n = -13.6057 eV / n^2 (infinite nuclear mass limit)
    qm = _fresh_qm()
    en_expr = qm.hydrogen.En(n_val, Z=1).rhs
    syms = {s.name: s for s in en_expr.free_symbols}
    en_inf_mass = sp.limit(en_expr, syms["m_N"], sp.oo)
    subs = {
        syms["m_e"]: pc.m_e,
        syms["e"]: pc.e,
        syms["varepsilon_0"]: pc.epsilon_0,
        hbar: pc.hbar,
    }
    energy_ev = float(en_inf_mass.subs(subs).evalf()) / pc.e
    expected_ev = -13.605693122994 / (n_val**2)
    assert math.isclose(energy_ev, expected_ev, rel_tol=1e-4)


@pytest.mark.parametrize("n_val", [1, 2, 3])
def test_hydrogen_energy_sympy_hartree_to_ev(n_val):
    # Griffiths 2e, Eq. 4.70: E_n = -13.6057 eV / n^2 via hydrogen.E_nZ_sy (in Hartree)
    qm = _fresh_qm()
    hartree_to_ev = pc.physical_constants["Hartree energy in eV"][0]
    energy_ev = float(qm.hydrogen.E_nZ_sy(n_val, Z=1).rhs.evalf()) * hartree_to_ev
    expected_ev = -13.605693122994 / (n_val**2)
    assert math.isclose(energy_ev, expected_ev, rel_tol=1e-5)


def test_hydrogen_ground_state_normalization():
    # Griffiths 2e, Eq. 4.80: integral |psi_100|^2 r^2 sin(theta) dr dtheta dphi = 1
    qm = _fresh_qm()
    psi_100 = qm.hydrogen.psi_sy(1, 0, 0).rhs
    r_sym = [s for s in psi_100.free_symbols if s.name == "r"][0]
    theta, phi = sp.symbols("theta phi", real=True)
    norm = sp.integrate(
        sp.conjugate(psi_100) * psi_100 * r_sym**2 * sp.sin(theta),
        (r_sym, 0, sp.oo),
        (theta, 0, sp.pi),
        (phi, 0, 2 * sp.pi),
    )
    assert sp.simplify(norm - 1) == 0


# ---- Delta-function quantum well ----

def test_delta_well_bound_state_energy_and_normalization():
    # Griffiths 2e, Eq. 2.129: E = -m alpha^2 / (2 hbar^2), psi normalized on (-oo, oo)
    qm = _fresh_qm()
    en_rhs = qm.dqw.En.rhs
    syms_e = {s.name: s for s in en_rhs.free_symbols}
    expected_e = -syms_e["m"] * syms_e["alpha"] ** 2 / (2 * hbar**2)
    assert sp.simplify(en_rhs - expected_e) == 0

    psi = qm.dqw.psi.rhs
    syms_p = {s.name: s for s in psi.free_symbols}
    alpha_pos = sp.Symbol("alpha", positive=True)
    psi_pos = psi.subs(syms_p["alpha"], alpha_pos)
    norm = sp.integrate(sp.conjugate(psi_pos) * psi_pos, (syms_p["x"], -sp.oo, sp.oo))
    assert sp.simplify(norm - 1) == 0


# ---- Spin-1/2 operators ----

@pytest.mark.parametrize("attr", ["Sx", "Sy", "Sz"])
def test_spin_half_eigenvalues(attr):
    # Griffiths 2e, Eq. 4.145: eigenvalues of Sx, Sy, Sz are +hbar/2 and -hbar/2
    qm = _fresh_qm()
    mat = getattr(qm, attr).rhs.doit()
    eigs = mat.eigenvals()
    expected = {hbar / 2: 1, -hbar / 2: 1}
    assert eigs == expected


# ---- Additional known-answer tests pinning bugs 5-7 ----

def test_hydrogen_reduced_bohr_radius():
    # Griffiths 2e, Eq. 4.72 (with reduced mass mu): a_mu = 4*pi*eps0*hbar^2 / (mu*e^2)
    qm = _fresh_qm()
    rhs = qm.hydrogen.a_mu.rhs
    formula = rhs.lhs if isinstance(rhs, sp.Eq) else rhs
    syms = {s.name: s for s in formula.free_symbols}
    expected = 4 * sp.pi * syms["varepsilon_0"] * hbar**2 / (qm.hydrogen.mu * syms["e"] ** 2)
    assert sp.simplify(formula - expected) == 0


def test_angular_momentum_lowering_operator_Lminus():
    # Griffiths 2e, Eq. 4.124: L_- = L_x - i * L_y
    qm = _fresh_qm()
    expected = qm.Lx - sp.I * qm.Ly
    assert sp.simplify(qm.Lminus.rhs - expected) == 0


def test_delta_well_scattering_reflection_and_transmission():
    # Griffiths 2e, Eq. 2.141: R = 1/(1 + 2*hbar^2*E/(m*alpha^2)), T = 1/(1 + m*alpha^2/(2*hbar^2*E)), R + T = 1
    qm = _fresh_qm()
    R_expr = qm.dqw.R.rhs
    T_expr = qm.dqw.T.rhs
    syms = {s.name: s for s in (R_expr.free_symbols | T_expr.free_symbols)}
    assert "E" in syms, f"Expected scattering energy symbol E in R/T, got {syms}"
    E_sym, m_sym, alpha_sym = syms["E"], syms["m"], syms["alpha"]

    expected_R = 1 / (1 + 2 * hbar**2 * E_sym / (m_sym * alpha_sym**2))
    expected_T = 1 / (1 + m_sym * alpha_sym**2 / (2 * hbar**2 * E_sym))
    assert sp.simplify(R_expr - expected_R) == 0
    assert sp.simplify(T_expr - expected_T) == 0
    assert sp.simplify(R_expr + T_expr - 1) == 0
