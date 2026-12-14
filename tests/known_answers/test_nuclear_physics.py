"""Known-answer tests for the nuclear_physics module."""

import math
import sys
import scipy.constants as pc
import sympy as sp

from nuclear_physics.nuclear_physics import nuclear_physics

_nucl_mod = sys.modules["nuclear_physics.nuclear_physics"]


def _fresh_nucl():
    nucl = nuclear_physics()
    nucl.verbose = False
    return nucl


def test_beta_minus_decay_symbolic_q_value():
    # Krane, Introductory Nuclear Physics (1988), Ch. 9: Q = (m_n - m_p - m_e - m_nubar_e) * c^2
    nucl = _fresh_nucl()
    subs = {
        _nucl_mod.e: _nucl_mod.m_e,
        _nucl_mod.n: _nucl_mod.m_n,
        _nucl_mod.p: _nucl_mod.m_p,
        _nucl_mod.anu_e: _nucl_mod.m_nubar_e,
    }
    q_eq = nucl.Q(nucl.beta_negative_decay, subs)
    expected = (_nucl_mod.m_n - _nucl_mod.m_p - _nucl_mod.m_e - _nucl_mod.m_nubar_e) * _nucl_mod.c**2
    assert sp.simplify(q_eq.rhs - expected) == 0


def test_neutron_beta_minus_decay_numeric_q_value():
    # Krane (1988), Ch. 9, p. 274: free neutron beta decay releases Q = 0.7823 MeV (for m_nu ~ 0)
    nucl = _fresh_nucl()
    subs = {
        _nucl_mod.e: _nucl_mod.m_e,
        _nucl_mod.n: _nucl_mod.m_n,
        _nucl_mod.p: _nucl_mod.m_p,
        _nucl_mod.anu_e: _nucl_mod.m_nubar_e,
    }
    q_eq = nucl.Q(nucl.beta_negative_decay, subs)
    nums = {
        _nucl_mod.c: 1,
        _nucl_mod.m_e: pc.physical_constants["electron mass energy equivalent in MeV"][0],
        _nucl_mod.m_n: pc.physical_constants["neutron mass energy equivalent in MeV"][0],
        _nucl_mod.m_p: pc.physical_constants["proton mass energy equivalent in MeV"][0],
        _nucl_mod.m_nubar_e: 0.0,
    }
    q_mev = float(q_eq.rhs.subs(nums))
    assert math.isclose(q_mev, 0.782333, rel_tol=1e-3)


def test_beta_plus_decay_symbolic_q_value():
    # Krane (1988), Ch. 9: p -> n + e^+ + nu_e has Q = (m_p - m_n - m_e - m_nu_e) * c^2
    nucl = _fresh_nucl()
    subs = {
        _nucl_mod.pe: _nucl_mod.m_e,
        _nucl_mod.n: _nucl_mod.m_n,
        _nucl_mod.p: _nucl_mod.m_p,
        _nucl_mod.nu_e: _nucl_mod.m_nu_e,
    }
    q_eq = nucl.Q(nucl.beta_positive_decay, subs)
    expected = (_nucl_mod.m_p - _nucl_mod.m_n - _nucl_mod.m_e - _nucl_mod.m_nu_e) * _nucl_mod.c**2
    assert sp.simplify(q_eq.rhs - expected) == 0


def test_free_proton_beta_plus_decay_is_endothermic():
    # Krane (1988), Ch. 9: free proton beta+ decay has Q = -1.804 MeV < 0 (forbidden for free proton)
    nucl = _fresh_nucl()
    subs = {
        _nucl_mod.pe: _nucl_mod.m_e,
        _nucl_mod.n: _nucl_mod.m_n,
        _nucl_mod.p: _nucl_mod.m_p,
        _nucl_mod.nu_e: _nucl_mod.m_nu_e,
    }
    q_eq = nucl.Q(nucl.beta_positive_decay, subs)
    nums = {
        _nucl_mod.c: 1,
        _nucl_mod.m_e: pc.physical_constants["electron mass energy equivalent in MeV"][0],
        _nucl_mod.m_n: pc.physical_constants["neutron mass energy equivalent in MeV"][0],
        _nucl_mod.m_p: pc.physical_constants["proton mass energy equivalent in MeV"][0],
        _nucl_mod.m_nu_e: 0.0,
    }
    q_mev = float(q_eq.rhs.subs(nums))
    assert q_mev < 0
    assert math.isclose(q_mev, -1.80433, rel_tol=1e-3)


def test_dt_fusion_reaction_q_value():
    # Krane (1988), Ch. 14, Eq. 14.2: D + T -> He4 + n releases Q = 17.59 MeV
    nucl = _fresh_nucl()
    D, T, He4, n = sp.symbols("D T He4 n")
    m_D, m_T, m_He4, m_n = sp.symbols("m_D m_T m_He4 m_n", positive=True)
    reaction = sp.Eq(D + T, He4 + n)
    q_eq = nucl.Q(reaction, {D: m_D, T: m_T, He4: m_He4, n: m_n})

    u_mev = pc.physical_constants["atomic mass constant energy equivalent in MeV"][0]
    nums = {
        _nucl_mod.c: 1,
        m_D: 2.014101778 * u_mev,
        m_T: 3.016049282 * u_mev,
        m_He4: 4.002603254 * u_mev,
        m_n: 1.008664916 * u_mev,
    }
    q_mev = float(q_eq.rhs.subs(nums))
    assert math.isclose(q_mev, 17.589, rel_tol=1e-3)
