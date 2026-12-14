"""Check the constants in libphyscon.py against CODATA, via scipy.constants.

libphyscon holds CODATA 2010 values and scipy ships a newer release. A relative
tolerance of 1e-6 is well above the drift between releases and well below a
typo. For poorly known constants such as G it widens to 5x the stated 2010
uncertainty.
"""
import math

import pytest
from scipy.constants import physical_constants as pc, pi

import libphyscon

SCIPY_NAME = {
    "lightvel": "speed of light in vacuum",
    "planck": "Planck constant",
    "dirac": "reduced Planck constant",
    "diraceV": "reduced Planck constant in eV s",
    "magn-const": "vacuum mag. permeability",
    "elec-const": "vacuum electric permittivity",
    "gravit": "Newtonian constant of gravitation",
    "charge-e": "elementary charge",
    "mass-e": "electron mass",
    "mass-e/u": "electron mass in u",
    "mass-p": "proton mass",
    "mass-p/u": "proton mass in u",
    "mass-n": "neutron mass",
    "mass-n/u": "neutron mass in u",
    "mass-d": "deuteron mass",
    "mass-d/u": "deuteron mass in u",
    "mass-mu": "muon mass",
    "mass-mu/u": "muon mass in u",
    "ratio-me/mp": "electron-proton mass ratio",
    "ratio-mp/me": "proton-electron mass ratio",
    "amu": "atomic mass constant",
    "avogadro": "Avogadro constant",
    "boltzmann": "Boltzmann constant",
    "boltzmanneV": "Boltzmann constant in eV/K",
    "gas": "molar gas constant",
    "faraday": "Faraday constant",
    "bohrradius": "Bohr radius",
    "magflux-qu": "mag. flux quantum",
    "conduct-qu": "conductance quantum",
    "josephson": "Josephson constant",
    "bohrmagn": "Bohr magneton",
    "nuclmagn": "nuclear magneton",
    "magnmom-e": "electron mag. mom.",
    "magnmom-p": "proton mag. mom.",
    "gfactor-e": "electron g factor",
    "gfactor-p": "proton g factor",
    "alpha": "fine-structure constant",
    "alpha-1": "inverse fine-structure constant",
    "gyromagratio-p": "proton gyromag. ratio",
    "magres-p": "proton gyromag. ratio in MHz/T",
    "rydberg": "Rydberg constant",
    "stefan-boltzm": "Stefan-Boltzmann constant",
}
# magres-p is stored in Hz/T; scipy gives MHz/T.
SCALE = {"magres-p": 1e-6}


def test_every_constant_is_mapped():
    assert set(libphyscon.all) == set(SCIPY_NAME), set(libphyscon.all) ^ set(SCIPY_NAME)


@pytest.mark.parametrize("key", sorted(SCIPY_NAME))
def test_constant_matches_codata(key):
    entry = libphyscon.all[key]
    ours = entry[2] * SCALE.get(key, 1)
    ref, _unit, _unc = pc[SCIPY_NAME[key]]
    tol = max(1e-6, 5 * entry[4])
    assert math.isclose(ours, ref, rel_tol=tol), f"{key}: {ours} vs CODATA {ref} (rel tol {tol})"


def test_module_shortcuts_point_at_the_table():
    assert libphyscon.hbar == libphyscon.all["dirac"][2]
    assert math.isclose(libphyscon.hbar, libphyscon.h / (2 * pi), rel_tol=1e-9)
    assert libphyscon.e == libphyscon.all["charge-e"][2]
    assert libphyscon.m_e == libphyscon.all["mass-e"][2]
