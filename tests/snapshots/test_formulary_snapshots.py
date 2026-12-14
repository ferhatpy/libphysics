"""Phase 5 formulary snapshots using syrupy to catch unintended formula changes."""

import contextlib
import io
import pytest
import sympy as sp

from mechanics.mechanics import mechanics
from methods.methods import methods
from nuclear_physics.nuclear_physics import nuclear_physics
from optics.optics import optics
from quantum_mechanics.quantum_mechanics import quantum_mechanics
from quantum_optics.quantum_optics import quantum_optics
from statistical_physics.statistical_physics import statistical_mechanics

PKGS = (
    "mechanics",
    "quantum_mechanics",
    "statistical_physics",
    "optics",
    "nuclear_physics",
    "libreflection",
    "methods",
    "quantum_optics",
)

FORMULARY_FACTORIES = {
    "mechanics_scalar": lambda: mechanics(class_type="scalar"),
    "mechanics_vectorial": lambda: mechanics(class_type="vectorial"),
    "mechanics_analytical": lambda: mechanics(class_type="analytical"),
    "quantum_mechanics": lambda: quantum_mechanics("position_space"),
    "statistical_physics": lambda: statistical_mechanics("micro_canonical_discrete_distinguihable"),
    "methods": lambda: methods(),
    "optics": lambda: optics(),
    "nuclear_physics": lambda: nuclear_physics(),
    "quantum_optics": lambda: quantum_optics(),
}


def _iter_formulas(obj, path="", seen=None, depth=0):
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
            except Exception:
                continue
        sub_path = f"{path}.{key}".lstrip(".")
        if isinstance(val, sp.Eq):
            yield sub_path, val
        elif hasattr(val, "__dict__") and (type(val).__module__ or "").split(".")[0] in PKGS:
            yield from _iter_formulas(val, sub_path, seen, depth + 1)


def _serialize_formulary(obj):
    obj.verbose = False
    lines = sorted(
        f"{path} = {sp.latex(eq)}"
        for path, eq in _iter_formulas(obj)
    )
    return "\n".join(lines)


@pytest.mark.parametrize("module_key", sorted(FORMULARY_FACTORIES.keys()))
def test_formulary_snapshot(module_key, snapshot):
    # Snapshot deterministic LaTeX of every SymPy Eq (including nested branch objects and 0-arg lambdas)
    factory = FORMULARY_FACTORIES[module_key]
    first = _serialize_formulary(factory())
    second = _serialize_formulary(factory())
    assert first == second, f"Non-deterministic formulary output for {module_key}"
    assert first == snapshot
