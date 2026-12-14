"""Run every demo script with all of its blocks switched on.

Each script runs in a subprocess, inside a temporary copy of its folder, so the
plots and files it writes never touch the repository.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

TESTS = Path(__file__).parent
SRC = TESTS.parent / "src"

# test_template.py is not listed: it is a scaffold for new modules, and its
# example block calls statistical-physics members that template.py lacks.
SCRIPTS = [
    pytest.param("test_libsympy.py", ()),
    pytest.param("mechanics/test_mechanics.py", ()),
    pytest.param("methods/test_methods.py", ()),
    pytest.param("nuclear_physics/test_nuclear_physics.py", ()),
    pytest.param("quantum_mechanics/test_quantum_mechanics.py", ()),
    pytest.param("quantum_optics/test_quantum_optics.py", ()),
    pytest.param("statistical_physics/test_statistical_physics.py", ()),
    pytest.param("optics/test_optics.py", ("torch", "torchquad"), marks=pytest.mark.slow),
    pytest.param("optics/test_optics_addons.py", ("numba",), marks=pytest.mark.slow),
]


@pytest.mark.parametrize("script, needs", SCRIPTS)
def test_script_runs(script, needs, tmp_path):
    for module in needs:
        pytest.importorskip(module)
    path = TESTS / script
    work = tmp_path / "work"
    shutil.copytree(path.parent, work, ignore=shutil.ignore_patterns("output", "*.ipynb", "__pycache__"))
    # A coarse diffraction screen: this checks that the script runs, the baselines check the numbers.
    env = dict(os.environ, MPLBACKEND="Agg", LIBPHYSICS_TEST_ALL="1", DIFFRACTION_N="101",
               PYTHONPATH=os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")])))
    proc = subprocess.run([sys.executable, path.name], cwd=work, env=env,
                          capture_output=True, text=True, timeout=1800)
    assert proc.returncode == 0, f"{script} failed:\n{(proc.stdout + proc.stderr)[-3000:]}"
