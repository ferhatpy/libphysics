"""Targeted mutation testing.

For each target file, plant one small error at a time (swap + and -, * and /,
** -> *, drop a unary minus, change a number), run only the tests that cover
that file, and report the mutants no test noticed ("survivors").

shortcut: a hand-rolled runner instead of mutmut, because every test touches the
same __init__ methods and mutmut would rerun the whole suite per mutant.

Usage (from the repo root, after `pip install -r requirements-dev.txt`):
    python scripts/mutation_check.py [--workers N] [--only NAME]
"""
import argparse
import ast
import os
import queue
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# target file -> the test paths that cover it
TARGETS = {
    "src/quantum_mechanics/hydrogen.py": ["tests/known_answers/test_quantum_mechanics.py", "tests/known_answers/test_qm_formulas.py",
                                          "tests/units"],
    "src/quantum_mechanics/delta_quantum_well.py": ["tests/known_answers/test_quantum_mechanics.py",
                                                    "tests/known_answers/test_qm_formulas.py", "tests/units"],
    "src/quantum_mechanics/infinite_quantum_well.py": ["tests/known_answers/test_quantum_mechanics.py",
                                                      "tests/properties/test_qm_structure.py", "tests/units"],
    "src/quantum_mechanics/quantum_harmonic_oscillator.py": ["tests/known_answers/test_quantum_mechanics.py",
                                                            "tests/known_answers/test_qm_formulas.py", "tests/properties", "tests/units"],
    "src/methods/integrals.py": ["tests/known_answers/test_methods.py"],
    "src/methods/defintegrals.py": ["tests/known_answers/test_methods.py", "tests/known_answers/test_methods_formulas.py"],
    "src/optics/ABCD.py": ["tests/known_answers/test_optics.py", "tests/known_answers/test_optics_formulas.py",
                           "tests/properties/test_conservation.py", "tests/units"],
    "src/optics/Fiber_Bragg_Grating.py": ["tests/known_answers/test_optics.py",
                                          "tests/properties/test_symbolic_vs_numeric.py", "tests/units"],
    "src/statistical_physics/statistical_physics.py": ["tests/known_answers/test_statistical_physics.py",
                                                      "tests/known_answers/test_stat_formulas.py", "tests/properties", "tests/units"],
}
# --runxfail turns expected failures into failures; this one is a known, unfixed bug.
DESELECT = "not test_numeric_magnetization_of_paramagnet"

SWAP = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Div, ast.Div: ast.Mult, ast.Pow: ast.Mult}


def mutation_sites(tree):
    """List (node, description) for every mutable spot inside a function body."""
    sites = []
    for func in ast.walk(tree):
        if not isinstance(func, (ast.FunctionDef, ast.Lambda)):
            continue
        for node in ast.walk(func):
            if isinstance(node, ast.BinOp) and type(node.op) in SWAP:
                sites.append((node, f"{type(node.op).__name__} -> {SWAP[type(node.op)].__name__}"))
            elif isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
                sites.append((node, "drop unary minus"))
            elif (isinstance(node, ast.Constant) and type(node.value) in (int, float)
                  and not isinstance(node.value, bool)):
                sites.append((node, f"{node.value!r} -> {node.value + 1!r}"))
    unique, seen = [], set()
    for node, desc in sites:  # lambdas nested in functions are walked twice
        if id(node) not in seen:
            seen.add(id(node))
            unique.append((node, desc))
    return unique


def mutate(source, index):
    """Return (mutated source, line, description) for mutation number ``index``."""
    tree = ast.parse(source)
    node, desc = mutation_sites(tree)[index]
    if isinstance(node, ast.BinOp):
        node.op = SWAP[type(node.op)]()
    elif isinstance(node, ast.UnaryOp):
        node.op = ast.UAdd()
    else:
        node.value = node.value + 1
    return ast.unparse(tree), node.lineno, desc


def make_workspace():
    work = Path(tempfile.mkdtemp(prefix="mutation-"))
    shutil.copytree(ROOT / "src", work / "src", ignore=shutil.ignore_patterns("__pycache__"))
    (work / "tests").mkdir()
    shutil.copy(ROOT / "tests" / "conftest.py", work / "tests" / "conftest.py")
    for sub in ("units", "known_answers", "properties"):
        shutil.copytree(ROOT / "tests" / sub, work / "tests" / sub, ignore=shutil.ignore_patterns("__pycache__"))
    return work


def run_tests(work, tests, timeout):
    paths = [str(work / t) for t in tests]
    cmd = [sys.executable, "-m", "pytest", "-x", "-q", "-p", "no:cacheprovider", "--runxfail",
           "--import-mode=importlib", "-c", os.devnull, "--rootdir", str(work), *paths]
    cmd += ["-k", DESELECT]
    env = dict(os.environ, PYTHONPATH=str(work / "src"), MPLBACKEND="Agg")
    try:
        proc = subprocess.run(cmd, cwd=work, env=env, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return "timeout"
    return "pass" if proc.returncode == 0 else "fail"


def check_target(rel, tests, workers, timeout):
    source = (ROOT / rel).read_text()
    n = len(mutation_sites(ast.parse(source)))
    spaces = [make_workspace() for _ in range(workers)]
    start = time.monotonic()
    if run_tests(spaces[0], tests, timeout) != "pass":
        sys.exit(f"baseline tests fail for {rel}; fix them before mutating")
    # a mutant that makes sympy hang counts as caught; don't wait the full limit for it
    timeout = min(timeout, max(30, 5 * (time.monotonic() - start)))

    free = queue.Queue()
    for w in spaces:
        free.put(w)

    def one(i):
        work = free.get()  # a workspace holds one mutant at a time
        mutated, line, desc = mutate(source, i)
        (work / rel).write_text(mutated)
        try:
            return i, line, desc, run_tests(work, tests, timeout)
        finally:
            (work / rel).write_text(source)
            free.put(work)

    with ThreadPoolExecutor(workers) as pool:
        results = list(pool.map(one, range(n)))
    for w in spaces:
        shutil.rmtree(w, ignore_errors=True)
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    ap.add_argument("--timeout", type=int, default=300, help="upper limit per mutant, seconds")
    ap.add_argument("--only", help="substring of a target path")
    args = ap.parse_args()
    lines_src = {}
    total = killed = 0
    for rel, tests in TARGETS.items():
        if args.only and args.only not in rel:
            continue
        results = check_target(rel, tests, args.workers, args.timeout)
        survivors = [r for r in results if r[3] == "pass"]
        total += len(results)
        killed += len(results) - len(survivors)
        score = 100 * (len(results) - len(survivors)) / max(1, len(results))
        print(f"\n## {rel}: {len(results)} mutants, {len(survivors)} survived, score {score:.0f}%", flush=True)
        src_lines = lines_src.setdefault(rel, (ROOT / rel).read_text().splitlines())
        for _i, line, desc, _ in survivors:
            print(f"  SURVIVED line {line}: {desc:<22} | {src_lines[line - 1].strip()[:110]}", flush=True)
    print(f"\nTOTAL: {total} mutants, {killed} killed, score {100 * killed / max(1, total):.0f}%")


if __name__ == "__main__":
    main()
