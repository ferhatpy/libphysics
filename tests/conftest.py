import os
import sys
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")  # no plot windows in tests

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE.parent / "src"))

# Real pytest tests live in these folders. Every other tests/**/test_*.py is a
# demo script paired with a notebook: it runs its code at import time, so pytest
# must not import it; test_smoke_scripts.py runs those in a subprocess instead.
PYTEST_DIRS = {"known_answers", "properties", "snapshots", "units"}


def pytest_ignore_collect(collection_path):
    name = collection_path.name
    if collection_path.suffix == ".py" and name.startswith("test_") and name != "test_smoke_scripts.py":
        if not PYTEST_DIRS & set(collection_path.relative_to(HERE).parts):
            return True
    return None
