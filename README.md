# libphysics

A physics formulary library written in Python for solving problems in symbolic and numerical ways.

## Setting up coding environment

### Create virtual environment

``` sh
conda create -n libphysics python=3.10
conda activate libphysics
```

### Installing requirements

``` sh
pip install -r requirements.txt
pip install --no-deps torchsympy
```

## Running the tests

``` sh
pip install -r requirements-dev.txt
pytest -m "not slow" -n auto   # about 15 s (-n auto runs tests in parallel)
pytest -m slow -n auto         # optics scripts, needs: pip install torch torchquad numba
```

`tests/test_smoke_scripts.py` runs every demo script in `tests/` with all of its blocks switched on (`LIBPHYSICS_TEST_ALL=1`). `tests/units/` checks the physical dimensions of the formularies and the constants in `libphyscon.py` against CODATA. `tests/known_answers/` compares library results with textbook answers, `tests/properties/` checks physical laws (limits, conservation, symmetries) with Hypothesis, and `tests/snapshots/` catches unintended formula changes (see its README to update a snapshot on purpose). Real pytest tests go in those four folders.

`python scripts/mutation_check.py` plants small errors in the tested source files and reports the ones no test catches (about 25 minutes).

## Running a Jupyter Notebook without Installation

With [https://mybinder.org/](https://mybinder.org/), you can run a Jupyter notebook without installing anything on your computer.

### Steps

1. Open the link: Click on the provided mybinder link to launch the notebook environment.

[https://mybinder.org/v2/gh/ferhatpy/libphysics/HEAD](https://mybinder.org/v2/gh/ferhatpy/libphysics/HEAD)

2. Access the notebook: In the window that opens, click on `<###>.ipynb` on the left-hand side.
3. Run the cells: Execute the cells in the notebook by pressing `SHIFT+ENTER`.

## Converting All tests/*.py Files to Jupyter Notebooks

Inside tests folder run
``` sh
jupytext --to notebook *.py
```

## Additional Helps

``` sh
sudo apt install pandoc # Converts a *.ipynb file to a *.pdf file via latex.
```

## Used Tools
- FreeFileSync
- Gittyup
- Kompare
- Spyder
- ?
