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
