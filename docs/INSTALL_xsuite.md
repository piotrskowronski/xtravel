# xsuite developer install (Fedora 44, system Python 3.14, no venv)

Repositories cloned here (from https://github.com/xsuite/), 2026-12-20:

| repo     | version            | role for TRAVEL port                               |
|----------|--------------------|----------------------------------------------------|
| xobjects | v0.8.0             | C-kernel / memory layer (CPU, OpenMP, CUDA, OpenCL)|
| xdeps    | v0.11.2            | knobs/expressions                                  |
| xtrack   | v0.122.0           | elements, Line, tracker (drift, quad, Cavity, ...) |
| xpart    | v0.23.26           | particle generation / matching                     |
| xfields  | v0.28.2            | **space charge** (FFT Poisson solvers, SpaceChargeBiGaussian, ...) |
| xwakes   | v0.2.13            | wakefields (optional)                              |
| xcoll    | v0.13.3            | collimation (not needed, kept for completeness)    |
| xsuite   | v0.72.0-2          | prebuilt-kernel mechanism                          |

## 1. RPM packages (as root)

Already present: python3-devel gcc gcc-c++ libgomp python3-numpy python3-scipy
python3-pandas python3-cffi python3-setuptools python3-matplotlib python3-pytest
python3-tqdm python3-requests python3-pyyaml python3-sympy python3-psutil
python3-ipython python3-pydot fftw-devel git ccache

Required (build + runtime):

    sudo dnf install python3-Cython python3-wheel python3-lark \
                     python3-ruamel-yaml python3-poetry-core meson \
                     python3-setuptools_scm python3-rich

Tests / development (recommended):

    sudo dnf install python3-pytest-mock python3-pytest-xdist python3-h5py \
                     python3-requests-mock

Optional – OpenCL context on CPU (lets you test the GPU code path without a GPU):

    sudo dnf install python3-pyopencl pocl

## 2. Not packaged in Fedora -> pip --user

* `madng-tpsa` (hard runtime dependency of xtrack; cp314 wheel exists; needs python3-rich)
  -- ALREADY INSTALLED to ~/.local on 2026-12-20
* `nafflib`, `cpymad`, `tfs-pandas`, `PyHEADTAIL`, `pytest-html` (tests only, optional)

## 3. Editable install (as user, after step 1)

    cd ~/cern/xSuite
    pip install --user madng-tpsa nafflib
    for p in xobjects xdeps xtrack xpart xfields xwakes xcoll; do
        pip install --user --no-build-isolation --no-deps -e $p
    done
    pip install --user --no-build-isolation --no-deps -e xsuite
    xsuite-prebuild regenerate --kind serial,openmp   # optional, speeds up first use

`--no-deps` keeps pip from replacing the RPM numpy/scipy/pandas;
`--no-build-isolation` makes the builds use the RPM Cython/setuptools.

## 4. Smoke test

    cd ~ && python3 -c "import xtrack as xt, xfields as xf, xpart as xp; print(xt.__version__, xf.__version__)"
    cd xobjects && python3 -m pytest -q -n 8 tests

## Status / gotchas (2026-12-20)
* All 8 packages installed editable into ~/.local; xobjects tests: 316 passed, 4 skipped.
* Do NOT run python from ~/cern/xSuite itself: the repo folders (xtrack/, xfields/...)
  shadow the real packages as empty namespace packages ("no attribute 'Line'").
  Run scripts from anywhere else, and run pytest from inside a repo (e.g. cd xtrack; pytest tests).
