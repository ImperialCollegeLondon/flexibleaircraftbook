# Software repository for Dynamics of Flexible Aircraft (CUP, 2023)

This repo includes the scripts and notebooks used in the book [Dynamics of Flexible Aircraft](https://www.cambridge.org/9781108420600) by Palacios and Cesnik. Each folder corresponds to a chapter in the book. The name of the script to launch each simulation can be found in the book under the relevant figures.

We welcome contributions and feedback. If you can think of an improvement to the scripts or notebooks, feel free to start a pull request.

## MATLAB scripts

The `*.m` scripts should run on any recent version of MATLAB (last checked in MATLAB R2022b; plain-text Live Scripts `03Airfoil/GLalpha.m`, `03Airfoil/flutter.m`, and `03Airfoil/flutterpk.m` use the MATLAB R2025a+ format). You can also run them in MATLAB Online at:
[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=ImperialCollegeLondon/flexibleaircraftbook)

Toolbox requirements:
- **Control System Toolbox** (`ss`, `tf`, `frd`, `bode`, `step`, `lsim`, `freqresp`, `balreal`, etc.).
- **Robust Control Toolbox** (`fitmagfrd` in Chapters 2, 3, 10, and `extra/raes23/`).

*Note:* `Symbolic Math Toolbox` is no longer required for `03Airfoil/theodorsen_ajbj.m` or `03Airfoil/sears_ajbj.m`.

## Python notebooks

Standalone Jupyter notebooks (`*.ipynb`) accompany the MATLAB scripts in each chapter folder, alongside Python-only notebooks (`03Airfoil/glauert_integrals.ipynb`, `07UnsteadyAero/dynamic_gust.ipynb`, and `08NLBeams/cantilever_static.ipynb`). They rely only on the standard scientific Python stack (Python 3.12+; no third-party control libraries):

```bash
pip install -r requirements.txt
```

To ensure local helper modules import cleanly, launch Jupyter from the relevant chapter folder (for example, `02NonSteadyAtmosphere/` for `helpers_turb.py`, `03Airfoil/` for `airfoil_helpers.py`, or `07UnsteadyAero/` for `helpers_vortex2d.py`).

## Repository contents

| Folder | Description |
| --- | --- |
| [`01Introduction/`](01Introduction/) | Linear time-invariant system examples |
| [`02NonSteadyAtmosphere/`](02NonSteadyAtmosphere/) | Turbulence spectra, correlations, RFAs, and `helpers_turb.py` |
| [`03Airfoil/`](03Airfoil/) | Unsteady thin-airfoil theory, flutter, gusts, turbulence, and `airfoil_helpers.py` |
| [`04RigidAircraft/`](04RigidAircraft/) | Trim and stability of a rigid glider and pitch PSD to turbulence |
| [`05Quasisteady/`](05Quasisteady/) | Flexible glider quasi-steady trim and stability |
| [`06FlexibleAircraft/`](06FlexibleAircraft/) | Free-beam modal and nonlinear elastodynamic simulations (`freebeam/`) |
| [`07UnsteadyAero/`](07UnsteadyAero/) | Discrete-vortex unsteady aerodynamics, ROMs, and `helpers_vortex2d.py` |
| [`08NLBeams/`](08NLBeams/) | Static nonlinear cantilever beam (`cantilever_static.ipynb`) |
| [`10Control/`](10Control/) | LQR/LQG gust alleviation for a 2-DoF airfoil in a turbulent flow |
| [`extra/raes23/`](extra/raes23/) | Loewner matrix aerodynamics, for the book's upcoming second edition |

## Changelog

*Changes from December 2026:*
1. Added standalone Python/Jupyter notebook translations (`*.ipynb`) and shared helper modules across chapters, along with `requirements.txt`.
2. Fixed bugs and improved performance/consistency across Chapters 1, 2, 3, 4, 6 (`freebeam/`), and 7 in both MATLAB and Python (including replacing symbolic partial fractions in `03Airfoil/*_ajbj.m` with `residue`).

*Changes from March 2025:*
1. A list of known [errata](errata.md) in the first edition of the book.
2. The scripts for the [SHARPy](https://www.imperial.ac.uk/aeroelastics/sharpy) simulations (Chapter 9) are now in the [sharpy_cases](https://github.com/ImperialCollegeLondon/sharpy_cases) repository. They need you to [install the latest version of SHARPy](https://ic-sharpy.readthedocs.io/en/latest/content/installation.html) first.

