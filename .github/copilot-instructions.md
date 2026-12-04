# Copilot instructions

## Project structure

- `src/` contains the C++11 simulation. `main.cpp` reads the parameter file and runs the N-body system; `Body`, `Star`, `Planet`, `PlanetSurface`, and `System` implement the simulation.
- `src/Makefile` is the supported build entry point.
- `paramfiles/` contains example simulation inputs, `docs/` contains the user guide, and `plot/` contains legacy Python 2.7 plotting scripts.

## Making changes

- Keep changes compatible with the existing C++11 build and parameter-file format.
- Preserve the simulation's output file formats because the plotting scripts consume them.
- Follow the existing source style and keep changes focused. Avoid unrelated modernization, especially in the legacy plotting scripts.

## Build and validation

- Build with `make -C src`.
- Remove generated object files and the executable with `make -C src clean`.
- There is no automated test suite in the repository. For C++ changes, at minimum build successfully; when practical, run the executable with a suitable example from `paramfiles/` and check its outputs.
- The plotting scripts target Python 2.7 and depend on NumPy, Matplotlib, and SciPy; validate plotting changes with that runtime where available.
