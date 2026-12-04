Luce - 2D surface flux patterns on bodies inside an N Body integrator
=

This C++ code produces maps of surface flux (longitude/latitude) received by bodies under the effects of an arbitrary number and arrangement of other bodies, such as stars, planets and moons.

This has been developed from progenitor codes whose work was published in:

Forgan, Mead, Cockell & Raven (2015), "Surface flux patterns on planets in circumbinary systems and potential for photosynthesis", International Journal of Astrobiology, Volume 14, Issue 3, pp. 465-478 (DOI:10.1017/S147355041400041X)

Brown, Mead, Forgan Raven & Cockell (2014), "Photosynthetic potential of planets in 3 : 2 spin-orbit resonances", International Journal of Astrobiology, Volume 13, Issue 4, pp. 279-289 (DOI: 10.1017/S1473550414000068)

If you plan to use this code for your own research, or if you would like to contribute to this repository then please get in touch with a brief description of what you would like to do.  I will seek co-authorship for any subsequent publications.

Features:
--------
* Simple orbital setup routines or direct cartesian vector input positions for bodies
* 2D flux and darkness time recorded on any number of bodies
* Planetary Illumination can also be included
* 4th Order Hermite N Body integration (shared variable timestep)
* Library of Python 2.7 plotting scripts (requiring quite some modifications)
* Library of example parameter setups to run


Requirements:
-------------
* C++ compiler (g++ recommended) and Makefile software (e.g. gmake)
* Python for plotting scripts (scripts developed in Python 2.7) - dependencies include numpy, matplotlib, scipy

The code reads in a single input parameter file, which contains a set of global parameters for all bodies in the simulation, along with specific parameters for each
body included in the simulation. Parameter files can either specify the initial positions of all bodies, or the initial Keplerian orbits of all bodies.

Further details of the parameter file structure can be found in the userguide in `\docs`, and example parameter files are given in `\paramfiles`

Once compiled, the code is executed with the command

`> ./luce input.params`

The code was originally developed using the eclipse CDT.  We now recommend using the Makefile in `\src` to compile with g++.

For C++ linting, install `clang-tidy` and run `make -C src lint`. To run
the same check on the staged contents before each commit, install the tracked
Git hook once with `git config --local core.hooksPath .githooks`. This replaces
any existing `core.hooksPath`; integrate the hook manually if you already use
another hook setup. The hook checks all C++ source and test files, including
their headers, and blocks the commit if lint fails. The current configuration
excludes a few checks with existing findings; they can be enabled as those
findings are addressed.

Run the scientific regression checks with `make -C src test`. The target requires
g++ and Python 3, and builds and runs the tests in temporary directories. The
checks use a circular equal-mass binary (quarter-orbit position and energy),
the inverse-square solar flux at 1 AU, and the analytic one-rotation integral
of a cosine illumination pattern. The output integration test checks a 4 by 8
surface grid, multiple sources and surfaces, and a partial final snapshot.
GitHub Actions runs the build and this test target on pushes and pull requests.

Regression cases for known eclipse, planetary radiation, restart, and
flux/darkness time-convergence defects are skipped by default. To run them
while working on fixes, use `LUCE_TEST_KNOWN_ISSUES=1 make -C src test`;
the target is expected to fail until those defects are fixed. Remove the
individual `@known_issue` decorator as each regression is fixed. The radiation
checks use energy conservation for a planet that isotropically reradiates
intercepted light, the current Luce model. The restart check compares Cartesian
states and accumulated surface output with an uninterrupted run, allowing for
the precision of the text output.
