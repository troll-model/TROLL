# TROLL

[![DOI](https://zenodo.org/badge/49142579.svg)](https://doi.org/10.5281/zenodo.14013146)

TROLL 4.0 is an individual- and trait-based model of forest dynamics. The model and its evaluation are described in two companion papers in Geoscientific Model Development:

- Maréchaux I., Fischer F.J., Schmitt S., Chave J. (2025). TROLL 4.0: representing water and carbon fluxes, leaf phenology, and intraspecific trait variation in a mixed-species individual-based forest dynamics model – Part 1: Model description. *Geosci. Model Dev.*, 18, 5143–5204. https://doi.org/10.5194/gmd-18-5143-2025
- Schmitt S., Fischer F.J., *et al.* (2025). TROLL 4.0 … – Part 2: Model evaluation for two Amazonian sites. *Geosci. Model Dev.*, 18, 5205–5243. https://doi.org/10.5194/gmd-18-5205-2025

## Installation

Required:
- CMake Build System, see https://cmake.org
  - Ubuntu: `sudo apt install cmake`
  - macOS: `brew install cmake`
- GNU Scientific Library (GSL) installation, see https://www.gnu.org/software/gsl/
  - Ubuntu: `sudo apt install libgsl-dev`
  - macOS: `brew install gsl`
- C++ compiler, both [`g++`](https://gcc.gnu.org/) (GNU Compiler Collection) and [`clang++`](https://clang.llvm.org/) (C language family frontend for LLVM) work fine
  - Ubuntu: 
    - Default install g++  `sudo apt install g++`
    - Alternatively install clang++ `sudo apt install clang++`
  - macOS: 
    - Default install Xcode Command Line Tools (includes `clang++`): `xcode-select --install`
    - Alternatively install `g++` via Homebrew `brew install gcc`

The following command line can be used to compile the code:

```bash
cd build/
cmake ..
make
```

### Tests

Details in [sanity/README.md](sanity/README.md)

```bash
cd build
make check            # both cases, bitwise (same as make test)
make check-example    # 100 days from bare ground
make check-stand      # 100 days from 1 ha stand restarted from an inventory
make check-tolerance  # on macOS / other compilers
```
These tests check that a change meant to leave results unchanged (refactoring, clean-up, build changes) really does, and make every change of results visible and deliberate.

### Documentation

- [docs/outputs.md](docs/outputs.md): every output file, its columns and units.
- API documentation: `make docs` generates it in `build/docs/html` (requires Doxygen); `make docs-check` also reports coverage and fails on documentation errors.

## Get started

The code of TROLL 4.0 is written in C++ and requires five input files to run a simulation: (i) global parameters (global_inputs), (ii) species parameters (species), (iii) soil characteristics (soil), and finally, meteorological drivers varying at (iv) half-hour (halfhourly_climate) and (v) daily step (daily_climate).

The following command line can be used to run the code:

```bash
./build/TROLL -i./example/global_inputs.txt -s./example/species.txt -m./example/daily_climate.txt -d./example/halfhourly_climate.txt -p./example/soil.txt -o./TROLLv4_test
```

Each option exists as a short (`-i`) and a long (`--input`) form, values can be glued (`-i<file>`) or separated (`--input <file>`), and `./build/TROLL --help` lists every option. Required options are `-i/--input`, `-s/--species`, `-m/--meteorology`, `-d/--daytime-variation`, `-p/--pedology` and `-o/--output`. Optional arguments: `-f <file>` / `--inventory <file>` and `-w <file>` / `--water-content <file>` initialise the forest and soil water from an inventory (e.g. the `_final_pattern.txt` and `_final_SWC3D.txt` outputs of a previous run), and `-l <file>` / `--pointcloud <file>` activates the point-cloud (lidar simulation) output.

## Alternative

TROLL 4.0 can be set-up and run, and its outputs can be analyzed with an updated version of the R package rcontroll (https://github.com/sylvainschmitt/rcontroll/tree/TROLLV4), also available in R through the command:

```R
devtools::install_github("sylvainschmitt/rcontroll", ref = "TROLLV4").
```

The package also provide examples of input files and outputs.

## Help wanted?

Please use issues for any question regarding TROLL.

## Core group

* Jérôme Chave, CNRS, jerome.chave@univ-tlse3.fr
* Isabelle Maréchaux, INRAE, isabelle.marechaux@inrae.fr
* Fabian Fischer, TUM, f.j.fischer@tum.de
* Sylvain Schmitt, CIRAD, sylvain.schmitt@cirad.fr
* Philippe Verley, IRD, philippe.verley@ird.fr

