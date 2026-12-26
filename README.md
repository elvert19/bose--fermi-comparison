# Bose-Einstein vs Fermi-Dirac statistics simulator

A C program that compares how bosons and fermions occupy energy states and applies the same Fermi-Dirac statistics to electrons in semiconductors, p-n junctions and diodes. It writes CSV files and checks itself against analytic results.

## Build and run

    make              build the simulator and the tests
    make test         run the 65 checks
    make run          run every mode, CSVs go to ./out
    make plots        draw figures from ./out (needs python3, numpy, pandas, matplotlib)

    build/quantum_stats <mode> [options]

## Modes

| mode | what it does |
|---|---|
| occupation | occupation f(x) for Fermi-Dirac, Bose-Einstein, Boltzmann |
| temperature | occupation of a 3D gas at several temperatures |
| mu | chemical potential, energy, heat capacity, condensate fraction |
| classical | approach to the classical limit |
| scales | Fermi energy and condensation temperature of real systems |
| mc, mcscan | Monte Carlo of N particles on box levels, one temperature or a scan |
| semi | electrons and holes in Si, Ge, GaAs |
| pn | p-n junction: built-in voltage, depletion width, Poisson solver |
| diode | diode I-V with diffusion and recombination current |
| menu | interactive menu |
| all | everything except the menu |

## Options

    -o DIR       output directory (default out)
    -N INT       particles for mc (default 100)
    -T FLOAT     temperature for mc (default 20)
    -nmax INT    levels per axis for mc (default 14)
    -seed INT    random seed (default 12345)
    -Na X -Nd X  doping for pn and diode in cm^-3 (default 1e16, 1e17)
    -Tk X        temperature for pn and diode in K (default 300)
    -tau X       recombination lifetime in s (default 1e-6)
    -Rs X        series resistance in Ohm (default 0)
    -area X      diode area in cm^2 (default 1e-4)
    -dEt X       trap level in eV (default 0)

## Layout

    include/      headers
    src/core      random numbers
    src/physics   models, no printing or file output
    src/report    runs a model, prints a summary, writes CSVs
    src/app       main, option parsing, menu
    tests/        one test file per physics module
    tools/        plot.py, check_deps.sh (make check)

Each layer includes only headers from the layers below it.
