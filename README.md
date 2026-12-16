# Dommel

Dommel is an electromagnetic-transient (EMT) simulation engine for
inverter-dominated power grids, written in C++23. It solves the three-phase
network by nodal analysis with the trapezoidal rule and one sparse
factorisation per topology, with synchronous machines and WECC generic
inverters stepped in the loop.

This repository holds the engine's source and the case files of the paper
"Dommel: An Open EMT Engine for Inverter-Dominated Grids".

## Build

Requirements: CMake 3.21 or newer, Ninja, git, and a C++23 compiler. The
engine is built with GCC 14 and Clang 18 on Linux.

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

The first configuration downloads Eigen, toml++, SuiteSparse (KLU) and
FTXUI at pinned versions. The result is the command-line driver
`build/dommel`. The workflow under `.github/workflows/` runs this build
and one case on every push and keeps the binary as an artifact.

## Run a case

```sh
build/dommel run cases/ieee9/fault_b7_tr_scored.toml --out b9.csv
```

The run writes the case's recorded signals to the CSV file.
`--backend klu|eigen` selects the sparse solver and `--threads N` the worker
count of the preparation; the time loop runs on one thread.
`build/dommel tui <case.toml>` opens the case in a full-screen terminal
view, and `build/dommel help` lists the other commands.

## Cases

All cases run at a step of 50 microseconds.

| Case file | Case | Event |
|---|---|---|
| `cases/ieee9/fault_b7_tr_scored.toml` | IEEE 9-bus | fault at bus 7 |
| `cases/ieee9/fault_b8_tr_scored.toml` | IEEE 9-bus | fault at bus 8 |
| `cases/ieee9/fault_b7_ibr3_tr_scored.toml` | IEEE 9-bus with a WECC generic inverter | fault at bus 7 |
| `cases/ieee39/fault_b16_tr_scored.toml` | IEEE 39-bus | fault at bus 16 |
| `cases/ieee39/fault_b3_tr_scored.toml` | IEEE 39-bus | fault at bus 3 |
| `cases/ieee39/fault_b23_tr_scored.toml` | IEEE 39-bus | fault at bus 23 |
| `cases/ieee39/fault_b39_tr_scored.toml` | IEEE 39-bus | fault at bus 39 |
| `cases/ieee39/fault_b16_tiled_1x2_tr_scored.toml` | IEEE 39-bus, two copies | fault at bus 16 of one copy |
| `cases/ieee39/fault_b16_tiled_2x2_tr_scored.toml` | IEEE 39-bus, four copies | fault at bus 16 of one copy |
| `cases/wecc240/trip_1032c_tr_scored.toml` | WECC 240-bus | trip of generator 1032 C |
| `cases/wecc240/fault_b1002_tr_ongrid_scored.toml` | WECC 240-bus | fault at bus 1002 |
| `cases/wecc240/fault_b2404_tr_ongrid_scored.toml` | WECC 240-bus | fault at bus 2404 |
| `cases/wecc240/fault_b8005_tr_ongrid_scored.toml` | WECC 240-bus | fault at bus 8005 |

Each fault is a bolted three-phase fault cleared after five cycles.

The key `refine` of a case file selects the step refinement after an event.
The case files carry `refine = "auto"`, which sizes the refinement windows
from the network's modes (the paper's accuracy mode); on the 240-bus cases
that sizing takes minutes. Without the key the run takes the event step
alone (the paper's default). `refine = "fixed"` with `refine_ratio` (a power of two from 1 to
64) and `refine_window_s` opens a window of that length at that ratio after
every scheduled switching event.

## Layout

| Directory | Contents |
|---|---|
| `include/dommel/` | the public C++ interface |
| `src/emt/` | the time loop, the sparse solvers, the event step and the refinement windows |
| `src/devices/`, `src/control/` | machines, inverters, their controls and the damper's stability certificate |
| `src/build/`, `src/pf/`, `src/grid/` | the network model, the power flow and the three-phase builder |
| `src/rms/` | the phasor-fidelity solver on the same device definitions |
| `src/io/`, `src/cli/`, `src/ui/` | case and result files, the command-line driver and its terminal output |
| `src/rt/` | paced runs against an external controller and their statistics |
| `src/cyber/`, `src/protection/`, `src/stl/` | signal perturbations, relays and signal monitors |
| `cases/` | the case files above with their network and dynamic data |

## Case data

The network and dynamic data under `cases/` come from ParaEMT
(`https://github.com/NatLabRockies/ParaEMT_public`), which is distributed
under the BSD 3-clause licence reproduced in each case directory as
`LICENSE-ParaEMT`.
