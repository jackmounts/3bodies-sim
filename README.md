# Three-Body Problem simulation

This project is a live visualization of the planar three-body problem built in Julia. Three bodies move under Newtonian gravity using a velocity-Verlet integrator with softening to keep the simulation stable. At startup, bodies are placed uniformly within a random annulus (a ring between two concentric circles). Each body’s initial velocity points toward the opposite side of the outer circle with a small randomized angular offset, helping avoid immediate collisions while still producing chaotic dynamics. Trails show recent motion so you can observe structures like near-resonant loops, exchanges, and ejections over time. A PNG snapshot is saved automatically on exit to the `snapshots/` folder with a timestamped filename. It should work on most Linux desktops with an OpenGL-capable driver.

![Simulation Snapshot](snapshots/3bs-snapshot-2008144403.png)

## Install Julia

Download and install Julia: <https://julialang.org/downloads/>

## Install dependencies

This project uses only two non-stdlib packages: GLMakie (for the live window) and CairoMakie (for saving PNG snapshots after the window closes).

Run this once to install them:

```bash
julia -q -e 'using Pkg; Pkg.add(["GLMakie","CairoMakie"])'
```

## Run the sim

From the project folder, run:

```bash
julia main.jl
```

- A GLMakie window will open and animate the system.
- On exit, a PNG snapshot is written to `snapshots/` with a timestamped name.

There is a known error while closing the window if it's not selected -> snapshot won't function somehow but I'm too lazy to find a solution :)
