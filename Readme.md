# CREST - Compressible Riemann Euler Simulation Tool

This repository contains a general-usage Finite Volume Method (FVM) solver designed for compressible gas dynamics, with specialized features tailored for the simulation of simplified meso- and micro-scale atmospheric flows. The model solves the Euler equations for gas dynamics, coupled with a gravitational source term, making it highly capable of handling stratified environments.

While it functions as a robust general-purpose CFD tool, its primary goal is to facilitate high-resolution atmospheric simulations by accurately capturing turbulent structures and wave propagation.

## Physical Model

The solver implements the Euler equations. The energy equation is specifically written in a non-conservative form.

The vector of conserved variables is defined as:


$$U=(\rho,\rho u,\rho v,\rho w,L,\phi)^{T}$$

Where:

* $\rho$ is the density.
* $\rho u$, $\rho v$, and $\rho w$ represent the unit momentum in the x, y, and z-directions respectively.
* $E$ is the sum of the internal and kinetic energy , expressed as $E=\rho(e+\frac{1}{2}v^{2})$.
* $\phi$ is a scalar magnitude, by units of mass

## Key Features

* **Numerical Discretization**: Built on a robust Finite Volume Method (FVM) framework.
* **Riemann Solvers**: Includes implementations for computing numerical fluxes at cell interfaces:
  * **Rusanov** (Local Lax-Friedrichs) solver for highly robust, dissipative shock capturing.
  * **HLLC** solver for accurate restoration of contact waves and reduced numerical dissipation.
* **Boundary Conditions**: Supports standard boundary types (e.g., periodic, reflective, outflow) alongside specialized **Atmospheric Boundary Layer (ABL)** conditions to accurately mimic real-world terrain and surface friction interactions.


## Getting Started: Compilation and Usage

The project utilizes `make` for streamlined compilation and build management. It leverages C++20 and OpenMP for multithreaded performance.

### 1. Building the Main Solver

Navigate to the root directory of the project where the `Makefile` is located.

To build the main executable in **release mode** (optimized with `-O3`), simply run:

```bash
make
```

This compiles the source code into the `build/crest_cfd` binary. You can immediately build and execute it using:

```bash
make run
```

If you need to debug your code, you can compile it in **debug mode** (which disables optimizations and adds `-g` for debugging symbols):

```bash
make MODE=debug
```

### 2. Running Built-in Benchmarks

The `Makefile` comes pre-configured with several standard CFD and atmospheric benchmarks. Running these targets will automatically compile the specific benchmark, create the necessary output directories (inside `runs/`), and execute the simulation:

* **Cavity Flow**:
```bash
make cavity_flow
```


* **Kelvin-Helmholtz Instability**:
```bash
make kelvin_helmholtz
```

### 3. Running Tests

To compile and run the test suite (which automatically builds with debug flags):

```bash
make test
```

### 4. Cleaning the Workspace

To remove all compiled binaries and clear out the simulation outputs stored in the `runs/` and `build/` directories:

```bash
make clean
```