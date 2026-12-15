<img src="logo_GReS.png" alt="drawing" width="200"/>

# GReS
Welcome to GReS, the **G**eomechanical **Re**servoir **S**imulator developed at the University of Padova.

GReS is a robust simulator that puts a strong emphasis on geomechanics while also incorporating various other physics such as singlephase flow, multiphase flow and thermal dynamics.

Written in MATLAB, GReS offers maximum flexibility and has been designed to lower the entry barrier for new users, making it accessible to a wide range of researchers and professionals.

We invite you to explore GReS and leverage its powerful capabilities for your geomechanical reservoir simulation needs. 

## Getting started

### Download and initialization

Clone the GReS repository from a terminal:

```bash
git clone https://github.com/andrea-franceschini/GReS.git
cd GReS
```

**Optional — Download third-party libraries.** Third-party libraries are provided as Git submodules. If you need them, run the following command from the GReS root directory:

```bash
git submodule update --init --recursive
```

To initialize GReS, set the MATLAB current folder to the GReS root directory and run:

```matlab
initGReS
```

This adds the GReS directories to the MATLAB search path so you can use its functions and classes from any working folder. Run `initGReS` once per MATLAB session before using GReS.

### Compiling MEX functions

GReS uses several MEX functions to improve computational performance.
MEX functions provide an interface between MATLAB and compiled C++ code, allowing computationally intensive operations to be executed efficiently.

Before compiling, ensure that MATLAB is configured to use a supported C++ compiler.
To configure or verify the compiler, run:

​```mex -setup C++​```

Once the compiler is configured, compile all the required MEX functions by running:

​```compileAll​```

The compilation is generally required only once, after downloading GReS for the first time.
However, recompilation may be necessary if the MEX source files are modified or if the MATLAB version or operating system changes.
Once the initialization and compilation are complete, GReS is ready to run simulations.

## Tutorials and examples

To help new users get familiar with GReS, the `Tutorial` directory provides a step-by-step guide covering the main features of the simulator, from setting up a simulation to running it and visualizing the results.

The `Tests` directory contains a collection of numerical experiments illustrating different capabilities and applications of GReS.
These examples can also serve as a starting point for developing new simulations.

## Publications ##

Link to a publication describing a novel interpolation strategy fot the mortar method:
[Moretto, D., Franceschini, A. & Ferronato, M., _A novel mortar method integration using radial basis functions._ Comput. Math. Appl. 198, 38-58 (2025)](https://doi.org/10.1016/j.camwa.2025.08.008)

Link to a publication describing a stabilized formulation for the mortar method with non-linear contact constraints:
[Moretto, D., Franceschini, A. & Ferronato, M., _A stabilized formulation for the mortar method with non-linear contact constraints._ Appl Math 70, 825–849 (2025)](https://doi.org/10.21136/AM.2025.0149-25)

## Main contributors ##

The code is developed by the research group in Numerical Analysis at University of Padova, under the leadership of Prof. Massimiliano Ferronato. The active members dedicated to this project are:

* Daniele Moretto (PhD student at University of Padova)
* Eduardo da Silva Castro (PostDoc at University of Padova)
* Mattia Lupi (PhD student at University of Padova)
* Andrea Franceschini (assistant professor at University of Padova)

Past members:

* Stefano Nardean (currently at ENI)
* Angelica Righetto (former master student at University of Padova)
