# Welcome to Aptidal

Aptidal is a software dedicated to the study of planetary systems in chains of mean-motion resonances. It integrates the complete planetary $N$-body problem with high-order symplectic integrators, with or without tides,
and it builds an averaged model of the resonance chain together with a change of variables adapted to it.
Aptidal can find the exact libration centers of a resonance chain, follow their families, and compute the diffusion of the fundamental frequencies in order to produce stability maps.

## Features

- Written in C, with no dependency other than the standard C library
- Numerical integration of the complete Hamiltonian in heliocentric canonical coordinates with symplectic integrators, namely
  - SABAn integrators, $1 \le n \le 10$ (Laskar & Robutel, 2001)
  - SABAH1064 integrator
- Coplanar or 3D systems, with an optional rotation to the invariant plane
- Tides raised by the star on the planets
- First post-Newtonian order of General Relativity (implemented but not yet verified)
- A resume file written during long integrations, so they can easily be restarted
- An averaged model of any resonance chain $p_1 : p_2 : \cdots : p_n$, up to degree 3 in eccentricity, for first-, second- and third-order resonances $p : q$ with $q \le 9$
- A canonical change of variables adapted to the chain (3-planet angles, co-orbital angles and their conjugated actions), computed and displayed by Aptidal
- Integration of the averaged Hamiltonian and search of its fixed points
- Convergence to the exact libration centers of the complete Hamiltonian, and following of their families towards or away from 2-planet resonances
- Fundamental frequencies by frequency analysis, and their diffusion as a chaos indicator (Laskar et al., 1992)
- Step-by-step examples to reproduce published stability maps
- Completely open source. All features are available in the public github repository.
- Runs on Linux.


## Installation

The installation is straightforward. You can install Aptidal with the ```git``` command

	git clone https://github.com/Jeremycouturier/Aptidal.git

or if you prefer, you can simply download this repository to your computer. Using ```git``` is recommended so you can later on get updates by running ```git pull```.
Aptidal only needs ```gcc``` and ```make```.


## Setting up a simulation

In order to set up your simulation, you need to update two files of the ```src``` directory.

The file ```src/parameters.h``` describes the system. In here, you can decide

- What resonance chain to study (two consecutive integers of the chain can be equal for co-orbital planets)
- What are the masses and the initial conditions of the planets (elliptic elements or cartesian coordinates, canonical or not)
- What physical effects to take into account (tides, General Relativity, 3D or coplanar, close encounters)
- What terms to keep in the averaged model (maximum degree in eccentricity, non-resonant terms)
- The output path, which must exist and end with ```/```
- The system of units. By default, the unit of mass is the stellar mass, the unit of length is the initial semi-major axis of the innermost planet and the unit of time is the orbital period of a massless particle at the unit of length
- And much more ...

Every item of the parameter file is commented and explained within the file.

The file ```src/main.c``` decides what Aptidal does with this system. A typical ```main.c``` reads

```c
int main(){
      init();                   //Initializing Aptidal from parameters.h
      transformation_display(); //Displaying the change of variables adapted to the chain
      Hamiltonian_display();    //Displaying the Hamiltonian of the averaged model
      typ X[Nd*how_many_planet + 1];
      X_init(X);                //Reading the initial conditions from parameters.h
      SABAn(.01, 1.e6, 100, X, 4); //Integrating with a SABA4 and a timestep 0.01 for 10^6 units of time, with one output every 100 timesteps
      deallocation();
      return 0;
}
```

The main functions that can be called from ```main.c``` are

| Function | What it does |
|---|---|
| ```SABAn(tau, T, output_step, X, n)``` | Integrates the complete Hamiltonian with a SABAn ($1 \le n \le 10$) for a time ```T``` with a timestep ```tau``` |
| ```SABAH1064(tau, T, output_step, X)``` | Same with a SABAH1064 integrator |
| ```AveragedSABAn(tau, T, output_step, X, n)``` | Integrates the averaged Hamiltonian with a SABAn ($1 \le n \le 6$) |
| ```EquilibriumFind(X, precision)``` | Finds a fixed point of the averaged Hamiltonian. Returns 1 on success and 0 on failure |
| ```LibrationCenterFind(X, tau, T, Hf, N, Hr, epsilon)``` | Converges to a libration center of the complete Hamiltonian |
| ```LibrationCenterFollow(X, tau, T, Hf, N, Hr, epsilon, I, J, dnInJ, nInJ_ex)``` | Follows the family of libration centers with steps ```dnInJ``` in $n_I/n_J$, until $n_I/n_J$ reaches ```nInJ_ex``` |
| ```FundamentalFrequency(tau, T, X, n, n_freq, freq, Hanning_order)``` | Computes the fundamental frequencies on ```n_freq``` consecutive intervals of length ```2T```, giving their diffusion |

The arguments of each function are documented at the beginning of the function in the source code.


## Running a simulation

Once the files ```parameters.h``` and ```main.c``` are updated, you can compile Aptidal and run the simulation from the ```src``` directory all with the unique command

	./aptidal.sh


## Exploiting a simulation

Aptidal gives you two ways to exploit a simulation

- By displaying in the terminal the change of variables adapted to the chain and the Hamiltonian of the averaged model, as well as the progress of the libration center algorithms
- By writing to files, at the output path, the results of the functions called in ```main.c```: the state of the planets during the numerical integrations, the fixed points of the averaged model,
or the family of libration centers (one libration center per line)

During a numerical integration of the complete Hamiltonian, Aptidal also writes a resume file. It gives the lines of ```parameters.h``` that restart the integration from where it was, and is updated every 2% of progress.


## Libration centers

At each iteration, ```LibrationCenterFind``` integrates the system and filters out the slow terms with a frequency analysis. When the 3-planet or co-orbital angles librate with too large an amplitude,
or when they circulate, an artificial dissipation is added to decrease their amplitude, and then removed. The thresholds ```dissipation_amp``` and ```follow_amp``` of ```parameters.h``` control this algorithm.

An initial condition that generally allows the algorithm to converge is as follows

- Semi-major axes such that all 3-planet angles of the chain have a zero initial time-derivative (e.g. $n_1 - 4n_2 + 3n_3 = 0$ for the chain 1:2:3)
- Eccentricities $\sim 10^{-3}$ if $\Delta_{2P1R} > 1$ and $\sim 10^{-2}$ if $\Delta_{2P1R} < 1$
- Mean longitudes such that all 3-planet angles are initially at 180° if $\Delta_{2P1R} > 0$, and at 0° if $\Delta_{2P1R} < 0$, and co-orbital angles at +60° or -60°

Once a first libration center is found, ```LibrationCenterFollow``` follows its family. The algorithm, its parameters and its known limitations are detailed in ```example/LibrationCenters/readme.txt```.


## Stability maps

Aptidal can reproduce the stability maps of resonance chains published in Couturier et al. (2027). Each map is computed in four steps

- The family of libration centers, which is the x-axis of the map, is found with ```LibrationCenterFollow```
- The python packages [resonantstate](https://github.com/adleleu/resonantstate) and [celeries](https://gitlab.unige.ch/delisle/celeries) compute a quantity needed for the next step
- The diffusion of the fundamental frequencies is computed on each pixel of the map. This step runs in parallel and needs Aptidal to be compiled with OpenMP (```gcc -fopenmp```, a makefile is provided)
- The map is plotted with python

Each step is detailed in ```example/StabilityMaps/Couturier_et_al_2027```. Building a map takes a few days.


## Tides and General Relativity

To take into account the tides raised by the star on the planets, set ```tides_bool``` to ```1``` in ```src/parameters.h``` and give the radii, second Love numbers, tidal timelags, structure constants and initial rotations of the planets.
The tidal model is described in Appendix B.2.3 of Couturier et al. (2027).

To take into account the first post-Newtonian order of General Relativity (Saha & Tremaine, 1994), set ```GR_bool``` to ```1``` and give the speed of light in your system of units. This feature is implemented but not yet verified.


## Why Aptidal

General-purpose $N$-body softwares, like REBOUND, can integrate a resonant planetary system, but they know nothing about the resonance chain. Aptidal is built around it: from the chain given in ```parameters.h```,
it computes the averaged Hamiltonian and the resonant variables, and finds where the resonant angles are centered.

Fixed points of an averaged model can be far from the actual libration centers of the system. Aptidal finds the libration centers of the complete Hamiltonian instead, down to a residual libration amplitude that you choose,
including for chains of four planets or more and chains with co-orbital planets. Using Aptidal is therefore relevant if you need exact resonant states, their families, or the stability of the phase space around them.


## Getting started

To quickly get started with Aptidal, download the project to your computer, copy the files ```main.c``` and ```parameters.h``` of ```example/LibrationCenters/1:2:3``` into the ```src``` folder,
set the output path ```pth``` in ```parameters.h``` to a directory that exists on your computer, move to the ```src``` folder and run ```./aptidal.sh```.
This will find a libration center of the chain 1:2:3. Then you can:

- Try the other examples of ```example/LibrationCenters```, with up to five planets and co-orbital planets
- Integrate the solar system for 1.2 million years with ```example/NumericalIntegrations/solar_system``` (about 15 minutes)
- Reproduce the simulations of Couturier et al. (2027) with ```example/NumericalIntegrations/Couturier_et_al_2027```
- Change the resonance chain in ```parameters.h``` and look at the change of variables displayed by Aptidal
- Modify the files ```parameters.h``` and ```main.c``` to explore new possibilities.


## Acknowledgments

If you use this code in a scientific publication, please cite Aptidal.


## Papers

- Dynamics of three-planet zeroth-order resonances with tides

Aptidal is used to study three-planet zeroth-order resonances in chains of planets, with tides. The libration center algorithm (Sect. 3.5), the stability maps (Sect. 3.6) and the tidal model (Appendix B.2.3) are described in this paper.


## Contributors

- Jérémy Couturier, University of Geneva, <https://jeremycouturier.com>

Aptidal was entirely written in C by a human, from early 2024 to late 2026.
Aptidal is open source and you are encouraged to contribute to it.


## License

Aptidal is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

Aptidal is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with Aptidal.  If not, see <http://www.gnu.org/licenses/>.
