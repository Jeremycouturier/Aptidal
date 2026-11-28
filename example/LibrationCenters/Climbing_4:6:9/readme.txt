In this example, we follow the family of libration centers of the chain 4:6:9 towards the 2-planet resonances 2:3 (n1/n2 -> 1.5), where the eccentricities grow.
The masses are those of K2-138 b, c and d (most likely posterior of Leleu et al. (2026a)), as in example/StabilityMaps/Couturier_et_al_2027/pq_23.
The family of that stability map ends at n1/n2 = 1.5002555 (e2 ~ 0.08). Here, we continue it further towards n1/n2 = 1.5, which is more difficult.

The files are:
- main.c                    Calls LibrationCenterFollow from the initial condition of parameters.h, towards smaller n1/n2, until n1/n2 = 1.5.
- parameters_e2~0.11.h      Libration center at n1/n2 = 1.5001725 (e2 ~ 0.110). This is the starting point of LibrationCenters_469.txt.
- parameters_e2~0.12.h      Libration center at n1/n2 = 1.5001498 (e2 ~ 0.122). This is the last libration center of LibrationCenters_469.txt.
- LibrationCenters_469.txt  Family of libration centers obtained by running main.c with parameters_e2~0.11.h. Its columns are given in its header.

In order to run this example, rename one of the two parameter files into parameters.h, set the output path (line 53 of parameters.h) to a path that exists on your
architecture, copy main.c and parameters.h into the /src folder, and run ./aptidal.sh from within the /src folder. Expect several hours of computation.

The arguments of LibrationCenterFollow in main.c are:
- tau = 1/32                 Timestep
- T                          Integration time (60000, increased by LibrationCenterFollow to 20*pi/|nu_3| if needed)
- Hf = 5                     Order of the Hanning filter
- N = 2                      The integrator is a SABA2
- Hr = 110                   Number of harmonics of the frequency analysis filtering
- epsilon = 0.02             Amplitude (in degrees) below which LibrationCenterFind considers that it has converged
- I = 1, J = 2               The family is parameterized by n1/n2
- dnInJ = -6.5*10^-6         Desired step d(n1/n2) (that of the stability map of pq_23)
- nInJ_ex = 1.5              The family is followed until n1/n2 = 1.5


----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


Starting from the parameter file parameters_e2~0.11.h, with follow_amp = 22.5°, we reach eccentricities as high as 0.122, and n1/n2 = 1.5001498.
To go further, restart from the last successfully converged point (in parameters_e2~0.12.h), which follow_amp set to a lower value at line 135.

