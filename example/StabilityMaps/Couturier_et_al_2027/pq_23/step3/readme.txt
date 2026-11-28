The third step is the actual computation of the fundamental frequencies over all 2414*1079 pixels of the figure. The x-axis is given by the line of librations centers computed in steps 1 & 2,
and moving vertically on the figure, only DeltaPhi=DeltaLambda_1/p changes. The three semi-major axes are therefore the only changing initial conditions when moving vetically on the figure.

On the x-axis, the initial conditions are given by the file LibCen.txt, while on the other pixels, there are calculated in the main function directly.

Because Aptidal works in parallel over a number of cores that you set in main.c, it needs to be compiled with openmp. Use the provided makefile for this.

To set the number of cores, and number of pixels vertically, modify lines 138 and 79 of main.c, respectively.
Change line 53 of parameters.h to a relevant path.

To launch the computation, copy main.c, parameters.h and makefile to the /src directory of your Aptidal, and run ./aptidal.sh

Should take about 24 hours to run on 36 cores with 1079 pixels vertically.
