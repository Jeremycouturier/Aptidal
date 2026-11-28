With these examples, we show how stability maps like the one shown in Fig. 5 of Couturier et al. (2027) can be reproduced.
Fig. 4 of Couturier et al. (2027) corresponds to (p,q) = (1,3), and we also present other examples for other maps.
It can be useful to read Sects. 2.1, 3.5 and 3.6 of the paper before delving into these examples.

Each of these maps is performed in four steps:
1) The x-axis of the figure, that is, the family of libration centers parameterized by n1/n2 is found on two threads, one going towards larger n1/n2, the other towards smaller n1/n2. See Sect. 3.5
2) Then, the module PerHam3pla of the python package celeries is used in order to compute Xi along the family of libration centers.
3) Then, the diffusion of the fundamental frequencies is computed on each pixel of the figure (36 cores on the examples). See Sect. 3.6
4) Finally, the map is plotted with python.
