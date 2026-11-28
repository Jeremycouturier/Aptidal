In this example, the libration centers do not correspond to the three-planet angles librating around 180°, but rather around 89.56° and 179.2°
(or around -89.56° and -179.2° for the mirror libration center, which can be reached instead depending on the initial condition).

Without dissipation, LibrationCenterFind does not converge from the initial conditions of parameters.h. This example used to start from the elliptic fixed point
of the averaged model, found with EquilibriumFind. LibrationCenterFind now starts from parameters.h directly, and uses dissipation when the 3-planet angles
circulate or librate with a large amplitude (see ../readme.txt).
