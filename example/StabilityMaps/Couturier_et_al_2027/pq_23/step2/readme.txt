In the second step, we merely compute Xi with python (a quantity appearing in Eq. 14 of the paper) as well as some other quantities needed in step 3.
The python packages "resonantstate.ell_to_3P0R" (https://github.com/adleleu/resonantstate) and "celeries.perham3pla" (https://gitlab.unige.ch/delisle/celeries) are needed for this step

We have two files named LibrationCenters_left.txt and LibrationCenters_right.txt. Make sure that the python script has their path properly set up, and launch it.
The script first concatenates both files into a single family of libration centers sorted by increasing n1/n2: the file LibrationCenters_left.txt is reversed, and the libration center
common to both files (their first point) is kept only once. This gives 2414 libration centers, that is, the 2414 horizontal pixels of the map.
The script then writes the file LibCen.txt, needed in step 3.
This step lasts a few minutes at most.
