The first step to build the stability map is to find the family of libration centers of the chain. This will be the x-axis of the figure.

Aptidal is called twice for this step. Once with direction=1 in main.c, and once with direction=-1. One call will find the family of libration center towards larger
n1/n2 (right of the figure) while the other call will look for the family towards smaller n1/n2 (left of the figure).

Between each call, change the value of the output path in parameters.h (line 53), so that two files with the same name are not written at the same place on disk.
Each call writes a file LibrationCenters_123.txt at that path. In step 2, the file of the call with direction=-1 is named LibrationCenters_left.txt, and that of the call with direction=1 is named LibrationCenters_right.txt.

Only line 62 of main.c and line 53 of parameters.h need to change between each call.

Once main.c and parameters.h are updated, copy them into the /src folder of your local aptidal, and run ./aptidal.sh

Each call should take 1 or 2 days to complete.
