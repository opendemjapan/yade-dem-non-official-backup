#! /bin/bash
blockMesh
cp -r 0_org 0
decomposePar
mkdir spheres

/path/to/yade/install/bin/yade-exec scriptMPI.py > log&

#In yade parallel 
#mpirun --allow-run-as-root -n 2 /path/to/yade/install/bin/yade-exec scriptMPI.py >log&
