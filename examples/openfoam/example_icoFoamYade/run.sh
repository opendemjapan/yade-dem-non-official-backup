#! /bin/bash
blockMesh
cp -r 0_org 0
decomposePar
mkdir spheres

#In yade parallel
mpirun --allow-run-as-root -n 4 /path/to/yade/install/bin/yade-exec scriptMPI.py
