#! /bin/bash
blockMesh
cp -r 0_org 0
decomposePar
mkdir spheres
touch terminalV.foam
/path/to/yade/install/bin/yade-exec  scriptMPI.py > log&

