#! /bin/bash
blockMesh
cp -r 0_org 0
decomposePar
mv processor0/0/U processor0/0/U.fluid
mv processor1/0/U processor1/0/U.fluid

#mkdir spheres data
# 6. Create a symbolic link to Yade Install
#ln -s /path/to/yade/install/bin/yade-exec yadeimport.py

#In yade serial:
#python3 scriptMPI.py #> log&
python3 wet_model.py #> log&

#In yade parallel
#mpirun --allow-run-as-root -n 2 python3 scriptMPI.py > log&



#reconstructPar
#foamToVTK
