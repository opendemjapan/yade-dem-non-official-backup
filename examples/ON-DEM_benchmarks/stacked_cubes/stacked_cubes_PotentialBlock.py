# -*- encoding=utf-8 -*-
# 2025 © Vasileios Angelidakis <v.angelidakis@qub.ac.uk>
# All rights reserved

# Simulation of granular flows of cubes in a rotating drum, using the Potential Blocks

from yade import pack
from potential_utils import *
import math, os, errno
from numpy import array

# ------------------------------------------------------------------------------------------------------------------------------------------ #
# Material Parameters
cubesmat = O.materials.append(FrictMat(young=-1, poisson=-1, frictionAngle=atan(0.55), density=2500, label='cubesmat'))

Kn = 5e5	#Pa/m | we use a linear contact model, since we use calContactArea=False
Ks = Kn		#Pa/m # FIXME: To be revisited, if we want a different one!
en = 0.73	# FIXME: Incorporate the CoR

#FIXME: Calculate the viscous damping coefficient based on Colin Thornton's formula -> Find my Python code from the 2020 benchmarks


# ------------------------------------------------------------------------------------------------------------------------------------------ #
# Engines
O.engines = [
        ForceResetter(),
        InsertionSortCollider([PotentialBlock2AABB()], avoidSelfInteractionMask=2), #verletDist=0.01, 
        InteractionLoop(
                [Ig2_PB_PB_ScGeom(twoDimension=False, unitWidth2D=1.0, calContactArea=False, label='ig2')],
                [Ip2_FrictMat_FrictMat_KnKsPBPhys(kn_i=Kn, ks_i=Ks, Knormal=Kn, Kshear=Ks, useFaceProperties=False, viscousDamping=0.021, label='ip2')],
                [Law2_SCG_KnKsPBPhys_KnKsPBLaw(neverErase=False, allowViscousAttraction=False, label='law')]
        ),
        NewtonIntegrator(damping=0.0, exactAsphericalRot=True, gravity=[0, 0, -9.81], label='newton'),
]

# ------------------------------------------------------------------------------------------------------------------------------------------ #
# Create cylindrical packing of non-intersecting platonic solids with the same circumradius
edge   = 1		# edge of the cylinder
radius = 0.02*edge	# radius of inner potential particle
color=[1,0,0]

O.bodies.append(cuboid(material=O.materials['cubesmat'], edges=[2*edge, 2*edge, 0.2*edge], r=radius, R=0.0, center=[0,0,-(0.2**edge)/2], mask=1, isBoundary=False, fixed=True, color=[0.9,0.9,0.9]))

O.bodies.append(cuboid(material=O.materials['cubesmat'], edges=[edge, edge, edge], r=radius, R=0.0, center=[0,0,edge/2], mask=1, isBoundary=False, fixed=False, color=[0.2,0.8,0.2]))
O.bodies.append(cuboid(material=O.materials['cubesmat'], edges=[edge, edge, edge], r=radius, R=0.0, center=[0,0,1 * edge + edge/2], mask=1, isBoundary=False, fixed=False, color=[0.4,0.8,0.4]))
O.bodies.append(cuboid(material=O.materials['cubesmat'], edges=[edge, edge, edge], r=radius, R=0.0, center=[0,0,2 * edge + edge/2], mask=1, isBoundary=False, fixed=False, color=[0.6,0.8,0.6]))

# ------------------------------------------------------------------------------------------------------------------------------------------ #
# Visualisation
try:
	from yade import qt
	qt.Controller()
	v = qt.View()
	v.ortho = False
	v.sceneRadius = 2*edge

	v.eyePosition = Vector3(0, 5, 1.2) #radius=0.5 height=1
	v.viewDir = Vector3(0, -1, 0)
	v.upVector = Vector3(0, 0, 1)

	rndr = yade.qt.Renderer()
except:
	pass

# ------------------------------------------------------------------------------------------------------------------------------------------ #
# Timestep
#O.dt = 0.1 * sqrt(O.bodies[0].state.mass / Kn)
O.dt = 1e-6


O.saveTmp()
#O.run()




