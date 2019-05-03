# -*- coding: utf-8 -*-
# https://gitlab.com/yade-dev/trunk/issues/7
# https://answers.launchpad.net/yade/+question/220785
# https://bugs.launchpad.net/yade/+bug/1112763

DbigSphere	= 1.
radius_bigSphere= DbigSphere/2
radius_sph	= DbigSphere/10

# Periodic cell
cellSizes=[DbigSphere*1. , DbigSphere*3. , DbigSphere*3. ]
# NOTE, these settings do not trigger the bug and work fine:
#cellSizes[0]= DbigSphere*1.000000000000001 # ok - Anything bigger  than that works fine
#cellSizes[0]= DbigSphere*0.605             # ok - Anything smaller than that works fine


failCollider=False

for sign in [1.0]:
	print("sign=",sign)
	O.periodic  = True
	O.cell.setBox(Vector3(cellSizes[0],cellSizes[1],cellSizes[2]))
	# Big blue sphere
	center_bigSphere = Vector3(cellSizes[0]/2.,cellSizes[1]/2.,cellSizes[2]*0.7)
	bigSphere        = utils.sphere(center=center_bigSphere, radius=radius_bigSphere, color=(0,0,1))
	# Red small sphere
	center_sph	= Vector3(center_bigSphere[0],	center_bigSphere[1]+1./5.*DbigSphere,	center_bigSphere[2]-DbigSphere/2.-radius_sph)
	sphere		= utils.sphere(center=center_sph, radius=radius_sph, color=(1,0,0))
	O.bodies.append((sphere,bigSphere))        # ok
	#O.bodies.append((bigSphere,sphere))        # does NOT work

	O.engines=[
		ForceResetter(),
		InsertionSortCollider ([Bo1_Sphere_Aabb()], allowBiggerThanPeriod=True),
		InteractionLoop ([Ig2_Sphere_Sphere_ScGeom()],[Ip2_FrictMat_FrictMat_MindlinPhys(),],[Law2_ScGeom_MindlinPhys_Mindlin()]),
		ForceEngine (force=(0,0,-100),ids=[bigSphere.id]),
		NewtonIntegrator (damping=0.5),
	]
	O.dt=0.2*utils.PWaveTimeStep()
	# at O.iter==2 is appears first time and i.isReal == False, at O.iter==4240, i.isReal==True and Overlap 1.1326899061803175e-05
	O.run(2,True)
	try:
		i=O.interactions[bigSphere.id,sphere.id]
		if((i.isReal == False) and (O.iter==2)):
			print("OK so far")
			O.run(4240-3,True)
			wasReal = i.isReal
			O.run(1,True)
			if((wasReal==False) and (i.isReal == True) and (O.iter==4240) and (abs(O.interactions[bigSphere.id,sphere.id].geom.penetrationDepth - 1.1326899061803175e-05) < 1e-15 )):
				print('iter first interaction\tStep',O.iter,'\tOverlap',O.interactions[bigSphere.id,sphere.id].geom.penetrationDepth)
			else:
				failCollider=True
		else:
			failCollider=True
	except Exception as e:
		failCollider=True

#	input("Press Enter to continue...")
#	O.reset()


#flagRFI	= 0
#def recordFirstInteraction():
# global flagRFI,iterFirst
# try:
#  i=O.interactions[bigSphere.id,sphere.id]
#  print('i.isReal ?',i.isReal,'\tStep',O.iter)
#  if i.isReal:
#   if flagRFI==0:
#    iterFirst=O.iter;
#    print('iter first interaction\tStep',O.iter,'\tOverlap',O.interactions[bigSphere.id,sphere.id].geom.penetrationDepth)
#    flagRFI=1
#    O.pause()
# except Exception as e:
#  i=0
#  print('\033[91m failure, caught exception: ',e,'\033[0m')
#
