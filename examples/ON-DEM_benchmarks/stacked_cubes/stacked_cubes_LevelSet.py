# Using LevelSet for the stacked cubes example of https://on-dem.atlassian.net/wiki/spaces/Index/pages/244711425/Stacked+cubes+case

nameSimu = 'case1' # case1 is the dimensional case of https://on-dem.atlassian.net/wiki/spaces/Index/pages/244711425/Stacked+cubes+case (its Table 1)
from yade import plot

### Material properties ###
O.materials.append(FrictMat(density = 2500
                            ,frictionAngle = 0.55
                            ))
# kn and ks will be assigned directly afterwards, through the engines


### Bodies definition ###
nN, res = 4902, 60 # LevelSet discretization parameters
cube_edge = 1.209e-3
mass = cube_edge**3 * O.materials[-1].density
equivalent_diameter = 2 * ( (cube_edge**3) * 3./(4*pi) )**(1./3)
O.bodies.append(wall(0,2))
for z_a in [0.5,1.5,2.5]:
    O.bodies.append(levelSetBody('box',(0,0,z_a * cube_edge),extents = cube_edge/2 * Vector3.Ones, spacing = cube_edge /res, nSurfNodes = nN, nodesPath = 1, n_neighborsNodes = 6))

### Engines ###
nIter = int(240e6)
O.dt = 1.e-6 # with mass = cube_edge**3 * 2500 ~ 4.4e-6 and kn = 5e5, (mass/kn)**0.5 ~ 3.e-6

gravity_intensity = 9.81 # in the -z direction

O.engines = [ForceResetter()
             ,InsertionSortCollider([Bo1_LevelSet_Aabb(),Bo1_Wall_Aabb()],
                                    verletDist=0)
             ,InteractionLoop(
                 [Ig2_LevelSet_LevelSet_LSnodeGeom()
                  ,Ig2_Wall_LevelSet_ScGeom()],
                 [Ip2_FrictMat_FrictMat_FrictPhys(kn = 5e5, ks = 2e5)],
                 [Law2_ScGeom_FrictPhys_CundallStrack(sphericalBodies=False)]
                 ,warnRoleIg2 = False)
             ,NewtonIntegrator(gravity = Vector3(0,0,-gravity_intensity), label = 'ni')
             ,VTKRecorder(recorders=["lsBodies"], iterPeriod = int(nIter/12.), fileName = nameSimu, multiblockLS = True) # would be post-processed in the Python shell of Paraview with:
             # pvVisu('case1', itSnap = [int(20e6) * cptr for cptr in range(12)], multiblockLS = True) # using pvVisu from trunk/examples/levelSet/pvVisu.py and 'case1' for current nameSimu
             ,PyRunner(command='addPlotData(equivalent_diameter, mass)', iterPeriod = int(1e5), initRun = True )
]
def addPlotData(equivalent_diameter, mass):
    overlaps = nan * numpy.array([1,1,1]) # the overlap at each contact
    forces = nan * numpy.array([1,1,1]) # the z component of the contact force at each contact, as applied from top to bottom and divided by weight (oriented bottomwards), hence expected to be positive
    for idBottom in range(3):
        if O.interactions.has(idBottom, idBottom + 1, True):
            cont = O.interactions[idBottom, idBottom + 1]
            ### Measure of contact forces: ###
            force_on2_from1_z = cont.phys.normalForce[2] + cont.phys.shearForce[2] # as sustained by particle #2 (from particle #1)
            nbr_of_cubes_above = 3 - idBottom # how many cubes we have above the considered contact, basically
            sclFactor = nbr_of_cubes_above * ni.gravity[2] * mass
            if cont.geom.normal[2] > 0: # with normal pointing from id1 to id2, this means id2 is on the top of id1
                forces[idBottom] = - force_on2_from1_z / sclFactor # with a "-" to have the vertical force applied by each cube onto the cube *underneath*. And we divide by an or
            else: # then id2 is underneath id1
                forces[idBottom] = - force_on2_from1_z # with a "-" to have the vertical force applied by each cube onto the cube *underneath*
            ### Measure of overlaps: ###
            overlaps[idBottom] = cont.geom.penetrationDepth / equivalent_diameter
    pos = [O.bodies[idb].state.pos[0] / equivalent_diameter for idb in range(1,4)]
    ang_vel = [O.bodies[idb].state.angVel[0] for idb in range(1,4)]
    plot.addData(it = O.iter
                 ,f01 = forces[0]
                 ,f12 = forces[1]
                 ,f23 = forces[2]
                 ,un01 = overlaps[0]
                 ,un12 = overlaps[1]
                 ,un23 = overlaps[2]
                 ,t = O.time
                 ,x1 = pos[0]
                 ,x2 = pos[1]
                 ,x3 = pos[2]
                 ,w1 = ang_vel[0]
                 ,w2 = ang_vel[1]
                 ,w3 = ang_vel[2]
                 )

### Run ! ###

yade.qt.View()
plot.plots = {'t':('f01','f12','f23'),'t ':('un01','un12','un23'),' t ':('x1','x2','x3'),' t':('w1','w2','w3')}
print('Starting to run for',nIter,'iterations !')
O.run(nIter) # expect ~ 10 hours to complete
plot.plot()
