from yade import plot, polyhedra_utils

########## CONSTANTS
a = 0.01 # dimension of the sample cuboid
power = 1# power in the constitutive law
v = 0.0001 # loading velocity

# other settings

# ScGeom or Volumetric
scGeom = True

if scGeom:
	Ig2 = Ig2_Polyhedra_Polyhedra_ScGeom()
	Ip2 = Ip2_ViscElMat_ViscElMat_ViscElPhys()
	Law2 = Law2_ScGeom_ViscElPhys_Basic()
else:
    Ig2 = Ig2_Polyhedra_Polyhedra_PolyhedraGeom()
    Ip2 = Ip2_PolyhedraMat_PolyhedraMat_PolyhedraPhys()
    Law2 = Law2_PolyhedraGeom_PolyhedraPhys_Volumetric()
    
########## MATERIALS
# I don't prescribe here any properties, default values can be found here: https://yade-dem.org/doc/yade.wrapper.html?highlight=polyhedra#yade.wrapper.PolyhedraMat
# But we will also try to measure it.
if scGeom:
    M1 = ViscElMat(en=0.73, et=0.73,label = 'M1')
    M1_id = O.materials.append(M1)
    M1.young = 0.8e9 * 0.015# i know this factor 0.015 from calibration
else:
    M1 = PolyhedraMat(label = 'M1')
    M1_id = O.materials.append(M1)
    M1.young = 0.8e9
########## FUNCTIONS
def addData():
    fz1 = O.forces.f(bottom_plate_id)[2]
    fz2 = O.forces.f(sample_id)[2]
    force = (fz2-fz1)/2
    
    displ = sample.state.displ()[2]
    
    plot.addData(t = O.time, i = O.iter, force = force, displ = displ)

def controller(max_displ = 0.0001):
    """
    Simple function for controlling simulation. Stops simulation if total displacement is greater than max_displ.
    """
    if abs(plot.data['displ'][-1]) > max_displ :
        O.pause()
        #actual plotting
        plot.plot(subPlots = False) # subPlots = False will show separate plots in separate windows



########## BODIES
# Define compressing plates. Currently, for clarity use the same material as the sample.
bottom_plate = polyhedra_utils.polyhedra(M1, v= [(-a,-a,-a/2),(-a,a,-a/2),(-a,a,0),(-a,-a,0),(a,-a,-a/2),(a,a,-a/2),(a,a,0),(a,-a,0)], fixed = True)

# Define sample.
sample = polyhedra_utils.polyhedra(M1, v= [(-a/2,-a/2,0),(-a/2,a/2,0),(-a/2,a/2,a),(-a/2,-a/2,a),(a/2,-a/2,0),(a/2,a/2,-0),(a/2,a/2,a),(a/2,-a/2,a)], fixed = True)
# Add bodies to simulation.
bottom_plate_id, sample_id = O.bodies.append([bottom_plate, sample])
# Set up the velocity of the plates
sample.state.vel = (0,0,-v)
# set current positions as reference (for easier displacement measurement)
setRefSe3()

######### ENGINES
O.engines=[
     ForceResetter(),
     InsertionSortCollider([Bo1_Polyhedra_Aabb()]),
     InteractionLoop(
                [Ig2],
                [
                        Ip2
                ],
                [Law2],
     ),
     NewtonIntegrator(),
     PyRunner(command='addData()', iterPeriod = 100),
     PyRunner(command='controller()', iterPeriod = 100),
]

######## PLOTS
# setting up figures
plot.plots = {'displ':(('force','b--'),)}
plot.plot()
######## set time step and run
### this function may is not present yes in your version, hence I will set the step manually.
#O.dt = 0.5*polyhedra_utils.PWaveTimeStepPoly()
if scGeom:
    O.dt = 0.001*PWaveTimeStep()
else:
    O.dt = 0.1*PWaveTimeStep()

#O.run()
