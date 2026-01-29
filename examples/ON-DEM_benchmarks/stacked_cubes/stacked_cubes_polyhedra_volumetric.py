# -*- encoding=utf-8 -*-
#
# 3 cubes benchmark as part of ON-DEM Cost Action
#
# The implementation uses volumetric law for contat force calculation
# A "linear" contact stiffness from the volumetric law is used
# Viscous damping is calculated additionally and added through a force correction



# Imports

from yade import plot, polyhedra_utils
from yade import Quaternion
from yade import export
import math
import time

### Function to calculate the equivalent sphere diameter

def equi_sphere_diam(l):
    return 2.0 * ((3.0 * l**3.0) / (4.0 * math.pi)) ** (1.0 / 3.0)

### Function to calculate damping coeff from COR

def cor_to_damp_coeff(e, k, m_red):
    if e < 1E-8:
        return 0.0
    return - 2.0 * math.log(e) * math.sqrt(k * m_red) / math.sqrt(math.pi * math.pi + math.log(e) * math.log(e))

### PARAMETERS

filename_out_yade = "cubes3_output_yade.dat"

save_count = int(1E6)
total_steps = int(240E6)

n_cubes = 3 # number of stacked cubes

eps = 0.0  # some small number for cubes generation


# Physical parameters

g = 9.81       #[m/s^2]
ac = 1.209E-3  #[m] side of cube
mu = 0.55      #[-] friction coefficient
rhoc = 2500    #[kg/m^3] material density
kn = 5.0E5     #[] linear coefficient
poisson = 0.3  #[-] Poisson ratio
dt = 1.0E-6    #[s] time step

en = 0.73      #[] normal COR
et = 0.73      #[] tangential COR


newton_damp = 0.0  # Newton damping

# vol_pow = 1.0/3.0  # 1/3 takes cubed root
vol_pow = 1.0   # volume power

# In this implementation the coeff
# damp_coeff_n = 0.0  # normal damping coeff
# damp_coeff_t = 0.0  # tangential damping coeff


# Dimensions for VTK visualization
Lx = 0.005  # x direction
Ly = 0.005  # y direction
Lz = 0.1    # z direction


# Some calculations
eq_diam = equi_sphere_diam(ac)
mass_cube = ac * ac * ac * rhoc
weight_cube = mass_cube * g
mass_red = mass_cube * 0.5

eq_rad = 0.5 * eq_diam

nu_2 = poisson * poisson
young = 3.0 * kn * (1.0 - nu_2) / eq_rad  #[Pa] Young's modulus
young = 2.0 * young  # Yade thing - takes half of the Young's modulus


# Calc damping coeff
damp_coeff_n = cor_to_damp_coeff(en, kn, mass_red)  # calculate norm damp coeff from COR
damp_coeff_t = cor_to_damp_coeff(et, kn, mass_red)  # calculate tang damp coeff from COR


# Give params to model
m = PolyhedraMat()
m.density = rhoc            #[kg/m^3] material density
m.young = young             #[Pa] Young's modulus'
m.poisson = poisson         #[-] Poisson ratio
m.frictionAngle = atan(mu)  #[rad] friction angle


### Create wall

wall = utils.wall(0, axis=2, sense=1, material=m)

O.bodies.append(wall)

wall_id = wall.id

### Create cubes

init_x = []
cube_id = []
for n in range(0,n_cubes):
    cube_n = polyhedra_utils.polyhedra(m, size=(ac, ac, ac), v=[(ac,ac,0.0),(0.0,0.0,0.0),(ac,0.0,0.0),(0.0,ac,0.0),(0.0,0.0,ac),(ac,ac,ac),(ac,0.0,ac),(0.0,ac,ac)])
    cube_n.state.pos = (0.0, 0.0, (0.5+n)*ac+eps*n)

    O.bodies.append(cube_n)

    init_x.append(cube_n.state.pos[0])
    cube_id.append(cube_n.id)


### Plot and write data in a YADE way

def plotRecordYadeData3():
    step = O.iter

    print(int(step), 'iterations completed')

    c1 = O.bodies[cube_id[0]]
    c2 = O.bodies[cube_id[1]]
    c3 = O.bodies[cube_id[2]]

    disp_x_c1 = c1.state.pos[0] - init_x[0]
    disp_x_c2 = c2.state.pos[0] - init_x[1]
    disp_x_c3 = c3.state.pos[0] - init_x[2]

    angvel_x_c1 = c1.state.angVel[0]
    angvel_x_c2 = c2.state.angVel[0]
    angvel_x_c3 = c3.state.angVel[0]

    try:
        interaction_wc1 = O.interactions[cube_id[0], wall_id]
        fnwc1 = interaction_wc1.phys.normalForce
        knwc1 = interaction_wc1.phys.kn

        interaction_c2c1 = O.interactions[cube_id[1], cube_id[0]]
        fnc2c1 = interaction_c2c1.phys.normalForce
        knc2c1 = interaction_c2c1.phys.kn

        interaction_c3c2 = O.interactions[cube_id[2], cube_id[1]]
        fnc3c2 = interaction_c3c2.phys.normalForce
        knc3c2 = interaction_c3c2.phys.kn

        vertical_force_z_wc1 = fnwc1[2]    # z-component
        vertical_force_z_c2c1 = fnc2c1[2]  # z-component
        vertical_force_z_c3c2 = fnc3c2[2]  # z-component

        overlap_dist_wc1 = fnwc1[2] / knwc1 if knwc1 > 0 else 0.0
        overlap_dist_c2c1 = fnc2c1[2] / knc2c1 if knc2c1 > 0 else 0.0
        overlap_dist_c3c2 = fnc3c2[2] / knc3c2 if knc3c2 > 0 else 0.0

    except KeyError:
        vertical_force_z_wc1 = 0.0  # No contact - no force
        vertical_force_z_c2c1 = 0.0  # No contact - no force
        vertical_force_z_c3c2 = 0.0  # No contact - no force

        overlap_dist_wc1 = 0.0  # No contact - no overlap
        overlap_dist_c2c1 = 0.0  # No contact - no overlap
        overlap_dist_c3c2 = 0.0  # No contact - no overlap

    overlap_dist_mean = (overlap_dist_wc1 + overlap_dist_c2c1 + overlap_dist_c3c2)/3.0
    overlap_dist_max = max(overlap_dist_wc1, overlap_dist_c2c1, overlap_dist_c3c2)

    f01 = vertical_force_z_wc1 / (3.0 * weight_cube)
    f12 = vertical_force_z_c2c1 / (2.0 * weight_cube)
    f23 = vertical_force_z_c3c2 / (1.0 * weight_cube)

    x1 = disp_x_c1
    x2 = disp_x_c2
    x3 = disp_x_c3

    w1 = angvel_x_c1
    w2 = angvel_x_c2
    w3 = angvel_x_c3

    d01 = overlap_dist_wc1
    d12 = overlap_dist_c2c1
    d23 = overlap_dist_c3c2

    dmean = overlap_dist_mean / eq_diam
    dmax = overlap_dist_max / eq_diam




    plot.addData(step=step, f01=f01, f12=f12, f23=f23, dmean=dmean, dmax=dmax, x1=x1, x2=x2, x3=x3, w1=w1, w2=w2, w3=w3)
    plot.saveDataTxt(filename_out_yade)
    # print(O.iter, ' | ', f01, f12, f23, ' | ', d01, d12, d23, ' | ', x1, x2, x3, ' | ', w1, w2, w3)

# Plot the forces between bodies 0-1, 1-2, 2-3, the mean and max overlaps, the horizontal displacement of each cube, and the X angular velocity
plot.plots = {'step': ('f01','f12','f23'), 'step ': ('dmean','dmax'), ' step  ': ('x1', 'x2', 'x3'), 'step   ': ('w1', 'w2', 'w3')}

plot.plot(noShow=False)


### Make a force correction to include viscous damping

def updateForce():
    for i in O.interactions:

        b1 = O.bodies[i.id1]
        b2 = O.bodies[i.id2]

        v1 = b1.state.vel
        v2 = b2.state.vel
        v_rel = v1 - v2

        n = i.geom.normal.normalized()

        v_rel_n = v_rel.dot(n) * n
        v_rel_t = v_rel - v_rel_n


        # Force correction based on relative velocity
        force_corr_n = damp_coeff_n * v_rel_n
        force_corr_t = damp_coeff_t * v_rel_t

        id1 = i.id1
        id2 = i.id2

        O.forces.addF(id1, -force_corr_n-force_corr_t)
        O.forces.addF(id2, force_corr_n+force_corr_t)

### Check unbalanced forces

def checkUnbalanced():
    # at the very start, unbalanced force can be low as there is only few contacts, but it does not mean the packing is stable
    print("unbalanced forces = %.5f, iter %d" % (utils.unbalancedForce(), O.iter))
    for i in range(0,n_cubes):
        cube = O.bodies[cube_id[i]]
        print("position cube %d,: %f, %f, %f" % (i, cube.state.pos[0], cube.state.pos[1], cube.state.pos[2]))

### Export VTK files for ParaView - Particles

def exportVtk():
    print(f"Exporting at iteration {O.iter}")
    prefix = "vtkOut"
    vtk = export.VTKExporter(f"{prefix}-{O.iter:06d}")
    vtk.exportPolyhedra()

    generated_name = f"{prefix}-{O.iter:06d}-polyhedra-00000000.vtk"
    desired_name = f"{prefix}-{O.iter:06d}.vtk"
    if os.path.exists(generated_name):
        os.rename(generated_name, desired_name)
        print(f"Renamed {generated_name} to {desired_name}")
    else:
        print(f"WARNING: Expected file {generated_name} not found!")

### Export VTK files for ParaView - Walls

def exportWall():
    with open(f"wall-{O.iter:06d}.vtk","w") as f:
        x,y,z = wall.state.pos
        n = [0,0,0]
        n[wall.shape.axis] = 1
        nx,ny,nz = n
        f.write(f"# vtk DataFile Version 3.0.\n")
        f.write(f"comment\n")
        f.write(f"ASCII\n")
        f.write(f"\n")
        f.write(f"DATASET POLYDATA\n")
        f.write(f"POINTS 4 double\n")
        f.write(f"{-Lx} {-Ly} 0\n")
        f.write(f"{Lx} {-Ly} 0\n")
        f.write(f"{-Lx} {Ly} 0\n")
        f.write(f"{Lx} {Ly} 0\n")
        f.write(f"\n")
        f.write(f"POLYGONS 2 8\n")
        f.write(f"3 0 1 3\n")
        f.write(f"3 0 2 3\n")


###############################             ENGINES             ###############################
O.engines = [
        ForceResetter(),
        InsertionSortCollider([Bo1_Polyhedra_Aabb(), Bo1_Wall_Aabb(), Bo1_Facet_Aabb()], verletDist=0.0),
        InteractionLoop(
                [Ig2_Wall_Polyhedra_PolyhedraGeom(),
                 Ig2_Polyhedra_Polyhedra_PolyhedraGeom(),
                 Ig2_Facet_Polyhedra_PolyhedraGeom()],
                [Ip2_PolyhedraMat_PolyhedraMat_PolyhedraPhys()],  # collision "physics"
                [Law2_PolyhedraGeom_PolyhedraPhys_Volumetric(volumePower=vol_pow)]  # contact law -- apply forces
        ),
        PyRunner(command='updateForce()', iterPeriod=1),
        NewtonIntegrator(damping=newton_damp, gravity=(0, 0, -g)),
        #PyRunner(command='checkUnbalanced()', iterPeriod=save_count, label='checker', initRun=True),
        #PyRunner(command='exportVtk()', iterPeriod=save_count, initRun=True),
        #PyRunner(command='exportWall()', iterPeriod=save_count, initRun=True),
        PyRunner(command='plotRecordYadeData3()', iterPeriod=save_count, dead=False, initRun=False)
]
###############################################################################################

O.engines[1].verletDist = 0.05*ac
O.dt = dt

### Renderer

try:
	from yade import qt
	qt.Controller()
	v = qt.View()

	rndr = yade.qt.Renderer()
except:
	pass


O.saveTmp()
# O.run(total_steps, True)
O.run(total_steps)
# O.save('./done')
# utils.waitIfBatch()
