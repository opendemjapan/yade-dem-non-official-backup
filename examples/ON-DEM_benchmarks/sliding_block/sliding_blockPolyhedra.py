from yade import polyhedra_utils, plot
import numpy as np

#### CONSTANTS
base_w = 0.6
base_l = 3
base_h = 1.5

block_w = 0.6
block_l = 0.6
block_h = 0.3

alpha = np.arctan(base_h / base_l)

########## functions 
def addPlotData():
    t = O.time
    analytical_v =  1.754866 * t
    analytical_u =  0.877433 * t ** 2
    v = O.bodies[0].state.vel.norm()
    u = O.bodies[0].state.displ().norm()
    
    plot.addData(t = t, analytical_v = analytical_v, analytical_u = analytical_u, v = v, u = u)
    

#### 2D block corners (quick precomputation)
# block on the top of inclined plane
shift_by_h = Vector3(block_h * np.sin(alpha), block_h * np.cos(alpha), 0)
shift_by_length = Vector3(block_l * np.cos(alpha), -block_l * np.sin(alpha), 0)

c1 = Vector3(0, base_h, 0)
c2 = c1 + shift_by_h 
c3 = c2 + shift_by_length
c4 = c1 + shift_by_length

#### 2D base corners
b1 = Vector3(0, 0, 0)
b2 = Vector3(0, base_h, 0)
b3 = Vector3(base_l, 0, 0 )

#### adding thickness
block_2D_vertices = [c1,c2,c3,c4]
block_3D_vertices = block_2D_vertices + [c + Vector3(0,0,block_w) for c in block_2D_vertices]

base_2D_vertices = [b1,b2,b3]
base_3D_vertices = base_2D_vertices + [b + Vector3(0,0,base_w) for b in base_2D_vertices]

### material
mat = PolyhedraMat(young = 40e9, density = 2700, frictionAngle = np.arctan(0.3))
O.materials.append(mat)

### append bodies
base = polyhedra_utils.polyhedra(mat, v = base_3D_vertices, color = (0,1,0), fixed = True)
block = polyhedra_utils.polyhedra(mat, v = block_3D_vertices, color = (0,0,1), fixed = False)

O.bodies.append([block,base])

### Engines
O.engines = [
        ForceResetter(),
        InsertionSortCollider([Bo1_Polyhedra_Aabb()], label="collider"),
        InteractionLoop(
                [Ig2_Polyhedra_Polyhedra_PolyhedraGeom()],
                [
                        Ip2_PolyhedraMat_PolyhedraMat_PolyhedraPhys()
                ],
                [Law2_PolyhedraGeom_PolyhedraPhys_Volumetric()],
        ),
        NewtonIntegrator(damping=0.00, gravity=[0, -9.81, 0], label="newton"),
        PyRunner(command = "addPlotData()", virtPeriod = 0.01)
]

plot.plots = {'t':('u', ('analytical_u','k:'))}

setRefSe3()

plot.plot()

O.dt = 1e-5
