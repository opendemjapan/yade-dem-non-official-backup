import matplotlib.pyplot as plt
import numpy as np

def read_data(filename):
    times = []
    velocities = []
    positions = []

    with open(filename, 'r') as file:
        # Skip header line if there is one
        header = file.readline()

        for line in file:
            # Split the line into values
            values = line.strip().split()
            if len(values) == 3:
                time, velocity, position = map(float, values)
                times.append(time)
                velocities.append(velocity)
                positions.append(position)

    return times, velocities, positions

def read_forces(filename):
    Time, Fx, Fy, Fz = [], [], [], []
    with open(filename) as f:
        for i, line in enumerate(f):
            if i < 2:  # Skip the header line
                continue
            cols = line.split()
            if len(cols) == 4:  # Ensure there are exactly 4 columns
                t, fx, fy, fz = map(float, cols)
                Time.append(t)
                Fx.append(fx)
                Fy.append(fy)
                Fz.append(fz)
    return Time, Fx, Fy, Fz




################ Analytical solution ############
densityF=1000
densityF2=1000
nu=0.0001
nu2=0.0005
mu=densityF*nu
mu2=densityF2*nu2
densityParticle=1500
Radius=0.001
g=-9.81
Vol=4*np.pi*Radius**3/3

weightValues=[densityParticle*Vol*g,densityParticle*Vol*g]
ArchValues=[densityF*Vol*-g,densityF*Vol*-g]
print ("ArchValues: ",ArchValues)


TermVel_analytical=(2*Radius*Radius*(densityParticle-densityF)*g)/(9*mu)
TermVel_analytical2=(2*Radius*Radius*(densityParticle-densityF)*g)/(9*mu2)
Drag_analytical=-6*np.pi*mu*Radius*TermVel_analytical
DragValues=[Drag_analytical,Drag_analytical]
Fy_Total=[Drag_analytical+densityF*Vol*-g,Drag_analytical+densityF*Vol*-g]

Reyonolds=abs(densityF*2*Radius*TermVel_analytical)/mu
print ("Reynolds number: ",Reyonolds)
print ("Terminal velocity: ",TermVel_analytical)


################ Plots ############

filename = 'data.txt'
times, velocities, positions = read_data(filename)


filename = 'dataForces.txt'
Time_f, Fx, Fy, Fz  = read_forces(filename)


timeStep=1e-5
# maxT= (len(Fy_drag)*timeStep)
# timesF=np.arange(0,maxT,timeStep)


timeAnalytical=[times[0],times[-1]]
velAnalytical=[TermVel_analytical,TermVel_analytical]
velAnalytical2=[TermVel_analytical2,TermVel_analytical2]


fig, axs = plt.subplots(nrows=3, ncols=1, figsize=(10, 12))
# Plot Time vs Velocity
axs[0].plot(times, velocities, marker='None', linestyle='--', color='b')
axs[0].plot(timeAnalytical, velAnalytical, marker='None', label='$ v_t= \\frac{2 R^2 (\\rho_p -\\rho_f) g}{9 \\mu}$', linestyle='-', color='k')
axs[0].plot(timeAnalytical, velAnalytical2, marker='None', label='$ v_{oil}= \\frac{2 R^2 (\\rho_p -\\rho_f) g}{9 \\mu_{oil}}$', linestyle='-', color='gray')
# axs[0].set_xlabel('Time')
axs[0].set_ylabel('Velocity')
axs[0].legend()

# Plot Time vs Position
axs[1].plot(times, positions, marker='None', linestyle='--', color='b')
axs[1].set_ylabel('Position')


# Plot Forces
axs[2].plot(Time_f, Fy, label='Drag + Archimedes force', linestyle='--', color='b')
axs[2].plot(timeAnalytical, ArchValues, label='Analytical buoyancy', color='orange')
axs[2].plot(timeAnalytical, DragValues, label='Analytical drag - $F_d= 6 \pi \\mu R v_t$', color='green')
axs[2].plot(timeAnalytical, Fy_Total, label='Analytical total force', color='k')


axs[2].set_xlabel('Time [s]')
axs[2].set_ylabel('Force [N]')
axs[2].legend()

# Adjust layout
plt.tight_layout()

# Show plots
plt.savefig("terminalVel.png")
plt.show()
