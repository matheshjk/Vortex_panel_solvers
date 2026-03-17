# -*- coding: utf-8 -*-
"""
Created on Sat Jul 13 22:16:11 2024

@author: Mathesh JK
"""

import numpy as np
import matplotlib.pyplot as plt

#%% FUNCTIONS
# clockwise vortices are considered positive
def induced_vel(xp, yp, x1, y1): #velocity induced by unit vortex; vortex coordinates, point
    r = np.sqrt((x1 - xp)**2 + (y1 - yp)**2)
    if r < 0.0001:
        u = 0
        v = 0
    else:
        u = (y1 - yp) / (2 * np.pi * r**2)
        v = -(x1 - xp) / (2 * np.pi * r**2)
    return [u, v]


def kinematic_vel(cx, cy, omega):
    #r = np.sqrt(cx**2+cy**2)
    
    kin_u = -cy*omega
    kin_v = cx*omega  #kinematic velocity
    
    return [kin_u,kin_v]



def plots(gamma, shed_vortices_pos, shed_gamma):
    # VELOCITY AND PRESSURE FIELD

    # Grid definition
    x_min, x_max = -3*c, 4*c
    y_min, y_max = -1.5*c, 1.5*c
    x = np.linspace(x_min, x_max, 200)
    y = np.linspace(y_min, y_max, 200)
    X, Y = np.meshgrid(x, y)

    # Velocity field
    U = np.full_like(X, U0)
    V = np.zeros_like(X)

    for k in range(n):
        for i in range(len(x)):
            for j in range(len(y)):
                induced = induced_vel(vx[k], vy[k],X[i, j], Y[i, j])
                U[i, j] += gamma[k] * induced[0]
                V[i, j] += gamma[k] * induced[1]
    
    # Add contribution of shed vortices to the velocity field
    for m in range(len(shed_gamma)):
        if shed_gamma[m] != 0:
            for i in range(len(x)):
                for j in range(len(y)):
                    induced = induced_vel(shed_vortices_pos[m][0], shed_vortices_pos[m][1], X[i, j], Y[i, j])
                    U[i, j] += shed_gamma[m] * induced[0]
                    V[i, j] += shed_gamma[m] * induced[1]

    # Pressure field
    Cp = 1 - (U**2 + V**2) / U0**2


        
    # Plotting velocity contours
    plt.figure(figsize=(15, 9))
    plt.contourf(X, Y, np.sqrt(U**2 + V**2), levels=50, cmap='viridis')
    plt.colorbar(label='Velocity magnitude (m/s)')
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Velocity Contours at {time_plot} s')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.show()

    # Plotting pressure contours
    plt.figure(figsize=(15,9))
    plt.contourf(X, Y, Cp, levels=50, cmap='jet')
    plt.colorbar(label='Pressure coefficient (Cp)')
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Pressure Contours at {time_plot} s')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.grid()
    plt.show()

    # Calculate stream function psi
    psi = np.zeros_like(X)

    for k in range(n):
        for i in range(len(x)):
            for j in range(len(y)):
                induced = induced_vel(vx[k], vy[k], X[i, j], Y[i, j])
                psi[i, j] += gamma[k] * (np.arctan2(Y[i, j] - vy[k], X[i, j] - vx[k]))
    
    # Add contribution of shed vortices to the stream function
    for m in range(len(shed_gamma)):
        if shed_gamma[m] != 0:
            for i in range(len(x)):
                for j in range(len(y)):
                    induced = induced_vel(shed_vortices_pos[m][0], shed_vortices_pos[m][1], X[i, j], Y[i, j])
                    psi[i, j] += shed_gamma[m] * (np.arctan2(Y[i, j] - shed_vortices_pos[m][1], X[i, j] - shed_vortices_pos[m][0]))

    # Plotting streamlines
    plt.figure(figsize=(15, 9))
    plt.streamplot(X, Y, U, V, color='blue', linewidth=0.5, density=1)
    #plt.contour(X, Y, psi, levels=np.linspace(np.min(psi), np.max(psi), 50), colors='blue', linewidths=1)
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Streamlines at {time_plot} s')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.show()
    
#%% GEOMETRY DEFINITIONS

n = 40 # number of vortex panels
c = 1 # chord length
U0 = 1  # inflow velocity
rho = 1.225  # density
q0 = 0.5 * rho * U0**2 # dynamic pressure magnitude
alpha_max = np.deg2rad(10) # degrees

#alpha = np.deg2rad(alpha)

l = c / n # panel length

#unsteady parameters
k = 0.02  #reduced frequency
omega = k*2*U0/c #rad/s

T = 2*np.pi/omega

dt = T/100 #timestep
time = list(np.arange(0,2*T,dt))
time_plot = time[5] #time to plot contours
alpha = []

cl_list = []

shed_vortices_pos = np.zeros((len(time),2)) #shed vortex position x,y
shed_gamma = np.zeros(len(time)) #shed vortex strengths

gamma_bound_history = [0] #to store previous timestep circulation

max_iterations = 1000
tol = 1e-6

for m in range(len(time)):
    #print("newT") 
    t = time[m]
    a = alpha_max*np.sin(omega*t)  #AOA in rad
    alpha.append(a)
    alpha_dot = alpha_max*omega*np.cos(omega*t) #angular velocity of airfoil,aka kinematic vel
    #a = np.deg2rad(a)
    dt = time[2]- time[1]
    
    #Trailing edge positions
    TE_x = np.cos(a)
    TE_y = -np.sin(a)
    
    #update position for existing shed vortices
    for p in range(m):
        if shed_gamma[p] != 0:
            shed_vortices_pos[p][0] += U0*dt
    
   
    # leading edge is reference point
    x_airfoil = [0, c * np.cos(a)]
    y_airfoil = [0, -c * np.sin(a)]

    vpts = [] # vortex points array
    cpts = [] # collocation points array

    for i in range(n):
        v = i * l + (l / 4)
        c = (i + 1) * l - (l / 4)
        
        vpts.append([v * np.cos(a), -v * np.sin(a)])
        cpts.append([c * np.cos(a), -c * np.sin(a)])

    vpts = np.array(vpts)
    cpts = np.array(cpts)

    vx = vpts[:, 0]
    vy = vpts[:, 1]

    cx = cpts[:, 0]
    cy = cpts[:, 1]

   
    U_vec = []

    # normal vectors
    normal_vectors = []
    for i in range(n):
        dx = vx[i+1] - vx[i] if i < n-1 else vx[0] - vx[i]
        dy = vy[i+1] - vy[i] if i < n-1 else vy[0] - vy[i]
        length = np.sqrt(dx**2 + dy**2)
        normal = np.array([-dy/length, dx/length])  # Perpendicular to the panel
        normal_vectors.append(normal)
        U = [U0, 0]
        U_vec.append(U)
        
    normal_vectors = np.array(normal_vectors)
    U_vec = np.array(U_vec)
    
   
    
    #%% VORTEX PANEL METHOD --- UNSTEADY CASE

    A = np.zeros((n, n))
    U_normal = np.zeros(n)
    kinematic_normal = np.zeros(n)
    sv_normal = np.zeros(n) #normal vel induced by shed vortices

    for i in range(n): # for every collocation point
        for j in range(n): # for every vortex point
            q = induced_vel(vx[j], vy[j], cx[i], cy[i]) 
            q_normal = np.dot(q, normal_vectors[i])
        
            A[i][j] = q_normal
            
        U = np.dot(U_vec[i], normal_vectors[i])
        U_normal[i] = U
        
        kinvel = kinematic_vel(cx, cy, alpha_dot)
        kinematic_velocity = np.array([kinvel[0][i], kinvel[1][i]])
        k_normal = np.dot(kinematic_velocity, normal_vectors[i])
        kinematic_normal[i] = k_normal

    
    rhs = -(U_normal+kinematic_normal)
    gamma_bound = np.linalg.solve(A, rhs )

    # print("Solved gamma vector:")
    # print(gamma)
    
    sv_x = TE_x + 0.2*(U0*dt)  #first position of shed vortex
    sv_y = TE_y 
    
    shed_vortices_pos[m][0] = sv_x
    shed_vortices_pos[m][1] = sv_y
    
    #to include influence of shed vortices
    if m == 0:
        total_gamma = np.sum(gamma_bound) 
        
        shed_gamma[m] = 0
        #print("total gamma", gamma_bound,a)
        #print('eeha')
        #continue
    else:
        iteration = 0
        for iteration in range(max_iterations):
            total_gamma = np.sum(gamma_bound)

            shed_gamma[m] = -total_gamma + gamma_bound_history[m-1] #shed gamma strength, Kelvin's theorem
    
            sv_normal.fill(0)  # Reset sv_normal for the current iteration
            for k in range(n):
                for j in range(m+1):  # Only consider shed vortices up to the current time step
                    if shed_gamma[j] != 0:
                        SVX = shed_vortices_pos[j][0]
                        SVY = shed_vortices_pos[j][1]
                        svn = np.dot(induced_vel(SVX, SVY, cx[k], cy[k]), normal_vectors[k])
                        sv_normal[k] += svn * shed_gamma[j]
    
            rhs_new = rhs - sv_normal
            gamma_bound_new = np.linalg.solve(A, rhs_new)
    
            w = 0.75
            gamma_bound = w * gamma_bound + (1 - w) * gamma_bound_new
    
            error = np.abs(gamma_bound - gamma_bound_new)
            if np.all(error < tol):
                print("solution converged")
                break
    
    gamma_bound_history.append(np.sum(gamma_bound))
       
    Lift = rho*U0*np.sum(gamma_bound)
    cl = Lift/(q0*c)
    
    cl_list.append(cl)
    
    print(m)
    # break
    # print("Lift Coefficient:", cl)
    # print("2pi*alpha:", 2*np.pi*a)
    
    if t == time_plot:
        
        print("shed poistion",shed_vortices_pos)
        print("shedgamma", shed_gamma)
        plt.figure(figsize=(10, 10))
        plt.scatter(vx, vy, label='Vortex Points')
        plt.scatter(cx, cy, label='Collocation Points')
        plt.plot(x_airfoil, y_airfoil, label='Airfoil', color='black')
        plt.xlabel('x-coordinate')
        plt.ylabel('y-coordinate')
        plt.legend()
        plt.title(f'Vortex and Collocation Points Distribution at {(time_plot)} s')
        plt.grid(True)
        plt.axis('equal')
        plt.show()
        
        plots(gamma_bound, shed_vortices_pos, shed_gamma)
        
        


plt.figure(figsize = (15,8))
plt.plot(np.rad2deg(alpha),cl_list, linewidth = 2)
plt.xlabel("Angle of Attack [deg]")
plt.ylabel("Lift coefficient [-]")
plt.title("Lift polar for Flatplate using Unsteady Lumped Vortex Method")
plt.grid()



print(cl_list)

alpha_deg = np.rad2deg(alpha)

# Print the angles in degrees as a list
print(alpha_deg.tolist())
