# -*- coding: utf-8 -*-
"""
Created on Thu Jul 11 12:03:52 2024

@author: Mathesh JK
"""

import numpy as np
import matplotlib.pyplot as plt

#%% FUNCTIONS
# clockwise vortices are considered positive
def induced_vel(xp, yp, x1, y1): #velocity induced by unit vortex
    r = np.sqrt((x1 - xp)**2 + (y1 - yp)**2)
    if r < 0.0001:
        u = 0
        v = 0
    else:
        u = (y1 - yp) / (2 * np.pi * r**2)
        v = -(x1 - xp) / (2 * np.pi * r**2)
    return [u, v]

def plots(gamma):
    #%% VELOCITY AND PRESSURE FIELD

    # Grid definition
    x_min, x_max = -.5*c, 2.5*c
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

    # Pressure field
    Cp = 1 - (U**2 + V**2) / U0**2



    # Plotting velocity contours
    plt.figure(figsize=(15, 9))
    plt.contourf(X, Y, np.sqrt(U**2 + V**2), levels=50, cmap='viridis')
    plt.colorbar(label='Velocity magnitude (m/s)')
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Velocity Contours for {np.rad2deg(alpha_plot)} degree AoA')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.show()

    # Plotting pressure contours
    plt.figure(figsize=(15,9))
    plt.contourf(X, Y, Cp, levels=50, cmap='jet')
    plt.colorbar(label='Pressure coefficient (Cp)')
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Pressure Contours for {np.rad2deg(alpha_plot)} degree AoA')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.show()

    # Calculate stream function psi
    psi = np.zeros_like(X)

    for k in range(n):
        for i in range(len(x)):
            for j in range(len(y)):
                induced = induced_vel(vx[k], vy[k], X[i, j], Y[i, j])
                psi[i, j] += gamma[k] * (np.arctan2(Y[i, j] - vy[k], X[i, j] - vx[k]))

    # Plotting streamlines
    plt.figure(figsize=(15, 9))
    plt.streamplot(X, Y, U, V, color='blue', linewidth=0.5, density=1)
    #plt.contour(X, Y, psi, levels=np.linspace(np.min(psi), np.max(psi), 50), colors='blue', linewidths=1)
    plt.plot(x_airfoil, y_airfoil, color='black', lw=2)
    plt.title(f'Streamlines for {np.rad2deg(alpha_plot)} degree AoA')
    plt.xlabel('x')
    plt.ylabel('y')
    plt.axis('equal')
    plt.show()
#%% GEOMETRY DEFINITIONS

n = 10 # number of vortex panels
c = 1 # chord length
U0 = 1  # inflow velocity
rho = 1.225  # density
q0 = 0.5 * rho * U0**2 # dynamic pressure magnitude
alpha = np.linspace(-10,10,21) # degrees
alpha_plot = 0 #AOA to plot contours
alpha = np.deg2rad(alpha)
alpha_plot = np.deg2rad(alpha_plot)
l = c / n # panel length
cl_thin_airfoil = 2 * np.pi * alpha


cl_list = []

for a in alpha:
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

    # Calculate normal vectors
    normal_vectors = []
    U_vec = []

    for i in range(n):
        normal = np.array([np.sin(a), np.cos(a)])
        normal_vectors.append(normal)
        U = [U0, 0]
        U_vec.append(U)

    normal_vectors = np.array(normal_vectors)
    U_vec = np.array(U_vec)

    #%% VORTEX PANEL METHOD --- STEADY CASE

    A = np.zeros((n, n))
    U_normal = np.zeros(n)

    for i in range(n): # for every collocation point
        for j in range(n): # for every vortex point
            q = induced_vel(vx[j], vy[j], cx[i], cy[i])
            q_normal = np.dot(q, normal_vectors[j])
            A[i][j] = q_normal
        U = np.dot(U_vec[i], normal_vectors[i])
        U_normal[i] = U

    gamma = np.linalg.solve(A, -U_normal)

    # print("Solved gamma vector:")
    # print(gamma)


    Lift = rho*U0*np.sum(gamma)
    cl = Lift/(q0*c)

    cl_list.append(cl)
    # print("Lift Coefficient:", cl)
    # print("2pi*alpha:", 2*np.pi*a)

    if a == alpha_plot:
        plt.figure(figsize=(10, 10))
        plt.scatter(vx, vy, label='Vortex Points')
        plt.scatter(cx, cy, label='Collocation Points')
        plt.plot(x_airfoil, y_airfoil, label='Airfoil', color='black')

        # for i in range(n):
        #     plt.quiver(cx[i], cy[i], normal_vectors[i, 0], normal_vectors[i, 1], angles='xy', scale_units='xy', scale=0.1, color='r')

        plt.xlabel('x-coordinate')
        plt.ylabel('y-coordinate')
        plt.legend()
        plt.title(f'Vortex and Collocation Points Distribution for {np.rad2deg(alpha_plot)} degree AoA')
        plt.grid(True)
        plt.axis('equal')
        plt.show()


        plots(gamma)

plt.figure(figsize = (15,8))
plt.plot(np.rad2deg(alpha),cl_list,label='Lumped Vortex Element method', linewidth = 2)
plt.plot(np.rad2deg(alpha), cl_thin_airfoil, label='Thin Airfoil (Cl = 2π * alpha)', linestyle='--', linewidth=2)
plt.xlabel("Angle of Attack [deg]")
plt.ylabel("Lift coefficient [-]")
plt.title("Lift polar for Flatplate in Steady flow")
plt.grid()
plt.legend()
plt.show()
