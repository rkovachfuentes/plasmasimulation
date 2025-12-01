import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

# assign initial values
B = 0.8 # magnitude of magnetic field (T)
m = 1.67e-27 # mass of particle (kg)
q = 1.602e-19 # charge of particle (C)
E = 2.5e6 # E field (V/m)
ux, uy, uz = 8e5, 8e5, 1e4 # initial velocities
x0, y0, z0 = -.4, 0, 0 # initial values for displacement (m)
N = 2840 # number of time steps

# assign volume element and field region
xMin, xMax, yMin, yMax, zMin, zMax = -0.4, 0.4, -0.2, 0.2, 0, 4
xFMin, xFMax, yFMin, yFMax, zFMin, zFMax = -0.35, 0.35, -0.2, 0.2, -100, 100

# time step
if B == 0:
    h = 1e-9
else:
    h = abs(0.01 * m / (q * B))
print(f"h={h}")

def t_at_n(h,n):
    if n < 0:
        return
    return (n-1)*h

# calculate components of acceleration from lorentz force
def lorentz_acc(q, m, B, vy, vx):
    ax = (q / m)*vy*B
    ay = (q/m)*(E-vx*B)
    az = 0
    return ax, ay, az

def calculate_k1_k2_k3(q, B, h, m, E):
    k1 = (q*B*h)/(2*m)
    k2 = (q*E*(h**2))/m
    k3 = 1/(1+(k1**2))
    return k1, k2, k3

def calculate_displacement_first_time_steps(n,t,x0,y0,z0,ux,uy,uz):
    if n < 1:
        return
    if n == 1:
        x = x0
        y = y0
        z = z0
        vx = ux
        vy = uy
        vz = uz
        ax, ay, az = lorentz_acc(q, m, B, uy, ux)
        first_set = [n, x, y, z, vx, vy, vz, ax, ay, az]
        return first_set
    elif n == 2:
        x = x0 + ux*h
        y = y0 + uy*h
        ax, ay, az = lorentz_acc(q, m, B, uy, ux)
        z = uz*h
        vx = ux + ax*t
        vy = uy + ay*h
        vz = uz
        second_set = [n, x, y, z, vx, vy, vz, ax, ay, az]
        return second_set

def calculate_displacement_late_time_step(n,t,xbehind,x2behind,ybehind,y2behind,k1,k2,k3):
    x = k3*(2*xbehind+((k1**2)-1)*x2behind + 2*k1*ybehind - 2*k1*y2behind + k1*k2)
    y = 2*ybehind - y2behind - k1*x + k1*x2behind + k2
    z = uz*t
    return n, x, y, z

# calculate velocity components
def velocity_components(xahead,xbehind,yahead,ybehind,zahead,zbehind,h):
    vx = (xahead-xbehind)/(2*h)
    vy = (yahead-ybehind)/(2*h)
    vz = (zahead-zbehind)/(2*h)
    return vx, vy, vz

def acc_components(xahead, xcurrent, xbehind, yahead, ycurrent, ybehind, zahead, zcurrent, zbehind, h):
    ax = (xahead - 2*xcurrent + xbehind)/(h**2)
    ay = (yahead - 2*ycurrent + ybehind)/(h**2)
    az = (zahead - 2*zcurrent + zbehind)/(h**2)
    return ax, ay, az

def loop_for_N(N, first_set, second_set, x_list, y_list, z_list, vx_list, vy_list, vz_list, ax_list, ay_list, az_list, t_list):
    for n in range(3,N):
        # print(f"first_set {first_set}")
        # print(f"second_set {second_set}")
        t = t_at_n(h,n)
        t_list.append(t)
        # print("looping")
        xbehind = first_set[1]
        ybehind = first_set[2]
        zbehind = first_set[3]
        x = second_set[1]
        y = second_set[2]
        z = second_set[3]
        ncur, xahead, yahead, zahead = calculate_displacement_late_time_step(n,t,x,xbehind,y,ybehind,k1,k2,k3)
        vx, vy, vz = velocity_components(xahead,xbehind,yahead,ybehind,zahead,zbehind,h)
        ax, ay, az = acc_components(xahead, x, xbehind, yahead, y, ybehind, zahead, z, zbehind, h)
        x_list.append(x)
        y_list.append(y)
        z_list.append(z)
        vx_list.append(vx)
        vy_list.append(vy)
        vz_list.append(vz)
        ax_list.append(ax)
        ay_list.append(ay)
        az_list.append(az)
        first_set = second_set
        second_set = [n, xahead, yahead, zahead, vx, vy, vz, ax, ay, az]
        # print(second_set)
    x_list.append(xahead)
    y_list.append(yahead)
    z_list.append(zahead)
    # print("x_list")
    # print(x_list)
    # print("y_list")
    # print(y_list)
    return x_list, y_list, z_list, vx_list, vy_list, vz_list, ax_list, ay_list, az_list, t_list

def plot_xy_path(x_list,y_list,savePlot=False):
    plt.plot(x_list,y_list)
    plt.xlabel("x position, cm")
    plt.ylabel("y position, cm")
    plt.xlim(-0.4, 0.4)
    plt.ylim(-0.2, 0.2)
    plt.title("Path")
    if savePlot:
        plt.savefig("/Users/rkfuentes/Documents/plasma_project/path_plot.png")
    plt.show()

def plot_time_vs_x_y(t_vals,x_vals, y_vals,savePlot=False):
    plt.plot(t_vals,x_vals,color='blue', label='x')
    plt.plot(t_vals,y_vals,color='red', label='y')
    plt.xlabel("t, s")
    plt.ylabel("position, cm")
    plt.title("Position Over Time")
    plt.legend()
    if savePlot:
        plt.savefig("/Users/rkfuentes/Documents/plasma_project/path_plot.png")
    plt.show()

def plot_time_vs_vx_vy(t_vals, vx_vals, vy_vals, savePlot=False):
    plt.plot(t_vals,vx_vals,color='blue', label='v_x')
    plt.plot(t_vals,vy_vals,color='red', label='v_y')
    plt.xlabel("t, s")
    plt.ylabel("velocity, cm/s")
    plt.title("Velocity Over Time")
    plt.legend()
    if savePlot:
        plt.savefig("/Users/rkfuentes/Documents/plasma_project/path_plot.png")
    plt.show()

def plot_time_vs_ax_ay(t_vals, ax_vals, ay_vals, savePlot=False):
    plt.plot(t_vals,ax_vals,color='blue', label='a_x')
    plt.plot(t_vals,ay_vals,color='red', label='a_y')
    plt.xlabel("t, s")
    plt.ylabel("acceleration, cm/s^2")
    plt.title("Acceleration Over Time")
    plt.legend()
    if savePlot:
        plt.savefig("/Users/rkfuentes/Documents/plasma_project/path_plot.png")
    plt.show()

def plotter_3D(x_vals,y_vals,z_vals,savePlot=False):
    fig = plt.figure()
    ax = fig.add_subplot(111, projection='3d')
    ax.plot(x_vals,y_vals,z_vals)
    plt.show()

insideField = False
# while insideField == False:
    

k1, k2, k3 = calculate_k1_k2_k3(q, B, h, m, E)
n1, x1, y1, z1, vx1, vy1, vz1, ax1, ay1, az1 = calculate_displacement_first_time_steps(1,0,x0,y0,z0,ux,uy,uz)
n2, x2, y2, z2, vx2, vy2, vz2, ax2, ay2, az2 = calculate_displacement_first_time_steps(2,h,x1,y1,z1,vx1,vy1,vz1)
first_set = [n1, x1, y1, z1, vx1, vy1, vz1, ax1, ay1, az1]
second_set = [n2, x2, y2, z2, vx2, vy2, vz2, ax2, ay2, az2]
t1 = 0
t2 = h
t_list = [t1, t2]
x_list = [x1]
y_list = [y1]
z_list = [z1]
vx_list = [vx1, vx2]
vy_list = [vy1, vy2]
vz_list = [vz1, vz2]
ax_list = [ax1, ax2]
ay_list = [ay1, ay2]
az_list = [az1, az2]

xs, ys, zs, vxs, vys, vzs, axs, ays, azs, ts = loop_for_N(N, first_set, second_set, x_list, y_list, z_list, vx_list, vy_list, vz_list, ax_list, ay_list, az_list, t_list)
plot_xy_path(xs,ys)
plot_time_vs_x_y(ts,xs,ys)
plot_time_vs_vx_vy(ts,vxs,vys)
plot_time_vs_ax_ay(ts,axs,ays)
plotter_3D(xs,ys,zs)