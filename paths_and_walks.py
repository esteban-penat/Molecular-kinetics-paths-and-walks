# Code created by Esteban de la Peña Thévenet, A01196629, 07/11/2018
# Updated 20/11/2018
import math
import matplotlib.pyplot as plt
import matplotlib
import random
from scipy import stats
import numpy as np

# Changing the font size of matplotlib
plt.rcParams.update({'font.size': 16})

##################################### VARIABLES #######################################

# Initializing lists of x and y positions for 6 trajectories in the first graph
x1, x2, x3, x4, x5, x6 = [], [], [], [], [], []
y1, y2, y3, y4, y5, y6 = [], [], [], [], [], []

# Initializing lists of x and y points for the scatter and histrogram graphs
x_last1, y_last1, x_last2, y_last2, x_last3, y_last3 = [], [], [], [], [], []

# Receiving input from the user for use as variables
temperature = float(input("Enter the temperature (K): "))
pressure = float(input("Enter the pressure (Pa): "))
diameter = float(input("Enter the molecular diameter (nm): "))*(10**-9)
molar_mass = float(input("Enter the molar mass (g/mol): "))*(10**-3)

# Constant definitions
kb = 1.38064852*(10**-23)
R = 8.314

#######################################################################################
######################################### FUNCTIONS ###################################
#######################################################################################

# Calculates the mean free path for the given variables of temperature, molecular
# diameter, and pressure.
# It returns the calculation, wich ends up defining the variable "distance" in
# micrometers:


def meanFreePath(temp, diam, press):
    return ((kb*temp)/(math.sqrt(2)*(math.pi*(diam**2))*press))*(10**6)

# Calculates the frequency of collisions for the given variables of temperature,
# molecular diameter, and pressure.


def frequencyCollisions(temp, diam, press, MM):
    x = (8*R*temp)/(math.pi*MM)
    velocity = math.sqrt(x)
    return (math.sqrt(2))*(math.pi*(diam**2))*(velocity)*((press)/(kb*temp))

# Calculates the total time taken by a given number of collisions and the frequency
# of collisions


def timeOfWalk(coll, freq):
    return (1/freq)*(coll)*(10**6)

# Given a number of iterations, the function returns a list with x,y values of a single
# random path. It uses de value of "distance", a random angle (between 0 and 360) given
# by the package "random", and sums the new vector to the last position of x and y:


def pathCoordinates(iterations):
    i = [None]*(iterations)
    j = [None]*(iterations)
    theta = 0
    i[0] = 0
    j[0] = 0
    for k in range(1, iterations):
        theta = random.randint(0, 360)
        i[k] = i[k-1] + math.cos(theta)*distance
        j[k] = j[k-1] + math.sin(theta)*distance
    return i, j

# Given a number of trajectories and the number of displacements, the function returns
# the lists of final positions of each trajectorie


def densityMap(trajectories, displacements):
    last_points_x = [None]*trajectories
    last_points_y = [None]*trajectories
    x_coordinates, y_coordinates = [], []
    for trajectorie in range(trajectories):
        x_coordinates, y_coordinates = pathCoordinates(displacements)
        last_points_x[trajectorie] = x_coordinates[displacements-1]
        last_points_y[trajectorie] = y_coordinates[displacements-1]
    return last_points_x, last_points_y


#######################################################################################
############################## CALCULATIONS AND GRAPHS ################################
#######################################################################################


# Getting the mean free path and asigning its value to the variable "distance"
distance = meanFreePath(temperature, diameter, pressure)
# Getting the frequency of collisions and asigning it to "frequency"
frequency = frequencyCollisions(temperature, diameter, pressure, molar_mass)

############################ Plot 1: The 6 random walks ###############################

# Getting the random walks for six paths with 1000 iterations each
x1, y1 = pathCoordinates(1000)
x2, y2 = pathCoordinates(1000)
x3, y3 = pathCoordinates(1000)
x4, y4 = pathCoordinates(1000)
x5, y5 = pathCoordinates(1000)
x6, y6 = pathCoordinates(1000)
# Creating and ploting a figure with the six paths
fig_rw = plt.figure(figsize=(6, 6))
plt.plot(x1, y1)
plt.plot(x2, y2)
plt.plot(x3, y3)
plt.plot(x4, y4)
plt.plot(x5, y5)
plt.plot(x6, y6)
# Modifying figure and axes
axes = plt.gca()
axes.set_xlim([-7, 7])
axes.set_ylim([-7, 7])
plt.xlabel("μm")
plt.ylabel("μm")

############################ Plot 2: The single scatter plot ##########################

# Getting the last points for 4000 trajectories with 1000 displacements
x_last2, y_last2 = densityMap(4000, 1000)
# Creating and ploting the scatter plot
fig_sctr = plt.figure(figsize=(6, 6))
plt.scatter(x_last2, y_last2, s=1)
# Limiting axes to enclose the maximum value of the trajectorie
axes = plt.gca()
axes.set_xlim([-max(x_last2), max(x_last2)])
axes.set_ylim([-max(x_last2), max(x_last2)])
plt.xlabel("μm")
plt.ylabel("μm")

################################ Plot 3: Histogram ####################################

# Creating and ploting the histogram
fig_hist = plt.figure(figsize=(6, 6))
plt.hist(x_last2, bins=100, histtype="bar", rwidth=0.9, density=True)
# Finding minimum and maximum of xticks, to know where to compute the theoretical
# distribution
x_ticks = plt.xticks()[0]
xmin, xmax = min(x_ticks), max(x_ticks)
lnspc = np.linspace(xmin, xmax, len(x_last2))
# Ploting normal distribution
mean_2, s_deviation_2 = stats.norm.fit(x_last2)
pdf_g = stats.norm.pdf(lnspc, mean_2, s_deviation_2)
plt.plot(lnspc, pdf_g, label="Norm2")
plt.xlabel("x / μm")
plt.ylabel("")

################### Plot 4: The scatter plots and histrograms #########################

# Getting the last points for 4000 trajectories with 100 and 10000 displacements
x_last1, y_last1 = densityMap(4000, 100)
x_last3, y_last3 = densityMap(4000, 10000)
# Creating and ploting the scatter plots
fig_sctr = plt.figure(figsize=(6, 6))
plt.scatter(x_last3, y_last3, s=1)
plt.scatter(x_last2, y_last2, s=1)
plt.scatter(x_last1, y_last1, s=1)
# Limiting axes to enclose the maximum value of the 10000 displacement trajectorie
axes = plt.gca()
axes.set_xlim([-max(x_last3), max(x_last3)])
axes.set_ylim([-max(x_last3), max(x_last3)])
plt.xlabel("μm")
plt.ylabel("μm")
# Creating and ploting the histograms
fig_hist = plt.figure(figsize=(6, 6))
################################### Histogram 3 #######################################
plt.hist(x_last3, bins=100, histtype="bar", rwidth=0.9, density=True)
# Finding minimum and maximum of xticks, to know where to compute the theoretical
# distribution
x_ticks = plt.xticks()[0]
xmin, xmax = min(x_ticks), max(x_ticks)
lnspc = np.linspace(xmin, xmax, len(x_last3))
# Ploting normal distribution
mean_3, s_deviation_3 = stats.norm.fit(x_last3)
pdf_g = stats.norm.pdf(lnspc, mean_3, s_deviation_3)
plt.plot(lnspc, pdf_g, label="Norm10000")
################################### Histogram 2 #######################################
plt.hist(x_last2, bins=100, histtype="bar", rwidth=0.9, density=True)
# Finding minimum and maximum of xticks, to know where to compute the theoretical
# distribution
x_ticks = plt.xticks()[0]
xmin, xmax = min(x_ticks), max(x_ticks)
lnspc = np.linspace(xmin, xmax, len(x_last2))
# Ploting normal distribution
mean_2, s_deviation_2 = stats.norm.fit(x_last2)
pdf_g = stats.norm.pdf(lnspc, mean_2, s_deviation_2)
plt.plot(lnspc, pdf_g, label="Norm1000")
################################### Histogram 1 #######################################
plt.hist(x_last1, 100, histtype="bar", rwidth=0.9, density=True)
# Finding minimum and maximum of xticks, to know where to compute the theoretical
# distribution
x_ticks = plt.xticks()[0]
xmin, xmax = min(x_ticks), max(x_ticks)
lnspc = np.linspace(xmin, xmax, len(x_last1))
# Normal distribution
mean_1, s_deviation_1 = stats.norm.fit(x_last1)
pdf_g = stats.norm.pdf(lnspc, mean_1, s_deviation_1)
plt.plot(lnspc, pdf_g, label="Norm100")
# Modifying the figure
plt.xlabel("x / μm")
plt.ylabel("")

######################### Plot 5: Diffusion Constant ##################################

# Creating and ploting the points
fig_lin = plt.figure()
plt.scatter([timeOfWalk(100, frequency), timeOfWalk(1000, frequency),
             timeOfWalk(10000, frequency)],
            [(s_deviation_1**2), (s_deviation_2**2), (s_deviation_3**2)])
plt.plot([timeOfWalk(100, frequency), timeOfWalk(1000, frequency),
          timeOfWalk(10000, frequency)],
         [(s_deviation_1**2), (s_deviation_2**2), (s_deviation_3**2)])
# Using scipy library to get the slope and intercept of the linear regression
slope, intercept, r_value, p_value, std_err = stats.linregress(
    [timeOfWalk(100, frequency), timeOfWalk(1000, frequency),
     timeOfWalk(10000, frequency)],
    [(s_deviation_1**2), (s_deviation_2**2), (s_deviation_3**2)])
# Printing the values of the slope
print("Slope (m^2/s):")
print(slope*(10**-6))
print("Intercept:")
print(intercept)

plt.xlabel("time / μs")
plt.ylabel("<x^2> / μm^2")

# Shows the graphs worked by matplotlib
plt.show()
