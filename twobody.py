"""
twobody.py
@author: norah
"""
import numpy as np
from matplotlib import pyplot as pp

#Constants 
M_E = 1/332900 #solar masses 
M_S = 1 #solar masses
G = 4*(np.pi**2) #au^3 yr^-2 M_sun^-1

#Functions
def acceleration(r_x, r_y):
    r_arrow = np.array([-r_x, -r_y]) #2D vector pointing from the Earth to the Sun
    r_magnitude = np.sqrt((r_x**2)+(r_y**2)) #Earth-Sun distance (scalar)
    F_G = (( G *M_S * M_E) / (r_magnitude**3) ) * r_arrow #2D force vector
    a = F_G / M_E #2D acceleration vector
    return a

#Initial Values
years = 5 #years
delta_t = 0.002 #years
time = np.arange(0, years, delta_t)

r_x = np.zeros(len(time))
r_x[0] = 1 #AU
r_y = np.zeros(len(time))
r_y[0] = 0 #AU
v_x = np.zeros(len(time))
v_x[0] = 0 #AU/yr
v_y = np.zeros(len(time))
v_y[0] = 2*(np.pi) #AU/yr

#Implementation of the Euler-Cromer method
i = 1
while i < len(time):
    a = acceleration(r_x[i-1], r_y[i-1]) #index 0 is x, index 1 is y
    
    #updating x-position
    v_x[i] = v_x[i-1] + a[0]*delta_t
    r_x[i] = r_x[i-1] + v_x[i]*delta_t
    
    #updating y-position
    v_y[i] = v_y[i-1] + a[1]*delta_t
    r_y[i] = r_y[i-1] + v_y[i]*delta_t
    
    i += 1

#Plotting x-position against y-position.
pp.figure(figsize=(6,6))
pp.plot(r_x, r_y,color='blue',label="Orbit of Earth")
pp.scatter([0],[0],color='gold',label="Sun")
pp.xlabel("X-Position (AU)")
pp.ylabel("Y-Position (AU)")
pp.title("Earth's Orbit Over 5 Years")
pp.legend(loc='upper right')
pp.savefig('twobody1.png')