"""
threebody.py
@author: norah
"""
import numpy as np
from matplotlib import pyplot as pp

#Constants
M_S = 1 #solar masses
M_J = (1/1048)*1000 #solar masses
M_E = 1/332900 #solar masses
G = 4*(np.pi**2) ##au^3 yr^-2 M_sun^-1

#Functions
def grav_force(M1, r_x_1, r_y_1, M2, r_x_2, r_y_2):
    #Usage: 1 is the body exerting the force. 2 is the body experiencing the force.
    x = r_x_1 - r_x_2
    y = r_y_1 - r_y_2
    r_arrow = np.array([x,y]) #position vector from 2 to 1
    r_magnitude = np.sqrt((x**2)+(y**2)) #scalar distance
    F_G = ((G*M1*M2)/(r_magnitude**3))*r_arrow #2D force vector
    return F_G

def update_a(r_x_earth, r_y_earth, r_x_jupiter, r_y_jupiter, r_x_sun, r_y_sun):
    sun_on_earth = grav_force(M_S, r_x_sun, r_y_sun, M_E, r_x_earth, r_y_earth)
    jupiter_on_earth = grav_force(M_J, r_x_jupiter, r_y_jupiter, M_E, r_x_earth, r_y_earth)
    a_earth = (sun_on_earth + jupiter_on_earth)/M_E
    
    sun_on_jupiter = grav_force(M_S, r_x_sun, r_y_sun, M_J, r_x_jupiter, r_y_jupiter)
    earth_on_jupiter = grav_force(M_E, r_x_earth, r_y_earth, M_J, r_x_jupiter, r_y_jupiter)
    a_jupiter = (sun_on_jupiter + earth_on_jupiter)/M_J
    
    earth_on_sun = grav_force(M_E, r_x_earth, r_y_earth, M_S, r_x_sun, r_y_sun)
    jupiter_on_sun = grav_force(M_J, r_x_jupiter, r_y_jupiter, M_S, r_x_sun, r_y_sun)
    a_sun = (earth_on_sun + jupiter_on_sun)/M_S
    
    updates_list = np.array([a_earth, a_jupiter, a_sun])
    return updates_list

#Initial Values
years = 40 #years
delta_t = 0.0001 #years
time = np.arange(0, years, delta_t)

x_adjust = 0.0049600882 

#Earth
earth_r_x = np.zeros(len(time)) 
earth_r_x[0] = 1 - x_adjust #AU
earth_r_y = np.zeros(len(time)) 
earth_r_y[0] = 0 #AU
earth_v_x = np.zeros(len(time))
earth_v_x[0] = 0 #AU/yr
earth_v_y = np.zeros(len(time))
earth_v_y[0] = 2*(np.pi) #AU/yr

#Jupiter
jupiter_r_x = np.zeros(len(time)) 
jupiter_r_x[0] = 5.2 - x_adjust #AU
jupiter_r_y = np.zeros(len(time))
jupiter_r_y[0] = 0 #AU
jupiter_v_x = np.zeros(len(time))
jupiter_v_x[0] = 0 #AU/yr 
jupiter_v_y = np.zeros(len(time))
jupiter_v_y[0] = (2*(np.pi)*jupiter_r_x[0])/12 #AU/yr

#Sun
sun_r_x = np.zeros(len(time))
sun_r_x[0] = 0 - x_adjust #AU
sun_r_y = np.zeros(len(time)) 
sun_r_y[0] = 0 #AU
sun_v_x = np.zeros(len(time))
sun_v_x[0] = 0 #AU/yr
sun_v_y = np.zeros(len(time))
sun_v_y[0] = -((M_E*earth_v_y[0]) + (M_J*jupiter_v_y[0]))/M_S #AU/yr

#Implementation of the Euler-Cromer method
i = 1
while i < len(time):
    accelerations = update_a(earth_r_x[i-1], earth_r_y[i-1], jupiter_r_x[i-1], jupiter_r_y[i-1], sun_r_x[i-1], sun_r_y[i-1])
    
    #Updating Earth position
    earth_a = accelerations[0]
    earth_v_x[i] = earth_v_x[i-1] + (earth_a[0]*delta_t)
    earth_r_x[i] = earth_r_x[i-1] + (earth_v_x[i]*delta_t)
    earth_v_y[i] = earth_v_y[i-1] + (earth_a[1]*delta_t)
    earth_r_y[i] = earth_r_y[i-1] + (earth_v_y[i]*delta_t)
    
    #updating Jupiter position
    jupiter_a = accelerations[1]
    jupiter_v_x[i] = jupiter_v_x[i-1] + (jupiter_a[0]*delta_t)
    jupiter_r_x[i] = jupiter_r_x[i-1] + (jupiter_v_x[i]*delta_t)
    jupiter_v_y[i] = jupiter_v_y[i-1] + (jupiter_a[1]*delta_t)
    jupiter_r_y[i] = jupiter_r_y[i-1] + (jupiter_v_y[i]*delta_t)
    
    #Updating Sun position
    sun_a = accelerations[2]
    sun_v_x[i] = sun_v_x[i-1] + (sun_a[0]*delta_t)
    sun_r_x[i] = sun_r_x[i-1] + (sun_v_x[i]*delta_t)
    sun_v_y[i] = sun_v_y[i-1] + (sun_a[1]*delta_t)
    sun_r_y[i] = sun_r_y[i-1] + (sun_v_y[i]*delta_t)
    
    i += 1
    

#Plotting x-position against y-position.
pp.figure(figsize=(8,8))
pp.plot(earth_r_x, earth_r_y, color="blue", label="Orbit of Earth")
pp.plot(jupiter_r_x, jupiter_r_y, color="orangered", label="Orbit of Kilojupiter")
pp.plot(sun_r_x, sun_r_y,color='gold', label="Motion of the Sun")
pp.xlabel("X-Position (AU)")
pp.ylabel("Y-Position (AU)")
pp.legend(loc='upper right')
pp.title("Motion of Earth, Kilojupiter, and the Sun Over 40 Years")
pp.show()
#pp.savefig('threebody_full_kilo1.png')
