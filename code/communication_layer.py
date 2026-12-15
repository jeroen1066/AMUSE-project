from grav_setup import grav
from hydro_setup import hydro_sim
from amuse.community.gadget2 import Gadget2
from amuse.community.phantom import Phantom
from amuse.community.fi import Fi
from amuse.units import units
import numpy as np
import matplotlib.pyplot as plt
import tracemalloc as tm
"""
This file handles the integration of the gravity simulation and the hydro simulation. It is where the check for star formation is done, 
and the simulation is managed. This is also the layer the main program will interact with directly. 
"""



class simulation:
    def __init__(self, center_bh_mass):
        self.hydro = hydro_sim()
        self.grav = grav(center_bh_mass)
        pass

    def initial_setup(self,apoapsis,periapsis,masses_bh,masses_disks,inner_gaps,outer_radii,particles_per_disk,inclination=0):
        """
        This creates the black holes and disks around them from the gravity and hydro codes.

        Args:
            location_bh: location of the second black hole. The first black hole is always generated at the origin.
            vel_bh: the initial velocity of the second black hole. The first black hole is always at rest.
            masses_bh: tuple of the masses of the black holes
            masses_disks: tuple of the masses of the two disks
            inner_gaps: tuple of the gap before the inner disks starts
            outer_radii: tuple of the outer radii of the disks
        """

        self.grav.create_black_hole(apoapsis,periapsis,masses_bh[1])
        
        self.hydro.create_disk(masses_disks,inner_gaps,outer_radii,masses_bh,particles_per_disk,self.grav.bodies,inclination=inclination)
        

        particles = self.grav.bodies

        self.hydro.setup_hydro_simulation(Gadget2,particles)
        self.grav.setup_grav_simulation()

        self.update_particles_to_disks = self.grav.gravity.particles.new_channel_to(self.hydro.hydro.dm_particles)
        self.update_bodies_to_disks = self.grav.bodies.new_channel_to(self.hydro.hydro.dm_particles)

        return

    def initial_setup_solo(self, mass_bh, mass_disk, inner_radius, outer_radius, n_particles):
            """
            This function creates just a single black hole with its disk and propagates them in time.
    
            Args:
                mass_bh: mass of the simulated black hole.
                mass_disk: mass of the accretion disk around the black hole
                inner_radius: radius from which the accretion disk starts
                outer_radius: outer radius of the disk
                n_particles: number of gas particles in the disk
            """
    
            self.grav.create_single_black_hole(mass_bh)
            
            self.hydro.create_single_disk(mass_disk, inner_radius, outer_radius, mass_bh, n_particles, self.grav.bodies)
    
            particles = self.grav.bodies
    
            self.hydro.setup_hydro_simulation(Gadget2,particles)
            self.grav.setup_grav_simulation()
    
            self.update_particles_to_disks = self.grav.gravity.particles.new_channel_to(self.hydro.hydro.dm_particles)
            self.update_bodies_to_disks = self.grav.bodies.new_channel_to(self.hydro.hydro.dm_particles)
    
            return

    def propagate_simulation(self, t_end, timestep):
        """
        iterate the simulations.
        """
        t = 0 |units.yr
        filename_toomre = "disk_overview_toomre"
        filename_density = "disk_overview_density"
        index = 0
        firstrun = True

        toomres = []
        times = []

        # if you do not want to plot day0 with manual colour then comment these two lines below out:
        self.hydro.plot_disks_toomre_day0(filename_toomre, index, self.grav.bodies, t)
        index += 1
        #tm.start()
        #old_snapshot = tm.take_snapshot()
        while t < t_end:
            t+= timestep
            self.hydro.propagate_hydro(timestep)
            self.grav.propagate_grav_simulation_single_step(timestep)
            self.update_particles_to_disks.copy()
            bh = self.grav.bodies[np.argmax(self.grav.bodies.mass)]
            bh_loc = bh.position
            new_stars,lowest_toomre = self.hydro.check_toomre_stability(firstrun,bh_loc)
            if len(new_stars)>0 and not firstrun:
                print("new stars were born this timestep!")
                self.grav.bodies.add_particles(new_stars)
                self.update_bodies_to_disks.copy()
                self.grav.channel_to_gravity.copy()
            self.hydro.sink_particles(self.grav.bodies)
            self.grav.channel_to_gravity.copy()

            
            self.hydro.plot_disks_toomre(filename_toomre,index,self.grav.bodies,t)
            self.hydro.plot_disks(filename_density,index,self.grav.bodies,time=t)
            index += 1
            print(round(t.value_in(units.day))," day")
            if firstrun:
                initial_disk_mass = (self.hydro.disk.mass).sum()
                print("Initial mass: ",initial_disk_mass)
            firstrun = False
            toomres.append(lowest_toomre)
            times.append(t.value_in(units.day))
        
            final_disk_mass = (self.hydro.disk.mass).sum()
            print("Initial disk mass:         ",initial_disk_mass)
            print("Final disk mass:           ", final_disk_mass)
            print("star formation efficiency: ", (initial_disk_mass-final_disk_mass)/initial_disk_mass)
            print(self.grav.bodies)
            #snapshot = tm.take_snapshot()
            #top_stats = snapshot.compare_to(old_snapshot,'lineno')

            #for stat in top_stats[:10]:
            #    print(stat)

            #old_snapshot = snapshot
            
            fig, ax = plt.subplots()
            ax.plot(times,toomres)
            ax.set_xlabel("Time [Days]")
            ax.set_ylabel("Lowest toomre value")
            ax.set_yscale("log")
            ax.grid()
            fig.savefig("toomre_values.jpg")
            plt.close(fig)

        self.grav.gravity.stop()
        self.hydro.hydro.stop()
        


if __name__ == "__main__":
    """
    This block of code only runs if this file specifically is ran, not if this code is imported from another module.
    Use this to test whether everything is working properly and test your code independently of the rest.
    """

    # this is code for simulating the solo black hole
    sim = simulation(10**6|units.MSun)

    #mass_bh = 10**6|units.Msun
    #disk_mass = mass_bh*0.0010
    #disk_inner = 25|units.au
    #disk_outer = 400|units.au
    
   # sim.initial_setup_solo(mass_bh, disk_mass, disk_inner, disk_outer, 30000)
   # sim.propagate_simulation(4|units.yr, 1|units.day)


    # this is code for simulating the encounter
    sim = simulation(10**6|units.MSun)
    r_p = 10|units.au
    r_a = 10|units.pc

    masses_bh = np.array([10**6|units.MSun,10**5|units.MSun])
    masses_disks= [masses_bh[0]*0.0001,0|units.kg]
    inner_gaps = [20|units.au,2.5|units.au]
    outer_radii = [200|units.au,25|units.au]

    sim.initial_setup(r_a,r_p,masses_bh,masses_disks,inner_gaps,outer_radii,30000,np.pi)
    sim.propagate_simulation(10|units.yr,1|units.day)