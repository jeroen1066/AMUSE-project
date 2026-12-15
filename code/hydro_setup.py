
"""
This program handles the hydrodynamics simulation with the disks. It should contain parts to create the disks, propagate the disks
"""

from amuse.units import units, nbody_system, constants
from amuse.datamodel import Particles
from amuse.community.gadget2 import Gadget2
from amuse.ext.protodisk import ProtoPlanetaryDisk

import numpy as np
import matplotlib.pyplot as plt

class hydro_sim():
    def __init__(self):
        pass

    def create_disk(self, disk_mass, disk_inner_radius, disk_outer_radius, bh_mass, n_particles, bh_bodies,inclination=0):
        """
        Creates a hydrodynamics disk around the specified location. Stores it as a property of the disk.

        Args:
            disk_location: center of the disk 
            disk_velocity: initial velocity of the disk
            disk_mass: total mass in the disk
            disk_inner_radius: gap between the center and the start of the disk
            disk_outer_radius: furthest radial extent of the disk 
        """
        density_power_exp=0
        q_out = 1.
        self.bh_mass = bh_mass[0]

        central_bh = bh_bodies[0]
        infalling_bh = bh_bodies[1]

        central_loc = central_bh.position
        central_vel = central_bh.velocity

        infalling_loc = infalling_bh.position
        infalling_vel = infalling_bh.velocity

        converter1 = nbody_system.nbody_to_si(bh_mass[0], disk_inner_radius[0])
        disk = ProtoPlanetaryDisk(
            n_particles,
            convert_nbody=converter1,
            densitypower=density_power_exp,
            radius_min=1,
            radius_max=disk_outer_radius[0] /disk_inner_radius[0],
            q_out=q_out,
            gamma=1.5,
            discfraction=disk_mass[0] / bh_mass[0],
        ).result

        #converter2 = nbody_system.nbody_to_si(bh_mass[1], disk_inner_radius[1])
        #disk_2 = ProtoPlanetaryDisk(
        #    round(n_particles*disk_mass[1]/disk_mass[0]),
        #    convert_nbody=converter2,
        #    densitypower=density_power_exp,
        #    radius_min=1,
        #    gamma=1.5,
        #    radius_max=disk_outer_radius[1] /disk_inner_radius[1],
        #    q_out=q_out,
        #    discfraction=disk_mass[1] / bh_mass[1],
        #).result

        #x = disk_2.x.copy()
        #z = disk_2.z.copy()

        #vx = disk_2.vx.copy()
        #vz = disk_2.vz.copy()

        #disk_2.x = np.cos(inclination)*x-np.sin(inclination)*z
        #disk_2.z = np.sin(inclination)*x+np.cos(inclination)*z

        #disk_2.vx = np.cos(inclination)*vx-np.sin(inclination)*vz
        #disk_2.vz = np.sin(inclination)*vx+np.cos(inclination)*vz

        #disk_2.position += infalling_loc
        #disk_2.velocity += infalling_vel
        

        disk.position += central_loc
        disk.velocity += central_vel
        
        #disk.add_particles(disk_2)

        self.disk = disk

        bh = Particles()
        return disk

    def create_single_disk(self, disk_mass, disk_inner_radius, disk_outer_radius, bh_mass, n_particles, bh_bodies):
        """
        Creates a hydrodynamics disk around the specified location. Stores it as a property of the disk.

        Args:
            disk_location: center of the disk 
            disk_velocity: initial velocity of the disk
            disk_mass: total mass in the disk
            disk_inner_radius: gap between the center and the start of the disk
            disk_outer_radius: furthest radial extent of the disk 
        """
        density_power_exp=0.
        q_out = 1
        self.bh_mass = bh_mass

        central_bh = bh_bodies


        converter1 = nbody_system.nbody_to_si(bh_mass, disk_inner_radius)
        disk = ProtoPlanetaryDisk(
            n_particles,
            convert_nbody=converter1,
            densitypower=density_power_exp,
            radius_min=1,
            radius_max=disk_outer_radius /disk_inner_radius,
            q_out=q_out,
            gamma=1.5,
            discfraction=disk_mass / bh_mass,
        ).result
        

        disk.position 
        disk.velocity
        
        self.disk = disk

        return disk

    def setup_hydro_simulation(self,hydro,particles:List[Particles]):
        """
        Set up a simulation 
        """
        
        self.time = 0.0|units.yr
        self.disk.r2 = self.disk.x**2 +self.disk.y**2
        self.disk = self.disk.sorted_by_attributes("r2")
        radius_max = self.disk.r2.max().sqrt()
        self.hydro = hydro(
            nbody_system.nbody_to_si(self.disk.mass.sum(), radius_max), number_of_workers=4,
        )#redirection="none")
        self.epsilon_squared = (0.1 | units.au) ** 2
        self.hydro.parameters.epsilon_squared = self.epsilon_squared

        self.hydro.gas_particles.add_particles(self.disk)
        self.hydro.gas_particles.new_channel_to(self.disk)
        self.hydro.dm_particles.add_particles(particles)

        self.hydro_to_disk = self.hydro.gas_particles.new_channel_to(self.disk)
        self.disk_to_hydro = self.disk.new_channel_to(self.hydro.gas_particles)
        #self.hydro.set_dtime(10|units.yr)
        #self.hydro.evolve_model(100 | units.yr)
        #self.hydro_to_disk.copy()

        return

    def propagate_hydro(self,dt):
        """
        todo figure out what the disk propagation should ask and do
        
        """


        self.old_time = self.time

        
        #large_step = 100|units.yr
        self.hydro.evolve_model(self.time+dt)
        self.time += dt
        self.hydro_to_disk.copy()
        return

    def check_high_density(self,threshold):
        """
        this is a primitive version of the simulation, an actual jeans test would be much better.
        """
        highdens = self.disk.select_array(lambda rho:rho>threshold, ["rho"])
        candidate_sinks = highdens.copy()
        self.disk.remove_particles(highdens)

        #newsinks_in_code = hydro.dm_particles.add_particles(candidate_sinks)
        #newsinks = Particles()
        #for nsi in newsinks_in_code:
        #    if nsi not in self.sink_particles:
        #        newsinks.add_particle(nsi)
        #sink_particles.add_sinks(newsinks)
        return highdens

    def check_jeans_mass(self):

        adiabatic_index = 1.5
        sound_speed = (adiabatic_index*self.disk.pressure/self.disk.density).sqrt()#|units.m/units.s
        jeans_mass = np.pi*sound_speed**3/(6*constants.G**(3/2)*self.disk.density**(1/2))
        
        mask = self.disk.mass>jeans_mass
        
        stars_forming = self.disk[mask].copy()
        print("closest to star formation was:",np.max(self.disk.mass/jeans_mass))
        self.disk.remove_particles(stars_forming)
        if len(stars_forming)>0:
            print(len(stars_forming)," Stars formed this thousand years!")
        
        return stars_forming

    def check_toomre_stability(self,skip_creating_stars,bh_loc):
        adiabatic_index = 1.5
        sound_speed = (adiabatic_index*self.disk.pressure/self.disk.rho).sqrt()#|units.m/units.s
        surface_density = self.disk.rho*2*self.disk.h_smooth
        radius = ((self.disk.x-bh_loc[0])**2+(self.disk.y-bh_loc[1])**2+(self.disk.z-bh_loc[2])**2).sqrt()
        keplerian_frequency = ((constants.G*self.bh_mass)/radius**3).sqrt()
        toomre_stability = sound_speed*keplerian_frequency/(constants.pi*constants.G*surface_density)
        mask = toomre_stability<1
        stars_forming = self.disk[mask].copy()

        print("Lowest toomre parameter was:",np.min(toomre_stability))

        self.disk.remove_particles(stars_forming)
        if not skip_creating_stars:
            
            if len(stars_forming)>0:
                print(len(stars_forming)," Stars formed this thousand years!")
        else:
            print((stars_forming.mass).sum())

        return stars_forming, np.min(toomre_stability)
        


    def sink_particles(self,bodies):
        for i in range(len(bodies)):
            if i == 0 or i == 1:
                continue
            else:
                particles = self.disk
                sink_particle = bodies[i]

                pos_rel = (particles.position - sink_particle.position)
                len_rel = (pos_rel.x**2+pos_rel.y**2+pos_rel.z**2).sqrt()
                sink_particle_location = ((sink_particle.x-bodies[0].x)**2+(sink_particle.y-bodies[0].y)**2+(sink_particle.z-bodies[0].z)**2).sqrt()
                sink_particle_radius = sink_particle_location**3*(sink_particle.mass/(3*bodies[0].mass))**(1/3)
                mask = sink_particle.radius>len_rel
                sink_particle_radius = sink_particle_location*(sink_particle.mass/(3*bodies[0].mass))**(1/3)
                mask = sink_particle_radius>len_rel
                particles_to_sink = particles[mask]
                bodies[i].mass += particles_to_sink.mass.sum()
                self.disk.remove_particles(particles_to_sink)
        return bodies

    def get_jeans_mass(self):
        adiabatic_index = 1.5
        sound_speed = (adiabatic_index*self.hydro.gas_particles.pressure/self.hydro.gas_particles.density).sqrt()#|units.m/units.s
        
        return self.hydro.gas_particles.mass/(np.pi*sound_speed**3/(6*constants.G**(3/2)*self.hydro.gas_particles.density**(1/2)))


    def plot_disks(self,filename,index,bodies,time):
        # Get gas particle properties
        particles = self.disk
        x = particles.x.value_in(units.au)
        y = particles.y.value_in(units.au)
        rho = particles.rho.value_in(units.kg / units.m**3)

        dm_particles = bodies
        x_dm = dm_particles.x.value_in(units.au)
        y_dm = dm_particles.y.value_in(units.au)

        #rho = self.get_jeans_mass()
        rho_mod = np.log10(rho)

        #rho_mod = np.log10(rho)#(np.log10(rho)+20)**(1/8)

        # Distance from centre
        #r = np.sqrt(x**2 + y**2)

        # Sort particles by distance
        #indices = np.argsort(r)
        
        fig,ax = plt.subplots()
        plot = ax.scatter(x, y, s=1, c=rho_mod,cmap= "viridis",vmin=-11,vmax=-3)
        ax.scatter(x_dm, y_dm,color="r")
        cbar = fig.colorbar(plot)
        cbar.set_label("Log Gas density [Kg/m^3]")

        ax.set_ylim([-2000,2000])
        ax.set_xlim([-3000,1000])

        ax.set_xlabel("X (au)")
        ax.set_ylabel("Y (au)")

        fig.suptitle(f"t = {time.value_in(units.day):.2f} days")
        name = filename + str(index).zfill(4) + ".jpg"
        fig.savefig(name)
        fig.clear()
        plt.close(fig)
        

    def plot_disks_toomre_day0(self,filename,index,bodies,time):
        # Get gas particle properties
        particles = self.disk
        x = particles.x.value_in(units.au)
        y = particles.y.value_in(units.au)
        dm_particles = bodies
        x_dm = dm_particles.x.value_in(units.au)
        y_dm = dm_particles.y.value_in(units.au)

        toomre = np.ones(len(particles))

        fig,ax = plt.subplots()
        plot = ax.scatter(x, y, s=1, c=np.log10(toomre),cmap= "viridis",vmin=0,vmax=6)
        ax.scatter(x_dm, y_dm,color="r")
        cbar = fig.colorbar(plot)
        cbar.set_label(r"$\log_{10}(\mathrm{Toomre} \: Q)$")

        ax.set_ylim([-2000,2000])
        ax.set_xlim([-3000,1000])

        ax.set_xlabel("X (au)")
        ax.set_ylabel("Y (au)")

        fig.suptitle(f"t = {time.value_in(units.day):.2f} days")
        name = filename + str(index).zfill(4) + ".jpg"
        fig.savefig(name)
        fig.clear()
        plt.close(fig)


    def plot_disks_toomre(self,filename,index,bodies,time):
        # Get gas particle properties
        particles = self.disk
        x = particles.x.value_in(units.au)
        y = particles.y.value_in(units.au)
        dm_particles = bodies
        x_dm = dm_particles.x.value_in(units.au)
        y_dm = dm_particles.y.value_in(units.au)

        bh = bodies[0]
        bh_loc = bh.position

        adiabatic_index = 1.5
        sound_speed = (adiabatic_index*self.disk.pressure/self.disk.density).sqrt()#|units.m/units.s
        surface_density = self.disk.rho*2*self.disk.h_smooth
        radius = ((self.disk.x-bh_loc[0])**2+(self.disk.y-bh_loc[1])**2+(self.disk.z-bh_loc[2])**2).sqrt()
        keplerian_frequency = ((constants.G*self.bh_mass)/radius**3).sqrt()
        toomre = sound_speed*keplerian_frequency/(constants.pi*constants.G*surface_density)

        fig,ax = plt.subplots()
        plot = ax.scatter(x, y, s=1, c=np.log10(toomre),cmap= "viridis",vmin=0,vmax=6)
        ax.scatter(x_dm, y_dm,color="r")
        cbar = fig.colorbar(plot)
        cbar.set_label(r"$\log_{10}(\mathrm{Toomre} \: Q)$")

        ax.set_ylim([-2000,2000])
        ax.set_xlim([-3000,1000])

        ax.set_xlabel("X (au)")
        ax.set_ylabel("Y (au)")

        fig.suptitle(f"t = {time.value_in(units.day):.2f} days")
        name = filename + str(index).zfill(4) + ".jpg"
        fig.savefig(name)
        cbar
        fig.clear()
        plt.close(fig)
        

if __name__ == "__main__":
    """
    This block of code only runs if this file specifically is ran, not if this code is imported from another module.
    Use this to test whether everything is working propersly and test your code independently of the rest.
    """
    sim = hydro_sim()

    sim.create_disk(10|units.MSun, 1|units.au, 40|units.au,10**5 |units.MSun,200)
    sim.setup_hydro_simulation(Gadget2)
    sim.propagate_hydro(200|units.yr,1000)
    print("Done!")



#to use later
def mu(X=None, Y=0.25, Z=0.02, x_ion=0.1):
    """
    Compute the mean molecular weight in kg (the average weight of
    particles in a gas) X, Y, and Z are the mass fractions of
    Hydrogen, of Helium, and of metals, respectively.  x_ion is the
    ionisation fraction (0 < x_ion < 1), 1 means fully ionised.
    """
    if X is None:
        X = 1.0 - Y - Z
    elif abs(X + Y + Z - 1.0) > 1e-6:
        raise Exception(
            "Error in calculating mu: mass " + "fractions do not sum to 1.0"
        )
    return constants.proton_mass / (
        X * (1.0 + x_ion) + Y * (1.0 + 2.0 * x_ion) / 4.0 + Z * x_ion / 2.0
    )