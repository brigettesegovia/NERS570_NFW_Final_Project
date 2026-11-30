#include "MeshSerial.hpp"

#include <stddef.h>
#include <vector>
#include <cassert>
#include <iostream>
#include <cmath>
#include <tuple>
#include <algorithm>

using namespace std;

namespace NBody{


    /**
     * @brief Update the positions of particles contained in the mesh
     * 
     * Updates particle positions based on their velocities and the gravitational forces acting on them
     * 
     * Currently a placeholder for the numerical implementation
     */
    void MeshSerial::UpdateParticlePositions(const double dt)
    {
        // loop through all DM particles
        for (DMparticle particle : _particles)
        {
            // get previous timestep's position
            vector<double> pos = particle.getPos();
            // and current velocity
            vector<double> vel = particle.getVel();
            
            // update position
            for (size_t i=0; i<3; i++) pos[i] += vel[i]*dt;
            particle.setPos(pos);
        }
    }
    
    /** 
     * @brief Update the velocities of particles contained in the mesh
     * 
     * Updates particle velocities based on the gravitational acceleration calculated from the mesh
     * 
     * Currently a placeholder for the numerical implementation
     */
    void MeshSerial::UpdateParticleVelocities(const double dt)
    {
        // loop through all DM particles
        for (DMparticle particle : _particles)
        {
            // get previous (half-)timestep's vel
            vector<double> vel = particle.getVel();
            // and current (or previous) acceleration
            vector<double> acc = particle.getAcc();
            
            // update position
            for (size_t i=0; i<3; i++) vel[i] += acc[i]*dt;
            particle.setVel(acc);
        }
    }

    void MeshSerial::UpdateParticleAccelerations()
    {
        // updates accelerations AND total potential energy!!!!!!!
        cout << "Updating particle accelerations..." << endl;
    }

    void MeshSerial::UpdateTotalKineticEnergy()
    {
        // reset total KE of particles
        this->_total_kinetic_energy = 0.0;
        // loop through all particles
        for (DMparticle particle : _particles)
        {
            // get current velocity
            vector<double> vel = particle.getVel();
            // KE_particle = m * v^2 / 2
            this->_total_kinetic_energy += 0.5 * particle.getMass() *
                                           (vel[0]*vel[0] + vel[1*vel[1]]
                                           + vel[2]*vel[2]);
        }
        
    }

    // i would like to thank the margarita i had for giving me 
    // the mental fortitude to code this up despite being
    // very burnt out and tired
    void MeshSerial::LeapfrogStep(const double dt, size_t restart, size_t maxiter_pot, double tol)
    {
        // KICK using previous set of accelerations
        UpdateParticleVelocities(0.5*dt);  // v_(i-1/2) = v_(i-1) + a_(i-1)*dt/2
        // DRIFT using updated velocities
        UpdateParticlePositions(dt);       //       x_i = x_(i-1) + v_(i-1/2)*dt
        // calculate new density from updated positions
        CalculateDensity();
        // calculate new potential from updatde density
        CalculatePotential(restart, maxiter_pot, tol);
        // update particle accelerations and total gravitational potential energy
        UpdateParticleAccelerations();     //    -> a_i
        // KICK again using new accelerations
        UpdateParticleVelocities(0.5*dt);  //.      v_i = v_(i-1/2) + a_i*dt/2
        // calculate new total kinetic energy
        UpdateTotalKineticEnergy();
    }

    void MeshSerial::SaveProgress() // save progress to file
    {}

    void MeshSerial::TrackProgress() // print current progress to terminal
    {}

    void MeshSerial::LeapfrogIntegrate(const double dt, const double tmax, 
                                       const size_t ndt_save, const size_t ndt_track,
                                       size_t restart, size_t maxiter_pot, double tol) // params for GMRES
    {
        // MAKE SURE OUR MESH IS POPULATED WITH PARTICLES BEFORE STARTING
        assert(_particles.size()>0);
       
        // current time - start at zero
        this->_time = 0.0;
        // get number of steps - error on side of going slightly *over* tmax
        size_t nsteps = (size_t) ceil(tmax/dt);

        // start with a calculation of the potential
        // and resulting accelerations and energies 
        // due to initial particle configuration (step "0")
        CalculatePotential(restart, maxiter_pot, tol);
        UpdateParticleAccelerations();
        UpdateTotalKineticEnergy();

        // save results to file
        SaveProgress();

        // iterate up to (ROUGHLY) tmax - actually to tmax+dt to give some wiggle room
        // and not accidentally cut the iteration short
        for (this->_step=1; this->_step<=nsteps; this->_step++)
        {
            // do a leapfrog integration step
            LeapfrogStep(dt, restart, maxiter_pot, tol                  );

            // save current particle positions and velocities
            // ALSO MASSES
            // also maybe potential?
            // total potential energy and kinetic energy?
            // to output file every *ndt* number of steps
            if (this->_step%ndt_save==0) SaveProgress();
            // print current progress to terminal every ndt number of steps
            if (this->_step%ndt_track==0) TrackProgress();

            this->_time += dt;
        }

        // IF last timestep wasn't saved already
        // save it now!
        if (nsteps%ndt_save!=0) SaveProgress();

        // print out some final stuff
        // probably change later
        cout << "Done with integrating across " << nsteps << " timesteps!\n" << endl;
        cout << "Ended at time t=" << this->_time << " UNITS." << endl;
    }
}