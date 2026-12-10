#include "MeshSerial.hpp"

#include <stddef.h>
#include <vector>
#include <cassert>
#include <iostream>
#include <cmath>
#include <tuple>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>

using namespace std;

namespace NBody{

    /**
     * @brief: Approximates the potential at the position of a particle that
     * has left the mesh by treating the on-mesh particles as a large point 
     * mass located at their center of mass.
     * 
     * @param p_idx: (size_t) the index of the off-mesh particle that we need a potential for
     * @param mtot_mesh_ptr: (double*) pointer to the total mass of the on-mesh particles
     * @param com_mesh_ptr: (vector<double>*) pointer to the vector containing the center of 
     *                      mass position of the on-mesh particles
     */
    double MeshSerial::PointMassPotential(const size_t p_idx, double* mtot_mesh_ptr, vector<double>* com_mesh_ptr)
    {
        // get total mass and center of mass of particles still on the mesh
        // only doing this IF it hasn't yet been done this timestep 
        // i.e. mtot_mesh < the mass of one particle 
        // I guess this means it would technically recalculate this unnecessarily if every
        // single particle had left the mesh but if that's happening we have bigger problems
        if (*mtot_mesh_ptr<_particles[0].getMass())
        {
            *mtot_mesh_ptr = this->_Mtot;
            // subtract masses of off-mesh particles from total mass
            for (size_t om_idx : _offMeshParticles)
            {
                *mtot_mesh_ptr -= _particles[om_idx].getMass();
            }

            // get center of mass of particles in mesh
            for (size_t p=0; p<_particles.size(); p++)
            {
                DMparticle particle = _particles[p];
                // check if particle is on the mesh
                if (particle.IsInMesh())
                {
                    vector<double> pos = particle.getPos();
                    double m = particle.getMass();
                    for (size_t i=0; i<3; i++) (*com_mesh_ptr)[i] += m*pos[i];
                }
            }
            for (size_t i=0; i<3; i++) (*com_mesh_ptr)[i] /= *mtot_mesh_ptr;
        }

        // regardless of if all of that had to be calculated
        // get the potential and acceleration for this particle
        // by approximating everything on the mesh as a point mass at the CoM
        // radial distance vector between particle and CoM
        double r = 0.0;
        // radial distance vector between particle and CoM
        vector<double> rvec(3, 0.0);
        // position vector of off-mesh particle
        vector<double> pos_off = _particles[p_idx].getPos();
        // acceleration of off-mesh particle
        vector<double> acc_off(3, 0.0);
        for (size_t i=0; i<3; i++) 
        {
            // get radial vector component
            rvec[i] = pos_off[i] - (*com_mesh_ptr)[i];
            r += rvec[i]*rvec[i];
        }
        r = sqrt(r);
        if (r == 0.0)
        {
            throw runtime_error("PointMassPotential: off-mesh particle is at the on-mesh center of mass.");
        }

        // get acceleration of the particle - a = G*M* (r_x) / |r|^3
        for (size_t i=0; i<3; i++) acc_off[i] = -G_GRAV * (*mtot_mesh_ptr) * rvec[i] / (r*r*r);
        _particles[p_idx].setAcc(acc_off);

        // calculate potential for off-mesh particle
        double potential_off = -G_GRAV * (*mtot_mesh_ptr) / r;
        
        return potential_off;
    }

    /**
     * @brief: Updates the positions of all particles.
     * 
     * Updates particle positions (drifts them) based on their velocities 
     * from the latest kick.
     * 
     * @param dt: (double) the length of a timestep
     *            in kpc / (km/s) (~ 0.978 Gyr)
     */
    void MeshSerial::UpdateParticlePositions(const double dt)
    {
        // loop through all DM particles
        for (DMparticle& particle : _particles)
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
     * @brief: Updates the velocities of all particles.
     * 
     * Updates particle velocities (kicks them) based on the 
     * gravitational acceleration calculated from the potential
     * at their location.
     * 
     * @param dt: (double) the length of a timestep in 
     *            kpc / (km/s) (~ 0.978 Gyr)
     */
    void MeshSerial::UpdateParticleVelocities(const double dt)
    {
        // loop through all DM particles
        for (DMparticle& particle : _particles)
        {
            // get previous (half-)timestep's vel
            vector<double> vel = particle.getVel();
            // and current (or previous) acceleration
            vector<double> acc = particle.getAcc();
            
            // update position
            for (size_t i=0; i<3; i++) vel[i] += acc[i]*dt;
            particle.setVel(vel);
        }
    }

    /**
     * @brief: Updates all particle accelerations based on the potential
     * at their locations.
     * 
     * Also updates the total gravitational energy of the particles.
     */
    void MeshSerial::UpdateParticleAccelerations()
    {
        // reset total UGrav of particles
        this->_Wtot = 0.0;
        // updates accelerations AND total potential energy!!!!!!!

        // get gradient of potential at each point on the grid using a stencil
        vector<double> partial_x_potential = this->_stencil_grad_x.MatVec(_potential);
        vector<double> partial_y_potential = this->_stencil_grad_y.MatVec(_potential);
        vector<double> partial_z_potential = this->_stencil_grad_z.MatVec(_potential);

        // this is for if particles have exited the mesh
        // probably won't be needed most of the time so
        // I'm keeping it contained in this function instead of
        // making it a class attribute or something
        // total mass of particles within the mesh
        double mtot_mesh = 0.0;
        // and their center of mass
        vector<double> com_mesh(3, 0.0);

        for (size_t pidx=0; pidx<_particles.size(); pidx++)
        {
            DMparticle& particle = _particles[pidx];
            // (approximate) potential at position of particle
            double particle_potential;
            double fac;
            
            // vvvv UPDATE THIS vvvv

            // check to make sure it's within the bounds of the mesh still
            if (particle.IsInMesh())
            {
                // get mesh contributions of particle
                vector<MeshContribution> contribs = _particleContributions[pidx];
                
                // interpolate to get potential at particle position
                // and to get grad of potential at particle position
                // interpolated potential at particle's position
                particle_potential = 0.0;
                // temporary vector to store the particle's acceleration
                vector<double> particle_acc(3,0.0);
                // loop through all nearby mesh cells that particle contributes to
                for (size_t n=0; n<contribs.size(); n++)
                {
                    // get nearby mesh cell indicies
                    size_t i = contribs[n].i; size_t j = contribs[n].j; size_t k = contribs[n].k;
                    // get weight of mesh cell
                    double w = contribs[n].weight;
                    // 1D index for vectors storing 3D quantities
                    size_t q = Calc1DIndex(i,j,k);
                    // potential at nearby mesh cell multiplied by its weight
                    particle_potential += w * _potential[q];
                    // accleration contribution from gradient of potential at nearby mesh cell
                    particle_acc[0] += -w * partial_x_potential[q];
                    particle_acc[1] += -w * partial_y_potential[q];
                    particle_acc[2] += -w * partial_z_potential[q];
                }
                // cout << "particle " << pidx << " phi=" << particle_potential << "\n" << endl;
                // assign acceleration to particle
                particle.setAcc(particle_acc);
                
                // factor for multiplying potential energy later
                fac = 0.5;
            }
            else
            {
                // approximate potential as being from point mass
                // with position = center of mass of particles on mesh
                // and mass = total mass of particles on mesh
                // this also updates the particle's acceleration
                particle_potential = PointMassPotential(pidx, &mtot_mesh, &com_mesh);
                // factor for multiplying potential energy later
                fac = 1.0;
            }

           // add to gravitational potential energy
           this->_Wtot += fac*particle.getMass()* particle_potential;
        }

    }

    /**
     * @brief: Updates the total kinetic energy of the particles.
     */
    void MeshSerial::UpdateTotalKineticEnergy()
    {
        // reset total KE of particles
        this->_Ktot = 0.0;
        // loop through all particles
        for (const DMparticle& particle : _particles)
        {
            // get current velocity
            vector<double> vel = particle.getVel();
            // KE_particle = m * v^2 / 2
            this->_Ktot += 0.5 * particle.getMass() *
                                           (vel[0]*vel[0] + vel[1]*vel[1]
                                           + vel[2]*vel[2]);
        }
        
    }

    // i would like to thank the margarita i had for giving me 
    // the mental fortitude to code this up despite being
    // very burnt out and tired

    /**
     * @brief: Completes one timestep of the leapfrog integration scheme.
     * 
     * The integration follows the kick-drift-kick algorithm, updating
     * the particle velocities based on the previous timestep's acceleration,
     * updating the particle positions, then calculating the new potential and 
     * accelerations, and finally using that to calculate new velocities.
     * The potential is solved for using ILU-preconditioned GMRES.
     * New total kinetic and gravitational potential energies are also calculated.
     * 
     * @param dt: (double) the length of a timestep in kpc / (km/s) (~ 0.978 Gyr)
     * @param restart: (size_t) the amount of iterations of GMRES before it restarts
     *                 the Krylov subspace.
     * @param maxiter_pot: (size_t) the maximum number of allowed iterations for GMRES
     * @param tol: (double) the tolerance for determining the convergence of GMRES
     */
    void MeshSerial::LeapfrogStep(const double dt, size_t restart, size_t maxiter_pot, double tol)
    {
        // KICK using previous set of accelerations
        UpdateParticleVelocities(0.5*dt);  // v_(i-1/2) = v_(i-1) + a_(i-1)*dt/2
        // DRIFT using updated velocities
        UpdateParticlePositions(dt);       //       x_i = x_(i-1) + v_(i-1/2)*dt
        // calculate new density from updated positions
        CalculateDensity();
        // calculate new potential from updated density
        CalculatePotential(restart, maxiter_pot, tol);
        // update particle accelerations and W_tot
        UpdateParticleAccelerations();     //    -> a_i
        // KICK again using new accelerations
        UpdateParticleVelocities(0.5*dt);  //.      v_i = v_(i-1/2) + a_i*dt/2
        // calculate new total kinetic energy
        UpdateTotalKineticEnergy();
    }

    /**
     * @brief: Calculates the magnitude of the total angular momentum of 
     * the particles.
     * 
     * This is calculated relative to the center of mass of the particles.
     * 
     * @returns: (double) the magnitude of the total angular momentum of 
     *           the particles
     */
    double MeshSerial::CalcTotalAngularMomentum()
    {
        // calculate center of mass for ALL particles
        // CoM position vector
        vector<double> com(3, 0.0);
        for (const DMparticle& particle : _particles)
        {
            double m = particle.getMass();
            vector<double> pos = particle.getPos();
            for (size_t i=0; i<3; i++) com[i] += m*pos[i];
        }
        for (size_t i=0; i<3; i++) com[i] /= this->_Mtot;

        // calculate total angular momentum L = sum over particles (m *(r x v))
        // where r = pos - CoM
        // total angular momentum vector
        vector<double> L(3, 0.0);
        for (const DMparticle& particle : _particles)
        {
            vector<double> pos = particle.getPos();
            vector<double> vel = particle.getVel();
            double m = particle.getMass();
            // radial distance from CoM
            vector<double> r(3);
            for (size_t i=0; i<3; i++) r[i] = pos[i] - com[i];

            // cross product for L
            L[0] += m * (r[1]*vel[2] - r[2]*vel[1]);
            L[1] += m * (r[2]*vel[0] - r[0]*vel[2]);
            L[2] += m * (r[0]*vel[1] - r[1]*vel[0]);
        }

        // calculate magnitude of L
        double Lmag = sqrt(L[0]*L[0] + L[1]*L[1] + L[2]*L[2]);

        return Lmag;
    }
    
    /**
     * @brief: Saves the state of the simulation at the current timestep to a series of files.
     * 
     * First the positions, velocities, and masses of all the particles are saved to a file
     * corresponding to the current snapshot.
     * The current potential is also saved to a different file corresponding to the current
     * snapshot.
     * Finally, the current total and kinetic energy, along with the current snapshot number
     * and time, are appended to a file that stores this data for all snapshots.
     * 
     * @param snap_prefix: (string) the file name/path that all output files will begin with
     * @param snap_count: (size_t) the current snapshot number
     */
    void MeshSerial::SaveSnapshot(const string& snap_prefix, const size_t snap_count)
    {
        // convenience function for constructing snapshot file name
        auto snapshotName = [&](size_t count, string extra)
        {
            ostringstream name;
            name << snap_prefix << extra << "_" << setw(5) << setfill('0') << count << ".csv";
            return name.str();
        };
        
        // save snapshots with particle info to a new csv file for every snapshot
        // snapshot file name
        string part_snap_fname = snapshotName(snap_count, "");
        ofstream file_part(part_snap_fname);
        if (!file_part) { cerr << "MeshSerial::LeapfrogIntegate: could not open " << part_snap_fname << endl; return; }
        file_part << "x,y,z,vx,vy,vz,mass\n";
        file_part << setprecision(10);
        for (const DMparticle& p : _particles)
        {
            const vector<double> x = p.getPos();
            const vector<double> v = p.getVel();
            file_part << x[0] << "," << x[1] << "," << x[2] << ","
                      << v[0] << "," << v[1] << "," << v[2] << "," << p.getMass() << "\n";
        }
        file_part.close();

        // save potential to different set of snapshot files
        string pot_snap_fname = snapshotName(snap_count, "_potential");
        ofstream file_pot(pot_snap_fname);
        if (!file_pot) { cerr << "MeshSerial::LeapfrogIntegate: could not open " << pot_snap_fname << endl; return; }
        file_pot << "i,j,k,potential\n";
        file_pot << setprecision(10);
        for (size_t q=0; q<_potential.size(); q++)
        {   
            // get actual 3d indices corresponding to each 1d index in flattened potential vector 
            vector<size_t> idxs_3d = Calc3DIndex(q);
            file_pot << idxs_3d[0] << "," << idxs_3d[1] << "," << idxs_3d[2] << ","
                     << _potential[q] << "\n";
        }
        file_pot.close();

        // save global info (e.g. energies) all to one big csv
        ostringstream e_snaps_fname_ostr;
        e_snaps_fname_ostr << snap_prefix << "_energies.csv";
        string e_snaps_fname = e_snaps_fname_ostr.str();
        // overwrite any previous contents of file if just starting simulation
        // otherwise append to end
        ios_base::openmode omode = snap_count==0 ? ios_base::out : ios_base::app;
        ofstream file_e(e_snaps_fname, omode);
        if (!file_e) { cerr << "MeshSerial::LeapfrogIntegate: could not open " << e_snaps_fname << endl; return; }
        if (snap_count == 0)
        {
            file_e << "snapshot,time,K,W\n";
        }
        file_e << setprecision(10);
        file_e << snap_count << "," << this->_time << "," << this->_Ktot 
               << "," << this->_Wtot << "\n";
        file_e.close();
    }

    /**
     * @brief: Sends diagnostic information tracking the progress of the simulation
     *         to the requested output stream (e.g. the terminal or a log).
     * 
     * @param out: (ostream) the output stream
     * @param res_prec: (size_t) the desired precision with which to print out
     *                  the residual approximated by GMRES for the potential
     */
    void MeshSerial::TrackProgress(ostream& out, const size_t res_prec)
    {
        // calculate necessary values we don't already have
        // total energy of particles
        const double Etot = this->_Ktot + this->_Wtot;
        // fractional difference between current energy and initial energy
        const double dEtot = (this->_step!=0) ? (Etot - this->_Etot_0) / fabs(this->_Etot_0) : 0.0;
        // magnitude of the total angular momentum
        const double Lmag = CalcTotalAngularMomentum();
        // virial theorem check
        const double virial = (this->_Wtot != 0.0) ? 2.0*this->_Ktot/fabs(this->_Wtot) : 0.0;

        const ios_base::fmtflags oldFlags = out.flags();
        const streamsize oldPrecision = out.precision();
        out << setw(8)  << this->_step
            << fixed << setprecision(4) << setw(12) << this->_time
            << scientific << setprecision(5)
            << setw(14) << this->_Ktot
            << setw(14) << this->_Wtot
            << setw(14) << Etot
            << setprecision(2)
            << setw(12) << dEtot
            << setw(12) << Lmag
            << fixed << setprecision(3) << setw(9) << virial
            << scientific << setprecision(res_prec) << setw(13+res_prec) 
            << this-> _residual << "\n" << endl;
        out.flags(oldFlags);
        out.precision(oldPrecision);

    }

    /**
     * @brief: Integrates the motion of the dark matter particles from t=0 to
     * (roughly) `tmax` using the leapfrog algorithm.
     * 
     * Usually ends up finishing at a time slightly under `tmax`.
     * 
     * Also saves snapshots of the simulation state and outputs diagnostics for
     * tracking the progress of the simulation at the requested intervals.
     * 
     * @param dt: (double) the length of a timestep in kpc / (km/s) (~ 0.978 Gyr)
     * @param tmax: (double) the maximum time to integrate to in kpc / (km/s)
     * @param ndt_save: (size_t) number of timesteps between saving snapshots
     * @param ndt_track: (size_t) number of timesteps between outputting progress
     *                   diagnostics
     * @param restart: (size_t) the amount of iterations of GMRES before it restarts
     *                 the Krylov subspace.
     * @param maxiter_pot: (size_t) the maximum number of allowed iterations for GMRES
     * @param tol: (double) the tolerance for determining the convergence of GMRES
     * @param snap_prefix: (string) the file name/path that all output files will begin with
     * @param out: (ostream) the output stream to send progress diagnostics to
     */
    void MeshSerial::LeapfrogIntegrate(const double dt, const double tmax, 
                                       const size_t ndt_save, const size_t ndt_track,
                                       const size_t restart, const size_t maxiter_pot, const double tol, // params for GMRES
                                       const string& snap_prefix, ostream& out)
    {
        // MAKE SURE OUR MESH IS POPULATED WITH PARTICLES BEFORE STARTING
        assert(_particles.size()>0);
       
        // current time - start at zero
        this->_time = 0.0;
        // get number of steps - err on side of going slightly *under* tmax
        // not sure why we're subtracting 1e-9 but it was in Brigette's code
        // so I'm leaving it in for consistency
        size_t nsteps = (size_t) floor(tmax/dt - 1e-9);

        // calculate precision needed for printed residual
        size_t res_prec = static_cast<size_t>(ceil(fabs(log10(tol))))+2;

        // print header for progress tracker
        out << setw(8)  << "step"
            << setw(12) << "time"
            << setw(14) << "K"
            << setw(14) << "W"
            << setw(14) << "E"
            << setw(12) << "dE/|E0|"
            << setw(12) << "|L|"
            << setw(9)  << "2K/|W|"
            << setw(15+res_prec) << "GMRES residual\n" << endl;

        // calculate initial density
        CalculateDensity();

        // start with a calculation of the potential
        // and resulting accelerations and energies 
        // due to initial particle configuration (step "0")
        CalculatePotential(restart, maxiter_pot, tol);
        UpdateParticleAccelerations();
        UpdateTotalKineticEnergy();
        // save initial total energy
        this->_Etot_0 = this->_Ktot + this->_Wtot;

        // keep track of number of snapshots
        size_t snap_count = 0;
        // save results to file
        SaveSnapshot(snap_prefix, snap_count);
        TrackProgress(out, res_prec);

        // iterate up to (ROUGHLY) tmax 
        // and not accidentally cut the iteration short
        for (this->_step=1; this->_step<=nsteps; this->_step++)
        {
            this->_time += dt;
            // do a leapfrog integration step
            LeapfrogStep(dt, restart, maxiter_pot, tol);

            // save current particle positions and velocities
            // ALSO MASSES
            // also maybe potential?
            // total potential energy and kinetic energy?
            // to output file every *ndt* number of steps
            if (this->_step%ndt_save==0) {snap_count++; SaveSnapshot(snap_prefix, snap_count);}
            // print current progress to terminal every ndt number of steps
            if (this->_step%ndt_track==0) TrackProgress(out, res_prec);
        }

        // IF last timestep wasn't saved already
        // save it now!
        if (nsteps%ndt_save!=0) {snap_count++; SaveSnapshot(snap_prefix, snap_count);}
        // same if it hasn't already been printed
        if (nsteps%ndt_track!=0) TrackProgress(out, res_prec);

        // print out some final stuff
        // probably change later
        cout << "Done with integrating across " << nsteps << " timesteps!\n" << endl;
        cout << "Ended at time t=" << this->_time << " UNITS." << endl;
    }
}