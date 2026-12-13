#include "NBodySerial.hpp"

#include <iostream>
#include <fstream>
#include <chrono>
#include <string>
#include <cmath>

using namespace std;

// for timing
using chrono::high_resolution_clock;
using chrono::duration_cast;
using chrono::duration;
using chrono::seconds;

int main()
{
    // MAIN PARAMS FOR SIM
    // trying to match parallel test - but didn't! oops.
    
    // ----- HALO ------
    // initial uniform sphere radius
    double r = 100.0; // kpc
    // total halo mass
    double m = 1e12; // Msun
    // uniform sphere: sigma^2 = Q G M / (5 R)
    // initial virial ratio
    double q = 0.5;
    // velocity dispersion
    double sigma = sqrt(q * NBody::G_GRAV * m / (5 * r));
    // number of particles
    int n_part = 20000;
    // ----- MESH ------
    // mesh size
    size_t nx, ny, nz;
    nx = ny = nz = 64;
    // mesh cell sizes
    double dx, dy, dz;
    dx = dy = dz = 4.0*r / static_cast<double>(nx); // kpc
    // ----- INTEGRATION ------
    // end time
    double tmax = 1.5; // kpc*(km/s)
    // timestep length
    double dt = 0.002; // kpc*(km/s)
    // tolerance for GMRES convergence
    double tol = 0.1;
    // GMRES restart
    size_t restart = 100;
    // maximum number of iterations for GMRES
    size_t maxiter = 1000;
    // how often to save timesteps
    size_t ndt_save = 5;
    // how often to display progress
    size_t ndt_track = 5;
    // snapshot filename (path) prefix
    // string snap_prefix = "/home/hangaa/NERS570/F26/final_project/NERS570_NFW_Final_Project/test/run1/testrun2";
    string snap_prefix = "/home/stumbarg/NERS570/F26/NERS570_NFW_Final_Project/test/valgrind_run/valgrind_run";
    // progress tracking output will be sent to the default cout
    // allowing us to pipe results both into there and a log file

    // INITIALIZATION

    // initialize the mesh
    NBody::MeshSerial mesh(nx, ny, nz, dx, dy, dz);
    // initialize the particle distribution as a Gaussian(?) not actually a uniform sphere oops
    mesh.InitializeParticles(n_part, r, sigma, m);

    // RUN THE INTEGRATOR

    // timing how long it takes
    auto t1 = high_resolution_clock::now();

    mesh.LeapfrogIntegrate(dt, tmax, ndt_save, ndt_track, restart, maxiter, tol, snap_prefix);

    auto t2 = high_resolution_clock::now();

    auto dur = duration_cast<seconds>(t2-t1);
    cout << "Total integration time: " << dur.count() << " s\n" << endl;
}