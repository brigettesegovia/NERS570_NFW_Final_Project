#include "MeshSerial.hpp"

#include <stddef.h>
#include <vector>
#include <cassert>
#include <iostream>
#include <cmath>
#include <random>

using namespace std;

namespace NBody
{
    using namespace std;

    // constructors

    /**
     * @brief Default constructor for MeshSerial
     * 
     * Initializes a serial mesh.
     * 
     * Defaulted in MeshSerial.hpp
     * 
     */

    /**
     * @brief Copy constructor for MeshSerial
     * 
     * Creates a copy of an existing serial mesh.
     * 
     * @param other: existing MeshSerial object to copy
     * 
     * Defaulted in MeshSerial.hpp
     */
    
    /**
     * @brief Copy assignment operator for MeshSerial
     *
     * Copies the contents of an existing serial mesh into this mesh.
     *
     * @param other: existing MeshSerial object to copy
     * @return MeshSerial&: reference to the updated mesh
     *
     * Defaulted in MeshSerial.hpp
     */

    /**
     * @brief Move constructor for MeshSerial
     *
     * Transfers the contents of an existing serial mesh into a new mesh.
     *
     * @param other: existing MeshSerial object to move
     *
     * Defaulted in MeshSerial.hpp
     */

    /**
     * @brief Move assignment operator for MeshSerial
     *
     * Transfers the contents of an existing serial mesh into this mesh.
     *
     * @param other: existing MeshSerial object to move
     * @return MeshSerial&: reference to the updated mesh
     *
     * Defaulted in MeshSerial.hpp
     */

    // destructor

    /**
     * @brief Destructor for MeshSerial
     *
     * Destroys the serial mesh.
     *
     * Defaulted in MeshSerial.hpp
     */

    // getters

    /**
     * @brief Get the gravitational potential matrix
     *
     * @return const Matrix&: reference to the potential matrix
     */

    /**
     * @brief Get the density matrix
     *
     * @return const Matrix&: reference to the density matrix
     */

    // methods

    /**
     * @brief Calculate the gravitational potential across the mesh
     * 
     * Calculate the gravitational potential at each mesh cell.
     * 
     * Currently a placeholder for the numerical implementation.
     */
    void MeshSerial::CalculatePotential()
    {
        cout << "Calculating gravitational potential..." << endl;
    }

    /**
     * @brief Calculate the density across the mesh
     * 
     * Calculates the density at each mesh cell based on particles contained in the mesh.
     * 
     * Currently a placeholder for the numerical implementation.
     */
    void MeshSerial::CalculateDensity()
    {
        cout << "Calculating mesh density..." << endl;
    }

    /**
     * @brief Update the positions of particles contained in the mesh
     * 
     * Updates particle positions based on their velocities and the gravitational forces acting on them
     * 
     * Currently a placeholder for the numerical implementation
     */
    void MeshSerial::UpdateParticlePositions()
    {
        cout << "Updating particle positions..." << endl;
    }
    
    /** 
     * @brief Update the velocities of particles contained in the mesh
     * 
     * Updates particle velocities based on the gravitational acceleration calculated from the mesh
     * 
     * Currently a placeholder for the numerical implementation
     */
    void MeshSerial::UpdateParticleVelocities()
    {
        cout << "Updating particle velocities..." << endl;
    }

    /**
     * @brief Initialize particles within the mesh
     * 
     * Initializes the particles and associates them with their corresponding mesh cells.
     * 
     * Currently a placeholder for the numerical implementation
     */
    void MeshSerial::InitializeParticles(const int nParticles = 100000, const double radius = 10, const double vel_disp_stddev = 0.05)
    {
        cout << "Initializing particles in serial mesh..." << endl;
        random_device rd;
        mt19937 gen(rd());
        uniform_real_distribution<double> uniform_dist(0.0, 1.0);
        normal_distribution<double> normal_dist(0, vel_disp_stddev);

        for (int i = 0; i < nParticles; i++) {
            double r = radius * pow(uniform_dist(gen), 1.0/3.0);
            double theta = M_PI * uniform_dist(gen);
            double phi = 2.0 * M_PI * uniform_dist(gen);
            vector<double> pos = {r * sin(theta) * cos(phi), r * sin(theta) * sin(phi), r * cos(theta)};
            
            vector<double> vel = {0.0+normal_dist(gen), 0.0+normal_dist(gen), 0.0+normal_dist(gen)};
            
            _particles.emplace_back(1.0/nParticles, pos, vel);
        }

    }
    
}