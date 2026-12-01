#include "MeshSerial.hpp"

#include <stddef.h>
#include <vector>
#include <cassert>
#include <iostream>
#include <stdexcept>
#include <algorithm>

using namespace std;

namespace NBody
{
    using namespace std;

    // constructors

    /**
     * @brief Constructs a serial mesh with a specified resolution.
     *
     * Initializes the mesh geometry through the base Mesh constructor
     * and allocates storage for the density and potential fields.
     *
     * @param N: Number of mesh points per dimension
     * @param boxSize: Physical length of the box (L)
     */
    MeshSerial::MeshSerial(const size_t N, const double boxSize):
        Mesh(N, boxSize),
        _potential(N * N * N, 0.0),
        _density(N * N * N, 0.0)
    {
    }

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
     * @brief Get the gravitational potential field
     *
     * @return const vector<double>&: reference to the potential field
     */

    /**
     * @brief Get the density field
     *
     * @return const vector<double>&: reference to the density field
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
        // Reset density field
        fill(_density.begin(), _density.end(), 0.0);

        // Loop over all particles in the mesh
        for (const DMparticle& particle : _particles)
        {
            // Find the mesh points and CIC weights associated with particle
            const vector<MeshContribution> contributions =
                particle.MeshPointAssignment(_dx, _N);

            // Deposit particle mass onto neighboring mesh points
            for (const MeshContribution& contribution : contributions)
            {
                const size_t i = contribution.i;
                const size_t j = contribution.j;
                const size_t k = contribution.k;

                // Convert 3D indices into a 1D index
                const size_t index = i * _N * _N + j * _N + k;

                // Count how many dimensions are at a boundary
                size_t boundaryCount = 0;

                if (i == 0 || i == _N - 1) ++boundaryCount;
                if (j == 0 || j == _N - 1) ++boundaryCount;
                if (k == 0 || k == _N - 1) ++boundaryCount;

                // Calculate the effective volume associated with this point
                const double cellVolume =
                    (_dx * _dx * _dx) /
                    static_cast<double>(1 << boundaryCount);

                // Deposit mass weighted by the CIC interpolation weight
                _density[index] +=
                    particle.getMass() * contribution.weight / cellVolume;
            }
        }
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
    void MeshSerial::InitializeParticles()
    {
        cout << "Initializing particles in serial mesh..." << endl;
    }
    
}