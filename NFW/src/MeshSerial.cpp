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
     * @param nx: Number of mesh points in the x direction
     * @param ny: Number of mesh points in the y direction
     * @param nz: Number of mesh points in the z direction
     * @param boxSize: Physical length of the box (L)
     */
    MeshSerial::MeshSerial(const size_t nx, const size_t ny, const size_t nz, const double boxSize):
        Mesh(nx, ny, nz, boxSize),
        _potential(nx * ny * nz, 0.0),
        _density(nx * ny * nz, 0.0)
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
     * @brief Calculates the density at each mesh point
     *
     * Deposits particle mass onto the mesh using Cloud-In-Cell (CIC)
     * interpolation weights and divides by the corresponding mesh volume.
     */
    void MeshSerial::CalculateDensity()
    {
        // Reset density array
        fill(_density.begin(), _density.end(), 0.0);

        // Loop through all particles
        for (DMparticle& particle : _particles)
        {
            // Calculate CIC mesh contributions
            const vector<MeshContribution> contributions =
                particle.MeshPointAssignment(_dx, _dy, _dz, _nx, _ny, _nz);

            // Deposit particle mass onto neighboring mesh points
            for (const MeshContribution& contribution : contributions)
            {
                const size_t i = contribution.i;
                const size_t j = contribution.j;
                const size_t k = contribution.k;

                // Convert 3D mesh indices into 1D array index
                const size_t index = i * _ny * _nz + j * _nz + k;

                // Count how many dimensions are at a mesh boundary
                size_t boundaryCount = 0;

                if (i == 0 || i == _nx - 1) ++boundaryCount;
                if (j == 0 || j == _ny - 1) ++boundaryCount;
                if (k == 0 || k == _nz - 1) ++boundaryCount;

                // Calculate effective mesh volume
                const double cellVolume =
                    (_dx * _dy * _dz) /
                    static_cast<double>(1 << boundaryCount);

                // Add particle density contribution
                _density[index] +=
                4.0 * PI * G_GRAV *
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