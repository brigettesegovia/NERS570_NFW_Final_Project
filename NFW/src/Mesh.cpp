#include "Mesh.hpp"

#include <stddef.h>
#include <vector>
#include <array>
#include <cassert>
#include <iostream>
#include <cmath>
#include <stdexcept>

using namespace std;

namespace NBody
{
    using namespace std;

    // constructors

    /**
     * @brief Constructs a mesh with specified dimensions and physical box size
     *
     * Initializes the number of mesh points along each dimension, calculates
     * the mesh spacing, and stores the physical coordinates of each mesh point.
     *
     * @param nx: Number of mesh points along the x dimension
     * @param ny: Number of mesh points along the y dimension
     * @param nz: Number of mesh points along the z dimension
     * @param boxSize: Physical length of the cubic mesh
     */
    Mesh::Mesh(const size_t nx, const size_t ny, const size_t nz, const double boxSize):
        _nx(nx), _ny(ny), _nz(nz), _boxSize(boxSize)
    {
        // Check mesh dimensions and box size
        if (nx < 2 || ny < 2 || nz < 2 ||
            !isfinite(boxSize) || boxSize <= 0.0)
        {
            throw invalid_argument("Invalid mesh dimensions.");
        }

        // Calculate mesh spacing
        _dx = boxSize / static_cast<double>(nx - 1);
        _dy = boxSize / static_cast<double>(ny - 1);
        _dz = boxSize / static_cast<double>(nz - 1);

        // Allocate coordinate arrays
        _x.resize(nx);
        _y.resize(ny);
        _z.resize(nz);

        // Calculate x coordinates
        for (size_t i = 0; i < nx; ++i)
        {
            _x[i] = static_cast<double>(i) * _dx;
        }

        // Calculate y coordinates
        for (size_t j = 0; j < ny; ++j)
        {
            _y[j] = static_cast<double>(j) * _dy;
        }

        // Calculate z coordinates
        for (size_t k = 0; k < nz; ++k)
        {
            _z[k] = static_cast<double>(k) * _dz;
        }
    }

    /**
     * @brief Copy constructor for Mesh
     *
     * Creates a copy of an existing mesh.
     *
     * @param other: existing Mesh object to copy
     *
     * Defaulted in Mesh.hpp
     */

    /**
     * @brief Copy assignment operator for Mesh
     *
     * Copies the contents of an existing mesh into this mesh.
     *
     * @param other: existing Mesh object to copy
     * @return Mesh&: reference to the updated mesh
     *
     * Defaulted in Mesh.hpp
     */

    /**
     * @brief Move constructor for Mesh
     *
     * Transfers the contents of an existing mesh into a new mesh.
     *
     * @param other: existing Mesh object to move
     *
     * Defaulted in Mesh.hpp
     */

    /**
     * @brief Move assignment operator for Mesh
     *
     * Transfers the contents of an existing mesh into this mesh.
     *
     * @param other: existing Mesh object to move
     * @return Mesh&: reference to the updated mesh
     *
     * Defaulted in Mesh.hpp
     */

    // destructor

    /**
     * @brief Virtual destructor for Mesh
     *
     * Allows derived mesh classes to be safely destroyed
     * through a base class pointer.
     *
     * Defaulted in Mesh.hpp
     */

    // getters

    /**
     * @brief Get the position array of the mesh
     *
     * @return size_t***: pointer to the 3D mesh position array
     *
     * Implemented directly in Mesh.hpp
     */

    // abstract methods

    /**
     * @brief Calculate the gravitational potential across the mesh
     *
     * Pure virtual method.
     * Implementation provided by MeshSerial or MeshParallel.
     */

    /**
     * @brief Calculate the density across the mesh
     *
     * Pure virtual method.
     * Implementation provided by MeshSerial or MeshParallel.
     */

    /**
     * @brief Update the positions of particles contained in the mesh
     *
     * Pure virtual method.
     * Implementation provided by MeshSerial or MeshParallel.
     */

    /**
     * @brief Update the velocities of particles contained in the mesh
     *
     * Pure virtual method.
     * Implementation provided by MeshSerial or MeshParallel.
     */

    /**
     * @brief Initialize particles within the mesh
     *
     * Pure virtual method.
     * Implementation provided by MeshSerial or MeshParallel.
     */

}
