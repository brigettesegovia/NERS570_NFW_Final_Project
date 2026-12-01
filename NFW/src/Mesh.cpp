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
     * @brief Constructs a uniform cubic mesh.
     *
     * Initializes the mesh resolution, physical box size,
     * and spacing between mesh points.
     *
     * @param N: Number of mesh points per dimension
     * @param boxSize: Physical length of the box (L)
     */
    Mesh::Mesh(const size_t N, const double boxSize)
    {
        // Check that mesh dimensions are valid
        if (N < 2 || !isfinite(boxSize) || boxSize <= 0.0)
        {
            throw invalid_argument("Invalid mesh dimensions.");
        }

        _N = N;
        _boxSize = boxSize;

        // Include both endpoints: 0 and L
        _dx = boxSize / static_cast<double>(N - 1);
    }

    /**
     * @brief Default constructor for Mesh
     *
     * Initializes a mesh object with a given number of cells along each dimension
     * and a given cell size in each dimension.
     *
     * @param nx: (size_t) Number of cells in x dimension
     * @param ny: (size_t) Number of cells in y dimension
     * @param nx: (size_t) Number of cells in z dimension
     * @param dx: (double) Size (length) of a cell along x dimension *in kpc*
     * @param dy: (double) Size (length) of a cell along y dimension *in kpc*
     * @param dz: (double) Size (length) of a cell along z dimension *in kpc*
     */
    Mesh::Mesh(size_t nx, size_t ny, size_t nz, double dx, double dy, double dz):
    _nx(nx), _ny(ny), _nz(nz), _dx(dx), _dy(dy), _dz(dz)
    {}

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
