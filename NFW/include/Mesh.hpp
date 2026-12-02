#ifndef __NBody_Mesh__
#define __NBody_Mesh__

#include <stddef.h>
#include <vector>
#include <array>

#include "DMparticle.hpp"

using namespace std;

namespace NBody
{
    
    constexpr double G_GRAV = 4.30091e-6;             // gravitational constant [kpc (km/s)^2 / Msun]
    constexpr double PI     = 3.14159265358979323846; // pi lol
    
    class Mesh
    { 
        protected: 
            // mesh attributes
            // position
            // size_t*** _position;
            vector<double> _x;
            vector<double> _y;
            vector<double> _z;

            // particle association
            size_t*** _particleAssociation;

            // particles contained in the mesh
            vector<DMparticle> _particles;

            // number of mesh points along x, y, and z dimensions
            size_t _nx;
            size_t _ny;
            size_t _nz;

            // spacing of mesh cells along each dimension
            double _dx;
            double _dy;
            double _dz;

            // physical box size of mesh
            double _boxSize; 

        public:
            // constructor
            Mesh(size_t nx, size_t ny, size_t nz, double boxSize);

            // copy and move constructors
            Mesh(const Mesh& other) = default;
            Mesh& operator=(const Mesh& other) = default;
            Mesh(Mesh&& other) noexcept = default;
            Mesh& operator=(Mesh&& other) noexcept = default;

            // destructor
            virtual ~Mesh() = default;

            // getters
            // [[nodiscard]] size_t*** getPosition() const noexcept { return _position; }
            [[nodiscard]] const vector<double>& getX() const noexcept { return _x; }
            [[nodiscard]] const vector<double>& getY() const noexcept { return _y; }
            [[nodiscard]] const vector<double>& getZ() const noexcept { return _z; }
            [[nodiscard]] size_t    getNx()       const noexcept { return _nx; }
            [[nodiscard]] size_t    getNy()       const noexcept { return _ny; }
            [[nodiscard]] size_t    getNz()       const noexcept { return _nz; }
            [[nodiscard]] double    getDx()       const noexcept { return _dx; }
            [[nodiscard]] double    getDy()       const noexcept { return _dy; }
            [[nodiscard]] double    getDz()       const noexcept { return _dz; }
            // [[nodiscard]] size_t getN() const noexcept { return _N; }
            // [[nodiscard]] double getDx() const noexcept { return _dx; }
            [[nodiscard]] double getBoxSize() const noexcept { return _boxSize; }
            
            // abstract methods
            virtual void CalculatePotential() = 0;
            virtual void CalculateDensity() = 0;
            virtual void UpdateParticlePositions() = 0;
            virtual void UpdateParticleVelocities() = 0;
            virtual void InitializeParticles() = 0;

    };
}

#endif