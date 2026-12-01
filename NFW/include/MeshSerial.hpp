#ifndef __NBody_MeshSerial__
#define __NBody_MeshSerial__

#include <stddef.h>

#include "Mesh.hpp"
// #include "Matrix.hpp"
#include <vector>

using namespace std;

namespace NBody
{
    class MeshSerial : public Mesh
    {
        private:
            // mesh attributes
            vector<double> _potential;
            vector<double> _density;

        public:
            // Constructors
            MeshSerial() = default;
            MeshSerial(const size_t N, const double boxSize);

            // Copy and move constructors
            MeshSerial(const MeshSerial& other) = default;
            MeshSerial& operator=(const MeshSerial& other) = default;
            MeshSerial(MeshSerial&& other) noexcept = default;
            MeshSerial& operator=(MeshSerial&& other) noexcept = default;

            // Destructor
            ~MeshSerial() override = default;

            // Getters
            [[nodiscard]] const vector<double>& getPotential() const noexcept { return _potential; }
            [[nodiscard]] const vector<double>& getDensity() const noexcept { return _density; }

            // Methods
            void CalculatePotential() override;
            void CalculateDensity() override;
            void UpdateParticlePositions() override;
            void UpdateParticleVelocities() override;
            void InitializeParticles() override;
    };
}

#endif