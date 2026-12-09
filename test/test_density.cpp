#include "NBodySerial.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <cassert>

using namespace std;

// Test subclass lets us insert particles at known positions
class TestMeshSerial : public NBody::MeshSerial
{
public:
    using NBody::MeshSerial::MeshSerial;

    void AddParticle(
        double mass,
        vector<double> pos,
        vector<double> vel)
    {
        _particles.emplace_back(mass, pos, vel);
    }

    size_t GetParticleCount() const
    {
        return _particles.size();
    }
};

int main()
{
    // 1. Initialize mesh

    size_t nx = 4;
    size_t ny = 5;
    size_t nz = 6;

    double dx = 1.0;
    double dy = 1.0;
    double dz = 1.0;

    TestMeshSerial mesh(nx, ny, nz, dx, dy, dz);

    // 2. Add particles at known positions

    // Particle 1: exactly on an interior mesh point
    mesh.AddParticle(
        2.0, {1.0, 2.0, 3.0}, {0.0, 0.0, 0.0}
    );

    // Particle 2: halfway between eight mesh points
    mesh.AddParticle(
        4.0, {1.5, 1.5, 1.5}, {0.0, 0.0, 0.0}
    );

    // Particle 3: exactly at a corner
    mesh.AddParticle(
        3.0, {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}
    );

    // Particle 4: outside the mesh
    mesh.AddParticle(
        5.0, {-1.0, 2.0, 2.0}, {0.0, 0.0, 0.0}
    );

    // Expected mass inside the mesh
    const double expectedMass = 2.0 + 4.0 + 3.0;

    // 3. Calculate density

    mesh.CalculateDensity();

    const vector<double>& density = mesh.getDensity();

    // 4. Recover total mass from density

    double recoveredMass = 0.0;

    for (size_t i = 0; i < nx; ++i)
    {
        for (size_t j = 0; j < ny; ++j)
        {
            for (size_t k = 0; k < nz; ++k)
            {
                // Flattened index
                size_t index = mesh.Calc1DIndex(i, j, k);

                // Count boundary dimensions
                size_t boundaryCount = 0;

                if (i == 0 || i == nx - 1) ++boundaryCount;
                if (j == 0 || j == ny - 1) ++boundaryCount;
                if (k == 0 || k == nz - 1) ++boundaryCount;

                // Effective volume associated with this mesh point
                double cellVolume =
                    (dx * dy * dz) /
                    static_cast<double>(1 << boundaryCount);

                // Recover physical mass from the Poisson source
                recoveredMass +=
                    density[index] * cellVolume /
                    (4.0 * NBody::PI * NBody::G_GRAV);
            }
        }
    }

    // 5. Check off-mesh particle tracking

    const auto& offMesh = mesh.GetOffMeshParticles();

    assert(offMesh.size() == 1);
    assert(offMesh[0] == 3);

    // 6. Print results

    cout << "Expected in-mesh mass: " << expectedMass << " Msun" << endl;
    cout << "Recovered mesh mass:   " << recoveredMass << " Msun" << endl;

    cout << "Off-mesh particles:    " << offMesh.size() << endl;

    // 7. Verify mass conservation

    double relativeError =
        abs(recoveredMass - expectedMass) / expectedMass;

    cout << "Relative mass error:   " << relativeError << endl;

    assert(relativeError < 1e-10);

    cout << "\nAll density tests passed!" << endl;

    return 0;
}
