
#include "DMparticle.hpp"
#include "MeshSerial.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <stdexcept>
#include <cassert>

using namespace std;
using namespace NBody;


// Temporary test class to access the protected particle vector
class TestMeshSerial : public MeshSerial
{
    public:
        using MeshSerial::MeshSerial;

        void AddParticle(const DMparticle& particle)
        {
            _particles.push_back(particle);
        }
};


// Calculate the effective volume associated with a grid point
double GetGridVolume(
    size_t i,
    size_t j,
    size_t k,
    size_t nx,
    size_t ny,
    size_t nz,
    double dx,
    double dy,
    double dz
)
{
    size_t boundaryCount = 0;

    if (i == 0 || i == nx - 1) ++boundaryCount;
    if (j == 0 || j == ny - 1) ++boundaryCount;
    if (k == 0 || k == nz - 1) ++boundaryCount;

    return (dx * dy * dz) /
           static_cast<double>(1 << boundaryCount);
}


// Test that a particle outside the mesh throws an exception
void TestOutsideParticle(
    const vector<double>& position,
    const double dx,
    const double dy,
    const double dz,
    const size_t nx,
    const size_t ny,
    const size_t nz
)
{
    DMparticle particle(
        5.0,
        position,
        vector<double>{0.0, 0.0, 0.0}
    );

    bool caughtException = false;

    try
    {
        const auto contributions =
            particle.MeshPointAssignment(dx, dy, dz, nx, ny, nz);
    }
    catch (const out_of_range& error)
    {
        caughtException = true;

        cout << "Caught expected exception: "
             << error.what() << endl;
    }

    assert(caughtException);
    assert(particle.IsInMesh() == false);
}


// Test that a particle on the mesh boundary is accepted
void TestInsideParticle(
    const vector<double>& position,
    const size_t expectedContributions,
    const double dx,
    const double dy,
    const double dz,
    const size_t nx,
    const size_t ny,
    const size_t nz
)
{
    DMparticle particle(
        5.0,
        position,
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto contributions =
        particle.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    assert(particle.IsInMesh() == true);
    assert(contributions.size() == expectedContributions);

    double weightSum = 0.0;

    for (const auto& contribution : contributions)
    {
        weightSum += contribution.weight;
    }

    assert(abs(weightSum - 1.0) < 1e-12);
}


int main()
{
    cout << "PIC / CIC IMPLEMENTATION TEST" << endl;


    // Initialize mesh
    const size_t nx = 6;
    const size_t ny = 7;
    const size_t nz = 8;
    const double L = 5.0;

    TestMeshSerial mesh(nx, ny, nz, L);

    const double dx = mesh.getDx();
    const double dy = mesh.getDy();
    const double dz = mesh.getDz();

    cout << "\nMesh initialized:" << endl;
    cout << "Resolution: " << nx << " x " << ny << " x " << nz << endl;
    cout << "Box size: " << L << endl;
    cout << "Grid spacing: " << dx << ", " << dy << ", " << dz << endl;


    // TEST 1: CIC particle assignment

    cout << "\nTEST 1: CIC particle assignment" << endl;

    DMparticle particle1(
        8.0,
        vector<double>{1.25, 2.25, 3.25},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto contributions =
        particle1.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    double weightSum = 0.0;

    for (const auto& contribution : contributions)
    {
        cout << "Grid point ("
            << contribution.i << ", "
            << contribution.j << ", "
            << contribution.k << ") "
            << "Weight: " << contribution.weight << endl;

        weightSum += contribution.weight;
    }

    assert(contributions.size() == 8);
    assert(abs(weightSum - 1.0) < 1e-12);
    assert(particle1.IsInMesh() == true);

    cout << "Total CIC weight: " << weightSum << endl;
    cout << "TEST 1 PASSED!" << endl;


    // TEST 2: Mass conservation

    cout << "\nTEST 2: Mass conservation" << endl;

    const double depositedMass =
        particle1.getMass() * weightSum;

    cout << "Original particle mass: "
         << particle1.getMass() << endl;

    cout << "Deposited particle mass: "
         << depositedMass << endl;

    assert(abs(depositedMass - particle1.getMass()) < 1e-12);

    cout << "TEST 2 PASSED!" << endl;


    // TEST 3: Lower boundary assignment

    cout << "\nTEST 3: Lower boundary assignment" << endl;

    DMparticle boundaryParticle(
        4.0,
        vector<double>{0.0, 0.5, 0.75},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto boundaryContributions =
        boundaryParticle.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    double boundaryWeightSum = 0.0;

    for (const auto& contribution : boundaryContributions)
    {
        boundaryWeightSum += contribution.weight;
    }

    cout << "Number of valid contributions: "
         << boundaryContributions.size() << endl;

    cout << "Total boundary CIC weight: "
         << boundaryWeightSum << endl;

    assert(boundaryWeightSum > 0.0);
    assert(abs(boundaryWeightSum - 1.0) < 1e-12);
    assert(boundaryParticle.IsInMesh() == true);

    cout << "TEST 3 PASSED!" << endl;


    // TEST 3B: Upper boundary assignment

    cout << "\nTEST 3B: Upper boundary assignment" << endl;

    DMparticle upperBoundaryParticle(
        2.0,
        vector<double>{L, L, L},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto upperContributions =
        upperBoundaryParticle.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    assert(upperContributions.size() == 1);

    assert(upperContributions[0].i == nx - 1);
    assert(upperContributions[0].j == ny - 1);
    assert(upperContributions[0].k == nz - 1);

    assert(abs(upperContributions[0].weight - 1.0) < 1e-12);
    assert(upperBoundaryParticle.IsInMesh() == true);

    cout << "Upper boundary assignment passed!" << endl;


    // TEST 4: CalculateDensity()

    cout << "\nTEST 4: Mesh density calculation" << endl;

    // Create a mesh and add two particles
    TestMeshSerial densityMesh(nx, ny, nz, L);

    densityMesh.AddParticle(
        DMparticle(
            8.0,
            vector<double>{1.25, 2.25, 3.25},
            vector<double>{0.0, 0.0, 0.0}
        )
    );

    densityMesh.AddParticle(
        DMparticle(
            4.0,
            vector<double>{0.0, 0.5, 0.75},
            vector<double>{0.0, 0.0, 0.0}
        )
    );

    // Calculate density
    densityMesh.CalculateDensity();

    // Integrate density over the mesh
    double totalMass = 0.0;

    for (size_t i = 0; i < nx; ++i)
    {
        for (size_t j = 0; j < ny; ++j)
        {
            for (size_t k = 0; k < nz; ++k)
            {
                const size_t index = i * ny * nz + j * nz + k;

                const double cellVolume =
                    GetGridVolume(i, j, k, nx, ny, nz, dx, dy, dz);

                totalMass += densityMesh.getDensity()[index] * cellVolume;
            }
        }
    }

    // Expected integrated source = 4*pi*G*total particle mass
    const double expectedMass = 12.0;
    const double expectedSource = 4.0 * PI * G_GRAV * expectedMass;

    cout << "Expected integrated source: " << expectedSource << endl;
    cout << "Calculated integrated source: " << totalMass << endl;

    assert(abs(totalMass - expectedSource) < 1e-10);

    cout << "TEST 4 PASSED!" << endl;


    // TEST 5: Outside boundary handling

    cout << "\nTEST 5: Outside boundary handling" << endl;

    cout << "\nTesting negative x position..." << endl;
    TestOutsideParticle({-0.5, 2.0, 2.0}, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting negative y position..." << endl;
    TestOutsideParticle({2.0, -0.5, 2.0}, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting negative z position..." << endl;
    TestOutsideParticle({2.0, 2.0, -0.5}, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting x position beyond upper boundary..." << endl;
    TestOutsideParticle({5.5, 2.0, 2.0}, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting y position beyond upper boundary..." << endl;
    TestOutsideParticle({2.0, 5.5, 2.0}, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting z position beyond upper boundary..." << endl;
    TestOutsideParticle({2.0, 2.0, 5.5}, dx, dy, dz, nx, ny, nz);

    cout << "TEST 5 PASSED!" << endl;


    // TEST 6: Particles exactly on mesh boundaries

    cout << "\nTEST 6: Particles on mesh boundaries" << endl;

    cout << "\nTesting lower x boundary..." << endl;
    TestInsideParticle({0.0, 2.0, 2.0}, 4, dx, dy, dz, nx, ny, nz);

    cout << "\nTesting upper corner..." << endl;
    TestInsideParticle({L, L, L}, 1, dx, dy, dz, nx, ny, nz);

    cout << "TEST 6 PASSED!" << endl;


    // ALL TESTS COMPLETE

    cout << "\nALL TESTS PASSED!" << endl;

    return 0;
}
