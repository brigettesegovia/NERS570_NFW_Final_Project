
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
    size_t N,
    double dx
)
{
    size_t boundaryCount = 0;

    if (i == 0 || i == N - 1) ++boundaryCount;
    if (j == 0 || j == N - 1) ++boundaryCount;
    if (k == 0 || k == N - 1) ++boundaryCount;

    return (dx * dx * dx) /
           static_cast<double>(1 << boundaryCount);
}


int main()
{
    cout << "PIC / CIC IMPLEMENTATION TEST" << endl;


    // Initialize mesh
    const size_t N = 6;
    const double L = 5.0;

    TestMeshSerial mesh(N, L);

    const double dx = mesh.getDx();

    cout << "\nMesh initialized:" << endl;
    cout << "Resolution: " << N << " x " << N << " x " << N << endl;
    cout << "Box size: " << L << endl;
    cout << "Grid spacing: " << dx << endl;


    // TEST 1: CIC particle assignment

    cout << "\nTEST 1: CIC particle assignment" << endl;

    DMparticle particle1(
        8.0,
        vector<double>{1.25, 2.5, 3.75},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto contributions =
        particle1.MeshPointAssignment(dx, N);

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


    // TEST 3: Boundary assignment

    cout << "\nTEST 3: Boundary assignment" << endl;

    DMparticle boundaryParticle(
        4.0,
        vector<double>{0.25, 0.5, 0.75},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto boundaryContributions =
        boundaryParticle.MeshPointAssignment(dx, N);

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

    cout << "TEST 3 PASSED!" << endl;


    // TEST 3B: Upper boundary assignment

    cout << "\nTEST 3B: Upper boundary assignment" << endl;

    DMparticle upperBoundaryParticle(
        2.0,
        vector<double>{L, L, L},
        vector<double>{0.0, 0.0, 0.0}
    );

    const auto upperContributions =
        upperBoundaryParticle.MeshPointAssignment(dx, N);

    assert(upperContributions.size() == 1);

    assert(upperContributions[0].i == N - 1);
    assert(upperContributions[0].j == N - 1);
    assert(upperContributions[0].k == N - 1);

    assert(abs(upperContributions[0].weight - 1.0) < 1e-12);

    cout << "Upper boundary assignment passed!" << endl;


    // TEST 4: CalculateDensity()

    cout << "\nTEST 4: Mesh density calculation" << endl;

    mesh.AddParticle(particle1);
    mesh.AddParticle(boundaryParticle);

    mesh.CalculateDensity();

    const vector<double>& density = mesh.getDensity();

    // Check that density storage has the correct size
    assert(density.size() == N * N * N);

    double totalMass = 0.0;

    // Integrate density over the entire mesh
    for (size_t i = 0; i < N; ++i)
    {
        for (size_t j = 0; j < N; ++j)
        {
            for (size_t k = 0; k < N; ++k)
            {
                const size_t index =
                    i * N * N + j * N + k;

                const double volume =
                    GetGridVolume(i, j, k, N, dx);

                totalMass += density[index] * volume;
            }
        }
    }

    const double expectedMass =
        particle1.getMass() + boundaryParticle.getMass();

    cout << "Expected total mass: " << expectedMass << endl;
    cout << "Calculated total mass: " << totalMass << endl;

    assert(abs(totalMass - expectedMass) < 1e-10);

    cout << "TEST 4 PASSED!" << endl;


    // TEST 5: Reject outside particles

    cout << "\nTEST 5: Outside boundary handling" << endl;

    DMparticle outsideParticle(
        5.0,
        vector<double>{-0.5, 2.0, 2.0},
        vector<double>{0.0, 0.0, 0.0}
    );

    bool caughtException = false;

    try
    {
        const auto outsideContributions =
            outsideParticle.MeshPointAssignment(dx, N);
    }
    catch (const out_of_range&)
    {
        caughtException = true;
    }

    assert(caughtException);

    cout << "Outside particle correctly rejected." << endl;
    cout << "TEST 5 PASSED!" << endl;


    // ALL TESTS COMPLETE

    cout << "ALL TESTS PASSED!" << endl;
    return 0;
}
