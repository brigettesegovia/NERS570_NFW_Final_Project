#include "NBodySerial.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <cassert>

using namespace std;

int main()
{
    // Mesh dimensions and spacing
    size_t nx = 4;
    size_t ny = 5;
    size_t nz = 6;

    double dx = 1.0;
    double dy = 1.0;
    double dz = 1.0;

    // TEST 1: Particle exactly on a mesh point

    NBody::DMparticle p1(
        1.0, {1.0, 2.0, 3.0}, {0.0, 0.0, 0.0}
    );

    auto c1 = p1.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    double sum1 = 0.0;
    for (const auto& c : c1)
        sum1 += c.weight;

    assert(p1.IsInMesh());
    assert(abs(sum1 - 1.0) < 1e-12);

    // Exactly one contribution should have nonzero weight
    size_t nonzero1 = 0;
    for (const auto& c : c1)
        if (c.weight > 1e-12)
            nonzero1++;

    assert(nonzero1 == 1);

    // TEST 2: Particle halfway between mesh points

    NBody::DMparticle p2(
        1.0, {0.5, 0.5, 0.5}, {0.0, 0.0, 0.0}
    );

    auto c2 = p2.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    double sum2 = 0.0;
    for (const auto& c : c2)
        sum2 += c.weight;

    assert(p2.IsInMesh());
    assert(c2.size() == 8);
    assert(abs(sum2 - 1.0) < 1e-12);

    // All eight weights should be 1/8
    for (const auto& c : c2)
        assert(abs(c.weight - 0.125) < 1e-12);

    // TEST 3: Particle exactly at maximum mesh boundary

    NBody::DMparticle p3(
        1.0, {3.0, 4.0, 5.0}, {0.0, 0.0, 0.0}
    );

    auto c3 = p3.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    double sum3 = 0.0;
    for (const auto& c : c3)
        sum3 += c.weight;

    assert(p3.IsInMesh());
    assert(abs(sum3 - 1.0) < 1e-12);

    // Exactly one contribution should have nonzero weight
    size_t nonzero3 = 0;
    for (const auto& c : c3)
        if (c.weight > 1e-12)
            nonzero3++;

    assert(nonzero3 == 1);

    // TEST 4: Particle outside the mesh

    NBody::DMparticle p4(
        1.0, {-0.1, 2.0, 2.0}, {0.0, 0.0, 0.0}
    );

    auto c4 = p4.MeshPointAssignment(dx, dy, dz, nx, ny, nz);

    assert(!p4.IsInMesh());
    assert(c4.empty());

    // RESULTS

    cout << "CIC TEST 1 PASSED: Particle on a mesh point" << endl;
    cout << "CIC TEST 2 PASSED: Particle halfway between points" << endl;
    cout << "CIC TEST 3 PASSED: Particle at maximum boundary" << endl;
    cout << "CIC TEST 4 PASSED: Particle outside the mesh" << endl;

    cout << "\nAll CIC tests passed!" << endl;

    return 0;
}
