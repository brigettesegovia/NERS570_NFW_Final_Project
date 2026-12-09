#include "NBodySerial.hpp"

#include <iostream>
#include <cassert>
#include <vector>

using namespace std;

int main()
{
    // Create a non-cubic mesh to catch indexing errors
    size_t nx = 6;
    size_t ny = 7;
    size_t nz = 8;

    double dx = 1.0;
    double dy = 1.0;
    double dz = 1.0;

    NBody::MeshSerial mesh(nx, ny, nz, dx, dy, dz);

    // Test every mesh point
    for (size_t i = 0; i < nx; i++)
    {
        for (size_t j = 0; j < ny; j++)
        {
            for (size_t k = 0; k < nz; k++)
            {
                // Convert 3D indices to a 1D index
                size_t q = mesh.Calc1DIndex(i, j, k);

                // Convert the 1D index back to 3D
                vector<size_t> idx = mesh.Calc3DIndex(q);

                // Check that the original indices are recovered
                assert(idx[0] == i);
                assert(idx[1] == j);
                assert(idx[2] == k);
            }
        }
    }

    // Check the first and last mesh points explicitly
    assert(mesh.Calc1DIndex(0, 0, 0) == 0);
    assert(mesh.Calc1DIndex(5, 6, 7) == 335);

    cout << "All mesh indexing tests passed!" << endl;

    return 0;
}