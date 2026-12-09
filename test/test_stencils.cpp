
#include "MeshSerial.hpp"

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>

using namespace std;

int main()
{
    // 1. Initialize the mesh

    const size_t nx = 6;
    const size_t ny = 7;
    const size_t nz = 8;

    const double dx = 0.5;
    const double dy = 1.0;
    const double dz = 1.5;

    NBody::MeshSerial mesh(nx, ny, nz, dx, dy, dz);

    cout << "Initializing stencil test..." << endl;

    const size_t N = nx * ny * nz;

    vector<double> phi(N, 0.0);

    // 2. Define a test potential
    //
    // Phi(x,y,z) = x^2 + 2y^2 + 3z^2
    //
    // Exact Laplacian:
    //     del^2 Phi = 2 + 4 + 6 = 12
    //
    // Exact gradients:
    //     dPhi/dx = 2x
    //     dPhi/dy = 4y
    //     dPhi/dz = 6z

    for (size_t i = 0; i < nx; i++)
    {
        for (size_t j = 0; j < ny; j++)
        {
            for (size_t k = 0; k < nz; k++)
            {
                const double x = i * dx;
                const double y = j * dy;
                const double z = k * dz;

                const size_t m = mesh.Calc1DIndex(i, j, k);

                phi[m] = x*x + 2.0*y*y + 3.0*z*z;
            }
        }
    }

    // 3. Apply the stencil matrices

    NBody::Matrix laplacian_stencil = mesh.GetLaplacianStencil();
    NBody::Matrix gradient_x_stencil = mesh.GetGradientXStencil();
    NBody::Matrix gradient_y_stencil = mesh.GetGradientYStencil();
    NBody::Matrix gradient_z_stencil = mesh.GetGradientZStencil();

    vector<double> laplacian = laplacian_stencil.MatVec(phi);
    vector<double> grad_x = gradient_x_stencil.MatVec(phi);
    vector<double> grad_y = gradient_y_stencil.MatVec(phi);
    vector<double> grad_z = gradient_z_stencil.MatVec(phi);

    // 4. Calculate maximum errors

    double max_laplacian_error = 0.0;
    double max_grad_x_error = 0.0;
    double max_grad_y_error = 0.0;
    double max_grad_z_error = 0.0;

    // Only test interior points.
    // The fourth-order gradient stencil requires two
    // neighboring points on either side.

    for (size_t i = 2; i < nx - 2; i++)
    {
        for (size_t j = 2; j < ny - 2; j++)
        {
            for (size_t k = 2; k < nz - 2; k++)
            {
                const double x = i * dx;
                const double y = j * dy;
                const double z = k * dz;

                const size_t m = mesh.Calc1DIndex(i, j, k);

                const double exact_laplacian = 12.0;
                const double exact_grad_x = 2.0 * x;
                const double exact_grad_y = 4.0 * y;
                const double exact_grad_z = 6.0 * z;

                max_laplacian_error = max(
                    max_laplacian_error,
                    abs(laplacian[m] - exact_laplacian)
                );

                max_grad_x_error = max(
                    max_grad_x_error,
                    abs(grad_x[m] - exact_grad_x)
                );

                max_grad_y_error = max(
                    max_grad_y_error,
                    abs(grad_y[m] - exact_grad_y)
                );

                max_grad_z_error = max(
                    max_grad_z_error,
                    abs(grad_z[m] - exact_grad_z)
                );
            }
        }
    }

    // 5. Print errors and test results
    
    const double tolerance = 1e-10;

    cout << "\nMaximum absolute errors:" << endl;
    cout << "Laplacian:  " << max_laplacian_error << endl;
    cout << "Gradient X: " << max_grad_x_error << endl;
    cout << "Gradient Y: " << max_grad_y_error << endl;
    cout << "Gradient Z: " << max_grad_z_error << endl;

    const bool laplacian_pass = max_laplacian_error < tolerance;
    const bool grad_x_pass = max_grad_x_error < tolerance;
    const bool grad_y_pass = max_grad_y_error < tolerance;
    const bool grad_z_pass = max_grad_z_error < tolerance;

    cout << "\nTest results:" << endl;
    cout << "Laplacian:  "
         << (laplacian_pass ? "PASSED" : "FAILED") << endl;

    cout << "Gradient X: "
         << (grad_x_pass ? "PASSED" : "FAILED") << endl;

    cout << "Gradient Y: "
         << (grad_y_pass ? "PASSED" : "FAILED") << endl;

    cout << "Gradient Z: "
         << (grad_z_pass ? "PASSED" : "FAILED") << endl;

    if (laplacian_pass && grad_x_pass && grad_y_pass && grad_z_pass)
    {
        cout << "\nAll stencil tests passed!" << endl;
        return 0;
    }

    cout << "\nSome stencil tests failed!" << endl;
    return 1;
}
