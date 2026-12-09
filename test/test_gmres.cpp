
#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>

#include "MeshSerial.hpp"

using namespace std;

int main()
{
    // 1. Initialize mesh
    const size_t nx = 5;
    const size_t ny = 5;
    const size_t nz = 5;
    const size_t mesh_size = nx * ny * nz;

    NBody::MeshSerial mesh(nx, ny, nz, 1.0, 1.0, 1.0);

    // 2. Define exact solution
    vector<double> phi_exact(mesh_size, 0.0);

    for (size_t i = 0; i < mesh_size; i++)
    {
        phi_exact[i] = 1.0 + 0.01 * i;
    }

    // 3. Calculate right-hand side
    NBody::Matrix A = mesh.GetLaplacianStencil();

    vector<double> b = A.MatVec(phi_exact);

    // Populate mesh density with b
    vector<double>& density =
        const_cast<vector<double>&>(mesh.getDensity());

    density = b;

    // 4. Initial guess
    vector<double> phi0(mesh_size, 0.0);

    // 5. Test different Krylov dimensions
    vector<size_t> krylov_dimensions = {2, 5, 10, 15, 20, 30, 40, 50, 75, 100, 125};

    cout << "\nGMRES convergence test (5x5x5 mesh):" << endl;
    cout << "--------------------------------------------------------" << endl;
    cout << "   m       True Residual       Maximum Error" << endl;
    cout << "--------------------------------------------------------" << endl;

    for (size_t m : krylov_dimensions)
    {
        // Run GMRES
        auto result = mesh.GMRES(phi0, m, 1e-10);

        vector<double> phi_gmres = get<0>(result);
        double reported_residual = get<1>(result);

        // Calculate true residual
        vector<double> Aphi = A.MatVec(phi_gmres);

        double true_residual = 0.0;
        double max_error = 0.0;

        for (size_t i = 0; i < mesh_size; i++)
        {
            double ri = b[i] - Aphi[i];
            true_residual += ri * ri;

            double error = abs(phi_gmres[i] - phi_exact[i]);
            max_error = max(max_error, error);
        }

        true_residual = sqrt(true_residual);

        cout << "   " << m
             << "       " << true_residual
             << "       " << max_error << endl;

        cout << "           Reported residual: "
             << reported_residual << endl;
    }

    cout << "--------------------------------------------------------" << endl;

    return 0;
}
