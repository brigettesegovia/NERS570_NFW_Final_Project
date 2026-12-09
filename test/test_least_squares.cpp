
#include <iostream>
#include <vector>
#include <cmath>
#include "MeshSerial.hpp"

using namespace std;

int main()
{
    NBody::MeshSerial mesh(3, 3, 3, 1.0, 1.0, 1.0);

    vector<vector<double>> H =
    {
        {4.0, 1.0},
        {2.0, 3.0},
        {0.0, 1.0}
    };

    double beta = 5.0;

    auto result = mesh.LeastSquares(H, beta);

    vector<double> y = get<0>(result);
    double residual = get<1>(result);

    cout << "\nLeast-squares solution:" << endl;

    for (size_t i = 0; i < y.size(); i++)
        cout << "y[" << i << "] = " << y[i] << endl;

    cout << "Residual = " << residual << endl;

    return 0;
}
