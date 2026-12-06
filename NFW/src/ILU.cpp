#include "ILU.hpp"

#include <vector>
#include <map>
#include <stdexcept>
#include <cmath>
#include <cstddef>

using namespace std;

namespace NBody
{

    /**
     * @brief Constructs an ILU(0) preconditioner
     *
     * Calculates the incomplete LU factorization of A,
     * preserving the original sparsity pattern.
     *
     * @param A: input square matrix in CSR format
     */
    ILU::ILU(const Matrix& A): _L(A.GetNrows(), A.GetNcols()), _U(A.GetNrows(), A.GetNcols()), _n(A.GetNrows())
    {
        // Make sure the matrix is square
        if (A.GetNrows() != A.GetNcols())
        {
            throw invalid_argument("ILU requires a square matrix.");
        }

        // Temporary sparse row storage for factorization
        // Each map stores: column index -> matrix value
        vector<map<size_t, double>> rows(_n);

        // Copy the original matrix into temporary storage
        // The input matrix must already be assembled in CSR format
        for (size_t i = 0; i < _n; i++)
        {
            for (const auto& [j, val] : A.GetRowEntries(i))
            {
                rows[i][j] = val;
            }
        }

        // ILU(0) FACTORIZATION
        // Perform incomplete LU factorization while preserving
        // the original sparsity pattern.

        // Loop through every row of the matrix.
        for (size_t i = 0; i < _n; i++)
        {
            // Process entries below the diagonal
            // These entries are used to calculate the
            // corresponding lower triangular factors L(i,j).
            for (auto it = rows[i].begin();
                 it != rows[i].end() && it->first < i;
                 ++it)
            {
                size_t j = it->first;

                // Get the diagonal pivot U(j,j)
                auto pivot_it = rows[j].find(j);

                if (pivot_it == rows[j].end() ||
                    abs(pivot_it->second) < 1e-14)
                {
                    throw runtime_error(
                        "Zero or near-zero pivot in ILU.");
                }

                double pivot = pivot_it->second;

                // Calculate L(i,j)
                double lij = it->second / pivot;

                // Store the lower triangular factor
                it->second = lij;

                // Update existing entries only
                // This preserves the original sparsity pattern
                for (auto upper = rows[j].upper_bound(j);
                     upper != rows[j].end();
                     ++upper)
                {
                    size_t k = upper->first;

                    auto entry = rows[i].find(k);

                    // Only update if the entry already exists
                    if (entry != rows[i].end())
                    {
                        entry->second -= lij * upper->second;
                    }
                }
            }
        }

        // EXTRACT L AND U INTO CSR MATRICES
        // After factorization, the temporary row storage
        // contains both triangular factors.

        for (size_t i = 0; i < _n; i++)
        {
            // L has a unit diagonal
            _L.SetValue(i, i, 1.0);

            for (const auto& [j, val] : rows[i])
            {
                if (j < i)
                {
                    // Lower triangular entries
                    _L.SetValue(i, j, val);
                }
                else
                {
                    // Diagonal and upper triangular entries
                    _U.SetValue(i, j, val);
                }
            }
        }

        // Assemble both matrices into CSR format
        // L and U are now ready to be used by the
        // forward and backward substitution functions.
        _L.Assemble();
        _U.Assemble();

        // Mark the ILU preconditioner as initialized.
        _initialized = true;
    }


    /**
     * @brief Forward substitution
     *
     * Solves Lz = rhs
     *
     * L has a unit diagonal.
     *
     * @param rhs: right-hand-side vector
     * @return solution vector z
     */
    vector<double> ILU::ForwardSolve(
        const vector<double>& rhs) const
    {
        if (!_initialized)
        {
            throw runtime_error(
                "ForwardSolve: ILU preconditioner has not been initialized.");
        }
        
        if (rhs.size() != _n)
        {
            throw invalid_argument(
                "ForwardSolve: RHS vector has incorrect size.");
        }

        vector<double> z(_n, 0.0);

        for (size_t i = 0; i < _n; i++)
        {
            double sum = rhs[i];

            // Only use entries below the diagonal
            for (const auto& [j, val] : _L.GetRowEntries(i))
            {
                if (j < i)
                {
                    sum -= val * z[j];
                }
            }

            // Unit diagonal, so no division required
            z[i] = sum;
        }

        return z;
    }


    /**
     * @brief Backward substitution
     *
     * Solves Uy = rhs
     *
     * @param rhs: right-hand-side vector
     * @return solution vector y
     */
    vector<double> ILU::BackwardSolve(
        const vector<double>& rhs) const
    {
        if (!_initialized)
        {
            throw runtime_error(
                "BackwardSolve: ILU preconditioner has not been initialized");
        }
        
        if (rhs.size() != _n)
        {
            throw invalid_argument(
                "BackwardSolve: RHS vector has incorrect size.");
        }

        vector<double> y(_n, 0.0);

        // Iterate backwards
        for (size_t i = _n; i-- > 0;)
        {
            double sum = rhs[i];
            double diagonal = 0.0;

            // Iterate through the upper triangular row
            for (const auto& [j, val] : _U.GetRowEntries(i))
            {
                if (j > i)
                {
                    sum -= val * y[j];
                }
                else if (j == i)
                {
                    diagonal = val;
                }
            }

            if (abs(diagonal) < 1e-14)
            {
                throw runtime_error(
                    "Zero or near-zero diagonal in ILU upper factor.");
            }

            y[i] = sum / diagonal;
        }

        return y;
    }


    /**
     * @brief Applies the ILU preconditioner
     *
     * Solves LUy = rhs using forward and backward substitution.
     *
     * @param rhs: input residual vector
     * @return preconditioned vector
     */
    vector<double> ILU::Apply(
        const vector<double>& rhs) const
    {
        if (!_initialized)
        {
            throw runtime_error(
                "Apply: ILU preconditioner has not been initialized.");
        }
        // First solve Lz = rhs
        vector<double> z = ForwardSolve(rhs);

        // Then solve Uy = z
        vector<double> y = BackwardSolve(z);

        return y;
    }

}
