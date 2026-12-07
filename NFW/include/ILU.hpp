#ifndef __NBody_ILU__
#define __NBody_ILU__

#include "Matrix.hpp"
#include <vector>
#include <cstddef>

namespace NBody
{
    /**
     * @brief Incomplete LU (ILU) preconditioner for linear systems.
     *
     * The ILU class computes an approximate LU factorization of a
     * square matrix A, such that:
     *     A approximately equals L * U
     *
     * where L is a lower triangular matrix and U is an upper
     * triangular matrix.
     */
    class ILU
    {
    private:

        // Lower triangular factor obtained from the ILU decomposition.
        // Contains the diagonal and entries below the diagonal.
        Matrix _L{1,1};

        // Upper triangular factor obtained from the ILU decomposition.
        // Contains the diagonal and entries above the diagonal.
        Matrix _U{1,1};

        // Dimension of the original square matrix A (n x n).
        size_t _n = 0;

        // Tracks whether the ILU factorization has been initialized.
        bool _initialized = false;

    public:

        /**
         * @brief Default constructs an empty ILU preconditioner.
         *
         * Defers the incomplete LU factorization until an assembled
         * matrix is available.
         */
        ILU() = default;

        /**
         * @brief Constructs the incomplete LU factorization of a matrix.
         *
         * Computes the lower and upper triangular factors of the
         * input matrix A, such that A is approximately equal to L * U.
         *
         * @param A Input square matrix to be factorized.
         */
        ILU(const Matrix& A);

        /**
         * @brief Default destructor.
         *
         * Releases the resources associated with the ILU object.
         */
        ~ILU() = default;

        /**
         * @brief Applies the ILU preconditioner to a vector.
         *
         * Solves the two triangular systems:
         * L * y = rhs
         * U * x = y
         * Returns the resulting vector x without explicitly
         * calculating the inverse of the original matrix.
         *
         * @param rhs Right-hand side vector to be preconditioned.
         * @return Solution vector after applying the ILU preconditioner.
         */
        std::vector<double> Apply(const std::vector<double>& rhs) const;


        /**
         * @brief Solves a lower triangular system using forward substitution.
         *
         * Solves:
         * L * y = rhs
         *
         * Starting from the first row and proceeding toward the
         * last row.
         *
         * @param rhs Right-hand side vector of the linear system.
         * @return Solution vector y.
         */
        std::vector<double> ForwardSolve(const std::vector<double>& rhs) const;


        /**
         * @brief Solves an upper triangular system using backward substitution.
         *
         * Solves:
         * U * x = rhs
         *
         * Starting from the last row and proceeding toward the
         * first row.
         *
         * @param rhs Right-hand side vector of the linear system.
         * @return Solution vector x.
         */
        std::vector<double> BackwardSolve(const std::vector<double>& rhs) const;


        /**
         * @brief Returns the lower triangular factor.
         *
         * Provides read-only access to the L matrix constructed
         * during the incomplete LU factorization.
         *
         * @return Constant reference to the lower triangular matrix.
         */
        const Matrix& GetL() const noexcept { return _L; }


        /**
         * @brief Returns the upper triangular factor.
         *
         * Provides read-only access to the U matrix constructed
         * during the incomplete LU factorization.
         *
         * @return Constant reference to the upper triangular matrix.
         */
        const Matrix& GetU() const noexcept { return _U; }
    };
}

#endif
