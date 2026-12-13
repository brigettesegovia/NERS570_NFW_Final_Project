#include "MeshSerial.hpp"

#include <stddef.h>
#include <vector>
#include <cassert>
#include <iostream>
#include <cmath>
#include <tuple>
#include <algorithm>
#include <random>
#include <random>

// NOTE FROM HANGA: I MAY HAVE TO REWRITE MY STUFF WITH PROPER ARRAYS
// INSTEAD OF VECTORS OF VECTORS BECAUSE APPARENTLY THOSE ARE SLOW AF

using namespace std;

namespace NBody
{

    // constructors

    /**
     * @brief Default constructor for MeshSerial
     * 
     * Initializes a serial mesh.
     * 
     * Defaulted in MeshSerial.hpp
     * 
     */

    /**
     * @brief Constructor for MeshSerial with mesh sizes specifed
     * 
     * Also constructs the 7-point stencil `Matrix` for computing the Laplacian
     */
    MeshSerial::MeshSerial(size_t nx, size_t ny, size_t nz, double dx, double dy, double dz):
    Mesh(nx, ny, nz, dx, dy, dz)
    {
        cout << "Initializing mesh...\n" << endl;
        // construct Laplacian and gradient stencils
        _ConstructStencils();
        // compute the incomplete LU factorization of the Laplacian stencil
        // to use as a preconditioner later
        this->_ilu = ILU(this->_stencil_laplacian);
        // initialize potential and density vectors
        _potential = vector<double>(this->_nx*this->_ny*this->_nz, 0.0);
        _density = vector<double>(this->_nx*this->_ny*this->_nz, 0.0);
    }

    /**
     * @brief Copy constructor for MeshSerial
     * 
     * Creates a copy of an existing serial mesh.
     * 
     * @param other: existing MeshSerial object to copy
     * 
     * Defaulted in MeshSerial.hpp
     */
    
    /**
     * @brief Copy assignment operator for MeshSerial
     *
     * Copies the contents of an existing serial mesh into this mesh.
     *
     * @param other: existing MeshSerial object to copy
     * @return MeshSerial&: reference to the updated mesh
     *
     * Defaulted in MeshSerial.hpp
     */

    /**
     * @brief Move constructor for MeshSerial
     *
     * Transfers the contents of an existing serial mesh into a new mesh.
     *
     * @param other: existing MeshSerial object to move
     *
     * Defaulted in MeshSerial.hpp
     */

    /**
     * @brief Move assignment operator for MeshSerial
     *
     * Transfers the contents of an existing serial mesh into this mesh.
     *
     * @param other: existing MeshSerial object to move
     * @return MeshSerial&: reference to the updated mesh
     *
     * Defaulted in MeshSerial.hpp
     */

    // destructor

    /**
     * @brief Destructor for MeshSerial
     *
     * Destroys the serial mesh.
     *
     * Defaulted in MeshSerial.hpp
     */

    // getters

    /**
     * @brief Get the gravitational potential matrix
     *
     * @return const Matrix&: reference to the potential matrix
     */

    /**
     * @brief Get the density matrix
     *
     * @return const Matrix&: reference to the density matrix
     */

    // methods

    /**
     * @brief Constructs a 7-point stencil for computing the Laplacian 
     * of the potential and the 5-point stencils for each component of
     * the gradient of the potential. 
     * NOTE: These have Dirichlet (0) boundary conditions for both the
     * potential and its gradient.
     * This is a private method meant to be used internally
     * when the serial `Mesh` is initialized.
     */
    void MeshSerial::_ConstructStencils()
    {
        // initialize Laplacian and gradient stencils
        // NOTE: these are constructed with Dirichlet (0) boundary conditions in mind
        size_t stencil_size = this->_nx * this->_ny * this->_nz;
        this->_stencil_laplacian = Matrix (stencil_size, stencil_size);
        this->_stencil_grad_x = Matrix (stencil_size, stencil_size);
        this->_stencil_grad_y = Matrix (stencil_size, stencil_size);
        this->_stencil_grad_z = Matrix (stencil_size, stencil_size);
        // calculate 1/(di^2) factor for each dimension i
        // needed to calculate Laplacian
        double inv_dx2 = 1.0 / (this->_dx * this->_dx);
        double inv_dy2 = 1.0 / (this->_dy * this->_dy);
        double inv_dz2 = 1.0 / (this->_dz * this->_dz);
        // calculate 1/(12*di) for each dimension i for gradient
        double inv_12dx = 1.0 / (12.0*this->_dx);
        double inv_12dy = 1.0 / (12.0*this->_dy);
        double inv_12dz = 1.0 / (12.0*this->_dz);

        // loop through every i,j,k position in mesh
        for (size_t i=0; i<this->_nx; i++)
        {
            for (size_t j=0; j<this->_ny; j++)
            {
                for (size_t k=0; k<this->_nz; k++)
                {
                    // convert from 3D to 1D index
                    size_t m = Calc1DIndex(i, j, k);

                    // Laplacian first - 7 point stencil
                    // set diagonal 
                    // (subtract -6 times the value of potential at i,j,k)
                    this->_stencil_laplacian.SetValue(m, m, -2.0 * (inv_dx2 + inv_dy2 + inv_dz2));
                    // set various off-diagonals 
                    // (add the values of the potential at +/-1 of i,j,k in all 3 dimensions)
                    // have to account for phi=0 boundary conditions
                    if (i<this->_nx-1) this->_stencil_laplacian.SetValue(m, Calc1DIndex(i+1,j,k), inv_dx2);
                    if (i>0)           this->_stencil_laplacian.SetValue(m, Calc1DIndex(i-1,j,k), inv_dx2);
                    if (j<this->_ny-1) this->_stencil_laplacian.SetValue(m, Calc1DIndex(i,j+1,k), inv_dy2);
                    if (j>0)           this->_stencil_laplacian.SetValue(m, Calc1DIndex(i,j-1,k), inv_dy2);
                    if (k<this->_nz-1) this->_stencil_laplacian.SetValue(m, Calc1DIndex(i,j,k+1), inv_dz2);
                    if (k>0)           this->_stencil_laplacian.SetValue(m, Calc1DIndex(i,j,k-1), inv_dz2);

                    // now for the gradients (5-point stencils) - only have off-diagonals!
                    // x
                    if (i<this->_nx-2) this->_stencil_grad_x.SetValue(m, Calc1DIndex(i+2,j,k), -1.0*inv_12dx);
                    if (i<this->_nx-1) this->_stencil_grad_x.SetValue(m, Calc1DIndex(i+1,j,k),  8.0*inv_12dx);
                    if (i>1)           this->_stencil_grad_x.SetValue(m, Calc1DIndex(i-2,j,k),      inv_12dx);
                    if (i>0)           this->_stencil_grad_x.SetValue(m, Calc1DIndex(i-1,j,k), -8.0*inv_12dx);

                    // y
                    if (j<this->_ny-2) this->_stencil_grad_y.SetValue(m, Calc1DIndex(i,j+2,k), -1.0*inv_12dy);
                    if (j<this->_ny-1) this->_stencil_grad_y.SetValue(m, Calc1DIndex(i,j+1,k),  8.0*inv_12dy);
                    if (j>1)           this->_stencil_grad_y.SetValue(m, Calc1DIndex(i,j-2,k),      inv_12dy);
                    if (j>0)           this->_stencil_grad_y.SetValue(m, Calc1DIndex(i,j-1,k), -8.0*inv_12dy);

                    // z
                    if (k<this->_nz-2) this->_stencil_grad_z.SetValue(m, Calc1DIndex(i,j,k+2), -1.0*inv_12dz);
                    if (k<this->_nz-1) this->_stencil_grad_z.SetValue(m, Calc1DIndex(i,j,k+1),  8.0*inv_12dz);
                    if (k>1)           this->_stencil_grad_z.SetValue(m, Calc1DIndex(i,j,k-2),      inv_12dz);
                    if (k>0)           this->_stencil_grad_z.SetValue(m, Calc1DIndex(i,j,k-1), -8.0*inv_12dz);

                }
            }
        }
        // finally assemble stencils
        this->_stencil_laplacian.Assemble();
        this->_stencil_grad_x.Assemble();
        this->_stencil_grad_y.Assemble();
        this->_stencil_grad_z.Assemble();
    }

    /**
     * @brief Constructs the transpose of the Givens rotation matrix.
     * Intended for use in the least squares problem.
     * 
     * @param col: (vector<double>) the vector representing the column being modified
     * @param i: (size_t) the (row) index of the column element being used to zero out 
     *           another column element
     * @param j: (size_t) the (row) index of the column element being zeroed out
     * 
     * @returns (Matrix) the transpose of the Givens rotation matrix
     */
    NBody::Matrix MeshSerial::ConstructGivens(const vector<double>& col, const size_t i, const size_t k)
    {
        // the (transpose of the) Givens rotation matrix is EXTREMELY sparse so this warrants a CSR Matrix
        // at least it will be sparse for any reasonably large n
        Matrix GT(col.size(), col.size());

        // calculate c & s coefficicents used to zero out j-th element of column (v vector) 
        // with i-th element of column 
        double denominator = sqrt(col[i]*col[i] + col[k]*col[k]);
        double c = 1.0;
        double s = 0.0;
        if (denominator > 0.0)
        {
            c = col[i] / denominator;
            s = -col[k] / denominator;
        }

        for (size_t t=0; t<col.size(); t++)
        {
            if (t==i) 
            {
                GT.SetValue(i, i, c);
                GT.SetValue(i, k, -s);
            }
            else if (t==k)
            {
                GT.SetValue(k, k, c);
                GT.SetValue(k, i, s);
            }
            else GT.SetValue(t, t, 1.0);
        }

        GT.Assemble();
        return GT;
    }

    /**
     * @brief computes the least squares solution to argmin||beta*e1 - Hj*ym||_2
     * 
     * i.e. finds the ym that minimizes the residual of beta*e1 - Hj*ym using
     * QR decomposition. Q and R are constructed using Givens rotations.
     * 
     * @param H: the (m+1)x(m) Hessenberg matrix generated by GMRES
     * @param beta: the 2-norm of the initial guess potential x0's residual
     * 
     * @returns (tuple<vector<double>, double>) a tuple containing the least squares 
     *          solution vector ym and the 2-norm of its residual
     */
    tuple<vector<double>, double> MeshSerial::LeastSquares(const vector<vector<double>>& H, const double beta)
    {
        size_t m = H[0].size();
        vector<double> ym(m, 0.0);
        // solving H*ym = beta*e1 with least squares 
        // QR decomposition of H using Givens rotations
        // prepare Q and R matrices
        // although we actually need transpose of Q
        // H = (m+1)x(m) -> G = (m+1)x(m+1) -> R = (m+1)x(m), Q = (m+1)x(m+1)
        // most efficient way to do this is probably just to do first iteration of loop
        // otherwise would have to initialize QT as an identity matrix 
        // which probably takes way too much time
        
        // since H is an upper Hessenberg matrix, we only need
        // to zero out the one non-zero subdiagonal

        // get transpose of Givens matrix
        vector<double> v(m+1);
        for (size_t t=0; t<v.size(); t++) v[t] = H[t][0];
        Matrix GT = ConstructGivens(v, 0, 1);
        // R = product of all the GTs with H (R = GTn*GTn-1*...GT1*H)
        vector<vector<double>> R = GT.MatMul(H);
        // Q = G1*G2*...*Gn -> QT = GTn*GTn-1*...*GT1
        Matrix QT = GT;
    
        // do remainder of loop
        for (size_t j=1; j<m; j++)
        {
            // get transpose of Givens matrix
            for (size_t t=0; t<v.size(); t++) v[t] = R[t][j];
            Matrix GT = ConstructGivens(v, j, j+1);

            // R = GTn*GTn-1*...GT1*H
            R = GT.MatMul(R);
            // Q = G1*G2*...*Gn -> QT = GTn*GTn-1*...*GT1
            // note: QT is a CSR Matrix because it's the product
            // of a bunch of CSR Matrices
            QT = GT.MatMul(QT);
        }

        //now have R * ym = Q^-1 * beta*e1 = Q^T * beta*e1
        // solve Q * z = beta*e1 -> compute z = Q^T * beta * e1
        // where e1 is the first basis vector of the Krylov subspace
        // i.e. e1 = (1, 0, ..., 0)
        // idk why i'm calling it z it just needed a name
        vector<double> z (m+1, 0.0);
        for (size_t t=0; t<m+1; t++) z[t] = beta*QT.GetValue(t,0);

        // now solve R * ym = z with backwards substitution
        // ym[i] = (z[i] - sum(j=i+1 -> m) of R[i,j] * ym[j]) / R[i,i]
        // start at the highest i and go down to zero
        // because need to know all ym[j]'s beneath a certain
        // ym[i] to calculate it
        // USE INT HERE SO IT DOESN'T CRAP ITSELF
        // WHEN IT TRIES SUBTRACTING 1 FROM i=0
        for (int i=m-1; i>=0; i--)
        {
            // sum over all components "beneath" current ym[i]
            double back_sum = 0.0;
            for (int j=i+1; j<static_cast<int>(m); j++) back_sum += R[i][j]*ym[j];
            // Check for a singular or nearly singular diagonal element
            if (abs(R[i][i]) < 1e-14)
            {
                cerr << "Error: Singular matrix encountered in GMRES least-squares solve." << endl;
                return {ym, beta};
            }
            // calculate ym[i]
            ym[i] = (z[i] - back_sum)/R[i][i];
        }
        
        // calculate residual while we're at it
        double res = 0.0;
        // vector<double> r(m+1, 0.0);
        // r[0] = beta; 
        // get residual vector r
        for (size_t i=0; i<m+1; i++)
        {
            // don't need to sum over whole row because 
            // we know H is 0 below the first subdiagonal
            // vvv this is because H isn't square
            // size_t jstart = max(i-1, size_t(0));
            // for (size_t j=jstart; j<m; j++) r[i] -= H[i][j]*ym[j];
            // add r[i]^2 to residual (squared)
            // res += r[i]*r[i];
            double ri = (i == 0) ? beta : 0.0;
            for (size_t j = 0; j < m; j++)
            {
                ri -= H[i][j] * ym[j];
            }
            res+= ri*ri;
        }
        // get final residual
        res = sqrt(res);

        return {ym, res};
    }

    /**
     * @brief Does one iteration of GMRES to solve Ax = b for x
     * 
     * i.e. one set of iterations for a Krylov space of size `m`
     * 
     * @param A: (Matrix) the matrix A representing out linear system
     * @param phi0: (vector<double>) an initial guess at the potential vector we're solving for
     * @param b: (vector<double>) the RHS vector
     * @param m: the size of the Krylov space for the current set of iterations
     * 
     * @returns (tuple<vector<double>, double>) the final potential for this iteration and the 
     *          residual of the least squares solution `ym` used to compute the potential
     */
    tuple<vector<double>, double> MeshSerial::GMRES(const vector<double>& phi0, const size_t m, const double tol)
    {
        // calculate initial residual
        double mesh_size = this->_nx * this->_ny * this->_nz;
        vector<double> r0(mesh_size, 0.0);
        vector<double> Ax = this->_stencil_laplacian.MatVec(phi0);
        for (size_t t=0; t<mesh_size; t++) r0[t] = this->_density[t] - Ax[t];
        // & 2-norm of residual (beta)
        double beta = 0.0;
        for (size_t t=0; t<mesh_size; t++) beta += r0[t]*r0[t];
        beta = sqrt(beta);
        // Check whether the initial guess already satisfies the system
        if (beta < tol)
        {
            return {phi0, beta};
        }
        // calculate first basis vector for Krylov subspace from first residual
        // store basis vectors in vector of vectors
        // NOTE: these vectors make up the COLUMNS of the Krylov subspace's basis matrix
        vector<vector<double>> V(m+1, vector<double>(mesh_size, 0.0));
        for (size_t t=0; t<V[0].size(); t++) V[0][t] = r0[t]/beta;

        // stores Hessenberg matrix elements
        // note: push_back saves on memory but is slower - hopefully this cuts down on time
        vector<vector<double>> H(m+1, vector<double>(m, 0.0));

        // Arnoldi iteration until m
        for (size_t j=0; j<m; j++)
        {
            // applying the preconditioner here: instead of A*v_j
            // have A * ((LU)^-1 * v_j)
            vector<double> zj = this->_ilu.Apply(V[j]);
            vector<double> wj = this->_stencil_laplacian.MatVec(zj);

            // 
            
            // construct orthonormal basis with modified Gram-Schmidt
            for (size_t i=0; i<=j; i++)
            {
                // dot product -> Hessenberg matrix element (i,j)
                for (size_t t=0; t<wj.size(); t++) H[i][j] += wj[t]*V[i][t];
                // update wj by subtracting hij*vi
                for (size_t t=0; t<wj.size(); t++) wj[t] -= H[i][j]*V[i][t];
            }
            
            // 2-norm of wj -> Hessenberg matrix element (j+1,j)
            for (size_t t=0; t<mesh_size; t++) 
            {
                H[j+1][j] += wj[t]*wj[t];
            }
            // Take the squart root to get the actual norm
            H[j+1][j] = sqrt(H[j+1][j]);

            // if the 2-norm of wj is within tol of zero, stop iterating here and get xj & residual
            if (H[j+1][j]<tol)
            {
                // Resize H to only have a size of (j+2)x(j+1)
                H.resize(j+2);
                for (vector<double>& h: H) h.resize(j+1);
                // solve least squares for ym that minimizes the residual
                // get residual too while we're at it
                tuple<vector<double>, double> restuple = LeastSquares(H, beta);
                vector<double> ym = get<vector<double>>(restuple);
                double res = get<double>(restuple);

                // get the resulting approximate solution phim
                // have to undo the preconditioner by adding (LU)^-1 * (V[:][t]*ym)
                vector<double> phim = phi0;
                vector<double> Vy(phim.size());
                // calculate V[:][t]*ym
                for (size_t t=0; t<phim.size(); t++)
                {
                    for (size_t n=0; n<j+1; n++) Vy[t] += V[n][t]*ym[n];
                }
                // apply (LU)^-1
                vector<double> phi_add = this->_ilu.Apply(Vy);
                // add to phi_m
                for (size_t t=0; t<phim.size(); t++)
                {
                    phim[t] += phi_add[t];
                }
                // return phim and residual
                return {phim, res};

            }
            // otherwise set the next basis vector of the Krylov subspace and continue iterating
            for (size_t t=0; t<V[j+1].size(); t++) V[j+1][t] = wj[t]/H[j+1][j];
        }

        // if we didn't end early:
        // solve least squares for ym that minimizes the residual
        // get residual too while we're at it
        tuple<vector<double>, double> restuple = LeastSquares(H, beta);
        vector<double> ym = get<vector<double>>(restuple);
        double res = get<double>(restuple);

        // get the resulting approximate solution phim
        // have to undo the preconditioner by adding (LU)^-1 * (V[:][t]*ym)
        vector<double> phim = phi0;
        vector<double> Vy(phim.size());
        // calculate V[:][t]*ym
        for (size_t t=0; t<phim.size(); t++)
        {
            for (size_t n=0; n<m; n++) Vy[t] += V[n][t]*ym[n];
        }
        // apply (LU)^-1
        vector<double> phi_add = this->_ilu.Apply(Vy);
        // add to phi_m
        for (size_t t=0; t<phim.size(); t++)
        {
            phim[t] += phi_add[t];
        }
        // return phim and residual
        return {phim, res};
    }


    /**
     * @brief Calculate the gravitational potential across the mesh
     * 
     * Calculate the gravitational potential at each mesh cell using
     * (restarted) GMRES iteration.
     * 
     * @param restart: (size_t) how many iterations of GMRES to allow before 
     *                 resetting the Krylov subspace
     * @param maxiter: (size_t) maximum number of total iterations of GMRES
     *                 to complete before aborting
     * @param tol: (double) tolerance for determining convergence (residual 
     *              must be less than `tol`)
     */
    void MeshSerial::CalculatePotential(const size_t restart, const size_t maxiter, const double tol)
    {
        // temporary vector to store potential
        // Use the previous timestep's potential as the initial guess
        vector<double> potential_temp = _potential; //(this->_nx*this->_ny*this->_nz, 0.0);
        // temporary variable to store current iteration's residual
        double res = -1.0; // set to -1 so easy to tell if not being updated properly
        // whether to stop loop
        bool converged = false; 
        // iterate at most until we hit maxiter
        // so keep track of global iterations
        size_t iter = 0;
        // Krylov dimension size - start at 2 because you can't have a 1x1 matrix lol
        size_t m = 2;
        // this was probably not the most efficient implementation ever...
        while ((iter < maxiter) && (!converged))
        {
            // do main GMRES loop until hit restart
            // then last set of iterations' result 
            // becomes initial guess for new one
            // size_t m = (restart < (maxiter - iter)) ? restart : (maxiter - iter);
            // cout << "GMRES iteration: " << iter << " (Krylov dimension = " << m << ")" << endl;
            // Run GMRES using the current potential as the initial guess
            tuple<vector<double>, double> temptuple = GMRES(potential_temp, m, tol);
            // Extract the updated potential and residual
            potential_temp = get<vector<double>>(temptuple);
            res = get<double>(temptuple);
            // cout << "phi[centerish] = " << potential_temp[potential_temp.size()/2] << endl;
            // cout << "residual = " << res << endl;
            // Check for convergence
            if (res < tol)
            {
                converged = true;
            }
            // Account for the Krylov dimension used
            iter += m-1;
            // update m based on restart: m +=1 if below restart, reset to 2 otherwise
            m = (m < restart) ? m+1 : 2;
        }

        // If we stopped because we hit the max number of iterations, 
        // tell the user GMRES failed to converge and stop the program.
        if (!converged)
        {
            cerr << "Error on timestep " << this->_step << ":\n" << endl;
            cerr << "MeshSerial::CalculatePotential:GMRES failed to converge within maximimum number of iterations (" << maxiter << ").\n" << endl;
            exit(1);
        }

        // otherwise, we must've converged!
        // save potential and residual
        this->_potential = potential_temp;
        this->_residual = res;
        // cout << "GMRES converged in " << iter-1 << " iterations!\n" << endl;
    }

    /**
     * @brief Calculate the density across the mesh
     * 
     * Calculates the density at each mesh cell based on particles contained in the mesh.
     * 
     * Currently a placeholder for the numerical implementation.
     */
    void MeshSerial::CalculateDensity()
    {
        // Reset density field
        fill(_density.begin(), _density.end(), 0.0);

        // Clear previously recorded off-mesh particle indices
        _offMeshParticles.clear();
        _particleContributions.clear();

        // Resize contribution storage to match the number of particles
        _particleContributions.resize(_particles.size());

        // Loop over all particles using their indices
        for (size_t p = 0; p < _particles.size(); ++p)
        {
            // Find the mesh points and CIC weights associated with particle
            _particleContributions[p] =
                _particles[p].MeshPointAssignment(
                    _dx, _dy, _dz, _nx, _ny, _nz
            );

            // Check whether the particle made it onto the mesh
            if (!_particles[p].IsInMesh())
            {
                _offMeshParticles.push_back(p);
                continue;
            }
            // Deposit particle mass onto neighboring mesh points
            for (const MeshContribution& contribution : _particleContributions[p])
            {
                const size_t i = contribution.i;
                const size_t j = contribution.j;
                const size_t k = contribution.k;

                // Convert 3D indices into a 1D index
                const size_t index = Calc1DIndex(i,j,k); 

                // Count how many dimensions are at a boundary
                size_t boundaryCount = 0;

                if (i == 0 || i == _nx - 1) ++boundaryCount;
                if (j == 0 || j == _ny - 1) ++boundaryCount;
                if (k == 0 || k == _nz - 1) ++boundaryCount;

                // Calculate effective volume associated with this point
                const double cellVolume =
                    (_dx * _dy * _dz) /
                    static_cast<double>(1 << boundaryCount);

                // Add particle density contribution
                _density[index] +=
                    4.0 * PI * G_GRAV *
                    _particles[p].getMass() * contribution.weight / cellVolume;
            }
        }
    }

    /**
     * @brief Initialize particles within the mesh
     * 
     * Initializes the particle positions and velocities.
     * 
     * Same as in the MeshParallel implementation for now
     */
    void MeshSerial::InitializeParticles(const int nParticles, const double radius, const double vel_disp_stddev, const double total_mass)
    {
        cout << "Initializing particles in serial mesh..." << endl;
        random_device rd;
        mt19937 gen(rd());
        uniform_real_distribution<double> uniform_dist(0.0, 1.0);
        normal_distribution<double> normal_dist(0, vel_disp_stddev);

        // mesh center
        vector<double> meshc = {((this->_nx - 1) * this->_dx)/2.0, ((this->_ny - 1) * this->_dy)/2.0, ((this->_nz - 1) * this->_dz)/2.0};

        for (int i = 0; i < nParticles; i++) {
            double r = radius * pow(uniform_dist(gen), 1.0/3.0);
            double theta = M_PI * uniform_dist(gen);
            double phi = 2.0 * M_PI * uniform_dist(gen);
            vector<double> pos = {meshc[0] + r * sin(theta) * cos(phi), meshc[1] + r * sin(theta) * sin(phi), meshc[2] + r * cos(theta)};
            
            vector<double> vel = {0.0+normal_dist(gen), 0.0+normal_dist(gen), 0.0+normal_dist(gen)};
            
            // originally hardcoded to 1.0, now variable
            _particles.emplace_back(total_mass/nParticles, pos, vel);
        }

        // save total mass
        this->_Mtot = total_mass;
    }

    void MeshSerial::InitializeParticlesUnif(const size_t N, const double M, const double R, const double Q, const unsigned seed)
    {
        cout << "Initializing particles in serial mesh..." << endl;
        mt19937_64 rng(seed);
        uniform_real_distribution<double> uniform(-1.0, 1.0);

        // uniform sphere: W = -3/5 G M^2 / R, K = 3/2 M sigma^2  ->  sigma^2 = Q G M / (5 R)
        const double sigma = sqrt(Q * G_GRAV * M / (5.0 * R));
        normal_distribution<double> gauss(0.0, sigma);

        _particles.reserve(N);
        const double m = M / static_cast<double>(N);
        vector<double> comPos = {0, 0, 0}, comVel = {0, 0, 0};

        while (_particles.size() < N)
        {
            // rejection-sample a point in the unit ball
            const double x = uniform(rng), y = uniform(rng), z = uniform(rng);
            if (x*x + y*y + z*z > 1.0) { continue; }
            const vector<double> pos = {R*x, R*y, R*z};
            const vector<double> vel = {gauss(rng), gauss(rng), gauss(rng)};
            for (size_t d = 0; d < 3; d++) { comPos[d] += pos[d] / N; comVel[d] += vel[d] / N; }
            _particles.emplace_back(m, pos, vel);
        }

        // shift to the center-of-mass frame so the halo stays centered in the box
        // also CoM frame to box center because otherwise it's not *actually* centered in the box
        // only need to modify position for that, not velocity
        // mesh center
        vector<double> meshc = {((this->_nx - 1) * this->_dx)/2.0, ((this->_ny - 1) * this->_dy)/2.0, ((this->_nz - 1) * this->_dz)/2.0};
        for (DMparticle& p : _particles)
        {
            const vector<double> x = p.getPos(), v = p.getVel();
            p.setPos(x[0] - comPos[0] - meshc[0], x[1] - comPos[1] - meshc[1], x[2] - comPos[2] - meshc[2]);
            p.setVel(v[0] - comVel[0], v[1] - comVel[1], v[2] - comVel[2]);
        }

        // save total mass
        this->_Mtot = M;
    }

    /**
     * @brief Calculates the flattened 1D index corresponding to a 
     * set of 3D indices within the mesh.
     * 
     * @param i: (size_t) the x index
     * @param j: (size_t) the y index
     * @param k: (size_t) the z index
     * 
     * @returns: (size_t) the flattened 1D index
     */
    size_t MeshSerial::Calc1DIndex(const size_t i, const size_t j, const size_t k)
    {
        assert(i < this->_nx);
        assert(j < this->_ny);
        assert(k < this->_nz);

        return i * (this->_ny * this->_nz) + j * this->_nz + k;
    }

    /**
     * @brief Calculates the 3D mesh indices (i, j, k) corresponding to
     * a flattened 1D index.
     * 
     * @param q: (size_t) the flattened 1D index
     * 
     * @returns: (vector<size_t>) a vector of the indices {i, j, k}
     */
    vector<size_t> MeshSerial::Calc3DIndex(const size_t q)
    {
        assert(q < this->_nx * this->_ny * this->_nz);

        // vector containing 3D indices (i, j, k)
        vector<size_t> idx_3d(3);
        // Recover the x index (i)
        idx_3d[0] = q / (this->_ny * this->_nz);
        // Recover the y index (j)
        idx_3d[1] = (q / this->_nz) % this->_ny;
        // Recover the z index (k)
        idx_3d[2] = q % this->_nz;
            return idx_3d;
    }
    
}