#ifndef __NBody_MeshSerial__
#define __NBody_MeshSerial__

#include <stddef.h>

#include "Mesh.hpp"
#include "Matrix.hpp"
#include "DMparticle.hpp"
#include "ILU.hpp"
#include <iostream>

using namespace std;

namespace NBody
{
    class MeshSerial : public Mesh
    {
        private:
            // mesh attributes
            vector<double> _potential;
            vector<double> _density; 
            // for GMRES - 7 point stencil matrix 
            // with 0 boundary conditions for Laplacian
            Matrix _stencil_laplacian{1,1};
            // for particle dynamics - 5 point stencil matrices
            // for getting first partial derivative in each direction
            // and thus constructing gradient
            Matrix _stencil_grad_x{1,1};
            Matrix _stencil_grad_y{1,1};
            Matrix _stencil_grad_z{1,1};
            // residual of final potential, both approximated by GMRES
            double _residual = 0.0; 
            // attributes for use in leapfrog integration
            // current time
            double _time = 0.0;
            // current timestep
            size_t _step = 0;
            // current total gravitational potential energy
            double _Wtot = 0.0;
            // current total kinetic energy
            double _Ktot = 0.0;
            // total particle mass
            double _Mtot = 0.0;
            // total energy at start of run
            double _Etot_0 = 0.0; 
    
            // ILU preconditioner
            ILU _ilu;

            // Stores indices of partciles that are outside the mesh
            vector<size_t> _offMeshParticles;

            // Stores CIC mesh contributions for each particle
            vector<vector<MeshContribution>> _particleContributions;

            // method to construct the stencil matrices
            void _ConstructStencils();

        public:
            // Constructors
            MeshSerial(size_t nx, size_t ny, size_t nz, double dx, double dy, double dz);

            // Copy and move constructors
            MeshSerial(const MeshSerial& other) = default;
            MeshSerial& operator=(const MeshSerial& other) = default;
            MeshSerial(MeshSerial&& other) noexcept = default;
            MeshSerial& operator=(MeshSerial&& other) noexcept = default;

            // Destructor
            ~MeshSerial() override = default;

            // Getters
            [[nodiscard]] const vector<double>& getPotential() const noexcept { return _potential; }
            [[nodiscard]] const vector<double>& getDensity() const noexcept { return _density; }
            
            // Returns indices of particles outside the mesh
            const vector<size_t>& GetOffMeshParticles() const { return _offMeshParticles; }

            // Returns CIC contributions 
            const vector<vector<MeshContribution>>& GetParticleContributions() const { return _particleContributions; }

            // Methods

            void                          CalculatePotential(const size_t restart, const size_t maxiter, const double tol);
            void                          CalculateDensity();
            void                          UpdateParticlePositions(const double dt);
            void                          UpdateParticleVelocities(const double dt);
            void                          InitializeParticles(const int nParticles = 100000, const double radius = 10, const double vel_disp_stddev = 0.05, const double total_mass = 1.0);
            void                          InitializeParticlesUnif(const size_t N, const double M, const double R, const double Q, const unsigned seed);
            size_t                        Calc1DIndex(const size_t i, const size_t j, const size_t k);
            vector<size_t>                Calc3DIndex(const size_t q);
            // GMRES methods
            tuple<vector<double>, double> GMRES(const vector<double>& x0, const size_t m, const double tol);
            tuple<vector<double>, double> LeastSquares(const vector<vector<double>>& H, const double beta);
            NBody::Matrix                 ConstructGivens(const vector<double>& v, const size_t i, const size_t k);
            // Leapfrog integration methods
            void                          LeapfrogStep(const double dt, size_t restart, size_t maxiter_pot, double tol);
            void                          LeapfrogIntegrate(const double dt, const double tmax, const size_t ndt_save, const size_t ndt_track, 
                                                            const size_t restart, const size_t maxiter_pot, const double tol, 
                                                            const string& snap_prefix="NFWsim_serial", ostream& out=cout);
            void                          UpdateTotalKineticEnergy();
            void                          UpdateParticleAccelerations();
            double                        CalcTotalAngularMomentum();
            void                          SaveSnapshot(const string& snap_prefix, const size_t snap_count);
            void                          TrackProgress(ostream& out, const size_t res_prec);
            double                        PointMassPotential(const size_t p_idx, double* mtot_mesh, vector<double>* com_mesh);

            // Getters for stencil test and should not impact simulation
            const Matrix& GetLaplacianStencil() const noexcept { return _stencil_laplacian;}
            const Matrix& GetGradientXStencil() const noexcept { return _stencil_grad_x;}
            const Matrix& GetGradientYStencil() const noexcept { return _stencil_grad_y;}
            const Matrix& GetGradientZStencil() const noexcept { return _stencil_grad_z;}
    };
}

#endif