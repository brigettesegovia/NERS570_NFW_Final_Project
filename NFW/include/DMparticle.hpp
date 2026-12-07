#ifndef __NBody_DMparticle__
#define __NBody_DMparticle__

#include <stddef.h>
#include <vector>

using namespace std;

namespace NBody
{
    // Stores a particle's contribution to a mesh point.
    struct MeshContribution
    {
        size_t i, j, k;  // 3D mesh indices
        double weight;   // CIC interpolation weight
    };

    class DMparticle
    {
        private:
            // everything zeroed out by default!
            double _mass = 0;                // particle mass
            vector<double> _pos = {0, 0, 0}; // 3D particle position
            vector<double> _vel = {0, 0, 0}; // 3D particle velocity
            vector<double> _acc = {0, 0, 0}; // 3D particle acceleration
            // other attributes?
            bool _inMesh = false;
        
        public:
            // constructors
            DMparticle(const double mass); // give it mass only
            DMparticle(const double mass, const vector<double> pos, const vector<double> vel); // give it mass, position, & velocity
            // copy and move constructors
            DMparticle(const DMparticle& other) = default;                 // copy
            DMparticle& operator=(const DMparticle& other) = default;      // copy assignment
            DMparticle(DMparticle&& other) noexcept = default;             // move
            DMparticle& operator=(DMparticle&& other) noexcept = default;  // move assginment

            // destructor
            ~DMparticle() = default;

            // getters - defined fully in header because they're simple
            [[nodiscard]] double         getMass() const noexcept { return _mass; }
            [[nodiscard]] vector<double> getPos()  const noexcept { return _pos; }
            [[nodiscard]] vector<double> getVel()  const noexcept { return _vel; }
            [[nodiscard]] vector<double> getAcc()  const noexcept { return _acc; }
            [[nodiscard]] bool           IsInMesh() const noexcept { return _inMesh; }

            // setters
            // void setMass(const double mass);
            // can set position/velocity/acceleration either with a vector or three separate values
            void setPos(const vector<double> pos);
            void setPos(const double pos_x, const double pos_y, const double pos_z);
            void setVel(const vector<double> vel);
            void setVel(const double vel_x, const double vel_y, const double vel_z);
            void setAcc(const vector<double> acc);
            void setAcc(const double acc_x, const double acc_y, const double acc_z);

            // Calculate mesh points and CIC interpolation weights
            vector<MeshContribution> MeshPointAssignment(
                const double dx,
                const double dy,
                const double dz,
                const size_t nx,
                const size_t ny,
                const size_t nz
            );
            
            // other methods?
    };
}

#endif