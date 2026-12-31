#pragma once
#include "eonsim/vem3d.hpp"
#include "eonsim/vem3d_contact.hpp"

namespace eonsim::vem3d {

// One history per slave, owned by the rank that also owns its equations.
// Candidate connectivity and PETSc indices do not change during a solve.
class Interface {
public:
    Interface(MPI_Comm comm,const Problem& problem);
    // In a mixed layout only the residual/Jv destination changes. Coordinates,
    // history and the accepted contact field keep displacement-only indexing.
    void set_equations(std::vector<PetscInt> ids);
    void seed(Mat matrix);
    void assemble(const std::vector<double>& current,const std::vector<double>& previous,
                  Vec residual,Mat jacobian,double du,Vec diagonal=nullptr);
    // Frozen state, branch and committed history. The caller synchronizes
    // state and direction, then reduces all local contributions in out.
    void apply_tangent(const std::vector<double>& current,const std::vector<double>& previous,
                       const std::vector<double>& direction,Vec out,double du);
    // Collective, only at initialization and after nonlinear acceptance.
    void accept(Step& state,const std::vector<double>& previous);
private:
    struct Point {
        int slave;
        const std::vector<Face>* masters;
        History history{};
        const Face* previous_face=nullptr;
    };
    using Coordinates=std::array<Vec3,4>;
    struct ProjectionHit {
        Hit hit;
        const Face* face=nullptr;
        std::size_t edge=0;
    };
    ProjectionHit search(const Point& point,const std::vector<double>& u,
                         const std::vector<double>& old,bool tangent) const;
    MPI_Comm comm_;
    const Problem& p_;
    Law law_;
    std::vector<Point> points_;
    PetscOwner<Vec,VecDestroy> forces_;
    std::vector<PetscInt> dofs_,equations_;
    std::vector<double> matrix_,rhs_;
    bool seeded_=false;
    void contribute(const std::vector<double>& current,const std::vector<double>& previous,
                    Vec out,double du,Mat jacobian,Vec diagonal,const std::vector<double>* direction);
    void sync(std::vector<double>& force);
};
} // namespace eonsim::vem3d
