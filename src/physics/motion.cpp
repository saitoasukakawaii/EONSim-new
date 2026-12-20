#include "eonsim/motion.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/volume_fe.hpp"
#include "../core/collective_stage.hpp"
#include <cmath>
#include <stdexcept>
namespace eonsim {
namespace {
void validate(const RigidParameters& p,double dt) {
    if(!(p.mass>0 && p.damping>=0 && p.stiffness>=0 && dt>0) ||
       !std::isfinite(p.mass+p.damping+p.stiffness+dt)) throw std::runtime_error("Invalid rigid parameters");
}

// Reference-domain harmonic extension. Copy the scalar form to the three
// diagonal component blocks, preserving the full mapped gradients on each cell.
template<class T>
auto extension_stiffness(const VolumeGeometry<T>& geometry) {
    using V=NodalLayout<T,Space3::dimension>;
    std::array<std::array<double,T::nodes>,T::nodes> scalar{};
    for_each_gradient_point<T>(geometry,[&](const auto& q) {
        for(int a=0;a<T::nodes;++a) for(int b=a;b<T::nodes;++b)
            scalar[a][b]+=q.weight*volume_dot(q.gradient[a],q.gradient[b]);
    });
    typename V::template Matrix<double> stiffness{};
    for(int a=0;a<T::nodes;++a) for(int b=a;b<T::nodes;++b) {
        const double k=scalar[a][b];
        if(!std::isfinite(k)) throw std::runtime_error("Nonfinite mesh extension matrix");
        for(int c=0;c<Space3::dimension;++c) {
            const auto i=V::dof(a,c),j=V::dof(b,c);
            stiffness[V::matrix(i,j)]=stiffness[V::matrix(j,i)]=k;
        }
    }
    return stiffness;
}
}
double rigid_residual(const RigidParameters& p,const RigidState& old,double dt,double v,double force,double displacement_dt) {
    validate(p,dt);
    if(displacement_dt<0||!std::isfinite(displacement_dt)) throw std::runtime_error("Invalid rigid displacement coefficient");
    const double chain=displacement_dt>0?displacement_dt:dt;
    return p.mass*(v-old.velocity)/dt+p.damping*v+p.stiffness*(old.position+chain*v)-force;
}
RigidState rigid_step(const RigidParameters& p,const RigidState& old,double dt,double force) {
    validate(p,dt);
    const double v=(force+p.mass*old.velocity/dt-p.stiffness*old.position)/(p.mass/dt+p.damping+dt*p.stiffness);
    const double position=old.position+dt*v;
    if(!std::isfinite(v)||!std::isfinite(position)) throw std::runtime_error("Nonfinite rigid state");
    return {position,v};
}
std::vector<double> extend_mesh(MPI_Comm comm,const MeshPartition& mesh,
    const std::vector<PetscInt>& dofs,const std::vector<double>& prescribed,const SolverConfig& solver,PetscInt* iterations)
{
    const auto layout=make_field_layout(mesh,Space3::dimension,{{"mesh",{0,1,2}}});
    LinearSystem system(comm,layout);
    collective::local_stage(comm,"ALE reference mesh assembly",[&] {
        MechanicsCells<> cells;
        cells.prepare(mesh);
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& geometry) {
            using T=decltype(tag);
            using V=NodalLayout<T,Space3::dimension>;
            typename V::template State<PetscInt> ids;
            typename V::template State<double> load{};
            for(int a=0;a<T::nodes;++a) for(int c=0;c<V::components;++c)
                ids[V::dof(a,c)]=layout.local_to_global[V::dof(std::size_t(nodes[a]),c)];
            const auto k=extension_stiffness<T>(geometry);
            system.add(V::dofs,ids.data(),k.data(),load.data());
        });
    });
    system.constrain(dofs,prescribed);
    auto solved=system.solve(solver,false);
    if(iterations) *iterations=solved.iterations;
    return std::move(solved.values);
}
}
