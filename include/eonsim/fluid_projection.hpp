#pragma once
/** @file Nodal weights for the standalone incompressible pressure corrections. */
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/fluid_element.hpp"
#include <array>
#include <cmath>
#include <exception>
#include <stdexcept>
#include <vector>

namespace eonsim::fluid_detail {
/** Collective on comm. Cells are owned once, parameters follow their original
 * indices. Assemble the consistent time mass on free velocity DOFs and
 * write 1 / integral(N_i rho/dt_eff) to each owned velocity component.
 * For RIPCS, predictor is interleaved with synchronized ghosts and rotation
 * receives the lumped projection of mu div(u*) in owned pressure order.
 * Pass nullptr for rotation to skip that field. The caller sets the pressure datum.
 */
template<class Cells>
void projection_weights(MPI_Comm comm,const AlgebraLayout& layout,const Cells& cells,
                        const std::vector<FluidParameters>& parameters,const std::vector<double>& predictor,
                        const std::vector<PetscInt>& bc,Mat mass,Vec inverse_mass,Vec rotation) {
    constexpr int width=FlowNode::components,dim=Space3::dimension;
    const PetscInt owned=layout.owned/width;
    // No rank may enter assembly or publish output while another rank failed
    // its local integration or received an invalid mass from remote cells.
    const auto local_stage=[&](auto work) {
        std::exception_ptr failure;
        try { work(); } catch(...) { failure=std::current_exception(); }
        const int flags=(rotation?1:2)|(failure?4:0);
        int global=0;
        EONSIM_PETSC(MPI_Allreduce(&flags,&global,1,MPI_INT,MPI_BOR,comm));
        if(failure)std::rethrow_exception(failure);
        if(global&4)throw std::runtime_error("Fluid projection weights failed on another rank");
        if(global==3)throw std::runtime_error("Inconsistent rotational correction across ranks");
    };
    // Use one full-layout assembly for mass, viscous divergence and volume.
    // Sum repeated local rows first so each ghost occurs only once in the stash.
    PetscOwner<Vec,VecDestroy> totals;
    EONSIM_PETSC(VecCreateMPI(comm,layout.owned,layout.global,totals.put()));
    std::vector<double> moments;
    local_stage([&] {
        PetscInt velocity_size=0,pressure_size=0;
        if(!inverse_mass)throw std::runtime_error("Missing fluid projection mass vector");
        EONSIM_PETSC(VecGetLocalSize(inverse_mass,&velocity_size));
        if(rotation)EONSIM_PETSC(VecGetLocalSize(rotation,&pressure_size));
        if(layout.owned%width||layout.local_to_global.size()<static_cast<std::size_t>(layout.owned)||
           layout.local_to_global.size()%width||velocity_size!=dim*owned||parameters.size()!=cells.size()||
           (rotation&&(pressure_size!=owned||predictor.size()!=layout.local_to_global.size())))
            throw std::runtime_error("Invalid fluid projection field layout");
        moments.resize(layout.local_to_global.size());
        cells.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
            using T=decltype(tag);
            const auto& p=parameters[e];
            if(!(p.dt>0&&p.density>0)||!std::isfinite(p.dt)||!std::isfinite(p.density)||
               (rotation&&(!(p.viscosity>0)||!std::isfinite(p.viscosity))))
                throw std::runtime_error("Invalid fluid projection material or effective time step");
            const double inertia=p.density/p.dt;
            std::array<double,T::nodes> volume{},divergence{};
            std::array<double,T::nodes*T::nodes> element{};
            for_each_volume_point<T>(geometry,[&](const auto& q) {
                double div=0.;
                if(rotation)for(int a=1;a<T::nodes;++a)for(int c=0;c<dim;++c)
                    div+=(predictor[FlowNode::dof(nodes[a],c)]-predictor[FlowNode::dof(nodes[0],c)])*q.gradient[a][c];
                for(int a=0;a<T::nodes;++a) {
                    const double weight=q.weight*q.value[a];
                    volume[a]+=weight;
                    for(int b=0;b<T::nodes;++b)element[a*T::nodes+b]+=inertia*weight*q.value[b];
                    if(rotation)divergence[a]+=weight*div;
                }
            });
            for(int c=0;c<dim;++c) {
                std::array<PetscInt,T::nodes> ids;
                for(int a=0;a<T::nodes;++a)
                    ids[a]=dim*(layout.local_to_global[FlowNode::dof(nodes[a])]/width)+c;
                EONSIM_PETSC(MatSetValues(mass,T::nodes,ids.data(),T::nodes,ids.data(),element.data(),ADD_VALUES));
            }
            for(int a=0;a<T::nodes;++a) {
                const auto i=FlowNode::dof(nodes[a]);
                moments[i]+=inertia*volume[a];
                if(rotation) {
                    moments[i+1]+=p.viscosity*divergence[a];
                    moments[i+2]+=volume[a];
                }
            }
        });
        if(!moments.empty())EONSIM_PETSC(VecSetValues(totals.get(),static_cast<PetscInt>(moments.size()),
                                                     layout.local_to_global.data(),moments.data(),ADD_VALUES));
    });
    EONSIM_PETSC(MatAssemblyBegin(mass,MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(mass,MAT_FINAL_ASSEMBLY));
    std::vector<PetscInt> fixed;
    for(auto id:bc)if(id%width<dim)fixed.push_back(dim*(id/width)+id%width);
    EONSIM_PETSC(MatZeroRowsColumns(mass,fixed.size(),fixed.data(),1.,nullptr,nullptr));
    EONSIM_PETSC(VecAssemblyBegin(totals.get()));
    EONSIM_PETSC(VecAssemblyEnd(totals.get()));
    local_stage([&] {
        if(layout.owned)EONSIM_PETSC(VecGetValues(totals.get(),layout.owned,layout.local_to_global.data(),moments.data()));
        for(PetscInt i=0;i<layout.owned;i+=width) {
            if(!(moments[i]>0.)||!std::isfinite(moments[i])||!std::isfinite(1./moments[i]))
                throw std::runtime_error("Invalid lumped fluid projection mass");
            moments[i]=1./moments[i];
            if(rotation) {
                if(!(moments[i+2]>0.)||!std::isfinite(moments[i+2])||!std::isfinite(moments[i+1]/moments[i+2]))
                    throw std::runtime_error("Invalid rotational pressure correction");
                moments[i+1]/=moments[i+2];
            }
        }
    });
    PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGetArrayWrite(inverse_mass,&values));
    for(PetscInt n=0;n<owned;++n)for(int c=0;c<dim;++c)values[dim*n+c]=moments[width*n];
    EONSIM_PETSC(VecRestoreArrayWrite(inverse_mass,&values));
    if(rotation) {
        EONSIM_PETSC(VecGetArrayWrite(rotation,&values));
        for(PetscInt n=0;n<owned;++n)values[n]=moments[width*n+1];
        EONSIM_PETSC(VecRestoreArrayWrite(rotation,&values));
    }
}
} // namespace eonsim::fluid_detail
