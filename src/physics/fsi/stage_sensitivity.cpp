#include "assembly.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/boundary_geometry.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::fsi_detail {
namespace {
using Stage=FsiStepAssembly<true>;
using Layout=Stage::Layout;
void require_layout(MPI_Comm comm,const AlgebraLayout& layout,Vec v){
    collective::local_stage(comm,"stage vector layout",[&]{
        if(!v)throw std::invalid_argument("null stage vector");
        PetscInt size=0,begin=0,end=0;int relation=MPI_UNEQUAL;
        EONSIM_PETSC(VecGetSize(v,&size));EONSIM_PETSC(VecGetOwnershipRange(v,&begin,&end));
        collective::check(comm,MPI_Comm_compare(comm,PetscObjectComm((PetscObject)v),&relation));
        if(size!=layout.global||begin!=layout.begin||end-begin!=layout.owned||
           (relation!=MPI_IDENT&&relation!=MPI_CONGRUENT))throw std::invalid_argument("stage vector layout mismatch");
    });
}
void require_parameters(MPI_Comm comm,const FsiStageParameters& p){
    const double values[]{p.young,p.solid_density,p.applied_pressure};
    collective::local_stage(comm,"stage parameter validation",[&]{
        if(!(p.young>0&&p.solid_density>0)||!std::isfinite(p.young)||!std::isfinite(p.solid_density)||!std::isfinite(p.applied_pressure))
            throw std::invalid_argument("invalid frozen stage parameters");
    });
    double low[3],high[3];collective::check(comm,MPI_Allreduce(values,low,3,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(values,high,3,MPI_DOUBLE,MPI_MAX,comm));
    for(int i=0;i<3;++i)if(low[i]!=high[i])throw std::invalid_argument("stage parameter disagreement across ranks");
}
void assemble(Vec v){EONSIM_PETSC(VecAssemblyBegin(v));EONSIM_PETSC(VecAssemblyEnd(v));}
template<class Work> void local_insert(MPI_Comm comm,const char* label,Work work){
    collective::local_stage(comm,label,work);
}
// Analytic partials of the SAME frozen local equations: only terms scaled by
// Young's modulus enter its derivative at fixed dimensional coefficients.
// inertia is linear in density; traction is linear in evaluated pressure.
void columns(const Stage& a,std::size_t e,const std::vector<double>& full,
        FsiCellComponents active,std::array<std::vector<double>,3>& c){
    for(auto& v:c)v.assign(active.dofs(),0.);
    const auto& nodes=a.mesh.cells[e].nodes;
    if(a.fluid_cell[e]){
        const auto& data=a.data[e];auto current=data.reference;
        for(int i=0;i<4;++i)for(int k=0;k<3;++k)current[i][k]+=full[Layout::dof(nodes[i],Layout::mesh_offset+k)];
        for(const auto& face:data.inlet_faces){
            int opposite=0;while(opposite==face[0]||opposite==face[1]||opposite==face[2])++opposite;
            Tri3Topology::Nodal<Point> xyz{{current[face[0]],current[face[1]],current[face[2]]}};
            const auto surface=triangle_geometry(xyz,current[opposite]);
            for(int i:face)for(int k=0;k<3;++k)c[2][active.index(i,k)]+=surface.area*surface.normal[k]/3.;
        }
    }
    if(a.solid_cell[e]){
        Tet4Vector::State<double> vs{},dn{},vn{};
        for(int i=0;i<4;++i)for(int k=0;k<3;++k){
            auto j=Tet4Vector::dof(i,k),node=nodes[i];
            vs[j]=full[Layout::dof(node,Layout::structure_offset+k)];
            dn[j]=a.reference_d[Tet4Vector::dof(node,k)];
            vn[j]=a.reference_physical[Layout::dof(node,Layout::structure_offset+k)];
        }
        const auto ref=a.gradient_reference(e,vs,dn);
        auto displacement=vs;
        for(std::size_t i=0;i<displacement.size();++i)displacement[i]=ref[i]+a.mesh_dt*vs[i];
        const auto& g=a.solid_geometry[e];
        const auto young=solid_young_derivative(g,a.cell_poisson(e),a.cell_law(e),a.f.solid_coefficients,displacement);
        for(int i=0;i<4;++i)for(int k=0;k<3;++k){
            const int row=active.index(i,Layout::structure_offset+k);
            c[0][row]=young[Tet4Vector::dof(i,k)];
            if(a.group_at(e)&&a.group_at(e)->density)continue;
            for(int j=0;j<4;++j)c[1][row]+=g.volume*Tet4Topology::mass_weight(i,j)*
                (vs[Tet4Vector::dof(j,k)]-vn[Tet4Vector::dof(j,k)])/a.solid_dt;
        }
    }
}
void evaluate_frozen(MPI_Comm comm,const Stage& a,const std::vector<double>& x,
        const FsiStageParameters& p,Vec residual,Mat tangent,const std::array<Vec,3>* derivatives,bool reduced_pc_only=false){
    const auto& layout=a.reduced.algebra;require_parameters(comm,p);
    EONSIM_PETSC(VecSet(residual,0.));
    if(derivatives)for(auto v:*derivatives)EONSIM_PETSC(VecSet(v,0.));
    std::vector<double> full,r,j;std::array<std::vector<double>,3> c;
    local_insert(comm,"exact frozen stage assembly",[&]{
        full=a.expand(x);
        for(std::size_t e=0;e<a.mesh.cells.size();++e){
            const auto active=a.assembly_plan.cells[e].active;const int nd=active.dofs();
            a.local_residual(e,full,tangent!=nullptr,active,r,j,a.workspace.unmeasured,true,&p);
            if(derivatives)columns(a,e,full,active,c);
            auto slot=[&](int i){return a.reduced.slot(Layout::dof(a.mesh.cells[e].nodes[i/active.count],
                active.first+i%active.count),a.mesh_dt);};
            for(int row=0;row<nd;++row)slot(row).test([&](PetscInt id,double w){
                if(r[row]!=0)EONSIM_PETSC(VecSetValue(residual,id,w*r[row],ADD_VALUES));
                if(derivatives)for(int k=0;k<3;++k)if(c[k][row]!=0&&(k!=0||(!a.owned_young&&(a.young_group.empty()||a.young_group[e]<0))))
                    EONSIM_PETSC(VecSetValue((*derivatives)[k],id,w*c[k][row],ADD_VALUES));
                if(tangent)for(int col=0;col<nd;++col)if(j[nd*row+col]!=0&&(!reduced_pc_only||
                    fsi_cell_coupling(active.first+row%active.count,active.first+col%active.count,true,a.f.mesh_elasticity_poisson.has_value())))
                    slot(col).trial([&](PetscInt index,double weight){
                        EONSIM_PETSC(MatSetValue(tangent,id,index,w*j[nd*row+col]*weight,ADD_VALUES));
                    });
            });
        }
        // The stage pressure unknowns of RCR ports are part of J. Their own
        // R/C coefficients and accepted capacitor history are held fixed here.
        for(std::size_t i=0;i<a.reduced.outlets.size();++i){
            const auto& port=a.reduced.outlets[i];const double pressure=x.at(port.local);
            const bool owns=a.mesh.rank==a.mesh.ranks-1;
            outlet_residual_entries(a.reduced,port,&full,pressure,owns?a.outlet_stages[i].flow(pressure):0.,
                [&](PetscInt row,double value){if(value!=0)EONSIM_PETSC(VecSetValue(residual,row,value,ADD_VALUES));});
            if(tangent)outlet_jacobian_entries(a.reduced,port,&full,a.mesh_dt,pressure,1/a.outlet_stages[i].total_impedance,owns,
                [&](PetscInt row,PetscInt col,double value){if(value!=0)EONSIM_PETSC(MatSetValue(tangent,row,col,value,ADD_VALUES));});
        }
    });
    assemble(residual);
    if(derivatives)for(auto v:*derivatives)assemble(v);
    if(tangent){EONSIM_PETSC(MatAssemblyBegin(tangent,MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(tangent,MAT_FINAL_ASSEMBLY));}
}
}
namespace {
struct StateAction {
    MPI_Comm comm;
    const Stage& a;
    const std::vector<double>& x;
    std::vector<double> full,local;
    PetscOwner<Vec,VecDestroy> ghost;
    PetscOwner<Mat,MatDestroy> shell;
    StateAction(MPI_Comm c,const Stage& stage,const std::vector<double>& state):comm(c),a(stage),x(state){
        const auto& l=a.reduced.algebra;
        collective::local_stage(comm,"FSI state action workspace",[&]{full=a.expand(x);local.resize(x.size());});
        const PetscInt count=static_cast<PetscInt>(x.size())-l.owned;
        EONSIM_PETSC(VecCreateGhost(comm,l.owned,l.global,count,count?l.local_to_global.data()+l.owned:nullptr,ghost.put()));
        EONSIM_PETSC(MatCreateShell(comm,l.owned,l.owned,l.global,l.global,this,shell.put()));
        EONSIM_PETSC(MatShellSetOperation(shell.get(),MATOP_MULT,(void(*)(void))forward));
        EONSIM_PETSC(MatShellSetOperation(shell.get(),MATOP_MULT_TRANSPOSE,(void(*)(void))transpose));
    }
    static PetscErrorCode apply(Mat matrix,Vec input,Vec output,bool trans){
        PetscFunctionBeginUser;
        void* raw=nullptr;PetscCall(MatShellGetContext(matrix,&raw));
        auto& self=*static_cast<StateAction*>(raw);
        try{self.action(input,output,trans);}
        catch(const std::exception& e){SETERRQ(self.comm,PETSC_ERR_LIB,"%s",e.what());}
        catch(...){SETERRQ(self.comm,PETSC_ERR_LIB,"FSI state action failed");}
        PetscFunctionReturn(0);
    }
    static PetscErrorCode forward(Mat m,Vec x,Vec y){return apply(m,x,y,false);}
    static PetscErrorCode transpose(Mat m,Vec x,Vec y){return apply(m,x,y,true);}
    void action(Vec input,Vec output,bool trans){
        const auto& l=a.reduced.algebra;
        require_layout(comm,l,input);require_layout(comm,l,output);
        collective::local_stage(comm,"FSI shell alias",[&]{if(input==output)throw std::invalid_argument("FSI shell input/output alias");});
        EONSIM_PETSC(VecCopy(input,ghost.get()));EONSIM_PETSC(VecGhostUpdateBegin(ghost.get(),INSERT_VALUES,SCATTER_FORWARD));EONSIM_PETSC(VecGhostUpdateEnd(ghost.get(),INSERT_VALUES,SCATTER_FORWARD));
        Vec v=nullptr;const PetscScalar* read=nullptr;
        EONSIM_PETSC(VecGhostGetLocalForm(ghost.get(),&v));EONSIM_PETSC(VecGetArrayRead(v,&read));std::copy_n(read,local.size(),local.data());EONSIM_PETSC(VecRestoreArrayRead(v,&read));EONSIM_PETSC(VecGhostRestoreLocalForm(ghost.get(),&v));
        EONSIM_PETSC(VecSet(output,0));
        auto entry=[&](PetscInt row,PetscInt col,double value){
            if(value==0)return;
            const auto from=trans?row:col,to=trans?col:row;
            EONSIM_PETSC(VecSetValue(output,to,value*local.at(fsi_local_index(l,from)),ADD_VALUES));
        };
        collective::local_stage(comm,"FSI on-demand element transpose",[&]{
            std::vector<double> r,j;
            for(std::size_t e=0;e<a.mesh.cells.size();++e){
                const auto active=a.assembly_plan.cells[e].active;const int nd=active.dofs();
                a.local_residual(e,full,true,active,r,j,a.workspace.unmeasured,true);
                auto slot=[&](int i){return a.reduced.slot(Layout::dof(a.mesh.cells[e].nodes[i/active.count],
                        active.first+i%active.count),a.mesh_dt);};
                // Contract on the cell, then scatter. No global J access and
                // no persistent element matrices. Distinct test/trial maps
                // are essential for the ALE interface row elimination.
                std::vector<double> z(nd),y(nd);
                for(int i=0;i<nd;++i){
                    auto gather=[&](PetscInt id,double w){z[i]+=w*local.at(fsi_local_index(l,id));};
                    if(trans)slot(i).test(gather);else slot(i).trial(gather);
                }
                for(int i=0;i<nd;++i)for(int k=0;k<nd;++k)y[i]+=(trans?j[nd*k+i]:j[nd*i+k])*z[k];
                for(int i=0;i<nd;++i){
                    auto scatter=[&](PetscInt id,double w){if(y[i]!=0)EONSIM_PETSC(VecSetValue(output,id,w*y[i],ADD_VALUES));};
                    if(trans)slot(i).trial(scatter);else slot(i).test(scatter);
                }
            }
            for(std::size_t i=0;i<a.reduced.outlets.size();++i){
                const auto& port=a.reduced.outlets[i];outlet_jacobian_entries(a.reduced,port,&full,a.mesh_dt,
                    x.at(port.local),1/a.outlet_stages[i].total_impedance,a.mesh.rank==a.mesh.ranks-1,entry);
            }
        });
        assemble(output);
    }
};
}
void observe_stage_linearization(MPI_Comm comm,const Stage& a,const std::vector<double>& x,
        int step,int attempt,double evaluation_time,double dt,double pressure,const FsiStageObserver& observer,
        const FsiHistoryInputs* history){
    const auto& layout=a.reduced.algebra;
    collective::local_stage(comm,"stage state size",[&]{if(x.size()!=layout.local_to_global.size())throw std::logic_error("stage local layout mismatch");});
    PetscOwner<Vec,VecDestroy> state,residual,ghost;
    std::array<PetscOwner<Vec,VecDestroy>,3> owned_columns;
    std::array<Vec,3> columns{};
    PetscOwner<Mat,MatDestroy> tangent;
    EONSIM_PETSC(VecCreateMPI(comm,layout.owned,layout.global,state.put()));
    EONSIM_PETSC(VecDuplicate(state.get(),residual.put()));
    for(int i=0;i<3;++i){EONSIM_PETSC(VecDuplicate(state.get(),owned_columns[i].put()));columns[i]=owned_columns[i].get();}
    PetscScalar* values=nullptr;EONSIM_PETSC(VecGetArray(state.get(),&values));std::copy_n(x.data(),layout.owned,values);EONSIM_PETSC(VecRestoreArray(state.get(),&values));
    const auto local_nz=std::min<PetscInt>(64,layout.owned),remote_nz=std::min<PetscInt>(64,layout.global-layout.owned);
    EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,
        local_nz,nullptr,remote_nz,nullptr,tangent.put()));
    EONSIM_PETSC(MatSetOption(tangent.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
    EONSIM_PETSC(MatSetOption(tangent.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_TRUE));
    const FsiStageParameters p{a.f.young,a.f.solid_density,pressure};
    const bool local_actions=history&&history->local_actions;
    evaluate_frozen(comm,a,x,p,residual.get(),tangent.get(),&columns,local_actions);
    const PetscInt count=static_cast<PetscInt>(layout.local_to_global.size())-layout.owned;
    EONSIM_PETSC(VecCreateGhost(comm,layout.owned,layout.global,count,count?layout.local_to_global.data()+layout.owned:nullptr,ghost.put()));
    std::vector<double> trial;
    collective::local_stage(comm,"stage evaluator scratch",[&]{trial.resize(x.size());});
    const auto eval=[&](Vec q,const FsiStageParameters& pp,Vec result){
        require_layout(comm,layout,q);require_layout(comm,layout,result);
        collective::local_stage(comm,"stage evaluator alias",[&]{
            if(q==result||result==state.get()||result==residual.get()||
               std::find(columns.begin(),columns.end(),result)!=columns.end())
                throw std::invalid_argument("stage evaluator requires caller-owned output");
        });
        EONSIM_PETSC(VecCopy(q,ghost.get()));
        EONSIM_PETSC(VecGhostUpdateBegin(ghost.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecGhostUpdateEnd(ghost.get(),INSERT_VALUES,SCATTER_FORWARD));
        Vec local=nullptr;const PetscScalar* read=nullptr;
        EONSIM_PETSC(VecGhostGetLocalForm(ghost.get(),&local));EONSIM_PETSC(VecGetArrayRead(local,&read));
        std::copy_n(read,trial.size(),trial.data());
        EONSIM_PETSC(VecRestoreArrayRead(local,&read));EONSIM_PETSC(VecGhostRestoreLocalForm(ghost.get(),&local));
        evaluate_frozen(comm,a,trial,pp,result,nullptr,nullptr);
    };
    // The caller's observer is collective. Never invoke an observer on a
    // rejected step; never let a StepRejected from it enter the retry scope.
    StateAction action(comm,a,x);
    FsiStageLinearizationView view{step,attempt,evaluation_time,dt,p,layout,state.get(),residual.get(),local_actions?nullptr:tangent.get(),columns,eval,action.shell.get(),nullptr,tangent.get()};
    if(history)observe_history_linearization(comm,a,x,*history,view,observer);
    else observer(view);
}
}
