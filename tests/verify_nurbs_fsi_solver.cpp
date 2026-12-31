/** Two conforming patch pairs, on one rank or split across their common face.
 * Manufacture a nonzero discrete solution, then solve from rest with MatShell.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>
using namespace eonsim;
using namespace eonsim::iga;

namespace {
void require(bool ok,const char* what) { if(!ok) throw std::runtime_error(what); }
void option(const char* key,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,value)); }

// Each x slice contains 2x3 fluid controls, 2x2 ALE controls and
// 2 non-interface solid controls. Global x slices are left, shared, right.
constexpr PetscInt width=24+12+6;
Patch volume(int side,bool solid) {
    Patch p;
    p.degree={1,1,solid?1:2};
    for(int j=0;j<3;++j) {
        p.knots[j].assign(p.degree[j]+1,0.);
        p.knots[j].insert(p.knots[j].end(),p.degree[j]+1,1.);
    }
    for(int w=0;w<=p.degree[2];++w) for(int v=0;v<2;++v) for(int u=0;u<2;++u) {
        p.control.push_back({double(side+u),double(v),solid?1.+.4*w:.5*w});
        p.weights.push_back(!solid&&w==1?1.1:1.);
    }
    return p;
}
LocalFsiPatch make_pair_patch(int side,int rank) {
    LocalFsiPatch pair{FsiPatch(volume(side,false),volume(side,true)),{}};
    // Rank 1 has its right slice first, then the shared slice as ghosts.
    for(int field=0;field<3;++field) {
        const int count=field==0?6:field==1?4:2;
        const int start=field==0?0:field==1?24:36;
        const int components=field==0?4:3;
        for(int j=0;j<count;++j) for(int u=0;u<2;++u) {
            const int slice=rank==0?side+u:2-(side+u);
            for(int i=0;i<components;++i) pair.local.push_back(slice*width+start+components*j+i);
        }
    }
    return pair;
}
const char* field_of(PetscInt row) {
    const auto i=row%width;
    if(i>=36) return "solid";
    if(i>=24) return "mesh";
    if(i%4==3) return "pressure";
    return i<16?"fluid":"solid";
}
double target(PetscInt row) {
    const auto i=row%width;
    const double scale=(i>=24&&i<36)?.001:(i<24&&i%4==3)?.04:.012;
    return scale*std::sin(.43*(row+1));
}

void verify(MPI_Comm comm) {
    int rank=0,ranks=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&ranks);
    require(ranks==1||ranks==2,"Use 1 or 2 ranks");
    AlgebraLayout layout;
    layout.global=3*width;
    layout.owned=ranks==1?3*width:rank==0?2*width:width;
    layout.begin=rank==0?0:2*width;
    std::vector<PetscInt> constraints;
    std::vector<double> prescribed;
    for(PetscInt row=layout.begin;row<layout.begin+layout.owned;++row) {
        layout.local_to_global.push_back(row);
        layout.fields[field_of(row)].push_back(row);
        const auto i=row%width;
        // Inhomogeneous bottom velocity and mesh data, plus one pressure row.
        if((i<8&&i%4!=3)||(i>=24&&i<30)||row==3) {
            constraints.push_back(row);
            prescribed.push_back(target(row));
        }
    }
    if(rank==1) for(PetscInt i=0;i<width;++i) layout.local_to_global.push_back(width+i);

    FsiParameters parameters;
    std::vector<LocalFsiPatch> pairs;
    std::vector<FsiHistory> accepted;
    std::vector<double> load(layout.local_to_global.size());
    for(int side=rank;side<2;side+=ranks) {
        pairs.push_back(make_pair_patch(side,rank));
        const auto& pair=pairs.back();
        accepted.push_back(pair.patch.rest());
        std::vector<double> exact;
        for(const auto slot:pair.local) exact.push_back(target(layout.local_to_global.at(slot)));
        const auto r=pair.patch.residual(parameters,accepted.back(),exact);
        for(std::size_t i=0;i<r.size();++i) load[pair.local[i]]+=r[i];
    }
    // Independent oracle for the shared load. Only the face passes between ranks.
    if(ranks==2) {
        std::vector<double> seam(width);
        MPI_Reduce(load.data()+width,seam.data(),width,MPI_DOUBLE,MPI_SUM,0,comm);
        if(rank==0) std::copy(seam.begin(),seam.end(),load.begin()+width);
    }
    load.resize(layout.owned);
    if(rank==0) load[width]-=.125; // Known raw reaction on a shared Dirichlet row.

    option("-ksp_type","fgmres");
    option("-pc_type","jacobi");
    option("-ksp_pc_side","right");
    option("-ksp_norm_type","unpreconditioned");
    option("-ksp_gmres_restart","140");
    option("-ksp_max_it","400");
    option("-ksp_rtol","1e-10");
    option("-ksp_atol","1e-13");
    option("-nonlinear_matrix_free_pc_interval","2");
    option("-nonlinear_true_residual","true");
    SolverConfig config;
    config.maximum_iterations=12;
    config.absolute_tolerance=1e-12;
    config.relative_tolerance=1e-10;
    const std::vector<double> initial(layout.local_to_global.size(),0.);
    if(ranks==2) {
        bool rejected=false;
        try {
            FsiSolver invalid(comm,layout,pairs,rank==0?FsiPreconditioner::diagonal:FsiPreconditioner::low_order);
        } catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Inconsistent preconditioners reached collective COO setup");
    }
    const auto run=[&](FsiSolver& solver,const char* mode) {
        auto result=solver.solve(parameters,accepted,config,initial,constraints,prescribed,load);
        const auto& solve=result.nonlinear;
        require(solve.matrix_free_actions>0&&solve.matrix_free_preparations==solve.jacobian_callbacks&&
                solve.assembled_pc_reuses>0&&solve.true_residual_checks>0,"Missing shell, frozen J, P reuse or Krylov check");
        require(solve.field_residuals.size()==4,"Missing physical fields");
        double error=0.,reaction_error=0.;
        for(std::size_t i=0;i<layout.local_to_global.size();++i) {
            const auto row=layout.local_to_global[i];
            const auto delta=std::abs(solve.values.at(i)-target(row));
            require(delta<2e-8,"Incorrect owned or ghost solution");
            error=std::max(error,delta);
            const double raw_error=std::abs(solve.raw_residual.at(i)-(row==width?.125:0.));
            require(raw_error<2e-9,"Incorrect shared load or reaction");
            reaction_error=std::max(reaction_error,raw_error);
        }
        for(std::size_t k=0;k<pairs.size();++k) {
            const auto& next=result.next.at(k);
            for(std::size_t i=0;i<pairs[k].local.size();++i) {
                require(next.state.at(i)==solve.values.at(pairs[k].local[i]),"Accepted state map changed");
                require(accepted[k].state.at(i)==0.,"Input history was mutated");
            }
            for(int i=0;i<3;++i)
                require(std::abs(next.displacement.at(0)[i]-parameters.dt*next.state.at(32+i))<1e-14,
                        "Interface kinematics missing from accepted history");
        }
        const double errors[]{error,reaction_error};
        double maximum[2]{};
        MPI_Reduce(errors,maximum,2,MPI_DOUBLE,MPI_MAX,0,comm);
        if(rank==0) std::cout<<"nurbs_fsi ranks="<<ranks<<" p="<<mode<<" max_error="<<maximum[0]
            <<" raw_error="<<maximum[1]<<" shared_reaction="<<solve.raw_residual.at(width)
            <<" newton="<<solve.iterations<<" linear_iterations="<<solve.linear_iterations
            <<" actions="<<solve.matrix_free_actions<<" true_checks="<<solve.true_residual_checks
            <<" p_assemblies="<<solve.jacobian_assemblies<<" pc_reuses="<<solve.assembled_pc_reuses<<'\n';
        return std::move(result.nonlinear);
    };

    NonlinearResult baseline;
    {
        FsiSolver solver(comm,layout,pairs);
        auto bad=load;
        if(rank==ranks-1) bad.pop_back();
        bool rejected=false;
        try { (void)solver.solve(parameters,accepted,config,initial,constraints,prescribed,bad); }
        catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Rank-local load size error was not rejected collectively");
        baseline=run(solver,"diagonal");
    }

    // Factor only the assembled P. MPI uses one ILU(0) per owned subdomain.
    if(ranks==1) {
        option("-pc_type","ilu");
        option("-pc_factor_levels","0");
    } else {
        option("-pc_type","bjacobi");
        option("-sub_ksp_type","preonly");
        option("-sub_pc_type","ilu");
        option("-sub_pc_factor_levels","0");
    }
    FsiSolver sparse(comm,layout,pairs,FsiPreconditioner::low_order);
    const auto alternative=run(sparse,"low_order");
    for(std::size_t i=0;i<layout.local_to_global.size();++i) {
        require(std::abs(alternative.values.at(i)-baseline.values.at(i))<2e-8,
                "Low-order P changed the coupled solution");
        require(std::abs(alternative.raw_residual.at(i)-baseline.raw_residual.at(i))<2e-9,
                "Low-order P changed the unconstrained reactions");
    }
}
}

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify(PETSC_COMM_WORLD);
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
