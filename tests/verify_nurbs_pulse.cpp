/** Four inlet samples on a compliant quarter annulus. For a finer axial
 * grid run verify_nurbs_pulse -nurbs_pulse_level 2 or 3 on one MPI rank.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void option(const char* name,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,name,value)); }

// Knot insertion on the original cubic axial curve. The angular weights
// are independent of z and the physical domain is unchanged by refinement.
void refine_axis(std::vector<double>& t, std::vector<double>& z) {
    const auto previous=t;
    for(std::size_t i=3;i+4<previous.size();++i) {
        const double knot=(previous[i]+previous[i+1])*.5;
        int k=static_cast<int>(std::upper_bound(t.begin(),t.end(),knot)-t.begin())-1;
        z.insert(z.begin()+k,z[k]);
        for(int j=k;j>=k-2;--j) {
            const double a=(knot-t[j])/(t[j+3]-t[j]);
            z[j]=(1-a)*z[j-1]+a*z[j];
        }
        t.insert(t.begin()+k+1,knot);
    }
}

Patch ring(bool solid,int levels) {
    Patch p;
    p.degree={2,3,solid?2:3};
    p.knots[0]={0,0,0,1,1,1};
    p.knots[1]={0,0,0,0,.4,1,1,1,1};
    p.knots[2].assign(p.degree[2]+1,-1.);
    p.knots[2].insert(p.knots[2].end(),p.degree[2]+1,2.);
    std::vector<double> zctrl={0.,.15,.48,.83,1.};
    for(int i=0;i<levels;++i) refine_axis(p.knots[1],zctrl);
    for(int w=0;w<=p.degree[2];++w) for(double z:zctrl) {
        double r=solid?2.+.2*w:1.+w/3.;
        p.control.insert(p.control.end(),{{r,0,z},{r,r,z},{0,r,z}});
        double scale=solid?3.:1.;
        p.weights.insert(p.weights.end(),{scale,scale*std::sqrt(.5),scale});
    }
    return p;
}

struct Tube {
    LocalFsiPatch local;
    AlgebraLayout layout;
    std::vector<PetscInt> constraints;
    Vector profile;
    PetscInt nt;

    explicit Tube(int level):local{FsiPatch(ring(false,level),ring(true,level)),{}} {
        // Four radial fluid layers, three free mesh layers and two
        // non-interface solid layers. Angular index varies fastest.
        const PetscInt nz=2*(1<<level)+3;
        nt=3*nz;
        const PetscInt nf=4*nt;
        layout.global=layout.owned=31*nt;
        layout.begin=0;
        require(local.patch.size()==static_cast<std::size_t>(layout.global),"Unexpected tube layout");
        for(PetscInt row=0;row<layout.global;++row) {
            local.local.push_back(row);
            layout.local_to_global.push_back(row);
            const bool flow=row<4*nf;
            const bool mesh=!flow && row<4*nf+9*nt;
            const auto c=flow?row%4:(row-4*nf)%3;
            const auto a=flow?row/4:mesh?(row-4*nf)/3:(row-4*nf-9*nt)/3+nt;
            const auto u=a%3,v=a/3%nz,w=a/nt;
            const bool wall=flow && w==3;
            layout.fields[c==3?"pressure":mesh?"mesh":flow&&!wall?"fluid":"solid"].push_back(row);
            // Prescribe only velocities/displacements. Free outlet traction
            // anchors pressure. Symmetry planes fix the normal component.
            if(c==3) continue;
            if((u==0 && c==1) || (u==2 && c==0) || w==0 || v==0 ||
               (v==nz-1 && (!flow || wall))) {
                constraints.push_back(row);
                profile.push_back(flow && v==0 && w>0 && !wall && c==2?4./3.:0.);
            }
        }
    }
};

std::vector<FsiHistory> run(const Tube& tube,FsiPreconditioner mode,const char* name) {
    const bool vector=mode==FsiPreconditioner::vector_jacobi;
    option("-pc_type",vector||mode==FsiPreconditioner::diagonal?"jacobi":"lu");
    FsiSolver solver(PETSC_COMM_WORLD,tube.layout,{tube.local},mode);
    SolverConfig config;
    config.maximum_iterations=12;
    FsiParameters p;
    std::vector<FsiHistory> history{tube.local.patch.rest()};
    PetscInt total=0,calls=0;
    const auto start=MPI_Wtime();
    double peak=0.,worst=0.;
    for(double drive:{.03,.06,.015,0.}) {
        Vector bc=tube.profile;
        for(auto& x:bc) x*=drive;
        const auto& old=history.back();
        auto step=solver.solve(p,{old},config,old.state,tube.constraints,bc);
        const auto& solve=step.nonlinear;
        require(solve.matrix_free_actions>0 && solve.true_residual_checks>0,"Missing shell or Krylov check");
        if(vector) require(solve.diagonal_updates>0 && solve.jacobian_assemblies==0,
                            "Vector Jacobi stored a sparse matrix");
        total+=solve.linear_iterations;
        calls+=step.tensor_pc_applications;
        require((step.tensor_pc_applications>0)==(mode==FsiPreconditioner::tensor),
                "Unexpected tensor PC use");
        auto residual=tube.local.patch.residual(p,old,solve.values);
        for(std::size_t i=0;i<bc.size();++i) {
            const auto row=tube.constraints[i];
            require(std::abs(solve.values[row]-bc[i])<1.e-10,"Prescribed trace changed");
            residual[row]=0.;
        }
        for(double r:residual) {
            require(std::abs(r)<2.e-9,"Nonzero free residual on curved tube");
            worst=std::max(worst,std::abs(r));
        }
        history.push_back(std::move(step.next.at(0)));
        const auto mid=3*((tube.nt/3)/2);
        peak=std::max(peak,std::abs(history.back().displacement.at(mid)[0]));
    }
    require(peak>1.e-8,"No response of the free interface");
    std::cout<<"nurbs_pulse n="<<tube.layout.global<<" p="<<name<<" linear_iterations="<<total
             <<" tensor_applies="<<calls<<" solve_seconds="<<(MPI_Wtime()-start)
             <<" max_free_residual="<<worst<<" peak_mid_control="<<peak<<'\n';
    return history;
}

void verify() {
    int ranks=0;
    MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    require(ranks==1,"Run the tube comparison on one rank");
    PetscInt level=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_pulse_level",&level,nullptr));
    require(level>=0 && level<=3,"Expected refinement level 0 through 3");
    const Tube tube(static_cast<int>(level));
    option("-ksp_type","fgmres");
    option("-ksp_pc_side","right");
    option("-ksp_norm_type","unpreconditioned");
    // One-pass classical Gram-Schmidt loses orthogonality on the long
    // diagonal baseline. Use the same two passes for all three P choices.
    option("-ksp_gmres_cgs_refinement_type","refine_always");
    option("-ksp_gmres_restart","600");
    option("-ksp_max_it","1200");
    option("-ksp_rtol","1e-10");
    option("-ksp_atol","1e-13");
    option("-nonlinear_true_residual","true");
    const auto baseline=run(tube,FsiPreconditioner::diagonal,"diagonal");
    for(const auto& [mode,name]:{std::pair{FsiPreconditioner::low_order,"low_order"},
                                 std::pair{FsiPreconditioner::greville,"greville"},
                                 std::pair{FsiPreconditioner::tensor,"tensor"},
                                 std::pair{FsiPreconditioner::vector_jacobi,"vector_jacobi"}}) {
        const auto next=run(tube,mode,name);
        for(std::size_t k=1;k<baseline.size();++k) {
            for(std::size_t i=0;i<baseline[k].state.size();++i)
                require(std::abs(baseline[k].state[i]-next.at(k).state.at(i))<2.e-8,"Pulse state mismatch");
            for(std::size_t a=0;a<baseline[k].displacement.size();++a) for(int j=0;j<3;++j)
                require(std::abs(baseline[k].displacement[a][j]-next[k].displacement.at(a)[j])<2.e-9,
                        "Pulse displacement history mismatch");
        }
    }
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int status=0;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify();
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        status=1;
    }
    return PetscFinalize()?1:status;
}
