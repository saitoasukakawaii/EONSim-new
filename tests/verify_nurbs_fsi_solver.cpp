/** Two conforming patch pairs, on one rank or split across their common face.
 * Manufacture a nonzero discrete solution, then solve from rest with MatShell.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include "../src/physics/nurbs_block_pc.hpp"
#include "../src/physics/nurbs_impedance.hpp"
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

// Plane shear in the laterally uniform subspace. The cover is clamped
// at its top, driven only by fluid momentum at its bottom. Tangential
// cubic coefficients in each layer share a single row per component.
Patch slab(bool solid) {
    Patch p;
    p.degree={3,3,solid?1:2};
    for(int axis=0;axis<3;++axis) {
        p.knots[axis].assign(p.degree[axis]+1,0.);
        p.knots[axis].insert(p.knots[axis].end(),p.degree[axis]+1,1.);
    }
    for(int k=0;k<=p.degree[2];++k) for(int j=0;j<4;++j) for(int i=0;i<4;++i) {
        p.control.push_back({i/3.,j/3.,solid?1.+.5*k:.5*k});
        p.weights.push_back(1.);
    }
    return p;
}

void driven_cover(MPI_Comm comm,int rank,int ranks,const SolverConfig& config,FsiPreconditioner mode) {
    // 3 fluid layers (u,p), 2 interior ALE layers, 1 solid velocity layer.
    // The second rank owns equations but supplies no patch contributions.
    AlgebraLayout layout;
    layout.global=21;
    layout.begin=rank==0?0:12;
    layout.owned=ranks==1?21:rank==0?12:9;
    layout.fields={{"fluid",{}},{"pressure",{}},{"solid",{}},{"mesh",{}}};
    std::vector<PetscInt> constraints;
    for(auto i=layout.begin;i<layout.begin+layout.owned;++i) {
        layout.local_to_global.push_back(i);
        const char* field=i>=18?"solid":i>=12?"mesh":i%4==3?"pressure":i>=8?"solid":"fluid";
        layout.fields[field].push_back(i);
        // Free mid-fluid x velocity, shared x velocity and interior ALE x.
        if(i!=4&&i!=8&&i!=15) constraints.push_back(i);
    }
    std::vector<LocalFsiPatch> pairs;
    std::vector<FsiHistory> accepted;
    if(rank==0) {
        for(PetscInt i=layout.owned;i<layout.global;++i) layout.local_to_global.push_back(i);
        pairs.push_back({FsiPatch(slab(false),slab(true)),{}});
        accepted.push_back(pairs.front().patch.rest());
        for(int layer=0;layer<6;++layer) {
            const int first=layer<3?4*layer:12+3*(layer-3);
            for(int a=0;a<16;++a) for(int i=0;i<(layer<3?4:3);++i)
                pairs.front().local.push_back(first+i);
        }
    }
    FsiSolver solver(comm,layout,std::move(pairs),mode);
    FsiParameters p;
    p.viscosity=.8; p.fluid_density=1.2; p.solid_density=1.7; p.young=20.;
    std::vector<double> initial(layout.local_to_global.size()),prescribed(constraints.size());
    const bool use_flow=mode==FsiPreconditioner::block_mg;
    if(use_flow && ranks==2) {
        // A startup step and a conventional one have identical h but only
        // the former requests a collective at the end of the solve.
        if(rank==0) p.lagged_flow.emplace();
        bool rejected=false;
        try { (void)solver.solve(p,accepted,config,initial,constraints,prescribed); }
        catch(const std::invalid_argument&) { rejected=true; }
        require(rejected,"Inconsistent lagged flow request accepted");
    }
    if(use_flow) p.lagged_flow.emplace();
    double peak=0.;
    for(const auto& [dt,drive]:{std::pair{.1,.25},std::pair{.07,.45},std::pair{.12,-.12}}) {
        p.dt=dt;
        if(rank==0) prescribed.front()=drive;
        auto step=solver.solve(p,accepted,config,initial,constraints,prescribed);
        require((step.tensor_pc_applications>0)==(mode==FsiPreconditioner::tensor||mode==FsiPreconditioner::block_mg),
                "Incorrect tensor PC use on a variable time step");
        const auto& x=step.nonlinear.values;
        require(step.next_flow.has_value()==use_flow,"Incorrect flow history mode");
        if(use_flow) {
            double exact[2]={};
            if(rank==0) {
                // Quadratic Bernstein mass on a unit slab with shear (J=1).
                const auto mass=[](double u,double v,double w) {
                    return (6*u*u+4*v*v+6*w*w+6*u*v+2*u*w+6*v*w)/30.;
                };
                const auto rate=[&](int i){return (x.at(i)-initial.at(i))/dt;};
                exact[0]=mass(rate(0),rate(4),rate(8));
                exact[1]=mass(x[0],x[4]-rate(15),0.);
            }
            MPI_Bcast(exact,2,MPI_DOUBLE,0,comm);
            require(std::abs(step.next_flow->acceleration2-exact[0])<1.e-11 &&
                    std::abs(step.next_flow->relative2-exact[1])<1.e-12,"Incorrect global ALE integrals");
            p.lagged_flow=step.next_flow;
        }
        if(rank==0) {
            // Exact thickness integrals of the Bernstein mass and viscous
            // terms, plus the cover's consistent mass and simple shear stress.
            const double a=p.fluid_density/(30*p.dt),b=p.viscosity/3;
            const double m=p.solid_density*.5/(3*p.dt),k=p.young/(2*(1+p.poisson)*.5);
            const auto dv=[&](int i){return x.at(i)-initial.at(i);};
            const double disp=step.next.at(0).displacement.at(0)[0];
            const double fluid=a*(3*dv(0)+4*dv(4)+3*dv(8))+b*(4*x[4]-2*drive-2*x[8]);
            const double wall=a*(dv(0)+3*dv(4)+6*dv(8))+b*(4*x[8]-2*drive-2*x[4])+m*dv(8)+k*disp;
            require(std::abs(fluid)<2e-9&&std::abs(wall)<2e-9,"Driven cover momentum imbalance");
            require(std::abs(disp-accepted[0].displacement[0][0]-p.dt*x[8])<1e-12&&
                    std::abs(x.at(15)-.5*disp)<2e-9,"Driven cover history or harmonic extension");
            peak=std::max(peak,std::abs(x[8]));
        }
        initial=std::move(step.nonlinear.values);
        accepted=std::move(step.next);
    }
    if(rank==0) {
        require(peak>.01,"No flow-driven cover response");
        std::cout<<"nurbs_fsi_driven ranks="<<ranks<<" p="<<(mode==FsiPreconditioner::tensor?"tensor":mode==FsiPreconditioner::block_mg?"block_mg":"greville")
                 <<" peak_wall_velocity="<<peak<<'\n';
    }
}

void fixed_port(MPI_Comm comm,int rank,int ranks) {
    // Independent two-slot fixture with a seam, nonzero stored and distal
    // pressure, and positive flow. The Jv must include the cross-face terms.
    const LocalFsiRcr port{{11,.5,1.5,.3,.1,.2},.2,{{0,.25},{0,.75},{1,-.5}}};
    const std::vector<PetscInt> global{0,1};
    eonsim::iga::detail::FixedOutlet action(port,global,.1);
    const std::vector<double> x{.4,.2},dx{0.,1.};
    const auto sample=action.observe(x);
    require(std::abs(sample.flow-.3)<1.e-14 &&
            std::abs(.3*(sample.capacitor-.2)/.1-.3+(sample.capacitor-.1)/1.5)<1.e-14 &&
            std::abs(sample.pressure-sample.capacitor-.5*sample.flow)<1.e-14,"RCR pressure law");

    auto apply=[&](const std::vector<double>& values,bool tangent) {
        PetscOwner<Vec,VecDestroy> y;
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,2,y.put()));
        EONSIM_PETSC(VecSet(y.get(),0.));
        action.add(values,y.get(),tangent);
        EONSIM_PETSC(VecAssemblyBegin(y.get()));
        EONSIM_PETSC(VecAssemblyEnd(y.get()));
        std::array<double,2> r{};
        EONSIM_PETSC(VecGetValues(y.get(),2,global.data(),r.data()));
        return r;
    };
    const auto jv=apply(dx,true);
    constexpr double h=1.e-5;
    const auto up=apply({x[0],x[1]+h},false),down=apply({x[0],x[1]-h},false);
    for(int i=0;i<2;++i)
        require(std::abs((up[i]-down[i])/(2*h)-jv[i])<1.e-10,"RCR directional derivative");
    require(std::abs(jv[0])>.1,"Missing cross-face RCR derivative");
    auto invalid=port;
    invalid.outlet.moving_plane_axis=2;
    std::vector<LocalFsiRcr> local;
    if(rank==0) local.push_back(invalid);
    for(int test=0;test<2;++test) {
        if(test==1) local.assign(ranks==1?2:1,port);
        bool rejected=false;
        try { (void)eonsim::iga::detail::fixed_outlets(comm,global,local,.1); }
        catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Moving or multiply assigned RCR port accepted");
    }
}

// Check the *action*, independently of Krylov convergence. Two overlapping
// signed port vectors, nonsymmetric B and an eliminated third coefficient.
void impedance_action(MPI_Comm comm,int rank,int ranks) {
    using namespace eonsim::iga::detail;
    const std::vector<PetscInt> global{0,1,2};
    std::vector<LocalFsiRcr> ports;
    if(rank==ranks-1) ports.push_back({{22,2.,3.,.2,0.,0.},.3,{{0,-.4},{1,1.},{2,.7}}});
    if(rank==0) ports.push_back({{11,.5,1.5,.3,0.,0.},.1,{{0,1.},{1,.5},{2,1.}}});
    PetscOwner<Vec,VecDestroy> y;
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,3,y.put()));
    PetscInt lo=0,hi=0;
    EONSIM_PETSC(VecGetOwnershipRange(y.get(),&lo,&hi));
    std::vector<unsigned char> mask(hi-lo);
    for(auto i=lo;i<hi;++i) mask[i-lo]=i==2;
    using Triple=std::array<double,3>;
    const auto gather=[&](Vec v) {
        Triple x{};
        for(auto i=lo;i<hi;++i) EONSIM_PETSC(VecGetValues(v,1,&i,&x[i]));
        MPI_Allreduce(MPI_IN_PLACE,x.data(),3,MPI_DOUBLE,MPI_SUM,comm);
        return x;
    };
    const auto set=[&](Vec v,const Triple& x) {
        for(auto i=lo;i<hi;++i) EONSIM_PETSC(VecSetValue(v,i,x[i],INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(v));
        EONSIM_PETSC(VecAssemblyEnd(v));
    };
    const auto base=[](const Triple& x) {return Triple{2*x[0]+.3*x[1],x[1]-.2*x[0],x[2]};};
    ImpedancePc pc;
    option("-nurbs_rcr_pc","true");
    for(double dt:{.1,.45}) {
        std::vector<int> tags;
        auto local=fixed_outlets(comm,global,ports,dt,&tags);
        pc.begin_step(comm,y.get(),mask,tags,local);
        require(pc.size()==2 && !pc.ready(),"Stale NURBS impedance update");
        for(PetscInt i=0;i<2;++i) set(pc.response(i),base(gather(pc.column(i))));
        pc.factor();
        const Triple rhs{.6,-.4,1.3};
        // TensorPc first evaluates B r. correct() only applies the
        // low-rank update to that result. Check x = B(r - U U^T x).
        set(y.get(),base(rhs));
        pc.correct(y.get());
        const auto x=gather(y.get());
        const double p=(.5+dt/(.3+dt/1.5))*(x[0]+.5*x[1]);
        const double q=(2.+dt/(.2+dt/3.))*(-.4*x[0]+x[1]);
        const auto ref=base({rhs[0]-p+.4*q,rhs[1]-.5*p-q,rhs[2]});
        for(int j=0;j<3;++j)
            require(std::abs(x[j]-ref[j])<1.e-12,"Coupled Woodbury port correction failed");
    }
}

// A three-row wall with a clamped middle component and a cross-rank
// coupling. With no other fields the two wall visits are equivalent to
// twice the requested number of simultaneous Jacobi iterations.
void wall_sweeps(MPI_Comm comm,int rank,int ranks) {
    using eonsim::iga::detail::Q1BlockPc;
    PetscOwner<Vec,VecDestroy> rhs,x;
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,3,rhs.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),x.put()));
    PetscInt lo=0,hi=0;
    EONSIM_PETSC(VecGetOwnershipRange(rhs.get(),&lo,&hi));
    Q1BlockPc::Rows rows;
    std::vector<unsigned char> fixed;
    const double load[]={1.,0.,-2.};
    for(auto i=lo;i<hi;++i) {
        rows[Q1BlockPc::solid].push_back(i);
        fixed.push_back(i==1);
        EONSIM_PETSC(VecSetValue(rhs.get(),i,load[i],INSERT_VALUES));
    }
    EONSIM_PETSC(VecAssemblyBegin(rhs.get()));
    EONSIM_PETSC(VecAssemblyEnd(rhs.get()));
    for(const char* bad:{"0","5",ranks==1?"-1":rank==0?"1":"2"}) {
        option("-nurbs_solid_sweeps",bad);
        bool rejected=false;
        try { Q1BlockPc invalid(comm,rhs.get(),rows); }
        catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Invalid or inconsistent wall sweep count accepted");
    }
    PetscOwner<Mat,MatDestroy> p;
    const auto n=hi-lo;
    EONSIM_PETSC(MatCreateAIJ(comm,n,n,3,3,n,nullptr,3-n,nullptr,p.put()));
    const PetscInt columns[]={0,1,2};
    for(bool full:{true,false}) for(int sweeps:{1,2,4}) {
        option("-nurbs_q1_full_residual",full?"true":"false");
        option("-nurbs_solid_sweeps",sweeps==1?"1":sweeps==2?"2":"4");
        Q1BlockPc pc(comm,rhs.get(),rows);
        for(double d:{4.,6.}) {
            const double a[3][3]={{d,1.,-1.},{0.,1.,0.},{-.5,2.,3.}};
            for(auto i=lo;i<hi;++i)
                EONSIM_PETSC(MatSetValues(p.get(),1,&i,3,columns,a[i],INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(p.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(p.get(),MAT_FINAL_ASSEMBLY));
            pc.begin_step();
            EONSIM_PETSC(pc.setup(p.get(),fixed));
            EONSIM_PETSC(pc.apply(p.get(),rhs.get(),x.get()));
            FsiStepResult report;
            pc.report(report);
            require(report.solid_corrections==2*(sweeps-1) && report.q1_full_products==int(full) &&
                    report.q1_row_products==int(!full),"Wall correction accounting changed outer products");
            std::array<double,3> ref{};
            for(int k=0;k<2*sweeps;++k)
                ref={(load[0]+ref[2])/d,0.,(load[2]+.5*ref[0])/3.};
            for(auto i=lo;i<hi;++i) {
                double value=0.;
                EONSIM_PETSC(VecGetValues(x.get(),1,&i,&value));
                require(std::abs(value-ref[i])<1.e-12,"Incorrect Q1 wall residual correction");
            }
        }
    }
    option("-nurbs_solid_sweeps","1");
}

void verify(MPI_Comm comm) {
    int rank=0,ranks=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&ranks);
    require(ranks==1||ranks==2,"Use 1 or 2 ranks");
    fixed_port(comm,rank,ranks);
    impedance_action(comm,rank,ranks);
    wall_sweeps(comm,rank,ranks);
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
    if(ranks==2) for(auto different:{FsiPreconditioner::diagonal,FsiPreconditioner::greville,
                                     FsiPreconditioner::tensor,FsiPreconditioner::vector_jacobi,FsiPreconditioner::block_mg}) {
        bool rejected=false;
        try {
            FsiSolver invalid(comm,layout,pairs,rank==0?different:FsiPreconditioner::low_order);
        } catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Inconsistent preconditioners reached collective COO setup");
    }
    const auto run=[&](FsiSolver& solver,const char* mode,bool tensor=false) {
        auto result=solver.solve(parameters,accepted,config,initial,constraints,prescribed,load);
        const auto& solve=result.nonlinear;
        require((result.tensor_pc_applications>0)==tensor,"Incorrect tensor PC registration");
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
            <<" tensor_applies="<<result.tensor_pc_applications<<" actions="<<solve.matrix_free_actions<<" true_checks="<<solve.true_residual_checks
            <<" diagonal_updates="<<solve.diagonal_updates<<" p_assemblies="<<solve.jacobian_assemblies<<" pc_reuses="<<solve.assembled_pc_reuses<<'\n';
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

    {
        FsiSolver vector(comm,layout,pairs,FsiPreconditioner::vector_jacobi);
        const auto result=run(vector,"vector_jacobi");
        require(result.diagonal_updates>0 && result.jacobian_assemblies==0,
                "Vector Jacobi unexpectedly assembled a matrix");
        for(std::size_t i=0;i<layout.local_to_global.size();++i) {
            require(std::abs(result.values.at(i)-baseline.values.at(i))<2.e-8,"Vector scaling changed state");
            require(std::abs(result.raw_residual.at(i)-baseline.raw_residual.at(i))<2.e-9,"Vector scaling changed reaction");
        }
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
    for(auto mode:{FsiPreconditioner::low_order,FsiPreconditioner::greville,FsiPreconditioner::tensor}) {
        FsiSolver sparse(comm,layout,pairs,mode);
        const bool tensor=mode==FsiPreconditioner::tensor;
        const auto alternative=run(sparse,tensor?"tensor":mode==FsiPreconditioner::low_order?"low_order":"greville",tensor);
        for(std::size_t i=0;i<layout.local_to_global.size();++i) {
            require(std::abs(alternative.values.at(i)-baseline.values.at(i))<2e-8,
                    "Sparse P changed the coupled solution");
            require(std::abs(alternative.raw_residual.at(i)-baseline.raw_residual.at(i))<2e-9,
                    "Sparse P changed the unconstrained reactions");
        }
    }
    driven_cover(comm,rank,ranks,config,FsiPreconditioner::greville);
    driven_cover(comm,rank,ranks,config,FsiPreconditioner::tensor);
    option("-pc_type","none");
    option("-ksp_gmres_cgs_refinement_type","refine_always");
    {
        auto bad=pairs;
        if(rank==0) bad.front().local[3]=bad.front().local[0];
        bool rejected=false;
        try { FsiSolver invalid(comm,layout,std::move(bad),FsiPreconditioner::block_mg); }
        catch(const std::runtime_error&) { rejected=true; }
        require(rejected,"Q1 PC accepted aliased pressure and momentum");
    }
    option("-nurbs_q1_full_residual","true");
    FsiSolver full(comm,layout,pairs,FsiPreconditioner::block_mg);
    const auto reference=run(full,"block_mg_full",true);
    option("-nurbs_q1_full_residual","false");
    FsiSolver blocks(comm,layout,pairs,FsiPreconditioner::block_mg);
    const auto compact=run(blocks,"block_mg",true);
    for(std::size_t i=0;i<reference.values.size();++i)
        require(std::abs(reference.values[i]-compact.values[i])<2.e-9 &&
                std::abs(reference.raw_residual[i]-compact.raw_residual[i])<2.e-9,
                "Restricting Q1 rows changed solution or reactions");
    driven_cover(comm,rank,ranks,config,FsiPreconditioner::block_mg);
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
