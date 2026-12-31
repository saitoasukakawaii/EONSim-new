#include "../src/algebra/preconditioner/trace_response.hpp"
#include <array>
#include <cmath>
#include <iostream>

using namespace eonsim;
namespace {
// Two scalar fluid nodes, two pressure rows, three two-component solid
// nodes (trace, interior, trace) and one ALE row. With four ranks the
// second owns only interior rows and the last owns no rows at all.
constexpr int trace[]={4,5,8,9};
AlgebraLayout layout(int rank,int size) {
    const int cuts[]={0,6,8,11,11};
    AlgebraLayout l;
    l.global=11;
    l.begin=cuts[rank];
    l.owned=(rank+1==size?11:cuts[rank+1])-l.begin;
    for(auto name:{"velocity","pressure","structure","mesh"}) l.fields[name].clear();
    for(int i=l.begin;i<l.begin+l.owned;++i) {
        DofKey k;
        k.domain=i<4?DofDomain::fluid:i<10?DofDomain::solid:DofDomain::mesh;
        k.quantity=i>=2&&i<4?DofQuantity::pressure:i==10?DofQuantity::displacement:DofQuantity::velocity;
        k.entity=i<4?i%2:i/2;
        k.component=i<4?0:i%2;
        l.owned_semantics.push_back(k);
        l.local_to_global.push_back(i);
        l.owned_interface.push_back(i==4||i==5||i==8||i==9);
        l.fields[i<2?"velocity":i<4?"pressure":i<10?"structure":"mesh"].push_back(i);
    }
    return l;
}

double entry(int i,int j,int gen) {
    if(i==j) return 3.+.4*i+.3*gen;
    if(i<2&&j<2) return .22+.07*i+.03*gen;
    if(i>=4&&i<10&&j>=4&&j<10) {
        // One previously nonzero entry vanishes on the numerical refresh.
        if(gen&&i==5&&j==8) return 0.;
        return .13*((i*7+j*3)%9-4)+gen*.07;
    }
    if((i>=2&&i<4)||(j>=2&&j<4))
        return .09*((i*11+j*5+gen)%13-6)+.013;
    return 0.;
}
using Solid=std::array<double,6>;
// Apply the individual 2x2 solves explicitly; no sparse products, trace
// restriction identities or production nodal inverses enter this oracle.
Solid solve_nodes(const Solid& rhs,int gen) {
    Solid x{};
    for(int i=0;i<6;i+=2) {
        const double a=entry(i+4,i+4,gen),b=entry(i+4,i+5,gen);
        const double c=entry(i+5,i+4,gen),d=entry(i+5,i+5,gen);
        x[i]=(d*rhs[i]-b*rhs[i+1])/(a*d-b*c);
        x[i+1]=(a*rhs[i+1]-c*rhs[i])/(a*d-b*c);
    }
    return x;
}
double wall_load(int pressure,int column,int gen,int steps,double weight,double normal,double tangent) {
    Solid rhs{};
    rhs[trace[column]-4]=1.;
    const auto initial=solve_nodes(rhs,gen);
    auto x=initial;
    for(int k=0;k<steps;++k) {
        auto r=rhs;
        for(int i=0;i<6;++i) for(int j=0;j<6;++j) r[i]-=entry(i+4,j+4,gen)*x[j];
        auto z=solve_nodes(r,gen);
        for(int i=0;i<6;++i) x[i]+=.4*z[i];
    }
    for(int i=0;i<6;++i) x[i]=initial[i]+weight*(x[i]-initial[i]);
    double result=0.;
    for(int i:{4,8}) {
        const double a=entry(i,2,gen)+entry(i,3,gen),b=entry(i+1,2,gen)+entry(i+1,3,gen);
        const double dot=(a*x[i-4]+b*x[i-3])/(a*a+b*b);
        result+=entry(pressure,i,gen)*(tangent*x[i-4]+(normal-tangent)*a*dot)
               +entry(pressure,i+1,gen)*(tangent*x[i-3]+(normal-tangent)*b*dot);
    }
    return result;
}
double fluid_schur(int i,int j,int gen,bool lump) {
    double x[2]{};
    for(int k=0;k<2;++k)
        x[k]=entry(k,j,gen)/(entry(k,k,gen)+(lump?.3*entry(k,1-k,gen):0.));
    double result=entry(i,j,gen);
    for(int k=0;k<2;++k)
        result-=entry(i,k,gen)*(x[k]-(lump?0.:.2*entry(k,1-k,gen)*x[1-k]/entry(k,k,gen)));
    return result;
}
void set(const char* option,const std::string& value) {
    EONSIM_PETSC(PetscOptionsSetValue(nullptr,option,value.c_str()));
}
void run(MPI_Comm comm,const AlgebraLayout& l,int steps,double weight,bool adaptive) {
    set("-eon_schur_wall_steps",std::to_string(steps));
    set("-eon_schur_wall_weight",std::to_string(weight));
    set("-eon_schur_velocity_lump",adaptive?"0.3":"0");
    set("-eon_schur_velocity_defect",adaptive?"0":"0.2");
    set("-pc_trace_response",adaptive?"adaptive":"impedance");
    if(adaptive) set("-pc_trace_directional","true");
    else EONSIM_PETSC(PetscOptionsClearValue(nullptr,"-pc_trace_directional"));
    auto plan=make_pc_plan(comm,l,"physics");
    const auto& fluid=plan.children.at(0);
    pc_detail::SchurCache cache;
    cache.response=pc_detail::TraceResponse::create(comm,plan);
    PetscOwner<PC,PCDestroy> pc;
    EONSIM_PETSC(PCCreate(comm,pc.put()));
    EONSIM_PETSC(PCSetType(pc.get(),PCFIELDSPLIT));
    EONSIM_PETSC(PCFieldSplitSetType(pc.get(),PC_COMPOSITE_SCHUR));
    PetscOwner<Mat,MatDestroy> root;
    EONSIM_PETSC(MatCreateAIJ(comm,l.owned,l.owned,11,11,l.owned,nullptr,11-l.owned,nullptr,root.put()));
    PcSchurUpdates updates;
    for(int gen=0;gen<2;++gen) {
        for(int i=l.begin;i<l.begin+l.owned;++i)
            for(int j=0;j<11;++j) EONSIM_PETSC(MatSetValue(root.get(),i,j,entry(i,j,gen),INSERT_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(root.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(root.get(),MAT_FINAL_ASSEMBLY));
        if(!gen) cache.set_preconditioner(comm,pc.get(),fluid,root.get(),&updates);
        else for(auto& refresh:updates.refreshers) refresh(root.get());
        Mat p=nullptr;
        PCFieldSplitSchurPreType type;
        EONSIM_PETSC(PCFieldSplitGetSchurPre(pc.get(),&type,&p));
        pc_detail::common_check(comm,type==PC_FIELDSPLIT_SCHUR_PRE_USER&&p,"missing pressure matrix");
        double gn=25.,gt=25.;
        if(adaptive) {
            const auto& gains=cache.response->model->gains;
            gn=gains.at(0); gt=gains.at(1);
        }
        bool ok=true;
        PetscInt first,end;
        EONSIM_PETSC(MatGetOwnershipRange(p,&first,&end));
        for(PetscInt i=first;i<end;++i) {
            double expected[2]={fluid_schur(i+2,2,gen,adaptive),fluid_schur(i+2,3,gen,adaptive)};
            for(PetscInt j=0;j<4;++j) {
                auto z=wall_load(i+2,j,gen,steps,weight,gn,gt);
                PetscScalar value=0.;
                EONSIM_PETSC(MatGetValues(cache.trace_load(fluid),1,&i,1,&j,&value));
                ok&=std::abs(value-z)<1.e-11;
                for(int k=0;k<2;++k) expected[k]-=z*entry(trace[j],k+2,gen);
            }
            for(PetscInt j=0;j<2;++j) {
                PetscScalar value=0.;
                EONSIM_PETSC(MatGetValues(p,1,&i,1,&j,&value));
                ok&=std::abs(value-expected[j])<1.e-11;
            }
        }
        pc_detail::common_check(comm,ok,"wall pressure reduction or matrix differs from residual iteration");
    }
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 2;
    int status=0;
    try {
        const auto comm=PETSC_COMM_WORLD;
        int rank=0,size=0;
        MPI_Comm_size(comm,&size);
        MPI_Comm_rank(comm,&rank);
        if(size>4) throw std::runtime_error("use at most four ranks");
        auto l=layout(rank,size);
        set("-pc_plan_schur_approx","nodal_trace");
        set("-pc_trace_compact","true");
        set("-pc_trace_impedance","0.04");
        set("-trace_response_pc_type","jacobi");
        for(int steps:{0,1,2,4}) run(comm,l,steps,1.,false);
        run(comm,l,1,.5,false);
        run(comm,l,4,0.,false);
        run(comm,l,2,.5,true);
        run(comm,l,4,1.,true);
        auto plan=make_pc_plan(comm,l,"physics");
        set("-eon_schur_wall_steps",size==1?"3":rank?"1":"2");
        bool refused=false;
        try { (void)pc_detail::TraceResponse::create(comm,plan); }
        catch(const std::runtime_error&) { refused=true; }
        pc_detail::common_check(comm,refused,"invalid or inconsistent wall steps accepted");
        EONSIM_PETSC(PetscPrintf(comm,"schur_wall_verified ranks=%d\n",size));
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        status=1;
    }
    return PetscFinalize()?2:status;
}
