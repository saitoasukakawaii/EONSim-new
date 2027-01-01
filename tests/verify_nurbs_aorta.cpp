/** Two inlet samples in a dimensionless, synthetic aortic arch. The reference
 * solve uses a serial Q1 LU between tensor transfers. Both solves use the
 * same five fluid patches, exact moving-domain action and physical residual.
 * -nurbs_aorta_level 0..3 bisects each axial span the specified number
 * of times. -nurbs_aorta_cross_level 0..2 refines the transverse fluid and
 * solid knot spans. Both terminal sections and physical probes stay fixed.
 * -nurbs_aorta_rcr switches the stationary terminal face to a Windkessel.
 */
#include "eonsim/nurbs_fsi_solver.hpp"
#include "nurbs_aorta.hpp"
#include "eonsim/nurbs_port.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace {
using namespace eonsim;
using namespace eonsim::iga;
using Vector=std::vector<double>;
using Index=std::size_t;
void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
void option(const char* key,const char* value) { EONSIM_PETSC(PetscOptionsSetValue(nullptr,key,value)); }

// Regression data from a separate SciPy GMRES/Newton solve of the same
// discrete residual with free rows only. The values are dimensionless.
struct Sample { double drive,pressure,dz; };
constexpr std::array<Sample,2> pulse{{
    {.03,.2002229492401141,-7.897898512473197e-6},
    {.06,.2424019713313061,-1.424365374601132e-5}
}};
constexpr std::array<Sample,2> windkessel{{
    {.03,.200222952435764,-7.897207697949e-6},
    {.06,.242401971240461,-1.424206720030e-5}
}};
// Compare the integrated inlet area and flux against the original nine-point
// rational interpolant, not the parabolic function used to prescribe its data.
void verify_inlet(const aorta::Arch& arch) {
    Vector profile(arch.fields.size());
    for(Index i=0;i<arch.constraints.size();++i) profile[arch.constraints[i]]=arch.profile[i];
    double area=0.,flow=0.;
    for(Index k=0;k<arch.patches.size();++k) {
        const auto patch=aorta::volume(static_cast<int>(k)-1,false,arch.level,arch.cross_level);
        for(const auto& [i,w]:fixed_flux_weights(patch,1,false)) {
            if(i%4==2) area-=w;
            flow-=w*profile.at(arch.rows[k].at(i));
        }
    }
    require(std::abs(area-std::acos(-1.))<2.e-12 && std::abs(flow-1.57181298452205)<2.e-12,
            "Arch inlet area or prolonged inflow changed after knot insertion");
}

Vector run(MPI_Comm comm,const aorta::Arch& arch,FsiPreconditioner mode,bool rcr) {
    int rank=0,ranks=0;
    MPI_Comm_size(comm,&ranks);
    MPI_Comm_rank(comm,&rank);
    const bool mg=mode==FsiPreconditioner::block_mg;
    PetscBool full=PETSC_FALSE,rcr_pc=PETSC_TRUE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_q1_full_residual",&full,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_rcr_pc",&rcr_pc,nullptr));
    const Index n=arch.fields.size();
    const Index nt=arch.width*arch.stations,nf=arch.width*nt,ns=(arch.width-1)*nt;
    const Index fixed=9*arch.inner+6*arch.ring*(arch.width-1);
    require(n==arch.stations*arch.station_rows && arch.patches.size()==5 && arch.constraints.size()==fixed,
            "Unexpected arch layout or end constraints");
    AlgebraLayout layout;
    layout.global=static_cast<PetscInt>(n);
    // Partition complete axial layers among owners. Integrate whole patches
    // round-robin so both core and sector seams require off-rank assembly.
    const auto split=[&](int r) {
        return static_cast<PetscInt>((arch.stations*r+ranks-1)/ranks*arch.station_rows);
    };
    layout.begin=split(rank);
    layout.owned=split(rank+1)-layout.begin;
    std::vector<PetscInt> slot(n,-1),constraints;
    Vector profile;
    for(PetscInt i=0;i<layout.owned;++i) {
        const auto row=layout.begin+i;
        slot[row]=i;
        layout.local_to_global.push_back(row);
        layout.fields[arch.fields[row]].push_back(row);
    }
    for(Index i=0;i<arch.constraints.size();++i) {
        const auto row=arch.constraints[i];
        if(slot.at(row)<0) continue;
        constraints.push_back(static_cast<PetscInt>(row));
        profile.push_back(arch.profile.at(i));
    }
    std::vector<LocalFsiPatch> local;
    std::vector<FsiHistory> history;
    for(Index k=rank;k<arch.patches.size();k+=ranks) {
        local.push_back({arch.patches[k],{}});
        history.push_back(local.back().patch.rest());
        for(auto row:arch.rows.at(k)) {
            if(slot.at(row)<0) {
                slot[row]=static_cast<PetscInt>(layout.local_to_global.size());
                layout.local_to_global.push_back(static_cast<PetscInt>(row));
            }
            local.back().local.push_back(slot[row]);
        }
    }
    // Integrate the entire port on rank zero. At multiple ranks the outlet
    // is owned by the last rank. Any missing face slots go into rank zero's
    // normal ghost exchange, including across sector seams.
    std::vector<LocalFsiRcr> ports;
    Vector flux(n);
    const RcrOutlet circuit{11,.5,1.5,.3,0.,0.};
    if(rcr) {
        if(rank==0) ports.push_back({circuit,circuit.initial_capacitor_pressure,{}});
        for(Index k=0;k<arch.rows.size();++k) {
            const Patch volume=aorta::volume(static_cast<int>(k)-1,false,arch.level,arch.cross_level);
            for(const auto& [i,w]:fixed_flux_weights(volume,1,true)) {
                const auto row=arch.rows[k].at(i);
                flux[row]+=w;
                if(rank!=0) continue;
                if(slot[row]<0) {
                    slot[row]=static_cast<PetscInt>(layout.local_to_global.size());
                    layout.local_to_global.push_back(static_cast<PetscInt>(row));
                }
                ports[0].weights.emplace_back(slot[row],w);
            }
        }
    }
    double capacitor=circuit.initial_capacitor_pressure;
    FsiParameters p;
    SolverConfig config;
    config.maximum_iterations=12;
    config.absolute_tolerance=1.e-11;
    config.relative_tolerance=1.e-9;
    Vector initial(layout.local_to_global.size()),states,displacement(n);
    FsiSolver solver(comm,layout,local,mode);
    for(const auto& sample:(rcr?windkessel:pulse)) {
        const double drive=sample.drive;
        Vector bc=profile;
        for(auto& v:bc) v*=drive;
        MPI_Barrier(comm);
        const auto start=MPI_Wtime();
        auto step=solver.solve(p,history,config,initial,constraints,bc,{},ports);
        double seconds[]={MPI_Wtime()-start,step.q1_setup_seconds,step.q1_apply_seconds};
        MPI_Allreduce(MPI_IN_PLACE,seconds,3,MPI_DOUBLE,MPI_MAX,comm);
        const auto& solve=step.nonlinear;
        require(solve.matrix_free_actions>0 && solve.true_residual_checks>0 &&
                step.tensor_pc_applications>0,"Missing Jv, true residual or inverse tensor transfer");
        if(rcr && rcr_pc)
            require(step.rcr_pc_updates>0 && step.rcr_pc_responses==step.rcr_pc_updates &&
                    step.rcr_pc_applications==step.tensor_pc_applications,"Missing one-port RCR correction");
        else
            require(step.rcr_pc_updates==0 && step.rcr_pc_responses==0 && step.rcr_pc_applications==0,
                    "Unexpected RCR correction");
        if(mg) {
            require(step.velocity_levels>=2,"Velocity multigrid hierarchy not exercised");
            const auto products=5*(step.tensor_pc_applications+step.rcr_pc_responses);
            require(step.q1_full_products==(full?products:0) && step.q1_row_products==(full?0:products),
                    "Unexpected Q1 residual product counts");
        }

        // Independent small-test oracle. Gather owner values and re-evaluate
        // patch residuals with the previous histories, including reactions.
        Vector x(n),r(n);
        std::copy_n(solve.values.begin(),layout.owned,x.begin()+layout.begin);
        MPI_Allreduce(MPI_IN_PLACE,x.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
        for(Index i=0;i<n;++i) displacement[i]+=p.dt*x[i];
        for(Index i=0;i<layout.local_to_global.size();++i)
            require(x[layout.local_to_global[i]]==solve.values.at(i),"Owner and ghost disagree");
        for(Index j=0;j<local.size();++j) {
            const auto k=rank+j*ranks;
            const auto& rows=arch.rows[k];
            const auto& next=step.next.at(j);
            const auto raw=local[j].patch.residual(p,history[j],next.state);
            for(Index i=0;i<rows.size();++i) {
                require(next.state.at(i)==x[rows[i]],"Inconsistent shared patch field");
                r[rows[i]]+=raw.at(i);
            }
            if(k==0) continue; // Fluid-only core.
            require(next.displacement.size()==ns,"Invalid wall history");
            for(Index b=0;b<ns;++b) for(int d=0;d<3;++d) {
                const auto vel=b<nt?4*(nf-nt+b):4*nf+3*(nf-nt)+3*(b-nt);
                require(std::abs(next.displacement[b][d]-displacement[rows.at(vel+d)])<1.e-12,
                        "Wall velocity and accepted displacement disagree");
            }
        }
        MPI_Allreduce(MPI_IN_PLACE,r.data(),static_cast<int>(n),MPI_DOUBLE,MPI_SUM,comm);
        require(step.next_ports.size()==ports.size(),"Incorrect local port count");
        double flow=0.,outlet=0.;
        if(rcr) {
            for(Index i=0;i<n;++i) flow+=flux[i]*x[i];
            // Independent substitution into the uncondensed capacitor ODE.
            const auto previous=capacitor;
            capacitor=(previous*circuit.compliance+p.dt*flow)/
                      (circuit.compliance+p.dt/circuit.distal_resistance);
            outlet=capacitor+circuit.proximal_resistance*flow;
            if(rank==0) {
                const auto& port=step.next_ports.front();
                require(ports[0].capacitor==previous && port.tag==circuit.tag &&
                        std::abs(port.flow-flow)<1.e-12 && std::abs(port.pressure-outlet)<1.e-12 &&
                        std::abs(port.capacitor-capacitor)<1.e-12,"Inconsistent RCR step");
                ports[0].capacitor=capacitor;
            }
            for(Index i=0;i<n;++i) r[i]+=flux[i]*outlet;
        }
        for(PetscInt i=0;i<layout.owned;++i)
            require(std::abs(solve.raw_residual.at(i)-r[layout.begin+i])<2.e-9,"Raw arch reaction mismatch");
        for(Index i=0;i<arch.constraints.size();++i) {
            const auto row=arch.constraints[i];
            require(std::abs(x[row]-drive*arch.profile[i])<1.e-11,"Inlet or support constraint changed");
            r[row]=0.;
        }
        std::array<double,4> residual{};
        for(Index i=0;i<n;++i) {
            const std::string_view field=arch.fields[i];
            const auto b=field=="fluid"?0:field=="solid"?1:field=="pressure"?2:3;
            require(std::abs(r[i])<2.e-9,"Nonzero free residual in arch");
            residual[b]=std::max(residual[b],std::abs(r[i]));
        }
        // Core center (u,v,w)=(.5,0,.5) at (3,0,-2). At the crown
        // (.5,2,1) of sector 0, the double knot selects the middle layer.
        // Rational angular interpolation gives the lumen point (0,0,4).
        double pressure=0.,wall=0.;
        for(const auto& [row,basis]:arch.center_pressure) pressure+=basis*x[row];
        for(const auto& [row,basis]:arch.crown_displacement) {
            require(std::find(arch.constraints.begin(),arch.constraints.end(),row)==arch.constraints.end(),
                    "Crown displacement probe must be free");
            wall+=basis*displacement[row];
        }
        const auto matches=[](double actual,double ref) {
            return std::abs(actual-ref)<1.e-10+5.e-7*std::abs(ref);
        };
        if(arch.level==0 && arch.cross_level==0)
            require(matches(pressure,sample.pressure) && matches(wall,sample.dz),"Arch probe regression");
        double peak=0.;
        for(Index k=1;k<arch.rows.size();++k) for(Index b=0;b<nt;++b)
            for(Index d=0;d<3;++d)
                peak=std::max(peak,std::abs(displacement[arch.rows[k].at(4*(nf-nt+b)+d)]));
        require(std::abs(pressure)>1.e-8 && peak>1.e-9,"Missing pressure or interface motion");
        if(rank==0) {
            std::cout<<std::setprecision(10)<<"nurbs_aorta ranks="<<ranks<<" pc="<<(mg?"block_mg":"tensor_lu")
                <<" level="<<arch.level<<" cross="<<arch.cross_level<<" n="<<n<<" drive="<<drive<<" p_in_center="<<pressure<<" dz_crown="<<wall<<" peak_ctrl="<<peak
                <<std::setprecision(4)<<" r_inf(u,s,p,m)="<<residual[0]<<','<<residual[1]<<','<<residual[2]<<','<<residual[3]
                <<" its="<<solve.linear_iterations<<" solve_s="<<seconds[0];
            if(rcr) std::cout<<" Q="<<flow<<" Pc="<<capacitor<<" Pb="<<outlet
                             <<" rcr_updates="<<step.rcr_pc_updates<<" rcr_applies="<<step.rcr_pc_applications;
            if(mg) std::cout<<" levels="<<step.fluid_levels<<','<<step.solid_levels<<','<<step.pressure_levels
                <<','<<step.mesh_levels<<" full="<<step.q1_full_products<<" rows="<<step.q1_row_products
                <<" setup_s="<<seconds[1]<<" apply_s="<<seconds[2];
            std::cout<<'\n';
        }
        states.insert(states.end(),x.begin(),x.end());
        initial=std::move(step.nonlinear.values);
        history=std::move(step.next);
    }
    return states;
}

void verify() {
    int rank=0,ranks=0;
    MPI_Comm_rank(PETSC_COMM_WORLD,&rank);
    MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
    require(ranks==1 || ranks==2 || ranks==4,"Use one, two or four ranks for the synthetic arch");
    PetscBool rcr=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_aorta_rcr",&rcr,nullptr));
    PetscInt level=0,cross=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_aorta_level",&level,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nurbs_aorta_cross_level",&cross,nullptr));
    require(cross>=0 && cross<=2,"Expected cross-section level 0 through 2");
    require(level>=0 && level<=3,"Expected refinement level 0 through 3");
    option("-ksp_type","fgmres");
    option("-ksp_pc_side","right");
    option("-ksp_norm_type","unpreconditioned");
    option("-ksp_gmres_cgs_refinement_type","refine_always");
    option("-ksp_gmres_restart","250");
    option("-ksp_max_it","1000");
    option("-ksp_rtol","1e-9");
    option("-ksp_atol","1e-13");
    option("-nonlinear_true_residual","true");
    const aorta::Arch arch(static_cast<int>(level),static_cast<int>(cross));
    if(rank==0) verify_inlet(arch);
    option("-pc_type","lu");
    Vector reference(pulse.size()*arch.fields.size());
    if(rank==0) reference=run(PETSC_COMM_SELF,arch,FsiPreconditioner::tensor,rcr);
    MPI_Bcast(reference.data(),static_cast<int>(reference.size()),MPI_DOUBLE,0,PETSC_COMM_WORLD);
    option("-pc_type","none");
    const auto result=run(PETSC_COMM_WORLD,arch,FsiPreconditioner::block_mg,rcr);
    for(Index i=0;i<reference.size();++i)
        require(std::abs(result.at(i)-reference[i])<2.e-8*(1.+std::abs(reference[i])),
                "Arch state changed relative to serial tensor LU");
}
} // namespace

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    try {
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        verify();
        EONSIM_PETSC(PetscPopErrorHandler());
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        MPI_Abort(PETSC_COMM_WORLD,1);
    }
    return PetscFinalize();
}
