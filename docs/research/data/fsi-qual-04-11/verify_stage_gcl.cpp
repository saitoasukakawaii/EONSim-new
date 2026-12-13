// Manufactured ALE patch: two positively oriented fluid Tet4s share an oblique face.
#include "eonsim/fsi_diagnostics.hpp"
#include "eonsim/fsi_element.hpp"
#include "eonsim/time_integration.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim;
using Tet = Tet4Topology::Nodal<Point>;

constexpr std::array<Point,5> nodes{{
    {0,0,0}, {1,0,0}, {0,1,0}, {0,0,1}, {1,1,1}
}};
constexpr std::array<std::array<int,4>,2> cells{{{0,1,2,3}, {4,1,3,2}}};
// Both cells have the shared face opposite local node zero.
constexpr std::array<Tet,2> reference_gradients{{
    Tet{{{-1,-1,-1}, {1,0,0}, {0,1,0}, {0,0,1}}},
    Tet{{{.5,.5,.5}, {.5,-.5,-.5}, {-.5,-.5,.5}, {-.5,.5,-.5}}}
}};
constexpr std::array<double,2> reference_volumes{1./6, 1./3};
constexpr Point stretch{.25,.125,.375}, translation{.125,.0625,-.03125};
constexpr Point uniform_velocity{.37,-.21,.44};
constexpr Point probe_gradient{1.,1.,-2.};
constexpr std::array<double,3> steps{.125,.25,.125};

void check_close(const char* quantity,int step,int cell,double actual,double expected) {
    const double limit=2e-12*std::max(1.,std::abs(expected));
    if(std::isfinite(actual) && std::isfinite(expected) && std::abs(actual-expected)<=limit) return;
    std::cerr<<std::setprecision(17)<<quantity<<" step="<<step<<" cell="<<cell
             <<" actual="<<actual<<" expected="<<expected<<'\n';
    throw std::runtime_error(quantity);
}

// x(X,q) = (I + q diag(stretch)) X + q translation, with accepted q(t) = t^2.
Tet position(const Tet& reference,const Tet& motion,double q) {
    Tet result=reference;
    for(int a=0;a<4;++a) for(int c=0;c<3;++c) result[a][c]+=q*motion[a][c];
    return result;
}

struct Volume {
    double value, derivative;
};

Volume analytic_volume(int cell,double q) {
    const double x=1.+q*stretch[0], y=1.+q*stretch[1], z=1.+q*stretch[2];
    const double v0=reference_volumes[cell];
    return {v0*x*y*z,v0*(stretch[0]*y*z+x*stretch[1]*z+x*y*stretch[2])};
}

struct MeshHistory {
    double velocity=0., acceleration=0.;
};

// Direct endpoint Newmark equations for rho_infinity=1/2. This oracle uses
// a separate accepted history and evaluates endpoint acceleration before velocity.
double analytic_stage_rate(MeshHistory& old,double dq,double h,bool alpha) {
    if(!alpha) {
        const double velocity=dq/h;
        old={velocity,(velocity-old.velocity)/h};
        return velocity;
    }
    constexpr double af=2./3, beta=4./9, gamma=5./6;
    const double acceleration=(dq-h*old.velocity-h*h*(.5-beta)*old.acceleration)/(beta*h*h);
    const double velocity=old.velocity+h*((1.-gamma)*old.acceleration+gamma*acceleration);
    const double stage_velocity=(1.-af)*old.velocity+af*velocity;
    old={velocity,acceleration};
    return stage_velocity;
}

double outward_flux(const std::array<double,6>& observation) {
    return std::accumulate(observation.begin()+2,observation.end(),0.);
}

// Recover V div(w) from the production momentum rows. With the same current
// geometry and affine u_i = C_i x_i in both evaluations, the change in row a,i
// is -rho V C_i (sum_b w_bi + w_ai)/20. Contracting with grad(N_a)_i/C_i
// removes the common sum because the test gradients add to zero.
double residual_mesh_rate(FsiElementData data,Tet4Ale::State<double> state,
                          const Tet& current,int cell,double oracle_q) {
    for(int a=0;a<4;++a) for(int c=0;c<3;++c)
        state[Tet4Ale::dof(a,c)]=probe_gradient[c]*current[a][c];
    const auto moving=fsi_element_residual(data,state);
    for(int a=0;a<4;++a) for(int c=0;c<3;++c)
        data.previous_mesh[a][c]=state[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)];
    const auto zero_mesh_rate=fsi_element_residual(data,state);
    double contraction=0.;
    for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
        const int row=Tet4Ale::dof(a,c);
        const double gradient=reference_gradients[cell][a][c]/(1.+oracle_q*stretch[c]);
        contraction+=(moving[row]-zero_mesh_rate[row])*gradient/probe_gradient[c];
    }
    return -20.*contraction/data.fluid.density;
}
} // namespace

void verify_stage_gcl() {
    using namespace eonsim;
    double time=0., accepted_q=0.;
    MeshHistory mesh, oracle;
    for(int i=0;i<static_cast<int>(steps.size());++i) {
        const int step=i+1;
        const double h=steps[i], next_time=time+h;
        const double q0=time*time, q1=next_time*next_time, dq=q1-q0;
        const bool alpha=i>0;
        const AlphaStep fluid_map(h,.5,false), mesh_map(h,.5,true);
        const double be_dt=time_derivative(TimeScheme::backward_euler,h,0.).effective_dt;
        const double fluid_dt=alpha?fluid_map.effective_dt():be_dt;
        const double mesh_dt=alpha?mesh_map.displacement_dt():be_dt;
        const double stage_q=accepted_q+(alpha?fluid_map.p.alpha_f:1.)*(q1-accepted_q);
        const double end_q=alpha?fluid_map.endpoint(accepted_q,stage_q):stage_q;
        const double mesh_ref=alpha?
            mesh_map.displacement_reference(accepted_q,mesh.velocity,mesh.acceleration):accepted_q;
        const double stage_rate=(stage_q-mesh_ref)/mesh_dt;
        const double oracle_q=q0+(alpha?2./3:1.)*dq;
        const double oracle_rate=analytic_stage_rate(oracle,dq,h,alpha);
        check_close("accepted displacement coefficient",step,-1,end_q,q1);

        std::array<double,2> shared_stage{}, shared_sweep{};
        for(int cell=0;cell<static_cast<int>(cells.size());++cell) {
            Tet reference{}, motion{}, stage_w{}, chord_w{};
            for(int a=0;a<4;++a) {
                reference[a]=nodes[cells[cell][a]];
                for(int c=0;c<3;++c) {
                    motion[a][c]=stretch[c]*reference[a][c]+translation[c];
                    stage_w[a][c]=stage_rate*motion[a][c];
                    chord_w[a][c]=(end_q-accepted_q)/h*motion[a][c];
                }
            }
            const auto current=position(reference,motion,stage_q);
            FsiElementData data(reference);
            // Fixed tau=0 isolates Galerkin transport in the momentum contraction.
            data.fluid={1.7,.14,fluid_dt,0.,true};
            data.mesh_dt=mesh_dt;
            Tet4Ale::State<double> state{};
            for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
                state[Tet4Ale::dof(a,c)]=uniform_velocity[c];
                state[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)]=stage_q*motion[a][c];
                data.previous_fluid[Tet4Flow::dof(a,c)]=alpha?
                    fluid_map.reference(uniform_velocity[c],0.):uniform_velocity[c];
                data.previous_mesh[a][c]=mesh_ref*motion[a][c];
            }
            const auto residual=fsi_element_residual(data,state);
            for(int a=0;a<4;++a) for(int c=0;c<Tet4Flow::components;++c)
                check_close("free-stream fluid row",step,cell,residual[Tet4Ale::dof(a,c)],0.);

            const auto stage=fsi_tet_mass_observation(current,stage_w);
            const auto exact_stage=analytic_volume(cell,oracle_q);
            // Differentiate the determinant along the algorithmic stage velocity.
            const double exact_stage_rate=exact_stage.derivative*oracle_rate;
            const double from_residual=residual_mesh_rate(data,state,current,cell,oracle_q);
            check_close("stage volume",step,cell,stage[0],exact_stage.value);
            check_close("stage volume rate from divergence",step,cell,stage[1],exact_stage_rate);
            check_close("stage volume rate from faces",step,cell,outward_flux(stage),exact_stage_rate);
            check_close("stage volume rate from momentum rows",step,cell,from_residual,exact_stage_rate);
            shared_stage[cell]=stage[2];

            // On the straight endpoint chord, w is constant and each signed
            // face area vector is quadratic in chord time. Simpson is exact.
            const auto start=fsi_tet_mass_observation(position(reference,motion,accepted_q),chord_w);
            const auto middle=fsi_tet_mass_observation(position(reference,motion,.5*(accepted_q+end_q)),chord_w);
            const auto end=fsi_tet_mass_observation(position(reference,motion,end_q),chord_w);
            const double sweep=h*(outward_flux(start)+4.*outward_flux(middle)+outward_flux(end))/6.;
            const double delta_volume=analytic_volume(cell,q1).value-analytic_volume(cell,q0).value;
            check_close("interval swept mesh volume",step,cell,sweep,delta_volume);
            shared_sweep[cell]=h*(start[2]+4.*middle[2]+end[2])/6.;

            if(step==2 && !(std::abs(exact_stage_rate-delta_volume/h)>1e-4))
                throw std::runtime_error("First alpha step must distinguish stage volume rate from secant");
            std::cout<<std::setprecision(17)<<"stage_gcl step="<<step<<" cell="<<cell
                     <<" stage_flux="<<outward_flux(stage)<<" stage_rate_from_residual="<<from_residual
                     <<" exact_stage_rate="<<exact_stage_rate<<" mesh_sweep="<<sweep
                     <<" delta_volume="<<delta_volume<<'\n';
        }
        if(!(std::abs(shared_stage[0])>1e-5 && std::abs(shared_sweep[0])>1e-5))
            throw std::runtime_error("Shared face must carry nonzero signed flux and sweep");
        check_close("shared-face stage flux cancellation",step,-1,shared_stage[0]+shared_stage[1],0.);
        check_close("shared-face sweep cancellation",step,-1,shared_sweep[0]+shared_sweep[1],0.);

        mesh={alpha?mesh_map.endpoint(mesh.velocity,stage_rate):stage_rate,
              alpha?mesh_map.endpoint_rate(mesh.velocity,mesh.acceleration,stage_rate):
                  (stage_rate-mesh.velocity)/h};
        accepted_q=end_q;
        time=next_time;
    }
}

#ifndef EONSIM_STAGE_GCL_EMBEDDED
int main() {
    try {
        verify_stage_gcl();
        return 0;
    } catch(const std::exception& error) {
        std::cerr<<"stage_gcl FAIL: "<<error.what()<<'\n';
        return 1;
    }
}
#endif
