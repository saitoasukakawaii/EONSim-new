#include "eonsim/fsi_element.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/fluid_residual.hpp"
#include "eonsim/dual.hpp"
#include "eonsim/action_lanes.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/solid_element.hpp"
#include "eonsim/meshopt_kernels.hpp"
#include <cmath>
#if defined(EONSIM_VMS_PACK4) && EONSIM_VMS_PACK4 && defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
#include "fsi/vms_pack4.hpp"
#define EONSIM_USE_VMS_PACK4 1
#elif defined(EONSIM_VMS_CROSSCHECK) && EONSIM_VMS_CROSSCHECK
#error "VMS cross-check requires the four-column kernel and an AVX2 target"
#endif
namespace eonsim {
FsiElementData::FsiElementData(const Tet4Topology::Nodal<Point>& coordinates)
    :reference(coordinates),reference_geometry(tet4_geometry(reference)),
     mesh_stiffness(poisson_element(reference_geometry,1,0).stiffness) {}
namespace {
Tet4Scalar::Matrix<double> checked_mesh_diffusion(const Tet4Geometry& g,
        const Space3::Tensor<double>& metric,double coefficient) {
    meshopt::validate_metric(metric);
    if(!(coefficient>0)||!std::isfinite(coefficient))
        throw std::invalid_argument("FSI mesh diffusion coefficient must be positive and finite");
    return meshopt::scalar_tensor_diffusion(g,metric,coefficient);
}
}
FsiElementData::FsiElementData(const Tet4Topology::Nodal<Point>& coordinates,
        const Space3::Tensor<double>& metric,double coefficient)
    :reference(coordinates),reference_geometry(tet4_geometry(reference)),
     mesh_stiffness(checked_mesh_diffusion(reference_geometry,metric,coefficient)) {}
FsiStepMeshElasticity::FsiStepMeshElasticity(const Tet4Topology::Nodal<Point>& reference,
    const Tet4Vector::State<double>& accepted,double poisson):accepted_displacement(accepted) {
    if(!(poisson>-1&&poisson<.5)) throw std::runtime_error("Invalid FSI mesh elasticity Poisson ratio");
    auto coordinates=reference;
    for(int k=0;k<Tet4Vector::dofs;++k)
        coordinates[Tet4Vector::node(k)][Tet4Vector::component(k)]+=accepted[k];
    const auto g=tet4_geometry(coordinates);
    const double lambda=poisson/((1+poisson)*(1-2*poisson));
    const double mu=.5/(1+poisson);
    // svFSI MESH.f uses the four Tet4 reference weights (1/24 each).
    // The accepted geometry supplies physical gradients only.
    constexpr double weight=1./Tet4Topology::jacobian_scale;
    gradients=g.gradients;
    weighted_lambda=weight*lambda;
    weighted_mu=weight*mu;
    stiffness=meshopt::elasticity(g,lambda,mu,weight);
}
FsiStepMeshHyperelastic::FsiStepMeshHyperelastic(const Tet4Topology::Nodal<Point>& reference,
    const Tet4Vector::State<double>& accepted,double poisson,double power,double floor)
    :accepted_displacement(accepted),weight_power(power) {
    if(!(poisson>=0&&poisson<.49)||!(power>=0&&power<=2)||!(floor>0&&floor<=1))
        throw std::invalid_argument("Invalid FSI nonlinear mesh material");
    auto current=reference;
    for(int a=0;a<4;++a)for(int c=0;c<3;++c)current[a][c]+=accepted[3*a+c];
    accepted_geometry=tet4_geometry(current);
    const double w=std::pow(tet4_geometry(reference).volume/accepted_geometry.volume,power);
    if(!(w>0)||!std::isfinite(w))throw std::runtime_error("Invalid FSI nonlinear mesh stiffening");
    material={w,poisson,floor};
}
namespace {
constexpr int mesh_dof(int k) {
    return Tet4Ale::dof(Tet4Vector::node(k),Tet4Ale::mesh_offset+Tet4Vector::component(k));
}
Tet4Vector::State<double> mesh_components(const Tet4Ale::State<double>& x) {
    Tet4Vector::State<double> d{};
    for(int k=0;k<Tet4Vector::dofs;++k)d[k]=x[mesh_dof(k)];
    return d;
}
Tet4Vector::State<double> mesh_increment(const FsiStepMeshHyperelastic& m,const Tet4Ale::State<double>& x) {
    auto d=mesh_components(x);
    for(int k=0;k<Tet4Vector::dofs;++k)d[k]-=m.accepted_displacement[k];
    return d;
}
constexpr int kinematic_components=2*Space3::dimension;
constexpr int kinematic_dofs=Tet4Topology::nodes*kinematic_components;
constexpr int kinematic_column(int direction) {
    const int component=direction%kinematic_components;
    return Tet4Ale::dof(direction/kinematic_components,
        component<Space3::dimension?component:Tet4Ale::mesh_offset+component-Space3::dimension);
}
struct PressureColumnData {
    double tau=0;
    Point mean_transport{}; // Cell mean of rho (u-w), zero when convection is disabled.
};
// svFSI GETGNN(TET4) takes vertex four as origin. CHECKIEN may exchange
// the first two vertices; this leaves the three gradient dyads unchanged.
// div(u) and the test gradient are constant on Tet4, so the original
// four quadrature contributions use the mean of tauC(q) in fluid_residual.
template<class S>
S svfsi_grad_div(const SimplexGeometry<Tet4Topology,S>& geometry,
    const Tet4Topology::Nodal<Space3::Vector<S>>& relative,double h,double density,double viscosity)
{
    S trace{},square{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        S gij{};
        for(int a=0;a<3;++a) add_product(gij,geometry.gradients[a][i],geometry.gradients[a][j]);
        if(i==j) trace+=gij;
        add_product(square,gij,gij);
    }
    const double nu=viscosity/density;
    const S base=4./(h*h)+36.*nu*nu*square;
    using std::sqrt;
    S mean{};
    for(const auto& point:FluidQuadrature::points) {
        Space3::Vector<S> transport{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) transport[i]+=point.shape[a]*relative[a][i];
        S advection{};
        for(int a=0;a<3;++a) {
            S projection{};
            for(int i=0;i<3;++i) add_product(projection,geometry.gradients[a][i],transport[i]);
            add_product(advection,projection,projection);
        }
        mean+=point.weight*density*sqrt(base+advection)/trace;
    }
    return mean;
}
// Integral mean of the quadratic relative transport speed on an affine P1 cell.
// The four barycentric gradient dyads give the same metric under any vertex order.
// Both coefficients remain functions of the current fluid and ALE Newton unknowns.
template<class S> struct RegularMetric {
    S inverse_tau,trace;
};

template<class S,class RelativeVelocity>
RegularMetric<S> regular_metric(const FsiElementData& data,const SimplexGeometry<Tet4Topology,S>& geometry,
    const RelativeVelocity& relative,const S* sum,double* cached_metric=nullptr) {
    static const double scale=std::cbrt(.25);
    S trace{},square{},advection{};
    for(int i=0;i<Space3::dimension;++i) for(int j=i;j<Space3::dimension;++j) {
        S metric{};
        S transport=sum[i]*sum[j];
        for(int a=0;a<Tet4Topology::nodes;++a) {
            add_product(metric,geometry.gradients[a][i],geometry.gradients[a][j]);
            add_product(transport,relative(a,i),relative(a,j));
        }
        metric=scale*metric;
        if(cached_metric) cached_metric[3*i+j]=cached_metric[3*j+i]=primal(metric);
        const double multiplicity=i==j?1.:2.;
        if(i==j) trace+=metric;
        square+=multiplicity*metric*metric;
        advection+=multiplicity*metric*transport/20.;
    }
    const double frequency=2/data.regular_metric_dt;
    const double nu=data.fluid.viscosity/data.fluid.density;
    using std::sqrt;
    return {data.fluid.density*sqrt(frequency*frequency+advection+36*nu*nu*square),trace};
}

// P1 ALE: the viscous divergence vanishes inside each affine element.
// Use the first three reference coordinates (the fourth node is the origin).
// tau_M, tau_C, tau_B and the subgrid velocity are differentiated at each point.
template<class S,class OldState>
auto residual_vms(const FsiElementData& data,const SimplexGeometry<Tet4Topology,S>& geometry,
                           const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
                           const OldState& old) {
    using std::sqrt;
    const auto& G=geometry.gradients;
    const auto& p=data.fluid;
    const double rho=p.density,nu=p.viscosity/rho,freq=2./data.regular_metric_dt;
    const auto [grad,dp]=fluid_detail::affine_gradients(geometry,fluid);
    S K[3][3]{},div{},trace{},square{};
    for(int i=0;i<3;++i) {
        for(int j=0;j<3;++j){
            for(int a=0;a<3;++a) K[i][j]+=G[a][i]*G[a][j];
            square+=K[i][j]*K[i][j];
        }
        div+=grad[i][i];trace+=K[i][i];
    }
    Tet4Flow::State<S> r{};
    for(int q=0;q<4;++q) {
        double N[4]; S u[3]{},m[3]{},pressure{},advection{},up[3]{},tauB2{};
        for(int a=0;a<4;++a) {
            N[a]=(5.+(a==q?3.:-1.)*sqrt(5.))/20.;
            pressure+=N[a]*fluid[Tet4Flow::dof(a,3)];
            for(int i=0;i<3;++i){
                const int row=Tet4Flow::dof(a,i);
                u[i]+=N[a]*(fluid[row]-mesh_velocity[a][i]);
                m[i]+=(N[a]*rho/p.dt)*(fluid[row]-old[row]);
            }
        }
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            advection+=u[i]*K[i][j]*u[j];
            m[i]+=rho*u[j]*grad[i][j];
        }
        const S inv=rho*sqrt(freq*freq+advection+36.*nu*nu*square);
        const S tc=inv/trace;
        for(int i=0;i<3;++i)up[i]=-(m[i]+dp[i])/inv;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) tauB2+=up[i]*K[i][j]*up[j];
        const S tb=primal(tauB2)>1.e-24?rho/sqrt(tauB2):S{};
        S stress[3][3]{};
        for(int i=0;i<3;++i) {
            S du{};
            for(int j=0;j<3;++j) du+=grad[i][j]*up[j];
            m[i]+=rho*du;
            for(int j=0;j<3;++j){
                stress[i][j]=p.viscosity*(grad[i][j]+grad[j][i])-rho*up[i]*u[j];
                stress[i][j]+=(tb*du-rho*up[i])*up[j];
                if(i==j) stress[i][j]+=tc*div-pressure;
            }
        }
        const S w=geometry.volume*.25;
        for(int a=0;a<4;++a){
            S cont=N[a]*div;
            for(int i=0;i<3;++i) {
                S force=N[a]*m[i];
                for(int j=0;j<3;++j)force+=G[a][j]*stress[i][j];
                r[Tet4Flow::dof(a,i)]+=w*force;
                cont-=G[a][i]*up[i];
            }
            r[Tet4Flow::dof(a,3)]+=w*cont;
        }
    }
    return r;
}

#ifdef EONSIM_USE_VMS_PACK4
// Only the assembled Jacobian has 28 active columns and passive history.
// Directional actions and history derivatives continue to use residual_vms<S>.
auto residual_vms(const FsiElementData& data,const SimplexGeometry<Tet4Topology,vms_pack4::D>& geometry,
                  const Tet4Flow::State<vms_pack4::D>& fluid,
                  const Tet4Topology::Nodal<Space3::Vector<vms_pack4::D>>& mesh_velocity,
                  const Tet4Flow::State<double>& old) {
    const auto packed=vms_pack4::evaluate(data,geometry,fluid,mesh_velocity,old);
#if defined(EONSIM_VMS_CROSSCHECK) && EONSIM_VMS_CROSSCHECK
    const auto ref=residual_vms<>(data,geometry,fluid,mesh_velocity,old);
    const auto check=[](double x,double y) {
        if(!std::isfinite(x)||!std::isfinite(y)||std::abs(x-y)>1.e-12*(1.+std::abs(y)))
            throw std::runtime_error("Four-column VMS residual or tangent differs from Dual<28>");
    };
    for(int i=0;i<Tet4Flow::dofs;++i) {
        check(packed[i].value,ref[i].value);
        for(int k=0;k<Tet4Ale::dofs;++k) check(packed[i].derivative[k],ref[i].derivative[k]);
    }
#endif
    return packed;
}
#endif

template<class S,class OldState>
auto metric_fluid_residual(const FsiElementData& data,const SimplexGeometry<Tet4Topology,S>& geometry,
                           const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
                           double* evaluated_tau,const OldState& old) {
    if(data.residual_vms) return residual_vms(data,geometry,fluid,mesh_velocity,old);
    Tet4Topology::Nodal<Space3::Vector<S>> relative{};
    Space3::Vector<S> sum{};
    if(data.fluid.convection) for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
        relative[a][i]=fluid[Tet4Flow::dof(a,i)]-mesh_velocity[a][i];
        sum[i]+=relative[a][i];
    }
    const auto value=regular_metric(data,geometry,[&](int a,int i)->const S& {return relative[a][i];},sum.data());
    const S tau=1/value.inverse_tau;
    const S grad_div=data.svfsi_grad_div_dt>0?
        svfsi_grad_div(geometry,relative,data.svfsi_grad_div_dt,data.fluid.density,data.fluid.viscosity):
        value.inverse_tau/value.trace;
    if(evaluated_tau) *evaluated_tau=primal(tau);
    return fluid_residual(geometry,data.fluid,fluid,old,mesh_velocity,tau,grad_div);
}

template<class S>
void add_pressure_face_backflow(const FsiElementData& data,const Tet4Ale::State<S>& x,
    const Tet4Flow::State<S>& fluid,const Tet4Topology::Nodal<Space3::Vector<S>>& mesh_velocity,
    Tet4Flow::State<S>& residual)
{
    for(const auto* faces:{&data.inlet_faces,&data.rcr_backflow_faces}) for(const auto& face:*faces) {
        const auto coordinates=[&](int a,int c) {return data.reference[a][c]+x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)];};
        int opposite=0;
        while(opposite==face[0]||opposite==face[1]||opposite==face[2]) ++opposite;
        Space3::Vector<S> ab{},ac{},normal{};
        for(int c=0;c<Space3::dimension;++c) {
            ab[c]=coordinates(face[1],c)-coordinates(face[0],c);
            ac[c]=coordinates(face[2],c)-coordinates(face[0],c);
        }
        S squared_jacobian{};
        double inward=0;
        for(int c=0;c<Space3::dimension;++c) {
            const int j=(c+1)%Space3::dimension,k=(c+2)%Space3::dimension;
            normal[c]=ab[j]*ac[k]-ab[k]*ac[j];
            squared_jacobian+=normal[c]*normal[c];
            inward+=primal(normal[c])*primal(coordinates(opposite,c)-coordinates(face[0],c));
        }
        using std::sqrt;
        const S jacobian=sqrt(squared_jacobian);
        const double orientation=inward>0?-1:1;
        for(auto& value:normal) value=orientation*value/jacobian;

        // BFLUID uses the negative part of the relative normal velocity.
        for(const auto& point:SimplexGauss<Tri3Topology,3>::points) {
            Space3::Vector<S> relative{};
            for(int a=0;a<Tri3Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
                relative[c]+=point.shape[a]*(fluid[Tet4Flow::dof(face[a],c)]-mesh_velocity[face[a]][c]);
            S normal_velocity{};
            for(int c=0;c<Space3::dimension;++c) normal_velocity+=relative[c]*normal[c];
            if(primal(normal_velocity)>=0) continue;
            const S weight=.5*point.weight*jacobian*data.fluid.density*data.backflow_stabilization;
            for(int a=0;a<Tri3Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
                residual[Tet4Flow::dof(face[a],c)]-=weight*point.shape[a]*normal_velocity*relative[c];
        }
    }
}

template<class S>
Tet4Flow::State<S> fluid_ale_residual(const FsiElementData& data,const Tet4Ale::State<S>& x,
                                    const SimplexGeometry<Tet4Topology,S>& geometry,
                                    PressureColumnData* pressure_columns=nullptr)
{
    Tet4Topology::Nodal<Space3::Vector<S>> velocity{};
    Tet4Flow::State<S> fluid{};
    for(int a=0;a<Tet4Topology::nodes;++a) {
        if(data.fluid.convection||data.backflow_stabilization>0) for(int c=0;c<Space3::dimension;++c) {
            velocity[a][c]=(x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)]-data.previous_mesh[a][c])/data.mesh_velocity_dt(a);
            if(pressure_columns&&data.fluid.convection) pressure_columns->mean_transport[c]+=Tet4Topology::mean_weight*data.fluid.density*
                (primal(x[Tet4Ale::dof(a,c)])-primal(velocity[a][c]));
        }
        for(int c=0;c<Tet4Flow::components;++c) fluid[Tet4Flow::dof(a,c)]=x[Tet4Ale::dof(a,c)];
    }
    if(pressure_columns) pressure_columns->tau=data.fluid.tau;
    auto residual=data.regular_metric_dt>0?
        metric_fluid_residual(data,geometry,fluid,velocity,pressure_columns?&pressure_columns->tau:nullptr,data.previous_fluid):
        fluid_residual(geometry,data.fluid,fluid,data.previous_fluid,velocity);
    if(data.backflow_stabilization>0) add_pressure_face_backflow(data,x,fluid,velocity,residual);
    return residual;
}

// Without residual VMS, pressure is affine: neither the fixed nor current-metric
// stabilization depends on p. Integrate its four columns directly, while its
// primal values remain in the AD expression for every velocity/ALE derivative.
template<class Matrix>
void add_pressure_columns(const Tet4Geometry& geometry,const PressureColumnData& coefficients,
                          Matrix& tangent)
{
    for(int a=0;a<Tet4Topology::nodes;++a) {
        const auto& ga=geometry.gradients[a];
        double streamline=0;
        if(coefficients.tau>0) for(int j=0;j<Space3::dimension;++j)
            streamline+=ga[j]*coefficients.mean_transport[j];
        for(int b=0;b<Tet4Topology::nodes;++b) {
            const auto& gb=geometry.gradients[b];
            const int column=Tet4Ale::dof(b,Tet4Flow::pressure);
            for(int i=0;i<Space3::dimension;++i) {
                double value=-geometry.volume*(Tet4Topology::mean_weight*ga[i]);
                if(coefficients.tau>0) value+=geometry.volume*coefficients.tau*streamline*gb[i];
                tangent[Tet4Ale::matrix(Tet4Ale::dof(a,i),column)]=value;
            }
            if(coefficients.tau>0) {
                double pspg=0;
                for(int j=0;j<Space3::dimension;++j) pspg+=coefficients.tau*ga[j]*gb[j];
                tangent[Tet4Ale::matrix(Tet4Ale::dof(a,Tet4Flow::pressure),column)]=geometry.volume*pspg;
            }
        }
    }
}

void add_mesh(const FsiElementData& data,const Tet4Ale::State<double>& x,
              Tet4Ale::State<double>& r,double* tangent)
{
    if(const auto* step=data.step_mesh_hyperelastic) {
        if(data.step_mesh_elasticity)throw std::runtime_error("Conflicting FSI mesh laws");
        const auto e=meshopt::ale_hyperelastic_element(step->accepted_geometry,mesh_increment(*step,x),
                                                      step->material,tangent!=nullptr);
        for(int k=0;k<Tet4Vector::dofs;++k) {
            r[mesh_dof(k)]+=e.residual[k];
            if(tangent)for(int l=0;l<Tet4Vector::dofs;++l)
                tangent[Tet4Ale::matrix(mesh_dof(k),mesh_dof(l))]=e.tangent[Tet4Vector::matrix(k,l)];
        }
        return;
    }
    if(const auto* step=data.step_mesh_elasticity) {
        constexpr auto mesh_dof=[](int k) {
            return Tet4Ale::dof(Tet4Vector::node(k),Tet4Ale::mesh_offset+Tet4Vector::component(k));
        };
        Tet4Vector::State<double> increment;
        for(int k=0;k<Tet4Vector::dofs;++k) increment[k]=x[mesh_dof(k)]-step->accepted_displacement[k];
        for(int k=0;k<Tet4Vector::dofs;++k) for(int l=0;l<Tet4Vector::dofs;++l) {
            const double stiffness=step->stiffness[Tet4Vector::matrix(k,l)];
            r[mesh_dof(k)]+=stiffness*increment[l];
            if(tangent) tangent[Tet4Ale::matrix(mesh_dof(k),mesh_dof(l))]=stiffness;
        }
        return;
    }
    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
        const int row=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
        for(int b=0;b<Tet4Topology::nodes;++b) {
            const int column=Tet4Ale::dof(b,Tet4Ale::mesh_offset+c);
            const double stiffness=data.mesh_stiffness[Tet4Scalar::matrix(a,b)];
            r[row]+=stiffness*x[column];
            if(tangent) tangent[Tet4Ale::matrix(row,column)]=stiffness;
        }
    }
}
void add_inlet_pressure(const FsiElementData& data,const Tet4Topology::Nodal<Point>& current,
                        Tet4Ale::State<double>& r,double* tangent)
{
    for(const auto& face:data.inlet_faces) {
        int opposite=0; while(opposite==face[0]||opposite==face[1]||opposite==face[2]) ++opposite;
        Tri3Topology::Nodal<Point> coordinates{};
        Point ab{},ac{},area_normal{};
        for(int c=0;c<Space3::dimension;++c) {
            for(int a=0;a<Tri3Topology::nodes;++a) coordinates[a][c]=current[face[a]][c];
            ab[c]=current[face[1]][c]-current[face[0]][c]; ac[c]=current[face[2]][c]-current[face[0]][c];
        }
        // Retain current face validity/orientation checks, including at zero load.
        const auto surface=triangle_geometry(coordinates,current[opposite]);
        double orientation=0;
        for(int c=0;c<Space3::dimension;++c) {
            const int j=(c+1)%Space3::dimension,l=(c+2)%Space3::dimension;
            area_normal[c]=(ab[j]*ac[l]-ab[l]*ac[j])/2;
            orientation+=area_normal[c]*surface.normal[c];
        }
        const double sign=orientation>0?1:-1;
        for(int a:face) for(int c=0;c<Space3::dimension;++c)
            r[Tet4Ale::dof(a,c)]+=data.inlet_pressure*sign*area_normal[c]*Tri3Topology::mean_weight;
        if(!tangent) continue;
        // d(ab x ac) = d(ab) x ac + ab x d(ac). Only the nine coordinates
        // on this face contribute; fluid columns and the opposite vertex do not.
        for(int b=0;b<Tri3Topology::nodes;++b) for(int k=0;k<Space3::dimension;++k) {
            const int column=Tet4Ale::dof(face[b],Tet4Ale::mesh_offset+k);
            const double dab=(b==1?1.:0.)-(b==0?1.:0.);
            const double dac=(b==2?1.:0.)-(b==0?1.:0.);
            for(int c=0;c<Space3::dimension;++c) {
                if(k==c) continue;
                const int j=(c+1)%Space3::dimension,l=(c+2)%Space3::dimension;
                const double area_derivative=(dab*(k==j?ac[l]:0.)+dac*(k==l?ab[j]:0.)
                                             -dab*(k==l?ac[j]:0.)-dac*(k==j?ab[l]:0.))/2;
                const double value=data.inlet_pressure*sign*area_derivative*Tri3Topology::mean_weight;
                for(int a:face) tangent[Tet4Ale::matrix(Tet4Ale::dof(a,c),column)]+=value;
            }
        }
    }
}
Tet4Topology::Nodal<Point> current_coordinates(const FsiElementData& data,const Tet4Ale::State<double>& x) {
    if(!(data.svfsi_grad_div_dt>=0)||!std::isfinite(data.svfsi_grad_div_dt)||
       (data.svfsi_grad_div_dt>0&&(!(data.regular_metric_dt>0)||data.residual_vms)))
        throw std::runtime_error("Invalid svFSI grad-div time or incompatible stabilization");
    if(!(data.fluid.dt>0)||!(data.mesh_dt>=0&&data.regular_metric_dt>=0)||!std::isfinite(data.mesh_dt+data.regular_metric_dt)) throw std::runtime_error("FSI requires valid inertia and mesh time coefficients");
    if(data.residual_vms&&(!(data.regular_metric_dt>0)||!data.fluid.convection||!(data.fluid.density>0)))
        throw std::runtime_error("Residual VMS requires transient convective flow with a positive metric step and density");
    auto coordinates=data.reference;
    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) coordinates[a][c]+=x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)];
    return coordinates;
}
Tet4Geometry current_geometry(const FsiElementData& data,const Tet4Topology::Nodal<Point>& coordinates) {
    // The reference geometry is certified by the constructor. An exact
    // coordinate match is safe even when the current mesh speed is nonzero.
    // Never reuse it for a small but nonzero change to the current geometry.
    return coordinates==data.reference?data.reference_geometry:tet4_geometry(coordinates);
}
}
Tet4Ale::State<double> fsi_element_residual(const FsiElementData& data,const Tet4Ale::State<double>& x) {
    const auto coordinates=current_coordinates(data,x);
    const auto fluid=fluid_ale_residual(data,x,current_geometry(data,coordinates));
    Tet4Ale::State<double> result{};
    for(int i=0;i<Tet4Flow::dofs;++i)
        result[Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i))]=fluid[i];
    add_mesh(data,x,result,nullptr);
    add_inlet_pressure(data,coordinates,result,nullptr);
    return result;
}
FsiElementHistory fsi_element_history(const FsiElementData& data,const Tet4Ale::State<double>& x){
    // The same volume and backflow residual expressions as the state kernel.
    // 12 old velocity lanes, 12 reference mesh displacement lanes, one
    // passive-cell tau lane (zero for current-metric stabilization).
    using D=Dual<25>;
    const auto coordinates=current_coordinates(data,x);
    const auto g=current_geometry(data,coordinates);
    SimplexGeometry<Tet4Topology,D> geometry{};geometry.volume=g.volume;
    Tet4Ale::State<D> trial{};Tet4Flow::State<D> fluid{},old{};
    Tet4Topology::Nodal<Space3::Vector<D>> velocity{};
    for(int i=0;i<Tet4Ale::dofs;++i)trial[i]=x[i];
    for(int i=0;i<Tet4Flow::dofs;++i){
        fluid[i]=x[Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i))];old[i]=data.previous_fluid[i];
    }
    for(int a=0;a<4;++a)for(int c=0;c<3;++c){
        geometry.gradients[a][c]=g.gradients[a][c];
        const int lane=3*a+c;
        old[Tet4Flow::dof(a,c)].derivative[lane]=1.;
        if(data.fluid.convection||data.backflow_stabilization>0){
            D previous(data.previous_mesh[a][c]);previous.derivative[12+lane]=1.;
            velocity[a][c]=(trial[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)]-previous)/data.mesh_velocity_dt(a);
        }
    }
    D tau(data.fluid.tau);tau.derivative[24]=1.;
    auto residual=data.regular_metric_dt>0?metric_fluid_residual(data,geometry,fluid,velocity,nullptr,old):
        fluid_residual(geometry,data.fluid,fluid,old,velocity,tau,D(data.fluid.grad_div_viscosity));
    if(data.backflow_stabilization>0)add_pressure_face_backflow(data,trial,fluid,velocity,residual);
    FsiElementHistory out{};
    for(int i=0;i<Tet4Flow::dofs;++i){
        const int row=Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i));
        out.tau[row]=residual[i].derivative[24];
        for(int a=0;a<4;++a)for(int c=0;c<3;++c){
            const int lane=3*a+c;
            out.reference[Tet4Ale::matrix(row,Tet4Ale::dof(a,c))]=residual[i].derivative[lane];
            out.reference[Tet4Ale::matrix(row,Tet4Ale::dof(a,Tet4Ale::mesh_offset+c))]=residual[i].derivative[12+lane];
        }
    }
    if(const auto* step=data.step_mesh_hyperelastic) {
        if(data.step_mesh_elasticity)throw std::runtime_error("Conflicting FSI mesh laws");
        const auto& G=step->accepted_geometry.gradients;
        const auto d=mesh_increment(*step,x);
        const auto e=meshopt::ale_hyperelastic_element(step->accepted_geometry,d,step->material);
        Space3::Tensor<double> F{{1,0,0,0,1,0,0,0,1}};
        for(int a=1;a<4;++a)for(int i=0;i<3;++i)for(int k=0;k<3;++k)
            F[3*i+k]+=(d[3*a+i]-d[i])*G[a][k];
        // R_a = V E P_unit(F) G_a. Vary the accepted coordinate (b,k)
        // at fixed trial position: d log(V E)=(1-power) G_bk,
        // dG_a=-G_ak G_b and dF=-F[:,k] tensor G_b. The last term uses
        // the trial tangent for a displacement -F[:,k] at node b.
        for(int row=0;row<12;++row)for(int b=0;b<4;++b)for(int k=0;k<3;++k) {
            double derivative=(1-step->weight_power)*G[b][k]*e.residual[row]
                              -G[row/3][k]*e.residual[3*b+row%3];
            for(int i=0;i<3;++i)derivative-=e.tangent[Tet4Vector::matrix(row,3*b+i)]*F[3*i+k];
            out.accepted_mesh[Tet4Ale::matrix(mesh_dof(row),mesh_dof(3*b+k))]=derivative;
        }
    }
    // Accepted-geometry mesh elasticity: derivative of K(X+d_n)(d-d_n).
    // Volume quadrature weight is fixed in the production mesh kernel.
    if(const auto* step=data.step_mesh_elasticity){
        Tet4Vector::State<double> increment{};
        for(int i=0;i<12;++i)increment[i]=x[Tet4Ale::dof(i/3,Tet4Ale::mesh_offset+i%3)]-step->accepted_displacement[i];
        for(int b=0;b<4;++b)for(int k=0;k<3;++k){
            Tet4Topology::Nodal<Point> dg{};
            for(int a=0;a<4;++a)for(int j=0;j<3;++j)dg[a][j]=-step->gradients[a][k]*step->gradients[b][j];
            for(int a=0;a<4;++a)for(int i=0;i<3;++i){
                const int row=3*a+i,col=3*b+k;
                double derivative=-step->stiffness[Tet4Vector::matrix(row,col)];
                for(int c=0;c<4;++c)for(int j=0;j<3;++j){
                    const double dK=linear_elastic_stiffness(dg[a],step->gradients[c],i,j,step->weighted_lambda,step->weighted_mu)
                        +linear_elastic_stiffness(step->gradients[a],dg[c],i,j,step->weighted_lambda,step->weighted_mu);
                    derivative+=dK*increment[3*c+j];
                }
                out.accepted_mesh[Tet4Ale::matrix(Tet4Ale::dof(a,Tet4Ale::mesh_offset+i),
                    Tet4Ale::dof(b,Tet4Ale::mesh_offset+k))]=derivative;
            }
        }
    }
    return out;
}
namespace {
// Fixed stabilization, affine Tet4. Write G_a = grad(N_a), U = grad(u),
// c = rho (u-w), s_a = G_a.c and f = rho (u-u_old)/dt + U c. In direction
// d_{bk}, dG_a = -G_ak G_b, dV = V G_bk. With h_b = s_b + rho N_b/dt_b,
// ds_a = -G_ak h_b and df = -U[:,k] h_b. Thus all 12 displacement columns
// use the same P1 moments, including the product of the SUPG test and f.
template<class Output>
void add_ale_columns(const FsiElementData& data,const Tet4Geometry& g,
                     const Tet4Flow::State<double>& fluid,const Tet4Topology::Nodal<Point>& velocity,
                     Output& result) {
    using Cell=Tet4Topology;
    constexpr double mean=Cell::mean_weight,off=Cell::mass_weight(0,1);
    const auto& G=g.gradients;
    const auto& p=data.fluid;
    const double mass=p.density/p.dt;
    const auto [grad,gradp]=fluid_detail::affine_gradients(g,fluid);
    Point sum{};
    Cell::Nodal<Point> transport{},inertia{},projected{},flux{};
    Cell::Nodal<double> speed_factor{},mean_stream{},pressure_flux{};
    Cell::Nodal<Cell::Nodal<double>> stream{},tested_stream{};
    for(int a=0;a<Cell::nodes;++a) {
        if(p.convection) speed_factor[a]=p.density/data.mesh_velocity_dt(a);
        for(int k=0;k<3;++k) {
            const int row=Tet4Flow::dof(a,k);
            if(p.convection) transport[a][k]=p.density*(fluid[row]-velocity[a][k]);
            inertia[a][k]=mass*(fluid[row]-data.previous_fluid[row]);
        }
    }
    for(int a=0;a<Cell::nodes;++a) {
        if(p.convection) fluid_detail::add_convection(inertia[a],transport[a],grad);
        for(int i=0;i<3;++i) sum[i]+=inertia[a][i];
    }
    const double div=grad[0][0]+grad[1][1]+grad[2][2];
    for(int a=0;a<Cell::nodes;++a) {
        double total=0.;
        for(int b=0;b<Cell::nodes;++b) {
            stream[a][b]=volume_dot(G[a],transport[b]);
            total+=stream[a][b];
        }
        mean_stream[a]=mean*total;
        for(int b=0;b<Cell::nodes;++b) tested_stream[a][b]=off*(total+stream[a][b]);
        // The volume residual has no face terms yet. Remove the N_a part
        // to isolate the flux tested with G_a, then include dw/dd_a in SUPG.
        for(int k=0;k<3;++k) {
            for(int i=0;i<3;++i) projected[a][k]+=G[a][i]*grad[i][k];
            const double tested=off*(sum[k]+inertia[a][k]);
            flux[a][k]=result.residual[Tet4Ale::dof(a,k)]-g.volume*tested
                       +g.volume*p.tau*speed_factor[a]*(tested+mean*gradp[k]);
        }
        pressure_flux[a]=result.residual[Tet4Ale::dof(a,3)]-g.volume*mean*div;
    }
    for(int a=0;a<Cell::nodes;++a) for(int b=0;b<Cell::nodes;++b) {
        const double laplace=volume_dot(G[a],G[b]);
        double product=0.;
        for(int c=0;c<Cell::nodes;++c) product+=tested_stream[a][c]*stream[b][c];
        // <N_a h_b> + tau <s_a h_b> + mu G_a.G_b
        const double factor=tested_stream[b][a]+p.tau*product+p.viscosity*laplace
                           +speed_factor[b]*(Cell::mass_weight(a,b)+p.tau*tested_stream[a][b]);
        const double mean_h=mean_stream[b]+mean*speed_factor[b];
        const int column=Tet4Ale::dof(b,Tet4Ale::mesh_offset);
        for(int k=0;k<3;++k) {
            const double shear=p.viscosity*projected[a][k]+p.tau*mean_stream[a]*gradp[k];
            for(int i=0;i<3;++i) {
                const int row=Tet4Ale::dof(a,i);
                result.tangent[Tet4Ale::matrix(row,column+k)]=G[b][k]*result.residual[row]-G[a][k]*flux[b][i]
                    -g.volume*(factor*grad[i][k]+shear*G[b][i]+p.grad_div_viscosity*projected[b][k]*G[a][i]);
            }
            const int row=Tet4Ale::dof(a,3);
            result.tangent[Tet4Ale::matrix(row,column+k)]=G[b][k]*result.residual[row]-G[a][k]*pressure_flux[b]
                -g.volume*(mean*projected[b][k]+p.tau*(mean_h*projected[a][k]+laplace*gradp[k]));
        }
    }
}

// At fixed tau the fluid partials hold current geometry and mesh speed
// constant. Only the full Jacobian needs the additional ALE columns.
template<bool Mesh,class Output>
void add_affine_columns(const FsiElementData& data,const Tet4Ale::State<double>& x,
                        const Tet4Geometry& g,Output& result) {
    Tet4Flow::State<double> fluid;
    Tet4Topology::Nodal<Point> velocity{};
    for(int a=0;a<Tet4Topology::nodes;++a) {
        for(int i=0;i<Tet4Flow::components;++i) fluid[Tet4Flow::dof(a,i)]=x[Tet4Ale::dof(a,i)];
        if(data.fluid.convection) for(int i=0;i<Space3::dimension;++i)
            velocity[a][i]=(x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]-data.previous_mesh[a][i])/data.mesh_velocity_dt(a);
    }
    FluidElement local;
    const auto& p=data.fluid;
    const auto residual=fluid_residual(g,p,fluid,data.previous_fluid,velocity);
    fluid_detail::affine_tangent(local,g,p,fluid,data.previous_fluid,velocity,p.density/p.dt);
    for(int i=0;i<Tet4Flow::dofs;++i) {
        const int row=Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i));
        result.residual[row]=residual[i];
        for(int a=0;a<Tet4Topology::nodes;++a) for(int k=0;k<Tet4Flow::components;++k)
            result.tangent[Tet4Ale::matrix(row,Tet4Ale::dof(a,k))]=local.tangent[Tet4Flow::matrix(i,Tet4Flow::dof(a,k))];
    }
    if constexpr(Mesh) add_ale_columns(data,g,fluid,velocity,result);
}

// Current-metric and backflow laws require the complete chain even at zero relative flux.
template<bool Mesh,bool Vms=false,class Output>
void add_active_columns(const FsiElementData& data,const Tet4Ale::State<double>& x,
                        const Tet4Geometry& g,PressureColumnData& pressure,Output& result)
{
    // Residual VMS is nonlinear in pressure and requires all 28 columns.
    static_assert(!Vms||Mesh);
    constexpr int width=Vms?Tet4Ale::dofs:(Mesh?kinematic_dofs:Tet4Vector::dofs);
    constexpr auto column=[](int lane) {
        if constexpr(Vms) return lane;
        else if constexpr(Mesh) return kinematic_column(lane);
        else return Tet4Ale::dof(Tet4Vector::node(lane),Tet4Vector::component(lane));
    };
    using D=Dual<width>;
    SimplexGeometry<Tet4Topology,D> geometry{};
    geometry.volume.value=g.volume;
    Tet4Ale::State<D> trial{};
    for(int i=0;i<Tet4Ale::dofs;++i) trial[i].value=x[i];
    for(int i=0;i<width;++i) trial[column(i)].derivative[i]=1.;
    for(int b=0;b<Tet4Topology::nodes;++b) for(int j=0;j<Space3::dimension;++j)
        geometry.gradients[b][j].value=g.gradients[b][j];
    // dV/dx_ai = V grad(Na)_i; d grad(Nb)_j/dx_ai = -grad(Nb)_i grad(Na)_j.
    if constexpr(Mesh) for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
        const int lane=Vms?Tet4Ale::dof(a,Tet4Ale::mesh_offset+i):
            a*kinematic_components+Space3::dimension+i;
        geometry.volume.derivative[lane]=g.volume*g.gradients[a][i];
        for(int b=0;b<Tet4Topology::nodes;++b) for(int j=0;j<Space3::dimension;++j)
            geometry.gradients[b][j].derivative[lane]=-g.gradients[b][i]*g.gradients[a][j];
    }
    const auto r=fluid_ale_residual(data,trial,geometry,Vms?nullptr:&pressure);
    for(int i=0;i<Tet4Flow::dofs;++i) {
        const int row=Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i));
        result.residual[row]=r[i].value;
        // One derivative lane per independent tangent column.
#ifdef _OPENMP
#pragma omp simd
#endif
        for(int j=0;j<width;++j) result.tangent[Tet4Ale::matrix(row,column(j))]=r[i].derivative[j];
    }
}

struct BatchOutput {
    Tet4Ale::State<double> residual{};
    double* tangent;
};
template<bool Mesh,class Output>
void assemble_into(const FsiElementData& data,const Tet4Ale::State<double>& x,Output& result) {
    const auto coordinates=current_coordinates(data,x);
    const auto g=current_geometry(data,coordinates);
    PressureColumnData pressure;
    const bool backflow=data.backflow_stabilization>0 &&
        (!data.inlet_faces.empty()||!data.rcr_backflow_faces.empty());
    if(data.residual_vms) {
        add_active_columns<true,true>(data,x,g,pressure,result);
    } else if(data.regular_metric_dt>0 || backflow) {
        add_active_columns<Mesh>(data,x,g,pressure,result);
        add_pressure_columns(g,pressure,result.tangent);
    } else {
        add_affine_columns<Mesh>(data,x,g,result);
    }
    add_mesh(data,x,result.residual,&result.tangent[0]);
    add_inlet_pressure(data,coordinates,result.residual,Mesh?&result.tangent[0]:nullptr);
}
template<bool Mesh>
FsiElementResult assemble_element(const FsiElementData& data,const Tet4Ale::State<double>& x) {
    FsiElementResult result;
    assemble_into<Mesh>(data,x,result);
    return result;
}
} // namespace
Tet4Ale::State<double> fsi_element_into(const FsiElementData& data,const Tet4Ale::State<double>& x,
                                        double* tangent,bool reduced) {
    BatchOutput result{{},tangent};
    // The worker owns one 28 x 28 slab. Fill in place without materializing
    // or copying a second dense tangent on the stack.
#ifdef _OPENMP
#pragma omp simd
#endif
    for(int i=0;i<Tet4Ale::dofs*Tet4Ale::dofs;++i) tangent[i]=0.;
    if(reduced&&!data.residual_vms) assemble_into<false>(data,x,result);
    else assemble_into<true>(data,x,result);
    return result.residual;
}
FsiElementResult fsi_element(const FsiElementData& data,const Tet4Ale::State<double>& x)
{
    return assemble_element<true>(data,x);
}
Tet4Ale::Matrix<double> fsi_element_tangent(const FsiElementData& data,const Tet4Ale::State<double>& x)
{
    return fsi_element(data,x).tangent;
}
FsiElementResult fsi_element_reduced_preconditioner(const FsiElementData& data,const Tet4Ale::State<double>& x)
{
    if(data.residual_vms) return fsi_element(data,x);
    return assemble_element<false>(data,x);
}
Tet4Ale::State<double> fsi_element_action(const FsiElementData& data,
    const Tet4Ale::State<double>& x,const Tet4Ale::State<double>& direction)
{
    using D=Dual<1>;
    const auto coordinates=current_coordinates(data,x);
    const auto g=current_geometry(data,coordinates);
    SimplexGeometry<Tet4Topology,D> geometry{};
    geometry.volume=g.volume;
    Tet4Ale::State<D> trial{};
    for(int i=0;i<Tet4Ale::dofs;++i) {
        trial[i]=x[i]; trial[i].derivative[0]=direction[i];
    }
    for(int b=0;b<Tet4Topology::nodes;++b) for(int j=0;j<Space3::dimension;++j)
        geometry.gradients[b][j]=g.gradients[b][j];
    for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
        const double change=direction[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)];
        geometry.volume.derivative[0]+=g.volume*g.gradients[a][i]*change;
        for(int b=0;b<Tet4Topology::nodes;++b) for(int j=0;j<Space3::dimension;++j)
            geometry.gradients[b][j].derivative[0]-=g.gradients[b][i]*g.gradients[a][j]*change;
    }
    const auto fluid=fluid_ale_residual(data,trial,geometry);
    Tet4Ale::State<double> action{};
    for(int i=0;i<Tet4Flow::dofs;++i)
        action[Tet4Ale::dof(Tet4Flow::node(i),Tet4Flow::component(i))]=fluid[i].derivative[0];
    if(const auto* step=data.step_mesh_hyperelastic) {
        const auto a=meshopt::ale_hyperelastic_action(step->accepted_geometry,mesh_increment(*step,x),
                                                     mesh_components(direction),step->material);
        for(int k=0;k<Tet4Vector::dofs;++k)action[mesh_dof(k)]+=a[k];
    } else if(const auto* step=data.step_mesh_elasticity) {
        for(int k=0;k<Tet4Vector::dofs;++k) for(int l=0;l<Tet4Vector::dofs;++l)
            action[Tet4Ale::dof(Tet4Vector::node(k),Tet4Ale::mesh_offset+Tet4Vector::component(k))]+=
                step->stiffness[Tet4Vector::matrix(k,l)]*direction[Tet4Ale::dof(Tet4Vector::node(l),Tet4Ale::mesh_offset+Tet4Vector::component(l))];
    } else {
        for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
            for(int b=0;b<Tet4Topology::nodes;++b)
                action[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)]+=
                    data.mesh_stiffness[Tet4Scalar::matrix(a,b)]*direction[Tet4Ale::dof(b,Tet4Ale::mesh_offset+c)];
    }
    for(const auto& face:data.inlet_faces) {
        int opposite=0; while(opposite==face[0]||opposite==face[1]||opposite==face[2]) ++opposite;
        Tri3Topology::Nodal<Point> points{};
        Point ab{},ac{},dab{},dac{};
        for(int c=0;c<Space3::dimension;++c) {
            for(int a=0;a<Tri3Topology::nodes;++a) points[a][c]=coordinates[face[a]][c];
            ab[c]=points[1][c]-points[0][c]; ac[c]=points[2][c]-points[0][c];
            dab[c]=direction[Tet4Ale::dof(face[1],Tet4Ale::mesh_offset+c)]-
                   direction[Tet4Ale::dof(face[0],Tet4Ale::mesh_offset+c)];
            dac[c]=direction[Tet4Ale::dof(face[2],Tet4Ale::mesh_offset+c)]-
                   direction[Tet4Ale::dof(face[0],Tet4Ale::mesh_offset+c)];
        }
        const auto surface=triangle_geometry(points,coordinates[opposite]);
        double orientation=0;
        for(int c=0;c<Space3::dimension;++c) {
            const int j=(c+1)%Space3::dimension,k=(c+2)%Space3::dimension;
            orientation+=(ab[j]*ac[k]-ab[k]*ac[j])*surface.normal[c];
        }
        const double factor=data.inlet_pressure*(orientation>0?1.:-1.)*Tri3Topology::mean_weight/2.;
        for(int c=0;c<Space3::dimension;++c) {
            const int j=(c+1)%Space3::dimension,k=(c+2)%Space3::dimension;
            const double change=factor*(dab[j]*ac[k]+ab[j]*dac[k]-dab[k]*ac[j]-ab[k]*dac[j]);
            for(int a:face) action[Tet4Ale::dof(a,c)]+=change;
        }
    }
    return action;
}
namespace {
// Flat coefficient storage permits a bounded SoA transpose without aliasing
// structs as double arrays. No entry stores a nodal Jacobian coefficient.
enum ActionCoefficient : int {
    volume=0,gradient=1,fluid_difference=13,velocity_gradient=29,pressure_gradient=38,
    transport=41,momentum=53,momentum_sum=65,strong=68,supg=71,mean_pressure=80,
    divergence=81,tau=82,grad_div=83,adv_density=84,viscosity=85,mass=86,
    inverse_mesh_dt=87,metric=91,relative=100,relative_sum=112,metric_factor=115,
    inverse_trace=116,trace_factor=117,viscous_metric_factor=118,mesh_stiffness=119
};

template<class S>
Tet4Ale::State<S> cached_fluid_action(const std::array<S,FsiElementLinearization::coefficient_count>& c,
    const Tet4Ale::State<S>& direction,bool elastic_mesh,bool current_metric) {
    std::array<S,12> dg{},dt{},dm{};
    std::array<S,9> du{},dsupg{};
    Space3::Vector<S> dp{},dsum{},dstrong{},drsum{};
    S dv{},ddiv{},dpmean{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        const auto delta=direction[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)];
        dv+=c[volume]*c[gradient+3*a+i]*delta;
        for(int b=0;b<4;++b) for(int j=0;j<3;++j)
            dg[3*b+j]-=c[gradient+3*b+i]*c[gradient+3*a+j]*delta;
    }
    for(int a=0;a<4;++a) {
        dpmean+=.25*direction[Tet4Ale::dof(a,3)];
        for(int j=0;j<3;++j)
            dt[3*a+j]=c[adv_density]*(direction[Tet4Ale::dof(a,j)]-
                c[inverse_mesh_dt+a]*direction[Tet4Ale::dof(a,Tet4Ale::mesh_offset+j)]);
    }
    // Differentiate the same nodal differences as affine_gradients, including
    // the change of geometry. Mean pressure and transport use absolute values.
    for(int a=1;a<4;++a) {
        const S pressure=direction[Tet4Ale::dof(a,3)]-direction[Tet4Ale::dof(0,3)];
        for(int j=0;j<3;++j)
            dp[j]+=pressure*c[gradient+3*a+j]+c[fluid_difference+4*a+3]*dg[3*a+j];
        for(int i=0;i<3;++i) {
            const S velocity=direction[Tet4Ale::dof(a,i)]-direction[Tet4Ale::dof(0,i)];
            for(int j=0;j<3;++j)
                du[3*i+j]+=velocity*c[gradient+3*a+j]+c[fluid_difference+4*a+i]*dg[3*a+j];
        }
    }
    for(int i=0;i<3;++i) ddiv+=du[3*i+i];
    // Fixed-tau cells have no metric derivatives. A mixed SIMD batch
    // evaluates the complete formula, whose fixed lanes carry zero factors.
    S dtau{},dgraddiv{};
    if(current_metric) {
        std::array<S,12> dr{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
            // For Stokes, all cached relative velocities are zero, so the
            // quadratic advection derivative below vanishes as required.
            dr[3*a+i]=direction[Tet4Ale::dof(a,i)]-
                c[inverse_mesh_dt+a]*direction[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)];
            drsum[i]+=dr[3*a+i];
        }
        S dadvection{},dsquare{},dtrace{};
        const double metric_scale=std::cbrt(.25);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            S dmetric{},moment=c[relative_sum+i]*c[relative_sum+j];
            S dmoment=drsum[i]*c[relative_sum+j]+c[relative_sum+i]*drsum[j];
            for(int a=0;a<4;++a) {
                dmetric+=metric_scale*(dg[3*a+i]*c[gradient+3*a+j]+c[gradient+3*a+i]*dg[3*a+j]);
                moment+=c[relative+3*a+i]*c[relative+3*a+j];
                dmoment+=dr[3*a+i]*c[relative+3*a+j]+c[relative+3*a+i]*dr[3*a+j];
            }
            dadvection+=(dmetric*moment+c[metric+3*i+j]*dmoment)/20.;
            dsquare+=2.*c[metric+3*i+j]*dmetric;
            if(i==j) dtrace+=dmetric;
        }
        const S dinverse=c[metric_factor]*(dadvection+c[viscous_metric_factor]*dsquare);
        dtau=(0.-c[tau]*c[tau])*dinverse;
        dgraddiv=c[inverse_trace]*dinverse+c[trace_factor]*dtrace;
    }
    Tet4Ale::State<S> out{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const auto stress=c[viscosity]*(c[velocity_gradient+3*i+j]+c[velocity_gradient+3*j+i]);
        const auto dstress=c[viscosity]*(du[3*i+j]+du[3*j+i]);
        for(int a=0;a<4;++a)
            out[Tet4Ale::dof(a,i)]+=(dv*stress+c[volume]*dstress)*c[gradient+3*a+j]+c[volume]*stress*dg[3*a+j];
    }
    const auto penalty=c[volume]*c[grad_div]*c[divergence];
    const auto dpenalty=dv*c[grad_div]*c[divergence]+c[volume]*(dgraddiv*c[divergence]+c[grad_div]*ddiv);
    for(int a=0;a<4;++a) for(int i=0;i<3;++i)
        out[Tet4Ale::dof(a,i)]+=dpenalty*c[gradient+3*a+i]+penalty*dg[3*a+i];
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        dm[3*a+i]=c[mass]*direction[Tet4Ale::dof(a,i)];
        for(int j=0;j<3;++j)
            dm[3*a+i]+=dt[3*a+j]*c[velocity_gradient+3*i+j]+c[transport+3*a+j]*du[3*i+j];
        dsum[i]+=dm[3*a+i];
    }
    for(int i=0;i<3;++i) dstrong[i]=.25*dsum[i]+dp[i];
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        const auto tested=(c[momentum_sum+i]+c[momentum+3*a+i])/20.;
        const auto dtested=(dsum[i]+dm[3*a+i])/20.;
        out[Tet4Ale::dof(a,i)]+=dv*(tested-c[mean_pressure]*c[gradient+3*a+i])+
            c[volume]*(dtested-dpmean*c[gradient+3*a+i]-c[mean_pressure]*dg[3*a+i]);
        const auto tested_strong=tested+.25*c[pressure_gradient+i];
        const auto dtested_strong=dtested+.25*dp[i];
        for(int j=0;j<3;++j)
            dsupg[3*i+j]+=dt[3*a+j]*tested_strong+c[transport+3*a+j]*dtested_strong;
    }
    for(int a=0;a<4;++a) {
        S continuity=.25*c[divergence],dcontinuity=.25*ddiv;
        for(int j=0;j<3;++j) {
            continuity+=c[tau]*c[gradient+3*a+j]*c[strong+j];
            dcontinuity+=dtau*c[gradient+3*a+j]*c[strong+j]+
                c[tau]*(dg[3*a+j]*c[strong+j]+c[gradient+3*a+j]*dstrong[j]);
        }
        out[Tet4Ale::dof(a,3)]+=dv*continuity+c[volume]*dcontinuity;
        for(int i=0;i<3;++i) {
            S streamline{},dstreamline{};
            for(int j=0;j<3;++j) {
                streamline+=c[gradient+3*a+j]*c[supg+3*i+j];
                dstreamline+=dg[3*a+j]*c[supg+3*i+j]+c[gradient+3*a+j]*dsupg[3*i+j];
            }
            out[Tet4Ale::dof(a,i)]+=(dv*c[tau]+c[volume]*dtau)*streamline+c[volume]*c[tau]*dstreamline;
        }
    }
    if(elastic_mesh) {
        // Gradient and Lamé parameters are frozen on the accepted geometry.
        Space3::Tensor<S> deformation{};
        for(int b=0;b<4;++b) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            deformation[3*i+j]+=direction[Tet4Ale::dof(b,Tet4Ale::mesh_offset+i)]*c[mesh_stiffness+3*b+j];
        const auto dilation=c[mesh_stiffness+12]*(deformation[0]+deformation[4]+deformation[8]);
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            auto stress=c[mesh_stiffness+13]*(deformation[3*i+j]+deformation[3*j+i]);
            if(i==j) stress+=dilation;
            for(int a=0;a<4;++a) out[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]+=stress*c[mesh_stiffness+3*a+j];
        }
    } else {
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int b=0;b<4;++b)
            out[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]+=c[mesh_stiffness+4*a+b]*direction[Tet4Ale::dof(b,Tet4Ale::mesh_offset+i)];
    }
    return out;
}

void cached_face_action(const FsiElementLinearization& cache,const Tet4Ale::State<double>& direction,Tet4Ale::State<double>& out) {
    for(const auto& face:cache.faces) {
        Point dab{},dac{},darea{};
        for(int i=0;i<3;++i) {
            dab[i]=direction[Tet4Ale::dof(face.nodes[1],Tet4Ale::mesh_offset+i)]-direction[Tet4Ale::dof(face.nodes[0],Tet4Ale::mesh_offset+i)];
            dac[i]=direction[Tet4Ale::dof(face.nodes[2],Tet4Ale::mesh_offset+i)]-direction[Tet4Ale::dof(face.nodes[0],Tet4Ale::mesh_offset+i)];
        }
        for(int i=0;i<3;++i) {
            const int j=(i+1)%3,k=(i+2)%3;
            darea[i]=dab[j]*face.edge2[k]+face.edge1[j]*dac[k]-dab[k]*face.edge2[j]-face.edge1[k]*dac[j];
            const double value=face.factor*darea[i];
            for(int a:face.nodes) out[Tet4Ale::dof(a,i)]+=value;
        }
        // The area Jacobian cancels the normalization of the relative normal
        // flux: differentiate (r · (ab × ac)) r on the frozen active set.
        for(const auto& sample:face.backflow) {
            const auto& point=BoundaryQuadrature::points[sample.quadrature];
            Point dr{};
            for(int a=0;a<3;++a) for(int i=0;i<3;++i) {
                const int node=face.nodes[a];
                dr[i]+=point.shape[a]*(direction[Tet4Ale::dof(node,i)]-
                    cache.coefficients[inverse_mesh_dt+node]*direction[Tet4Ale::dof(node,Tet4Ale::mesh_offset+i)]);
            }
            double dflux=0;
            for(int i=0;i<3;++i) dflux+=dr[i]*face.area_vector[i]+sample.relative[i]*darea[i];
            for(int a=0;a<3;++a) for(int i=0;i<3;++i)
                out[Tet4Ale::dof(face.nodes[a],i)]+=face.backflow_factor*point.weight*point.shape[a]*
                    (dflux*sample.relative[i]+sample.flux*dr[i]);
        }
    }
    for(double value:out) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite cached FSI action");
}
}

FsiElementLinearization fsi_prepare_action(const FsiElementData& data,const Tet4Ale::State<double>& x) {
    if(data.svfsi_grad_div_dt>0)
        throw std::runtime_error("svFSI grad-div is unsupported in the partial assembly cache");
    if(data.residual_vms) {
        FsiElementLinearization out;
        out.vms_tangent=std::make_shared<Tet4Ale::Matrix<double>>(fsi_element_tangent(data,x));
        return out;
    }
    const auto coordinates=current_coordinates(data,x);
    const auto g=current_geometry(data,coordinates);
    FsiElementLinearization out;
    auto& c=out.coefficients;
    const auto& p=data.fluid;
    c[volume]=g.volume; c[viscosity]=p.viscosity; c[mass]=p.dt>0?p.density/p.dt:0.;
    c[adv_density]=p.convection?p.density:0.; c[tau]=p.tau; c[grad_div]=p.grad_div_viscosity;
    for(int a=0;a<4;++a) {
        c[inverse_mesh_dt+a]=1./data.mesh_velocity_dt(a);
        c[mean_pressure]+=.25*x[Tet4Ale::dof(a,3)];
        for(int i=0;i<4;++i) c[fluid_difference+4*a+i]=x[Tet4Ale::dof(a,i)]-x[Tet4Ale::dof(0,i)];
        for(int j=0;j<3;++j) {
            c[gradient+3*a+j]=g.gradients[a][j];
            c[pressure_gradient+j]+=c[fluid_difference+4*a+3]*g.gradients[a][j];
            for(int i=0;i<3;++i) c[velocity_gradient+3*i+j]+=c[fluid_difference+4*a+i]*g.gradients[a][j];
            if(p.convection) c[relative+3*a+j]=x[Tet4Ale::dof(a,j)]-
                (x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+j)]-data.previous_mesh[a][j])/data.mesh_velocity_dt(a);
            c[relative_sum+j]+=c[relative+3*a+j];
            c[transport+3*a+j]=p.density*c[relative+3*a+j];
        }
    }
    for(int i=0;i<3;++i) c[divergence]+=c[velocity_gradient+3*i+i];
    if(data.regular_metric_dt>0) {
        const auto value=regular_metric(data,g,[&](int a,int i){return c[relative+3*a+i];},
            c.data()+relative_sum,c.data()+metric);
        const auto inverse=value.inverse_tau,trace=value.trace;
        const double nu=p.viscosity/p.density;
        c[tau]=1./inverse; c[grad_div]=inverse/trace;
        c[metric_factor]=.5*p.density*p.density/inverse;
        c[inverse_trace]=1./trace; c[trace_factor]=-inverse/(trace*trace); c[viscous_metric_factor]=36*nu*nu;
    }
    validate_fluid_coefficients(p,c[tau],c[grad_div]);
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        c[momentum+3*a+i]=c[mass]*(x[Tet4Ale::dof(a,i)]-data.previous_fluid[Tet4Flow::dof(a,i)]);
        for(int j=0;j<3;++j) c[momentum+3*a+i]+=c[transport+3*a+j]*c[velocity_gradient+3*i+j];
        c[momentum_sum+i]+=c[momentum+3*a+i];
    }
    for(int i=0;i<3;++i) c[strong+i]=.25*c[momentum_sum+i]+c[pressure_gradient+i];
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        c[supg+3*i+j]+=c[transport+3*a+j]*((c[momentum_sum+i]+c[momentum+3*a+i])/20.+.25*c[pressure_gradient+i]);
    if(const auto* step=data.step_mesh_hyperelastic) {
        // Old scalar mesh stiffness slots stay zero.
        out.mesh_hyperelastic=std::make_shared<SolidElementLinearization>(
            meshopt::ale_hyperelastic_prepare(step->accepted_geometry,mesh_increment(*step,x),step->material));
    } else if(const auto* step=data.step_mesh_elasticity) {
        out.mesh_elasticity=true;
        for(int a=0;a<4;++a) for(int j=0;j<3;++j) c[mesh_stiffness+3*a+j]=step->gradients[a][j];
        c[mesh_stiffness+12]=step->weighted_lambda;
        c[mesh_stiffness+13]=step->weighted_mu;
    } else for(int i=0;i<16;++i) c[mesh_stiffness+i]=data.mesh_stiffness[i];
    for(const auto* faces:{&data.inlet_faces,&data.rcr_backflow_faces}) for(const auto& nodes:*faces) {
        int opposite=0; while(opposite==nodes[0]||opposite==nodes[1]||opposite==nodes[2]) ++opposite;
        Tri3Topology::Nodal<Point> points{};
        for(int a=0;a<3;++a) points[a]=coordinates[nodes[a]];
        const auto surface=triangle_geometry(points,coordinates[opposite]);
        FsiElementLinearization::Face face{};
        face.nodes=nodes;
        for(int i=0;i<3;++i) {face.edge1[i]=points[1][i]-points[0][i];face.edge2[i]=points[2][i]-points[0][i];}
        double orientation=0;
        for(int i=0;i<3;++i) {
            const int j=(i+1)%3,k=(i+2)%3;
            face.area_vector[i]=face.edge1[j]*face.edge2[k]-face.edge1[k]*face.edge2[j];
            orientation+=face.area_vector[i]*surface.normal[i];
        }
        const double sign=orientation>0?1.:-1.;
        face.factor=faces==&data.inlet_faces?data.inlet_pressure*sign/6.:0.;
        if(data.backflow_stabilization>0) {
            face.backflow_factor=-.5*p.density*data.backflow_stabilization*sign;
            // Use the same raw-edge normalization as add_pressure_face_backflow
            // so that both paths select the same branch at tangential flow.
            double norm2=0;
            for(double component:face.area_vector) norm2+=component*component;
            const double norm=std::sqrt(norm2);
            Point backflow_normal{};
            for(int j=0;j<3;++j) backflow_normal[j]=sign*face.area_vector[j]/norm;
            for(int q=0;q<BoundaryQuadrature::size;++q) {
                FsiElementLinearization::BackflowPoint sample{q,{},0.};
                for(int a=0;a<3;++a) for(int j=0;j<3;++j) {
                    const int node=nodes[a];
                    const double speed=(x[Tet4Ale::dof(node,Tet4Ale::mesh_offset+j)]-data.previous_mesh[node][j])/data.mesh_velocity_dt(node);
                    sample.relative[j]+=BoundaryQuadrature::points[q].shape[a]*(x[Tet4Ale::dof(node,j)]-speed);
                }
                double normal_speed=0;
                for(int j=0;j<3;++j) {
                    normal_speed+=sample.relative[j]*backflow_normal[j];
                    sample.flux+=sample.relative[j]*face.area_vector[j];
                }
                if(normal_speed<0) face.backflow.push_back(sample);
            }
        }
        out.faces.push_back(std::move(face));
    }
    for(double value:c) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite FSI partial assembly coefficient");
    return out;
}

Tet4Ale::State<double> fsi_element_action(const FsiElementLinearization& cache,const Tet4Ale::State<double>& direction) {
    if(cache.vms_tangent) {
        Tet4Ale::State<double> y{};
        for(int i=0;i<Tet4Ale::dofs;++i) for(int j=0;j<Tet4Ale::dofs;++j)
            y[i]+=(*cache.vms_tangent)[Tet4Ale::matrix(i,j)]*direction[j];
        for(double v:y) if(!std::isfinite(v)) throw std::runtime_error("Nonfinite cached VMS action");
        return y;
    }
    // inverse_trace is positive for a current metric and exactly zero otherwise.
    auto out=cached_fluid_action(cache.coefficients,direction,cache.mesh_elasticity,cache.coefficients[inverse_trace]!=0.);
    if(cache.mesh_hyperelastic) {
        const auto a=meshopt::ale_hyperelastic_action(*cache.mesh_hyperelastic,mesh_components(direction));
        for(int k=0;k<Tet4Vector::dofs;++k)out[mesh_dof(k)]+=a[k];
    }
    cached_face_action(cache,direction,out);
    return out;
}

bool fsi_element_action_batch(const FsiElementLinearization* const* data,const Tet4Ale::State<double>* directions,
    Tet4Ale::State<double>* result,std::size_t count) {
    if(count==0||count>ActionLanes::width) throw std::runtime_error("Invalid FSI action batch size");
    // A production mesh uses a single mesh law; heterogeneous library batches
    // retain per-lane semantics when the 16 mesh slots have mixed meanings.
    // Use scalar exact cached actions until nonlinear mesh SIMD is qualified.
    for(std::size_t lane=0;lane<count;++lane)if(data[lane]->vms_tangent||data[lane]->mesh_hyperelastic) {
        for(std::size_t i=0;i<count;++i)result[i]=fsi_element_action(*data[i],directions[i]);
        return false;
    }
    for(std::size_t lane=1;lane<count;++lane) if(data[lane]->mesh_elasticity!=data[0]->mesh_elasticity) {
        for(std::size_t i=0;i<count;++i) result[i]=fsi_element_action(*data[i],directions[i]);
        return false;
    }
    std::array<ActionLanes,FsiElementLinearization::coefficient_count> coefficients;
    Tet4Ale::State<ActionLanes> direction;
    bool current_metric=false;
    for(std::size_t lane=0;lane<count;++lane) current_metric|=data[lane]->coefficients[inverse_trace]!=0.;
    for(std::size_t lane=0;lane<ActionLanes::width;++lane) {
        const auto source=lane<count?lane:0;
        for(std::size_t i=0;i<coefficients.size();++i) coefficients[i].values[lane]=data[source]->coefficients[i];
        for(std::size_t i=0;i<direction.size();++i) direction[i].values[lane]=lane<count?directions[lane][i]:0.;
    }
    const auto out=cached_fluid_action(coefficients,direction,data[0]->mesh_elasticity,current_metric);
    for(std::size_t lane=0;lane<count;++lane) {
        for(std::size_t i=0;i<out.size();++i) result[lane][i]=out[i].values[lane];
        cached_face_action(*data[lane],directions[lane],result[lane]);
    }
    return true;
}

Tet4Ale::Matrix<double> fsi_element_tangent_fd(const FsiElementData& data,const Tet4Ale::State<double>& x)
{
    Tet4Ale::Matrix<double> tangent{};
    for(int c=0;c<Tet4Ale::dofs;++c) {
        const double eps=1e-6*std::max(1.,std::abs(x[c]));
        auto plus=x,minus=x; plus[c]+=eps; minus[c]-=eps;
        const auto rp=fsi_element_residual(data,plus),rm=fsi_element_residual(data,minus);
        for(int r=0;r<Tet4Ale::dofs;++r) tangent[Tet4Ale::matrix(r,c)]=(rp[r]-rm[r])/(2*eps);
    }
    return tangent;
}
}
