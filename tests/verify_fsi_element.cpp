/** @file @brief 全 ALE 局部耦合切线，独立方向扰动覆盖几何/压力面积/网格速度。 */
#include "eonsim/fsi_element.hpp"
#include "eonsim/action_lanes.hpp"
#include "eonsim/fsi.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include "eonsim/reduced_layout.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/dual.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/time_step.hpp"
#include "../src/physics/fsi/rcr_coupling.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
namespace {
using namespace eonsim;
std::array<Rheology,3> test_rheologies() {
    Rheology cy,casson;
    cy.model=ViscosityModel::carreau_yasuda;
    cy.mu0=1.4; cy.mu_inf=.17; cy.lambda=20.; cy.a=1.7; cy.n=.45;
    casson.model=ViscosityModel::casson;
    casson.asymptotic_viscosity=.28; casson.yield_stress=.09; casson.shear_threshold=.001;
    return {Rheology{},cy,casson};
}

// Independent analytic continuations away from the Casson threshold.
template<class T>
T reference_viscosity(const FluidParameters& f,T rate) {
    if(!f.rheology)return f.viscosity;
    const auto& r=*f.rheology;
    if(r.model==ViscosityModel::carreau_yasuda)
        return r.mu_inf+(r.mu0-r.mu_inf)*std::pow(1.+std::pow(r.lambda*rate,r.a),(r.n-1.)/r.a);
    if(r.model==ViscosityModel::casson) {
        if(std::real(rate)<=r.shear_threshold) rate=r.shear_threshold;
        const T root=r.asymptotic_viscosity+r.yield_stress/std::sqrt(rate);
        return root*root;
    }
    return f.viscosity;
}

// Independent volume oracle for positive orientation and nodal mesh time scales.
// Reconstruct the physical P1 basis by cofactors and integrate at four points.
// No production residual, geometry, AD or action enters this calculation.
Tet4Flow::State<double> volume_oracle(const FsiElementData& d,
    const Tet4Ale::State<double>& x,const Tet4Ale::State<double>& v) {
    using Z=std::complex<double>;
    using V=std::array<Z,3>;
    constexpr double h=1e-25;
    const auto dot=[](const V& a,const V& b) {
        return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
    };
    const auto cross=[](const V& a,const V& b) {
        return V{a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    };
    auto value=[&](int a,int i) {
        const auto j=Tet4Ale::dof(a,i);
        return Z(x[j],h*v[j]);
    };
    V edge[3]{},g[4]{},du[3]{},dp{};
    for(int a=0;a<3;++a) for(int i=0;i<3;++i)
        edge[a][i]=d.reference[a+1][i]-d.reference[0][i]+value(a+1,4+i)-value(0,4+i);
    const Z det=dot(edge[0],cross(edge[1],edge[2]));
    if(!(det.real()>0)) throw std::runtime_error("Expected positive oracle volume");
    for(int a=0;a<3;++a) {
        g[a+1]=cross(edge[(a+1)%3],edge[(a+2)%3]);
        for(int i=0;i<3;++i) {
            g[a+1][i]/=det;
            g[0][i]-=g[a+1][i];
        }
    }
    for(int a=0;a<4;++a) for(int j=0;j<3;++j) {
        dp[j]+=value(a,3)*g[a][j];
        for(int i=0;i<3;++i) du[i][j]+=value(a,i)*g[a][j];
    }
    const Z div=du[0][0]+du[1][1]+du[2][2];
    const auto& f=d.fluid;
    Z rate_squared{};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const Z strain=du[i][j]+du[j][i];
        rate_squared+=.5*strain*strain;
    }
    const Z mu=reference_viscosity(f,std::sqrt(rate_squared));
    Z tau=f.tau,grad_div=f.grad_div_viscosity;
    if(d.regular_metric_dt>0) {
        // Integrate projected transport directly, without nodal moment formulas.
        const double scale=std::cbrt(.25);
        Z trace{},square{},transport{};
        for(const auto& normal:g) {
            trace+=scale*dot(normal,normal);
            for(const auto& other:g) {
                const Z entry=scale*dot(normal,other);
                square+=entry*entry;
            }
        }
        for(int q=0;q<4;++q) {
            V relative{};
            for(int a=0;a<4;++a) {
                const double weight=(1.+(a==q?3.:-1.)/std::sqrt(5.))/4.;
                for(int i=0;i<3;++i) {
                    const Z mesh=(value(a,4+i)-d.previous_mesh[a][i])/d.node_mesh_dt[a];
                    relative[i]+=weight*(value(a,i)-mesh);
                }
            }
            for(const auto& normal:g) {
                const Z projection=dot(normal,relative);
                transport+=.25*scale*projection*projection;
            }
        }
        const Z nu=mu/f.density;
        const double frequency=2./d.regular_metric_dt;
        tau=1./(f.density*std::sqrt(frequency*frequency+transport+36.*nu*nu*square));
        grad_div=1./(tau*trace);
    }
    Tet4Flow::State<double> result{};
    for(int q=0;q<4;++q) {
        Z pressure{};
        V b{},m{},strong{};
        auto shape=[q](int a){return (1.+(a==q?3.:-1.)/std::sqrt(5.))/4.;};
        for(int a=0;a<4;++a) {
            pressure+=shape(a)*value(a,3);
            for(int i=0;i<3;++i) {
                const Z w=(value(a,4+i)-d.previous_mesh[a][i])/d.node_mesh_dt[a];
                b[i]+=shape(a)*f.density*(value(a,i)-w);
                m[i]+=shape(a)*f.density*(value(a,i)-d.previous_fluid[Tet4Flow::dof(a,i)])/f.dt;
            }
        }
        for(int i=0;i<3;++i) {
            m[i]+=dot(b,du[i]);
            strong[i]=m[i]+dp[i];
        }
        for(int a=0;a<4;++a) {
            auto add=[&](int i,Z z){result[Tet4Flow::dof(a,i)]+=std::imag(det*z)/(24.*h);};
            add(3,shape(a)*div+tau*dot(g[a],strong));
            for(int i=0;i<3;++i) {
                Z r=shape(a)*m[i]+(grad_div*div-pressure)*g[a][i]
                    +tau*dot(b,g[a])*strong[i];
                for(int j=0;j<3;++j) r+=mu*(du[i][j]+du[j][i])*g[a][j];
                add(i,r);
            }
        }
    }
    return result;
}

bool same_fp(double a,double b) {
    if(std::isnan(a)||std::isnan(b)) return std::isnan(a)&&std::isnan(b);
    return a==b&&(a!=0.||std::signbit(a)==std::signbit(b));
}

template<int Width>
void verify_dual_lanes() {
    using D=Dual<Width>;
    const auto same=[](const D& a,const D& b) {
        if(!same_fp(a.value,b.value)) throw std::runtime_error("Dual primal arithmetic changed");
        for(int i=0;i<Width;++i) if(!same_fp(a.derivative[i],b.derivative[i]))
            throw std::runtime_error("Dual lane arithmetic changed for a passive coefficient or alias");
    };
    D a(1.7),b(.6);
    for(int i=0;i<Width;++i) {
        a.derivative[i]=std::sin(i+.3);
        b.derivative[i]=std::cos(i+.2);
    }
    const auto result=sqrt(a*a+b*b)+a/b;
    const double radius=std::sqrt(a.value*a.value+b.value*b.value);
    // An independent analytic gradient checks the vector lanes and odd-width
    // remainder, instead of accepting two copies of the same Dual expression.
    for(int i=0;i<Width;++i) {
        const double expected=(a.value/radius+1/b.value)*a.derivative[i]
            +(b.value/radius-a.value/(b.value*b.value))*b.derivative[i];
        if(std::abs(result.derivative[i]-expected)>2e-14*(1+std::abs(expected)))
            throw std::runtime_error("SIMD Dual lanes differ from analytic composite derivative");
    }
    auto alias=a;
    alias+=alias;
    same(alias,a+a);
    alias=a;
    alias-=alias;
    same(alias,a-a);
    auto accumulated=a;
    add_product(accumulated,a,b);
    same(accumulated,a+a*b);
    alias=a;add_product(alias,alias,b);same(alias,a+a*b);
    alias=b;add_product(alias,a,alias);same(alias,b+a*b);
    alias=a;add_product(alias,alias,alias);same(alias,a+a*a);

    const double inf=std::numeric_limits<double>::infinity();
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const std::array<double,8> values{{1.3,-.4,0.,-0.,1e-250,inf,-inf,nan}};
    for(double primal:values) for(double coefficient:values) {
        a.value=primal;
        for(int i=0;i<Width;++i) a.derivative[i]=values[i%values.size()];
        const D passive(coefficient);
        // Explicit scalar promotion is the previous implementation. Preserve
        // its Inf/NaN and signed-zero behavior without fast-math assumptions.
        same(a+coefficient,a+passive);
        same(coefficient+a,passive+a);
        same(a-coefficient,a-passive);
        same(coefficient-a,passive-a);
        same(a*coefficient,a*passive);
        same(coefficient*a,passive*a);
        same(a/coefficient,a/passive);
        same(coefficient/a,passive/a);
        same(-a,D{}-a);
        auto sum=a;sum+=coefficient;same(sum,a+passive);
        auto difference=a;difference-=coefficient;same(difference,a-passive);
        alias=a;alias+=alias;same(alias,a+a);
        alias=a;alias-=alias;same(alias,a-a);
        alias=a;add_product(alias,alias,passive);same(alias,a+a*passive);
        alias=a;add_product(alias,passive,alias);same(alias,a+passive*a);
        alias=a;add_product(alias,alias,alias);same(alias,a+a*a);
    }
}

// Compare every velocity, pressure and ALE column, including cross-component
// mesh couplings and the inactive side of the one-sided backflow derivative.
void verify_action_columns(const FsiElementData& cell,const Tet4Ale::State<double>& state,
                          const Tet4Ale::Matrix<double>& jacobian) {
    auto cache=fsi_prepare_action(cell,state);
    const FsiElementLinearization* caches[]{&cache,&cache};
    for(int column=0;column<Tet4Ale::dofs;column+=2) {
        std::array<Tet4Ale::State<double>,2> directions{},batch{};
        directions[0][column]=1.;
        directions[1][column+1]=1.;
        fsi_element_action_batch(caches,directions.data(),batch.data(),2);
        for(int lane=0;lane<2;++lane) {
            const auto direct=fsi_element_action(cell,state,directions[lane]);
            const auto cached=fsi_element_action(cache,directions[lane]);
            for(int row=0;row<Tet4Ale::dofs;++row) {
                const double ref=jacobian[Tet4Ale::matrix(row,column+lane)];
                for(double value:{direct[row],cached[row],batch[lane][row]})
                    if(!(std::abs(value-ref)<3e-12*(1+std::abs(ref))))
                        throw std::runtime_error("Exact FSI action column differs from assembled tangent");
            }
        }
    }
}

void verify_rheology_stabilization() {
    // Prescribe u=(0.7 y, 0, 0.17 z) in the deformed tetrahedron. The mesh
    // velocity has a different gradient and must not enter the shear rate.
    FsiElementData cell({{{0,0,0},{1,0,0},{.1,1,0},{0,.2,1}}});
    cell.fluid={1.7,.14,.053,0.,true,0.};
    cell.node_mesh_dt={.011,.031,.041,.017};
    Tet4Ale::State<double> state{};
    for(int a=0;a<4;++a) {
        for(int i=0;i<3;++i) state[Tet4Ale::dof(a,4+i)]=.01*std::sin(3*a+i+.2);
        state[Tet4Ale::dof(a,0)]=.7*(cell.reference[a][1]+state[Tet4Ale::dof(a,5)]);
        state[Tet4Ale::dof(a,2)]=.17*(cell.reference[a][2]+state[Tet4Ale::dof(a,6)]);
        state[Tet4Ale::dof(a,3)]=.03*a;
    }
    const double rate=std::sqrt(.7*.7+2.*.17*.17);
    for(const auto& law:test_rheologies()) {
        if(law.model==ViscosityModel::constant) continue;
        cell.fluid.rheology=law.variable_ptr();
        for(int mode=-1;mode<3;++mode) {
            cell.regular_metric_dt=mode<0?0.:.073;
            cell.svfsi_grad_div_dt=mode==1?.087:0.;
            cell.residual_vms=mode==2;
            auto frozen=cell;
            frozen.fluid.viscosity=reference_viscosity(cell.fluid,rate);
            frozen.fluid.rheology=nullptr;
            const auto expected=fsi_element_residual(frozen,state);
            const auto actual=fsi_element(cell,state);
            for(int i=0;i<Tet4Ale::dofs;++i)
                if(!(std::abs(actual.residual[i]-expected[i])<2e-12*(1.+std::abs(expected[i]))))
                    throw std::runtime_error("ALE stabilization or stress uses the wrong shear rate");
            const auto fd=fsi_element_tangent_fd(cell,state);
            for(std::size_t i=0;i<fd.size();++i)
                if(!(std::abs(actual.tangent[i]-fd[i])<2e-7*(1.+std::abs(fd[i]))))
                    throw std::runtime_error("Shear-dependent ALE/VMS tangent differs from finite differences");
            // Freezing μ at this state preserves the old-state partials but
            // must not remove dμ/du from the reduced preconditioner.
            const auto history=fsi_element_history(cell,state);
            const auto fixed_history=fsi_element_history(frozen,state);
            const auto reduced=fsi_element_reduced_preconditioner(cell,state);
            for(int i=0;i<Tet4Ale::dofs;++i) for(int j=0;j<Tet4Ale::dofs;++j) {
                const auto k=Tet4Ale::matrix(i,j);
                const double ref=fixed_history.reference[k];
                if(!(std::abs(history.reference[k]-ref)<2e-12*(1.+std::abs(ref))))
                    throw std::runtime_error("ALE shear rate should be independent of the history");
                if(!Tet4Ale::is_mesh(Tet4Ale::component(j)) &&
                   !(std::abs(reduced.tangent[k]-actual.tangent[k])<2e-12*(1.+std::abs(actual.tangent[k]))))
                    throw std::runtime_error("Reduced ALE preconditioner lost a material derivative");
            }
            if(!cell.svfsi_grad_div_dt) {
                verify_action_columns(cell,state,actual.tangent);
                verify_action_columns(cell,{},fsi_element_tangent(cell,{}));
            }
            if(cell.residual_vms) {
                const auto direct=fsi_element_direct_vms(cell,state);
                if(actual.residual!=direct.residual || actual.tangent!=direct.tangent)
                    throw std::runtime_error("Shear-dependent direct VMS and all-column tangents differ");
            }
        }
    }
}

void verify_pressure_face_backflow() {
    const Tet4Topology::Nodal<Point> xyz{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    FsiElementData plain(xyz),corrected(xyz);
    plain.fluid=corrected.fluid={1.,.04,.1,0.,true};
    plain.inlet_faces=corrected.inlet_faces={{0,1,2}};
    plain.inlet_pressure=corrected.inlet_pressure=0;
    corrected.backflow_stabilization=.2;
    for(double normal_speed:{2.,-2.}) {
        Tet4Ale::State<double> state{};
        for(int a=0;a<Tet4Topology::nodes;++a) state[Tet4Ale::dof(a,2)]=normal_speed;
        const auto uncorrected=fsi_element_residual(plain,state);
        const auto with_backflow=fsi_element(corrected,state);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            const bool face_axial=Tet4Ale::node(i)<3&&Tet4Ale::component(i)==2;
            const double expected=normal_speed>0&&face_axial?.2*normal_speed*normal_speed/6:0;
            if(std::abs(with_backflow.residual[i]-uncorrected[i]-expected)>1e-13)
                throw std::runtime_error("Pressure-face backflow sign or quadrature mismatch");
        }
        verify_action_columns(corrected,state,with_backflow.tangent);
        // A nonzero prescribed load elsewhere must never reach a port face.
        auto rcr=corrected;
        rcr.inlet_pressure=123.;
        rcr.rcr_backflow_faces.swap(rcr.inlet_faces);
        const auto port=fsi_element(rcr,state);
        if(port.residual!=with_backflow.residual||port.tangent!=with_backflow.tangent||
           fsi_element_residual(rcr,state)!=fsi_element_residual(corrected,state))
            throw std::runtime_error("RCR backflow changed the pressure load or tangent");
        verify_action_columns(rcr,state,port.tangent);
        const auto reduced=fsi_element_reduced_preconditioner(rcr,state);
        for(int row=0;row<Tet4Ale::dofs;++row)
            for(int col=0;col<Tet4Ale::dofs;++col) if(Tet4Ale::component(col)<Tet4Ale::mesh_offset) {
                const auto entry=Tet4Ale::matrix(row,col);
                if(port.tangent[entry]!=reduced.tangent[entry])
                    throw std::runtime_error("Reduced RCR preconditioner dropped backflow columns");
            }
        const auto finite_difference=fsi_element_tangent_fd(corrected,state);
        double error=0,reference=0;
        for(std::size_t i=0;i<finite_difference.size();++i) {
            error=std::max(error,std::abs(finite_difference[i]-with_backflow.tangent[i]));
            reference=std::max(reference,std::abs(with_backflow.tangent[i]));
        }
        if(error>1e-7*reference) throw std::runtime_error("Pressure-face backflow ALE tangent mismatch");
    }
    // On the unit xy face with r=(1,0,s), outward flux is -s. The
    // tangential load is beta*max(s,0)/6 per node. Its two limiting
    // slopes differ, and the frozen tangent at zero uses the inactive side.
    plain.node_mesh_dt=corrected.node_mesh_dt={.125,.25,.125,.25};
    for(double speed:{-.5,-0x1p-20,0.,0x1p-20,.5}) {
        Tet4Ale::State<double> base{},normal{},tilt{};
        for(int a=0;a<4;++a) {
            base[Tet4Ale::dof(a,0)]=1.;
            base[Tet4Ale::dof(a,2)]=speed;
            normal[Tet4Ale::dof(a,2)]=1.;
        }
        tilt[Tet4Ale::dof(1,Tet4Ale::mesh_offset+2)]=1.;
        const auto cache=fsi_prepare_action(corrected,base);
        for(bool moving:{false,true}) {
            const auto& v=moving?tilt:normal;
            const auto volume=fsi_element_action(plain,base,v);
            const auto direct=fsi_element_action(corrected,base,v);
            const auto cached=fsi_element_action(cache,v);
            for(int row=0;row<Tet4Ale::dofs;++row) {
                const int a=Tet4Ale::node(row),c=Tet4Ale::component(row);
                double expected=0.;
                if(a<3&&speed>0.) {
                    // Tilt changes the outward area vector by e_x and
                    // relative speed by -4*N1. Integrate Na*N1 exactly.
                    const double moment=(a==1?2.:1.)/24.;
                    const double dz=moving?-4.*moment:1./6.;
                    const double flux_change=moving?1./6.-dz:-dz;
                    if(c==0) expected=-.2*flux_change;
                    if(c==2) expected=.2*speed*(dz-flux_change);
                }
                for(double value:{direct[row],cached[row]})
                    if(!(std::abs(value-volume[row]-expected)<=1e-13))
                        throw std::runtime_error("One-sided backflow or moving-area action mismatch");
            }
        }
    }
    // Mixed active/inactive quadrature points, reversed face order, time maps
    // varying across the wall, and boundary backflow with Stokes volume terms.
    corrected.fluid.convection=false;
    corrected.inlet_faces={{2,1,0},{0,1,3}};
    corrected.node_mesh_dt={.05,.08,.07,.09};
    Tet4Ale::State<double> state{};
    for(int a=0;a<4;++a) {
        state[Tet4Ale::dof(a,2)]=a==1?-4.:1.;
        state[Tet4Ale::dof(a,0)]=.2*(1+a);
        state[Tet4Ale::dof(a,Tet4Ale::mesh_offset+1)]=.01*(1+a);
    }
    verify_action_columns(corrected,state,fsi_element_tangent(corrected,state));
    state={};
    state[Tet4Ale::dof(1,0)]=.3; // tangential velocity at zero flux on the xy face
    verify_action_columns(corrected,state,fsi_element_tangent(corrected,state));
}

void verify_step_mesh_elasticity() {
    const Tet4Topology::Nodal<Point> reference{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    const Point lengths{1.5,.75,1.25},translation{.25,-.125,.5};
    // det(J) is 1.40625 here, so physical-volume weighting would fail this check.
    constexpr double weight=4./24.;
    const double shear=.12,dilation=.04;
    for(double nu:{.3,0.}) {
        FsiElementData data(reference);
        data.fluid={1.3,.4,.06,.02,true};
        data.mesh_dt=.032;
        Tet4Vector::State<double> accepted{};
        Tet4Ale::State<double> x{},increment{},direction{};
        for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
            const int row=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
            const double coordinate=lengths[c]*reference[a][c]+translation[c];
            accepted[Tet4Vector::dof(a,c)]=coordinate-reference[a][c];
            x[row]=accepted[Tet4Vector::dof(a,c)];
            data.previous_mesh[a][c]=x[row]-.02*(a+1)*(c+1);
            // Superpose a uniform dilation and simple shear in accepted coordinates.
            increment[row]=dilation*coordinate+(c==0?shear*lengths[1]*reference[a][1]:0);
        }
        const FsiStepMeshElasticity step(reference,accepted,nu);
        data.step_mesh_elasticity=&step;
        const auto at_accepted=fsi_element_residual(data,x);
        for(int k=0;k<Tet4Ale::dofs;++k) {
            if(Tet4Ale::is_mesh(Tet4Ale::component(k))&&at_accepted[k]!=0.)
                throw std::runtime_error("Mesh elasticity must use displacement relative to the accepted endpoint");
            x[k]+=increment[k];
            if(!Tet4Ale::is_mesh(Tet4Ale::component(k))) x[k]=.03*std::cos(k+.2);
            direction[k]=std::sin(k+.3);
        }
        const auto assembled=fsi_element(data,x);
        verify_action_columns(data,x,assembled.tangent);
        const auto reduced=fsi_element_reduced_preconditioner(data,x);
        const auto residual=fsi_element_residual(data,x);
        const double mu=.5/(1+nu),lambda=nu/((1+nu)*(1-2*nu));
        const double normal=(3*lambda+2*mu)*dilation,shear_stress=mu*shear;
        double energy=0;
        for(int a=0;a<Tet4Topology::nodes;++a) {
            Point gradient{};
            for(int c=0;c<Space3::dimension;++c) gradient[c]=(a==0?-1.:a==c+1?1.:0.)/lengths[c];
            const Point expected{
                weight*(normal*gradient[0]+shear_stress*gradient[1]),
                weight*(normal*gradient[1]+shear_stress*gradient[0]),
                weight*normal*gradient[2]
            };
            for(int c=0;c<Space3::dimension;++c) {
                const int row=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
                if(!(std::abs(assembled.residual[row]-expected[c])<1e-14&&
                     assembled.residual[row]==residual[row]&&assembled.residual[row]==reduced.residual[row]))
                    throw std::runtime_error("Incorrect accepted-geometry mesh stress residual");
                energy+=.5*increment[row]*residual[row];
            }
        }
        const double expected_energy=.5*weight*(3*normal*dilation+shear_stress*shear);
        if(!(std::abs(energy-expected_energy)<1e-14))
            throw std::runtime_error("Incorrect step mesh elastic energy");
        const int mesh_x=Tet4Ale::dof(0,Tet4Ale::mesh_offset);
        const int mesh_y=Tet4Ale::dof(1,Tet4Ale::mesh_offset+1);
        if(std::abs(assembled.tangent[Tet4Ale::matrix(mesh_x,mesh_y)])<1e-3)
            throw std::runtime_error("Missing off-component mesh tangent");
        const auto fd=fsi_element_tangent_fd(data,x);
        double error2=0,norm2=0;
        for(int i=0;i<Tet4Ale::dofs;++i) {
            double action=0,fd_action=0;
            for(int j=0;j<Tet4Ale::dofs;++j) {
                const auto slot=Tet4Ale::matrix(i,j);
                action+=assembled.tangent[slot]*direction[j];
                fd_action+=fd[slot]*direction[j];
                const int row=Tet4Ale::component(i),column=Tet4Ale::component(j);
                for(bool pc:{false,true}) {
                    const double value=(pc?reduced:assembled).tangent[slot];
                    if(value!=0.&&!fsi_cell_coupling(row,column,pc,true))
                        throw std::runtime_error("Mesh elasticity tangent entry is missing from the sparse graph");
                    if(Tet4Ale::is_mesh(row)&&Tet4Ale::is_mesh(column)) {
                        if(!fsi_cell_coupling(row,column,pc,true)||
                           fsi_cell_coupling(row,column,pc)!=(row==column)||
                           reduced.tangent[slot]!=assembled.tangent[slot])
                            throw std::runtime_error("Incorrect exact or reduced mesh coupling block");
                    }
                }
            }
            error2+=(action-fd_action)*(action-fd_action);
            norm2+=fd_action*fd_action;
        }
        const double relative=std::sqrt(error2/norm2);
        if(!(relative<2e-8)) throw std::runtime_error("Step mesh elasticity assembled Jv mismatch");
        std::cout<<"step_mesh_elasticity_poisson="<<nu<<" energy="<<energy<<" jv_relative_error="<<relative<<'\n';
    }
}

void verify_assembly_components() {
    // Local slot arithmetic only. The monolithic solver still uses Tet4.
    static_assert(Tet4Ale::dofs==28 && Tet4Elastic::dofs==40);
    static_assert(CoupledLayout<Prism6Topology,true>::structure_offset==7);
    static_assert(CoupledLayout<Hex8Topology,true>::dofs==80);
    const FsiDomains domains{};
    for(int nodes:{4,5,6,8}) {
        const auto fluid=fsi_cell_components(10,&domains,domains.fluid_region,nodes);
        const auto solid=fsi_cell_components(10,&domains,domains.solid_region,nodes);
        if(fluid.dofs()!=7*nodes || solid.dofs()!=3*nodes ||
           fluid.index(nodes-1,6)!=fluid.dofs()-1 || solid.index(nodes-1,9)!=solid.dofs()-1 ||
           fsi_cell_components(10,nullptr,0,nodes).dofs()!=10*nodes)
            throw std::runtime_error("FSI active slots do not span the local node count");
    }
    for(int invalid:{0,7,9}) {
        try { (void)fsi_cell_components(7,nullptr,0,invalid); }
        catch(const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid FSI node count was accepted");
    }
    for(int width:{0,4}) {
        try { (void)FsiCellComponents(7,width,8); }
        catch(const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid FSI structure slot width was accepted");
    }
}

void verify_moving_port_coupling() {
    // A prescribed third velocity contributes to flux but has no free row.
    // The second node's tangential displacement follows a wall velocity.
    constexpr int nc=Tet4Ale::components;
    ReducedLayout layout;
    layout.interface_nodes={false,true,false};
    layout.global.assign(3*nc,-1);
    layout.local.assign(3*nc,-1);
    const int grid=nc+Tet4Ale::mesh_offset;
    layout.global[2]=0;
    layout.global[nc+2]=1;
    layout.global[grid]=2;
    layout.local=layout.global;
    std::vector<double> state(3*nc);
    state[2]=1.;
    state[nc+2]=2.;
    state[2*nc+2]=3.;
    state[grid]=1.;
    const double direction[]={2.,-1.,3.,2.};
    for(double sign:{-1.,1.}) {
        OutletTrace trace;
        trace.normal_axis=2;
        trace.pressure=3;
        trace.moving_faces.push_back({{0,1,2},{2.,0.},{0.,2.*sign}});
        for(bool owner:{false,true}) {
            double residual[4]{},action[4]{};
            int diagonals=0;
            fsi_detail::outlet_residual_entries(layout,trace,&state,4.,owner?7.:0.,
                [&](PetscInt row,double value){residual[row]+=value;});
            fsi_detail::outlet_jacobian_entries(layout,trace,&state,.5,4.,.25,owner,
                [&](PetscInt row,PetscInt column,double value) {
                    if(row==3&&column==3) ++diagonals;
                    action[row]+=value*direction[column];
                });
            // Current edges (3,0),(0,+/-2) give w=+/-1 per node.
            // dx=3/2 gives dw=+/-1/2. Thus d(w*p)=+/-4 and
            // d(w*sum(u))=+/-[1+6/2], including the fixed velocity.
            if(diagonals!=int(owner)||residual[0]!=4.*sign||residual[1]!=4.*sign||
               residual[2]!=0.||residual[3]!=(owner?7.:0.)-6.*sign||
               action[0]!=4.*sign||action[1]!=4.*sign||action[2]!=0.||
               action[3]!=(owner?.5:0.)-4.*sign)
                throw std::runtime_error("Moving RCR flux, traction or owner diagonal mismatch");
        }
    }
}

void verify_planar_area_tangent() {
    // A translated, sheared cap with nonzero normal velocities. Differentiate the
    // signed current area on both outward orientations and all coordinate planes.
    constexpr int nc=Tet4Ale::components;
    double worst=0;
    for(int axis=0;axis<3;++axis) for(int sign:{-1,1}) {
        PlanarOutletFace face{{1,3,0},{1.2,.3},{-.2,static_cast<double>(sign)*.9}};
        std::vector<double> state(4*nc);
        for(int a=0;a<3;++a) for(int t=0;t<2;++t)
            state[nc*face.nodes[a]+Tet4Ale::mesh_offset+(axis+1+t)%3]=1.1+t*.2+.04*a*(a+1+t);
        const auto geometry=face.geometry(state,nc,axis);
        if(sign*geometry.weight<=0) throw std::runtime_error("Incorrect signed moving port area");
        for(int a=0;a<3;++a) for(int t=0;t<2;++t) {
            const auto i=nc*face.nodes[a]+Tet4Ale::mesh_offset+(axis+t+1)%3;
            auto plus=state,minus=state;
            const double eps=1e-6;
            plus[i]+=eps;minus[i]-=eps;
            const double fd=(face.geometry(plus,nc,axis).weight-face.geometry(minus,nc,axis).weight)/(2*eps);
            worst=std::max(worst,std::abs(fd-geometry.gradient[a][t]));
        }
    }
    std::cout<<"moving_RCR_signed_area_derivative_error="<<worst<<'\n';
    if(worst>2e-10) throw std::runtime_error("Moving port geometry tangent differs from finite differences");
}

void verify_mixed_mesh_transport() {
    const Tet4Topology::Nodal<Point> xyz{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    FsiElementData cell(xyz);
    cell.fluid={1.7,.14,.053,0.,true,0.};
    constexpr double h=.013;
    cell.mesh_dt=(8./15)*h;
    cell.node_mesh_dt[0]=cell.node_mesh_dt[2]=(49./96)*h;
    Tet4Ale::State<double> state{};
    state[Tet4Ale::dof(1,0)]=1.; // u=(x,0,0) on the unit tetrahedron.
    const auto stationary=fsi_element_residual(cell,state);
    const std::array<double,4> speed{.4,-.3,.7,.2};
    for(int b=0;b<4;++b) {
        const double q=(b==0||b==2)?49./96:8./15;
        cell.previous_mesh[b][0]=-h*q*speed[b];
    }
    const auto moving=fsi_element_residual(cell,state);
    // Difference of weak x momentum is -rho * integral N_a w_x.
    // For this tetrahedron integral N_a N_b = (1 + delta_ab)/120.
    for(int a=0;a<4;++a) for(int c=0;c<Tet4Ale::components;++c) {
        double expected=0.;
        if(c==0) for(int b=0;b<4;++b)
            expected-=cell.fluid.density*(1.+(a==b))*speed[b]/120.;
        const auto row=Tet4Ale::dof(a,c);
        if(std::abs(moving[row]-stationary[row]-expected)>2e-14)
            throw std::runtime_error("Mixed interface/interior ALE transport moment mismatch");
    }
}

void verify_uniform_flow_mesh_columns() {
    // On a skewed cell, summing absolute field values against gradients can
    // leave spurious momentum even when velocity is uniform and p=0.
    FsiElementData cell({Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}});
    cell.fluid={1000.,.001,.07,1.e-5,true};
    Tet4Ale::State<double> x{};
    for(int a=0;a<4;++a)for(int i=0;i<3;++i)
        x[Tet4Ale::dof(a,i)]=cell.previous_fluid[Tet4Flow::dof(a,i)]=10.*(1+i);
    for(int mode=0;mode<3;++mode) {
        cell.regular_metric_dt=mode?cell.fluid.dt:0.;
        cell.residual_vms=mode==2;
        const auto e=fsi_element(cell,x);
        for(int row=0;row<Tet4Ale::dofs;++row)if(!Tet4Ale::is_mesh(Tet4Ale::component(row))) {
            if(e.residual[row]!=0.)throw std::runtime_error("Uniform ALE flow gained a residual");
            for(int col=0;col<Tet4Ale::dofs;++col)if(Tet4Ale::is_mesh(Tet4Ale::component(col)))
                if(e.tangent[Tet4Ale::matrix(row,col)]!=0.)
                    throw std::runtime_error("Uniform ALE flow depends on mesh displacement");
        }
        verify_action_columns(cell,x,e.tangent);
    }
}

void verify_zero_relative_transport_tangent() {
    // u = w = (x,0,0), p = y, zero inertia. Double each mesh time scale
    // while preserving w. Geometric derivatives cancel in the difference,
    // isolating dw/dd in the convective, SUPG and PSPG terms at zero flux.
    FsiElementData cell({Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}});
    cell.fluid={1.5,.14,.053,.125,true,.3};
    cell.node_mesh_dt={.03125,.0625,.09375,.125};
    Tet4Ale::State<double> x{};
    x[Tet4Ale::dof(1,0)]=cell.previous_fluid[Tet4Flow::dof(1,0)]=1.;
    x[Tet4Ale::dof(2,3)]=1.;
    cell.previous_mesh[1][0]=-cell.node_mesh_dt[1];
    const auto fast=fsi_element(cell,x);
    for(auto& dt:cell.node_mesh_dt) dt*=2;
    cell.previous_mesh[1][0]*=2;
    const auto slow=fsi_element(cell,x);
    if(fast.residual!=slow.residual) throw std::runtime_error("Mesh rate changed with constant relative transport");
    for(int a=0;a<4;++a) for(int b=0;b<4;++b) for(int k=0;k<3;++k) {
        const auto gradient=[a](int i){return a==0?-1.:a==i+1?1.:0.;};
        const double scale=-cell.fluid.density/(6*cell.node_mesh_dt[b]);
        const double stabilized=.25*cell.fluid.tau;
        const std::array<double,4> expected{{k==0?(1.+(a==b))/20.:0.,stabilized*gradient(k),0.,
                                             k==0?stabilized*gradient(0):0.}};
        for(int i=0;i<4;++i) {
            const int index=Tet4Ale::matrix(Tet4Ale::dof(a,i),Tet4Ale::dof(b,Tet4Ale::mesh_offset+k));
            if(!(std::abs(fast.tangent[index]-slow.tangent[index]-scale*expected[i])<2e-14))
                throw std::runtime_error("Missing nodal mesh-speed derivative at zero relative transport");
        }
    }
}

void verify_regular_metric() {
    const Tet4Topology::Nodal<Point> xyz{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    FsiElementData cell(xyz);
    cell.fluid={1.7,.14,.053,0.,true,0.};
    cell.regular_metric_dt=.073;
    Tet4Ale::State<double> x{};
    Tet4Topology::Nodal<Point> rel{};
    for(int a=0;a<4;++a) {
        for(int i=0;i<3;++i) {
            const double u=.12*(a+1)*(i+2)-.44*i;
            const double w=.21*a-.13*i;
            x[Tet4Ale::dof(a,i)]=u;
            x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]=.001*(i+1);
            cell.previous_mesh[a][i]=.001*(i+1)-cell.fluid.dt*w;
            rel[a][i]=u-w;
        }
        x[Tet4Ale::dof(a,Tet4Flow::pressure)]=.17*a;
    }
    // On the unit right tetrahedron G = c (I + 11^T), with eigenvalues c,c,4c.
    // Four symmetric degree-two quadrature points independently integrate the relative transport term.
    const double c=std::cbrt(.25),lo=(5-std::sqrt(5.))/20,hi=1-3*lo;
    double adv=0;
    for(int q=0;q<4;++q) {
        Point v{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) v[i]+=(a==q?hi:lo)*rel[a][i];
        const double sum=v[0]+v[1]+v[2];
        adv+=.25*c*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]+sum*sum);
    }
    auto frozen=cell;
    frozen.regular_metric_dt=0.;
    const double nu=cell.fluid.viscosity/cell.fluid.density;
    const double inv=cell.fluid.density*std::sqrt(4/std::pow(cell.regular_metric_dt,2)+adv+36*nu*nu*18*c*c);
    frozen.fluid.tau=1/inv;
    frozen.fluid.grad_div_viscosity=inv/(6*c);
    const auto expected=fsi_element_residual(frozen,x),actual=fsi_element_residual(cell,x);
    for(int i=0;i<Tet4Ale::dofs;++i) if(std::abs(actual[i]-expected[i])>2e-13)
        throw std::runtime_error("Regular-Tet4 stabilization disagrees with independent quadrature");
    const auto jac=fsi_element_tangent(cell,x);
    std::array<int,4> order{0,1,2,3};
    int positive=0;
    do {
        unsigned inversions=0;
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) inversions+=order[i]>order[j];
        if(inversions%2) continue;
        ++positive;
        auto permuted_xyz=xyz;
        for(int a=0;a<4;++a) permuted_xyz[a]=xyz[order[a]];
        FsiElementData other(permuted_xyz);
        other.fluid=cell.fluid;
        other.regular_metric_dt=cell.regular_metric_dt;
        Tet4Ale::State<double> trial{};
        auto mapped=[&](int i){return Tet4Ale::dof(order[i/Tet4Ale::components],i%Tet4Ale::components);};
        for(int i=0;i<Tet4Ale::dofs;++i) trial[i]=x[mapped(i)];
        for(int a=0;a<4;++a) other.previous_mesh[a]=cell.previous_mesh[order[a]];
        const auto rp=fsi_element_residual(other,trial);
        const auto jp=fsi_element_tangent(other,trial);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            if(std::abs(rp[i]-actual[mapped(i)])>2e-13) throw std::runtime_error("Vertex order changed the metric residual");
            for(int j=0;j<Tet4Ale::dofs;++j)
                if(std::abs(jp[Tet4Ale::matrix(i,j)]-jac[Tet4Ale::matrix(mapped(i),mapped(j))])>2e-12)
                    throw std::runtime_error("Vertex order changed the metric tangent");
        }
    } while(std::next_permutation(order.begin(),order.end()));
    if(positive!=12) throw std::runtime_error("Incomplete Tet4 permutation check");
}

void verify_pressure_columns() {
    FsiElementData data({Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}});
    data.fluid={1.3,.6,.07,.02,true,.7};
    data.inlet_faces={{0,2,3}};
    data.inlet_pressure=1.7;
    Tet4Ale::State<double> x{};
    for(int i=0;i<Tet4Ale::dofs;++i) x[i]=.015*std::sin(i+1);
    for(int i=0;i<Tet4Flow::dofs;++i) data.previous_fluid[i]=.03*std::cos(i+.2);
    for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i)
        data.previous_mesh[a][i]=.002*std::sin(a+i+.1);
    double worst_oracle=0,worst_pressure_fd=0,worst_kinematic_fd=0;
    int pressure_columns=0,kinematic_columns=0;
    for(bool convection:{false,true}) for(double mesh_dt:{0.,.043}) for(int stabilization:{0,1,2}) {
        data.fluid.convection=convection;
        data.mesh_dt=mesh_dt;
        data.fluid.tau=stabilization==0?0.:.02;
        data.regular_metric_dt=stabilization==2?.011:0.;
        const auto element=fsi_element(data,x);
        verify_action_columns(data,x,element.tangent);
        auto coordinates=data.reference;
        Tet4Topology::Nodal<Point> relative{};
        for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
            coordinates[a][i]+=x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)];
            if(convection) relative[a][i]=x[Tet4Ale::dof(a,i)]-
                (x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]-data.previous_mesh[a][i])/
                (mesh_dt>0?mesh_dt:data.fluid.dt);
        }
        const auto geometry=tet4_geometry(coordinates);
        double tau=data.fluid.tau;
        if(stabilization==2) {
            // Independently integrate c^T G c; the production metric uses
            // nodal moments and only the symmetric half of G.
            double metric[3][3]{},trace=0,square=0,advection=0;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                for(int a=0;a<4;++a) metric[i][j]+=std::cbrt(.25)*geometry.gradients[a][i]*geometry.gradients[a][j];
                if(i==j) trace+=metric[i][j];
                square+=metric[i][j]*metric[i][j];
            }
            for(const auto& point:FluidQuadrature::points) {
                Point c{};
                for(int a=0;a<4;++a) for(int i=0;i<3;++i) c[i]+=point.shape[a]*relative[a][i];
                for(int i=0;i<3;++i) for(int j=0;j<3;++j) advection+=point.weight*c[i]*metric[i][j]*c[j];
            }
            const double nu=data.fluid.viscosity/data.fluid.density;
            tau=1/(data.fluid.density*std::sqrt(4/(data.regular_metric_dt*data.regular_metric_dt)+advection+36*nu*nu*square));
            if(!(trace>0)) throw std::runtime_error("Invalid independent current metric");
        }
        // Exact P1 pressure columns: -int(N_b grad N_a) plus the SUPG/PSPG
        // terms. Evaluate the four-point rule independently of the production
        // closed forms int(N_b)=V/4 and int(rho c)=V mean(rho c).
        Tet4Ale::Matrix<double> expected{};
        for(const auto& point:FluidQuadrature::points) {
            Point transport{};
            for(int a=0;a<4;++a) for(int i=0;i<3;++i)
                transport[i]+=point.shape[a]*data.fluid.density*relative[a][i];
            for(int a=0;a<4;++a) {
                double streamline=0;
                for(int i=0;i<3;++i) streamline+=transport[i]*geometry.gradients[a][i];
                for(int b=0;b<4;++b) {
                    const int column=Tet4Ale::dof(b,Tet4Flow::pressure);
                    double pspg=0;
                    for(int i=0;i<3;++i) {
                        expected[Tet4Ale::matrix(Tet4Ale::dof(a,i),column)]+=geometry.volume*point.weight*
                            (-point.shape[b]*geometry.gradients[a][i]+tau*streamline*geometry.gradients[b][i]);
                        pspg+=tau*geometry.gradients[a][i]*geometry.gradients[b][i];
                    }
                    expected[Tet4Ale::matrix(Tet4Ale::dof(a,Tet4Flow::pressure),column)]+=geometry.volume*point.weight*pspg;
                }
            }
        }
        for(int b=0;b<4;++b) for(int i=0;i<Tet4Ale::dofs;++i) {
            const auto slot=Tet4Ale::matrix(i,Tet4Ale::dof(b,Tet4Flow::pressure));
            const double error=std::abs(element.tangent[slot]-expected[slot])/(1+std::abs(expected[slot]));
            if(!std::isfinite(error)||error>2e-13)
                throw std::runtime_error("Pressure column differs from independent exact P1 integration");
            worst_oracle=std::max(worst_oracle,error);
        }
        // Test every basis direction, including each of the four columns
        // removed from AD. A larger pressure perturbation avoids cancellation
        // and is exact because the residual is affine in nodal pressure.
        for(int j=0;j<Tet4Ale::dofs;++j) {
            const bool pressure=Tet4Ale::component(j)==Tet4Flow::pressure;
            const double eps=pressure?.125:2e-7;
            auto plus=x,minus=x; plus[j]+=eps; minus[j]-=eps;
            const auto rp=fsi_element_residual(data,plus),rm=fsi_element_residual(data,minus);
            double error=0,norm=0;
            for(int i=0;i<Tet4Ale::dofs;++i) {
                const double actual=element.tangent[Tet4Ale::matrix(i,j)];
                const double fd=(rp[i]-rm[i])/(2*eps);
                error+=(actual-fd)*(actual-fd); norm+=actual*actual;
            }
            const double relative_error=std::sqrt(error/norm);
            if(!std::isfinite(relative_error)||relative_error>2e-8)
                throw std::runtime_error("Compressed FSI tangent differs from a coordinate finite difference");
            if(pressure) { ++pressure_columns; worst_pressure_fd=std::max(worst_pressure_fd,relative_error); }
            else { ++kinematic_columns; worst_kinematic_fd=std::max(worst_kinematic_fd,relative_error); }
        }
    }
    std::cout<<"pressure_columns="<<pressure_columns<<" pressure_column_oracle_error="<<worst_oracle
             <<" pressure_column_fd_error="<<worst_pressure_fd<<" kinematic_columns="<<kinematic_columns
             <<" kinematic_column_fd_error="<<worst_kinematic_fd<<'\n';
}

void verify_hyperelastic_mesh_block() {
    const Tet4Topology::Nodal<Point> reference{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    Tet4Vector::State<double> accepted{};
    for(int k=0;k<12;++k)accepted[k]=.02*std::sin(k+.4);
    FsiStepMeshHyperelastic step(reference,accepted,.23,.4,.001);
    FsiElementData cell(reference);cell.step_mesh_hyperelastic=&step;
    cell.fluid={1.3,.6,.07,.02,true};cell.mesh_dt=.043;
    Tet4Ale::State<double> x{},direction{};
    for(int i=0;i<Tet4Ale::dofs;++i){x[i]=.018*std::sin(i+.3);direction[i]=.1*std::cos(i+.7);}
    for(int k=0;k<12;++k)x[Tet4Ale::dof(k/3,Tet4Ale::mesh_offset+k%3)]+=accepted[k];
    const auto e=fsi_element(cell,x);
    const auto fd=fsi_element_tangent_fd(cell,x);
    const auto action=fsi_element_action(cell,x,direction);
    const auto cache=fsi_prepare_action(cell,x);
    const auto cached=fsi_element_action(cache,direction);
    const auto reduced=fsi_element_reduced_preconditioner(cell,x);
    const FsiElementLinearization* ptr[]{&cache};
    Tet4Ale::State<double> batch{};
    fsi_element_action_batch(ptr,&direction,&batch,1);
    double error=0,norm=0;
    for(int i=0;i<Tet4Ale::dofs;++i) {
        double jv=0;
        for(int j=0;j<Tet4Ale::dofs;++j) {
            const auto index=Tet4Ale::matrix(i,j);
            const auto v=e.tangent[index];
            const auto diff=v-fd[index];error+=diff*diff;norm+=v*v;
            jv+=v*direction[j];
            if(Tet4Ale::component(i)>=Tet4Ale::mesh_offset) {
                if(std::abs(reduced.tangent[index]-v)>2e-13*(1+std::abs(v)))
                    throw std::runtime_error("Reduced P lost nonlinear mesh coupling");
                if(Tet4Ale::component(j)<Tet4Ale::mesh_offset&&v!=0)
                    throw std::runtime_error("Nonlinear mesh row gained a fluid unknown derivative");
            }
        }
        for(double value:{action[i],cached[i],batch[i]})
            if(!std::isfinite(value)||std::abs(value-jv)>3e-12*(1+std::abs(jv)))
                throw std::runtime_error("Nonlinear FSI mesh action mismatch");
    }
    if(!(std::sqrt(error/norm)<2e-7))throw std::runtime_error("Nonlinear FSI full tangent FD mismatch");

    // Perturb only accepted geometry, holding the trial and ALE time reference
    // fixed. Rebuild the volume-dependent stiffness for every perturbation.
    const auto history=fsi_element_history(cell,x);
    const auto perturb=[&](int j,double delta) {
        auto old=accepted;
        old[j]+=delta;
        FsiStepMeshHyperelastic changed(reference,old,.23,.4,.001);
        auto test=cell;
        test.step_mesh_hyperelastic=&changed;
        return fsi_element_residual(test,x);
    };
    constexpr double h=1.e-6;
    for(int j=0;j<12;++j) {
        const auto plus=perturb(j,h),minus=perturb(j,-h);
        const int col=Tet4Ale::dof(j/3,Tet4Ale::mesh_offset+j%3);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            const double expected=(plus[i]-minus[i])/(2*h);
            const double actual=history.accepted_mesh[Tet4Ale::matrix(i,col)];
            if(!(std::abs(actual-expected)<2e-9*(1+std::abs(expected))))
                throw std::runtime_error("Nonlinear FSI mesh history derivative mismatch");
        }
    }
}
void verify_tensor_mesh_diffusion() {
    const Tet4Topology::Nodal<Point> reference{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}};
    const Space3::Tensor<double> tensor{{3,.4,.2,.4,2,.1,.2,.1,1}};
    constexpr double weight=1.7;
    FsiElementData cell(reference,tensor,weight);
    cell.fluid={1.3,.6,.07,.02,true};
    cell.mesh_dt=.043;
    Tet4Ale::State<double> x{};
    for(int i=0;i<Tet4Ale::dofs;++i)x[i]=.018*std::sin(i+.3);
    const auto e=fsi_element(cell,x);
    // Unit right tetrahedron gradients are known without production geometry.
    const double grad[4][3]={{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}};
    for(int a=0;a<4;++a)for(int c=0;c<3;++c) {
        const int row=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
        double residual=0;
        for(int j=0;j<Tet4Ale::dofs;++j) {
            double expected=0;
            if(Tet4Ale::component(j)==Tet4Ale::mesh_offset+c) {
                for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                    expected+=weight/6*grad[a][i]*tensor[3*i+k]*grad[Tet4Ale::node(j)][k];
            }
            if(std::abs(e.tangent[Tet4Ale::matrix(row,j)]-expected)>2e-14)
                throw std::runtime_error("FSI tensor diffusion tangent oracle mismatch");
            residual+=expected*x[j];
        }
        if(std::abs(e.residual[row]-residual)>2e-14)
            throw std::runtime_error("FSI tensor diffusion residual oracle mismatch");
    }
    verify_action_columns(cell,x,e.tangent);
    const auto fd=fsi_element_tangent_fd(cell,x);
    double num=0,den=0;
    for(std::size_t i=0;i<fd.size();++i) {
        const auto error=fd[i]-e.tangent[i];num+=error*error;den+=e.tangent[i]*e.tangent[i];
    }
    if(!(std::sqrt(num/den)<2e-7))throw std::runtime_error("FSI weighted tensor full tangent FD mismatch");
}
void verify_mesh_and_pressure_blocks() {
    FsiElementData data({Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}});
    data.fluid={1.3,.6,.07,.02,true};
    data.regular_metric_dt=.011;
    data.mesh_dt=.043;
    data.inlet_pressure=1.7;
    Tet4Ale::State<double> state{};
    for(int i=0;i<Tet4Ale::dofs;++i) state[i]=.021*std::sin(i+.3);
    const auto unloaded=fsi_element(data,state);
    // Independent exact stiffness on the unit right tetrahedron; artificial
    // mesh rows must remain constant and have no cross-component/fluid columns.
    const double stiffness[4][4]={{3,-1,-1,-1},{-1,1,0,0},{-1,0,1,0},{-1,0,0,1}};
    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) {
        const int row=Tet4Ale::dof(a,Tet4Ale::mesh_offset+c);
        double expected=0;
        for(int b=0;b<Tet4Topology::nodes;++b)
            expected+=stiffness[a][b]/6*state[Tet4Ale::dof(b,Tet4Ale::mesh_offset+c)];
        if(std::abs(unloaded.residual[row]-expected)>1e-15)
            throw std::runtime_error("Reference mesh residual differs from the exact affine oracle");
        for(int j=0;j<Tet4Ale::dofs;++j) {
            const double value=Tet4Ale::component(j)==Tet4Ale::mesh_offset+c?stiffness[a][Tet4Ale::node(j)]/6:0.;
            if(std::abs(unloaded.tangent[Tet4Ale::matrix(row,j)]-value)>1e-15)
                throw std::runtime_error("Analytical reference mesh block contains an incorrect entry");
        }
    }
    // Independently integrate area*normal in double precision, then perturb it.
    // All 24 face permutations exercise both outward orientation signs; the
    // opposite node and all fluid/mesh-test rows have the appropriate zero block.
    auto pressure_load=[&](const Tet4Ale::State<double>& x) {
        auto coordinates=data.reference;
        for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c)
            coordinates[a][c]+=x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)];
        Tet4Ale::State<double> load{};
        for(const auto& face:data.inlet_faces) {
            int opposite=0; while(opposite==face[0]||opposite==face[1]||opposite==face[2]) ++opposite;
            Tri3Topology::Nodal<Point> points{};
            for(int a=0;a<Tri3Topology::nodes;++a) points[a]=coordinates[face[a]];
            const auto surface=triangle_geometry(points,coordinates[opposite]);
            for(int a:face) for(int c=0;c<Space3::dimension;++c)
                load[Tet4Ale::dof(a,c)]+=data.inlet_pressure*surface.area*surface.normal[c]/3;
        }
        return load;
    };
    double worst=0;
    int permutations=0;
    for(int opposite=0;opposite<Tet4Topology::nodes;++opposite) {
        Tri3Topology::Nodal<int> face{};
        for(int a=0,b=0;a<Tet4Topology::nodes;++a) if(a!=opposite) face[b++]=a;
        do {
            ++permutations;
            data.inlet_faces={face};
            const auto loaded=fsi_element(data,state);
            const auto expected=pressure_load(state);
            for(int i=0;i<Tet4Ale::dofs;++i) {
                const double difference=loaded.residual[i]-unloaded.residual[i]-expected[i];
                if(!std::isfinite(difference)||std::abs(difference)>2e-14)
                    throw std::runtime_error("Pressure face residual differs from independent surface integration");
            }
            for(int j=0;j<Tet4Ale::dofs;++j) {
                auto plus=state,minus=state;
                constexpr double eps=2e-7;
                plus[j]+=eps; minus[j]-=eps;
                const auto rp=pressure_load(plus),rm=pressure_load(minus);
                for(int i=0;i<Tet4Ale::dofs;++i) {
                    const double actual=loaded.tangent[Tet4Ale::matrix(i,j)]-unloaded.tangent[Tet4Ale::matrix(i,j)];
                    const double expected=(rp[i]-rm[i])/(2*eps);
                    if(!std::isfinite(actual+expected)) throw std::runtime_error("Nonfinite pressure-area derivative");
                    worst=std::max(worst,std::abs(actual-expected));
                }
            }
        } while(std::next_permutation(face.begin(),face.end()));
    }
    std::cout<<"pressure_face_permutations="<<permutations<<" pressure_area_derivative_error="<<worst<<'\n';
    if(permutations!=24||!std::isfinite(worst)||worst>2e-9)
        throw std::runtime_error("Analytical pressure-area block differs from independent finite differences");
    // Moving the affine blocks out of Dual must retain both geometry gates.
    data.inlet_faces.clear();
    state[Tet4Ale::dof(3,Tet4Ale::mesh_offset+2)]=-2;
    for(bool tangent:{false,true}) {
        bool rejected=false;
        try { if(tangent) (void)fsi_element(data,state); else (void)fsi_element_residual(data,state); }
        catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Inverted trial geometry was not rejected");
        rejected=false;
        try { (void)fsi_prepare_action(data,state); } catch(const StepRejected&) {rejected=true;}
        if(!rejected) throw std::runtime_error("Inverted partial assembly setup was not rejected");
    }
    state.fill(0);
    data.inlet_faces={{0,0,1}};
    data.inlet_pressure=0;
    for(bool tangent:{false,true}) {
        bool rejected=false;
        try { if(tangent) (void)fsi_element(data,state); else (void)fsi_element_residual(data,state); }
        catch(const StepRejected&) { rejected=true; }
        if(!rejected) throw std::runtime_error("Degenerate pressure face bypassed validation at zero load");
        rejected=false;
        try { (void)fsi_prepare_action(data,state); } catch(const StepRejected&) {rejected=true;}
        if(!rejected) throw std::runtime_error("Partial assembly bypassed degenerate face validation at zero load");
    }
}
}

int main(int argc,char** argv) {
    using namespace eonsim;
    FsiConfig load; load.pressure=2; load.pressure_time=FsiPressureTime{1,4,1};
    for(const auto& sample: {std::pair<double,double>{0,0},{1,3},{2,2},{3,1},{5,3}})
        if(std::abs(fsi_pressure(load,sample.first)-sample.second)>1e-14)
            throw std::runtime_error("FSI pressure startup/period mismatch");
    load.pressure_time->ramp_time=2;
    if(std::abs(fsi_pressure(load,1)-1.5)>1e-14) throw std::runtime_error("FSI pressure ramp midpoint mismatch");
    FsiElementData data({Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}});
    data.inlet_faces={{0,2,3}}; data.fluid={1.3,.6,.07,.02,true}; data.inlet_pressure=fsi_pressure(load,.7);
    Tet4Ale::State<double> x{},direction{};
    for(int i=0;i<Tet4Ale::dofs;++i) { x[i]=.015*std::sin(i+1); direction[i]=std::sin(3*i+.7); }
    for(int i=0;i<Tet4Flow::dofs;++i) data.previous_fluid[i]=.03*std::cos(i+.2);
    for(int a=0;a<Tet4Topology::nodes;++a) for(int c=0;c<Space3::dimension;++c) data.previous_mesh[a][c]=.002*std::sin(a+c+.1);
    if(argc==1) for(const auto& law:test_rheologies()) for(double metric_dt:{0.,.011}) {
        auto cell=data;
        cell.fluid.rheology=law.variable_ptr();
        cell.regular_metric_dt=metric_dt;
        cell.inlet_faces.clear();
        cell.node_mesh_dt={.041,.053,.041,.053};
        cell.fluid.grad_div_viscosity=.17;
        const auto cache=fsi_prepare_action(cell,x);
        const auto assembled=fsi_element(cell,x);
        auto unmoved=x;
        for(int a=0;a<4;++a)for(int i=0;i<3;++i)unmoved[Tet4Ale::dof(a,Tet4Ale::mesh_offset+i)]=0.;
        // Identical current and reference coordinates do not imply zero
        // relative transport, nor do they remove ALE derivative columns.
        verify_action_columns(cell,unmoved,fsi_element_tangent(cell,unmoved));
        for(int field:{3,0,1,2}) {
            auto v=direction;
            for(int a=0;a<4;++a) for(int i=0;i<7;++i)
                if(field && field!=(i<3?1:i==3?2:3)) v[Tet4Ale::dof(a,i)]=0.;
            const auto ref=volume_oracle(cell,x,v);
            const auto direct=fsi_element_action(cell,x,v);
            const auto cached=fsi_element_action(cache,v);
            for(int a=0;a<4;++a) for(int i=0;i<4;++i) {
                const double expected=ref[Tet4Flow::dof(a,i)];
                const auto row=Tet4Ale::dof(a,i);
                double product=0;
                for(int j=0;j<Tet4Ale::dofs;++j) product+=assembled.tangent[Tet4Ale::matrix(row,j)]*v[j];
                for(double observed:{direct[row],cached[row],product})
                    if(!(std::abs(observed-expected)<=3e-13*(1+std::abs(expected))))
                        throw std::runtime_error("ALE volume action differs from independent complex-step quadrature");
            }
        }
    }
    if(argc!=1) {
        const std::string option=argv[1];
        const bool prepare=option=="--prepare-action-samples"||option=="--metric-prepare-action-samples";
        if(argc!=3 || (!prepare&&option!="--kernel-samples"&&option!="--metric-kernel-samples"))
            throw std::runtime_error("Expected a tangent or prepare-action sampling option followed by a count");
        if(option=="--metric-kernel-samples"||option=="--metric-prepare-action-samples") data.regular_metric_dt=.011;
        const std::string count=argv[2];
        std::size_t consumed=0;
        const int samples=std::stoi(count,&consumed);
        if(samples<1 || consumed!=count.size()) throw std::runtime_error("Expected a positive kernel sample count");
        for(bool pressure_face:{false,true}) {
            data.inlet_faces.clear();
            if(pressure_face) data.inlet_faces.push_back({0,2,3});
            double checksum=0;
            auto sample=x;
            const std::clock_t cpu=std::clock();
            const auto start=std::chrono::steady_clock::now();
            for(int iteration=0;iteration<samples;++iteration) {
                sample[0]=x[0]+1e-6*(iteration%97);
                if(prepare) {
                    const auto cache=fsi_prepare_action(data,sample);
                    checksum+=cache.coefficients[static_cast<std::size_t>(iteration)%cache.coefficients.size()];
                } else {
                    const auto jac=fsi_element_tangent(data,sample);
                    checksum+=jac[static_cast<std::size_t>(iteration)%jac.size()];
                }
            }
            const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            const double cpu_seconds=static_cast<double>(std::clock()-cpu)/CLOCKS_PER_SEC;
            std::cout<<std::setprecision(17)<<"pressure_face="<<pressure_face<<" samples="<<samples
                     <<" cpu_seconds="<<cpu_seconds<<" wall_seconds="<<seconds<<" checksum="<<checksum<<'\n';
        }
        return 0;
    }
    // Removing the unused residual evaluation from cache preparation must still
    // reject invalid materials and the effective (fixed or metric) stabilization.
    for(bool metric:{false,true}) {
        auto invalid=data;
        invalid.regular_metric_dt=metric?.011:0.;
        if(metric) invalid.fluid.viscosity=-1.;
        else invalid.fluid.grad_div_viscosity=-1.;
        bool rejected=false;
        try { (void)fsi_prepare_action(invalid,x); } catch(const std::runtime_error&) {rejected=true;}
        if(!rejected) throw std::runtime_error("Partial FSI action accepted invalid fluid coefficients");
    }
    verify_dual_lanes<1>();
    verify_dual_lanes<7>();
    verify_dual_lanes<12>();
    verify_dual_lanes<24>();
    verify_dual_lanes<28>();
    verify_regular_metric();
    {
        const RcrOutlet outlet{2,3.,7.,.25,11.,20.};
        RcrStage r(outlet,20.,.5);
        r.use_endpoint(outlet,20.,2.,.5,.625);
        const double z=.5/(7.*.25),b=1.-std::exp(-z);
        const double pc=20.-9.*b+7.*(2.*b+4.*(1.-b/z)),p1=pc+18.;
        if(std::abs(r.flow(p1)-4.5)>1.e-13||std::abs(r.capacitor_pressure(p1)-pc)>1.e-13||
           std::abs(r.capacitor_rate(p1)-(6.-(pc-11.)/7.)/.25)>1.e-12||
           std::abs(RcrStage::weights(1.e-14)[1]-5.e-15)>1.e-28)
            throw std::runtime_error("Endpoint RCR ramp or small-step weights");
    }
    {
        FsiElementData cell({{{0,0,0},{1,0,0},{.1,1,0},{0,.2,1}}});
        cell.fluid={1.7,.14,.053,0.,true,0.};
        cell.regular_metric_dt=.073;
        cell.residual_vms=true;
        Tet4Ale::State<double> x{};
        for(int i=0;i<Tet4Ale::dofs;++i) x[i]=.04*std::sin(.41*i);
        const auto verify_vms=[&](const Tet4Ale::State<double>& state) {
            const auto assembled=fsi_element(cell,state);
            const auto direct=fsi_element_direct_vms(cell,state);
            if(assembled.residual!=direct.residual||assembled.tangent!=direct.tangent)
                throw std::runtime_error("Direct SIMD VMS differs from all-column seeding");
            const auto scalar=fsi_element_residual(cell,state);
            for(int i=0;i<Tet4Ale::dofs;++i)
                if(!(std::abs(assembled.residual[i]-scalar[i])<1.e-12*(1+std::abs(scalar[i]))))
                    throw std::runtime_error("Assembled VMS residual differs from scalar evaluation");
            // The direct Jv uses one independent AD direction for each column.
            verify_action_columns(cell,state,assembled.tangent);
            return assembled.tangent;
        };
        const auto j=verify_vms(x),fd=fsi_element_tangent_fd(cell,x);
        if(fsi_element_reduced_preconditioner(cell,x).tangent!=j)
            throw std::runtime_error("Residual VMS must retain all pressure and ALE columns");
        for(std::size_t i=0;i<j.size();++i)
            if(!(std::abs(j[i]-fd[i])<2e-7*(1+std::abs(j[i]))))
                throw std::runtime_error("Residual VMS derivative differs from finite differences");
        verify_vms({}); // Vanishing subgrid velocity disables tau_B and its derivative.
        cell.node_mesh_dt={.011,.031,.041,.017};
        cell.backflow_stabilization=.2;
        cell.inlet_faces={{0,1,2}};
        cell.rcr_backflow_faces={{0,1,3}};
        for(int a=0;a<4;++a) for(int c=0;c<3;++c) {
            cell.previous_fluid[Tet4Flow::dof(a,c)]=.02*(a-c);
            cell.previous_mesh[a][c]=x[Tet4Ale::dof(a,Tet4Ale::mesh_offset+c)]+.001*(a+c+1);
        }
        verify_vms(x); // Nonzero passive history and mixed wall/interior mesh rates.
    }
    verify_rheology_stabilization();
    verify_mixed_mesh_transport();
    verify_uniform_flow_mesh_columns();
    verify_zero_relative_transport_tangent();
    verify_pressure_columns();
    verify_assembly_components();
    verify_moving_port_coupling();
    verify_planar_area_tangent();
    verify_mesh_and_pressure_blocks();
    verify_tensor_mesh_diffusion();
    verify_hyperelastic_mesh_block();
    verify_pressure_face_backflow();
    verify_step_mesh_elasticity();
    const auto laws=test_rheologies();
    for(bool mixed_rheology:{false,true}) {
        constexpr auto width=ActionLanes::width;
        std::array<FsiElementLinearization,width+3> caches;
        std::array<Tet4Ale::State<double>,width+3> changes{},oracle{};
        for(std::size_t k=0;k<caches.size();++k) {
            auto cell=data;
            cell.fluid.convection=k%2; cell.fluid.viscosity+=.1*k;
            if(mixed_rheology) cell.fluid.rheology=laws[(k+k/3)%3].variable_ptr();
            cell.regular_metric_dt=k%3==0?.019:0.; cell.mesh_dt=.021+.002*k;
            cell.node_mesh_dt[1]=.031; cell.node_mesh_dt[3]=.027;
            cell.fluid.tau=k%3==1?0.:.02;
            cell.inlet_faces=k%2?std::vector<Tri3Topology::Nodal<int>>{{0,3,2}}:std::vector<Tri3Topology::Nodal<int>>{};
            auto state=x;
            for(int i=0;i<Tet4Ale::dofs;++i) {state[i]+=.002*std::cos(i+k);changes[k][i]=std::sin(2*i+.13*k);}
            caches[k]=fsi_prepare_action(cell,state);
            const auto tangent=fsi_element_tangent(cell,state);
            for(int i=0;i<Tet4Ale::dofs;++i) for(int j=0;j<Tet4Ale::dofs;++j)
                oracle[k][i]+=tangent[Tet4Ale::matrix(i,j)]*changes[k][j];
        }
        for(std::size_t start=0;start<caches.size();start+=width)
        for(std::size_t count=1;count<=std::min(width,caches.size()-start);++count) {
            std::array<const FsiElementLinearization*,width> pointers{};
            std::array<Tet4Ale::State<double>,width> output{};
            for(std::size_t k=0;k<count;++k) pointers[k]=&caches[start+k];
            if(!fsi_element_action_batch(pointers.data(),changes.data()+start,output.data(),count))
                throw std::runtime_error("Expected packed FSI action");
            for(std::size_t k=0;k<count;++k) for(int i=0;i<Tet4Ale::dofs;++i)
                if(!std::isfinite(output[k][i])||std::abs(output[k][i]-oracle[start+k][i])>3e-12*(1+std::abs(oracle[start+k][i])))
                    throw std::runtime_error("SoA FSI lanes/tail disagree with independent full tangents");
        }
        if(!mixed_rheology) std::cout<<"fsi_partial_assembly mixed_cells="<<caches.size()<<" pack_width="<<width
                 <<" simd_tail=3 reference=full_tangent passed\n";
    }
    for(bool convection:{false,true}) for(bool pressure_face:{false,true})
    for(double mesh_dt:{0.,.043}) for(auto [gd,metric_dt]:{std::pair{0.,0.},std::pair{.7,0.},std::pair{0.,.011}}) {
    data.fluid.convection=convection;
    data.inlet_faces.clear();
    if(pressure_face) data.inlet_faces.push_back({0,2,3});
    data.regular_metric_dt=metric_dt;
    data.fluid.grad_div_viscosity=gd;
    data.mesh_dt=mesh_dt;
    // The fused value must agree with the independent double evaluation on a
    // deformed cell, including metric coefficients and moving pressure faces.
    // Directional differences below check the derivative of that double path.
    const auto element=fsi_element(data,x);
    const auto expected=fsi_element_residual(data,x);
    if(convection&&metric_dt==0) {
        // With frozen state and geometry the residual is exactly affine in tau.
        auto off=data,on=data;
        off.fluid.tau=0.;
        on.fluid.tau=.125;
        const auto derivative=fsi_element_history(off,x).tau;
        const auto r0=fsi_element_residual(off,x),r1=fsi_element_residual(on,x);
        for(int i=0;i<Tet4Ale::dofs;++i) {
            const double slope=(r1[i]-r0[i])/on.fluid.tau;
            if(!std::isfinite(derivative[i])||std::abs(derivative[i]-slope)>2e-12*(1+std::abs(slope)))
                throw std::runtime_error("Incorrect FSI stabilization sensitivity at zero tau");
        }
    }
    for(int i=0;i<Tet4Ale::dofs;++i)
        if(!std::isfinite(element.residual[i]) || std::abs(element.residual[i]-expected[i])>2e-13*(1+std::abs(expected[i])))
            throw std::runtime_error("Fused FSI residual differs from the double evaluation");
    const auto& jac=element.tangent;
    const auto reduced=fsi_element_reduced_preconditioner(data,x);
    const auto cache=fsi_prepare_action(data,x);
    for(int i=0;i<Tet4Ale::dofs;++i) {
        if(std::abs(reduced.residual[i]-element.residual[i])>2e-13*(1+std::abs(element.residual[i])))
            throw std::runtime_error("Reduced P changed the physical residual");
        for(int j=0;j<Tet4Ale::dofs;++j) {
            const double retained=fsi_cell_coupling(Tet4Ale::component(i),Tet4Ale::component(j),true)?jac[Tet4Ale::matrix(i,j)]:0.;
            if(std::abs(reduced.tangent[Tet4Ale::matrix(i,j)]-retained)>3e-13*(1+std::abs(retained)))
                throw std::runtime_error("Reduced P must retain u/p/mesh blocks and omit only fluid/ALE columns");
        }
    }
    // Isolate pressure from velocity. Retain the combined check below.
    for (int input=0;input<3;++input) {
        const auto field_of=[](int index) {
            const int c=Tet4Ale::component(index);
            return Tet4Ale::is_mesh(c)?2:(c==Tet4Ale::pressure?1:0);
        };
        for (double h : {2e-6,2e-7,2e-8}) {
            auto hi=x,lo=x;
            for (int j=0;j<Tet4Ale::dofs;++j) if (field_of(j)==input) {
                hi[j]+=h*direction[j];
                lo[j]-=h*direction[j];
            }
            const auto rp=fsi_element_residual(data,hi),rm=fsi_element_residual(data,lo);
            std::array<double,3> err{},scale{};
            for (int i=0;i<Tet4Ale::dofs;++i) {
                double action=0;
                for (int j=0;j<Tet4Ale::dofs;++j) if (field_of(j)==input)
                    action+=jac[Tet4Ale::matrix(i,j)]*direction[j];
                const double diff=(rp[i]-rm[i])/(2*h)-action;
                const int row=field_of(i);
                err[row]+=diff*diff;
                scale[row]+=action*action;
            }
            for (int row=0;row<3;++row) {
                const double defect=std::sqrt(err[row])/(1+std::sqrt(scale[row]));
                std::cout<<"ale_block input="<<input<<" output="<<row<<" h="<<h
                         <<" defect="<<defect<<'\n';
                if (!std::isfinite(defect)||(h==2e-7 && defect>2e-8))
                    throw std::runtime_error("ALE field tangent mismatch");
            }
        }
    }
    for(int field=0;field<2;++field) {
        auto plus=x,minus=x;
        Tet4Ale::State<double> selected_direction{};
        const double eps=2e-7;
        for(int i=0;i<Tet4Ale::dofs;++i) {
            const double d=(i%Tet4Ale::components<Tet4Flow::components)==(field==0)?direction[i]:0;
            selected_direction[i]=d; plus[i]+=eps*d; minus[i]-=eps*d;
        }
        const auto rp=fsi_element_residual(data,plus),rm=fsi_element_residual(data,minus);
        const auto action=fsi_element_action(data,x,selected_direction);
        const auto cached=fsi_element_action(cache,selected_direction);
        double error=0,norm=0;
        for(int i=0;i<Tet4Ale::dofs;++i) {
            double jv=0; for(int j=0;j<Tet4Ale::dofs;++j) if((j%Tet4Ale::components<Tet4Flow::components)==(field==0)) jv+=jac[Tet4Ale::matrix(i,j)]*direction[j];
            const double fd=(rp[i]-rm[i])/(2*eps);
            if(!std::isfinite(action[i])||std::abs(action[i]-jv)>3e-13*(1+std::abs(jv)))
                throw std::runtime_error("Single-lane FSI action differs from full analytical tangent");
            if(!std::isfinite(cached[i])||std::abs(cached[i]-jv)>3e-12*(1+std::abs(jv)))
                throw std::runtime_error("Cached FSI action differs from independent full tangent");
            error+=(fd-jv)*(fd-jv); norm+=jv*jv;
        }
        const double relative=std::sqrt(error/norm);
        std::cout << "convection=" << convection << " pressure_face=" << pressure_face
                  << " mesh_dt=" << mesh_dt << " metric_dt=" << metric_dt << " grad_div=" << gd
                  << " field=" << field << " jv_relative_error=" << relative << '\n';
        if(!std::isfinite(relative)||relative>2e-8) throw std::runtime_error("FSI coupled Jacobian mismatch");
    }
    }
}
