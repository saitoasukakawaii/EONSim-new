/** @file @brief 稳态/瞬态、移动网格速度输入下的解析 Jacobian 方向导数验证。 */
#include "eonsim/fluid_element.hpp"
#include "eonsim/fluid_residual.hpp"
#include "eonsim/quadrature.hpp"
#include <cmath>
#include <iostream>
#include <stdexcept>
namespace {
using namespace eonsim;

void verify_rheology(const Tet4Geometry& unit) {
    // svMultiPhysics tests/cases/fluid/{carreau_yasuda,casson}/solver.xml.
    // Convert poise to Pa s. Both Casson input coefficients are square roots.
    const Rheology cy{ViscosityModel::carreau_yasuda,.022,.0022,.11,.644,.392};
    Rheology casson{ViscosityModel::casson};
    casson.asymptotic_viscosity=.3953*std::sqrt(.1);
    casson.yield_stress=.22803*std::sqrt(.1);
    constexpr double plateau=.05152126053872468;
    const auto check=[](double value,double reference,const char* label) {
        if(!(std::abs(value-reference)<1e-14))throw std::runtime_error(label);
    };
    const auto verify=[&](const Rheology& law,double mu_rest,ViscosityResponse at_one) {
        FluidParameters p{1.,.004,0.,0.,false};
        p.rheology=law.variable_ptr();
        const auto v=apparent_viscosity(law,p.viscosity,1.);
        check(v.mu,at_one.mu,"Incorrect viscosity at unit shear");
        check(v.first,at_one.first,"Incorrect viscosity slope at unit shear");
        check(v.second,at_one.second,"Incorrect viscosity curvature at unit shear");
        check(apparent_viscosity(law,p.viscosity,0.).mu,mu_rest,"Incorrect zero-shear viscosity");
        // On this Tet4 a single nodal value gives u=(s*y,0,0), gamma=|s|.
        const int row=Tet4Flow::dof(2,0);
        for(double s:{-1.,1.}) {
            Tet4Flow::State<double> state{};
            state[row]=s;
            const auto e=fluid_element(unit,p,state,{},{});
            check(e.residual[row],unit.volume*s*at_one.mu,"Non-Newtonian shear force");
            const double tangent=e.tangent[Tet4Flow::matrix(row,row)];
            check(tangent,unit.volume*(at_one.mu+at_one.first),"Non-Newtonian shear tangent");
            constexpr double h=1.e-5;
            state[row]=s+h;
            const auto plus=fluid_element(unit,p,state,{},{},false);
            state[row]=s-h;
            const auto minus=fluid_element(unit,p,state,{},{},false);
            if(!(std::abs(tangent-(plus.residual[row]-minus.residual[row])/(2*h))<1e-11))
                throw std::runtime_error("Non-Newtonian shear finite difference");
        }
        // Rigid spin has nonzero grad(u) but zero strain. Even for a<1 the
        // stress has a finite derivative equal to that at constant mu_rest.
        Tet4Flow::State<double> rotation{};
        rotation[row]=1.;
        rotation[Tet4Flow::dof(1,1)]=-1.;
        const auto spin=fluid_element(unit,p,rotation,{},{});
        const auto rest=fluid_element(unit,{1.,mu_rest,0.,0.,false},{},{},{});
        for(double r:spin.residual)check(r,0.,"Rigid spin generated viscous stress");
        for(std::size_t i=0;i<spin.tangent.size();++i)
            check(spin.tangent[i],rest.tangent[i],"Incorrect zero-strain stress tangent");
    };
    verify(cy,cy.mu0,{.01834425203456858,-.001908456586324939,.001143976511244753});
    verify(casson,plateau,{.03885402889,-.01421379399,.02392057503});
    const auto high=apparent_viscosity(cy,.004,100.); // lambda*gamma > 1
    check(high.mu,.006038536102981744,"High-shear Carreau-Yasuda viscosity");
    check(high.first,-1.923264713638737e-5,"High-shear Carreau-Yasuda slope");
    check(high.second,2.669009263043276e-7,"High-shear Carreau-Yasuda curvature");
    for(double g:{0.,.25,.5}) {
        const auto v=apparent_viscosity(casson,.004,g);
        check(v.mu,plateau,"Incorrect Casson cutoff");
        check(v.first,0.,"Casson slope on plateau");
        check(v.second,0.,"Casson curvature on plateau");
    }
}

// A skew Tet4 must preserve a uniform flow even when its basis gradients
// do not sum to exactly zero in floating point.
void verify_uniform_flow(const Tet4Geometry& g) {
    const FluidParameters p{1000.,.001,.07,.00002,true,.7};
    Tet4Flow::State<double> uniform{};
    Tet4Topology::Nodal<Point> moving{};
    moving.fill(Point{10.,20.,30.});
    for(int a=0;a<Tet4Topology::nodes;++a)for(int i=0;i<3;++i)
        uniform[Tet4Flow::dof(a,i)]=moving[a][i];
    const auto fixed=fluid_element(g,p,uniform,uniform,{});
    for(double value:fixed.residual)
        if(value!=0.)throw std::runtime_error("Uniform flow generated a spurious residual");

    // In the co-moving frame the tangent is the rest tangent. A pressure
    // offset contributes only the physical weak pressure force.
    const auto rest=fluid_element(g,p,{},{},{});
    constexpr double pressure=1.e7;
    for(int a=0;a<Tet4Topology::nodes;++a)uniform[Tet4Flow::dof(a,Tet4Flow::pressure)]=pressure;
    const auto shifted=fluid_element(g,p,uniform,uniform,moving);
    if(shifted.tangent!=rest.tangent)throw std::runtime_error("Uniform offsets changed the ALE tangent");
    for(int a=0;a<Tet4Topology::nodes;++a) {
        if(shifted.residual[Tet4Flow::dof(a,Tet4Flow::pressure)]!=0.)
            throw std::runtime_error("Constant pressure generated a PSPG residual");
        for(int i=0;i<3;++i) {
            const double force=-g.volume*pressure*g.gradients[a][i];
            if(std::abs(shifted.residual[Tet4Flow::dof(a,i)]-force)>1.e-14*std::abs(force))
                throw std::runtime_error("Incorrect constant pressure force");
        }
    }
}

// Independent 64-point integration of the weak form on a skew tetrahedron.
Tet4Flow::State<double> integrate_weak_form(const Tet4Geometry& g,const FluidParameters& p,
    const Tet4Flow::State<double>& x,const Tet4Flow::State<double>& old,
    const Tet4Topology::Nodal<Point>& mesh_velocity)
{
    Tet4Flow::State<double> residual{};
    Space3::Vector<Point> gradient{};
    Point grad_p{};
    for(int a=0;a<Tet4Topology::nodes;++a) for(int j=0;j<Space3::dimension;++j) {
        grad_p[j]+=g.gradients[a][j]*x[Tet4Flow::dof(a,Tet4Flow::pressure)];
        for(int i=0;i<Space3::dimension;++i) gradient[i][j]+=g.gradients[a][j]*x[Tet4Flow::dof(a,i)];
    }
    const double divergence=gradient[0][0]+gradient[1][1]+gradient[2][2];
    for(const auto& point:ErrorQuadrature::points) {
        Point transport{},acceleration{};
        double pressure=0;
        for(int b=0;b<Tet4Topology::nodes;++b) {
            const double shape=point.shape[b];
            pressure+=shape*x[Tet4Flow::dof(b,Tet4Flow::pressure)];
            for(int j=0;j<Space3::dimension;++j) {
                const int col=Tet4Flow::dof(b,j);
                if(p.convection) transport[j]+=shape*(x[col]-mesh_velocity[b][j]);
                if(p.dt>0) acceleration[j]+=shape*(x[col]-old[col])/p.dt;
            }
        }
        for(int i=0;i<Space3::dimension;++i) for(int j=0;j<Space3::dimension;++j)
            acceleration[i]+=transport[j]*gradient[i][j];
        for(int a=0;a<Tet4Topology::nodes;++a) {
            const auto& grad=g.gradients[a];
            double streamline=0;
            for(int j=0;j<Space3::dimension;++j) streamline+=p.density*transport[j]*grad[j];
            double continuity=point.shape[a]*divergence;
            for(int i=0;i<Space3::dimension;++i) {
                const double strong=p.density*acceleration[i]+grad_p[i];
                double weak=point.shape[a]*p.density*acceleration[i]-grad[i]*pressure;
                for(int j=0;j<Space3::dimension;++j) weak+=p.viscosity*grad[j]*(gradient[i][j]+gradient[j][i]);
                weak+=p.grad_div_viscosity*grad[i]*divergence+p.tau*streamline*strong;
                residual[Tet4Flow::dof(a,i)]+=g.volume*point.weight*weak;
                continuity+=p.tau*grad[i]*strong;
            }
            residual[Tet4Flow::dof(a,Tet4Flow::pressure)]+=g.volume*point.weight*continuity;
        }
    }
    return residual;
}
}
int main() {
    using namespace eonsim;
    const Tet4Topology::Nodal<Point> coordinates{Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}};
    const auto g=tet4_geometry(coordinates);
    verify_uniform_flow(g);
    // Simple shear gives a known nodal force. Setting u_y = -shear*x
    // together with u_x = shear*y gives rigid rotation and zero viscous stress.
    const FluidParameters stokes{1.0,.6,0.0,0.0,false};
    const double shear=1.7;
    for(double y_slope:{0.0,-shear}) {
        Tet4Flow::State<double> state{};
        for(int a=0;a<Tet4Topology::nodes;++a) {
            state[Tet4Flow::dof(a,0)]=shear*coordinates[a][1];
            state[Tet4Flow::dof(a,1)]=y_slope*coordinates[a][0];
        }
        const auto element=fluid_element(g,stokes,state,{},{});
        const double stress_integral=g.volume*stokes.viscosity*(shear+y_slope);
        for(int a=0;a<Tet4Topology::nodes;++a) {
            const std::array<double,4> expected{
                stress_integral*g.gradients[a][1],stress_integral*g.gradients[a][0],0.0,0.0};
            for(int i=0;i<Tet4Flow::components;++i) {
                const int row=Tet4Flow::dof(a,i);
                double action=0.0;
                for(int col=0;col<Tet4Flow::dofs;++col)
                    action+=element.tangent[Tet4Flow::matrix(row,col)]*state[col];
                if(!(std::abs(element.residual[row]-expected[i])<2e-13 &&
                     std::abs(action-expected[i])<2e-13))
                    throw std::runtime_error("Affine Stokes shear or rigid rotation mismatch");
            }
        }
    }
    const Tet4Topology::Nodal<Point> unit{Point{0,0,0},Point{1,0,0},Point{0,1,0},Point{0,0,1}};
    const auto unit_geometry=tet4_geometry(unit);
    verify_rheology(unit_geometry);
    // Zero state keeps the residual finite, while mu*|grad N0|^2 overflows.
    const FluidParameters huge_viscosity{1.,1.e308,0.,0.,false};
    (void)fluid_element(unit_geometry,huge_viscosity,{},{},{},false);
    bool rejected=false;
    try { (void)fluid_element(unit_geometry,huge_viscosity,{},{},{}); }
    catch(const std::runtime_error&) { rejected=true; }
    if(!rejected)throw std::runtime_error("Nonfinite affine tangent accepted");
    // A representable one-ULP velocity increment over the same dt gives unit
    // acceleration everywhere, including at quadrature points.
    const double initial=1.5,updated=std::nextafter(initial,2.);
    Tet4Flow::State<double> uniform{},previous{};
    for(int a=0;a<Tet4Topology::nodes;++a) {
        uniform[Tet4Flow::dof(a,0)]=updated;
        previous[Tet4Flow::dof(a,0)]=initial;
    }
    const auto inertia=fluid_element(unit_geometry,{1.,1.,updated-initial,0.,false},uniform,previous,{},false);
    for(int a=0;a<Tet4Topology::nodes;++a)
        if(!(std::abs(inertia.residual[Tet4Flow::dof(a,0)]-unit_geometry.volume/4)<1e-15))
            throw std::runtime_error("Uniform small-step inertia mismatch");
    std::array<double,16> x{},old{},direction{};
    std::array<Point,4> w{};
    for(int i=0;i<16;++i) { x[i]=.3*std::sin(i+1); old[i]=.2*std::cos(i+1); direction[i]=std::sin(3*i+.7); }
    for(int a=0;a<4;++a) for(int c=0;c<3;++c) w[a][c]=.03*std::cos(a+c);
    // Manufactured affine field with div u = 3. Verify the weak sign, the
    // zero pressure rows, and the work V * gamma * (div u)^2 independently.
    Tet4Flow::State<double> dilation{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) dilation[Tet4Flow::dof(a,i)]=unit[a][i];
    const auto base=fluid_element(unit_geometry,{1.,1.,0.,0.,false},dilation,{},{});
    const auto penalized=fluid_element(unit_geometry,{1.,1.,0.,0.,false,.7},dilation,{},{});
    double work=0;
    for(int a=0;a<4;++a) {
        if(base.residual[Tet4Flow::dof(a,3)]!=penalized.residual[Tet4Flow::dof(a,3)])
            throw std::runtime_error("Grad-div changed the continuity equation");
        for(int i=0;i<3;++i) {
            const auto row=Tet4Flow::dof(a,i);
            const double added=penalized.residual[row]-base.residual[row];
            if(std::abs(added-unit_geometry.volume*.7*3*unit_geometry.gradients[a][i])>1e-14)
                throw std::runtime_error("Incorrect grad-div force on affine flow");
            work+=dilation[row]*added;
        }
    }
    if(std::abs(work-unit_geometry.volume*.7*9)>1e-14) throw std::runtime_error("Incorrect grad-div work");
    // The integrated weak form is affine in each stabilization coefficient.
    // Independent quadrature differences give the two exact derivative columns.
    using D=Dual<2>;
    SimplexGeometry<Tet4Topology,D> geometry{};
    geometry.volume=g.volume;
    Tet4Flow::State<D> state{};
    Tet4Topology::Nodal<Space3::Vector<D>> velocity{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        geometry.gradients[a][i]=g.gradients[a][i];
        velocity[a][i]=w[a][i];
    }
    for(int i=0;i<16;++i) state[i]=x[i];
    // An active coefficient can vanish while its derivative is nonzero.
    for(bool convection:{false,true}) for(double dt:{0.,.07}) for(bool zero:{false,true}) {
        const FluidParameters p{1.3,.6,dt,zero?0.:.02,convection,zero?0.:.7};
        D tau(p.tau),gd(p.grad_div_viscosity);
        tau.derivative[0]=1;
        gd.derivative[1]=1;
        const auto active=fluid_residual(geometry,p,state,old,velocity,tau,gd);
        const auto base_weak=integrate_weak_form(g,p,x,old,w);
        for(int column=0;column<2;++column) {
            auto shifted=p;
            if(column==0) shifted.tau+=1.; else shifted.grad_div_viscosity+=1.;
            const auto ref=integrate_weak_form(g,shifted,x,old,w);
            for(int i=0;i<16;++i)
                if(!(std::abs(active[i].derivative[column]-(ref[i]-base_weak[i]))<2e-13))
                    throw std::runtime_error("Active stabilization coefficient derivative mismatch");
        }
    }
    for(bool convection:{false,true}) for(double dt:{0.,.07}) for(double gd:{0.,.7}) for(double tau:{0.,.02}) {
        const FluidParameters p{1.3,.6,dt,tau,convection,gd};
        const auto e=fluid_element(g,p,x,old,w);
        const auto independent=integrate_weak_form(g,p,x,old,w);
        for(int i=0;i<Tet4Flow::dofs;++i)
            if(!(std::abs(e.residual[i]-independent[i])<2e-13))
                throw std::runtime_error("Affine moment residual differs from independent Duffy quadrature");
        const auto residual_only=fluid_element(g,p,x,old,w,false);
        if(residual_only.residual!=e.residual) throw std::runtime_error("Residual-only fluid response changed");
        for(double value:residual_only.tangent) if(value!=0) throw std::runtime_error("Residual-only fluid computed a tangent");
        auto plus=x,minus=x;
        const double eps=1e-6;
        for(int i=0;i<16;++i) { plus[i]+=eps*direction[i]; minus[i]-=eps*direction[i]; }
        const auto rp=fluid_element(g,p,plus,old,w,false),rm=fluid_element(g,p,minus,old,w,false);
        double error=0,norm=0;
        for(int i=0;i<16;++i) {
            double jv=0; for(int j=0;j<16;++j) jv+=e.tangent[i*16+j]*direction[j];
            const double fd=(rp.residual[i]-rm.residual[i])/(2*eps);
            error+=(fd-jv)*(fd-jv); norm+=jv*jv;
        }
        const double relative=std::sqrt(error/norm);
        std::cout << "convection=" << convection << " dt=" << dt << " jv_relative_error=" << relative << '\n';
        if(!std::isfinite(relative)||relative>2e-8) throw std::runtime_error("Fluid Jacobian mismatch");
    }
}
