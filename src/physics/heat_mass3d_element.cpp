#include "eonsim/heat_mass3d_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
namespace {
double inverse_step(const HeatMass3DConfig& c) {
    if(!c.transient||!(c.dt>0)||!std::isfinite(c.dt)||!std::isfinite(1/c.dt))
        throw std::runtime_error("Heat/mass history requires a finite positive backward Euler step");
    return 1/c.dt;
}
void check_entries(const HeatMassElement& e,int n) {
    for(int i=0;i<2*n;++i) {
        if(!std::isfinite(e.rhs[i]))throw std::runtime_error("Non-finite heat/mass load");
        for(int j=0;j<2*n;++j)
            if(!std::isfinite(e.matrix[i*2*n+j]))throw std::runtime_error("Non-finite heat/mass matrix");
    }
}

template<class Topology>
void assemble(HeatMassElement& e,const HeatMass3DConfig& c,const std::array<Point,8>& xyz) {
    constexpr int n=Topology::nodes, stride=2*n;
    const double inv_dt=c.transient?inverse_step(c):0;
    const double offset=c.rate*c.equilibrium_offset;
    const auto& rule=Scalar3DVolumeRule<Topology>::get();
    rule.visit_validated(xyz,[&](const Scalar3DPoint& q) {
        const double heat=c.heat_source.evaluate(q.position)-c.heat_release*offset;
        const double mass=c.mass_source.evaluate(q.position)+offset;
        std::array<double,n> advection{};
        for(int j=0;j<n;++j)advection[j]=volume_dot(c.velocity,q.gradient[j]);
        for(int i=0;i<n;++i) {
            const double test=q.weight*q.value[i];
            e.rhs[2*i]+=test*heat;
            e.rhs[2*i+1]+=test*mass;
            for(int j=0;j<n;++j) {
                const double m=test*q.value[j];
                e.mass[i*n+j]+=m;
                const double transport=inv_dt*m+test*advection[j];
                const double diffusion=q.weight*volume_dot(q.gradient[i],q.gradient[j]);
                // R consumes C and releases heat. Sharing its two derivatives
                // makes the weighted sum of reaction rows cancel for every basis pair.
                const double dC=c.rate*m,dT=-c.equilibrium_slope*dC;
                const int tt=2*i*stride+2*j;
                e.matrix[tt]+=c.heat_capacity*transport+c.conductivity*diffusion-c.heat_release*dT;
                e.matrix[tt+1]-=c.heat_release*dC;
                e.matrix[tt+stride]+=dT;
                e.matrix[tt+stride+1]+=transport+c.diffusivity*diffusion+dC;
            }
        }
    });
}
} // namespace

HeatMassElement heat_mass_volume(const HeatMass3DConfig& c,const std::array<Point,8>& xyz,
                                 int vertices,const std::array<double,16>& previous) {
    for(double value:{c.heat_capacity,c.conductivity,c.diffusivity})
        if(!(value>0)||!std::isfinite(value))
            throw std::runtime_error("Heat/mass capacity, conductivity and diffusivity must be finite and positive");
    for(double value:{c.rate,c.equilibrium_slope,c.heat_release})
        if(!(value>=0)||!std::isfinite(value))
            throw std::runtime_error("Heat/mass reaction parameters must be finite and nonnegative");
    validate_scalar3d_geometry(xyz,vertices);
    HeatMassElement e;
    switch(vertices) {
    case 4:assemble<Tet4Topology>(e,c,xyz);break;
    case 5:assemble<Pyramid5Topology>(e,c,xyz);break;
    case 6:assemble<Prism6Topology>(e,c,xyz);break;
    case 8:assemble<Hex8Topology>(e,c,xyz);break;
    default:throw std::runtime_error("Unsupported heat/mass cell topology");
    }
    if(c.transient)add_heat_mass_history(c,vertices,previous,e.mass,e.rhs);
    check_entries(e,vertices);
    return e;
}

void add_heat_mass_history(const HeatMass3DConfig& c,int vertices,const std::array<double,16>& previous,
                           const std::array<double,64>& mass,std::array<double,16>& rhs) {
    const int n=cell_topology3d(vertices).vertices;
    const double inv_dt=inverse_step(c);
    for(int i=0;i<n;++i) {
        double temperature=0,concentration=0;
        for(int j=0;j<n;++j) {
            temperature+=mass[i*n+j]*previous[2*j];
            concentration+=mass[i*n+j]*previous[2*j+1];
        }
        rhs[2*i]+=c.heat_capacity*inv_dt*temperature;
        rhs[2*i+1]+=inv_dt*concentration;
        if(!std::isfinite(rhs[2*i])||!std::isfinite(rhs[2*i+1]))
            throw std::runtime_error("Non-finite heat/mass history load");
    }
}

void add_heat_mass_boundary(HeatMassElement& e,const std::array<Point,8>& xyz,
                            int vertices,int face,int component,const ScalarBoundary3D& bc) {
    using Type=ScalarBoundary3D::Type;
    if(component<0||component>1)throw std::runtime_error("Invalid heat/mass boundary component");
    if(bc.type==Type::dirichlet)return;
    const bool robin=bc.type==Type::robin;
    if(robin&&(!(bc.coefficient>0)||!std::isfinite(bc.coefficient)))
        throw std::runtime_error("Heat/mass Robin coefficient must be finite and positive");
    const auto trace=make_scalar3d_trace_quadrature(xyz,vertices,face);
    for(const auto& q:trace.points) {
        const double load=(robin?bc.coefficient:1)*bc.value.evaluate(q.position);
        for(int i=0;i<vertices;++i) {
            const int row=2*i+component;
            const double test=q.weight*q.value[i];
            e.rhs[row]+=test*load;
            if(robin)for(int j=0;j<vertices;++j)
                e.matrix[row*(2*vertices)+2*j+component]+=test*bc.coefficient*q.value[j];
        }
    }
    check_entries(e,vertices);
}
} // namespace eonsim
