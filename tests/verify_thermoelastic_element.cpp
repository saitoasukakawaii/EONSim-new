/** @file Coupled patch tests and all-column Jacobian checks without MPI or PETSc. */
#include "eonsim/thermoelastic_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace eonsim;
constexpr double tref=300.,dt=.25;
constexpr ThermoelasticMaterial material{120.,.25,2.5,.002,7.,0.};

void check(double actual,double expected,const char* label,double tolerance=2.e-12)
{
    if(!std::isfinite(actual)||std::abs(actual-expected)>tolerance*std::max(1.,std::abs(expected)))
        throw std::runtime_error(label);
}

template<class T>
void patches(const std::array<Point,T::nodes>& xyz,const VolumeGeometry<T>& g)
{
    using L=NodalLayout<T,4>;
    using State=typename L::template State<double>;
    constexpr double rise=5.,old_rise=2.;
    constexpr double beta=material.young*material.expansion/(1-2*material.poisson);
    State fixed{},free{},old{},linear{};
    constexpr Point slope{.7,-.4,1.3};
    for(int a=0;a<T::nodes;++a) {
        fixed[L::dof(a,3)]=free[L::dof(a,3)]=rise;
        old[L::dof(a,3)]=old_rise;
        linear[L::dof(a,3)]=volume_dot(slope,xyz[a]);
        for(int i=0;i<3;++i) {
            free[L::dof(a,i)]=material.expansion*rise*xyz[a][i];
            old[L::dof(a,i)]=material.expansion*old_rise*xyz[a][i];
        }
    }
    const auto clamped=thermoelastic_element<T>(g,material,tref,0,fixed,old);
    for(int i=0;i<9;++i)
        check(clamped.stress[i],i%4==0?-beta*rise:0.,"Clamped thermal stress");
    const auto natural=thermoelastic_element<T>(g,material,tref,0,free,old);
    for(double v:natural.residual) check(v,0.,"Free expansion equilibrium");
    for(double v:natural.stress) check(v,0.,"Free expansion stress");

    auto heating=material;
    // Under stress-free uniform heating, c_sigma includes the reversible work.
    heating.source=(material.heat_capacity+3*tref*beta*material.expansion)*(rise-old_rise)/dt;
    const auto transient=thermoelastic_element<T>(g,heating,tref,dt,free,old);
    for(double v:transient.residual) check(v,0.,"Coupled transient heat balance");

    const auto conduction=thermoelastic_element<T>(g,material,tref,0,linear,{});
    for(int i=0;i<3;++i) check(conduction.heat_flux[i],-material.conductivity*slope[i],"Fourier flux");
    double dissipation=0;
    for(int a=0;a<T::nodes;++a) dissipation+=linear[L::dof(a,3)]*conduction.residual[L::dof(a,3)];
    check(dissipation,g.volume*material.conductivity*volume_dot(slope,slope),"Conduction weak form");

    if constexpr(T::affine) {
        for(int a=0;a<4;++a) for(int b=0;b<4;++b) {
            const auto ij=L::matrix(L::dof(a,3),L::dof(b,3));
            const double mass=(transient.tangent[ij]-natural.tangent[ij])*dt/material.heat_capacity;
            check(mass,g.volume*(1+(a==b))/20.,"Tet4 consistent thermal mass");
        }
    }
}

template<class T>
void exercise()
{
    using L=NodalLayout<T,4>;
    std::array<Point,T::nodes> xyz{};
    std::copy_n(cell_topology3d(T::nodes).reference.begin(),T::nodes,xyz.begin());
    xyz.back()[0]+=.13; // Includes nonaffine maps.
    const auto g=make_volume_geometry<T>(xyz);
    patches<T>(xyz,g);
    typename L::template State<double> x{},old{};
    for(int i=0;i<L::dofs;++i) {
        x[i]=.01*std::sin(i+1.);
        old[i]=.015*std::cos(1.1*i);
    }
    for(double step:{0.,dt}) {
        const auto base=thermoelastic_element<T>(g,material,tref,step,x,old);
        const auto lite=thermoelastic_element<T>(g,material,tref,step,x,old,false);
        if(lite.residual!=base.residual||lite.stress!=base.stress||lite.heat_flux!=base.heat_flux||
           lite.tangent!=typename L::template Matrix<double>{})
            throw std::runtime_error("Residual-only path differs from tangent path");
        for(int j=0;j<L::dofs;++j) {
            constexpr double eps=1.e-4;
            auto xp=x,xm=x;
            xp[j]+=eps;
            xm[j]-=eps;
            const auto plus=thermoelastic_element<T>(g,material,tref,step,xp,old,false);
            const auto minus=thermoelastic_element<T>(g,material,tref,step,xm,old,false);
            for(int i=0;i<L::dofs;++i) {
                const double fd=(plus.residual[i]-minus.residual[i])/(2*eps);
                const double exact=base.tangent[L::matrix(i,j)];
                check(fd,exact,"Thermoelastic tangent column",2.e-9);
                if(i%4==3&&j%4!=3)
                    check(exact,step>0?-tref/step*base.tangent[L::matrix(j,i)]:0.,
                          "Reciprocal coupling blocks");
            }
        }
    }
}

void invalid_inputs()
{
    const auto g=make_volume_geometry<Tet4Topology>({{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}});
    auto reject=[&](ThermoelasticMaterial m,double ref,double step) {
        try { (void)thermoelastic_element<Tet4Topology>(g,m,ref,step,{},{}); }
        catch(const std::runtime_error&) { return; }
        throw std::runtime_error("Invalid thermoelastic input accepted");
    };
    reject(material,0.,dt);
    reject(material,tref,-dt);
    auto m=material;
    m.poisson=.5;
    reject(m,tref,dt);
    m=material;
    m.conductivity=0;
    reject(m,tref,dt);
    m=material;
    m.heat_capacity=-1;
    reject(m,tref,dt);
    m=material;
    m.expansion=std::numeric_limits<double>::quiet_NaN();
    reject(m,tref,dt);
}
} // namespace

int main()
{
    try {
        exercise<Tet4Topology>();
        exercise<Pyramid5Topology>();
        exercise<Prism6Topology>();
        exercise<Hex8Topology>();
        invalid_inputs();
        std::cout<<"Thermoelastic patches, heat balance and Jacobians passed for four topologies\n";
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 1;
    }
}
