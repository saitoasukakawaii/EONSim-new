/** @file Mapped Hex8/Prism6 balances, ALE and Newton columns, affine AD comparison. */
#include "eonsim/fluid_residual.hpp"
#include "eonsim/hex_fluid_element.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace eonsim;
using Flow=Hex8Flow;
using State=Flow::State<double>;

void check(double actual,double expected,const char* label,double tolerance=3e-13) {
    if(!(std::abs(actual-expected)<=tolerance*(1+std::abs(expected)))) {
        std::cerr<<label<<": got "<<actual<<", expected "<<expected<<'\n';
        throw std::runtime_error(label);
    }
}

void check_patch(const HexFluidGeometry& g) {
    State v{};
    const FluidParameters p{1.2,.7,0,.31,false,.21};
    for(int a=0;a<8;++a) {
        const auto& x=g.coordinates[a];
        v[Flow::dof(a,0)]=.8*x[1]+.4;
        v[Flow::dof(a,1)]=-.8*x[0];
    }
    const auto rigid=hex_fluid_element(g,p,v,{});
    for(double r:rigid.residual)check(r,0,"rigid rotation on warped cell");
    // Work of uniform shear and isotropic dilation checks both symmetric stress
    // and the divergence penalty without reusing the mapped basis in the oracle.
    for(bool shear:{true,false}) {
        for(int a=0;a<8;++a)for(int i=0;i<3;++i)
            v[Flow::dof(a,i)]=shear?(i==0?g.coordinates[a][1]:0.):g.coordinates[a][i];
        const auto e=hex_fluid_element(g,p,v,{});
        double work=0,flux=0;
        for(int i=0;i<Flow::dofs;++i) {
            work+=e.residual[i]*v[i];
            if(Flow::component(i)==Flow::pressure)flux+=e.residual[i];
            double action=0;
            for(int j=0;j<Flow::dofs;++j)action+=e.tangent[Flow::matrix(i,j)]*v[j];
            check(action,e.residual[i],"linear Stokes action");
        }
        check(work,g.volume*(shear?p.viscosity:6*p.viscosity+9*p.grad_div_viscosity),"viscous work");
        check(flux,shear?0.:3*g.volume,"integrated divergence");
    }
}

void check_prism_permutations(const std::array<Point,6>& xyz,double volume,double first_moment) {
    using T=Prism6Topology;
    using F=FluidLayout<T>;
    const auto ref=make_volume_geometry<T>(xyz);
    const auto rate=[](const auto& g) {
        return volume_inverse_time<T>(g,{.7,-.1,.3},1.1,.21,true);
    };
    const auto integrate=[&](const auto& g) {
        F::State<double> x{};
        for(int a=0;a<6;++a) {
            const auto& p=g.coordinates[a];
            x[F::dof(a,0)]=p[1]*p[2]+.3;
            x[F::dof(a,1)]=p[0]-.2*p[2];
            x[F::dof(a,2)]=p[0]*p[2];
            x[F::dof(a,3)]=1+p[1];
        }
        return volume_fluid_element<T>(g,{1.1,.21,0,1./rate(g),true},x,{},{});
    };
    const auto expected=integrate(ref);
    for(int shift=1;shift<=2;++shift) {
        const auto node=[&](int a){return 3*(a/3)+(a+shift)%3;};
        const auto dof=[&](int i){return F::dof(node(F::node(i)),F::component(i));};
        auto reordered=xyz;
        for(int a=0;a<6;++a)reordered[a]=xyz[node(a)];
        const auto g=make_volume_geometry<T>(reordered);
        check(g.volume,volume,"cyclic prism volume");
        double moment=0;
        for_each_volume_point<T>(g,[&](const auto& q){moment+=q.weight*q.position[0];});
        check(moment,first_moment,"cyclic prism first moment");
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            check(g.metric[i][j],ref.metric[i][j],"cyclic prism metric");
        check(rate(g),rate(ref),"cyclic prism stabilization");
        const auto actual=integrate(g);
        for(int i=0;i<F::dofs;++i) {
            check(actual.residual[i],expected.residual[dof(i)],"cyclic prism residual");
            for(int j=0;j<F::dofs;++j)
                check(actual.tangent[F::matrix(i,j)],expected.tangent[F::matrix(dof(i),dof(j))],
                      "cyclic prism tangent");
        }
    }
}

void check_prism_numbering() {
    using T=Prism6Topology;
    using F=FluidLayout<T>;
    const double h=std::sqrt(3.)/2;
    const std::array<Point,6> regular{{{0,0,0},{1,0,0},{.5,h,0},
                                       {0,0,2},{1,0,2},{.5,h,2}}};
    const auto unit=make_volume_geometry<T>(regular);
    check(unit.metric[0][0]+unit.metric[1][1],2,"equilateral in-plane trace");
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)
        check(unit.metric[i][j],i==j?(i==2?.25:1.):0.,"equilateral prism metric");

    // Nonaffine shear x=r+b*s*t, y=s, z=t has a unit determinant.
    constexpr double b=.4;
    check_prism_permutations({{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,0,1},{b,1,1}}},.5,1./6+b/12);

    // Taper z=t*(a+c*(r+s)) gives rational integrands. For p=t and tau=1,
    // p^T Kpp p = integral |grad(t)|^2 dV. Integrate in t and then r+s.
    constexpr double a=.1,c=1-a;
    const std::array<Point,6> tapered{{{0,0,0},{1,0,0},{0,1,0},{0,0,a},{1,0,1},{0,1,1}}};
    check_prism_permutations(tapered,a/2+c/3,a/6+c/8);
    const auto g=make_volume_geometry<T>(tapered);
    const auto e=volume_fluid_element<T>(g,{1,1,0,1,false},{},{},{});
    double energy=0.;
    for(int i=3;i<6;++i)for(int j=3;j<6;++j)
        energy+=e.tangent[F::matrix(F::dof(i,F::pressure),F::dof(j,F::pressure))];
    const double exact=(1+2*c*c/3)*(1/c+a*std::log(a)/(c*c));
    check(energy/exact-1,0,"tapered prism PSPG relative error",6.e-4);
}

void check_stabilization(const HexFluidGeometry& cube) {
    // Rates remain representable even when their squares overflow or underflow.
    for(double scale:{1.e-170,1.e155}) {
        const double rate=volume_inverse_time<Hex8Topology>(cube,{3,4,0},scale,scale,true);
        check(rate/scale,std::sqrt(10.*10+12.*12),"scaled stabilization rate");
    }
    // On the unit cube u=(xy,0,0), p=0 gives strong momentum (rho*x*y^2,-mu,0).
    // Its y component comes solely from grad(div u). Integrate the stabilization
    // increment exactly using one-dimensional polynomial moments.
    const double rho=1.7,mu=.29,tau=.13;
    State v{};
    for(int a=0;a<8;++a)v[Flow::dof(a,0)]=cube.coordinates[a][0]*cube.coordinates[a][1];
    const auto base=hex_fluid_element(cube,{rho,mu,0,0,true},v,{});
    const auto stabilized=hex_fluid_element(cube,{rho,mu,0,tau,true},v,{});
    for(int a=0;a<8;++a) {
        const double sx=cube.coordinates[a][0]?1.:-1.;
        const bool high=cube.coordinates[a][1]!=0;
        const double sy=high?1.:-1.;
        const double y1=high?1./3:1./6,y2=high?1./4:1./12,y3=high?1./5:1./20;
        const std::array<double,4> expected{{rho*rho*sx*y3/6,-rho*mu*sx*y1/4,0,
                                            rho*sx*y2/4-mu*sy/4}};
        for(int c=0;c<4;++c) {
            const int row=Flow::dof(a,c);
            check(stabilized.residual[row]-base.residual[row],tau*expected[c],"SUPG/PSPG moment");
        }
    }
}

void check_variable_viscosity(const HexFluidGeometry& cube,const Rheology& law) {
    // Q1 represents u=((1+x)y,0,0) exactly. Its shear rate stays above the
    // Casson cutoff. Test the weak stress and the full -div(mu S) in PSPG,
    // including S grad(mu), independently of the element's Hessian code.
    FluidParameters p{1.,.37,0.,.13,false};
    p.rheology=law;
    State state{},expected{};
    for(int a=0;a<8;++a)
        state[Flow::dof(a,0)]=(1+cube.coordinates[a][0])*cube.coordinates[a][1];
    for_each_volume_point<Hex8Topology>(cube,[&](const auto& q) {
        const double b=1+q.position[0],y=q.position[1];
        const double gamma=std::sqrt(b*b+2*y*y);
        const auto v=apparent_viscosity(law,p.viscosity,gamma);
        const double fx=-4*y*b*v.first/gamma,fy=-v.mu-b*b*v.first/gamma;
        for(int a=0;a<8;++a) {
            const auto& d=q.gradient[a];
            expected[Flow::dof(a,0)]+=q.weight*v.mu*(2*y*d[0]+b*d[1]);
            expected[Flow::dof(a,1)]+=q.weight*v.mu*b*d[0];
            expected[Flow::dof(a,Flow::pressure)]+=q.weight*
                (q.reference->basis.value[a]*y+p.tau*(fx*d[0]+fy*d[1]));
        }
    });
    const auto e=hex_fluid_element(cube,p,state,{});
    for(int i=0;i<Flow::dofs;++i)
        check(e.residual[i],expected[i],"Variable viscosity stress and PSPG balance");
}

template<class T>
void check_mapped_viscosity(double reference_volume) {
    using Flow=FluidLayout<T>;
    // x=r, y=s+b*r*t, z=t+a*r has unit Jacobian. For u=(s,0,0) the physical
    // polynomial s=y-b*x*z+a*b*x^2 gives div(2 eps(u))=(4ab,0,-b). The pressure
    // below cancels it pointwise, including the inverse-map Hessian term.
    std::array<Point,T::nodes> xyz{};
    std::copy_n(cell_topology3d(T::nodes).reference.begin(),T::nodes,xyz.begin());
    const double a=.36,b=.22,mu=.73;
    typename Flow::template State<double> v{};
    for(int n=0;n<T::nodes;++n) {
        auto& x=xyz[n];
        v[Flow::dof(n,0)]=x[1];
        x[1]+=b*x[0]*x[2];
        x[2]+=a*x[0];
        v[Flow::dof(n,Flow::pressure)]=mu*b*(4*a*x[0]-x[2]);
    }
    const auto g=make_volume_geometry<T>(xyz);
    check(g.volume,reference_volume,"mapped volume");
    const auto stable=volume_fluid_element<T>(g,{1.,mu,0,.52,false},v,{},{});
    const auto weak=volume_fluid_element<T>(g,{1.,mu,0,0,false},v,{},{});
    for(int n=0;n<T::nodes;++n) {
        const int row=Flow::dof(n,Flow::pressure);
        check(stable.residual[row],weak.residual[row],"mapped PSPG strong balance");
    }
}

template<class T>
void check_newton(const VolumeGeometry<T>& g,const FluidParameters& p,bool moving=false) {
    using Flow=FluidLayout<T>;
    using State=typename Flow::template State<double>;
    std::array<Point,T::nodes> w{};
    if(moving)for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)w[a][i]=.1*std::cos(3*a+i);
    State x{},old{};
    for(int i=0;i<Flow::dofs;++i) {
        x[i]=.37*std::sin(.2+i);
        old[i]=.23*std::cos(2*i+.8);
    }
    using ResidualKernel=fluid_detail::VolumeKernel<T,false>;
    static_assert(sizeof(typename ResidualKernel::Result)==sizeof(State),
                  "Residual callbacks must store only the local vector");
    const auto full=fluid_detail::VolumeKernel<T,true>::evaluate(g,p,x,old,w);
    const auto only=volume_fluid_element<T>(g,p,x,old,w,false);
    for(double entry:only.tangent)check(entry,0,"residual-only tangent",0.);
    for(int i=0;i<Flow::dofs;++i)check(only.residual[i],full.residual[i],"residual-only mismatch");
    if constexpr(!T::affine) {
        // Reuse one validated map with different material, time and stabilization
        // coefficients. Mesh velocity in this test is an independent input.
        fluid_detail::FixedVolumeRule<T> fixed(g);
        const FluidParameters unstabilized{.9,.37,.13,0,true,.04,p.rheology};
        for(const auto& params:{p,unstabilized}) {
            const auto ref=fluid_detail::VolumeKernel<T,true>::evaluate(g,params,x,old,w);
            const auto cached=fluid_detail::VolumeKernel<T,true>::evaluate(g,params,x,old,w,&fixed);
            const auto residual=ResidualKernel::evaluate(g,params,x,old,w,&fixed);
            if(cached.tangent!=ref.tangent||cached.residual!=ref.residual||residual.residual!=ref.residual)
                throw std::runtime_error("Cached mapped fluid residual or tangent changed");
        }
    }
    if(moving) {
        // When u=w, the residual loses advection, including the SUPG test term.
        auto stokes=p;
        stokes.convection=false;
        auto following=w;
        for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)following[a][i]=x[Flow::dof(a,i)];
        const auto relative=volume_fluid_element<T>(g,p,x,old,following,false);
        const auto viscous=volume_fluid_element<T>(g,stokes,x,old,{},false);
        for(int i=0;i<Flow::dofs;++i)check(relative.residual[i],viscous.residual[i],"ALE transport");
    }
    if constexpr(T::affine) {
        // Compare the independent active moment path used by monolithic FSI
        // against the common quadrature kernel and its analytic derivative.
        using D=Dual<Flow::dofs>;
        SimplexGeometry<T,D> geometry{};
        geometry.volume=g.volume;
        typename Flow::template State<D> u{};
        std::array<std::array<D,3>,T::nodes> velocity{};
        for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i) {
            geometry.gradients[a][i]=g.gradients[a][i];
            velocity[a][i]=w[a][i];
        }
        for(int i=0;i<Flow::dofs;++i) {
            u[i]=x[i];
            u[i].derivative[i]=1.;
        }
        const auto exact=fluid_residual(geometry,p,u,old,velocity);
        for(int i=0;i<Flow::dofs;++i) {
            check(exact[i].value,full.residual[i],"affine moment residual");
            for(int j=0;j<Flow::dofs;++j)
                check(exact[i].derivative[j],full.tangent[Flow::matrix(i,j)],"affine active tangent");
        }
    }
    const double h=5e-6;
    double error=0,norm=0;
    for(int j=0;j<Flow::dofs;++j) {
        auto plus=x,minus=x;
        plus[j]+=h;
        minus[j]-=h;
        const auto rp=ResidualKernel::evaluate(g,p,plus,old,w);
        const auto rm=ResidualKernel::evaluate(g,p,minus,old,w);
        for(int i=0;i<Flow::dofs;++i) {
            const double exact=full.tangent[Flow::matrix(i,j)];
            const double fd=(rp.residual[i]-rm.residual[i])/(2*h);
            check(exact,fd,"volume Newton column",2e-9);
            error+=(exact-fd)*(exact-fd);
            norm+=exact*exact;
        }
    }
    if(p.rheology.model!=ViscosityModel::constant) {
        const auto name=p.rheology.model==ViscosityModel::casson?"casson":"carreau_yasuda";
        const double relative=std::sqrt(error/norm);
        std::cout<<name<<" nodes="<<T::nodes<<" jacobian_relative_error="<<relative<<'\n';
        check(relative,0,"Non-Newtonian Jacobian relative error",2e-9);
    }
}

void check_geometry_budget() {
    using Table=fluid_detail::FixedVolumeTable<Hex8Topology>;
    Table table;
    std::size_t remaining=Table::entry_bytes;
    auto xyz=cell_topology3d(8).reference;
    const auto* first=table.acquire(make_hex_fluid_geometry(xyz),remaining);
    if(!first||remaining!=0)throw std::runtime_error("Incorrect fixed rule budget");
    for(auto& x:xyz)x[1]-=4.;
    if(first!=table.acquire(make_hex_fluid_geometry(xyz),remaining))
        throw std::runtime_error("Exactly translated Hex8 should reuse its fixed rule");
    xyz[6][0]=std::nextafter(xyz[6][0],2.);
    if(table.acquire(make_hex_fluid_geometry(xyz),remaining)||table.size()!=1)
        throw std::runtime_error("Different Hex8 must stream at the cache limit");
    remaining=Table::entry_bytes;
    const auto* warped=table.acquire(make_hex_fluid_geometry(xyz),remaining);
    if(!warped||warped==first||remaining!=0||table.size()!=2)
        throw std::runtime_error("Distinct fixed rules aliased");
    check(first->points[0].value[0],fe_detail::reference_rule<Hex8Topology>()[0].basis.value[0],
          "Fixed reference table lifetime",0.);
}
} // namespace

int main() {
    using namespace eonsim;
    auto xyz=cell_topology3d(8).reference;
    const auto unit=make_hex_fluid_geometry(xyz);
    check_geometry_budget();
    check(unit.volume,1,"unit volume");
    auto stretched=xyz;
    // J = [[2,1,0],[0,1,0],[0,0,4]], determinant 8.
    for(auto& x:stretched) { x[0]=2*x[0]+x[1]; x[2]*=4; }
    const auto brick=make_hex_fluid_geometry(stretched);
    check(brick.volume,8,"brick volume");
    check(brick.metric[0][0],.25,"metric xx");
    check(brick.metric[1][1],1.25,"metric yy");
    check(brick.metric[2][2],.0625,"metric zz");
    check(brick.metric[0][1],-.25,"metric xy");
    check_stabilization(unit);
    check_prism_numbering();
    check_mapped_viscosity<Hex8Topology>(1.);
    check_mapped_viscosity<Prism6Topology>(.5);
    const FluidParameters transient{1.3,.43,.17,.11,true,.07};
    const std::array<Point,4> tet{{{0,0,0},{1.1,.1,0},{.2,.9,.1},{.1,.2,1.2}}};
    check_newton<Tet4Topology>(make_volume_geometry<Tet4Topology>(tet),transient,true);
    const std::array<Point,5> pyramid{{{0,0,0},{1,.03,0},{1,1,.1},{0,1,0},{.42,.53,1.}}};
    const auto cap=make_volume_geometry<Pyramid5Topology>(pyramid);
    check_newton<Pyramid5Topology>(cap,transient,true);
    // All coordinates are interpolated exactly. Their physical Hessians
    // must vanish even on a warped base with an off-center apex.
    for_each_volume_point<Pyramid5Topology>(cap,[&](const auto& q) {
        const auto op=viscous_operators<Pyramid5Topology>(cap,q);
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)for(int c=0;c<3;++c) {
            double sum=0;
            for(int a=0;a<5;++a)sum+=op[a][i][k]*pyramid[a][c];
            check(sum,0,"Pyramid5 affine Hessian",1e-11);
        }
    });
    const std::array<Point,6> wedge{{{0,0,0},{1,.03,0},{.05,1,0},
                                     {.1,.02,.91},{1.,.09,1.04},{-.08,1.1,.98}}};
    const auto prism=make_volume_geometry<Prism6Topology>(wedge);
    check_newton<Prism6Topology>(prism,transient,true);
    check_newton<Prism6Topology>(prism,{1.1,.26,0,.15,false,.18});
    xyz[2]={1.09,.97,.14};
    xyz[5]={.94,-.04,1.12};
    xyz[6]={1.15,1.09,.88};
    const auto warped=make_hex_fluid_geometry(xyz);
    check_patch(warped);
    check_newton<Hex8Topology>(warped,{1.1,.26,0,.15,false,.18});
    check_newton<Hex8Topology>(warped,{1.2,.31,0,.09,true});
    check_newton<Hex8Topology>(warped,{1.3,.43,.17,.11,true,.07});

    check_newton<Hex8Topology>(warped,transient,true);
    const Rheology cy{ViscosityModel::carreau_yasuda,.022,.0022,.11,.644,.392};
    Rheology casson{ViscosityModel::casson};
    casson.asymptotic_viscosity=.3953*std::sqrt(.1);
    casson.yield_stress=.22803*std::sqrt(.1);
    for(const auto& law:{cy,casson}) {
        check_variable_viscosity(unit,law);
        auto p=transient;
        p.rheology=law;
        check_newton<Tet4Topology>(make_volume_geometry<Tet4Topology>(tet),p,true);
        check_newton<Pyramid5Topology>(cap,p,true);
        check_newton<Prism6Topology>(prism,p,true);
        check_newton<Hex8Topology>(warped,p,true);
    }
    xyz[6]=xyz[0];
    try {
        (void)make_hex_fluid_geometry(xyz);
    } catch(const std::runtime_error&) {
        std::cout<<"Tet4/Pyramid5/Prism6/Hex8 mapped viscous balance, ALE, patches, SUPG/PSPG, Newton and geometry passed\n";
        return 0;
    }
    throw std::runtime_error("Folded Hex8 accepted");
}
