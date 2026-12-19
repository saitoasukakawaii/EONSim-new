#include "eonsim/scalar_operators.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>

namespace {
using namespace eonsim;

void require(bool value,const char* message) {
    if(!value) throw std::runtime_error(message);
}
void near(double actual,double expected,const char* message,double tolerance=4e-12) {
    if(!std::isfinite(actual)||std::abs(actual-expected)>tolerance*std::max(1.,std::abs(expected)))
        throw std::runtime_error(std::string(message)+": expected "+std::to_string(expected)+", got "+std::to_string(actual));
}
template<class Work> void rejects(const Work& work,const char* message) {
    bool rejected=false;
    try {work();} catch(const std::exception&) {rejected=true;}
    require(rejected,message);
}

static_assert(std::is_convertible_v<double,ScalarDiffusion2D>,"Scalar material assignment must remain convenient");
static_assert(!std::is_convertible_v<ScalarDiffusion2D,double>,"A tensor must not silently lose its anisotropy");
static_assert(std::is_convertible_v<double,ScalarDiffusionLaw2D>,"Scalar diffusion-law assignment must remain convenient");
static_assert(std::is_convertible_v<ScalarDiffusion2D,ScalarDiffusionLaw2D>,"A validated point must define a constant law");
static_assert(!std::is_convertible_v<ScalarDiffusionLaw2D,ScalarDiffusion2D>,"A spatial diffusion law requires a physical position");
static_assert(!std::is_convertible_v<ScalarDiffusionLaw2D,double>,"A spatial tensor must not silently lose its coefficients");
static_assert(!std::is_convertible_v<ScalarCapacity2D,double>,"A spatial capacity must not silently lose its gradient");
static_assert(std::is_convertible_v<double,ScalarReaction2D>,"Scalar reaction assignment must remain convenient");
static_assert(!std::is_convertible_v<ScalarReaction2D,double>,"A spatial reaction must not silently lose its gradient");
static_assert(std::is_convertible_v<double,ScalarRobinCoefficient2D>,"Constant Robin assignment must remain convenient");
static_assert(!std::is_convertible_v<ScalarRobinCoefficient2D,double>,"A Robin law must not silently lose its gradient");

void robin_values_and_validation() {
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    ScalarRobinCoefficient2D coefficient;
    require(coefficient.is_constant()&&coefficient.constant()==0&&coefficient.evaluate(nan,inf)==0,
            "Default non-Robin coefficient must retain its zero sentinel");
    require(!std::signbit(coefficient.constant()),"Default Robin sentinel is not canonical zero");
    coefficient=2.5;
    require(coefficient.is_constant()&&coefficient.evaluate(nan,inf)==2.5,
            "Constant Robin evaluation introduced coordinate arithmetic");
    const ScalarRobinCoefficient2D constant(2.5,-0.,0.);
    require(constant.is_constant()&&constant.evaluate(3,-4)==2.5,"Zero-gradient Robin constant changed");
    require(!std::signbit(constant.gradient()[0])&&!std::signbit(constant.gradient()[1]),
            "Robin derivative zeros not canonical");
    const ScalarRobinCoefficient2D zero_intercept(-0.,1.,-0.);
    require(!std::signbit(zero_intercept.constant())&&!std::signbit(zero_intercept.gradient()[1]),
            "Affine Robin signed zeros not canonical");

    // alpha=-2+2*x-y is positive on the edge (2,1)--(5,5), despite its
    // negative intercept. Evaluation does not claim validity off that support.
    const ScalarRobinCoefficient2D shifted(-2,2,-1);
    require(!shifted.is_constant(),"Affine Robin gradient lost");
    near(shifted.evaluate(2,1),1,"Robin value at shifted first endpoint");
    near(shifted.evaluate(5,5),3,"Robin value at shifted second endpoint");
    near(shifted.evaluate(3.5,3),2,"Robin value in physical XY");
    near(shifted.evaluate(0,0),-2,"Robin law must defer actual-support validation");
    for(double value:{0.,-0.,-1.,nan,inf,-inf})
        rejects([&]{(void)ScalarRobinCoefficient2D(value);},"Invalid explicit constant Robin coefficient accepted");
    rejects([]{(void)ScalarRobinCoefficient2D(0,-0.,0.);},"Explicit zero-gradient Robin zero accepted");
    for(int i=0;i<3;++i)for(double invalid:{nan,inf,-inf}) {
        std::array<double,3> values{1,2,3};values[i]=invalid;
        rejects([&]{(void)ScalarRobinCoefficient2D(values[0],values[1],values[2]);},
                "Nonfinite affine Robin coefficient accepted");
    }
    const double tiny=std::numeric_limits<double>::denorm_min();
    require(ScalarRobinCoefficient2D(tiny).constant()==tiny,"Positive subnormal Robin coefficient rejected");
    const ScalarRobinCoefficient2D overflow(1,std::numeric_limits<double>::max(),0);
    require(std::isinf(overflow.evaluate(2,0)),"Robin overflow must remain detectable by geometry preparation");
    rejects([&]{coefficient=0;},"Explicit zero assignment bypassed Robin validation");
    require(coefficient.is_constant()&&coefficient.constant()==2.5,"Failed assignment changed the Robin coefficient");
}

void reaction_values_and_validation() {
    ScalarReaction2D zero(-0.,-0.,0.);
    require(zero.is_constant()&&zero.constant()==0&&zero.evaluate(3,-4)==0,"Zero reaction must remain constant");
    require(!std::signbit(zero.constant())&&!std::signbit(zero.gradient()[0])&&!std::signbit(zero.gradient()[1]),
            "Reaction signed zeros not canonical");
    zero=2.5;
    require(zero.is_constant()&&zero.evaluate(3,-4)==2.5,"Constant reaction arithmetic changed");
    const ScalarReaction2D shifted(-7,1,2);
    require(!shifted.is_constant(),"Nonzero reaction gradient lost");
    near(shifted.evaluate(3,2),0,"Zero on affine reaction support is legal");
    near(shifted.evaluate(4,3),3,"Affine reaction in physical coordinates");
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    for(double value:{-1.,nan,inf,-inf})
        rejects([&]{(void)ScalarReaction2D(value);},"Invalid constant reaction accepted");
    rejects([&]{(void)ScalarReaction2D(-1,-0.,0.);},"Negative zero-gradient reaction accepted");
    for(const auto values:{std::array<double,3>{nan,1,2},{1,inf,2},{1,2,nan},{1,-inf,2}})
        rejects([&]{(void)ScalarReaction2D(values[0],values[1],values[2]);},"Nonfinite affine reaction coefficient accepted");
    rejects([&]{zero=-1;},"Invalid reaction assignment accepted");
    require(zero.constant()==2.5&&zero.is_constant(),"Failed assignment changed the validated reaction");
}

void capacity_values_and_validation() {
    const ScalarCapacity2D constant(2.5,-0.,0.);
    require(constant.is_constant()&&constant.constant()==2.5,"Zero-gradient capacity must remain constant");
    require(constant.evaluate(3,-4)==2.5,"Constant capacity arithmetic changed");
    require(!std::signbit(constant.gradient()[0])&&!std::signbit(constant.gradient()[1]),"Capacity signed zeros not canonical");
    const ScalarCapacity2D shifted(-6,1,2);
    require(!shifted.is_constant(),"Nonzero capacity gradient lost");
    near(shifted.evaluate(3,2),1,"Affine capacity in physical coordinates");
    near(shifted.evaluate(4,3),4,"Affine capacity in physical coordinates");
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    for(double value:{0.,-1.,nan,inf})
        rejects([&]{(void)ScalarCapacity2D(value);},"Invalid constant capacity accepted");
    for(const auto values:{std::array<double,3>{nan,1,2},{1,inf,2},{1,2,nan},{1,-inf,2}})
        rejects([&]{(void)ScalarCapacity2D(values[0],values[1],values[2]);},"Nonfinite affine capacity coefficient accepted");
}

void material_values_and_validation() {
    ScalarDiffusion2D scalar;
    require(scalar.is_isotropic()&&scalar.xx()==1&&scalar.xy()==0&&scalar.yy()==1,"Default unit material");
    scalar=2.5;
    require(scalar.is_isotropic()&&scalar.xx()==2.5&&scalar.yy()==2.5,"Scalar-to-material assignment");
    const ScalarDiffusion2D tensor(3,1,2);
    require(!tensor.is_isotropic()&&tensor.xx()==3&&tensor.xy()==1&&tensor.yy()==2,"Physical tensor coefficients");
    const auto flux=tensor.flux({2,-1});
    near(flux[0],5,"Tensor conormal vector x");near(flux[1],0,"Tensor conormal vector y");
    near(tensor.normal_flux({2,-1},{.6,.8}),3,"Tensor outward conormal");
    require(scalar.normal_flux({.7,-1.3},{.6,.8})==2.5*(.7*.6-1.3*.8),"Isotropic conormal arithmetic");

    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    for(double value:{0.,-1.,nan,inf})
        rejects([&]{(void)ScalarDiffusion2D(value);},"Nonpositive/nonfinite scalar material accepted");
    for(const auto entries:{std::array<double,3>{0,0,1},{1,0,0},{-1,0,1},{1,0,-1},
                           {1,1,1},{2,4,8},{1,2,1},{1,-2,1},{nan,0,1},{1,nan,1},{1,0,inf}})
        rejects([&]{(void)ScalarDiffusion2D(entries[0],entries[1],entries[2]);},"Non-SPD/nonfinite tensor accepted");
    rejects([&]{scalar=0;},"Invalid scalar assignment accepted");
    require(scalar.xx()==2.5&&scalar.yy()==2.5,"Failed assignment changed the validated material");

    // These are SPD although products of the unscaled entries overflow or
    // underflow. Extremely unequal axes must not be normalized to singularity.
    for(const auto entries:{std::array<double,3>{1e300,5e299,1e300},
                           {1e-300,5e-301,1e-300},{1e300,.5,1e-300}}) {
        const ScalarDiffusion2D valid(entries[0],entries[1],entries[2]);
        require(valid.xx()==entries[0]&&valid.xy()==entries[1]&&valid.yy()==entries[2],"Extreme SPD coefficients changed");
    }
    const double tiny=std::numeric_limits<double>::denorm_min();
    require(ScalarDiffusion2D(tiny).xx()==tiny,"Positive subnormal isotropic material rejected");
    // (1+2^-52)*(1-2^-53)-1 = 2^-53-2^-105 > 0, although the
    // rounded product equals one. The negative counterpart is -2^-104.
    const double above=std::nextafter(1.,2.),below=std::nextafter(1.,0.);
    const ScalarDiffusion2D close_spd(above,1,below);
    require(close_spd.xx()==above,"Strictly SPD near-singular material rejected");
    rejects([&]{(void)ScalarDiffusion2D(above,1,std::nextafter(below,0.));},"Tiny negative determinant accepted");
}

void diffusion_law_values_and_validation() {
    using Coefficients=ScalarDiffusionLaw2D::Coefficients;
    using Gradient=ScalarDiffusionLaw2D::Gradient;
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    ScalarDiffusionLaw2D law;
    require(law.is_constant()&&law.is_isotropic()&&law.evaluate(2,-3).xx()==1,"Default diffusion law");
    law=2.5;
    const auto point=law.evaluate(nan,inf);
    require(point.xx()==2.5&&point.xy()==0&&point.yy()==2.5,"Constant law introduced coordinate arithmetic");
    require(point.normal_flux({.7,-1.3},{.6,.8})==2.5*(.7*.6-1.3*.8),"Constant law changed scalar conormal arithmetic");
    const ScalarDiffusion2D tensor(3,1,2);
    law=tensor;
    require(law.is_constant()&&!law.is_isotropic(),"Constant tensor law lost anisotropy");
    require(law.evaluate(nan,inf).flux({2,-1})==tensor.flux({2,-1}),"Constant law changed tensor flux arithmetic");

    const ScalarDiffusionLaw2D zeros({3,-0.,2},Gradient{{{-0.,0.,-0.},{0.,-0.,0.}}});
    require(zeros.is_constant(),"Signed-zero diffusion derivatives are not constant");
    require(!std::signbit(zeros.constant()[1]),"Diffusion intercept zero not canonical");
    for(const auto& derivative:zeros.gradient())for(double value:derivative)
        require(value==0&&!std::signbit(value),"Diffusion derivative zero not canonical");
    const ScalarDiffusionLaw2D isotropic({2,0,2},Gradient{{{1,0,1},{-.5,0,-.5}}});
    require(!isotropic.is_constant()&&isotropic.is_isotropic(),"Affine isotropic law misclassified");
    near(isotropic.evaluate(2,-1).xx(),4.5,"Affine isotropic diffusion evaluation");
    require(!ScalarDiffusionLaw2D({2,0,2},Gradient{{{1,.25,1},{0,0,0}}}).is_isotropic(),
            "An isotropic intercept hid an anisotropic derivative");
    const ScalarDiffusionLaw2D affine({3,1,2},Gradient{{{1,.5,-.25},{-.5,.25,.75}}});
    const auto value=affine.evaluate(2,-1);
    near(value.xx(),5.5,"Affine tensor xx in physical XY");
    near(value.xy(),1.75,"Affine tensor xy in physical XY");
    near(value.yy(),.75,"Affine tensor yy in physical XY");
    near(affine.divergence()[0],1.25,"Affine tensor divergence x");
    near(affine.divergence()[1],1.25,"Affine tensor divergence y");

    // Neither an intercept outside the support nor a derivative is an SPD
    // material value. The evaluated tensor must still pass the point boundary.
    const ScalarDiffusionLaw2D shifted({-3,0,-2},Gradient{{{2,.25,2},{0,0,0}}});
    near(shifted.evaluate(2,0).xx(),1,"Valid shifted affine support rejected");
    near(shifted.evaluate(2,0).xy(),.5,"Valid shifted affine off-diagonal");
    rejects([&]{(void)shifted.evaluate(1,0);},"Non-SPD evaluated tensor accepted");
    const ScalarDiffusionLaw2D singular_corner({0,0,0},Gradient{{{1,0,1},{0,0,0}}});
    near(singular_corner.evaluate(.5,0).xx(),.5,"Positive affine interior rejected");
    rejects([&]{(void)singular_corner.evaluate(0,0);},"Singular affine support accepted");
    for(const auto entries:{Coefficients{0,0,1},{-1,0,1},{1,1,1},{1,2,1}})
        rejects([&]{(void)ScalarDiffusionLaw2D(entries,Gradient{});},"Zero-gradient non-SPD tensor accepted");
    for(int coefficient=0;coefficient<9;++coefficient)for(double invalid:{nan,inf,-inf}) {
        Coefficients intercept{3,1,2};Gradient derivatives{{{1,0,0},{0,0,1}}};
        if(coefficient<3)intercept[coefficient]=invalid;
        else derivatives[(coefficient-3)/3][(coefficient-3)%3]=invalid;
        rejects([&]{(void)ScalarDiffusionLaw2D(intercept,derivatives);},"Nonfinite diffusion-law coefficient accepted");
    }
    const double maximum=std::numeric_limits<double>::max();
    const ScalarDiffusionLaw2D overflow({1,0,1},Gradient{{{maximum,0,0},{0,maximum,0}}});
    require(overflow.evaluate(0,0).xx()==1&&std::isinf(overflow.divergence()[0]),
            "Unused derived divergence must not reject finite coefficients");
    rejects([&]{(void)overflow.evaluate(2,0);},"Overflowed tensor evaluation accepted");
    for(const auto entries:{Coefficients{1e300,5e299,1e300},{1e-300,5e-301,1e-300},{1e300,.5,1e-300}}) {
        const auto evaluated=ScalarDiffusionLaw2D(entries,Gradient{}).evaluate(nan,inf);
        require(evaluated.xx()==entries[0]&&evaluated.xy()==entries[1]&&evaluated.yy()==entries[2],
                "Zero-gradient extreme SPD tensor changed");
    }
    rejects([&]{law=0;},"Invalid diffusion-law assignment accepted");
    require(law.constant()==Coefficients{3,1,2}&&law.is_constant(),"Failed assignment changed the diffusion law");
}

void basis_values_and_gradients() {
    // Exact values at (r,s)=(1/5,3/10), independently evaluated from the
    // nodal interpolation polynomials in the documented local node order.
    const ScalarElementSpec specs[]={{3,1},{3,2},{4,1}};
    const int counts[]={3,6,4};
    const double values[3][6]={{.5,.2,.3,0,0,0},{0,-.12,-.12,.4,.24,.6},{.56,.14,.06,.24,0,0}};
    const double gradients[3][6][2]={
        {{-1,-1},{1,0},{0,1},{0,0},{0,0},{0,0}},
        {{-1,-1},{-.2,0},{0,.2},{1.2,-.8},{1.2,.8},{-1.2,.8}},
        {{-.7,-.8},{.7,-.2},{.3,.2},{-.3,.8},{0,0},{0,0}}};
    for(int k=0;k<3;++k) {
        require(scalar_dof_count(specs[k])==counts[k],"Scalar element DoF count mismatch");
        const auto q=tabulate_scalar_basis(specs[k],.2,.3);
        require(q.dofs==counts[k],"Basis DoF count mismatch");
        for(int i=0;i<q.dofs;++i) {
            near(q.value[i],values[k][i],"Reference basis value");
            for(int d=0;d<2;++d) near(q.gradient[i][d],gradients[k][i][d],"Reference basis derivative");
        }
    }
    constexpr double nodes[6][2]={{0,0},{1,0},{0,1},{.5,0},{.5,.5},{0,.5}};
    for(int i=0;i<6;++i) {
        const auto q=tabulate_scalar_basis({3,2},nodes[i][0],nodes[i][1]);
        for(int j=0;j<6;++j) near(q.value[j],i==j?1.:0.,"P2 nodal interpolation");
    }
    // Tabulation is polynomial evaluation, including finite extrapolation.
    const auto outside=tabulate_scalar_basis({3,1},-.5,1.25);
    near(outside.value[0],.25,"Finite reference extrapolation");
    near(outside.value[1],-.5,"Finite reference extrapolation");
    near(outside.value[2],1.25,"Finite reference extrapolation");
}

void exact_cell_operators(ScalarElementSpec spec,const std::array<Point,4>& coordinates,
                          int n,const double* mass,const double* stiffness,const double* load) {
    const auto q=make_scalar_cell_quadrature(coordinates,spec);
    require(q.dofs==n,"Cell quadrature DoF count mismatch");
    ScalarLocalSystem m(n),k(n),combined(n),reactive(n),cached(n);
    cached.load_only=true;
    cached.matrix.fill(73.);
    const double reference[6]={2,-3,5,7,-11,13};
    for(const auto& point:q.points) {
        add_scalar_volume_point(m,point,0,1,0);
        add_scalar_volume_point(k,point,1,0,1);
        add_scalar_volume_point(combined,point,2.5,1.75,-.6,reference);
        add_scalar_volume_point(reactive,point,ScalarDiffusion2D(2.5),1.75,-.6,reference,.8);
        add_scalar_volume_point(cached,point,ScalarDiffusion2D(2.5),1.75,-.6,reference,.8);
    }
    ScalarLocalSystem cell(n);
    scalar_point::with_volume_size(n,[&](auto size) {
        require(decltype(size)::value==n,"Wrong volume kernel size");
        for(const auto& point:q.points)
            scalar_point::add_volume<decltype(size)::value,false>(cell,point,ScalarDiffusion2D(2.5),1.75,-.6,reference,.8);
        scalar_point::finish_volume<decltype(size)::value>(cell);
        auto untouched=cell;
        untouched.load_only=true;
        untouched.matrix[1]=-71.;
        const auto saved=untouched.matrix;
        scalar_point::finish_volume<decltype(size)::value>(untouched);
        require(untouched.matrix==saved,"Cached cell matrix was touched");
    });
    require(cell.matrix==reactive.matrix&&cell.rhs==reactive.rhs,"Cell dispatch changed volume arithmetic");
    require(cached.rhs==reactive.rhs,"Cached volume load changed");
    for(double x:cached.matrix)require(x==73.,"Cached volume matrix was touched");
    for(int i=0;i<n;++i) {
        double expected_rhs=-.6*load[i];
        for(int j=0;j<n;++j) {
            near(m.matrix[i*n+j],mass[i*n+j],"Exact consistent mass");
            near(k.matrix[i*n+j],stiffness[i*n+j],"Exact diffusion stiffness");
            near(combined.matrix[i*n+j],2.5*stiffness[i*n+j]+1.75*mass[i*n+j],"Combined local operator");
            near(reactive.matrix[i*n+j],2.5*stiffness[i*n+j]+2.55*mass[i*n+j],"Reaction consistent-mass operator");
            expected_rhs+=1.75*mass[i*n+j]*reference[j];
        }
        near(m.rhs[i],0,"Mass without a reference has zero RHS");
        near(k.rhs[i],load[i],"Exact constant-source load");
        near(combined.rhs[i],expected_rhs,"Consistent-mass reference-field load");
        near(reactive.rhs[i],expected_rhs,"Reaction must not enter the reference-field load");
    }
}

void exact_reference_matrices() {
    const std::array<Point,4> triangle{{{0,0,0},{1,0,0},{0,1,0},{}}};
    const double p1_mass[]={1./12,1./24,1./24,1./24,1./12,1./24,1./24,1./24,1./12};
    const double p1_stiffness[]={1,-.5,-.5,-.5,.5,0,-.5,0,.5};
    const double p1_load[]={1./6,1./6,1./6};
    exact_cell_operators({3,1},triangle,3,p1_mass,p1_stiffness,p1_load);

    // Integral of barycentric monomials on the reference triangle gives these
    // rational P2 matrices. In particular, the vertex load integrals are zero;
    // replacing consistent mass by row-sum lumping cannot satisfy this oracle.
    const int numerator[36]={6,-1,-1,0,-4,0,-1,6,-1,0,0,-4,-1,-1,6,-4,0,0,
                             0,0,-4,32,16,16,-4,0,0,16,32,16,0,-4,0,16,16,32};
    double p2_mass[36];
    for(int i=0;i<36;++i) p2_mass[i]=numerator[i]/360.;
    const double p2_stiffness[]={
        1,1./6,1./6,-2./3,0,-2./3,
        1./6,.5,0,-2./3,0,0,
        1./6,0,.5,0,0,-2./3,
        -2./3,-2./3,0,8./3,-4./3,0,
        0,0,0,-4./3,8./3,-4./3,
        -2./3,0,-2./3,0,-4./3,8./3};
    const double p2_load[]={0,0,0,1./6,1./6,1./6};
    exact_cell_operators({3,2},triangle,6,p2_mass,p2_stiffness,p2_load);

    const std::array<Point,4> square{{{0,0,0},{1,0,0},{1,1,0},{0,1,0}}};
    // Tensor products of the two linear interval polynomials.
    const double q1_mass[]={4,2,1,2,2,4,2,1,1,2,4,2,2,1,2,4};
    const double q1_stiffness[]={4,-1,-2,-1,-1,4,-1,-2,-2,-1,4,-1,-1,-2,-1,4};
    double mass[16],stiffness[16];
    for(int i=0;i<16;++i) {mass[i]=q1_mass[i]/36.;stiffness[i]=q1_stiffness[i]/6.;}
    const double load[]={.25,.25,.25,.25};
    exact_cell_operators({4,1},square,4,mass,stiffness,load);

    auto translated=triangle;
    for(auto& p:translated) {p[0]+=8;p[1]-=4;p[2]+=3;}
    exact_cell_operators({3,2},translated,6,p2_mass,p2_stiffness,p2_load);
    const auto original=make_scalar_cell_quadrature(triangle,{3,2});
    const auto moved=make_scalar_cell_quadrature(translated,{3,2});
    for(std::size_t i=0;i<original.points.size();++i) {
        near(moved.points[i].position[0],original.points[i].position[0]+8,"Translated quadrature x");
        near(moved.points[i].position[1],original.points[i].position[1]-4,"Translated quadrature y");
        near(moved.points[i].position[2],3,"Translated XY-plane position");
    }
}

void tensor_reference_matrices() {
    const ScalarDiffusion2D material(3,1,2);
    // Direct integration of the nodal interpolation polynomial derivatives:
    // integral (3 Nx_i Nx_j + Nx_i Ny_j + Ny_i Nx_j + 2 Ny_i Ny_j).
    // Triangle moments are a! b!/(a+b+2)!; square moments are 1/((a+1)(b+1)).
    const int p1[]={7,-4,-3,-4,3,1,-3,1,2};
    const int p2[]={21,4,3,-16,0,-12, 4,9,-1,-16,4,0, 3,-1,6,0,4,-12,
                    -16,-16,0,48,-24,8, 0,4,4,-24,48,-32, -12,0,-12,8,-32,48};
    const int q1[]={13,-4,-8,-1, -4,7,-1,-2, -8,-1,13,-4, -1,-2,-4,7};
    const ScalarElementSpec specs[]={{3,1},{3,2},{4,1}};
    const int* matrices[]={p1,p2,q1};const double denominators[]={2,6,6};
    const double values[3][6]={{2,5,0},{2,5,0,3.5,2.5,1},{2,5,3,0}};
    const double loads[3][6]={{1./6,1./6,1./6},{0,0,0,1./6,1./6,1./6},{.25,.25,.25,.25}};
    for(int kind=0;kind<3;++kind) {
        const auto spec=specs[kind];
        const std::array<Point,4> coordinates=kind==2?
            std::array<Point,4>{{{0,0,0},{1,0,0},{1,1,0},{0,1,0}}}:
            std::array<Point,4>{{{0,0,0},{1,0,0},{0,1,0},{}}};
        const auto quadrature=make_scalar_cell_quadrature(coordinates,spec);
        const int n=quadrature.dofs;ScalarLocalSystem local(n),legacy(n),isotropic(n);
        const double reference[]={2,-3,5,7,-11,13};
        for(const auto& point:quadrature.points) {
            add_scalar_volume_point(local,point,material,0,1);
            add_scalar_volume_point(legacy,point,2.5,1.75,-.6,reference);
            add_scalar_volume_point(isotropic,point,ScalarDiffusion2D(2.5,0,2.5),1.75,-.6,reference);
        }
        require(legacy.matrix==isotropic.matrix&&legacy.rhs==isotropic.rhs,"kI must retain scalar matrix/RHS arithmetic");
        double energy=0;
        for(int i=0;i<n;++i) {
            near(local.rhs[i],loads[kind][i],"Tensor operator constant-source load");
            double row_sum=0;
            for(int j=0;j<n;++j) {
                near(local.matrix[n*i+j],matrices[kind][n*i+j]/denominators[kind],"Analytical anisotropic matrix");
                row_sum+=local.matrix[n*i+j];
                energy+=values[kind][i]*local.matrix[n*i+j]*values[kind][j];
            }
            near(row_sum,0,"Tensor constant nullspace");
        }
        // u=2+3x-2y: grad(u).K.grad(u)=23, independent of interpolation order.
        near(energy,kind==2?23:11.5,"Analytical anisotropic affine energy");
        if(kind==1) {
            // P2 exactly represents u=x^2+xy+2y^2. The energy density is
            // 18x^2+46xy+43y^2, whose triangle integral is exactly seven.
            const double quadratic[]={0,1,2,.25,1,.5};double quadratic_energy=0;
            for(int i=0;i<n;++i)for(int j=0;j<n;++j)
                quadratic_energy+=quadratic[i]*local.matrix[n*i+j]*quadratic[j];
            near(quadratic_energy,7,"Analytical anisotropic quadratic energy");
        }
        auto rotated=coordinates;
        for(auto& point:rotated) {
            const double x=point[0],y=point[1];
            point[0]=.6*x-.8*y+2;point[1]=.8*x+.6*y-3;
        }
        // R=[[3/5,-4/5],[4/5,3/5]]; R K R^T=[[7/5,1/5],[1/5,18/5]].
        const ScalarDiffusion2D rotated_material(7./5,1./5,18./5);
        const auto rotated_quadrature=make_scalar_cell_quadrature(rotated,spec);
        ScalarLocalSystem rotated_local(n);
        for(const auto& point:rotated_quadrature.points)
            add_scalar_volume_point(rotated_local,point,rotated_material,0,1);
        for(int i=0;i<n;++i) {
            near(rotated_local.rhs[i],loads[kind][i],"Rotated constant-source load");
            for(int j=0;j<n;++j)
                near(rotated_local.matrix[n*i+j],matrices[kind][n*i+j]/denominators[kind],"Jointly rotated geometry and material");
        }
    }

    // On x=r(2+s), y=s, Q1 still exactly represents each physical coordinate.
    // Anisotropic coordinate energies are area times Kxx, Kyy and Kxy.
    const std::array<Point,4> trapezoid{{{0,0,0},{2,0,0},{3,1,0},{0,1,0}}};
    const auto quadrature=make_scalar_cell_quadrature(trapezoid,{4,1});
    ScalarLocalSystem local(4);
    for(const auto& point:quadrature.points)add_scalar_volume_point(local,point,material,0,0);
    double xx=0,yy=0,xy=0;
    for(int i=0;i<4;++i)for(int j=0;j<4;++j) {
        xx+=trapezoid[i][0]*local.matrix[4*i+j]*trapezoid[j][0];
        yy+=trapezoid[i][1]*local.matrix[4*i+j]*trapezoid[j][1];
        xy+=trapezoid[i][0]*local.matrix[4*i+j]*trapezoid[j][1];
    }
    near(xx,7.5,"Distorted Q1 anisotropic x energy");near(yy,5,"Distorted Q1 anisotropic y energy");
    near(xy,2.5,"Distorted Q1 off-diagonal energy");
}

void affine_capacity_reference_matrices() {
    // Exact polynomial moments for c=1+x+2y: triangle moment
    // integral x^a y^b = a! b!/(a+b+2)!, square moment = 1/((a+1)(b+1)).
    // These nonuniform matrices distinguish pointwise weighting from evaluating
    // c at a cell center. The same weighted matrix must multiply history.
    const int p1[]={16,9,10,9,20,11,10,11,24};
    const int p2[]={60,-9,-14,-16,-64,-20, -9,84,-19,4,-4,-56,
                    -14,-19,108,-48,16,20, -16,4,-48,384,224,208,
                    -64,-4,16,224,512,240, -20,-56,20,208,240,448};
    const int q1[]={14,8,5,9,8,18,11,5,5,11,26,12,9,5,12,22};
    const int* matrices[]={p1,p2,q1};
    const double denominators[]={120,2520,72};
    const ScalarElementSpec specs[]={{3,1},{3,2},{4,1}};
    const double reference[]={2,-3,5,7,-11,13};
    for(int kind=0;kind<3;++kind)for(bool translated:{false,true}) {
        auto coordinates=kind==2?
            std::array<Point,4>{{{0,0,0},{1,0,0},{1,1,0},{0,1,0}}}:
            std::array<Point,4>{{{0,0,0},{1,0,0},{0,1,0},{}}};
        if(translated)for(auto& point:coordinates){point[0]+=3;point[1]+=2;}
        // A negative intercept is valid on the translated domain. Capacity
        // positivity is a mesh-domain condition, not positivity at the origin.
        const ScalarCapacity2D capacity(translated?-6:1,1,2);
        const auto quadrature=make_scalar_cell_quadrature(coordinates,specs[kind]);
        const int n=quadrature.dofs;ScalarLocalSystem local(n);
        for(const auto& point:quadrature.points)
            add_scalar_volume_point(local,point,0,capacity.evaluate(point.position[0],point.position[1]),0,reference);
        for(int i=0;i<n;++i) {
            double load=0;
            for(int j=0;j<n;++j) {
                const double expected=matrices[kind][n*i+j]/denominators[kind];
                near(local.matrix[n*i+j],expected,"Exact affine capacity mass matrix");
                load+=expected*reference[j];
            }
            near(local.rhs[i],load,"Exact affine capacity history load");
        }
    }
}

void distorted_affine_capacity_matrix() {
    // Trapezoid x=2r-rs/2, y=s, det(J)=2-s/2. Integrate the
    // polynomial c(x,y) Ni Nj det(J) on [0,1]^2 exactly; no diffusion
    // stiffness is compared here because its mapped integrand is rational.
    const std::array<Point,4> coordinates{{{0,0,0},{2,0,0},{1.5,1,0},{0,1,0}}};
    const auto quadrature=make_scalar_cell_quadrature(coordinates,{4,1});
    const ScalarCapacity2D capacity(1,1,2);ScalarLocalSystem local(4);
    const double reference[]={2,-3,5,7};
    for(const auto& point:quadrature.points)
        add_scalar_volume_point(local,point,0,capacity.evaluate(point.position[0],point.position[1]),0,reference);
    // Filled from rational monomial integration, independent of production
    // basis tabulation and quadrature implementation.
    const int numerator[]={1170,726,399,675, 726,1734,921,399,
                           399,921,1924,856, 675,399,856,1500};
    for(int i=0;i<4;++i) {
        double load=0;
        for(int j=0;j<4;++j) {
            const double expected=numerator[4*i+j]/2880.;
            near(local.matrix[4*i+j],expected,"Distorted Q1 affine capacity mass");
            load+=expected*reference[j];
        }
        near(local.rhs[i],load,"Distorted Q1 affine capacity history");
    }
}

void physical_geometry() {
    const std::array<Point,4> triangle{{{1,-2,0},{3,-1,0},{0,1,0},{}}};
    const auto t=make_scalar_cell_quadrature(triangle,{3,1});
    const double gradient[3][2]={{-2./7,-3./7},{3./7,1./7},{-1./7,2./7}};
    double area=0;
    for(const auto& p:t.points) {
        area+=p.weight;
        for(int a=0;a<3;++a) for(int d=0;d<2;++d)
            near(p.gradient[a][d],gradient[a][d],"Affine physical gradient");
    }
    near(area,3.5,"Skew triangle area");

    // Trapezoid map x=r*(2+s), y=s, detJ=2+s. The coordinate functions are
    // represented exactly by Q1, although individual stiffness entries have
    // rational integrands and are not claimed exactly integrated by Gauss-4.
    const std::array<Point,4> trapezoid{{{0,0,0},{2,0,0},{3,1,0},{0,1,0}}};
    const auto q=make_scalar_cell_quadrature(trapezoid,{4,1});
    ScalarLocalSystem m(4),k(4);
    double volume=0,integral_x=0,integral_y=0,integral_x2=0;
    for(const auto& p:q.points) {
        const double s=p.position[1],r=p.position[0]/(2+s);
        const double values[]={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};
        const double dr[]={s-1,1-s,s,-s},ds[]={r-1,-r,r,1-r};
        for(int i=0;i<4;++i) {
            near(p.value[i],values[i],"Bilinear geometry basis");
            near(p.gradient[i][0],dr[i]/(2+s),"Bilinear physical x gradient");
            near(p.gradient[i][1],ds[i]-r*dr[i]/(2+s),"Bilinear physical y gradient");
        }
        volume+=p.weight;integral_x+=p.weight*p.position[0];integral_y+=p.weight*p.position[1];
        integral_x2+=p.weight*p.position[0]*p.position[0];
        add_scalar_volume_point(m,p,0,1,1);
        add_scalar_volume_point(k,p,1,0,0);
    }
    near(volume,2.5,"Trapezoid area");near(integral_x,19./6,"Trapezoid first x moment");
    near(integral_y,4./3,"Trapezoid first y moment");near(integral_x2,65./12,"Trapezoid second x moment");
    const int right[]={0,1,1,0},top[]={0,0,1,1};
    const double x[]={0,2,3,0},y[]={0,0,1,1};
    double x_energy=0,y_energy=0,cross_energy=0;
    for(int i=0;i<4;++i) {
        near(m.rhs[i],top[i]?2./3:7./12,"Trapezoid constant-source load");
        double constant_action=0;
        for(int j=0;j<4;++j) {
            const double x_mass=right[i]==right[j]?1./3:1./6;
            const double y_mass=top[i]!=top[j]?5./12:top[i]?11./12:3./4;
            near(m.matrix[4*i+j],x_mass*y_mass,"Exact trapezoid mass");
            constant_action+=k.matrix[4*i+j];
            x_energy+=x[i]*k.matrix[4*i+j]*x[j];
            y_energy+=y[i]*k.matrix[4*i+j]*y[j];
            cross_energy+=x[i]*k.matrix[4*i+j]*y[j];
        }
        near(constant_action,0,"Q1 constant nullspace");
    }
    near(x_energy,2.5,"Physical linear x energy");near(y_energy,2.5,"Physical linear y energy");
    near(cross_energy,0,"Orthogonal coordinate-gradient energy");
}

void quadratic_trace() {
    const auto trace=tabulate_scalar_trace({3,2},.25);
    require(trace.dofs==3,"Quadratic trace count");
    near(trace.value[0],.375,"P2 first endpoint trace");
    near(trace.value[1],-.125,"P2 second endpoint trace");near(trace.value[2],.75,"P2 midpoint trace");
    const std::array<Point,2> edge{{{1,2,3},{4,6,3}}};
    const auto q=make_scalar_boundary_quadrature(edge,{3,2});
    near(q.length,5,"Trace length");near(q.normal[0],.8,"Oriented edge normal x");near(q.normal[1],-.6,"Oriented edge normal y");
    ScalarLocalSystem local(3);
    ScalarLocalSystem cached(local.dofs);
    cached.load_only=true;
    cached.matrix.fill(59.);
    for(const auto& p:q.points) {
        add_scalar_boundary_point(local,p,1,1);
        add_scalar_boundary_point(cached,p,1,1);
    }
    require(cached.rhs==local.rhs,"Cached trace load changed");
    for(double x:cached.matrix)require(x==59.,"Cached trace matrix was touched");
    // Integrals of the three quadratic interval interpolation polynomials.
    const int mass[]={4,-1,2,-1,4,2,2,2,16};
    const double load[]={5./6,5./6,10./3};
    for(int i=0;i<3;++i) {
        near(local.rhs[i],load[i],"Exact quadratic Neumann load");
        for(int j=0;j<3;++j) near(local.matrix[3*i+j],mass[3*i+j]/6.,"Exact quadratic Robin matrix");
    }
    const auto reverse=make_scalar_boundary_quadrature({edge[1],edge[0]},{3,2});
    ScalarLocalSystem reversed(3);
    for(const auto& p:reverse.points) add_scalar_boundary_point(reversed,p,1,1);
    const int permutation[]={1,0,2};
    for(int i=0;i<3;++i) {
        near(reversed.rhs[i],load[permutation[i]],"Reversed trace load");
        for(int j=0;j<3;++j) near(reversed.matrix[3*i+j],mass[3*permutation[i]+permutation[j]]/6.,"Reversed trace matrix");
    }
    near(reverse.normal[0],-.8,"Reversed normal x");near(reverse.normal[1],.6,"Reversed normal y");
}

void linear_trace() {
    // Endpoint interpolation integrates to L/2 and L/6 * [[2,1],[1,2]].
    // Both supported degree-one cell types share this two-DoF trace.
    for(const auto spec:{ScalarElementSpec{3,1},ScalarElementSpec{4,1}}) {
        const auto trace=tabulate_scalar_trace(spec,.25);
        require(trace.dofs==2,"Linear trace count");
        near(trace.value[0],.75,"Linear first endpoint trace");
        near(trace.value[1],.25,"Linear second endpoint trace");
        const auto q=make_scalar_boundary_quadrature({Point{1,2,3},Point{4,6,3}},spec);
        ScalarLocalSystem local(2);
        for(const auto& point:q.points)add_scalar_boundary_point(local,point,2,3);
        for(int i=0;i<2;++i) {
            near(local.rhs[i],5,"Exact linear Neumann load");
            for(int j=0;j<2;++j)near(local.matrix[2*i+j],i==j?5:2.5,"Exact linear Robin matrix");
        }
    }
}

void affine_robin_trace_matrices() {
    // Along this translated, rotated edge x=2+3t, y=1+4t and ds=5dt.
    // alpha=-2+2x-y=1+2t. Integrating the explicit interval polynomials
    // P1=(1-t,t), P2=(1-3t+2t^2,-t+2t^2,4t-4t^2) gives the
    // independent rational matrices below; no production quadrature is used
    // to construct the expected entries.
    const std::array<Point,2> edge{{{2,1,3},{5,5,3}}};
    const ScalarRobinCoefficient2D coefficient(-2,2,-1),constant(2,-0.,0.);
    const int p1[4]={15,10,10,25};
    const int p2[9]={5,-2,2,-2,11,6,2,6,32};
    for(const auto spec:{ScalarElementSpec{3,1},ScalarElementSpec{4,1},ScalarElementSpec{3,2}}) {
        const auto quadrature=make_scalar_boundary_quadrature(edge,spec);
        const auto reversed=make_scalar_boundary_quadrature({edge[1],edge[0]},spec);
        const int n=quadrature.dofs;const int* expected=n==2?p1:p2;
        const int permutation[3]={1,0,2};
        ScalarLocalSystem local(n),reverse(n),midpoint(n),zero_gradient(n),neumann(n);
        for(const auto& point:quadrature.points) {
            add_scalar_boundary_point(local,point,2,coefficient.evaluate(point.position[0],point.position[1]));
            add_scalar_boundary_point(midpoint,point,2,2);
            add_scalar_boundary_point(zero_gradient,point,2,constant.evaluate(point.position[0],point.position[1]));
            add_scalar_boundary_point(neumann,point,2,0);
        }
        ScalarLocalSystem trace(n);
        scalar_point::with_trace_size(n,[&](auto size) {
            require(decltype(size)::value==n,"Wrong trace kernel size");
            for(const auto& point:quadrature.points)
                scalar_point::boundary<decltype(size)::value>(trace,point,2,
                    coefficient.evaluate(point.position[0],point.position[1]));
        });
        require(trace.matrix==local.matrix&&trace.rhs==local.rhs,"Trace dispatch changed Robin arithmetic");
        for(const auto& point:reversed.points)
            add_scalar_boundary_point(reverse,point,2,coefficient.evaluate(point.position[0],point.position[1]));
        require(midpoint.matrix==zero_gradient.matrix&&midpoint.rhs==zero_gradient.rhs,
                "Zero-gradient Robin input changed historical boundary arithmetic");
        double midpoint_gap=0;
        for(int i=0;i<n;++i) {
            const double expected_load=n==2?5.:(i==2?20./3:5./3);
            near(local.rhs[i],expected_load,"Affine Robin must not multiply the prescribed load");
            near(reverse.rhs[i],expected_load,"Reversed affine Robin load");
            require(local.rhs[i]==neumann.rhs[i],"Robin coefficient entered the natural RHS");
            for(int j=0;j<n;++j) {
                near(local.matrix[n*i+j],expected[n*i+j]/6.,"Exact affine Robin trace matrix");
                near(reverse.matrix[n*i+j],expected[n*permutation[i]+permutation[j]]/6.,
                     "Reversed affine Robin trace permutation");
                midpoint_gap=std::max(midpoint_gap,std::abs(local.matrix[n*i+j]-midpoint.matrix[n*i+j]));
            }
        }
        require(midpoint_gap>.25,"Affine Robin oracle cannot distinguish midpoint coefficient substitution");
    }
}

void invalid_inputs() {
    const double nan=std::numeric_limits<double>::quiet_NaN(),inf=std::numeric_limits<double>::infinity();
    for(const auto spec:{ScalarElementSpec{4,2},ScalarElementSpec{3,0},ScalarElementSpec{5,1}})
        rejects([&]{(void)scalar_dof_count(spec);},"Unsupported scalar space was accepted");
    rejects([&]{(void)tabulate_scalar_basis({3,1},nan,0);},"Non-finite basis coordinate accepted");
    rejects([&]{(void)tabulate_scalar_trace({3,2},inf);},"Non-finite trace coordinate accepted");
    const std::array<Point,4> triangle{{{0,0,0},{1,0,0},{0,1,0},{}}};
    auto bad=triangle;bad[2]={2,0,0};
    rejects([&]{(void)make_scalar_cell_quadrature(bad,{3,1});},"Degenerate triangle accepted");
    bad=triangle;std::swap(bad[1],bad[2]);
    rejects([&]{(void)make_scalar_cell_quadrature(bad,{3,2});},"Inverted triangle accepted");
    bad=triangle;bad[1][0]=nan;
    rejects([&]{(void)make_scalar_cell_quadrature(bad,{3,1});},"Non-finite cell geometry accepted");
    const std::array<Point,4> folded{{{0,0,0},{1,0,0},{.2,.2,0},{0,1,0}}};
    rejects([&]{(void)make_scalar_cell_quadrature(folded,{4,1});},"Corner-inverted quadrilateral accepted");
    const std::array<Point,2> collapsed{{{1,2,0},{1,2,0}}};
    rejects([&]{(void)make_scalar_boundary_quadrature(collapsed,{3,2});},"Degenerate trace accepted");
    const std::array<Point,2> nonfinite{{{0,0,0},{1,inf,0}}};
    rejects([&]{(void)make_scalar_boundary_quadrature(nonfinite,{4,1});},"Non-finite trace geometry accepted");
    rejects([]{ScalarLocalSystem s(0);},"Zero local DoF count accepted");
    rejects([]{ScalarLocalSystem s(7);},"Oversized local DoF count accepted");
    const auto q=make_scalar_cell_quadrature(triangle,{3,1});
    ScalarLocalSystem local(3);
    rejects([&]{add_scalar_volume_point(local,q.points[0],nan,0,0);},"Non-finite diffusivity accepted");
    rejects([&]{add_scalar_volume_point(local,q.points[0],1,inf,0);},"Non-finite mass coefficient accepted");
    rejects([&]{add_scalar_volume_point(local,q.points[0],1,0,nan);},"Non-finite source accepted");
    rejects([&]{add_scalar_volume_point(local,q.points[0],1,0,0,nullptr,nan);},"Non-finite scalar reaction accepted");
    auto bad_point=q.points[0];bad_point.weight=nan;
    rejects([&]{add_scalar_volume_point(local,bad_point,1,0,0);},"Non-finite volume weight accepted");
    const ScalarDiffusion2D tensor(3,1,2);
    rejects([&]{add_scalar_volume_point(local,q.points[0],tensor,inf,0);},"Non-finite tensor mass coefficient accepted");
    rejects([&]{add_scalar_volume_point(local,q.points[0],tensor,0,nan);},"Non-finite tensor source accepted");
    rejects([&]{add_scalar_volume_point(local,q.points[0],tensor,0,0,nullptr,inf);},"Non-finite tensor reaction accepted");
    rejects([&]{add_scalar_volume_point(local,bad_point,tensor,0,0);},"Non-finite tensor volume weight accepted");
    const auto boundary=make_scalar_boundary_quadrature({Point{0,0,0},Point{1,0,0}},{3,1});
    ScalarLocalSystem edge(2);
    rejects([&]{add_scalar_boundary_point(edge,boundary.points[0],nan,0);},"Non-finite boundary load accepted");
    rejects([&]{add_scalar_boundary_point(edge,boundary.points[0],0,inf);},"Non-finite Robin coefficient accepted");
    auto bad_boundary=boundary.points[0];bad_boundary.weight=inf;
    rejects([&]{add_scalar_boundary_point(edge,bad_boundary,1,0);},"Non-finite boundary weight accepted");
}
} // namespace

int main() {
    try {
        material_values_and_validation();diffusion_law_values_and_validation();
        capacity_values_and_validation();reaction_values_and_validation();robin_values_and_validation();basis_values_and_gradients();
        exact_reference_matrices();tensor_reference_matrices();affine_capacity_reference_matrices();
        distorted_affine_capacity_matrix();
        physical_geometry();quadratic_trace();linear_trace();affine_robin_trace_matrices();invalid_inputs();
        std::cout<<"Scalar P1/P2/Q1 basis, isotropic/tensor cell/trace operators, affine diffusion/capacity/Robin, geometry and rejected inputs passed\n";
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
