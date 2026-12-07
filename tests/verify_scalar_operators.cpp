#include "eonsim/scalar_operators.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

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
    ScalarLocalSystem m(n),k(n),combined(n);
    const double reference[6]={2,-3,5,7,-11,13};
    for(const auto& point:q.points) {
        add_scalar_volume_point(m,point,0,1,0);
        add_scalar_volume_point(k,point,1,0,1);
        add_scalar_volume_point(combined,point,2.5,1.75,-.6,reference);
    }
    for(int i=0;i<n;++i) {
        double expected_rhs=-.6*load[i];
        for(int j=0;j<n;++j) {
            near(m.matrix[i*n+j],mass[i*n+j],"Exact consistent mass");
            near(k.matrix[i*n+j],stiffness[i*n+j],"Exact diffusion stiffness");
            near(combined.matrix[i*n+j],2.5*stiffness[i*n+j]+1.75*mass[i*n+j],"Combined local operator");
            expected_rhs+=1.75*mass[i*n+j]*reference[j];
        }
        near(m.rhs[i],0,"Mass without a reference has zero RHS");
        near(k.rhs[i],load[i],"Exact constant-source load");
        near(combined.rhs[i],expected_rhs,"Consistent-mass reference-field load");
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
    for(const auto& p:q.points) add_scalar_boundary_point(local,p,1,1);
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
    auto bad_point=q.points[0];bad_point.weight=nan;
    rejects([&]{add_scalar_volume_point(local,bad_point,1,0,0);},"Non-finite volume weight accepted");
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
        basis_values_and_gradients();exact_reference_matrices();physical_geometry();quadratic_trace();linear_trace();invalid_inputs();
        std::cout<<"Scalar P1/P2/Q1 basis, exact cell/trace operators, geometry and rejected inputs passed\n";
    } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
