#include "eonsim/nurbs.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace {
using namespace eonsim::iga;
using Hessian = std::array<double,6>;

double worst = 0.;
void check(bool ok, const char* message) {
    if(!ok) throw std::runtime_error(message);
}
void near(double a, double b, const char* name) {
    const double err = std::abs(a-b)/(1.+std::abs(b));
    check(err<2.e-12,name);
    worst = std::max(err,worst);
}
template<class F> void reject(F f) {
    try { f(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid NURBS input was accepted");
}

// Independent scalar recursion, including repeated interior knots.
long double basis(const std::vector<double>& t, int i, int p, long double x, int derivative) {
    if(derivative>p) return 0.;
    if(!p) return x>=t[i] && x<t[i+1] ? 1. : 0.;
    const int lower = derivative ? derivative-1 : 0;
    long double result = 0.;
    if(t[i+p]>t[i])
        result += (derivative ? p : x-t[i])*basis(t,i,p-1,x,lower)/(t[i+p]-t[i]);
    if(t[i+p+1]>t[i+1])
        result += (derivative ? -p : t[i+p+1]-x)*basis(t,i+1,p-1,x,lower)/(t[i+p+1]-t[i+1]);
    return result;
}

double node(int degree, int q) {
    if(degree==1) return (q ? 1. : -1.)/std::sqrt(3.);
    if(degree==2) return (q-1)*std::sqrt(3./5.);
    const double x = std::sqrt((3.+(q==0 || q==3 ? 2. : -2.)*std::sqrt(6./5.))/7.);
    return q<2 ? -x : x;
}

void direct(const Patch& p, const Span& s, std::size_t q, const Sample& point, const Hessian& h) {
    const auto n = p.shape();
    const auto first = s.indices().front();
    const std::size_t start[] = {first%n[0], (first/n[0])%n[1], first/(n[0]*n[1])};
    long double b[3][4][3]{};
    for(int d=0; d<3; ++d) {
        const int degree = p.degree[d], width = degree+1;
        const auto& t = p.knots[d];
        const auto k = start[d]+degree;
        const long double x = t[k]+(1.+node(degree,q%width))*0.5*(t[k+1]-t[k]);
        q /= width;
        for(int i=0; i<width; ++i) for(int m=0; m<3; ++m)
            b[d][i][m] = basis(t,start[d]+i,degree,x,m);
    }
    // Fully expanded tensor products. Do not use the factorized implementation's
    // control map or its rational quotient recurrence for this oracle.
    const int order[10][3] = {{0,0,0},{1,0,0},{0,1,0},{0,0,1},{2,0,0},{0,2,0},
                              {0,0,2},{0,1,1},{1,0,1},{1,1,0}};
    long double a[10]{}, den[10]{};
    std::size_t l = 0;
    for(int k=0; k<=p.degree[2]; ++k) for(int j=0; j<=p.degree[1]; ++j)
        for(int i=0; i<=p.degree[0]; ++i) {
            const auto id = start[0]+i+n[0]*(start[1]+j+n[1]*(start[2]+k));
            check(s.indices().at(l++)==id,"Incorrect local support");
            for(int m=0; m<10; ++m) {
                const long double r = b[0][i][order[m][0]]*b[1][j][order[m][1]]*
                                      b[2][k][order[m][2]]*p.weights[id];
                a[m] += r*p.control[id][0];
                den[m] += r;
            }
        }
    const long double z = 1./den[0];
    near(point.value,a[0]*z,"Direct NURBS value");
    for(int i=1; i<=3; ++i)
        near(point.grad[i-1],a[i]*z-a[0]*den[i]*z*z,"Direct NURBS gradient");
    const int pair[6][2] = {{1,1},{2,2},{3,3},{2,3},{3,1},{1,2}};
    for(int m=0; m<6; ++m) {
        const int i=pair[m][0], j=pair[m][1];
        near(h[m],a[4+m]*z-(a[i]*den[j]+a[j]*den[i]+a[0]*den[4+m])*z*z+
             2.*a[0]*den[i]*den[j]*z*z*z,"Direct NURBS Hessian");
    }
}

void compare(Patch p, bool rational, std::size_t expected) {
    const auto n = p.shape();
    for(std::size_t i=0; i<n[0]*n[1]*n[2]; ++i) {
        p.control.push_back({std::sin(0.73*i),0.,0.});
        p.weights.push_back(rational ? 1.+0.77*std::cos(1.41*i) : 2.);
    }
    const auto spans = make_spans(p);
    check(spans.size()==expected,"Incorrect nonempty span count");
    double volume=0.;
    std::vector<Sample> y, second;
    std::vector<Hessian> h;
    std::vector<double> back;
    for(const auto& s:spans) {
        std::vector<double> x;
        for(auto i:s.indices()) x.push_back(p.control[i][0]);
        s.evaluate(x,y);
        s.evaluate_second(x,second,h);
        check(y.size()==s.weights().size() && y.size()==h.size() && y.size()==second.size(),
              "Incorrect output extent");
        const auto len = s.lengths();
        const auto measure = std::accumulate(s.weights().begin(),s.weights().end(),0.);
        near(measure,len[0]*len[1]*len[2],"Span integration weight");
        volume += measure;
        std::vector<Sample> test(y.size());
        double lhs = 0.;
        for(std::size_t q=0; q<y.size(); ++q) {
            direct(p,s,q,second[q],h[q]);
            near(y[q].value,second[q].value,"Forward value mismatch");
            test[q].value = std::cos(0.39*q);
            lhs += y[q].value*test[q].value;
            for(int d=0; d<3; ++d) {
                near(y[q].grad[d],second[q].grad[d],"Forward gradient mismatch");
                test[q].grad[d] = std::sin(0.31*q+d);
                lhs += y[q].grad[d]*test[q].grad[d];
            }
        }
        s.transpose(test,back);
        check(back.size()==x.size(),"Transpose output size");
        near(std::inner_product(x.begin(),x.end(),back.begin(),0.),lhs,"Adjoint identity");
        std::fill(x.begin(),x.end(),1.);
        s.evaluate_second(x,second,h);
        for(std::size_t q=0; q<second.size(); ++q) {
            near(second[q].value,1.,"Partition of unity");
            for(double g:second[q].grad) near(g,0.,"Constant gradient");
            for(double v:h[q]) near(v,0.,"Constant Hessian");
        }
    }
    double exact=1.;
    for(const auto& knots:p.knots) exact *= knots.back()-knots.front();
    near(volume,exact,"Integrated parameter volume");
}

Patch annulus() {
    Patch p;
    p.degree={1,2,1};
    p.knots[0]=p.knots[2]={0.,0.,1.,1.};
    p.knots[1]={0.,0.,0.,1.,1.,1.};
    for(int k=0; k<2; ++k) for(int j=0; j<3; ++j) for(double r:{1.,2.}) {
        p.control.push_back({j==2 ? 0. : r, j==0 ? 0. : r, double(k)});
        p.weights.push_back(j==1 ? std::sqrt(0.5) : 1.);
    }
    return p;
}

void circle() {
    const auto p = annulus();
    const auto s = make_spans(p).at(0);
    std::vector<Sample> x[2];
    std::vector<Hessian> h[2];
    for(int d=0; d<2; ++d) {
        std::vector<double> c;
        for(auto i:s.indices()) c.push_back(p.control[i][d]);
        s.evaluate_second(c,x[d],h[d]);
    }
    for(std::size_t q=0; q<s.weights().size(); ++q) {
        const auto& a=x[0][q];
        const auto& b=x[1][q];
        const double r=1.5+0.5*node(1,q%2);
        near(a.value*a.value+b.value*b.value,r*r,"Exact quarter circle");
        near(a.value*a.grad[1]+b.value*b.grad[1],0.,"Circle tangent");
        near(a.value*h[0][q][1]+b.value*h[1][q][1]+
             a.grad[1]*a.grad[1]+b.grad[1]*b.grad[1],0.,"Circle curvature");
    }
}

void invalid_inputs() {
    auto p=annulus();
    const auto s=make_spans(p).at(0);
    std::vector<Sample> y;
    std::vector<Hessian> h;
    std::vector<double> x;
    reject([&]{ s.evaluate(x,y); });
    reject([&]{ s.evaluate_second(x,y,h); });
    reject([&]{ s.transpose(y,x); });
    for(double bad:{0.,-1.,std::numeric_limits<double>::quiet_NaN()}) {
        p.weights[3]=bad;
        reject([&]{ make_spans(p); });
    }
    p=annulus(); p.weights.pop_back();
    reject([&]{ make_spans(p); });
    p=annulus(); p.control[1][2]=std::numeric_limits<double>::infinity();
    reject([&]{ make_spans(p); });
    p=annulus(); p.knots[0]={0.,0.,0.1,0.1,1.,1.};
    reject([&]{ p.shape(); });
    p.knots[0]={0.,0.,0.,1.,1.};
    reject([&]{ p.shape(); });
    p.knots[0]={0.,0.,0.8,0.6,1.,1.};
    reject([&]{ p.shape(); });
    p=annulus(); p.degree[0]=4;
    reject([&]{ p.shape(); });
}
} // namespace

int main() try {
    Patch p;
    p.degree={3,2,1};
    p.knots[0]={-1.,-1.,-1.,-1.,-0.65,-0.65,0.3,1.,1.,1.,1.};
    p.knots[1]={2.,2.,2.,2.4,2.4,4.,4.,4.};
    p.knots[2]={0.,0.,0.7,1.,1.};
    compare(p,true,12);
    p.degree={3,3,3};
    for(auto& t:p.knots) t={0.,0.,0.,0.,1.,1.,1.,1.};
    compare(p,false,1);
    compare(p,true,1);
    circle();
    invalid_inputs();
    std::cout << "NURBS tensor action and transpose passed, max scaled error " << worst << '\n';
    return 0;
} catch(const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
