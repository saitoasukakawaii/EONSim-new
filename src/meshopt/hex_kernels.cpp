#include "eonsim/meshopt_hex_kernels.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace eonsim::meshopt {
namespace {
using Tensor=Space3::Tensor<double>;
int index(int n,int i,int j,int k){return i+n*(j+n*k);}
void validate(int p,const std::vector<Point>& x) {
    if((p!=2&&p!=3)||x.size()!=static_cast<std::size_t>((p+1)*(p+1)*(p+1)))
        throw std::invalid_argument("Curved Hex requires Q2 or Q3 tensor nodes");
    for(const auto& v:x)for(double c:v)if(!std::isfinite(c))
        throw std::invalid_argument("Nonfinite curved Hex coordinates");
}
double determinant(const Tensor& a) {
    return a[0]*(a[4]*a[8]-a[5]*a[7])-a[1]*(a[3]*a[8]-a[5]*a[6])+a[2]*(a[3]*a[7]-a[4]*a[6]);
}
struct Interval {double lo=0,hi=0;};
double down(double x){return std::nextafter(x,-std::numeric_limits<double>::infinity());}
double up(double x){return std::nextafter(x,std::numeric_limits<double>::infinity());}
Interval exact(double x){return {x,x};}
Interval add(Interval a,Interval b){return {down(a.lo+b.lo),up(a.hi+b.hi)};}
Interval sub(Interval a,Interval b){return {down(a.lo-b.hi),up(a.hi-b.lo)};}
Interval mul(Interval a,Interval b) {
    const std::array<double,4> p{{a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi}};
    for(double v:p)if(!std::isfinite(v))return {-INFINITY,INFINITY};
    return {down(*std::min_element(p.begin(),p.end())),up(*std::max_element(p.begin(),p.end()))};
}
Interval times(Interval a,double x){return mul(a,exact(x));}
Interval divide(Interval a,double x){return {down(a.lo/x),up(a.hi/x)};}
using IPoint=std::array<Interval,3>;
using Net=std::array<IPoint,64>;
using IMat=std::array<Interval,9>;
Interval det_bound(const IMat& a) {
    return add(sub(mul(a[0],sub(mul(a[4],a[8]),mul(a[5],a[7]))),
                   mul(a[1],sub(mul(a[3],a[8]),mul(a[5],a[6])))),
                   mul(a[2],sub(mul(a[3],a[7]),mul(a[4],a[6]))));
}
template<class Work> void lines(int n,int axis,Work&& work) {
    for(int a=0;a<n;++a)for(int b=0;b<n;++b) {
        std::array<int,4> ids{};
        for(int t=0;t<n;++t) {
            int q[3]{};q[axis]=t;q[(axis+1)%3]=a;q[(axis+2)%3]=b;
            ids[t]=index(n,q[0],q[1],q[2]);
        }
        work(ids);
    }
}
// Exact rational interpolation-to-Bernstein transform, with outward rounding.
// Translating first limits interval inflation on small elements far from origin.
Net bernstein(int p,const std::vector<Point>& x) {
    const int n=p+1;Net net{};
    for(std::size_t a=0;a<x.size();++a)for(int c=0;c<3;++c)net[a][c]=sub(exact(x[a][c]),exact(x[0][c]));
    for(int axis=0;axis<3;++axis)lines(n,axis,[&](const auto& ids) {
        for(int c=0;c<3;++c) {
            Interval v[4]{};for(int i=0;i<n;++i)v[i]=net[ids[i]][c];
            if(p==2)net[ids[1]][c]=sub(times(v[1],2),divide(add(v[0],v[2]),2));
            else {
                net[ids[1]][c]=divide(add(sub(sub(times(v[1],54),times(v[2],27)),times(v[0],15)),times(v[3],6)),18);
                net[ids[2]][c]=divide(add(sub(sub(times(v[2],54),times(v[1],27)),times(v[3],15)),times(v[0],6)),18);
            }
        }
    });
    return net;
}
std::pair<Net,Net> split(const Net& net,int p,int axis) {
    Net left{},right{};const int n=p+1;
    lines(n,axis,[&](const auto& ids) {
        for(int c=0;c<3;++c) {
            Interval work[4]{};for(int i=0;i<n;++i)work[i]=net[ids[i]][c];
            left[ids[0]][c]=work[0];right[ids[p]][c]=work[p];
            for(int k=1;k<=p;++k) {
                for(int i=0;i<=p-k;++i)work[i]=divide(add(work[i],work[i+1]),2);
                left[ids[k]][c]=work[0];right[ids[p-k]][c]=work[p-k];
            }
        }
    });
    return {left,right};
}
Interval bound(const Net& net,int p,const std::array<int,3>& depth) {
    IMat j{};const int n=p+1;
    for(int axis=0;axis<3;++axis)for(int c=0;c<3;++c) {
        Interval range{INFINITY,-INFINITY};
        lines(n,axis,[&](const auto& ids) {
            for(int t=0;t<p;++t) {
                const auto v=times(sub(net[ids[t+1]][c],net[ids[t]][c]),std::ldexp(double(p),depth[axis]));
                range.lo=std::min(range.lo,v.lo);range.hi=std::max(range.hi,v.hi);
            }
        });
        j[3*c+axis]=range;
    }
    return det_bound(j);
}
double certify(const Net& net,int p,double floor,std::array<int,3> depth,int level,int& budget) {
    if(--budget<0||level>24)throw StepRejected("Curved Hex Jacobian certification exhausted");
    const auto q=bound(net,p,depth);
    if(std::isfinite(q.lo)&&std::isfinite(q.hi)&&q.lo>floor)return q.lo;
    if(q.hi<=floor)throw StepRejected("Curved Hex has nonpositive or below-floor Jacobian");
    const int axis=level%3;
    const auto children=split(net,p,axis);++depth[axis];
    const auto left=certify(children.first,p,floor,depth,level+1,budget);
    const auto right=certify(children.second,p,floor,depth,level+1,budget);
    return std::min(left,right);
}
struct QPoint {std::array<Point,64> gradients{};double weight=0;};
std::vector<QPoint> quadrature(int p) {
    // Five-point Gauss on [0,1]. For Q3 the determinant has coordinate
    // degree <=8; this integrates signed volume exactly in exact arithmetic.
    constexpr double q[5]{.046910077030668,.230765344947158,.5,.769234655052841,.953089922969332};
    constexpr double w[5]{.118463442528095,.239314335249683,.284444444444444,.239314335249683,.118463442528095};
    const int n=p+1;double v[5][4]{},d[5][4]{};
    for(int a=0;a<5;++a)for(int i=0;i<n;++i) {
        const auto xi=double(i)/p;v[a][i]=1;
        for(int j=0;j<n;++j)if(j!=i)v[a][i]*=(q[a]-double(j)/p)/(xi-double(j)/p);
        for(int j=0;j<n;++j)if(j!=i) {
            double term=1/(xi-double(j)/p);
            for(int k=0;k<n;++k)if(k!=i&&k!=j)term*=(q[a]-double(k)/p)/(xi-double(k)/p);
            d[a][i]+=term;
        }
    }
    std::vector<QPoint> out;out.reserve(125);
    for(int k=0;k<5;++k)for(int j=0;j<5;++j)for(int i=0;i<5;++i) {
        QPoint a;a.weight=w[i]*w[j]*w[k];
        for(int c=0;c<n;++c)for(int b=0;b<n;++b)for(int u=0;u<n;++u)
            a.gradients[index(n,u,b,c)]={d[i][u]*v[j][b]*v[k][c],v[i][u]*d[j][b]*v[k][c],v[i][u]*v[j][b]*d[k][c]};
        out.push_back(a);
    }
    return out;
}
const std::vector<QPoint>& rule(int p) {
    static const auto q2=quadrature(2),q3=quadrature(3);
    return p==2?q2:q3;
}
Tensor jacobian(const std::vector<Point>& x,const QPoint& q) {
    Tensor j{};
    for(std::size_t a=1;a<x.size();++a)for(int i=0;i<3;++i)for(int k=0;k<3;++k)
        j[3*i+k]+=(x[a][i]-x[0][i])*q.gradients[a][k];
    return j;
}
Tensor normalized_metric(const Tensor& m) {
    validate_metric(m);double l[3][3]{};
    for(int i=0;i<3;++i)for(int j=0;j<=i;++j) {
        double v=m[3*i+j];for(int k=0;k<j;++k)v-=l[i][k]*l[j][k];
        l[i][j]=i==j?std::sqrt(v):v/l[j][j];
    }
    const auto scale=std::cbrt(1/(l[0][0]*l[1][1]*l[2][2]));
    if(!(scale>0)||!std::isfinite(scale))throw std::invalid_argument("Invalid Hex target metric density");
    Tensor c{};for(int i=0;i<3;++i)for(int j=0;j<3;++j)c[3*i+j]=scale*l[j][i];
    return c;
}
struct TargetData {Tensor c;double length,volume,poisson;};
TargetData target_data(const HexTarget& t) {
    if(!(t.volume>0)||!std::isfinite(t.volume)||!(t.poisson>=0&&t.poisson<.49))
        throw std::invalid_argument("Invalid curved Hex target");
    return {normalized_metric(t.metric),std::cbrt(t.volume),t.volume,t.poisson};
}
Tensor mapped(const Tensor& j,const TargetData& t) {
    Tensor f{};
    for(int i=0;i<3;++i)for(int k=0;k<3;++k)for(int a=0;a<3;++a)
        f[3*i+k]+=t.c[3*i+a]*j[3*a+k]/t.length;
    return f;
}
double chain(const TargetData& t,int i,int a){return t.c[3*i+a]/t.length;}
}
double certify_hex_jacobian(int degree,const std::vector<Point>& x,double floor) {
    validate(degree,x);
    if(!(floor>=0)||!std::isfinite(floor))throw std::invalid_argument("Invalid curved Hex Jacobian floor");
    int budget=8192;return certify(bernstein(degree,x),degree,floor,{},0,budget);
}
HexQuality hex_quality(int degree,const std::vector<Point>& x,double floor) {
    HexQuality q{certify_hex_jacobian(degree,x,floor),1,0};
    for(const auto& qp:rule(degree)) {
        const auto j=jacobian(x,qp);const auto det=determinant(j);
        double norm=0;for(double v:j)norm+=v*v;
        if(!(det>floor)||!std::isfinite(det)||!(norm>0)||!std::isfinite(norm))
            throw StepRejected("Invalid curved Hex quadrature geometry");
        q.sample_mean_ratio=std::min(q.sample_mean_ratio,3*std::pow(det,2./3.)/norm);
        q.volume+=qp.weight*det;
    }
    if(!(q.volume>0)||!std::isfinite(q.volume))throw StepRejected("Invalid curved Hex volume");
    return q;
}
HexElement hex_tmop_element(int degree,const std::vector<Point>& x,const HexTarget& target,bool tangent) {
    validate(degree,x);const auto t=target_data(target);
    const int n=static_cast<int>(x.size()),nd=3*n;
    HexElement result;result.residual.resize(nd);if(tangent)result.tangent.resize(nd*nd);
    for(const auto& q:rule(degree)) {
        const auto response=nhk_m94(mapped(jacobian(x,q),t),1,t.poisson,tangent);
        const auto w=q.weight*t.volume;result.energy+=w*response.energy;
        double stress[3][3]{},material[3][3][3][3]{};
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)for(int a=0;a<3;++a) {
            stress[i][k]+=chain(t,a,i)*response.first_piola[3*a+k];
            if(tangent)for(int j=0;j<3;++j)for(int l=0;l<3;++l)for(int b=0;b<3;++b)
                material[i][k][j][l]+=chain(t,a,i)*response.tangent[Space3::derivative(a,k,b,l)]*chain(t,b,j);
        }
        for(int a=0;a<n;++a)for(int i=0;i<3;++i) {
            const int row=3*a+i;
            for(int k=0;k<3;++k)result.residual[row]+=w*stress[i][k]*q.gradients[a][k];
            if(tangent)for(int b=0;b<n;++b)for(int j=0;j<3;++j) {
                double v=0;
                for(int k=0;k<3;++k)for(int l=0;l<3;++l)
                    v+=q.gradients[a][k]*material[i][k][j][l]*q.gradients[b][l];
                result.tangent[row*nd+3*b+j]+=w*v;
            }
        }
    }
    if(!std::isfinite(result.energy))throw StepRejected("Nonfinite Hex target energy");
    for(double v:result.residual)if(!std::isfinite(v))throw StepRejected("Nonfinite Hex target residual");
    for(double v:result.tangent)if(!std::isfinite(v))throw StepRejected("Nonfinite Hex target tangent");
    return result;
}
std::vector<double> hex_tmop_action(int degree,const std::vector<Point>& x,const HexTarget& target,
                                    const std::vector<double>& direction) {
    validate(degree,x);const auto t=target_data(target);const auto n=x.size();
    if(direction.size()!=3*n)throw std::invalid_argument("Hex target direction size mismatch");
    std::vector<Point> v(n);for(std::size_t a=0;a<n;++a)for(int i=0;i<3;++i)v[a][i]=direction[3*a+i];
    std::vector<double> result(3*n);
    for(const auto& q:rule(degree)) {
        const auto response=nhk_m94(mapped(jacobian(x,q),t),1,t.poisson,true);
        const auto df=mapped(jacobian(v,q),t);Tensor dp{};
        for(int i=0;i<9;++i)for(int j=0;j<9;++j)dp[i]+=response.tangent[9*i+j]*df[j];
        for(std::size_t a=0;a<n;++a)for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int k=0;k<3;++k)
            result[3*a+i]+=q.weight*t.volume*chain(t,j,i)*dp[3*j+k]*q.gradients[a][k];
    }
    for(double v_:result)if(!std::isfinite(v_))throw StepRejected("Nonfinite Hex target action");
    return result;
}
}
