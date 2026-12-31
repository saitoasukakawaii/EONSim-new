#include "eonsim/scalar3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim {
namespace {
using Matrix=std::array<Point,3>;
const CellTopology3D tet{
    4,4,{{{0,0,0},{1,0,0},{0,1,0},{0,0,1}}},
    {{{1,2,3,0},{0,3,2,0},{0,1,3,0},{0,2,1,0}}},{{3,3,3,3}}};
const CellTopology3D pyramid{
    5,5,{{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{.5,.5,1}}},
    {{{0,3,2,1},{0,1,4,0},{1,2,4,0},{2,3,4,0},{3,0,4,0}}},{{4,3,3,3,3}}};
const CellTopology3D prism{
    6,5,{{{0,0,0},{1,0,0},{0,1,0},{0,0,1},{1,0,1},{0,1,1}}},
    {{{0,2,1,0},{3,4,5,0},{0,1,4,3},{1,2,5,4},{2,0,3,5}}},{{3,3,4,4,4}}};
const CellTopology3D hex{
    8,6,{{{0,0,0},{1,0,0},{1,1,0},{0,1,0},{0,0,1},{1,0,1},{1,1,1},{0,1,1}}},
    {{{0,3,2,1},{4,5,6,7},{0,1,5,4},{1,2,6,5},{2,3,7,6},{3,0,4,7}}},{{4,4,4,4,4,4}}};
constexpr std::array<double,4> gauss_x{{
    .069431844202973712388,.33000947820757186760,.66999052179242813240,.93056815579702628761}};
constexpr std::array<double,4> gauss_w{{
    .17392742256872692869,.32607257743127307131,.32607257743127307131,.17392742256872692869}};
Point cross(const Point& a,const Point& b) {
    return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
}
double dot(const Point& a,const Point& b) {return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
Point multiply(const Matrix& a,const Point& b) {return {dot(a[0],b),dot(a[1],b),dot(a[2],b)};}
struct Mapped { Scalar3DPoint point; Matrix jacobian{}; double determinant=0; };
Mapped map_point(const std::array<Point,8>& x,int vertices,const Point& reference) {
    const auto basis=tabulate_scalar3d(vertices,reference);
    Mapped mapped;
    mapped.determinant=map_volume_basis(x,vertices,basis,mapped.point,&mapped.jacobian,nullptr);
    return mapped;
}

// Each Hex8 or Prism6 Jacobian column is a convex combination of its
// oriented parallel reference edges. Multilinearity then encloses det J by
// the triple products of all choices of one edge from each family. A failed
// sufficient test falls through to the tighter subdivided interval proof.
// For the collapsed pyramid the *scaled* determinant is bilinear on the
// base, so just the four corner triples suffice.
bool positive_edge_hull(const std::array<Point,8>& x,int n) {
    double scale=0.;
    for(int a=1;a<n;++a)for(int i=0;i<3;++i)
        scale=std::max(scale,std::abs(x[a][i]-x[0][i]));
    // Edges have magnitude <= 2*scale per coordinate. Six triple products,
    // each with three edge subtractions, two products and <=5 sums, give
    // absolute error <= 48 * gamma(10) * scale^3. Leave an extra factor
    // for rounding the scale/threshold and for the pyramid resolution test.
    // Extreme ranges use outward-rounded intervals as before.
    if(!(scale>1.e-90&&scale<1.e90))return false;
    const double limit=1024.*std::numeric_limits<double>::epsilon()*scale*scale*scale;
    const auto edge=[&](int a,int b)->Point {
        return {x[b][0]-x[a][0],x[b][1]-x[a][1],x[b][2]-x[a][2]};
    };
    if(n==5) {
        for(int a=0;a<4;++a)
            if(!(dot(cross(edge(a,(a+1)%4),edge(a,(a+3)%4)),edge(a,4))>limit))return false;
        return true;
    }
    const auto positive=[&](const auto& r,const auto& s,const auto& t) {
        for(const auto& u:r)for(const auto& v:s) {
            const auto normal=cross(u,v);
            for(const auto& w:t)if(!(dot(normal,w)>limit))return false;
        }
        return true;
    };
    if(n==6)return positive(std::array{edge(0,1),edge(3,4)},std::array{edge(0,2),edge(3,5)},
                            std::array{edge(0,3),edge(1,4),edge(2,5)});
    return positive(std::array{edge(0,1),edge(3,2),edge(4,5),edge(7,6)},
                    std::array{edge(0,3),edge(1,2),edge(4,7),edge(5,6)},
                    std::array{edge(0,4),edge(1,5),edge(2,6),edge(3,7)});
}

// Outward-rounded arithmetic encloses the derivatives of the exact map of the
// supplied floating point coordinates. A component of the Hex Jacobian is
// bilinear on a reference box; Prism derivatives are affine in t or in (r,s).
// Their component bounds therefore follow from subcell vertices. Interval
// determinants certify positivity everywhere, rather than just at Gauss points.
struct Interval {
    double lo=0,hi=0;
    Interval()=default;
    Interval(double value):lo(value),hi(value) {}
    Interval(double lower,double upper):lo(lower),hi(upper) {}
};
double down(double x) {return std::nextafter(x,-std::numeric_limits<double>::infinity());}
double up(double x) {return std::nextafter(x,std::numeric_limits<double>::infinity());}
Interval operator+(Interval a,Interval b) {return {down(a.lo+b.lo),up(a.hi+b.hi)};}
Interval operator-(Interval a,Interval b) {return {down(a.lo-b.hi),up(a.hi-b.lo)};}
Interval operator*(Interval a,Interval b) {
    const std::array<double,4> values{{a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi}};
    for(double value:values)if(std::isnan(value))return {-INFINITY,INFINITY};
    return {down(*std::min_element(values.begin(),values.end())),up(*std::max_element(values.begin(),values.end()))};
}
using IntervalMatrix=std::array<std::array<Interval,3>,3>;
IntervalMatrix interval_jacobian(const std::array<Point,8>& x,int vertices,const Point& p) {
    IntervalMatrix j{};
    const Interval r(p[0]),s(p[1]),t(p[2]),one(1);
    for(int d=0;d<3;++d) {
        const auto edge=[&](int a,int b){return Interval(x[b][d])-Interval(x[a][d]);};
        if(vertices==4) {j[d]={edge(0,1),edge(0,2),edge(0,3)};}
        else if(vertices==6) {
            j[d][0]=(one-t)*edge(0,1)+t*edge(3,4);
            j[d][1]=(one-t)*edge(0,2)+t*edge(3,5);
            j[d][2]=(one-r-s)*edge(0,3)+r*edge(1,4)+s*edge(2,5);
        } else {
            j[d][0]=(one-s)*(one-t)*edge(0,1)+s*(one-t)*edge(3,2)+(one-s)*t*edge(4,5)+s*t*edge(7,6);
            j[d][1]=(one-r)*(one-t)*edge(0,3)+r*(one-t)*edge(1,2)+(one-r)*t*edge(4,7)+r*t*edge(5,6);
            j[d][2]=(one-r)*(one-s)*edge(0,4)+r*(one-s)*edge(1,5)+r*s*edge(2,6)+(one-r)*s*edge(3,7);
        }
    }
    return j;
}
Interval determinant(const IntervalMatrix& j) {
    return j[0][0]*(j[1][1]*j[2][2]-j[1][2]*j[2][1])
          -j[0][1]*(j[1][0]*j[2][2]-j[1][2]*j[2][0])
          +j[0][2]*(j[1][0]*j[2][1]-j[1][1]*j[2][0]);
}
// x = (1-t) B(r,s) + t A. The chart collapses at t=1, so certify the
// scaled determinant det(B_r,B_s,A-B) instead. For bilinear B the scalar
// triple product is bilinear in (r,s) and is bounded by its four corner
// values. The two cyclic edges at each corner give the same orientation.
void certify_pyramid(const std::array<Point,8>& x) {
    double scale=0;
    for(int a=1;a<5;++a)for(int i=0;i<3;++i)scale=std::max(scale,std::abs(x[a][i]-x[0][i]));
    const double threshold=128*std::numeric_limits<double>::epsilon()*scale*scale*scale;
    for(int a=0;a<4;++a) {
        IntervalMatrix j{};
        for(int i=0;i<3;++i) {
            const auto edge=[&](int b){return Interval(x[b][i])-Interval(x[a][i]);};
            j[i]={edge((a+1)%4),edge((a+3)%4),edge(4)};
        }
        const auto range=determinant(j);
        if(!(range.lo>threshold)||!std::isfinite(range.hi))
            throw std::runtime_error("Pyramid5 requires a positive, well-resolved scaled Jacobian");
    }
}
template<std::size_t N>
Interval jacobian_bound(const std::array<Point,8>& x,int vertices,const std::array<Point,N>& corners) {
    auto bound=interval_jacobian(x,vertices,corners[0]);
    for(std::size_t a=1;a<N;++a) {
        const auto next=interval_jacobian(x,vertices,corners[a]);
        for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
            bound[i][j].lo=std::min(bound[i][j].lo,next[i][j].lo);
            bound[i][j].hi=std::max(bound[i][j].hi,next[i][j].hi);
        }
    }
    return determinant(bound);
}
bool certified(Interval range,int depth,int& budget) {
    if(--budget<0||depth>7)throw std::runtime_error("Scalar 3D geometry cannot certify a positive Jacobian within the subdivision bound");
    if(range.lo>0&&std::isfinite(range.hi))return true;
    if(!(range.hi>0))throw std::runtime_error("Scalar 3D geometry has a nonpositive Jacobian");
    return false;
}
void certify_hex(const std::array<Point,8>& x,const Point& lower,const Point& upper,int depth,int& budget) {
    std::array<Point,8> corners{};
    for(int a=0;a<8;++a)for(int d=0;d<3;++d)corners[a][d]=(a&(1<<d))?upper[d]:lower[d];
    if(certified(jacobian_bound(x,8,corners),depth,budget))return;
    Point middle{};for(int d=0;d<3;++d)middle[d]=.5*(lower[d]+upper[d]);
    for(int a=0;a<8;++a) {
        Point lo{},hi{};
        for(int d=0;d<3;++d) {lo[d]=(a&(1<<d))?middle[d]:lower[d];hi[d]=(a&(1<<d))?upper[d]:middle[d];}
        certify_hex(x,lo,hi,depth+1,budget);
    }
}
void certify_prism(const std::array<Point,8>& x,const std::array<Point,3>& triangle,
                   double lower,double upper,int depth,int& budget) {
    std::array<Point,6> corners{};
    for(int a=0;a<3;++a) {corners[a]=triangle[a];corners[a][2]=lower;corners[a+3]=triangle[a];corners[a+3][2]=upper;}
    if(certified(jacobian_bound(x,6,corners),depth,budget))return;
    std::array<Point,3> mid{};
    for(int a=0;a<3;++a)for(int d=0;d<2;++d)mid[a][d]=.5*(triangle[a][d]+triangle[(a+1)%3][d]);
    const std::array<std::array<Point,3>,4> children{{
        {{triangle[0],mid[0],mid[2]}},{{mid[0],triangle[1],mid[1]}},
        {{mid[2],mid[1],triangle[2]}},{{mid[0],mid[1],mid[2]}}}};
    const double middle=.5*(lower+upper);
    for(const auto& child:children) {
        certify_prism(x,child,lower,middle,depth+1,budget);
        certify_prism(x,child,middle,upper,depth+1,budget);
    }
}
} // namespace

const CellTopology3D& cell_topology3d(int vertices) {
    if(vertices==4)return tet;
    if(vertices==5)return pyramid;
    if(vertices==6)return prism;
    if(vertices==8)return hex;
    throw std::runtime_error("Scalar 3D supports Tet4, Pyramid5, Prism6 and Hex8 only");
}
Scalar3DBasis tabulate_scalar3d(int vertices,const Point& p) {
    (void)cell_topology3d(vertices);
    for(double value:p)if(!std::isfinite(value))throw std::runtime_error("Non-finite scalar 3D reference coordinate");
    Scalar3DBasis basis;basis.dofs=vertices;
    const double r=p[0],s=p[1],t=p[2];
    if(vertices==4) {
        basis.value={1-r-s-t,r,s,t};
        basis.gradient={{{-1,-1,-1},{1,0,0},{0,1,0},{0,0,1}}};
    } else if(vertices==5) {
        const std::array<double,4> base{{(1-r)*(1-s),r*(1-s),r*s,(1-r)*s}};
        const std::array<double,4> dr{{s-1,1-s,s,-s}},ds{{r-1,-r,r,1-r}};
        for(int a=0;a<4;++a) {
            basis.value[a]=(1-t)*base[a];
            basis.gradient[a]={(1-t)*dr[a],(1-t)*ds[a],-base[a]};
        }
        basis.value[4]=t;
        basis.gradient[4]={0,0,1};
    } else if(vertices==6) {
        const std::array<double,3> lambda{{1-r-s,r,s}};
        const std::array<std::array<double,2>,3> derivative{{{{-1,-1}},{{1,0}},{{0,1}}}};
        for(int a=0;a<3;++a) {
            basis.value[a]=(1-t)*lambda[a];basis.value[a+3]=t*lambda[a];
            basis.gradient[a]={derivative[a][0]*(1-t),derivative[a][1]*(1-t),-lambda[a]};
            basis.gradient[a+3]={derivative[a][0]*t,derivative[a][1]*t,lambda[a]};
        }
    } else for(int a=0;a<8;++a) {
        std::array<double,3> factors{},derivative{};
        for(int d=0;d<3;++d) {const bool high=hex.reference[a][d]!=0;factors[d]=high?p[d]:1-p[d];derivative[d]=high?1:-1;}
        basis.value[a]=factors[0]*factors[1]*factors[2];
        basis.gradient[a]={derivative[0]*factors[1]*factors[2],factors[0]*derivative[1]*factors[2],factors[0]*factors[1]*derivative[2]};
    }
    return basis;
}
void validate_scalar3d_geometry(const std::array<Point,8>& x,int vertices) {
    const auto& topology=cell_topology3d(vertices);
    for(int a=0;a<vertices;++a)for(double value:x[a])if(!std::isfinite(value))
        throw std::runtime_error("Scalar 3D geometry requires finite coordinates");
    if(vertices!=4&&positive_edge_hull(x,vertices))return;
    if(vertices==5) {
        certify_pyramid(x);
        // The apex has a single nodal value but no unique physical gradient.
        for(int a=0;a<4;++a)(void)map_point(x,vertices,topology.reference[a]);
        return;
    }
    for(int a=0;a<vertices;++a)(void)map_point(x,vertices,topology.reference[a]);
    int budget=4096;
    if(vertices==8)certify_hex(x,{0,0,0},{1,1,1},0,budget);
    else if(vertices==6)certify_prism(x,{{{0,0,0},{1,0,0},{0,1,0}}},0,1,0,budget);
    else if(!certified(jacobian_bound(x,4,std::array<Point,1>{{{0,0,0}}}),0,budget))
        throw std::runtime_error("Scalar 3D Tet4 Jacobian is too ill-conditioned to certify");
}
namespace {
template<class Work> void visit_reference_rule(int vertices,Work work) {
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)for(int k=0;k<4;++k) {
        Point p{gauss_x[i],gauss_x[j],gauss_x[k]};double weight=gauss_w[i]*gauss_w[j]*gauss_w[k];
        if(vertices==6) {p[1]*=1-p[0];weight*=1-p[0];}
        else if(vertices==4) {p[2]*=(1-p[0])*(1-p[1]);p[1]*=1-p[0];weight*=(1-gauss_x[i])*(1-gauss_x[i])*(1-gauss_x[j]);}
        work(p,weight);
    }
}
} // namespace
template<class Topology>
Scalar3DVolumeRule<Topology>::Scalar3DVolumeRule() {
    std::size_t slot=0;
    visit_reference_rule(nodes,[&](const Point& p,double weight) {
        points_[slot++]={tabulate_scalar3d(nodes,p),weight};
    });
}
template class Scalar3DVolumeRule<Tet4Topology>;
template class Scalar3DVolumeRule<Pyramid5Topology>;
template class Scalar3DVolumeRule<Prism6Topology>;
template class Scalar3DVolumeRule<Hex8Topology>;

Scalar3DQuadrature make_scalar3d_quadrature(const std::array<Point,8>& x,int vertices) {
    validate_scalar3d_geometry(x,vertices);
    Scalar3DQuadrature result;result.dofs=vertices;std::size_t slot=0;
    visit_reference_rule(vertices,[&](const Point& p,double weight) {
        const auto mapped=map_point(x,vertices,p);
        auto& point=result.points[slot++];point=mapped.point;point.weight=weight*mapped.determinant;
        if(!(point.weight>0)||!std::isfinite(point.weight))throw std::runtime_error("Scalar 3D integration weight must be positive and finite");
    });
    return result;
}
Scalar3DTraceQuadrature make_scalar3d_trace_quadrature(const std::array<Point,8>& x,int vertices,int face) {
    const auto& topology=cell_topology3d(vertices);
    if(face<0||face>=topology.faces)throw std::runtime_error("Invalid scalar 3D local face");
    if(vertices==5)certify_pyramid(x);
    Scalar3DTraceQuadrature result;result.dofs=vertices;std::size_t slot=0;
    for(int i=0;i<4;++i)for(int j=0;j<4;++j) {
        double r=gauss_x[i],s=gauss_x[j],weight=gauss_w[i]*gauss_w[j];
        const int count=topology.face_vertices[face];
        Point reference{},reference_r{},reference_s{};
        if(vertices==5&&count==3) {
            // A side is a whole cube face. Its mapped edge already contracts
            // by (1-s) towards the apex, so no second Duffy factor is needed.
            const auto& a=topology.reference[topology.face_nodes[face][0]];
            const auto& b=topology.reference[topology.face_nodes[face][1]];
            reference_r={b[0]-a[0],b[1]-a[1],0};
            reference_s={0,0,1};
            reference={a[0]+r*reference_r[0],a[1]+r*reference_r[1],s};
        } else {
            std::array<double,4> shape{},dr{},ds{};
            if(count==3) {s*=1-r;weight*=1-r;shape={1-r-s,r,s,0};dr={-1,1,0,0};ds={-1,0,1,0};}
            else {shape={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};dr={s-1,1-s,s,-s};ds={r-1,-r,r,1-r};}
            for(int a=0;a<count;++a)for(int d=0;d<3;++d) {
                const double value=topology.reference[topology.face_nodes[face][a]][d];
                reference[d]+=shape[a]*value;reference_r[d]+=dr[a]*value;reference_s[d]+=ds[a]*value;
            }
        }
        const auto mapped=map_point(x,vertices,reference);
        auto& point=result.points[slot++];static_cast<Scalar3DPoint&>(point)=mapped.point;
        const auto area=cross(multiply(mapped.jacobian,reference_r),multiply(mapped.jacobian,reference_s));
        const double measure=std::hypot(area[0],area[1],area[2]);
        if(!(measure>0)||!std::isfinite(measure))throw std::runtime_error("Scalar 3D face measure must be positive and finite");
        point.weight=weight*measure;
        for(int d=0;d<3;++d)point.normal[d]=area[d]/measure;
    }
    return result;
}
} // namespace eonsim
