#pragma once
// Shared only by the exact patch operator and its optional low-order preconditioner.
#include "eonsim/nurbs_fsi.hpp"
#include "eonsim/nurbs_orientation.hpp"
#include "eonsim/time_step.hpp"
#include "fsi/mapped_law.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <type_traits>
#include <utility>

namespace eonsim::iga {
namespace detail {
using Vec3=std::array<double,3>;
using Hessian=std::array<double,6>;
using Tensor=Space3::Tensor<double>;
using Vector=std::vector<double>;
using D=Dual<1>;
namespace law=fsi_detail::mapped_law;
template<class T> using Matrix=law::Matrix<T>;

template<class S> struct Map {
    Matrix<S> inverse{}; // [knot][physical]
    S det{};
    explicit Map(const Matrix<S>& j) {
        for(int a=0;a<3;++a) for(int i=0;i<3;++i) {
            int k=(i+1)%3,l=(i+2)%3,b=(a+1)%3,c=(a+2)%3;
            inverse[a][i]=j[k][b]*j[l][c]-j[k][c]*j[l][b];
        }
        for(int a=0;a<3;++a) det+=j[0][a]*inverse[a][0];
        if(!(primal(det)>0) || !std::isfinite(primal(det)))
            throw StepRejected("Invalid NURBS Jacobian");
        for(auto& row:inverse) for(auto& x:row) x=x/det;
    }
};

struct Geometry {
    Matrix<double> jac{};
    std::array<Hessian,3> curvature{};
};

template<bool fluid> struct Volume {
    const std::array<std::size_t,3> shape;
    const std::array<int,3> degree;
    const std::array<Vector,3> knots;
    const Vector weights;
    const int minimum_rule;
    std::vector<Span> spans;
    Orientation orientation;
    std::vector<Map<double>> maps;
    std::vector<Geometry> reference; // Only the fluid needs a moving, curved map.
    explicit Volume(const Patch& p,int rule=0):shape(p.shape()),degree(p.degree),knots(p.knots),
        weights(p.weights),minimum_rule(rule),spans(make_spans(p,rule)),orientation(p) {
        Vector local;
        std::vector<Sample> sample;
        std::vector<Hessian> h;
        for(const auto& span:spans) {
            const auto& ids=span.indices();
            const auto start=maps.size();
            std::vector<Matrix<double>> jac(span.weights().size());
            if constexpr(fluid) reference.resize(start+jac.size());
            local.resize(ids.size());
            for(int i=0;i<3;++i) {
                // Center before differentiation to remove the coordinate origin.
                for(std::size_t a=0;a<ids.size();++a)
                    local[a]=p.control[ids[a]][i]-p.control[ids.front()][i];
                if constexpr(fluid) span.evaluate_second(local,sample,h);
                else span.evaluate(local,sample);
                for(std::size_t q=0;q<sample.size();++q) {
                    jac[q][i]=sample[q].grad;
                    if constexpr(fluid) reference[start+q].curvature[i]=h[q];
                }
            }
            for(std::size_t q=0;q<jac.size();++q) {
                maps.emplace_back(jac[q]);
                if constexpr(fluid) reference[start+q].jac=jac[q];
            }
        }
    }
};

struct PatchPair {
    Volume<true> fluid;
    std::optional<Volume<false>> solid;
    std::size_t nf,ns,nt,inner,n;
    explicit PatchPair(const Patch& f,int rule):fluid(f,rule),nf(f.control.size()),ns(0),nt(0),inner(nf),n(7*nf) {}
    PatchPair(const Patch& f,const Patch& s,int rule):fluid(f,rule),solid(std::in_place,s),nf(f.control.size()),
        ns(s.control.size()),nt(fluid.shape[0]*fluid.shape[1]),inner(nf-nt),n(4*nf+3*inner+3*(ns-nt)) {
        for(int axis=0;axis<2;++axis)
            if(f.degree[axis]!=s.degree[axis] || f.knots[axis]!=s.knots[axis])
                throw std::invalid_argument("Incompatible NURBS trace spaces");
        const double wf=*std::max_element(f.weights.begin()+inner,f.weights.end());
        const double ws=*std::max_element(s.weights.begin(),s.weights.begin()+nt);
        for(std::size_t a=0;a<nt;++a) {
            const double u=f.weights[inner+a]/wf,v=s.weights[a]/ws;
            if(f.control[inner+a]!=s.control[a] || !(u>0 && v>0) ||
               std::abs(u-v)>32*std::numeric_limits<double>::epsilon()*std::max(u,v))
                throw std::invalid_argument("Noncoincident or nonproportional NURBS trace controls");
        }
    }
    std::size_t mesh(std::size_t a) const { return 4*nf+3*a; }
    std::size_t velocity(std::size_t b) const {
        return b<nt ? 4*(inner+b) : mesh(inner)+3*(b-nt);
    }
};

struct Flow {
    Geometry x;
    Matrix<double> du{};
    std::array<Hessian,3> ddu{};
    Vec3 relative{},acceleration{};
    Sample pressure;
};

struct Frozen {
    std::shared_ptr<const PatchPair> pair;
    FsiParameters p;
    Vector scale,residual;
    std::vector<Flow> flow;
    std::vector<M94TangentFactors> material;
    Frozen(std::shared_ptr<const PatchPair> g,const FsiParameters& params)
        :pair(std::move(g)),p(params),scale(pair->n),residual(pair->n),
         flow(pair->fluid.reference.size()),material(pair->solid?pair->solid->maps.size():0) {}
};

inline Tensor piola_action(const M94TangentFactors& c,const Tensor& h) {
    const auto& a=c.inverse_transpose;
    const auto& b=c.weighted_deformation;
    double da=0.,db=0.;
    Tensor product{},dp{};
    for(int k=0;k<9;++k) { da+=a[k]*h[k]; db+=b[k]*h[k]; }
    for(int i=0;i<3;++i) for(int k=0;k<3;++k) for(int j=0;j<3;++j)
        product[3*i+k]+=a[3*i+j]*h[3*k+j];
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        const auto l=3*i+j;
        dp[l]=c.shear*h[l]+(c.volume_tangent*da+db)*a[l]+da*b[l];
        for(int k=0;k<3;++k) dp[l]-=c.inverse_weight*product[3*i+k]*a[3*k+j];
    }
    return dp;
}

} // namespace detail
} // namespace eonsim::iga
