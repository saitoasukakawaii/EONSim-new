#include "nurbs_fsi_detail.hpp"
#include "nurbs_stencil.hpp"
#include <stdexcept>

namespace eonsim::iga {
namespace detail::greville {
using Index=std::size_t;

// At a Greville site the active span is in [i+1,i+p-1] for non-interpolating
// rows. With p <= 3, a pair of off-diagonals on either side suffices.
struct Axis {
    static constexpr Index radius=2;
    using Row=std::array<double,2*radius+1>;
    std::vector<Row> band;

    Axis(const Vector& t,int p):band(t.size()-p-1) {
        for(Index i=0;i<band.size();++i) {
            const Stencil stencil(t,p,i);
            for(int j=0;j<stencil.count;++j)
                band[i][stencil.first+j+radius-i]=static_cast<double>(stencil.basis[j]);
        }
    }

    // Apply one unfactored direction when computing the rational denominator.
    void sample(Vector& values,Vector& tmp,Index stride) const {
        for(Index k=0;k<values.size();k+=stride*band.size())
            for(Index i=0;i<band.size();++i)
                for(Index a=0;a<stride;++a) {
                    double sum=0.;
                    for(Index j=i>radius?i-radius:0;j<std::min(band.size(),i+radius+1);++j)
                        sum+=band[i][j+radius-i]*values[k+j*stride+a];
                    tmp[k+i*stride+a]=sum;
                }
        values.swap(tmp);
    }

    // Clamped Greville collocation is totally nonnegative with positive
    // elimination pivots. Never factor a dense univariate or patch matrix.
    void factor() {
        for(Index i=0;i<band.size();++i) {
            const double d=band[i][radius];
            if(!(d>0.) || !std::isfinite(1./d))
                throw std::invalid_argument("Invalid Greville collocation pivot");
            const auto end=std::min(band.size(),i+radius+1);
            for(Index j=i+1;j<end;++j) {
                const double l=(band[j][i+radius-j]/=d);
                for(Index k=i+1;k<end;++k)
                    band[j][k+radius-j]-=l*band[i][k+radius-i];
            }
            band[i][radius]=1./d;
        }
    }

    // A clamped endpoint row is a coordinate vector. Deleting the first
    // or last such row and column preserves the remaining LU factors.
    template<bool transpose>
    void solve(double* x,Index size,Index stride,Index start,Index count) const {
        const auto stop=start+count;
        for(Index k=0;k<size;k+=stride*count) {
            auto row=[&](Index i){return x+k+(i-start)*stride;};
            auto subtract=[&](Index i,Index j) {
                const double v=transpose?band[j][i+radius-j]:band[i][j+radius-i];
                auto* y=row(i);
                const auto* z=row(j);
                for(Index a=0;a<stride;++a) y[a]-=v*z[a];
            };
            auto divide=[&](Index i) {
                auto* y=row(i);
                for(Index a=0;a<stride;++a) y[a]*=band[i][radius];
            };
            for(Index i=start;i<stop;++i) {
                for(Index j=i>start+radius?i-radius:start;j<i;++j) subtract(i,j);
                if constexpr(transpose) divide(i);
            }
            for(Index i=stop;i-->start;) {
                for(Index j=i+1;j<std::min(stop,i+radius+1);++j) subtract(i,j);
                if constexpr(!transpose) divide(i);
            }
        }
    }
};

struct Grid {
    std::array<Axis,3> axes;
    Vector weight,denominator;
    std::array<double,Axis::radius> wall{};
    Index nt;
    bool first;

    template<bool fluid>
    explicit Grid(const Volume<fluid>& v)
        :axes{Axis(v.knots[0],v.degree[0]),Axis(v.knots[1],v.degree[1]),Axis(v.knots[2],v.degree[2])},
         weight(v.weights),nt(v.shape[0]*v.shape[1]),first(!fluid) {
        // C = diag(B w)^-1 B diag(w). The diagonal factors are generally
        // nonseparable even though B is a tensor product. A common scaling
        // cancels, so very large or small homogeneous scales are harmless.
        const auto max_weight=*std::max_element(weight.begin(),weight.end());
        for(auto& w:weight) {
            w/=max_weight;
            if(!(w>0.)) throw std::invalid_argument("Greville weight range underflows");
        }
        denominator=weight;
        Vector tmp(weight.size());
        const auto& normal=axes[2].band;
        for(Index j=1;j<=Axis::radius && j<normal.size();++j)
            wall[j-1]=first?normal[j][Axis::radius-j]:normal[normal.size()-1-j][Axis::radius+j];
        Index stride=1;
        for(auto& axis:axes) {
            axis.sample(denominator,tmp,stride);
            stride*=axis.band.size();
            axis.factor();
        }
        for(double d:denominator)
            if(!(d>0.) || !std::isfinite(d)) throw std::invalid_argument("Invalid Greville denominator");
    }

    Index bytes() const {
        Index n=(weight.size()+denominator.size())*sizeof(double)+sizeof(wall);
        for(const auto& axis:axes) n+=axis.band.size()*sizeof(Axis::Row);
        return n;
    }

    // The wall trace is already known in control coordinates. After solving
    // the tangential axes it contributes only to the adjacent normal lines.
    // The reverse operation returns the solid contribution to shared velocity.
    template<bool transpose>
    void lift(double* interior,double* trace,double factor) const {
        if(factor==0.) return;
        const Index layers=axes[2].band.size()-1;
        const Index face=first?0:layers*nt;
        for(Index j=0;j<std::min(layers,wall.size());++j) {
            const auto v=wall[j]*factor;
            if(v==0.) continue;
            auto* layer=interior+3*nt*(first?j:layers-1-j);
            for(Index a=0;a<nt;++a) {
                const double c=v*weight[face+a];
                for(int d=0;d<3;++d) {
                    if constexpr(transpose) trace[4*a+d]-=c*layer[3*a+d];
                    else layer[3*a+d]-=c*trace[4*a+d];
                }
            }
        }
    }

    template<bool transpose,Index width>
    void solve(double* x,double* trace=nullptr,double factor=0.) const {
        const Index start=trace && first?1:0;
        const Index layers=axes[2].band.size()-(trace?1:0);
        const Index size=width*nt*layers;
        auto scale=[&](bool inverse_weight) {
            for(Index i=0;i<nt*layers;++i) {
                const auto a=start*nt+i;
                for(Index d=0;d<width;++d) {
                    auto& y=x[width*i+d];
                    if(inverse_weight) y/=weight[a];
                    else y*=denominator[a];
                }
            }
        };
        auto tangential=[&](int d) {
            const auto stride=width*(d?axes[0].band.size():1);
            axes[d].solve<transpose>(x,size,stride,0,axes[d].band.size());
        };
        scale(transpose);
        if constexpr(!transpose) {
            tangential(0);
            tangential(1);
            if(trace) lift<false>(x,trace,factor);
        }
        axes[2].solve<transpose>(x,size,width*nt,start,layers);
        if constexpr(transpose) {
            if(trace) lift<true>(x,trace,factor);
            tangential(1);
            tangential(0);
        }
        scale(!transpose);
    }
};
} // namespace detail::greville

struct GrevilleInverse::Data {
    detail::greville::Grid fluid;
    std::optional<detail::greville::Grid> solid;
    std::size_t trace,mesh,bulk,n;
    explicit Data(const detail::PatchPair& g)
        :fluid(g.fluid),trace(4*g.inner),mesh(g.mesh(0)),bulk(g.mesh(g.inner)),n(g.n) {
        if(g.solid) solid.emplace(*g.solid);
    }

    template<bool transpose>
    void solve(std::vector<double>& x,double dt) const {
        const auto finite=[](double v){return std::isfinite(v);};
        if(x.size()!=n || !std::all_of(x.begin(),x.end(),finite))
            throw std::invalid_argument("Invalid Greville inverse vector");
        auto* wall=solid?x.data()+trace:nullptr;
        if constexpr(!transpose) fluid.solve<false,4>(x.data());
        if(solid) solid->solve<transpose,3>(x.data()+bulk,wall,1.);
        fluid.solve<transpose,3>(x.data()+mesh,wall,dt);
        if constexpr(transpose) fluid.solve<true,4>(x.data());
        if(!std::all_of(x.begin(),x.end(),finite))
            throw std::runtime_error("Nonfinite Greville inverse result");
    }
};

GrevilleInverse::GrevilleInverse(const FsiPatch& patch):data_(std::make_shared<Data>(*patch.pair_)) {}

std::size_t GrevilleInverse::storage_bytes() const {
    return data_->fluid.bytes()+(data_->solid?data_->solid->bytes():0);
}

void GrevilleInverse::apply(std::vector<double>& x,double dt) const {
    if(!(dt>=0.) || !std::isfinite(dt)) throw std::invalid_argument("Invalid Greville lift time step");
    data_->solve<false>(x,dt);
}

void GrevilleInverse::apply_transpose(std::vector<double>& x) const {
    data_->solve<true>(x,0.);
}

} // namespace eonsim::iga
