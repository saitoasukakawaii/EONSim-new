#include "eonsim/nurbs.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace eonsim::iga {
namespace {
constexpr int max_points = 4*4*4;
using Hessian = std::array<double,6>;
struct SecondSample : Sample { Hessian h{}; };

constexpr int component(int a, int b) { return a == b ? a : 6-a-b; }

constexpr double nodes[3][4] = {
    {-0.57735026918962576, 0.57735026918962576},
    {-0.77459666924148338, 0., 0.77459666924148338},
    {-0.86113631159405258, -0.33998104358485626, 0.33998104358485626, 0.86113631159405258}
};
constexpr double gauss_weights[3][4] = {
    {1.,1.},
    {5./9., 8./9., 5./9.},
    {0.34785484513745386, 0.65214515486254614, 0.65214515486254614, 0.34785484513745386}
};

// One contraction replaces one control index by one point index. At direction d,
// only derivatives in earlier directions exist. The reverse sweep accumulates
// both the value and derivative channels back to the same input. Faster axes
// have point extents (stride), slower axes have control extents (groups).
template<int d, bool transpose, bool second, class Table, class Point>
void sweep(const Table& a, int groups, int stride, const Point* src, Point* dst) {
    const int inputs=transpose?a.points:a.width, outputs=transpose?a.width:a.points;
    for(int group=0; group<groups; ++group)
        for(int j=0; j<outputs; ++j)
            for(int offset=0; offset<stride; ++offset) {
                Point v{};
                for(int k=0; k<inputs; ++k) {
                    const auto& s = src[(group*inputs+k)*stride+offset];
                    const int q = transpose ? k : j, i = transpose ? j : k;
                    const double b = a.basis[q][i];
                    if constexpr(std::is_same_v<Point,double>) {
                        v += b*s;
                    } else {
                        const double g = a.derivative[q][i];
                        v.value += b*s.value;
                        for(int l=0; l<d; ++l) v.grad[l] += b*s.grad[l];
                        if constexpr(transpose) v.value += g*s.grad[d];
                        else v.grad[d] += g*s.value;
                        if constexpr(second) {
                            v.h[d] += a.second[q][i]*s.value;
                            for(int l=0; l<d; ++l) {
                                v.h[component(d,l)] += g*s.grad[l];
                                for(int m=0; m<=l; ++m)
                                    v.h[component(l,m)] += b*s.h[component(l,m)];
                            }
                        }
                    }
                }
                dst[(group*outputs+j)*stride+offset] = v;
            }
}

template<bool second, class Axes, class Point>
void forward(const Axes& axes, const std::vector<double>& local,
             const std::vector<double>& weights, Point* out) {
    Point tmp[max_points];
    const int n = static_cast<int>(local.size());
    for(int i=0; i<n; ++i) {
        const double value = weights.empty() ? local[i] : weights[i]*local[i];
        if constexpr(std::is_same_v<Point,double>) tmp[i] = value;
        else tmp[i].value = value;
    }
    const int nv=axes[1]->width, nw=axes[2]->width;
    const int qu=axes[0]->points, qv=axes[1]->points;
    sweep<0,false,second>(*axes[0],nv*nw,1,tmp,out);
    sweep<1,false,second>(*axes[1],nw,qu,out,tmp);
    sweep<2,false,second>(*axes[2],1,qu*qv,tmp,out);
}

Sample quotient(const Sample& a, const Sample& inv) {
    Sample r;
    r.value = a.value*inv.value;
    for(int d=0; d<3; ++d) r.grad[d] = (a.grad[d]-r.value*inv.grad[d])*inv.value;
    return r;
}
} // namespace

struct Span::Axis {
    std::size_t first;
    int width,points;
    double length;
    double basis[4][4]{}, derivative[4][4]{}, second[4][4]{}; // [Gauss][control]

    Axis(int p, const std::vector<double>& knots, std::size_t span, int minimum_rule)
        : first(span-p), width(p+1), points(std::max(p+1,minimum_rule)), length(knots[span+1]-knots[span]) {
        for(int q=0; q<points; ++q) {
            // Build all active functions together by Cox–de Boor. Distances to
            // knots are relative to the span ends to avoid losing small spans
            // when the parameter origin is large. Denominators straddle the span.
            const double t = nodes[points-2][q];
            auto& b = basis[q];
            auto& g = derivative[q];
            auto& h = second[q];
            b[0] = 1.;
            for(int r=1; r<=p; ++r) {
                double carry=0., dg=0., dh=0.;
                for(int j=0; j<r; ++j) {
                    const auto lo = span+1+j-r, hi = span+1+j;
                    const double right = (knots[hi]-knots[span+1]) + length*(0.5-0.5*t);
                    const double left  = (knots[span]-knots[lo]) + length*(0.5+0.5*t);
                    const double den = knots[hi]-knots[lo];
                    const double b0 = b[j]/den, g0 = g[j]/den;
                    b[j] = carry + right*b0;
                    g[j] = dg - r*b0;
                    h[j] = dh - r*g0;
                    carry = left*b0;
                    dg = r*b0;
                    dh = r*g0;
                }
                b[r] = carry;
                g[r] = dg;
                h[r] = dh;
            }
            for(int j=0; j<width; ++j)
                if(!std::isfinite(b[j]) || !std::isfinite(g[j]) || !std::isfinite(h[j]))
                    throw std::invalid_argument("NURBS knot scale produces nonfinite derivatives");
        }
    }
};

std::array<std::size_t,3> Patch::shape() const {
    std::array<std::size_t,3> count{};
    for(int d=0; d<3; ++d) {
        if(degree[d]<1 || degree[d]>3) throw std::invalid_argument("NURBS requires degrees 1 to 3");
        const std::size_t p = degree[d];
        const auto& t = knots[d];
        if(t.size()<2*(p+1) || !std::is_sorted(t.begin(),t.end()) ||
           !std::all_of(t.begin(),t.end(),[](double v){ return std::isfinite(v); }) ||
           !std::isfinite(t.back()-t.front()))
            throw std::invalid_argument("Invalid NURBS knot vector");
        count[d] = t.size()-p-1;
        if(t[p]!=t.front() || t[count[d]]!=t.back() ||
           !(t[p]<t[p+1]) || !(t[count[d]-1]<t[count[d]]))
            throw std::invalid_argument("NURBS end knots must be clamped");
        for(std::size_t i=p+1; i+p<count[d]; ++i)
            if(t[i]==t[i+p]) throw std::invalid_argument("Disconnected NURBS knot vector");
    }
    return count;
}

namespace {
std::array<std::size_t,3> validate_patch(const Patch& patch) {
    const auto count = patch.shape();
    const auto total = patch.control.size();
    if(total!=patch.weights.size() || count[0]>total/count[1] ||
       count[0]*count[1]>total/count[2] || count[0]*count[1]*count[2]!=total)
        throw std::invalid_argument("NURBS control/weight count mismatch");
    for(std::size_t i=0; i<total; ++i) {
        if(!(patch.weights[i]>0.) || !std::isfinite(patch.weights[i]))
            throw std::invalid_argument("NURBS weights must be finite and positive");
        for(double x:patch.control[i])
            if(!std::isfinite(x)) throw std::invalid_argument("Nonfinite NURBS control point");
    }

    return count;
}
} // namespace

Patch insert_knots(const Patch& patch, int axis, const std::vector<double>& knots,
                   std::vector<double>* field) {
    const auto n = validate_patch(patch);
    if(axis<0 || axis>2) throw std::invalid_argument("Invalid NURBS refinement axis");
    if(field && (field==&patch.weights || field==&patch.knots[0] ||
                 field==&patch.knots[1] || field==&patch.knots[2] ||
                 field->size()!=patch.control.size() ||
                 !std::all_of(field->begin(),field->end(),[](double v){return std::isfinite(v);})))
        throw std::invalid_argument("Invalid NURBS refinement field");
    if(knots.empty()) return patch;
    const auto& old = patch.knots[axis];
    if(!std::all_of(knots.begin(),knots.end(),[&](double x){return old.front()<x && x<old.back();})
       || !std::is_sorted(knots.begin(),knots.end()))
        throw std::invalid_argument("Expected ordered interior NURBS knots");
    if(knots.size()>old.max_size()-old.size()) throw std::length_error("NURBS knot count overflow");
    Patch out;
    out.degree=patch.degree;
    out.knots=patch.knots;
    auto& t=out.knots[axis];
    t.resize(old.size()+knots.size());
    std::merge(old.begin(),old.end(),knots.begin(),knots.end(),t.begin());
    const auto width=out.shape()[axis]; // Check the combined multiplicities.
    const auto lines=patch.control.size()/n[axis];
    if(width>out.control.max_size()/lines) throw std::length_error("NURBS control count overflow");
    out.control.resize(lines*width);
    out.weights.resize(lines*width);
    std::vector<double> refined(field?lines*width:0);

    // Stream the original controls up to each insertion. Boehm's update
    // affects only the last p controls of this prefix. Sorting ensures the
    // left knots are already final and the right knots still come from old.
    const std::size_t p=patch.degree[axis], stride=axis==0?1:axis==1?n[0]:n[0]*n[1];
    std::size_t copied=0;
    for(std::size_t j=0; j<=knots.size(); ++j) {
        std::size_t end=copied;
        long double left[3]{},right[3]{};
        if(j==knots.size()) end=n[axis];
        else {
            const long double x=knots[j];
            while(old[end]<=x) ++end;
            for(std::size_t m=0; m<p; ++m) {
                const long double lo=t[end-1+j-m], hi=old[end-1+p-m];
                left[m]=(hi-x)/(hi-lo);
                right[m]=(x-lo)/(hi-lo);
            }
        }
        for(std::size_t l=0; l<lines; ++l) {
            const auto src=(l/stride)*n[axis]*stride+l%stride;
            const auto dst=(l/stride)*width*stride+l%stride;
            for(auto i=copied; i<end; ++i) {
                const auto a=src+i*stride, b=dst+(i+j)*stride;
                out.control[b]=patch.control[a];
                out.weights[b]=patch.weights[a];
                if(field) refined[b]=(*field)[a];
            }
            if(j==knots.size()) continue;
            auto i=dst+(end-1+j)*stride;
            out.control[i+stride]=out.control[i];
            out.weights[i+stride]=out.weights[i];
            if(field) refined[i+stride]=refined[i];
            for(std::size_t m=0; m<p; ++m,i-=stride) {
                // Normalize before multiplying by the Cartesian coordinate,
                // so a common large weight scale does not overflow w*x.
                const auto a=left[m]*out.weights[i-stride], b=right[m]*out.weights[i];
                const auto weight=a+b;
                const auto blend=[&](double u,double v){return double((a/weight)*u+(b/weight)*v);};
                out.weights[i]=double(weight);
                for(int d=0; d<3; ++d)
                    out.control[i][d]=blend(out.control[i-stride][d],out.control[i][d]);
                if(field) refined[i]=blend(refined[i-stride],refined[i]);
            }
        }
        copied=end;
    }
    if(field) field->swap(refined);
    return out;
}

std::vector<Span> make_spans(const Patch& patch, int minimum_rule) {
    if(minimum_rule<0 || minimum_rule>4)
        throw std::invalid_argument("NURBS quadrature minimum must be 0 through 4");
    const auto count = validate_patch(patch);
    std::array<std::vector<std::shared_ptr<const Span::Axis>>,3> tables;
    for(int d=0; d<3; ++d)
        for(std::size_t s=patch.degree[d]; s<count[d]; ++s)
            if(patch.knots[d][s]<patch.knots[d][s+1])
                tables[d].push_back(std::make_shared<Span::Axis>(patch.degree[d],patch.knots[d],s,minimum_rule));

    std::vector<Span> spans;
    spans.reserve(tables[0].size()*tables[1].size()*tables[2].size());
    for(const auto& w:tables[2]) for(const auto& v:tables[1]) for(const auto& u:tables[0]) {
        Span span;
        span.axes_ = {u,v,w};
        span.lengths_ = {u->length,v->length,w->length};
        const std::size_t nc=u->width*v->width*w->width, nq=u->points*v->points*w->points;
        span.indices_.reserve(nc);
        span.gauss_.reserve(nq);
        double lo=patch.weights.front(), hi=lo;
        for(int k=0; k<w->width; ++k) for(int j=0; j<v->width; ++j) for(int i=0; i<u->width; ++i) {
            const auto id = (w->first+k)*count[0]*count[1]+(v->first+j)*count[0]+u->first+i;
            if(span.indices_.empty()) lo = hi = patch.weights[id];
            lo = std::min(lo,patch.weights[id]);
            hi = std::max(hi,patch.weights[id]);
            span.indices_.push_back(id);
        }
        for(int k=0; k<w->points; ++k) for(int j=0; j<v->points; ++j) for(int i=0; i<u->points; ++i) {
            const double weight = (u->length*0.5*gauss_weights[u->points-2][i])*
                                  (v->length*0.5*gauss_weights[v->points-2][j])*
                                  (w->length*0.5*gauss_weights[w->points-2][k]);
            if(!std::isfinite(weight) || !(weight>0.))
                throw std::invalid_argument("Invalid NURBS quadrature scale");
            span.gauss_.push_back(weight);
        }
        // Equal weights give the polynomial basis exactly. Otherwise exploit
        // invariance to common rescaling before computing D and its derivatives.
        if(hi!=lo) {
            if(lo/hi==0.) throw std::invalid_argument("NURBS weight ratio underflows");
            span.rational_.reserve(nc);
            for(auto i:span.indices_) span.rational_.push_back(patch.weights[i]/hi);
            SecondSample den[max_points];
            forward<true>(span.axes_, span.rational_, {}, den);
            span.inverse_.resize(nq);
            span.denominator_second_.resize(nq);
            for(std::size_t q=0; q<nq; ++q) {
                if(!(den[q].value>0.) || !std::isfinite(1./den[q].value))
                    throw std::invalid_argument("Invalid NURBS denominator");
                span.inverse_[q] = {1./den[q].value,den[q].grad};
                span.denominator_second_[q] = den[q].h;
            }
        }
        spans.push_back(std::move(span));
    }
    return spans;
}

void Span::evaluate_values(const std::vector<double>& local, std::vector<double>& out) const {
    if(&local==&out) throw std::invalid_argument("NURBS values require distinct input and output");
    if(local.size()!=indices_.size()) throw std::invalid_argument("NURBS local size mismatch");
    out.resize(gauss_.size());
    forward<false>(axes_,local,rational_,out.data());
    for(std::size_t q=0; q<inverse_.size(); ++q) out[q] *= inverse_[q].value;
}

void Span::evaluate(const std::vector<double>& local, std::vector<Sample>& out) const {
    if(local.size()!=indices_.size()) throw std::invalid_argument("NURBS local size mismatch");
    out.resize(gauss_.size());
    forward<false>(axes_,local,rational_,out.data());
    for(std::size_t q=0; q<inverse_.size(); ++q) out[q] = quotient(out[q],inverse_[q]);
}

void Span::evaluate_second(const std::vector<double>& local, std::vector<Sample>& out,
                           std::vector<Hessian>& hessian) const {
    if(local.size()!=indices_.size()) throw std::invalid_argument("NURBS local size mismatch");
    out.resize(gauss_.size());
    hessian.resize(gauss_.size());
    SecondSample a[max_points];
    forward<true>(axes_,local,rational_,a);
    for(std::size_t q=0; q<gauss_.size(); ++q) {
        if(inverse_.empty()) {
            out[q] = a[q];
            hessian[q] = a[q].h;
            continue;
        }
        const auto& inv = inverse_[q];
        const auto& r = out[q] = quotient(a[q],inv);
        // Differentiate A = D R twice, including both terms for a pure second derivative.
        for(int i=0; i<3; ++i) for(int j=0; j<=i; ++j) {
            const int m = component(i,j);
            hessian[q][m] = (a[q].h[m] - r.value*denominator_second_[q][m]
                            - r.grad[i]*inv.grad[j] - r.grad[j]*inv.grad[i])*inv.value;
        }
    }
}

void Span::transpose(const std::vector<Sample>& in, std::vector<double>& local) const {
    if(in.size()!=gauss_.size()) throw std::invalid_argument("NURBS point count mismatch");
    Sample a[max_points], b[max_points];
    for(std::size_t q=0; q<inverse_.size(); ++q) {
        const auto& inv = inverse_[q];
        a[q].value = in[q].value;
        for(int d=0; d<3; ++d) {
            a[q].grad[d] = in[q].grad[d]*inv.value;
            a[q].value -= a[q].grad[d]*inv.grad[d];
        }
        a[q].value *= inv.value;
    }
    const int nv=axes_[1]->width, nw=axes_[2]->width;
    const int qu=axes_[0]->points, qv=axes_[1]->points;
    sweep<2,true,false>(*axes_[2],1,qu*qv,inverse_.empty() ? in.data() : a,b);
    sweep<1,true,false>(*axes_[1],nw,qu,b,a);
    sweep<0,true,false>(*axes_[0],nv*nw,1,a,b);
    local.resize(indices_.size());
    for(std::size_t i=0; i<local.size(); ++i) local[i] = rational_.empty() ? b[i].value : b[i].value*rational_[i];
}

} // namespace eonsim::iga
