#include "eonsim/nurbs_fsi.hpp"
#include "eonsim/nurbs_orientation.hpp"
#include "eonsim/time_step.hpp"
#include "fsi/mapped_law.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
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
    std::vector<Span> spans;
    Orientation orientation;
    std::vector<Map<double>> maps;
    std::vector<Geometry> reference; // Only the fluid needs a moving, curved map.
    explicit Volume(const Patch& p):spans(make_spans(p)),orientation(p) {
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
    Volume<false> solid;
    std::size_t nf,ns,nt,inner,n;
    PatchPair(const Patch& f,const Patch& s):fluid(f),solid(s),nf(f.control.size()),
        ns(s.control.size()),nt(f.shape()[0]*f.shape()[1]),inner(nf-nt),n(4*nf+3*inner+3*(ns-nt)) {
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
         flow(pair->fluid.reference.size()),material(pair->solid.maps.size()) {}
};

namespace {
bool finite(const Vector& v) {
    return std::all_of(v.begin(),v.end(),[](double x){return std::isfinite(x);});
}

struct Motion {
    std::vector<Vec3> fluid,solid;
    Motion(const PatchPair& g,const FsiParameters& p,const Vector& x,const FsiHistory* old) {
        if(x.size()!=g.n) throw std::invalid_argument("Wrong NURBS state or direction size");
        if(!finite(x)) throw StepRejected("Nonfinite NURBS trial or direction");
        // Tangent applications read increments directly from the reduced vector.
        if(!old) return;
        fluid.resize(g.nf);
        solid.resize(g.ns);
        for(double a:{p.dt,p.fluid_density,p.viscosity,p.solid_density,p.young,p.mesh_stiffness})
            if(!(a>0) || !std::isfinite(a)) throw std::invalid_argument("Invalid NURBS coefficients");
        if(!(p.poisson>-1 && p.poisson<.5) ||
           (p.law!=SolidLaw::neo_hookean && !is_split_nhk(p.law)))
            throw std::invalid_argument("Invalid NURBS solid law or Poisson ratio");
        if(old->state.size()!=g.n || old->displacement.size()!=g.ns || !finite(old->state))
            throw std::invalid_argument("Invalid NURBS history");
        for(const auto& d:old->displacement) for(double v:d)
            if(!std::isfinite(v)) throw std::invalid_argument("Nonfinite accepted displacement");
        for(std::size_t b=0;b<g.ns;++b) for(int i=0;i<3;++i)
            solid[b][i]=old->displacement[b][i]+p.dt*x[g.velocity(b)+i];
        for(std::size_t a=0;a<g.inner;++a) for(int i=0;i<3;++i)
            fluid[a][i]=x[g.mesh(a)+i];
        std::copy_n(solid.begin(),g.nt,fluid.begin()+g.inner);
        if(!g.fluid.orientation.positive(fluid) || !g.solid.orientation.positive(solid))
            throw StepRejected("Uncertified NURBS trial orientation");
    }
};

// One reusable workspace per application. No point-by-basis tables or row pairs.
struct Work {
    Vector local;
    std::vector<Sample> values;
    std::vector<Hessian> h;
    std::array<std::vector<Sample>,7> flux;
    std::array<std::vector<Sample>,3> scaling; // velocity, pressure, mesh
    template<class Get>
    void gather(const Span& span,Get get,bool second=false) {
        const auto& ids=span.indices();
        const double offset=get(ids.front());
        local.resize(ids.size());
        for(std::size_t a=0;a<ids.size();++a) local[a]=get(ids[a])-offset;
        if(second) span.evaluate_second(local,values,h);
        else span.evaluate(local,values);
        for(auto& v:values) v.value+=offset;
    }
    template<class Row>
    void scatter(const Span& span,const std::vector<Sample>& in,Vector& out,Row row) {
        span.transpose(in,local);
        for(std::size_t a=0;a<local.size();++a) {
            const auto r=row(span.indices()[a]);
            if(r<out.size()) out[r]+=local[a];
        }
    }
};

struct LawData {
    FluidParameters fluid;
    double metric_dt,grad_div_dt;
    bool vms;
    explicit LawData(const FsiParameters& p)
        :fluid{p.fluid_density,p.viscosity,p.dt,0.,true,0.},metric_dt(p.dt),grad_div_dt(0.),vms(p.vms) {}
};

template<class S> S seed(double value,double increment) {
    if constexpr(std::is_same_v<S,double>) return value;
    else { D y(value); y.derivative[0]=increment; return y; }
}
double extract(double v) { return v; }
double extract(const D& v) { return v.derivative[0]; }

template<class S>
law::Coefficients flow_flux(const Flow& f,const Flow& df,const LawData& law_data,const Span& span,
                 std::size_t q,Work& work) {
    Matrix<S> jac{};
    for(int i=0;i<3;++i) for(int a=0;a<3;++a)
        jac[i][a]=seed<S>(f.x.jac[i][a],df.x.jac[i][a]);
    const Map<S> map(jac);
    const auto& inv=map.inverse;
    law::Fields<S> fields{};
    fields.pressure=seed<S>(f.pressure.value,df.pressure.value);
    for(int i=0;i<3;++i) {
        fields.relative[i]=seed<S>(f.relative[i],df.relative[i]);
        fields.acceleration[i]=seed<S>(f.acceleration[i],df.acceleration[i]);
        for(int a=0;a<3;++a) {
            fields.pressure_viscous[i]+=inv[a][i]*seed<S>(f.pressure.grad[a],df.pressure.grad[a]);
            for(int j=0;j<3;++j) {
                fields.gradient[i][j]+=inv[a][j]*seed<S>(f.du[i][a],df.du[i][a]);
                // Map each nonempty knot interval to a unit reference interval.
                const double h=span.lengths()[a];
                fields.metric[i][j]+=(inv[a][i]/h)*(inv[a][j]/h);
            }
        }
    }
    // Physical Hessian: J^-T (H_xi(u_i) - grad_x(u_i) . H_xi(x)) J^-1.
    // Only the Laplacian and the gradient of divergence enter the strong residual.
    for(int i=0;i<3;++i) {
        Matrix<S> left{};
        for(int a=0;a<3;++a) for(int b=0;b<3;++b) {
            const int l=a==b?a:6-a-b;
            S h=seed<S>(f.ddu[i][l],df.ddu[i][l]);
            for(int k=0;k<3;++k)
                h-=fields.gradient[i][k]*seed<S>(f.x.curvature[k][l],df.x.curvature[k][l]);
            for(int j=0;j<3;++j) left[j][b]+=inv[a][j]*h;
        }
        const double mu=law_data.fluid.viscosity;
        for(int j=0;j<3;++j) for(int b=0;b<3;++b) {
            fields.pressure_viscous[i]-=mu*left[j][b]*inv[b][j];
            fields.pressure_viscous[j]-=mu*left[j][b]*inv[b][i];
        }
    }
    law::Coefficients coefficients{};
    const auto flux=law::point_response(law_data,fields,coefficients);
    const auto weight=span.weights()[q]*map.det;
    for(int i=0;i<4;++i) {
        auto& r=work.flux[i][q];
        r.value=extract(weight*flux.m[i]);
        for(int a=0;a<3;++a) {
            S pull{};
            for(int j=0;j<3;++j) pull+=inv[a][j]*flux.stress[i][j];
            r.grad[a]=extract(weight*pull);
        }
    }
    return coefficients;
}

double trace_metric(const Map<double>& map,const Span& span) {
    double trace=0.;
    for(int a=0;a<3;++a) for(double v:map.inverse[a]) {
        const double g=v/span.lengths()[a];
        trace+=g*g;
    }
    return trace;
}

void harmonic(const Map<double>& ref,const Vec3& grad,double weight,Sample& r) {
    r={};
    for(int i=0;i<3;++i) {
        double d=0.;
        for(int a=0;a<3;++a) d+=grad[a]*ref.inverse[a][i];
        for(int a=0;a<3;++a) r.grad[a]+=weight*d*ref.inverse[a][i];
    }
}

// Input is the reduced trial for residual/setup and a homogeneous direction
// for Jv. The same interface map acts before every interpolation.
template<bool action>
void fluid_terms(const PatchPair& g,const FsiParameters& p,const FsiHistory* old,
                 const Vector& x,const Motion& motion,Work& w,Vector& result,
                 Frozen* setup,const Frozen* base) {
    const LawData data(p);
    std::size_t start=0;
    std::vector<Flow> points;
    std::array<std::vector<Vec3>,3> displacement_grad;
    const Flow zero{};
    for(const auto& span:g.fluid.spans) {
        const auto n=span.weights().size();
        points.assign(n,Flow{});
        for(auto& ch:w.flux) ch.resize(n);
        if(setup) for(auto& ch:w.scaling) ch.resize(n);
        for(int i=0;i<3;++i) {
            w.gather(span,[&](auto a){return x[4*a+i];},true);
            for(std::size_t q=0;q<n;++q) {
                points[q].du[i]=w.values[q].grad;
                points[q].ddu[i]=w.h[q];
            }
            w.gather(span,[&](auto a){
                return (x[4*a+i]-(old?old->state[4*a+i]:0.))*(p.fluid_density/p.dt);
            });
            for(std::size_t q=0;q<n;++q) points[q].acceleration[i]=w.values[q].value;
            w.gather(span,[&](auto a){
                if(a>=g.inner) return 0.; // w_m == u_f on the interface, also for increments
                return x[4*a+i]-(x[g.mesh(a)+i]-(old?old->state[g.mesh(a)+i]:0.))/p.dt;
            });
            for(std::size_t q=0;q<n;++q) points[q].relative[i]=w.values[q].value;
            w.gather(span,[&](auto a){
                if constexpr(action) return a<g.inner?x[g.mesh(a)+i]:p.dt*x[4*a+i];
                else return motion.fluid[a][i];
            },true);
            displacement_grad[i].resize(n);
            for(std::size_t q=0;q<n;++q) {
                auto& geom=points[q].x;
                displacement_grad[i][q]=geom.jac[i]=w.values[q].grad;
                geom.curvature[i]=w.h[q];
                if constexpr(!action) {
                    const auto& ref=g.fluid.reference[start+q];
                    for(int a=0;a<3;++a) geom.jac[i][a]+=ref.jac[i][a];
                    for(int a=0;a<6;++a) geom.curvature[i][a]+=ref.curvature[i][a];
                }
            }
        }
        w.gather(span,[&](auto a){return x[4*a+3];});
        for(std::size_t q=0;q<n;++q) {
            Flow& f=points[q];
            f.pressure=w.values[q];
            const auto& ref=g.fluid.maps[start+q];
            const double weight=p.mesh_stiffness*span.weights()[q]*ref.det;
            if constexpr(action) {
                flow_flux<D>(base->flow[start+q],f,data,span,q,w);
            } else {
                const auto c=flow_flux<double>(f,zero,data,span,q,w);
                if(setup) {
                    setup->flow[start+q]=f;
                    // Positive lumped scaling for P using current stabilization.
                    const Map<double> map(f.x.jac);
                    const double tr=trace_metric(map,span),dv=map.det*span.weights()[q];
                    w.scaling[0][q]={dv*(p.fluid_density/p.dt+(p.viscosity+c.grad_div)*tr),{}};
                    w.scaling[1][q]={dv*tr*c.tau,{}};
                    w.scaling[2][q]={weight*trace_metric(ref,span),{}};
                }
            }
            for(int i=0;i<3;++i)
                harmonic(ref,displacement_grad[i][q],weight,w.flux[4+i][q]);
        }
        for(int i=0;i<4;++i) {
            const auto row=[&](auto a){return 4*a+i;};
            w.scatter(span,w.flux[i],result,row);
            if(setup) w.scatter(span,w.scaling[i==3?1:0],setup->scale,row);
        }
        // Eliminate mesh test functions on the wall, never add artificial
        // mesh reactions to the physical interface momentum.
        for(int i=0;i<3;++i) {
            const auto row=[&](auto a){return a<g.inner?g.mesh(a)+i:g.n;};
            w.scatter(span,w.flux[4+i],result,row);
            if(setup) w.scatter(span,w.scaling[2],setup->scale,row);
        }
        start+=n;
    }
}

Tensor piola_action(const M94TangentFactors& c,const Tensor& h) {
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

template<bool action>
void solid_terms(const PatchPair& g,const FsiParameters& p,const FsiHistory* old,
                 const Vector& x,const Motion& motion,Work& w,Vector& result,
                 Frozen* setup,const Frozen* base) {
    std::size_t start=0;
    std::vector<Matrix<double>> grad;
    for(const auto& span:g.solid.spans) {
        const auto n=span.weights().size();
        grad.resize(n);
        if(setup) w.scaling[0].resize(n);
        for(int i=0;i<3;++i) {
            w.flux[i].resize(n);
            w.gather(span,[&](auto b){
                if constexpr(action) return p.dt*x[g.velocity(b)+i];
                else return motion.solid[b][i];
            });
            for(std::size_t q=0;q<n;++q) grad[q][i]=w.values[q].grad;
            w.gather(span,[&](auto b){
                const auto row=g.velocity(b)+i;
                return (x[row]-(old?old->state[row]:0.))*(p.solid_density/p.dt);
            });
            for(std::size_t q=0;q<n;++q) w.flux[i][q]={w.values[q].value,{}};
        }
        for(std::size_t q=0;q<n;++q) {
            const auto& ref=g.solid.maps[start+q];
            const double weight=span.weights()[q]*ref.det;
            Tensor h{},stress{};
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int a=0;a<3;++a)
                h[3*i+j]+=grad[q][i][a]*ref.inverse[a][j];
            if constexpr(action) stress=piola_action(base->material[start+q],h);
            else stress=neo_hookean_piola(h,p.young,p.poisson,p.law,
                                          setup?&setup->material[start+q]:nullptr).first_piola;
            if(setup) {
                const double stiffness=p.young*(1-p.poisson)/((1+p.poisson)*(1-2*p.poisson));
                const double scale=weight*(p.solid_density/p.dt+p.dt*stiffness*trace_metric(ref,span));
                w.scaling[0][q]={scale,{}};
            }
            for(int i=0;i<3;++i) {
                auto& r=w.flux[i][q];
                r.value*=weight;
                for(int a=0;a<3;++a) for(int j=0;j<3;++j)
                    r.grad[a]+=weight*ref.inverse[a][j]*stress[3*i+j];
            }
        }
        for(int i=0;i<3;++i) {
            const auto row=[&](auto b){return g.velocity(b)+i;};
            w.scatter(span,w.flux[i],result,row);
            if(setup) w.scatter(span,w.scaling[0],setup->scale,row);
        }
        start+=n;
    }
}

template<bool action>
void evaluate(const PatchPair& g,const FsiParameters& p,const FsiHistory* old,const Vector& x,
              Vector& result,Frozen* setup,const Frozen* base) {
    Motion motion(g,p,x,old);
    Work workspace;
    fluid_terms<action>(g,p,old,x,motion,workspace,result,setup,base);
    solid_terms<action>(g,p,old,x,motion,workspace,result,setup,base);
    if(!finite(result)) throw StepRejected("Nonfinite NURBS FSI integral");
}
} // namespace
} // namespace detail

FsiPatch::FsiPatch(const Patch& f,const Patch& s):pair_(std::make_shared<detail::PatchPair>(f,s)) {}
std::size_t FsiPatch::size() const { return pair_->n; }
FsiHistory FsiPatch::rest() const {
    return {std::vector<double>(size()),std::vector<detail::Vec3>(pair_->ns)};
}

std::vector<double> FsiPatch::residual(const FsiParameters& p,const FsiHistory& old,
                                       const std::vector<double>& x) const {
    std::vector<double> r(size());
    detail::evaluate<false>(*pair_,p,&old,x,r,nullptr,nullptr);
    return r;
}

FsiLinearization FsiPatch::linearize(const FsiParameters& p,const FsiHistory& old,
                                     const std::vector<double>& x) const {
    auto setup=std::make_shared<detail::Frozen>(pair_,p);
    detail::evaluate<false>(*pair_,p,&old,x,setup->residual,setup.get(),nullptr);
    for(double v:setup->scale) if(!(v>0.) || !std::isfinite(v)) throw StepRejected("Invalid NURBS FSI scaling");
    return FsiLinearization(std::move(setup));
}

FsiHistory FsiPatch::advance(const FsiParameters& p,const FsiHistory& old,
                             const std::vector<double>& accepted) const {
    detail::Motion motion(*pair_,p,accepted,&old);
    return {accepted,std::move(motion.solid)};
}

FsiLinearization::FsiLinearization(std::shared_ptr<const detail::Frozen> data):data_(std::move(data)) {}
const std::vector<double>& FsiLinearization::residual() const { return data_->residual; }
const std::vector<double>& FsiLinearization::diagonal() const { return data_->scale; }
std::vector<double> FsiLinearization::apply(const std::vector<double>& direction) const {
    std::vector<double> r(data_->pair->n);
    detail::evaluate<true>(*data_->pair,data_->p,nullptr,direction,r,nullptr,data_.get());
    return r;
}
} // namespace eonsim::iga
