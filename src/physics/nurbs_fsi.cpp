#include "nurbs_fsi_detail.hpp"

namespace eonsim::iga {
namespace detail {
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
        (void)p.metric_time_step();
        for(double a:{p.dt,p.fluid_density,p.viscosity,p.mesh_stiffness})
            if(!(a>0) || !std::isfinite(a)) throw std::invalid_argument("Invalid NURBS coefficients");
        if(g.solid && (!(p.solid_density>0) || !std::isfinite(p.solid_density) ||
                       !(p.young>0) || !std::isfinite(p.young) || !(p.poisson>-1 && p.poisson<.5) ||
                       (p.law!=SolidLaw::neo_hookean && !is_split_nhk(p.law))))
            throw std::invalid_argument("Invalid NURBS solid coefficients or law");
        if(old->state.size()!=g.n || old->displacement.size()!=g.ns || !finite(old->state))
            throw std::invalid_argument("Invalid NURBS history");
        for(const auto& d:old->displacement) for(double v:d)
            if(!std::isfinite(v)) throw std::invalid_argument("Nonfinite accepted displacement");
        for(std::size_t b=0;b<g.ns;++b) for(int i=0;i<3;++i)
            solid[b][i]=old->displacement[b][i]+p.dt*x[g.velocity(b)+i];
        for(std::size_t a=0;a<g.inner;++a) for(int i=0;i<3;++i)
            fluid[a][i]=x[g.mesh(a)+i];
        if(g.solid) std::copy_n(solid.begin(),g.nt,fluid.begin()+g.inner);
        if(!g.fluid.orientation.positive(fluid) || (g.solid && !g.solid->orientation.positive(solid)))
            throw StepRejected("Uncertified NURBS trial orientation");
    }
};

// One reusable workspace per application. No point-by-basis tables or row pairs.
struct Work {
    Vector local,scalar;
    std::vector<Sample> values;
    std::vector<Hessian> h;
    std::array<std::vector<Sample>,7> flux;
    std::array<std::vector<Sample>,3> scaling; // velocity, pressure, mesh
    template<class Get>
    double center(const Span& span,Get get) {
        const auto& ids=span.indices();
        const double offset=get(ids.front());
        local.resize(ids.size());
        for(std::size_t a=0;a<ids.size();++a) local[a]=get(ids[a])-offset;
        return offset;
    }
    template<class Get>
    void gather_values(const Span& span,Get get) {
        const double offset=center(span,get);
        span.evaluate_values(local,scalar);
        for(auto& v:scalar) v+=offset;
    }
    template<class Get>
    void gather(const Span& span,Get get,bool second=false) {
        const double offset=center(span,get);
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

// On the common trace the BE mesh velocity is the fluid velocity. Avoid
// recovering it by subtracting two nearly identical displacements.
double relative(const PatchPair& g,const FsiParameters& p,const FsiHistory& old,
                const Vector& x,std::size_t a,int i) {
    if(a>=g.inner) return 0.;
    const auto slot=g.mesh(a)+i;
    return x[4*a+i]-(x[slot]-old.state[slot])/p.dt;
}

// One first-derivative sweep after convergence only. Use the current
// quadrature map and the actual step that produced this velocity field.
// No Hessian, fluid density, solid volume or per-control norm enters omega.
FsiFlowNorms measure(const PatchPair& g,const FsiParameters& p,const FsiHistory& old,
                     const Vector& x,const Motion& motion) {
    Work w;
    std::vector<Matrix<double>> jac;
    std::vector<FsiFlowNorms> squares;
    std::size_t start=0;
    FsiFlowNorms result;
    for(const auto& span:g.fluid.spans) {
        const auto n=span.weights().size();
        jac.resize(n);
        squares.assign(n,{});
        for(int i=0;i<3;++i) {
            w.gather(span,[&](auto a){return motion.fluid[a][i];});
            for(std::size_t q=0;q<n;++q)
                for(int j=0;j<3;++j)
                    jac[q][i][j]=g.fluid.reference[start+q].jac[i][j]+w.values[q].grad[j];
            w.gather_values(span,[&](auto a){return (x[4*a+i]-old.state[4*a+i])/p.dt;});
            for(std::size_t q=0;q<n;++q) squares[q].acceleration2+=w.scalar[q]*w.scalar[q];
            w.gather_values(span,[&](auto a){return relative(g,p,old,x,a,i);});
            for(std::size_t q=0;q<n;++q) squares[q].relative2+=w.scalar[q]*w.scalar[q];
        }
        for(std::size_t q=0;q<n;++q) {
            const double dv=span.weights()[q]*Map<double>(jac[q]).det;
            result.acceleration2+=dv*squares[q].acceleration2;
            result.relative2+=dv*squares[q].relative2;
        }
        start+=n;
    }
    if(!std::isfinite(result.acceleration2)||!std::isfinite(result.relative2))
        throw StepRejected("Nonfinite ALE flow integral");
    return result;
}

struct LawData {
    FluidParameters fluid;
    double metric_dt,grad_div_dt;
    bool vms;
    explicit LawData(const FsiParameters& p)
        :fluid{p.fluid_density,p.viscosity,p.dt,0.,true,0.},metric_dt(p.metric_time_step()),grad_div_dt(0.),vms(p.vms) {}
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
                if constexpr(action) {
                    // BE increments share the velocity interpolant. Use mesh
                    // rate coefficients below so a pure shared trace gives
                    // identical values in the two interpolations.
                    points[q].acceleration[i]=(p.fluid_density/p.dt)*w.values[q].value;
                    points[q].relative[i]=w.values[q].value;
                }
            }
            if constexpr(!action) {
                // Subtract histories on controls before interpolation.
                w.gather_values(span,[&](auto a){
                    return (x[4*a+i]-old->state[4*a+i])*(p.fluid_density/p.dt);
                });
                for(std::size_t q=0;q<n;++q) points[q].acceleration[i]=w.scalar[q];
                w.gather_values(span,[&](auto a){return relative(g,p,*old,x,a,i);});
                for(std::size_t q=0;q<n;++q) points[q].relative[i]=w.scalar[q];
            }
            w.gather(span,[&](auto a){
                if constexpr(action) return a<g.inner?x[g.mesh(a)+i]/p.dt:x[4*a+i];
                else return motion.fluid[a][i];
            },true);
            displacement_grad[i].resize(n);
            for(std::size_t q=0;q<n;++q) {
                auto& geom=points[q].x;
                geom.jac[i]=w.values[q].grad;
                geom.curvature[i]=w.h[q];
                if constexpr(action) {
                    points[q].relative[i]-=w.values[q].value;
                    for(auto& v:geom.jac[i]) v*=p.dt;
                    for(auto& v:geom.curvature[i]) v*=p.dt;
                }
                displacement_grad[i][q]=geom.jac[i];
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

template<bool action>
void solid_terms(const PatchPair& g,const FsiParameters& p,const FsiHistory* old,
                 const Vector& x,const Motion& motion,Work& w,Vector& result,
                 Frozen* setup,const Frozen* base) {
    std::size_t start=0;
    std::vector<Matrix<double>> grad;
    for(const auto& span:g.solid->spans) {
        const auto n=span.weights().size();
        grad.resize(n);
        if(setup) w.scaling[0].resize(n);
        for(int i=0;i<3;++i) {
            w.flux[i].resize(n);
            w.gather(span,[&](auto b){
                if constexpr(action) return x[g.velocity(b)+i];
                else return motion.solid[b][i];
            });
            for(std::size_t q=0;q<n;++q) {
                grad[q][i]=w.values[q].grad;
                if constexpr(action) {
                    for(auto& v:grad[q][i]) v*=p.dt;
                    w.flux[i][q]={(p.solid_density/p.dt)*w.values[q].value,{}};
                }
            }
            if constexpr(!action) {
                w.gather_values(span,[&](auto b){
                    const auto row=g.velocity(b)+i;
                    return (x[row]-old->state[row])*(p.solid_density/p.dt);
                });
                for(std::size_t q=0;q<n;++q) w.flux[i][q]={w.scalar[q],{}};
            }
        }
        for(std::size_t q=0;q<n;++q) {
            const auto& ref=g.solid->maps[start+q];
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
    if(g.solid) solid_terms<action>(g,p,old,x,motion,workspace,result,setup,base);
    if(!finite(result)) throw StepRejected("Nonfinite NURBS FSI integral");
}
} // namespace
} // namespace detail

double FsiParameters::metric_time_step() const {
    if(!(dt>0.) || !std::isfinite(dt) || !(stabilization_dt>=0.) || !std::isfinite(stabilization_dt))
        throw std::invalid_argument("Invalid NURBS time scale");
    if(!lagged_flow) return stabilization_dt==0. ? dt : stabilization_dt;
    if(stabilization_dt!=0.)
        throw std::invalid_argument("Choose lagged flow or prescribed stabilization time");
    const auto [a,u]=*lagged_flow;
    if(!(a>=0.) || !(u>=0.) || !std::isfinite(a) || !std::isfinite(u))
        throw std::invalid_argument("Invalid NURBS flow norms");
    // Jia & Esmaily (2023), Eq. 10. The existing law uses (2/h)^2.
    if(u==0.) return dt;
    if(a==0.) return std::numeric_limits<double>::infinity();
    const double h=2.*std::sqrt(u)/std::sqrt(a);
    if(!(h>0.) || !std::isfinite(h)) throw std::invalid_argument("Invalid NURBS metric time");
    return h;
}

FsiPatch::FsiPatch(const Patch& f,int rule)
    :pair_(std::make_shared<detail::PatchPair>(f,rule)) {}
FsiPatch::FsiPatch(const Patch& f,const Patch& s,int rule)
    :pair_(std::make_shared<detail::PatchPair>(f,s,rule)) {}
std::size_t FsiPatch::size() const { return pair_->n; }
std::size_t FsiPatch::fluid_controls() const { return pair_->nf; }
std::size_t FsiPatch::trace_controls() const { return pair_->nt; }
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
                             const std::vector<double>& accepted,FsiFlowNorms* flow) const {
    detail::Motion motion(*pair_,p,accepted,&old);
    if(flow) *flow=detail::measure(*pair_,p,old,accepted,motion);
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
