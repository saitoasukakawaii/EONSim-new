#pragma once
/** @file Pointwise ALE law and its exact directional derivative. No mesh
 * ownership, algebra handles, persistent allocations or device launches.
 */
#include "eonsim/dual.hpp"
#include "eonsim/fluid_residual.hpp"
#include "eonsim/volume_fe.hpp"
#include <type_traits>

namespace eonsim::fsi_detail {
template<class S> struct PointFields {
    std::array<S,3> relative{},acceleration{},pressure_viscous{};
    std::array<std::array<S,3>,3> gradient{},metric{};
    S pressure{};
};

/// Frozen quadrature data for exact Jv. The coefficients have no test/trial
/// row pairs. N_a and the reference quadrature table are shared across cells.
template<class T> struct MappedActionPoint {
    PointFields<double> fields;
    std::array<Point,T::nodes> gradient;
    std::array<VolumeMatrix,T::nodes> hessian;
    std::array<VolumeMatrix,3> velocity_hessian;
    Point pressure_gradient;
    double weight;
    static std::size_t count(bool high) {
        return high?fe_detail::reference_rule<T>().size():fe_detail::reference_rule<T,true>().size();
    }
};

namespace mapped_law {
// A point enters the weak form as N_a m_i + grad(N_a).F_i.
// Pulling back F once per column avoids differentiating the test function
// separately for every test/trial pair. The last row is continuity.
template<class S> using Vec=std::array<S,3>;
template<class S> using Matrix=std::array<Vec<S>,3>;
template<class S> using Fields=PointFields<S>;
template<class S> struct Flux {
    std::array<S,4> m{};
    std::array<Vec<S>,4> stress{};
};

template<class S>
EONSIM_HOST_DEVICE S quadratic(const Matrix<S>& g,const Vec<S>& v) {
    S r{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j)add_product(r,v[i]*g[i][j],v[j]);
    return r;
}

struct Coefficients { double tau,grad_div,tau_b; };

template<class Data,class S>
EONSIM_HOST_DEVICE Flux<S> point_response(const Data& data,const Fields<S>& x,Coefficients& coefficients) {
    const auto& p=data.fluid;
    const auto& u=x.relative;
    const auto& grad=x.gradient;
    const double rho=p.density;
    const S mu=fluid_detail::effective_viscosity(p,grad);
    S tau=p.tau,grad_div=p.grad_div_viscosity;
    using std::sqrt;
    if(data.metric_dt>0) {
        const auto& g=x.metric;
        const auto trace=g[0][0]+g[1][1]+g[2][2];
        S square{};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)add_product(square,g[i][j],g[i][j]);
        const S omega=quadratic(g,u)+(36.*mu*mu/(rho*rho))*square;
        const S inverse=rho*sqrt(4./(data.metric_dt*data.metric_dt)+omega);
        tau=1./inverse;
        grad_div=(data.grad_div_dt>0&&!data.vms?
            rho*sqrt(4./(data.grad_div_dt*data.grad_div_dt)+omega):inverse)/trace;
    }
    Flux<S> flux;
    auto& m=flux.m;
    m[3]=grad[0][0]+grad[1][1]+grad[2][2];
    Vec<S> subscale{};
    for(int i=0;i<3;++i) {
        m[i]=x.acceleration[i];
        for(int j=0;j<3;++j)add_product(m[i],rho*u[j],grad[i][j]);
        subscale[i]=-tau*(m[i]+x.pressure_viscous[i]);
        flux.stress[3][i]=-subscale[i];
    }
    S tau_b{};
    if(data.vms) {
        const S speed=quadratic(x.metric,subscale);
        if(primal(speed)>1.e-24)tau_b=rho/sqrt(speed);
    }
    const S normal=grad_div*m[3]-x.pressure;
    for(int i=0;i<3;++i) {
        S cross{};
        if(data.vms) {
            for(int j=0;j<3;++j)add_product(cross,grad[i][j],subscale[j]);
            m[i]+=rho*cross;
        }
        for(int j=0;j<3;++j) {
            auto& f=flux.stress[i][j];
            f=mu*(grad[i][j]+grad[j][i])-rho*subscale[i]*u[j];
            if(data.vms)f+=(tau_b*cross-rho*subscale[i])*subscale[j];
            if(i==j)f+=normal;
        }
    }
    if constexpr(std::is_same_v<S,double>)coefficients={tau,grad_div,tau_b};
    return flux;
}

// Prism6 uses the equilateral barycentric metric. For Pyramid5 undo the
// artificial singularity of the collapsed cube before forming the metric.
template<class T>
EONSIM_HOST_DEVICE VolumeMatrix inverse_metric(const fe_detail::MappedPoint& q) {
    auto basis=q.inverse;
    if constexpr(T::nodes==5) {
        const double h=1.-q.value[4];
        const double r=(q.value[1]+q.value[2])/h,s=(q.value[2]+q.value[3])/h;
        for(int i=0;i<3;++i) {
            basis[0][i]=h*basis[0][i]+(.5-r)*basis[2][i];
            basis[1][i]=h*basis[1][i]+(.5-s)*basis[2][i];
        }
    }
    VolumeMatrix g{};
    for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
        for(const auto& row:basis)g[i][j]+=row[i]*row[j];
        if constexpr(T::nodes==6)g[i][j]+=.5*(basis[0][i]*basis[1][j]+basis[1][i]*basis[0][j]);
    }
    return g;
}

// H(N_a) = J^-T [H_xi(N_a) - sum_i N_a,i H_xi(x_i)] J^-1.
// Only two (prism) or three mixed reference derivatives are nonzero.
template<class T,class Coordinates>
EONSIM_HOST_DEVICE auto hessians(const Coordinates& x,const fe_detail::MappedPoint& q) {
    std::array<VolumeMatrix,T::nodes> h{};
    for(int t=0;t<(T::nodes==6?2:3);++t) {
        const auto& mixed=q.reference->mixed[t];
        const auto& r=q.inverse[(t+1)%3];
        const auto& s=q.inverse[(t+2)%3];
        Point curvature{};
        for(int a=1;a<T::nodes;++a)for(int i=0;i<3;++i)
            curvature[i]+=mixed[a]*(x[a][i]-x[0][i]);
        for(int a=0;a<T::nodes;++a) {
            const double scale=mixed[a]-volume_dot(q.gradient[a],curvature);
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                h[a][i][j]+=scale*(r[i]*s[j]+s[i]*r[j]);
        }
    }
    return h;
}

template<class T,class Data,class State,class Coordinates>
EONSIM_HOST_DEVICE inline void sample_point(const Data& data,const State& state,const Coordinates& x,
        const fe_detail::MappedPoint& q,Fields<double>& fields,std::array<VolumeMatrix,T::nodes>& h,
        std::array<VolumeMatrix,3>& H,Point& dp) {
    constexpr int n=T::nodes;
    const double rho=data.fluid.density,mu=data.fluid.viscosity;
    const double mass=rho/data.fluid.dt;
    const auto& N=q.value;
    const auto& G=q.gradient;
    const bool stabilized=data.metric_dt>0||data.fluid.tau>0;
    h=stabilized?hessians<T>(x,q):std::array<VolumeMatrix,n>{};
    VolumeMatrix grad{};
    Point relative{},accel{};
    double p=0;
    for(int b=0;b<n;++b) {
        const auto* u=state.data()+7*b;
        p+=N[b]*u[3];
        for(int i=0;i<3;++i) {
            dp[i]+=G[b][i]*(u[3]-state[3]);
            accel[i]+=mass*N[b]*(u[i]-data.old_velocity[b][i]);
            relative[i]+=N[b]*(u[i]-(u[4+i]-data.old_mesh[b][i])*data.inverse_mesh_dt[b]);
            for(int j=0;j<3;++j) {
                grad[i][j]+=G[b][j]*(u[i]-state[i]);
                if(stabilized)for(int k=0;k<3;++k)H[i][j][k]+=h[b][j][k]*(u[i]-state[i]);
            }
        }
    }
    const auto metric=data.metric_dt>0?inverse_metric<T>(q):VolumeMatrix{};
    fields.pressure=p;
    for(int i=0;i<3;++i) {
        fields.acceleration[i]=accel[i];
        fields.relative[i]=relative[i];
        double visc=0;
        for(int j=0;j<3;++j) {
            fields.gradient[i][j]=grad[i][j];
            fields.metric[i][j]=metric[i][j];
            visc+=H[i][j][j]+H[j][i][j];
        }
        fields.pressure_viscous[i]=dp[i]-mu*visc;
    }
}

// Directional chain rule in physical coordinates. D is the gradient of
// the ALE increment. The current gradient changes by grad(du)-grad(u) D.
// The two inverse maps of each Hessian add -D^T H-H D. This action never
// constructs the point or element Jacobian used by assembled Newton.
// A general increment for Jv, or a single unit column for a CUDA lane.
// Each case uses the same pullback for weight, test gradient and Hessian.
template<class T,class Data,class Gradients>
EONSIM_HOST_DEVICE void direction_at_point(const Data& data,const std::array<double,8>& shape,
        const Gradients& G,double weight,const std::array<VolumeMatrix,T::nodes>& h,
        const std::array<VolumeMatrix,3>& H,const Point& dp,const Fields<double>& state,
        int stride,double* result,const double* direction,int column=-1) {
    using D1=Dual<1>;
    const auto variable=[](double value,double derivative) {
        D1 v(value);v.derivative[0]=derivative;return v;
    };
    Fields<D1> fields;
    VolumeMatrix D{},grad{};
    Point relative{},accel{},pressure{},visc{};
    double p=0;
    const int begin=column<0?0:column/7,end=column<0?T::nodes:begin+1;
    for(int b=begin;b<end;++b) {
        const auto du=[&](int i){return column<0?direction[7*b+i]:double(i==column%7);};
        const Point dx{du(4),du(5),du(6)};
        const auto& B=h[b];
        const auto& g=G[b];
        const double lap=B[0][0]+B[1][1]+B[2][2];
        const double pv=du(3)-volume_dot(dp,dx);
        p+=shape[b]*du(3);
        for(int k=0;k<3;++k) {
            relative[k]+=shape[b]*(du(k)-dx[k]*data.inverse_mesh_dt[b]);
            accel[k]+=shape[b]*du(k);
            pressure[k]+=pv*g[k];
            const double material=du(k)-volume_dot(state.gradient[k],dx);
            visc[k]+=lap*material;
            for(int j=0;j<3;++j) {
                D[k][j]+=dx[k]*g[j];
                grad[k][j]+=material*g[j];
                visc[j]+=material*B[j][k];
            }
        }
    }
    fields.pressure=variable(state.pressure,p);
    const auto& M=state.metric;
    for(int i=0;i<3;++i) {
        fields.acceleration[i]=variable(state.acceleration[i],data.fluid.density/data.fluid.dt*accel[i]);
        fields.relative[i]=variable(state.relative[i],relative[i]);
        for(int j=0;j<3;++j) {
            fields.gradient[i][j]=variable(state.gradient[i][j],grad[i][j]);
            double dg=0.;
            for(int k=0;k<3;++k) {
                dg-=D[k][i]*M[k][j]+M[i][k]*D[k][j];
                visc[i]-=D[k][j]*(2.*H[i][k][j]+H[j][i][k])+D[k][i]*H[j][k][j];
            }
            fields.metric[i][j]=variable(M[i][j],dg);
        }
        fields.pressure_viscous[i]=variable(state.pressure_viscous[i],pressure[i]-data.fluid.viscosity*visc[i]);
    }
#ifndef __CUDA_ARCH__
    if(data.fluid.rheology.model!=ViscosityModel::constant) {
        // Differentiate the full physical Hessian, including the two
        // inverse-map factors, before contracting it with grad(mu).
        std::array<fluid_detail::Matrix<D1>,3> active{};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)for(int k=0;k<3;++k) {
            double derivative=0;
            for(int l=0;l<3;++l)
                derivative-=D[l][j]*H[i][l][k]+H[i][j][l]*D[l][k];
            for(int b=begin;b<end;++b) {
                const auto du=[&](int c){return column<0?direction[7*b+c]:double(c==column%7);};
                const Point dx{du(4),du(5),du(6)};
                derivative+=(du(i)-volume_dot(state.gradient[i],dx))*h[b][j][k];
            }
            active[i][j][k]=variable(H[i][j][k],derivative);
        }
        const auto diffusion=fluid_detail::viscous_divergence(data.fluid,fields.gradient,active);
        for(int i=0;i<3;++i)fields.pressure_viscous[i]=variable(dp[i],pressure[i])-diffusion[i];
    }
#endif
    Coefficients unused;
    const auto flux=point_response(data,fields,unused);
    const double trace=D[0][0]+D[1][1]+D[2][2];
    for(int i=0;i<4;++i) {
        const auto& m=flux.m[i];
        const auto& f=flux.stress[i];
        const double dm=m.derivative[0]+trace*m.value;
        const Point current{f[0].value,f[1].value,f[2].value};
        Point df;
        for(int k=0;k<3;++k)df[k]=f[k].derivative[0]+trace*current[k]-volume_dot(D[k],current);
        for(int a=0;a<T::nodes;++a)
            result[a*stride+i]+=weight*(shape[a]*dm+volume_dot(G[a],df));
    }
}
} // namespace mapped_law
} // namespace eonsim::fsi_detail
