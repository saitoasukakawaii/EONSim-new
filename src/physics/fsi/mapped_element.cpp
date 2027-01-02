#include "mapped_element.hpp"
#include "mapped_hex8.hpp"
#include "eonsim/dual.hpp"
#include "eonsim/action_lanes.hpp"
#include <cstring>
#include "eonsim/fluid_residual.hpp"
#include "eonsim/time_step.hpp"
#include <type_traits>

namespace eonsim::fsi_detail {
namespace {
using namespace mapped_law;

// The first three lanes are spatial components. The fourth carries pressure
// in a velocity packet and is discarded in a mesh packet. Unaligned stores
// keep the existing seven-component trial ordering, including the last node.
#if EONSIM_ELEMENT_SIMD && defined(__AVX2__) && (defined(__GNUC__) || defined(__clang__))
using Columns=double __attribute__((vector_size(32)));
inline Columns columns(const Point& x,double p=0.) {return Columns{x[0],x[1],x[2],p};}
inline void store_columns(double* dst,const Columns& x,int n) {
    std::memcpy(dst,&x,n*sizeof(double));
}
#else
using Columns=ActionLanes;
inline Columns columns(const Point& x,double p=0.) {
    Columns r;
    r.values[0]=x[0];r.values[1]=x[1];r.values[2]=x[2];r.values[3]=p;
    return r;
}
inline void store_columns(double* dst,const Columns& x,int n) {
    std::copy_n(x.values.begin(),n,dst);
}
#endif

// Prism6 = P1(triangle) x P1(line). Each mixed coordinate derivative
// (s,t) and (t,r) is constant throughout one trial cell, even when the
// physical prism is warped. Rebuild on every ALE evaluation, never at
// Krylov or mesh lifetime. Each pack holds (u0,u1,u2,p) at one node.
struct Prism6Trial {
    using Flow=MappedFlow<Prism6Topology>;
    Columns difference[6],relative[6],increment[6];
    Point curvature[2]{};
    Prism6Trial(const Flow& data,const Flow::State& state,const std::array<Point,6>& x,
                const fe_detail::ReferencePoint& ref) {
        for(int a=0;a<6;++a) {
            const auto* u=state.data()+7*a;
            Point du,dv,dt;
            for(int i=0;i<3;++i) {
                du[i]=u[i]-state[i];
                dv[i]=u[i]-(u[4+i]-data.old_mesh[a][i])*data.inverse_mesh_dt[a];
                dt[i]=u[i]-data.old_velocity[a][i];
            }
            difference[a]=columns(du,u[3]-state[3]);
            relative[a]=columns(dv,u[3]);
            increment[a]=columns(dt);
            if(a)for(int k=0;k<2;++k)for(int i=0;i<3;++i)
                curvature[k][i]+=ref.mixed[k][a]*(x[a][i]-x[0][i]);
        }
    }

    // Mirror the six distinct entries of a symmetric physical Hessian.
    // Keep both mixed terms, accumulated in the scalar law's order.
    static constexpr int first[6]{0,1,2,0,1,2},second[6]{0,1,2,1,2,0};
    void sample(const Flow& data,const fe_detail::MappedPoint& q,Fields<double>& fields,
                std::array<VolumeMatrix,6>& h,std::array<VolumeMatrix,3>& H,Point& dp) const {
        const bool stabilized=data.metric_dt>0||data.fluid.tau>0;
        const double mass=data.fluid.density/data.fluid.dt;
        double pullback[2][6];
        if(stabilized)for(int k=0;k<2;++k) {
            const auto& r=q.inverse[(k+1)%3];
            const auto& s=q.inverse[(k+2)%3];
            for(int l=0;l<6;++l) {
                const int i=first[l],j=second[l];
                pullback[k][l]=r[i]*s[j]+s[i]*r[j];
            }
        }
        Columns velocity{},acceleration{},gradient[3]{},hessian[6]{};
        for(int a=0;a<6;++a) {
            const auto& g=q.gradient[a];
            velocity+=q.value[a]*relative[a];
            acceleration+=(mass*q.value[a])*increment[a];
            for(int j=0;j<3;++j)gradient[j]+=g[j]*difference[a];
            if(stabilized) {
                const double m0=q.reference->mixed[0][a]-volume_dot(g,curvature[0]);
                const double m1=q.reference->mixed[1][a]-volume_dot(g,curvature[1]);
                for(int l=0;l<6;++l) {
                    const int i=first[l],j=second[l];
                    const double value=m0*pullback[0][l]+m1*pullback[1][l];
                    h[a][i][j]=h[a][j][i]=value;
                    hessian[l]+=value*difference[a];
                }
            } else h[a]={};
        }
        double lane[4];
        store_columns(lane,velocity,4);
        std::copy_n(lane,3,fields.relative.begin());
        fields.pressure=lane[3];
        store_columns(fields.acceleration.data(),acceleration,3);
        for(int j=0;j<3;++j) {
            store_columns(lane,gradient[j],4);
            for(int i=0;i<3;++i)fields.gradient[i][j]=lane[i];
            dp[j]=lane[3];
        }
        if(stabilized)for(int l=0;l<6;++l) {
            const int j=first[l],k=second[l];
            store_columns(lane,hessian[l],3);
            for(int i=0;i<3;++i)H[i][j][k]=H[i][k][j]=lane[i];
        }
        if(data.metric_dt>0)fields.metric=inverse_metric<Prism6Topology>(q);
        for(int i=0;i<3;++i) {
            double visc=0.;
            for(int j=0;j<3;++j)visc+=H[i][j][j]+H[j][i][j];
            fields.pressure_viscous[i]=dp[i]-data.fluid.viscosity*visc;
        }
    }
};

// The material law is evaluated once. Each trial increment changes the
// spatial velocity gradient by a rank-one matrix t (x) grad(N_b), with
// t=e_k for velocity and t=-grad(u) e_k for mesh displacement. This keeps
// the metric and Hessian chains out of the test/trial double loop.
template<class T,bool Vms,bool Reduced>
void volume_tangent(const MappedFlow<T>& data,const fe_detail::MappedPoint& q,
        const Fields<double>& fields,const Flux<double>& flux,const Coefficients& c,
        const std::array<VolumeMatrix,T::nodes>& h,const std::array<VolumeMatrix,3>& H,
        const Point& dp,int stride,double* tangent) {
    constexpr int n=T::nodes,block=Reduced?4:7,width=block*n;
    const auto& G=q.gradient;
    const auto& grad=fields.gradient;
    const auto& M=fields.metric;
    const auto& v=fields.relative;
    const double rho=data.fluid.density,mu=data.fluid.viscosity;
    const auto product=[](const VolumeMatrix& a,const Point& x)->Point {
        return {volume_dot(a[0],x),volume_dot(a[1],x),volume_dot(a[2],x)};
    };
    const Point s{-flux.stress[3][0],-flux.stress[3][1],-flux.stress[3][2]};
    const Point mv=product(M,v),ms=product(M,s),adv=product(grad,s);
    const double dtau=data.metric_dt>0?-rho*rho*c.tau*c.tau:0.;
    const double inverse_trace=data.metric_dt>0?1./(M[0][0]+M[1][1]+M[2][2]):0.;
    const double grad_scale=data.grad_div_dt>0&&!Vms&&data.metric_dt>0?
        std::pow(rho*inverse_trace/c.grad_div,2):-dtau;
    const double db=Vms&&c.tau_b>0?-c.tau_b/volume_dot(s,ms):0.;
    constexpr bool full_hex=n==8&&!Reduced;
    const Columns unit[]{columns({1.,0.,0.}),columns({0.,1.,0.}),columns({0.,0.,1.})};
    const Columns pressure=columns({},1.);
    const Columns L[]{columns(grad[0]),columns(grad[1]),columns(grad[2])};
    const auto dot=[](const Point& r,const Columns* a){return r[0]*a[0]+r[1]*a[1]+r[2]*a[2];};
    // The two inverse-map terms in the viscous strong residual are
    // linear in grad(N_b). Factor their coefficients once at this point,
    // leaving only the trial Hessian B_b in the inner derivative loop.
    Columns inverse_terms[3][3];
    if constexpr(full_hex) {
        const Columns trace=columns(H[0][0])+columns(H[1][1])+columns(H[2][2]);
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            inverse_terms[i][j]=2.*columns(H[i][j])+columns(H[j][i])+(i==j?trace:Columns{});
    }
    // Four scalar coefficients per equation in contiguous trial-column
    // order. Reuse them at every test node with a vectorized contraction.
    // Align the four coefficient arrays independently for Prism6. Only
    // 42 entries are physical trial columns, including the two-lane tail.
    constexpr int row_width=n==6&&!Reduced?44:width;
    struct alignas(64) Row { std::array<double,row_width> mass,x,y,z; };
    std::array<Row,4> rows;
    for(int b=0;b<n;++b) {
        const auto& g=G[b];
        const auto& B=h[b];
        const double N=q.value[b],lap=B[0][0]+B[1][1]+B[2][2];
        const double wind=volume_dot(g,v),sub=volume_dot(g,s);
        const auto mg=product(M,g),mmg=product(M,mg);
        const double mass=N*rho/data.fluid.dt,mesh_speed=-N*data.inverse_mesh_dt[b];
        double pull[4];
        for(int i=0;i<3;++i)pull[i]=volume_dot(g,flux.stress[i]);
        pull[3]=full_hex?-sub:volume_dot(g,flux.stress[3]);
        const auto packet=[&](auto mesh_tag) {
            constexpr bool mesh=decltype(mesh_tag)::value;
            const double speed=mesh?mesh_speed:N;
            const int p=block*b+(mesh?4:0);
            const auto save=[&](auto& v,const Columns& value){store_columns(v.data()+p,value,mesh?3:4);};
            const Columns dw=mesh?columns(g):Columns{};
            // half variation of v^T M v + 36 nu^2 (M:M)
            const Columns omega=columns(mv)*(speed-(mesh?wind:0.))-
                (mesh?columns(mmg)*(72.*mu*mu/(rho*rho)):Columns{});
            const Columns dlog_tau=dtau*omega;
            const Columns dlog_div=grad_scale*omega+(mesh?2.*inverse_trace*columns(mg):Columns{});
            Columns dm[3],ds[3],t[3];
            for(int i=0;i<3;++i) {
                t[i]=mesh?-1.*L[i]:unit[i];
                if constexpr(full_hex&&mesh)dm[i]=(rho*(speed-wind))*L[i];
                else dm[i]=(mesh?Columns{}:mass*unit[i])+rho*(wind*t[i]+speed*L[i]);
                Columns strong;
                if constexpr(mesh) {
                    // d(H_i) contains the two inverse-map variations and
                    // the curvature of the coordinate increment. H is symmetric.
                    Columns visc=lap*L[i];
                    if constexpr(full_hex)visc+=dot(g,inverse_terms[i])+dot(B[i],L);
                    else for(int j=0;j<3;++j)
                        visc+=2.*g[j]*columns(H[i][j])+g[i]*columns(H[j][j])+g[j]*columns(H[j][i])+B[i][j]*L[j];
                    strong=-1.*g[i]*columns(dp)+mu*visc;
                } else strong=-mu*(columns(B[i])+lap*unit[i])+g[i]*pressure;
                ds[i]=s[i]*dlog_tau-c.tau*(dm[i]+strong);
            }
            const Columns div=dot(g,t);
            const Columns normal=c.grad_div*(div+flux.m[3]*dlog_div)-(mesh?Columns{}:N*pressure);
            const Columns dtau_b=Vms?db*(dot(ms,ds)-(mesh?sub*columns(ms):Columns{})):Columns{};
            for(int i=0;i<3;++i) {
                const Columns cross=Vms?dot(grad[i],ds)+sub*t[i]:Columns{};
                const double b0=Vms?c.tau_b*adv[i]-rho*s[i]:0.;
                // For the full Hex8 tangent combine both subscale
                // derivatives -rho*ds_i*(v_j+s_j) and both unit columns.
                const Columns b1=Vms?adv[i]*dtau_b+c.tau_b*cross-
                    (full_hex?Columns{}:rho*ds[i]):Columns{};
                save(rows[i].mass,dm[i]+rho*cross+flux.m[i]*dw);
                const auto stress=[&](int j) {
                    Columns value=mu*(t[i]*g[j]+g[i]*t[j]);
                    if constexpr(full_hex) {
                        value-=(rho*(v[j]+(Vms?s[j]:0.)))*ds[i]+(rho*s[i]*speed+(mesh?pull[i]:0.))*unit[j];
                        if constexpr(mesh)value+=flux.stress[i][j]*dw;
                    } else {
                        value-=rho*(ds[i]*v[j]+s[i]*speed*unit[j]);
                    }
                    if constexpr(Vms)value+=b1*s[j]+b0*ds[j];
                    if(i==j)value+=normal;
                    if constexpr(mesh&&!full_hex)value+=flux.stress[i][j]*dw-pull[i]*unit[j];
                    return value;
                };
                save(rows[i].x,stress(0));save(rows[i].y,stress(1));save(rows[i].z,stress(2));
            }
            save(rows[3].mass,div+flux.m[3]*dw);
            const auto continuity=[&](int j) {
                return -1.*ds[j]-(mesh?s[j]*dw+pull[3]*unit[j]:Columns{});
            };
            save(rows[3].x,continuity(0));save(rows[3].y,continuity(1));save(rows[3].z,continuity(2));
        };
        packet(std::false_type{});
        if constexpr(!Reduced)packet(std::true_type{});
    }
    if constexpr(full_hex||(n==6&&!Reduced))if(stride==block) {
        // Two test nodes share the same four directional coefficients.
        // Pairing them keeps the contiguous trial-column SIMD loop and the
        // original quadrature summation order, halving coefficient loads.
        for(int a=0;a<n;a+=2) {
            const double w0=q.weight*q.value[a],w1=q.weight*q.value[a+1];
            const double x0=q.weight*G[a][0],x1=q.weight*G[a+1][0];
            const double y0=q.weight*G[a][1],y1=q.weight*G[a+1][1];
            const double z0=q.weight*G[a][2],z1=q.weight*G[a+1][2];
            for(int i=0;i<4;++i) {
                const auto& row=rows[i];
                auto* lo=tangent+(a*block+i)*width;
                auto* hi=lo+block*width;
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd
#endif
                for(int l=0;l<width;++l) {
                    const double m=row.mass[l],x=row.x[l],y=row.y[l],z=row.z[l];
                    lo[l]+=w0*m+x0*x+y0*y+z0*z;
                    hi[l]+=w1*m+x1*x+y1*y+z1*z;
                }
            }
        }
        return;
    }
    for(int a=0;a<n;++a) {
        const double w=q.weight*q.value[a],x=q.weight*G[a][0],y=q.weight*G[a][1],z=q.weight*G[a][2];
        for(int i=0;i<4;++i) {
            const auto& row=rows[i];
            auto* out=tangent+(a*stride+i)*stride*n;
            const auto add=[&](double* dest,int first,int count) {
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd
#endif
                for(int l=0;l<count;++l) {
                    const int p=first+l;
                    dest[l]+=w*row.mass[p]+x*row.x[p]+y*row.y[p]+z*row.z[p];
                }
            };
            if(stride==block)add(out,0,width);
            else for(int b=0;b<n;++b)add(out+stride*b,block*b,block);
        }
    }
}


template<class T,int Width,class Trial=std::nullptr_t>
void integrate_point(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                     const std::array<Point,T::nodes>& x,const fe_detail::MappedPoint& q,
                     int stride,double* result,double* tangent,const double* direction,
                     MappedActionPoint<T>* snapshot=nullptr,Trial trial=nullptr) {
    constexpr int n=T::nodes;
    const auto& N=q.value;
    const auto& G=q.gradient;
    Fields<double> fields;
    std::array<VolumeMatrix,n> h;
    std::array<VolumeMatrix,3> H{};
    Point dp{};
    if constexpr(std::is_same_v<Trial,const Prism6Trial*>)trial->sample(data,q,fields,h,H,dp);
    else sample_point<T>(data,state,x,q,fields,h,H,dp);
    if(data.fluid.rheology.model!=ViscosityModel::constant) {
        const auto diffusion=fluid_detail::viscous_divergence(data.fluid,fields.gradient,H);
        for(int i=0;i<3;++i)fields.pressure_viscous[i]=dp[i]-diffusion[i];
    }
    if constexpr(Width<0) {
        snapshot->fields=fields;
        std::copy_n(G.begin(),n,snapshot->gradient.begin());
        snapshot->hessian=h;
        snapshot->velocity_hessian=H;
        snapshot->pressure_gradient=dp;
        snapshot->weight=q.weight;
    } else if constexpr(Width==1) {
        direction_at_point<T>(data,N,G,q.weight,h,H,dp,fields,stride,result,direction);
    } else {
        Coefficients coefficients;
        const auto flux=point_response(data,fields,coefficients);
        if constexpr(Width>1) {
            constexpr bool reduced=Width==4*n;
            if(data.fluid.rheology.model!=ViscosityModel::constant) {
                // Same linearization for assembled columns and matrix-free Jv.
                for(int b=0;b<n;++b)for(int j=0;j<(reduced?4:7);++j) {
                    std::array<double,7*n> action{};
                    direction_at_point<T>(data,N,G,q.weight,h,H,dp,fields,7,action.data(),nullptr,7*b+j);
                    for(int a=0;a<n;++a)for(int i=0;i<4;++i)
                        tangent[(a*stride+i)*stride*n+b*stride+j]+=action[7*a+i];
                }
            } else if(data.vms)volume_tangent<T,true,reduced>(data,q,fields,flux,coefficients,h,H,dp,stride,tangent);
            else volume_tangent<T,false,reduced>(data,q,fields,flux,coefficients,h,H,dp,stride,tangent);
        }
        for(int i=0;i<4;++i)for(int a=0;a<n;++a)
            result[a*stride+i]+=q.weight*(N[a]*flux.m[i]+volume_dot(G[a],flux.stress[i]));
    }
}

// Pressure and negative relative normal flow act on the current vector
// area. The sign test chooses the same branch for residual and derivative.
template<class T,int Width>
void integrate_faces(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                     const std::array<Point,T::nodes>& x,int stride,double* result,double* tangent,
                     const double* direction) {
    const auto& top=cell_topology3d(T::nodes);
    for(int f=0;f<top.faces;++f) {
        if(!((data.pressure_faces|data.backflow_faces)&(1u<<f)))continue;
        const auto& node=top.face_nodes[f];
        const int n=top.face_vertices[f];
        const double p=data.pressure_faces&(1u<<f)?data.pressure:0.;
        std::array<Point,4> face{};
        for(int a=0;a<n;++a)face[a]=x[node[a]];
        surface_rule(n,face,[&](const SurfaceSample& q) {
            Point u{};
            for(int b=0;b<n;++b)for(int i=0;i<3;++i) {
                const int v=node[b];
                u[i]+=q.value[b]*(state[7*v+i]-(state[7*v+4+i]-data.old_mesh[v][i])*data.inverse_mesh_dt[v]);
            }
            const double normal=volume_dot(q.area,u);
            const double factor=normal<0?data.fluid.density*data.backflow:0.;
            if constexpr(Width!=1)for(int a=0;a<n;++a)for(int i=0;i<3;++i)
                result[node[a]*stride+i]+=q.weight*q.value[a]*(p*q.area[i]-factor*normal*u[i]);
            if constexpr(Width>0)for(int b=0;b<n;++b)for(int k=0;k<3;++k) {
                const Point da=q.area_derivative(b,k);
                const double dw=-q.value[b]*data.inverse_mesh_dt[node[b]];
                const double dnormal=volume_dot(da,u)+dw*q.area[k];
                for(int i=0;i<3;++i) {
                    const double dv=-factor*q.value[b]*(q.area[k]*u[i]+(i==k?normal:0.));
                    const double dd=p*da[i]-factor*(dnormal*u[i]+(i==k?normal*dw:0.));
                    for(int a=0;a<n;++a) {
                        const int row=node[a]*stride+i;
                        const double weight=q.weight*q.value[a];
                        if constexpr(Width==1)result[row]+=weight*(dv*direction[7*node[b]+k]+dd*direction[7*node[b]+4+k]);
                        else {
                            const int col=row*stride*T::nodes+node[b]*stride+k;
                            tangent[col]+=weight*dv;
                            if constexpr(Width!=4*T::nodes)tangent[col+4]+=weight*dd;
                        }
                    }
                }
            }
        });
    }
}

template<class T,int Width>
void finish_flow(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                 const std::array<Point,T::nodes>& x,int stride,double* result,double* tangent,
                 const double* direction) {
    constexpr int n=T::nodes;
    if(data.pressure_faces||data.backflow_faces)
        integrate_faces<T,Width>(data,state,x,stride,result,tangent,direction);

    const auto* d=Width==1?direction:state.data();
    for(int a=0;a<n;++a)for(int i=0;i<3;++i) {
        const int row=stride*a+4+i;
        if(const auto* elastic=data.elasticity.get()) {
            for(int b=0;b<n;++b)for(int k=0;k<3;++k) {
                const auto value=elastic->stiffness[(3*a+i)*3*n+3*b+k];
                result[row]+=value*(d[7*b+4+k]-(Width==1?0.:elastic->accepted[3*b+k]));
                if constexpr(Width>1)tangent[row*stride*n+stride*b+4+k]+=value;
            }
        } else for(int b=0;b<n;++b) {
            const double value=data.laplace[a*n+b];
            result[row]+=value*d[7*b+4+i];
            if constexpr(Width>1)tangent[row*stride*n+stride*b+4+i]+=value;
        }
    }
    for(int a=0;a<n;++a)for(int i=0;i<7;++i)
        if(!std::isfinite(result[stride*a+i]))throw StepRejected("Nonfinite mapped FSI residual or action");
    if constexpr(Width>1) {
        int valid=1;
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd reduction(&:valid)
#endif
        for(int i=0;i<stride*stride*n*n;++i) valid&=std::isfinite(tangent[i]);
        if(!valid)throw StepRejected("Nonfinite mapped FSI tangent");
    }
}

// Freeze the branch decisions and the scalar factors multiplying the
// metric and subscale variations. Packing happens once per Newton state.
template<class T>
void freeze_lane(const MappedFlow<T>& data,const std::array<Point,T::nodes>& x,const fe_detail::MappedPoint& q,
                 const MappedActionPoint<T>& p,MappedActionPacket<T>& out,std::size_t lane) {
    Coefficients c;
    const auto flux=point_response(data,p.fields,c);
    const auto save=[lane](ActionLanes& x,double a){x.values[lane]=a;};
    const auto vector=[&](auto& x,const auto& v){for(int i=0;i<3;++i)save(x[i],v[i]);};
    const auto matrix=[&](auto& x,const auto& a){for(int i=0;i<3;++i)vector(x[i],a[i]);};
    if constexpr(T::nodes==8)hex8_action::freeze(x,q,out,lane);
    else for(int b=0;b<T::nodes;++b) {
        auto& a=out.basis[b];
        save(a.shape,q.value[b]);vector(a.g,p.gradient[b]);matrix(a.h,p.hessian[b]);
    }
    const auto& g=p.fields.metric;
    matrix(out.grad,p.fields.gradient);matrix(out.metric,g);
    vector(out.pressure_gradient,p.pressure_gradient);vector(out.relative,p.fields.relative);
    // Contract the two inverse-map variations of H once. The term with
    // D[k][i] contributes to the diagonal j=i of the remaining D[k][j].
    const auto& H=p.velocity_hessian;
    for(int k=0;k<3;++k) {
        const double div=H[0][k][0]+H[1][k][1]+H[2][k][2];
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            save(out.viscous_map[i][k][j],2.*H[i][k][j]+H[j][i][k]+(i==j?div:0.));
    }
    for(int i=0;i<4;++i)save(out.mass[i],flux.m[i]);
    for(int i=0;i<3;++i)vector(out.stress[i],flux.stress[i]);
    const Point sub{-flux.stress[3][0],-flux.stress[3][1],-flux.stress[3][2]};
    vector(out.subscale,sub);
    save(out.weight,q.weight);save(out.tau,c.tau);save(out.grad_div,c.grad_div);save(out.tau_b,c.tau_b);
    const double rho=data.fluid.density;
    const double scale=data.metric_dt>0?rho*rho*c.tau*c.tau:0.;
    const double inv=data.metric_dt>0?1./(g[0][0]+g[1][1]+g[2][2]):0.;
    save(out.log_tau,-scale);
    save(out.log_div,data.grad_div_dt>0&&!data.vms&&data.metric_dt>0?
         std::pow(rho*inv/c.grad_div,2):scale);
    save(out.two_inverse_trace,2.*inv);
    save(out.subscale_slope,c.tau_b>0?-c.tau_b/quadratic(g,sub):0.);
}

// Directional form of the assembled rank-one derivative. D = grad(delta x).
// Material increments include the change of inverse map. Apply the test
// gradient pullback and weight derivative before the ordered lane sum.
template<class T,bool Vms,class Direction>
void apply_packet(const MappedFlow<T>& data,const MappedActionPacket<T>& p,int stride,
                  double* result,const Direction& direction,std::size_t active) {
    using L=ActionLanes;
    using V=typename MappedActionPacket<T>::V;
    using M=typename MappedActionPacket<T>::M;
    const auto dot=[](const V& a,const V& b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];};
    const auto trace=[](const M& a){return a[0][0]+a[1][1]+a[2][2];};
    const auto& g=p.metric;
    const auto& s=p.subscale;
    const auto& v=p.relative;
    const auto& A=p.grad;
    M D{},G{};
    V du{},dv{},pressure{},visc{};
    L dp{};
    if constexpr(T::nodes==8)hex8_action::evaluate(p,direction,D,G,du,dv,dp,pressure,visc);
    else for(int b=0;b<T::nodes;++b) {
        const auto& a=p.basis[b];
        const auto* d=direction.data()+7*b;
        const auto& B=a.h;
        const L laplace=trace(B);
        const V dx{d[4],d[5],d[6]};
        const L value=d[3]-dot(p.pressure_gradient,dx);
        dp+=a.shape*d[3];
        for(int i=0;i<3;++i) {
            du[i]+=a.shape*d[i];
            dv[i]+=a.shape*(d[i]-d[4+i]*data.inverse_mesh_dt[b]);
            pressure[i]+=value*a.g[i];
            const L material=d[i]-dot(A[i],dx);
            visc[i]+=material*laplace;
            for(int j=0;j<3;++j) {
                D[i][j]+=dx[i]*a.g[j];
                G[i][j]+=material*a.g[j];
                visc[j]+=material*B[j][i];
            }
        }
    }
    const double rho=data.fluid.density,mu=data.fluid.viscosity;
    L omega{},contraction{};
    for(int i=0;i<3;++i) {
        omega+=(dv[i]-dot(D[i],v))*dot(g[i],v);
        contraction+=dot(D[i],g[i]);
        for(int j=0;j<3;++j) {
            omega-=(72.*mu*mu/(rho*rho))*D[i][j]*dot(g[i],g[j]);
            visc[i]-=dot(D[j],p.viscous_map[i][j]);
        }
    }
    const L log_tau=p.log_tau*omega;
    const L log_div=p.log_div*omega+p.two_inverse_trace*contraction;
    const L div=trace(G),dw=trace(D),normal=p.grad_div*(div+p.mass[3]*log_div)-dp;
    V dm{},ds{};
    L db{};
    for(int i=0;i<3;++i) {
        dm[i]=(rho/data.fluid.dt)*du[i]+rho*(dot(G[i],v)+dot(A[i],dv));
        ds[i]=s[i]*log_tau-p.tau*(dm[i]+pressure[i]-mu*visc[i]);
        if constexpr(Vms)db+=dot(g[i],s)*(ds[i]-dot(D[i],s));
    }
    if constexpr(Vms)db=p.subscale_slope*db;
    for(int i=0;i<4;++i) {
        L mass=dw*p.mass[i];
        V stress{};
        if(i==3) {
            mass+=div;
            for(int j=0;j<3;++j)stress[j]=dot(D[j],s)-ds[j]-dw*s[j];
        } else {
            const auto& f=p.stress[i];
            const L cross=Vms?dot(G[i],s)+dot(A[i],ds):L{};
            const L b0=Vms?p.tau_b*dot(A[i],s)-rho*s[i]:L{};
            const L b1=Vms?db*dot(A[i],s)+p.tau_b*cross-rho*ds[i]:L{};
            mass+=dm[i]+rho*cross;
            for(int j=0;j<3;++j) {
                stress[j]=mu*(G[i][j]+G[j][i])-rho*(ds[i]*v[j]+s[i]*dv[j])+dw*f[j]-dot(D[j],f);
                if constexpr(Vms)stress[j]+=b1*s[j]+b0*ds[j];
                if(i==j)stress[j]+=normal;
            }
        }
        if constexpr(T::nodes==8)hex8_action::scatter(p,mass,stress,stride,result+i);
        else for(int a=0;a<T::nodes;++a) {
            const L value=p.weight*(p.basis[a].shape*mass+dot(p.basis[a].g,stress));
            for(std::size_t k=0;k<active;++k)result[stride*a+i]+=value.values[k];
        }
    }
}

template<class T,int Width>
void evaluate(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
              int stride,double* result,double* tangent,const double* direction,
              const MappedActionPoint<T>* frozen=nullptr,MappedActionPoint<T>* prepare=nullptr,
              MappedActionPacket<T>* packets=nullptr) {
    constexpr int n=T::nodes;
    auto x=data.reference.coordinates;
    for(int a=0;a<n;++a)for(int i=0;i<3;++i)x[a][i]+=state[7*a+4+i];
    try {if(!frozen)validate_volume_geometry<T>(x);}
    catch(const std::runtime_error& e) {throw StepRejected(std::string("Invalid trial ALE map: ")+e.what());}
    const auto integrate=[&](const auto& rule) {
        if constexpr(n==6&&(Width==0||Width==7*n))if(stride==7) {
            const Prism6Trial trial(data,state,x,rule.front());
            for(const auto& ref:rule) {
                fe_detail::MappedPoint q;
                q.reference=&ref;
                q.weight=ref.weight*map_volume_basis(x,n,ref.basis,q,nullptr,&q.inverse);
                integrate_point<T,Width>(data,state,x,q,7,result,tangent,direction,nullptr,&trial);
            }
            return;
        }
        std::size_t point=0;
        for(const auto& ref:rule) {
            if constexpr(Width==1)if(frozen) {
                const auto& p=*frozen++;
                direction_at_point<T>(data,ref.basis.value,p.gradient,p.weight,p.hessian,p.velocity_hessian,
                                   p.pressure_gradient,p.fields,stride,result,direction);
                continue;
            }
            fe_detail::MappedPoint q;
            q.reference=&ref;
            q.weight=ref.weight*map_volume_basis(x,n,ref.basis,q,nullptr,&q.inverse);
            if constexpr(Width==-2) {
                MappedActionPoint<T> p;
                integrate_point<T,-1>(data,state,x,q,stride,nullptr,nullptr,nullptr,&p);
                const auto lane=point%ActionLanes::width;
                auto& packet=packets[point/ActionLanes::width];
                freeze_lane(data,x,q,p,packet,lane);
                ++point;
            } else {
                integrate_point<T,Width>(data,state,x,q,stride,result,tangent,direction,prepare);
                if constexpr(Width<0)++prepare;
            }
        }
    };
    if(data.high_order)integrate(fe_detail::reference_rule<T>());
    else integrate(fe_detail::reference_rule<T,true>());
    if constexpr(Width>=0)finish_flow<T,Width>(data,state,x,stride,result,tangent,direction);
}
} // namespace

template<class T>
MappedFlow<T>::MappedFlow(const std::array<Point,T::nodes>& x,const Space3::Tensor<double>& diffusion,
                          double mean_volume,double power,bool high)
    :high_order(high) {
    validate_volume_geometry<T>(x);
    reference.coordinates=x;
    // Prepare the static operator once. Both stabilization modes use the
    // same physical metric, including the uncollapsed Pyramid5 chart.
    for_each_volume_point<T>(reference,[&](const auto& q) {
        reference.volume+=q.weight;
        const auto g=inverse_metric<T>(q);
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)reference.metric[i][j]+=q.weight*g[i][j];
        for(int a=0;a<T::nodes;++a) {
            Point flux{};
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)flux[i]+=diffusion[3*i+j]*q.gradient[a][j];
            for(int b=0;b<T::nodes;++b)
                laplace[a*T::nodes+b]+=q.weight*volume_dot(flux,q.gradient[b]);
        }
    });
    if(!(reference.volume>0)||!std::isfinite(reference.volume))throw std::runtime_error("Invalid FSI cell volume");
    for(auto& row:reference.metric)for(auto& value:row) {
        value/=reference.volume;
        if(!std::isfinite(value))throw std::runtime_error("Invalid FSI inverse mapping metric");
    }
    const double coefficient=std::pow(mean_volume/reference.volume,power);
    if(!(coefficient>0)||!std::isfinite(coefficient))throw std::runtime_error("Invalid mesh diffusion weight");
    for(auto& value:laplace)value*=coefficient;
}

template<class T>
void MappedFlow<T>::prepare_elasticity(const VectorState& accepted,double poisson) {
    auto x=reference.coordinates;
    for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)x[a][i]+=accepted[3*a+i];
    validate_volume_geometry<T>(x);
    const double lambda=poisson/((1+poisson)*(1-2*poisson)),mu=.5/(1+poisson);
    if(!elasticity)elasticity=std::make_unique<Elasticity>();
    elasticity->accepted=accepted;
    auto& k=elasticity->stiffness;
    k.fill(0.);
    // Reference-chart weights, accepted gradients as in the affine MESH
    // law. The pyramid chart has a collapsed cross-section (1-t)^2.
    for(const auto& ref:fe_detail::reference_rule<T>()) {
        Scalar3DPoint q;
        map_volume_basis(x,T::nodes,ref.basis,q,nullptr,nullptr);
        const double height=T::nodes==5?1.-q.value[4]:1.;
        const double weight=ref.weight*height*height;
        for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)
        for(int b=0;b<T::nodes;++b)for(int j=0;j<3;++j)
            k[(3*a+i)*3*T::nodes+3*b+j]+=weight*linear_elastic_stiffness(q.gradient[a],q.gradient[b],i,j,lambda,mu);
    }
}

template<class T>
void mapped_flow_element(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                         int stride,double* result,double* tangent,const typename MappedFlow<T>::State* direction) {
    if(!(data.fluid.dt>0&&data.fluid.density>0&&data.fluid.viscosity>0)||
       data.fluid.tau<0||!data.fluid.convection||(data.vms&&!(data.metric_dt>0))||
       (stride!=7&&stride!=10)||(direction&&tangent))
        throw std::invalid_argument("Invalid mapped FSI coefficients or output mode");
    if(direction)evaluate<T,1>(data,state,stride,result,nullptr,direction->data());
    else if(tangent)evaluate<T,7*T::nodes>(data,state,stride,result,tangent,nullptr);
    else evaluate<T,0>(data,state,stride,result,nullptr,nullptr);
}

template<class T>
void finish_mapped_volume(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                          int stride,double* result,double* tangent,const double* flow,const double* jac) {
    constexpr int n=T::nodes;
    if(!flow||bool(tangent)!=bool(jac))throw std::logic_error("Missing mapped FSI volume contribution");
    auto x=data.reference.coordinates;
    for(int a=0;a<n;++a) {
        for(int i=0;i<3;++i)x[a][i]+=state[7*a+4+i];
        for(int i=0;i<4;++i) {
            const int row=stride*a+i;
            result[row]+=flow[4*a+i];
            if(tangent)for(int b=0;b<n;++b)
                std::copy_n(jac+(4*a+i)*7*n+7*b,7,tangent+row*stride*n+stride*b);
        }
    }
    // Geometry was certified before enqueue. Only boundary tractions and
    // mesh equations remain on the host, in the usual physical ordering.
    if(tangent)finish_flow<T,7*n>(data,state,x,stride,result,tangent,nullptr);
    else finish_flow<T,0>(data,state,x,stride,result,nullptr,nullptr);
}

template<class T>
void prepare_mapped_action(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                           MappedActionPoint<T>* points) {
    evaluate<T,-1>(data,state,7,nullptr,nullptr,nullptr,nullptr,points);
}

template<class T>
void apply_mapped_action(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                         int stride,double* result,const typename MappedFlow<T>::State& direction,
                         const MappedActionPoint<T>* points) {
    evaluate<T,1>(data,state,stride,result,nullptr,direction.data(),points);
}

template<class T>
void prepare_mapped_packets(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                            MappedActionPacket<T>* packets) {
    if(data.fluid.rheology.model!=ViscosityModel::constant)
        throw std::invalid_argument("Mapped SIMD packets require constant viscosity; use scalar partial assembly");
    evaluate<T,-2>(data,state,7,nullptr,nullptr,nullptr,nullptr,nullptr,packets);
}

template<class T>
void apply_mapped_packets(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                          int stride,double* result,const typename MappedFlow<T>::State& direction,
                          const MappedActionPacket<T>* packets) {
    if(data.fluid.rheology.model!=ViscosityModel::constant)
        throw std::invalid_argument("Mapped SIMD packets require constant viscosity; use scalar partial assembly");
    const auto count=MappedActionPoint<T>::count(data.high_order);
    const auto apply=[&](const auto& d) {
        for(std::size_t i=0;i<count;i+=ActionLanes::width,++packets) {
            const auto n=std::min(count-i,ActionLanes::width);
            if(data.vms)apply_packet<T,true>(data,*packets,stride,result,d,n);
            else apply_packet<T,false>(data,*packets,stride,result,d,n);
        }
    };
    if constexpr(T::nodes==8)apply(hex8_action::Direction(data,direction));
    else apply(direction);
    if(data.pressure_faces||data.backflow_faces) {
        auto x=data.reference.coordinates;
        for(int a=0;a<T::nodes;++a)for(int i=0;i<3;++i)x[a][i]+=state[7*a+4+i];
        finish_flow<T,1>(data,state,x,stride,result,nullptr,direction.data());
    } else finish_flow<T,1>(data,state,data.reference.coordinates,stride,result,nullptr,direction.data());
}

template<class T>
void mapped_flow_preconditioner(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                                int stride,double* result,double* tangent) {
    // The reduced P mask drops only fluid-row mesh columns. Keep ALE
    // stiffness, relative-flow velocity columns and all physical residuals.
    evaluate<T,4*T::nodes>(data,state,stride,result,tangent,nullptr);
}

template<class T>
void mapped_flow_difference(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                            int stride,double* tangent) {
    constexpr int n=T::nodes;
    for(int col=0;col<7*n;++col) {
        auto x=state;
        std::array<double,7*n> plus{},minus{};
        const double scale=col%7<4?1.:std::cbrt(data.reference.volume);
        const double eps=1.e-6*(scale+std::abs(state[col]));
        x[col]+=eps; mapped_flow_element<T>(data,x,7,plus.data(),nullptr);
        x[col]-=2*eps; mapped_flow_element<T>(data,x,7,minus.data(),nullptr);
        for(int row=0;row<7*n;++row)
            tangent[(row/7*stride+row%7)*stride*n+col/7*stride+col%7]+=(plus[row]-minus[row])/(2*eps);
    }
}

#define EONSIM_MAPPED_KERNEL(T) \
    template struct MappedFlow<T>; \
    template void finish_mapped_volume<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*,double*,const double*,const double*); \
    template void prepare_mapped_packets<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,MappedActionPacket<T>*); \
    template void apply_mapped_packets<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*,const MappedFlow<T>::State&,const MappedActionPacket<T>*); \
    template void prepare_mapped_action<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,MappedActionPoint<T>*); \
    template void apply_mapped_action<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*,const MappedFlow<T>::State&,const MappedActionPoint<T>*); \
    template void mapped_flow_element<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*,double*,const MappedFlow<T>::State*); \
    template void mapped_flow_preconditioner<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*,double*); \
    template void mapped_flow_difference<T>(const MappedFlow<T>&,const MappedFlow<T>::State&,int,double*);
EONSIM_MAPPED_KERNEL(Prism6Topology)
EONSIM_MAPPED_KERNEL(Pyramid5Topology)
EONSIM_MAPPED_KERNEL(Hex8Topology)
#undef EONSIM_MAPPED_KERNEL
} // namespace eonsim::fsi_detail
