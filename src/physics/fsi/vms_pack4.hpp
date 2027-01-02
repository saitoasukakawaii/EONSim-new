#pragma once
#include "eonsim/dual.hpp"
#include "eonsim/fsi_element.hpp"
#include "volume_laws.hpp"
#include <cmath>
#include <cstring>
#include <type_traits>

// AVX2 specialization for fully assembled P1 ALE/VMS Jacobians with a
// passive history. Geometry, stabilization and subgrid derivatives stay active.
// The general Dual path remains the reference for all other widths.
namespace eonsim::vms_pack4 {
using D = Dual<Tet4Ale::dofs>;
using V = double __attribute__((vector_size(32)));
constexpr int columns=sizeof(V)/sizeof(double);
static_assert(columns==4 && Tet4Ale::dofs%columns==0);
// Dual::derivative need not be 32-byte aligned.
inline V load(const D& x,int k) {
    V v;
    std::memcpy(&v,x.derivative.data()+k,sizeof(v));
    return v;
}
struct PointState {
    // u is relative transport, up is subgrid velocity and du is grad(u_fluid) * up.
    double N[4], u[3], m[3], up[3], du[3], stress[3][3], force[4][4];
    double root, inv, tc, tb, norm;
};
template<bool ShearDependent,class S>
inline Tet4Flow::State<D> evaluate_impl(const FsiElementData& data,
        const SimplexGeometry<Tet4Topology,S>& geo,const Tet4Flow::State<S>& f,
        const Tet4Topology::Nodal<Space3::Vector<S>>& mesh,const Tet4Flow::State<double>& old) {
    static_assert(Tet4Ale::dofs==28 && Tet4Flow::dofs==16);
    const auto& p=data.fluid;
    const double rho=p.density, freq=2./data.regular_metric_dt;
    const double w=primal(geo.volume)*.25;
    const auto& g=geo.gradients;
    // K uses vertex four as the origin, H is the physical velocity gradient.
    // Match affine_gradients: only field gradients use node-zero differences.
    double difference[4][4]{};
    for(int a=1;a<4;++a) for(int i=0;i<4;++i)
        difference[a][i]=primal(f[Tet4Flow::dof(a,i)])-primal(f[Tet4Flow::dof(0,i)]);
    double K[3][3]{}, dp[3]{}, div=0, trace=0, square=0;
    fluid_detail::Matrix<double> H{};
    for(int i=0;i<3;++i) {
        for(int a=1;a<4;++a) dp[i]+=primal(g[a][i])*difference[a][3];
        for(int j=0;j<3;++j) {
            for(int a=1;a<4;++a) H[i][j]+=primal(g[a][j])*difference[a][i];
            for(int a=0;a<3;++a) K[i][j]+=primal(g[a][i])*primal(g[a][j]);
            square+=K[i][j]*K[i][j];
        }
        div+=H[i][i]; trace+=K[i][i];
    }
    fsi_detail::ViscosityLinearization material{p.viscosity,0.};
    if constexpr(ShearDependent) material=fsi_detail::linearize_viscosity(p,H);
    const double nu=material.mu/rho,visc=36.*nu*nu;
    Tet4Flow::State<D> out{};
    PointState cache[4]{};
    for(int q=0;q<4;++q) {
        auto& z=cache[q];
        double pressure=0, advection=0, tauB2=0;
        for(int a=0;a<4;++a) {
            z.N[a]=(5.+(a==q?3.:-1.)*std::sqrt(5.))/20.;
            pressure+=z.N[a]*primal(f[Tet4Flow::dof(a,3)]);
            for(int i=0;i<3;++i) {
                const int r=Tet4Flow::dof(a,i);
                z.u[i]+=z.N[a]*(primal(f[r])-primal(mesh[a][i]));
                z.m[i]+=(z.N[a]*rho/p.dt)*(primal(f[r])-old[r]);
            }
        }
        for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
            advection+=z.u[i]*K[i][j]*z.u[j];
            z.m[i]+=rho*z.u[j]*H[i][j];
        }
        z.root=std::sqrt(freq*freq+advection+visc*square);
        z.inv=rho*z.root; z.tc=z.inv/trace;
        for(int i=0;i<3;++i) z.up[i]=-(z.m[i]+dp[i])/z.inv;
        for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            tauB2+=z.up[i]*K[i][j]*z.up[j];
        if(tauB2>1.e-24) { z.norm=std::sqrt(tauB2); z.tb=rho/z.norm; }
        for(int i=0;i<3;++i) {
            for(int j=0;j<3;++j) z.du[i]+=H[i][j]*z.up[j];
            z.m[i]+=rho*z.du[i];
            for(int j=0;j<3;++j) {
                double& s=z.stress[i][j];
                s=material.mu*(H[i][j]+H[j][i])-rho*z.up[i]*z.u[j];
                s+=(z.tb*z.du[i]-rho*z.up[i])*z.up[j];
                if(i==j) s+=z.tc*div-pressure;
            }
        }
        for(int a=0;a<4;++a) {
            z.force[a][3]=z.N[a]*div;
            for(int i=0;i<3;++i) {
                z.force[a][i]=z.N[a]*z.m[i];
                for(int j=0;j<3;++j) z.force[a][i]+=primal(g[a][j])*z.stress[i][j];
                z.force[a][3]-=primal(g[a][i])*z.up[i];
            }
            for(int i=0;i<4;++i) out[Tet4Flow::dof(a,i)].value+=w*z.force[a][i];
        }
    }
    // Reuse scalar quadrature states. Each vector carries four independent
    // tangent columns. No horizontal reduction or approximate reciprocal.
    // The direct assembled kernel groups the four fluid columns of a
    // single node. In these packets all metric derivatives vanish. Three
    // ALE columns use a zero padding lane, which is never published.
    const auto packet=[&](int k,auto tag) {
        constexpr int kind=decltype(tag)::value; // 0 general, 1 flow, 2 ALE
        constexpr bool moving=kind!=1;
        V dg[4][3], df[4][4], dv[4][3], dH[3][3]{}, dK[3][3]{}, ddp[3]{};
        V ddiv{}, dtrace{}, dsquare{}, result[4][4]{};
        V dw{};
        if constexpr(kind==0) {
            dw=load(geo.volume,k)*.25;
            for(int a=0;a<4;++a) {
                for(int i=0;i<4;++i) df[a][i]=load(f[Tet4Flow::dof(a,i)],k);
                for(int i=0;i<3;++i) {
                    dg[a][i]=load(g[a][i],k);
                    dv[a][i]=df[a][i]-load(mesh[a][i],k);
                }
            }
        } else {
            const int b=Tet4Ale::node(k);
            for(auto& row:df) for(auto& v:row) v=V{};
            for(auto& row:dv) for(auto& v:row) v=V{};
            if constexpr(moving) {
                const double inv_dt=(p.convection||data.backflow_stabilization>0)?1./data.mesh_velocity_dt(b):0.;
                for(int i=0;i<3;++i) {
                    dw[i]=(geo.volume*g[b][i])*.25;
                    dv[b][i][i]=-inv_dt;
                }
                for(int a=0;a<4;++a) for(int j=0;j<3;++j)
                    dg[a][j]=V{-g[a][0]*g[b][j],-g[a][1]*g[b][j],-g[a][2]*g[b][j],0.};
            } else {
                for(int i=0;i<4;++i) df[b][i][i]=1.;
                for(int i=0;i<3;++i) dv[b][i][i]=1.;
            }
        }
        for(int i=0;i<3;++i) {
            for(int a=1;a<4;++a)
                ddp[i]+=primal(g[a][i])*(df[a][3]-df[0][3])+(moving?difference[a][3]*dg[a][i]:V{});
            for(int j=0;j<3;++j) {
                for(int a=1;a<4;++a)
                    dH[i][j]+=primal(g[a][j])*(df[a][i]-df[0][i])+(moving?difference[a][i]*dg[a][j]:V{});
                if constexpr(moving) for(int a=0;a<3;++a)
                    dK[i][j]+=dg[a][i]*primal(g[a][j])+primal(g[a][i])*dg[a][j];
                dsquare+=dK[i][j]*K[i][j]+K[i][j]*dK[i][j];
            }
            ddiv+=dH[i][i]; dtrace+=dK[i][i];
        }
        V dmu{};
        if constexpr(ShearDependent) {
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
                dmu+=(H[i][j]+H[j][i])*dH[i][j];
            dmu*=material.slope;
        }
        for(const auto& z:cache) {
            V du[3]{}, dm[3]{}, dpress{}, dadv{}, dup[3], dtau{}, dstress[3][3];
            if constexpr(kind==1) {
                const double shape=z.N[Tet4Ale::node(k)];
                dpress[3]=shape;
                for(int i=0;i<3;++i) {du[i][i]=shape; dm[i][i]=shape*rho/p.dt;}
            } else if constexpr(kind==2) {
                const int b=Tet4Ale::node(k);
                for(int i=0;i<3;++i) du[i]=z.N[b]*dv[b][i];
            } else for(int a=0;a<4;++a) {
                dpress+=z.N[a]*df[a][3];
                for(int i=0;i<3;++i) {
                    du[i]+=z.N[a]*dv[a][i];
                    dm[i]+=(z.N[a]*rho/p.dt)*df[a][i];
                }
            }
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
                dadv+=(du[i]*K[i][j]+z.u[i]*dK[i][j])*z.u[j]+(z.u[i]*K[i][j])*du[j];
                dm[i]+=(rho*du[j])*H[i][j]+(rho*z.u[j])*dH[i][j];
            }
            V dbase=dadv+visc*dsquare;
            if constexpr(ShearDependent) dbase+=(72.*nu*square/rho)*dmu;
            const V dinv=rho*(dbase/(2.*z.root));
            const V dtc=(dinv-z.tc*dtrace)/trace;
            for(int i=0;i<3;++i) dup[i]=(-(dm[i]+ddp[i])-z.up[i]*dinv)/z.inv;
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
                dtau+=(dup[i]*K[i][j]+z.up[i]*dK[i][j])*z.up[j]+(z.up[i]*K[i][j])*dup[j];
            V dtb{};
            if(z.norm>0.) dtb=(-z.tb*(dtau/(2.*z.norm)))/z.norm;
            for(int i=0;i<3;++i) {
                V dd{};
                for(int j=0;j<3;++j) dd+=dH[i][j]*z.up[j]+H[i][j]*dup[j];
                dm[i]+=rho*dd;
                for(int j=0;j<3;++j) {
                    V s=material.mu*(dH[i][j]+dH[j][i])-((rho*dup[i])*z.u[j]+(rho*z.up[i])*du[j]);
                    if constexpr(ShearDependent) s+=dmu*(H[i][j]+H[j][i]);
                    s+=((dtb*z.du[i]+z.tb*dd)-rho*dup[i])*z.up[j]+(z.tb*z.du[i]-rho*z.up[i])*dup[j];
                    if(i==j) s+=dtc*div+z.tc*ddiv-dpress;
                    dstress[i][j]=s;
                }
            }
            for(int a=0;a<4;++a) {
                V dc=z.N[a]*ddiv;
                for(int i=0;i<3;++i) {
                    V dforce=z.N[a]*dm[i];
                    for(int j=0;j<3;++j)
                        dforce+=(moving?dg[a][j]*z.stress[i][j]:V{})+primal(g[a][j])*dstress[i][j];
                    result[a][i]+=dw*z.force[a][i]+w*dforce;
                    dc-=(moving?dg[a][i]*z.up[i]:V{})+primal(g[a][i])*dup[i];
                }
                result[a][3]+=dw*z.force[a][3]+w*dc;
            }
        }
        for(int a=0;a<4;++a) for(int i=0;i<4;++i)
            std::memcpy(out[Tet4Flow::dof(a,i)].derivative.data()+k,&result[a][i],kind==2?3*sizeof(double):sizeof(V));
    };
    if constexpr(std::is_same_v<S,double>) {
        for(int b=0;b<4;++b) packet(Tet4Ale::dof(b,0),std::integral_constant<int,1>{});
        for(int b=0;b<4;++b) packet(Tet4Ale::dof(b,Tet4Ale::mesh_offset),std::integral_constant<int,2>{});
    } else for(int k=0;k<Tet4Ale::dofs;k+=columns) packet(k,std::integral_constant<int,0>{});
    return out;
}
template<class S>
inline Tet4Flow::State<D> evaluate(const FsiElementData& data,
        const SimplexGeometry<Tet4Topology,S>& geo,const Tet4Flow::State<S>& f,
        const Tet4Topology::Nodal<Space3::Vector<S>>& mesh,const Tet4Flow::State<double>& old) {
    if(data.fluid.rheology.model==ViscosityModel::constant)
        return evaluate_impl<false>(data,geo,f,mesh,old);
    return evaluate_impl<true>(data,geo,f,mesh,old);
}
} // namespace eonsim::vms_pack4
