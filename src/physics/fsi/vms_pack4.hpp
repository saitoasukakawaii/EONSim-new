#pragma once
#include "eonsim/dual.hpp"
#include "eonsim/fsi_element.hpp"
#include <cmath>
#include <cstring>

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
inline Tet4Flow::State<D> evaluate(const FsiElementData& data,
        const SimplexGeometry<Tet4Topology,D>& geo,const Tet4Flow::State<D>& f,
        const Tet4Topology::Nodal<Space3::Vector<D>>& mesh,const Tet4Flow::State<double>& old) {
    static_assert(Tet4Ale::dofs==28 && Tet4Flow::dofs==16);
    const auto& p=data.fluid;
    const double rho=p.density, nu=p.viscosity/rho, freq=2./data.regular_metric_dt;
    const double visc=36.*nu*nu, w=geo.volume.value*.25;
    const auto& g=geo.gradients;
    // K uses vertex four as the origin, H is the physical velocity gradient.
    // Match affine_gradients: only field gradients use node-zero differences.
    double difference[4][4]{};
    for(int a=1;a<4;++a) for(int i=0;i<4;++i)
        difference[a][i]=f[Tet4Flow::dof(a,i)].value-f[Tet4Flow::dof(0,i)].value;
    double K[3][3]{}, H[3][3]{}, dp[3]{}, div=0, trace=0, square=0;
    for(int i=0;i<3;++i) {
        for(int a=1;a<4;++a) dp[i]+=g[a][i].value*difference[a][3];
        for(int j=0;j<3;++j) {
            for(int a=1;a<4;++a) H[i][j]+=g[a][j].value*difference[a][i];
            for(int a=0;a<3;++a) K[i][j]+=g[a][i].value*g[a][j].value;
            square+=K[i][j]*K[i][j];
        }
        div+=H[i][i]; trace+=K[i][i];
    }
    Tet4Flow::State<D> out{};
    PointState cache[4]{};
    for(int q=0;q<4;++q) {
        auto& z=cache[q];
        double pressure=0, advection=0, tauB2=0;
        for(int a=0;a<4;++a) {
            z.N[a]=(5.+(a==q?3.:-1.)*std::sqrt(5.))/20.;
            pressure+=z.N[a]*f[Tet4Flow::dof(a,3)].value;
            for(int i=0;i<3;++i) {
                const int r=Tet4Flow::dof(a,i);
                z.u[i]+=z.N[a]*(f[r].value-mesh[a][i].value);
                z.m[i]+=(z.N[a]*rho/p.dt)*(f[r].value-old[r]);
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
                s=p.viscosity*(H[i][j]+H[j][i])-rho*z.up[i]*z.u[j];
                s+=(z.tb*z.du[i]-rho*z.up[i])*z.up[j];
                if(i==j) s+=z.tc*div-pressure;
            }
        }
        for(int a=0;a<4;++a) {
            z.force[a][3]=z.N[a]*div;
            for(int i=0;i<3;++i) {
                z.force[a][i]=z.N[a]*z.m[i];
                for(int j=0;j<3;++j) z.force[a][i]+=g[a][j].value*z.stress[i][j];
                z.force[a][3]-=g[a][i].value*z.up[i];
            }
            for(int i=0;i<4;++i) out[Tet4Flow::dof(a,i)].value+=w*z.force[a][i];
        }
    }
    // Reuse scalar quadrature states. Each vector carries four independent
    // tangent columns. No horizontal reduction or approximate reciprocal.
    for(int k=0;k<Tet4Ale::dofs;k+=columns) {
        V dg[4][3], df[4][4], dv[4][3], dH[3][3]{}, dK[3][3]{}, ddp[3]{};
        V ddiv{}, dtrace{}, dsquare{}, result[4][4]{};
        const V dw=load(geo.volume,k)*.25;
        for(int a=0;a<4;++a) {
            for(int i=0;i<4;++i) df[a][i]=load(f[Tet4Flow::dof(a,i)],k);
            for(int i=0;i<3;++i) {
                dg[a][i]=load(g[a][i],k);
                dv[a][i]=df[a][i]-load(mesh[a][i],k);
            }
        }
        for(int i=0;i<3;++i) {
            for(int a=1;a<4;++a)
                ddp[i]+=g[a][i].value*(df[a][3]-df[0][3])+difference[a][3]*dg[a][i];
            for(int j=0;j<3;++j) {
                for(int a=1;a<4;++a)
                    dH[i][j]+=g[a][j].value*(df[a][i]-df[0][i])+difference[a][i]*dg[a][j];
                for(int a=0;a<3;++a)
                    dK[i][j]+=dg[a][i]*g[a][j].value+g[a][i].value*dg[a][j];
                dsquare+=dK[i][j]*K[i][j]+K[i][j]*dK[i][j];
            }
            ddiv+=dH[i][i]; dtrace+=dK[i][i];
        }
        for(const auto& z:cache) {
            V du[3]{}, dm[3]{}, dpress{}, dadv{}, dup[3], dtau{}, dstress[3][3];
            for(int a=0;a<4;++a) {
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
            const V dinv=rho*((dadv+visc*dsquare)/(2.*z.root));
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
                    V s=p.viscosity*(dH[i][j]+dH[j][i])-((rho*dup[i])*z.u[j]+(rho*z.up[i])*du[j]);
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
                        dforce+=dg[a][j]*z.stress[i][j]+g[a][j].value*dstress[i][j];
                    result[a][i]+=dw*z.force[a][i]+w*dforce;
                    dc-=dg[a][i]*z.up[i]+g[a][i].value*dup[i];
                }
                result[a][3]+=dw*z.force[a][3]+w*dc;
            }
        }
        for(int a=0;a<4;++a) for(int i=0;i<4;++i)
            std::memcpy(out[Tet4Flow::dof(a,i)].derivative.data()+k,&result[a][i],sizeof(V));
    }
    return out;
}
} // namespace eonsim::vms_pack4
