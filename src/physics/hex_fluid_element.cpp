#include "eonsim/hex_fluid_element.hpp"
#include "eonsim/fluid_residual.hpp"
#include "eonsim/scalar3d_element.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
namespace {
using Matrix=std::array<Point,3>;
using State=Hex8Flow::State<double>;
using ShapeOperators=std::array<Matrix,8>;

double dot(const Point& a,const Point& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

// Column k of L_a is div(2 eps(N_a e_k)) = (I Laplacian + Hessian) N_a.
// Obtain the inverse map gradients from the mapped Q1 basis itself, so the
// Hessian uses precisely the same reference coordinates and map as the weak form.
ShapeOperators viscous_operators(const std::array<Point,8>& x,const Scalar3DPoint& q) {
    const auto& corner=cell_topology3d(8).reference;
    Point xi{};
    Matrix inverse{};
    for(int a=0;a<8;++a)for(int r=0;r<3;++r)if(corner[a][r]) {
        xi[r]+=q.value[a];
        for(int i=0;i<3;++i)inverse[r][i]+=q.gradient[a][i];
    }

    ShapeOperators op{};
    // J^T H_x(N_a) J = H_xi(N_a) - sum_i (dN_a/dx_i) H_xi(x_i).
    // Only the three mixed pairs of reference derivatives can be nonzero.
    for(int t=0;t<3;++t) {
        const int r=(t+1)%3,s=(t+2)%3;
        std::array<double,8> mixed{};
        Point map_mixed{};
        for(int a=0;a<8;++a) {
            mixed[a]=(corner[a][r]==corner[a][s]?1.:-1.)*(corner[a][t]?xi[t]:1-xi[t]);
            for(int i=0;i<3;++i)map_mixed[i]+=mixed[a]*(x[a][i]-x[0][i]);
        }
        const double trace=2*dot(inverse[r],inverse[s]);
        for(int a=0;a<8;++a) {
            const double factor=mixed[a]-dot(q.gradient[a],map_mixed);
            for(int i=0;i<3;++i)for(int k=0;k<3;++k)
                op[a][i][k]+=factor*(inverse[r][i]*inverse[s][k]+inverse[s][i]*inverse[r][k]
                                      +(i==k?trace:0.));
        }
    }
    return op;
}
} // namespace

HexFluidGeometry make_hex_fluid_geometry(const std::array<Point,8>& x) {
    HexFluidGeometry g{x,0};
    const auto rule=make_scalar3d_quadrature(x,8);
    const auto& corner=cell_topology3d(8).reference;
    for(const auto& q:rule.points) {
        g.volume+=q.weight;
        // xi_r = sum_a xi_ar N_a, hence grad_x xi_r = row r of J^{-1}.
        for(int r=0;r<3;++r) {
            Point row{};
            for(int a=0;a<8;++a)if(corner[a][r])
                for(int i=0;i<3;++i)row[i]+=q.gradient[a][i];
            for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                g.metric[i][j]+=q.weight*row[i]*row[j];
        }
    }
    if(!(g.volume>0)||!std::isfinite(g.volume))throw std::runtime_error("Invalid Hex8 fluid volume");
    for(auto& row:g.metric)for(double& value:row) {
        value/=g.volume;
        if(!std::isfinite(value))throw std::runtime_error("Invalid Hex8 stabilization metric");
    }
    return g;
}

FluidElementResult<Hex8Topology> hex_fluid_element(const HexFluidGeometry& geometry,
    const FluidParameters& p,const State& x,const State& previous,bool compute_tangent)
{
    using Flow=Hex8Flow;
    validate_fluid_coefficients(p,p.tau,p.grad_div_viscosity);
    const double mass=p.dt>0?p.density/p.dt:0;
    const auto rule=make_scalar3d_quadrature(geometry.coordinates,8);
    FluidElementResult<Hex8Topology> result;
    for(const auto& q:rule.points) {
        const auto& N=q.value;
        const auto& G=q.gradient;
        const auto visc=p.tau>0?viscous_operators(geometry.coordinates,q):ShapeOperators{};
        Matrix grad{};
        Point transport{},inertia{},strong{};
        double pressure=0;
        for(int b=0;b<8;++b) {
            const double pb=x[Flow::dof(b,Flow::pressure)];
            pressure+=N[b]*pb;
            for(int i=0;i<3;++i) {
                const int col=Flow::dof(b,i);
                // Subtract nodal velocities before interpolation for small time steps.
                inertia[i]+=mass*N[b]*(x[col]-previous[col]);
                if(p.convection)transport[i]+=p.density*N[b]*x[col];
                strong[i]+=G[b][i]*(pb-x[Flow::pressure]);
                for(int j=0;j<3;++j) {
                    grad[i][j]+=G[b][j]*(x[col]-x[i]);
                    strong[i]-=p.viscosity*visc[b][i][j]*(x[Flow::dof(b,j)]-x[j]);
                }
            }
        }
        const double div=grad[0][0]+grad[1][1]+grad[2][2];
        for(int i=0;i<3;++i) {
            inertia[i]+=dot(transport,grad[i]);
            strong[i]+=inertia[i];
        }
        std::array<double,8> streamline{};
        for(int a=0;a<8;++a) {
            streamline[a]=dot(transport,G[a]);
            for(int i=0;i<3;++i) {
                double weak=N[a]*inertia[i]+G[a][i]*(p.grad_div_viscosity*div-pressure);
                for(int j=0;j<3;++j)weak+=p.viscosity*G[a][j]*(grad[i][j]+grad[j][i]);
                result.residual[Flow::dof(a,i)]+=q.weight*(weak+p.tau*streamline[a]*strong[i]);
            }
            result.residual[Flow::dof(a,Flow::pressure)]+=q.weight*(N[a]*div+p.tau*dot(G[a],strong));
        }
        if(!compute_tangent)continue;

        for(int b=0;b<8;++b)for(int k=0;k<Flow::components;++k) {
            const int col=Flow::dof(b,k);
            const bool velocity=k!=Flow::pressure;
            const double dtransport=velocity&&p.convection?p.density*N[b]:0.;
            Point dinertia{},dstrong{};
            if(velocity) {
                dinertia[k]=mass*N[b]+streamline[b];
                for(int i=0;i<3;++i) {
                    dinertia[i]+=dtransport*grad[i][k];
                    dstrong[i]=dinertia[i]-p.viscosity*visc[b][i][k];
                }
            } else dstrong=G[b];

            for(int a=0;a<8;++a) {
                const double dstream=velocity?dtransport*G[a][k]:0.;
                const double laplace=dot(G[a],G[b]);
                for(int i=0;i<3;++i) {
                    double weak=-G[a][i]*N[b];
                    if(velocity)weak=N[a]*dinertia[i]+p.grad_div_viscosity*G[a][i]*G[b][k]
                        +p.viscosity*(G[a][k]*G[b][i]+(i==k?laplace:0.));
                    const double supg=p.tau*(dstream*strong[i]+streamline[a]*dstrong[i]);
                    result.tangent[Flow::matrix(Flow::dof(a,i),col)]+=q.weight*(weak+supg);
                }
                const double continuity=velocity?N[a]*G[b][k]:0.;
                result.tangent[Flow::matrix(Flow::dof(a,Flow::pressure),col)]+=
                    q.weight*(continuity+p.tau*dot(G[a],dstrong));
            }
        }
    }
    for(double v:result.residual)if(!std::isfinite(v))throw std::runtime_error("Nonfinite Hex8 fluid residual");
    if(compute_tangent)for(double v:result.tangent)if(!std::isfinite(v))throw std::runtime_error("Nonfinite Hex8 fluid tangent");
    return result;
}
} // namespace eonsim
