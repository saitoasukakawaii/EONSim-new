#include "eonsim/fluid_element.hpp"
#include "eonsim/fluid_residual.hpp"

namespace eonsim {
namespace {
using Matrix=fluid_detail::Matrix<double>;

// Exact P1 derivative of the moments used by fluid_residual. For constant test
// gradients and c = rho*(u-w), the velocity derivative of strong momentum is
// N_b H + (grad(N_b).c) I, H = rho/dt I + rho grad(u). All remaining products
// are at most quadratic. Brackets below denote a volume average.
void affine_tangent(FluidElement& result,const Tet4Geometry& g,const FluidParameters& p,
    const Tet4Flow::State<double>& x,const Tet4Flow::State<double>& old,
    const Tet4Topology::Nodal<Point>& w,double mass)
{
    using Flow=Tet4Flow;
    using Cell=Tet4Topology;
    constexpr double mean=Cell::mean_weight,off=Cell::mass_weight(0,1);
    const auto& G=g.gradients;
    Matrix H{};
    Cell::Nodal<Point> tested_strong{};
    Cell::Nodal<Cell::Nodal<double>> stream{},tested_stream{};
    Cell::Nodal<double> mean_stream{};
    if(p.convection) {
        Matrix grad{};
        Point gradp{},sum{};
        Cell::Nodal<Point> transport{};
        for(int a=0;a<Cell::nodes;++a)for(int i=0;i<3;++i) {
            const int row=Flow::dof(a,i);
            transport[a][i]=p.density*(x[row]-w[a][i]);
            gradp[i]+=x[Flow::dof(a,Flow::pressure)]*G[a][i];
            for(int j=0;j<3;++j)grad[i][j]+=x[row]*G[a][j];
        }
        for(int a=0;a<Cell::nodes;++a) {
            double total=0;
            for(int b=0;b<Cell::nodes;++b) {
                stream[a][b]=volume_dot(G[a],transport[b]);
                total+=stream[a][b];
            }
            mean_stream[a]=mean*total;
            // tested_stream[a][b] = <(grad(N_a).c) N_b>.
            for(int b=0;b<Cell::nodes;++b)tested_stream[a][b]=off*(total+stream[a][b]);
            for(int i=0;i<3;++i) {
                const int row=Flow::dof(a,i);
                tested_strong[a][i]=mass*(x[row]-old[row]);
            }
            fluid_detail::add_convection(tested_strong[a],transport[a],grad);
            for(int i=0;i<3;++i)sum[i]+=tested_strong[a][i];
        }
        // Derivative of the SUPG test uses <N_b R_m>, including grad(p).
        for(int b=0;b<Cell::nodes;++b)for(int i=0;i<3;++i)
            tested_strong[b][i]=p.tau*p.density*(off*(sum[i]+tested_strong[b][i])+mean*gradp[i]);
        for(int i=0;i<3;++i)for(int k=0;k<3;++k)H[i][k]=p.density*grad[i][k];
    }
    for(int i=0;i<3;++i)H[i][i]+=mass;
    for(int a=0;a<Cell::nodes;++a) {
        Point pspg{};
        for(int k=0;k<3;++k)for(int i=0;i<3;++i)pspg[k]+=p.tau*mean*G[a][i]*H[i][k];
        for(int b=0;b<Cell::nodes;++b) {
            const double laplace=volume_dot(G[a],G[b]);
            double product=0;
            for(int c=0;c<Cell::nodes;++c)product+=tested_stream[a][c]*stream[b][c];
            const double diagonal=p.viscosity*laplace+tested_stream[b][a]+p.tau*product;
            const double coeff=Cell::mass_weight(a,b)+p.tau*tested_stream[a][b];
            const int block=Flow::matrix(Flow::dof(a),Flow::dof(b));
            auto* continuity=result.tangent.data()+block+Flow::pressure*Flow::dofs;
            for(int i=0;i<3;++i) {
                auto* row=result.tangent.data()+block+i*Flow::dofs;
                const double shear=p.viscosity*G[b][i]+tested_strong[b][i];
                for(int k=0;k<3;++k)row[k]=g.volume*(coeff*H[i][k]+shear*G[a][k]
                    +p.grad_div_viscosity*G[a][i]*G[b][k]+(i==k?diagonal:0.));
                row[Flow::pressure]=g.volume*(p.tau*mean_stream[a]*G[b][i]-mean*G[a][i]);
                continuity[i]=g.volume*(mean*G[b][i]+pspg[i]+p.tau*G[a][i]*mean_stream[b]);
            }
            continuity[Flow::pressure]=g.volume*p.tau*laplace;
        }
    }
}

// One dense 4-by-4 block per test/trial pair. Holding the mesh and tau fixed,
// d(u-w)/du = I, including in the derivative of the SUPG test function.
template<class T,class QuadraturePoint>
void add_tangent(FluidElementResult<T>& result,const FluidParameters& p,double mass,
    const QuadraturePoint& q,const std::array<Matrix,T::nodes>& visc,
    const Matrix& grad,const Point& transport,const Point& strong)
{
    using Flow=FluidLayout<T>;
    const auto& N=q.value;
    const auto& G=q.gradient;
    std::array<double,T::nodes> streamline{};
    for(int a=0;a<T::nodes;++a)streamline[a]=volume_dot(transport,G[a]);
    for(int b=0;b<T::nodes;++b) {
        const double dtransport=p.convection?p.density*N[b]:0.;
        Matrix dinertia{},dstrong{};
        for(int i=0;i<3;++i)for(int k=0;k<3;++k) {
            dinertia[i][k]=dtransport*grad[i][k]+(i==k?mass*N[b]+streamline[b]:0.);
            dstrong[i][k]=dinertia[i][k]-p.viscosity*visc[b][i][k];
        }
        for(int a=0;a<T::nodes;++a) {
            const double laplace=volume_dot(G[a],G[b]);
            const double supg=p.tau*streamline[a];
            const int block=Flow::matrix(Flow::dof(a),Flow::dof(b));
            auto* continuity=result.tangent.data()+block+Flow::pressure*Flow::dofs;
            for(int i=0;i<3;++i) {
                auto* row=result.tangent.data()+block+i*Flow::dofs;
                for(int k=0;k<3;++k) {
                    const double stress=p.viscosity*(G[a][k]*G[b][i]+(i==k?laplace:0.))
                                       +p.grad_div_viscosity*G[a][i]*G[b][k];
                    row[k]+=q.weight*(N[a]*dinertia[i][k]+stress+supg*dstrong[i][k]
                                     +p.tau*dtransport*strong[i]*G[a][k]);
                }
                row[Flow::pressure]+=q.weight*(supg*G[b][i]-G[a][i]*N[b]);
                double pspg=0;
                for(int k=0;k<3;++k)pspg+=G[a][k]*dstrong[k][i];
                continuity[i]+=q.weight*(N[a]*G[b][i]+p.tau*pspg);
            }
            continuity[Flow::pressure]+=q.weight*p.tau*laplace;
        }
    }
}
} // namespace

namespace fluid_detail {
template<class T,bool Tangent>
auto VolumeKernel<T,Tangent>::evaluate(const VolumeGeometry<T>& geometry,
    const FluidParameters& p,const State& x,const State& previous,
    const std::array<Point,T::nodes>& mesh_velocity) -> Result
{
    using Flow=FluidLayout<T>;
    if constexpr(!T::affine)validate_fluid_coefficients(p,p.tau,p.grad_div_viscosity);
    // The affine residual computes its own time coefficient in fluid_residual.
    [[maybe_unused]] const double mass=p.dt>0?p.density/p.dt:0;
    Result result;
    if constexpr(T::affine) {
        result.residual=fluid_residual(geometry,p,x,previous,mesh_velocity);
        if constexpr(Tangent)affine_tangent(result,geometry,p,x,previous,mesh_velocity,mass);
    } else for_each_volume_point<T>(geometry,[&](const auto& q) {
        const auto& N=q.value;
        const auto& G=q.gradient;
        const auto visc=p.tau>0?viscous_operators<T>(geometry,q):std::array<Matrix<double>,T::nodes>{};
        Matrix<double> grad{};
        Point transport{},inertia{},strong{};
        double pressure=0;
        for(int b=0;b<T::nodes;++b) {
            const double pb=x[Flow::dof(b,Flow::pressure)];
            pressure+=N[b]*pb;
            for(int i=0;i<3;++i) {
                const int col=Flow::dof(b,i);
                // Subtract nodal velocities before interpolation for small time steps.
                inertia[i]+=mass*N[b]*(x[col]-previous[col]);
                if(p.convection)transport[i]+=p.density*N[b]*(x[col]-mesh_velocity[b][i]);
                strong[i]+=G[b][i]*(pb-x[Flow::pressure]);
                for(int j=0;j<3;++j) {
                    grad[i][j]+=G[b][j]*(x[col]-x[i]);
                    strong[i]-=p.viscosity*visc[b][i][j]*(x[Flow::dof(b,j)]-x[j]);
                }
            }
        }
        if(p.convection)fluid_detail::add_convection(inertia,transport,grad);
        const double div=grad[0][0]+grad[1][1]+grad[2][2];
        Matrix<double> supg{};
        for(int i=0;i<3;++i) {
            strong[i]+=inertia[i];
            for(int j=0;j<3;++j)supg[i][j]=strong[i]*transport[j];
        }
        const auto flux=fluid_detail::weak_flux(p,q.weight,grad,pressure,div,supg,strong,p.tau,p.grad_div_viscosity);
        for(int a=0;a<T::nodes;++a) {
            Point tested{};
            for(int i=0;i<3;++i)tested[i]=N[a]*inertia[i];
            fluid_detail::add_test(result.residual.data()+Flow::dof(a),q.weight,tested,N[a]*div,G[a],flux);
        }
        if constexpr(Tangent)add_tangent(result,p,mass,q,visc,grad,transport,strong);
    });
    for(double v:result.residual)if(!std::isfinite(v))throw std::runtime_error("Nonfinite fluid residual");
    if constexpr(Tangent)for(double v:result.tangent)if(!std::isfinite(v))throw std::runtime_error("Nonfinite fluid tangent");
    return result;
}

template struct VolumeKernel<Tet4Topology,false>;
template struct VolumeKernel<Tet4Topology,true>;
template struct VolumeKernel<Pyramid5Topology,false>;
template struct VolumeKernel<Pyramid5Topology,true>;
template struct VolumeKernel<Prism6Topology,false>;
template struct VolumeKernel<Prism6Topology,true>;
template struct VolumeKernel<Hex8Topology,false>;
template struct VolumeKernel<Hex8Topology,true>;
} // namespace fluid_detail

template<class T>
FluidElementResult<T> volume_fluid_element(const VolumeGeometry<T>& geometry,
    const FluidParameters& p,const typename FluidLayout<T>::template State<double>& x,
    const typename FluidLayout<T>::template State<double>& previous,
    const std::array<Point,T::nodes>& mesh_velocity,bool compute_tangent)
{
    if(compute_tangent)return fluid_detail::VolumeKernel<T,true>::evaluate(geometry,p,x,previous,mesh_velocity);
    // Preserve the zero tangent promised by the public, runtime-selected API.
    return {fluid_detail::VolumeKernel<T,false>::evaluate(geometry,p,x,previous,mesh_velocity).residual,{}};
}

template FluidElementResult<Tet4Topology> volume_fluid_element<Tet4Topology>(
    const Tet4Geometry&,const FluidParameters&,const Tet4Flow::State<double>&,
    const Tet4Flow::State<double>&,const std::array<Point,4>&,bool);
template FluidElementResult<Pyramid5Topology> volume_fluid_element<Pyramid5Topology>(
    const VolumeGeometry<Pyramid5Topology>&,const FluidParameters&,const FluidLayout<Pyramid5Topology>::State<double>&,
    const FluidLayout<Pyramid5Topology>::State<double>&,const std::array<Point,5>&,bool);
template FluidElementResult<Prism6Topology> volume_fluid_element<Prism6Topology>(
    const VolumeGeometry<Prism6Topology>&,const FluidParameters&,const FluidLayout<Prism6Topology>::State<double>&,
    const FluidLayout<Prism6Topology>::State<double>&,const std::array<Point,6>&,bool);
template FluidElementResult<Hex8Topology> volume_fluid_element<Hex8Topology>(
    const VolumeGeometry<Hex8Topology>&,const FluidParameters&,const FluidLayout<Hex8Topology>::State<double>&,
    const FluidLayout<Hex8Topology>::State<double>&,const std::array<Point,8>&,bool);

FluidElement fluid_element(const Tet4Geometry& geometry,const FluidParameters& p,const Tet4Flow::State<double>& x,
    const Tet4Flow::State<double>& old,const Tet4Topology::Nodal<Point>& w,bool compute_tangent)
{
    return volume_fluid_element<Tet4Topology>(geometry,p,x,old,w,compute_tangent);
}
} // namespace eonsim
