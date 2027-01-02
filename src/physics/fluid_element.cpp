#include "eonsim/fluid_element.hpp"
#include "eonsim/fluid_residual.hpp"

namespace eonsim {
// Exact P1 derivative of the moments used by fluid_residual. For constant test
// gradients and c = rho*(u-w), the velocity derivative of strong momentum is
// N_b H + (grad(N_b).c) I, H = rho/dt I + rho grad(u). All remaining products
// are at most quadratic. Brackets below denote a volume average.
void fluid_detail::affine_tangent(FluidElement& result,const Tet4Geometry& g,const FluidParameters& p,
    const Tet4Flow::State<double>& x,const Tet4Flow::State<double>& old,
    const Tet4Topology::Nodal<Point>& w,double mass)
{
    using Flow=Tet4Flow;
    using Cell=Tet4Topology;
    constexpr double mean=Cell::mean_weight,off=Cell::mass_weight(0,1);
    const auto& G=g.gradients;
    Matrix<double> H{};
    Cell::Nodal<Point> tested_strong{};
    Cell::Nodal<Cell::Nodal<double>> stream{},tested_stream{};
    Cell::Nodal<double> mean_stream{};
    if(p.convection) {
        const auto [grad,gradp]=affine_gradients(g,x);
        Point sum{};
        Cell::Nodal<Point> transport{};
        for(int a=0;a<Cell::nodes;++a)for(int i=0;i<3;++i) {
            const int row=Flow::dof(a,i);
            transport[a][i]=p.density*(x[row]-w[a][i]);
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
    double mu=p.viscosity,scale=0;
    Cell::Nodal<Point> strain_test{};
    if(p.rheology.model!=ViscosityModel::constant) {
        const auto grad=affine_gradients(g,x).velocity;
        const double gamma=shear_rate(grad);
        const auto law=apparent_viscosity(p.rheology,p.viscosity,gamma);
        mu=law.mu;
        if(gamma>0) {
            scale=law.first/gamma;
            for(int a=0;a<Cell::nodes;++a)for(int i=0;i<3;++i)for(int j=0;j<3;++j)
                strain_test[a][i]+=(grad[i][j]+grad[j][i])*G[a][j];
        }
    }
    for(int i=0;i<3;++i)H[i][i]+=mass;
    for(int a=0;a<Cell::nodes;++a) {
        Point pspg{};
        for(int k=0;k<3;++k)for(int i=0;i<3;++i)pspg[k]+=p.tau*mean*G[a][i]*H[i][k];
        for(int b=0;b<Cell::nodes;++b) {
            const double laplace=volume_dot(G[a],G[b]);
            double product=0;
            for(int c=0;c<Cell::nodes;++c)product+=tested_stream[a][c]*stream[b][c];
            const double diagonal=mu*laplace+tested_stream[b][a]+p.tau*product;
            const double coeff=Cell::mass_weight(a,b)+p.tau*tested_stream[a][b];
            const int block=Flow::matrix(Flow::dof(a),Flow::dof(b));
            auto* continuity=result.tangent.data()+block+Flow::pressure*Flow::dofs;
            for(int i=0;i<3;++i) {
                auto* row=result.tangent.data()+block+i*Flow::dofs;
                const double shear=mu*G[b][i]+tested_strong[b][i];
                for(int k=0;k<3;++k)row[k]=g.volume*(coeff*H[i][k]+shear*G[a][k]
                    +p.grad_div_viscosity*G[a][i]*G[b][k]+(i==k?diagonal:0.));
                if(scale!=0)for(int k=0;k<3;++k)
                    row[k]+=g.volume*scale*strain_test[a][i]*strain_test[b][k];
                row[Flow::pressure]=g.volume*(p.tau*mean_stream[a]*G[b][i]-mean*G[a][i]);
                continuity[i]=g.volume*(mean*G[b][i]+pspg[i]+p.tau*G[a][i]*mean_stream[b]);
            }
            continuity[Flow::pressure]=g.volume*p.tau*laplace;
        }
    }
}

namespace {
using Matrix=fluid_detail::Matrix<double>;

struct FlowPoint {
    double weight;
    const double* value;
    const Point* gradient;
};

// Use one quadrature body for the fixed grid and the streaming fallback.
// In particular, tau=0 must not use the strong viscous derivatives.
template<class T,class Work>
void visit_flow_points(const VolumeGeometry<T>& geometry,const fluid_detail::FixedVolumeRule<T>* fixed,
                       bool stabilized,Work work) {
    static constexpr std::array<Matrix,T::nodes> zero{};
    if(fixed) {
        for(const auto& q:fixed->points)
            work(FlowPoint{q.weight,q.value,q.gradient.data()},stabilized?q.viscous:zero);
    } else {
        for_each_volume_point<T>(geometry,[&](const auto& q) {
            const FlowPoint view{q.weight,q.value.data(),q.gradient.data()};
            if(stabilized)work(view,viscous_operators<T>(geometry,q));
            else work(view,zero);
        });
    }
}

// Store test nodes contiguously for each trial component and test equation.
// SIMD lanes write different entries. Each entry sees the original point order.
template<class T>
struct MappedTangent {
    using Flow=FluidLayout<T>;
    static_assert(Flow::components==4 && Flow::pressure==3);
    using Lane=std::array<double,T::nodes>;
    std::array<std::array<std::array<Lane,T::nodes>,4>,4> blocks{};

    void scatter(FluidElementResult<T>& result) const {
        for(int i=0;i<4;++i)for(int k=0;k<4;++k)
            for(int b=0;b<T::nodes;++b)for(int a=0;a<T::nodes;++a)
                result.tangent[Flow::matrix(Flow::dof(a,i),Flow::dof(b,k))]=blocks[i][k][b][a];
    }
};

template<class T>
void add_tangent(MappedTangent<T>& result,const FluidParameters& p,double mass,
    const FlowPoint& q,const std::array<Matrix,T::nodes>& visc,
    const Matrix& grad,const Point& transport,const Point& strong)
{
    using Lane=typename MappedTangent<T>::Lane;
    const double* N=q.value;
    const Point* G=q.gradient;
    auto& K=result.blocks;
    Lane streamline,supg;
    std::array<Lane,3> g;
    for(int a=0;a<T::nodes;++a) {
        streamline[a]=volume_dot(transport,G[a]);
        supg[a]=p.tau*streamline[a];
        for(int i=0;i<3;++i)g[i][a]=G[a][i];
    }
    for(int b=0;b<T::nodes;++b) {
        const double dtransport=p.convection?p.density*N[b]:0.;
        Matrix dinertia,dstrong;
        for(int i=0;i<3;++i)for(int k=0;k<3;++k) {
            dinertia[i][k]=dtransport*grad[i][k]+(i==k?mass*N[b]+streamline[b]:0.);
            dstrong[i][k]=dinertia[i][k]-p.viscosity*visc[b][i][k];
        }
        Lane laplace;
        for(int a=0;a<T::nodes;++a) {
            laplace[a]=volume_dot(G[a],G[b]);
            K[3][3][b][a]+=q.weight*p.tau*laplace[a];
        }
        for(int i=0;i<3;++i) {
            const double dsupg=p.tau*dtransport*strong[i];
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd
#endif
            for(int a=0;a<T::nodes;++a) {
                for(int k=0;k<3;++k) {
                    const double stress=p.viscosity*(g[k][a]*G[b][i]+(i==k?laplace[a]:0.))
                                       +p.grad_div_viscosity*g[i][a]*G[b][k];
                    K[i][k][b][a]+=q.weight*(N[a]*dinertia[i][k]+stress+supg[a]*dstrong[i][k]
                                             +dsupg*g[k][a]);
                }
                K[i][3][b][a]+=q.weight*(supg[a]*G[b][i]-g[i][a]*N[b]);
                double pspg=0;
                for(int k=0;k<3;++k)pspg+=g[k][a]*dstrong[k][i];
                K[3][i][b][a]+=q.weight*(N[a]*G[b][i]+p.tau*pspg);
            }
        }
    }
}
} // namespace

namespace fluid_detail {
// Reuse the mapped quadrature tables and differentiate the complete point
// residual. The constant-viscosity path retains its analytic SIMD columns.
template<class T,bool Tangent,class Result,class State>
void generalized_point(Result& result,const FluidParameters& p,const State& x,const State& old,
    const std::array<Point,T::nodes>& mesh_velocity,double mass,const FlowPoint& q,
    const std::array<VolumeMatrix,T::nodes>& visc) {
    using Flow=FluidLayout<T>;
    using S=std::conditional_t<Tangent,Dual<Flow::dofs>,double>;
    typename Flow::template State<S> u{};
    for(int c=0;c<Flow::dofs;++c) {
        u[c]=x[c];
        if constexpr(Tangent)u[c].derivative[c]=1;
    }
    Matrix<S> grad{},supg{};
    std::array<Matrix<S>,3> hessian{};
    Vector<S> transport{},inertia{},strong{};
    S pressure{};
    for(int b=0;b<T::nodes;++b) {
        const S pb=u[Flow::dof(b,3)];
        pressure+=q.value[b]*pb;
        // Stored operator V = Hessian(N_b) + I laplacian(N_b).
        const double lap=.25*(visc[b][0][0]+visc[b][1][1]+visc[b][2][2]);
        for(int i=0;i<3;++i) {
            const int c=Flow::dof(b,i);
            inertia[i]+=mass*q.value[b]*(u[c]-old[c]);
            if(p.convection)transport[i]+=p.density*q.value[b]*(u[c]-mesh_velocity[b][i]);
            strong[i]+=q.gradient[b][i]*(pb-u[3]);
            for(int j=0;j<3;++j) {
                grad[i][j]+=q.gradient[b][j]*(u[c]-u[i]);
                if(p.tau>0)for(int k=0;k<3;++k)
                    hessian[i][j][k]+=(visc[b][j][k]-(j==k?lap:0.))*(u[c]-u[i]);
            }
        }
    }
    if(p.convection)add_convection(inertia,transport,grad);
    const S div=grad[0][0]+grad[1][1]+grad[2][2];
    const auto diffusion=p.tau>0?viscous_divergence(p,grad,hessian):Vector<S>{};
    for(int i=0;i<3;++i) {
        strong[i]+=inertia[i]-diffusion[i];
        for(int j=0;j<3;++j)supg[i][j]=strong[i]*transport[j];
    }
    const auto flux=weak_flux(p,S(q.weight),grad,pressure,div,supg,strong,p.tau,p.grad_div_viscosity);
    for(int a=0;a<T::nodes;++a) {
        Vector<S> tested{},gradient{};
        for(int i=0;i<3;++i) {
            tested[i]=q.value[a]*inertia[i];
            gradient[i]=q.gradient[a][i];
        }
        std::array<S,4> row{};
        add_test(row.data(),S(q.weight),tested,q.value[a]*div,gradient,flux);
        for(int i=0;i<4;++i) {
            const int r=Flow::dof(a,i);
            result.residual[r]+=primal(row[i]);
            if constexpr(Tangent)for(int c=0;c<Flow::dofs;++c)
                result.tangent[Flow::matrix(r,c)]+=row[i].derivative[c];
        }
    }
}

template<class T,bool Tangent>
auto VolumeKernel<T,Tangent>::evaluate(const VolumeGeometry<T>& geometry,
    const FluidParameters& p,const State& x,const State& previous,
    const std::array<Point,T::nodes>& mesh_velocity,const FixedVolumeRule<T>* fixed) -> Result
{
    using Flow=FluidLayout<T>;
    if constexpr(!T::affine)validate_fluid_coefficients(p,p.tau,p.grad_div_viscosity);
    // The affine residual computes its own time coefficient in fluid_residual.
    [[maybe_unused]] const double mass=p.dt>0?p.density/p.dt:0;
    Result result;
    [[maybe_unused]] std::conditional_t<Tangent && !T::affine,MappedTangent<T>,std::nullptr_t> tangent{};
    if constexpr(T::affine) {
        result.residual=fluid_residual(geometry,p,x,previous,mesh_velocity);
        if constexpr(Tangent)affine_tangent(result,geometry,p,x,previous,mesh_velocity,mass);
    } else visit_flow_points<T>(geometry,fixed,p.tau>0,[&](const FlowPoint& q,const auto& visc) {
        if(p.rheology.model!=ViscosityModel::constant)
            return generalized_point<T,Tangent>(result,p,x,previous,mesh_velocity,mass,q,visc);
        const auto& N=q.value;
        const auto& G=q.gradient;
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
        if constexpr(Tangent)add_tangent(tangent,p,mass,q,visc,grad,transport,strong);
    });
    if constexpr(Tangent && !T::affine)if(p.rheology.model==ViscosityModel::constant)tangent.scatter(result);
    for(double v:result.residual)if(!std::isfinite(v))throw std::runtime_error("Nonfinite fluid residual");
    if constexpr(Tangent) {
        // Reduce integer flags so all entries can be checked in SIMD lanes.
        int finite=1;
#if EONSIM_ELEMENT_SIMD && defined(_OPENMP)
#pragma omp simd reduction(&:finite)
#endif
        for(int j=0;j<Flow::dofs*Flow::dofs;++j) finite&=std::isfinite(result.tangent[j]);
        if(!finite)throw std::runtime_error("Nonfinite fluid tangent");
    }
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
