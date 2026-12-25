#include "eonsim/solid_integrand.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/action_lanes.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
namespace eonsim {
WallSupportBalance WallSupportFace::evaluate(const Tet4Vector::State<double>& reference_displacement,
    const Tet4Vector::State<double>& velocity,double displacement_dt,SolidElement* assembly,bool compute_tangent) const
{
    // The identity projector has no cross-component coupling. Keep the
    // original normal-only contraction order for existing cases.
    if(!normal_only) {
        WallSupportBalance balance;
        for(int a=0;a<Tri3Topology::nodes;++a) for(int b=0;b<Tri3Topology::nodes;++b) {
            const double mass=geometry.area*Tri3Topology::mass_weight(a,b);
            for(int i=0;i<Space3::dimension;++i) {
                const int row=Tet4Vector::dof(nodes[a],i),col=Tet4Vector::dof(nodes[b],i);
                const double da=reference_displacement[row]+displacement_dt*velocity[row];
                const double db=reference_displacement[col]+displacement_dt*velocity[col];
                const double force=mass*(stiffness*db+damping*velocity[col]);
                balance.spring_energy+=.5*stiffness*mass*da*db;
                balance.dissipation+=damping*mass*velocity[row]*velocity[col];
                balance.power_on_wall-=velocity[row]*force;
                if(!assembly) continue;
                assembly->residual[row]+=force;
                if(compute_tangent) assembly->tangent[Tet4Vector::matrix(row,col)]
                    +=mass*(stiffness*displacement_dt+damping);
            }
        }
        return balance;
    }
    Tri3Topology::Nodal<double> d{},v{};
    for(int a=0;a<Tri3Topology::nodes;++a) {
        for(int i=0;i<Space3::dimension;++i) {
            const int row=Tet4Vector::dof(nodes[a],i);
            d[a]+=geometry.normal[i]*reference_displacement[row];
            v[a]+=geometry.normal[i]*velocity[row];
        }
        d[a]+=displacement_dt*v[a];
    }
    WallSupportBalance balance;
    const double derivative=stiffness*displacement_dt+damping;
    for(int a=0;a<Tri3Topology::nodes;++a) for(int b=0;b<Tri3Topology::nodes;++b) {
        const double mass=geometry.area*Tri3Topology::mass_weight(a,b);
        const double force=mass*(stiffness*d[b]+damping*v[b]);
        balance.spring_energy+=.5*stiffness*mass*d[a]*d[b];
        balance.dissipation+=damping*mass*v[a]*v[b];
        balance.power_on_wall-=v[a]*force;
        if(!assembly) continue;
        for(int i=0;i<Space3::dimension;++i) {
            const int row=Tet4Vector::dof(nodes[a],i);
            assembly->residual[row]+=geometry.normal[i]*force;
            if(compute_tangent) for(int j=0;j<Space3::dimension;++j)
                assembly->tangent[Tet4Vector::matrix(row,Tet4Vector::dof(nodes[b],j))]
                    +=mass*derivative*geometry.normal[i]*geometry.normal[j];
        }
    }
    return balance;
}
Tet4Vector::State<double> WallSupportFace::action(const Tet4Vector::State<double>& direction,
    double displacement_dt) const
{
    if(!(geometry.area>0)||!std::isfinite(geometry.area))
        throw std::runtime_error("Invalid wall support reference area");
    Tet4Vector::State<double> result{};
    const double derivative=stiffness*displacement_dt+damping;
    if(normal_only) {
        Tri3Topology::Nodal<double> normal_direction{};
        for(int a=0;a<Tri3Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i)
            normal_direction[a]+=geometry.normal[i]*direction[Tet4Vector::dof(nodes[a],i)];
        for(int a=0;a<Tri3Topology::nodes;++a) {
            double force=0;
            for(int b=0;b<Tri3Topology::nodes;++b)
                force+=geometry.area*Tri3Topology::mass_weight(a,b)*derivative*normal_direction[b];
            for(int i=0;i<Space3::dimension;++i)
                result[Tet4Vector::dof(nodes[a],i)]+=geometry.normal[i]*force;
        }
    } else {
        for(int a=0;a<Tri3Topology::nodes;++a) for(int b=0;b<Tri3Topology::nodes;++b) {
            const double weight=geometry.area*Tri3Topology::mass_weight(a,b)*derivative;
            for(int i=0;i<Space3::dimension;++i)
                result[Tet4Vector::dof(nodes[a],i)]+=weight*direction[Tet4Vector::dof(nodes[b],i)];
        }
    }
    for(double value:result) if(!std::isfinite(value))
        throw std::runtime_error("Nonfinite wall support tangent action");
    return result;
}
Tet4Vector::State<double> solid_element_action(const Tet4Geometry& g,const SolidParameters& p,
    const Tet4Vector::State<double>& x,const Tet4Vector::State<double>& direction,
    const Tet4Vector::State<double>& dn)
{
    if(is_split_nhk(p.law)) return solid_element_action(solid_prepare_action(g,p,x,dn),direction);
    if(!(p.young>0 && p.poisson>-1 && p.poisson<.5 && p.density>0 && p.dt>=0&&p.displacement_dt>=0) ||
        !std::isfinite(p.young+p.poisson+p.density+p.dt+p.displacement_dt)) throw std::runtime_error("Invalid solid material/time parameters");
    if(!(g.volume>0)||!std::isfinite(g.volume)) throw std::runtime_error("Invalid solid reference volume");
    const double mu=p.young/(2*(1+p.poisson));
    const double lambda=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    const double chain=p.dt>0?(p.displacement_dt>0?p.displacement_dt:p.dt):1;
    Space3::Tensor<double> change{};
    for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i)
        for(int J=0;J<Space3::dimension;++J)
            change[Space3::index(i,J)]+=chain*direction[Tet4Vector::dof(a,i)]*g.gradients[a][J];
    Space3::Tensor<double> stress_change{};
    if(is_passive_solid(p.law)) {
        Space3::Tensor<double> grad{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            grad[3*i+j]+=(p.dt>0?dn[3*a+i]+chain*x[3*a+i]:x[3*a+i])*g.gradients[a][j];
        stress_change=passive_solid_action(grad,change,p.young,p.poisson,p.law,p.material());
    } else if(p.law==SolidLaw::neo_hookean) {
        Space3::Tensor<double> F{};
        for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i)
            for(int J=0;J<Space3::dimension;++J)
                F[Space3::index(i,J)]+=(p.dt>0?dn[Tet4Vector::dof(a,i)]+chain*x[Tet4Vector::dof(a,i)]:x[Tet4Vector::dof(a,i)])*g.gradients[a][J];
        for(int i=0;i<Space3::dimension;++i) F[Space3::index(i,i)]+=1;
        for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
        const double jacobian=F[Space3::index(0,0)]*(F[Space3::index(1,1)]*F[Space3::index(2,2)]-F[Space3::index(1,2)]*F[Space3::index(2,1)])
            -F[Space3::index(0,1)]*(F[Space3::index(1,0)]*F[Space3::index(2,2)]-F[Space3::index(1,2)]*F[Space3::index(2,0)])
            +F[Space3::index(0,2)]*(F[Space3::index(1,0)]*F[Space3::index(2,1)]-F[Space3::index(1,1)]*F[Space3::index(2,0)]);
        if(!(jacobian>0)||!std::isfinite(jacobian)) throw StepRejected("Nonpositive solid deformation Jacobian");
        Space3::Tensor<double> inverse_transpose{};
        for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J)
            inverse_transpose[Space3::index(i,J)]=(F[Space3::index((i+1)%Space3::dimension,(J+1)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+2)%Space3::dimension)]
                -F[Space3::index((i+1)%Space3::dimension,(J+2)%Space3::dimension)]*F[Space3::index((i+2)%Space3::dimension,(J+1)%Space3::dimension)])/jacobian;
        double log_change=0;
        for(std::size_t i=0;i<change.size();++i) log_change+=inverse_transpose[i]*change[i];
        // d(F^-T)=-F^-T dF^T F^-T. Contract the direction before forming
        // nodal forces, avoiding both the 9x9 and 12x12 dense tangents.
        Space3::Tensor<double> inverse_change{};
        for(int i=0;i<Space3::dimension;++i) for(int k=0;k<Space3::dimension;++k)
            for(int L=0;L<Space3::dimension;++L)
                inverse_change[Space3::index(i,k)]+=inverse_transpose[Space3::index(i,L)]*change[Space3::index(k,L)];
        const double coefficient=lambda*std::log(jacobian)-mu;
        for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J) {
            const auto slot=Space3::index(i,J);
            double product=0;
            for(int k=0;k<Space3::dimension;++k) product+=inverse_change[Space3::index(i,k)]*inverse_transpose[Space3::index(k,J)];
            stress_change[slot]=mu*change[slot]+lambda*log_change*inverse_transpose[slot]-coefficient*product;
        }
    } else {
        if(p.law!=SolidLaw::linear) throw std::invalid_argument("Unknown solid material");
        double trace=0;
        for(int i=0;i<Space3::dimension;++i) trace+=change[Space3::index(i,i)];
        for(int i=0;i<Space3::dimension;++i) for(int J=0;J<Space3::dimension;++J)
            stress_change[Space3::index(i,J)]=mu*(change[Space3::index(i,J)]+change[Space3::index(J,i)])+(i==J?lambda*trace:0);
    }
    Tet4Vector::State<double> result{};
    for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i) {
        const auto row=Tet4Vector::dof(a,i);
        for(int J=0;J<Space3::dimension;++J) result[row]+=g.volume*stress_change[Space3::index(i,J)]*g.gradients[a][J];
        if(p.dt>0) for(int b=0;b<Tet4Topology::nodes;++b)
            result[row]+=p.density*g.volume*Tet4Topology::mass_weight(a,b)*direction[Tet4Vector::dof(b,i)]/p.dt;
        if(!std::isfinite(result[row])) throw std::runtime_error("Nonfinite solid tangent action");
    }
    return result;
}
namespace {
template<class S>
Tet4Vector::State<S> cached_solid_action(const std::array<S,27>& c,const Tet4Vector::State<S>& direction,
    const Space3::Tensor<S>* weighted_deformation) {
    Space3::Tensor<S> change{},left{},stress{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        change[3*i+j]+=c[15]*direction[Tet4Vector::dof(a,i)]*c[1+3*a+j];
    S log_change{};
    for(int i=0;i<9;++i) log_change+=c[17+i]*change[i];
    for(int i=0;i<3;++i) for(int k=0;k<3;++k) for(int j=0;j<3;++j)
        left[3*i+k]+=c[17+3*i+j]*change[3*k+j];
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        S product{};
        for(int k=0;k<3;++k) product+=left[3*i+k]*c[17+3*k+j];
        stress[3*i+j]=c[13]*change[3*i+j]+c[14]*log_change*c[17+3*i+j]-c[26]*product;
    }
    if(weighted_deformation) {
        S contraction{};
        for(int j=0;j<9;++j) contraction+=(*weighted_deformation)[j]*change[j];
        for(int j=0;j<9;++j) stress[j]+=(*weighted_deformation)[j]*log_change+c[17+j]*contraction;
    }
    Tet4Vector::State<S> out{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
        const int row=Tet4Vector::dof(a,i);
        for(int j=0;j<3;++j) out[row]+=c[0]*stress[3*i+j]*c[1+3*a+j];
        for(int b=0;b<4;++b) out[row]+=c[0]*c[16]*Tet4Topology::mass_weight(a,b)*direction[Tet4Vector::dof(b,i)];
    }
    return out;
}
void validate_cached_solid_action(const Tet4Vector::State<double>& values) {
    for(double value:values) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite cached solid tangent action");
}
}

SolidElementLinearization solid_prepare_action(const Tet4Geometry& g,const SolidParameters& p,
    const Tet4Vector::State<double>& x,const Tet4Vector::State<double>& dn,
    const std::shared_ptr<const SolidCoefficients>& snapshot) {
    if(snapshot && snapshot.get()!=p.coefficients)
        throw std::invalid_argument("Solid snapshot differs from trial material");
    if(!(p.young>0&&p.poisson>-1&&p.poisson<.5&&p.density>0&&p.dt>=0&&p.displacement_dt>=0)||
        !std::isfinite(p.young+p.poisson+p.density+p.dt+p.displacement_dt)) throw std::runtime_error("Invalid solid material/time parameters");
    if(!(g.volume>0)||!std::isfinite(g.volume)) throw std::runtime_error("Invalid solid reference volume");
    SolidElementLinearization out;
    out.law=p.law;
    auto& c=out.coefficients;
    c[0]=g.volume; c[13]=p.young/(2*(1+p.poisson)); c[14]=p.young*p.poisson/((1+p.poisson)*(1-2*p.poisson));
    c[15]=p.dt>0?(p.displacement_dt>0?p.displacement_dt:p.dt):1.;
    c[16]=p.dt>0?p.density/p.dt:0.; c[26]=-c[13];
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) c[1+3*a+i]=g.gradients[a][i];
    for(int i=0;i<3;++i) c[17+3*i+i]=1.;
    if(p.law!=SolidLaw::linear) {
        Space3::Tensor<double> F{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            F[3*i+j]+=(p.dt>0?dn[Tet4Vector::dof(a,i)]+c[15]*x[Tet4Vector::dof(a,i)]:x[Tet4Vector::dof(a,i)])*g.gradients[a][j];
        if(is_passive_solid(p.law)) {
            // Check the frozen trial now, including a zero-direction call.
            (void)passive_solid_from_gradient(F,p.young,p.poisson,p.law,p.material(),false);
            std::copy(F.begin(),F.end(),c.begin()+17);
            c[13]=p.young; c[14]=p.poisson;
            if(uses_solid_coefficients(p.law))
                out.material=snapshot?snapshot:std::make_shared<const SolidCoefficients>(p.material());
        } else if(is_split_nhk(p.law)) {
            const auto material=split_nhk_tangent_factors(F,p.young,p.poisson,p.law);
            std::copy(material.inverse_transpose.begin(),material.inverse_transpose.end(),c.begin()+17);
            c[13]=material.shear; c[14]=material.volume_tangent; c[26]=material.inverse_weight;
            out.weighted_deformation=material.weighted_deformation;
        } else {
            if(p.law!=SolidLaw::neo_hookean) throw std::invalid_argument("Unknown solid material");
            for(int i=0;i<3;++i) F[3*i+i]+=1.;
            for(double value:F) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite deformation gradient");
            const double determinant=F[0]*(F[4]*F[8]-F[5]*F[7])-F[1]*(F[3]*F[8]-F[5]*F[6])+F[2]*(F[3]*F[7]-F[4]*F[6]);
            if(!(determinant>0)||!std::isfinite(determinant)) throw StepRejected("Nonpositive solid deformation Jacobian");
            for(int i=0;i<3;++i) for(int j=0;j<3;++j)
                c[17+3*i+j]=(F[3*((i+1)%3)+(j+1)%3]*F[3*((i+2)%3)+(j+2)%3]-
                    F[3*((i+1)%3)+(j+2)%3]*F[3*((i+2)%3)+(j+1)%3])/determinant;
            c[26]=c[14]*std::log(determinant)-c[13];
        }
    }
    for(double value:c) if(!std::isfinite(value)) throw std::runtime_error("Nonfinite solid partial assembly coefficient");
    return out;
}

Tet4Vector::State<double> solid_element_action(const SolidElementLinearization& cache,const Tet4Vector::State<double>& direction) {
    if(is_passive_solid(cache.law)) {
        const auto& c=cache.coefficients;
        Space3::Tensor<double> grad{},change{};
        std::copy_n(c.begin()+17,9,grad.begin());
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
            change[3*i+j]+=c[15]*direction[3*a+i]*c[1+3*a+j];
        static const SolidCoefficients empty{};
        const auto stress=passive_solid_action(grad,change,c[13],c[14],cache.law,cache.material?*cache.material:empty);
        Tet4Vector::State<double> out{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
            for(int j=0;j<3;++j) out[3*a+i]+=c[0]*stress[3*i+j]*c[1+3*a+j];
            for(int b=0;b<4;++b) out[3*a+i]+=c[0]*c[16]*Tet4Topology::mass_weight(a,b)*direction[3*b+i];
        }
        validate_cached_solid_action(out);
        return out;
    }
    const auto out=cached_solid_action(cache.coefficients,direction,is_split_nhk(cache.law)?&cache.weighted_deformation:nullptr);
    validate_cached_solid_action(out);
    return out;
}
bool solid_element_action_batch(const SolidElementLinearization* const* data,const Tet4Vector::State<double>* directions,
    Tet4Vector::State<double>* result,std::size_t count) {
    if(count==0||count>ActionLanes::width) throw std::runtime_error("Invalid solid action batch size");
    // A batch containing a general constitutive response cannot use the
    // specialized Neo-Hookean factors. Preserve each lane's material.
    for(std::size_t lane=0;lane<count;++lane) if(is_passive_solid(data[lane]->law)) {
        for(std::size_t i=0;i<count;++i) result[i]=solid_element_action(*data[i],directions[i]);
        return false;
    }
    std::array<ActionLanes,27> coefficients;
    Tet4Vector::State<ActionLanes> direction;
    for(std::size_t lane=0;lane<ActionLanes::width;++lane) {
        const auto source=lane<count?lane:0;
        for(std::size_t i=0;i<coefficients.size();++i) coefficients[i].values[lane]=data[source]->coefficients[i];
        for(std::size_t i=0;i<direction.size();++i) direction[i].values[lane]=lane<count?directions[lane][i]:0.;
    }
    Space3::Tensor<ActionLanes> weighted_deformation{};
    bool any_split=false;
    for(std::size_t lane=0;lane<count;++lane) if(is_split_nhk(data[lane]->law)) {
        any_split=true;
        for(std::size_t j=0;j<weighted_deformation.size();++j)
            weighted_deformation[j].values[lane]=data[lane]->weighted_deformation[j];
    }
    const auto out=cached_solid_action(coefficients,direction,any_split?&weighted_deformation:nullptr);
    for(std::size_t lane=0;lane<count;++lane) {
        for(std::size_t i=0;i<out.size();++i) result[lane][i]=out[i].values[lane];
        validate_cached_solid_action(result[lane]);
    }
    return true;
}

namespace {
Tet4Topology::Nodal<Point> project_gradients(const Space3::Tensor<double>& matrix,const Tet4Geometry& g)
{
    Tet4Topology::Nodal<Point> result{};
    for(int a=0;a<Tet4Topology::nodes;++a) for(int i=0;i<Space3::dimension;++i)
        for(int J=0;J<Space3::dimension;++J)
            result[a][i]+=matrix[Space3::index(i,J)]*g.gradients[a][J];
    return result;
}

// Contract the Hessian with the shape gradients before expanding nodal blocks.
// u_a = F^-T grad(N_a), v_a = c F grad(N_a). Linear elasticity uses u_a =
// grad(N_a), d = lambda and w = -mu. Only this local Hessian and mass are symmetric.
template<bool cross>
void assemble_solid_tangent(SolidElement& e,const Tet4Geometry& g,double chain,
    double shear,double d,double w,const Tet4Topology::Nodal<Point>& u,const Tet4Topology::Nodal<Point>& v)
{
    const double weight=chain*g.volume;
    for(int a=0;a<Tet4Topology::nodes;++a) for(int b=a;b<Tet4Topology::nodes;++b) {
        double dot=0;
        for(int J=0;J<Space3::dimension;++J) dot+=g.gradients[a][J]*g.gradients[b][J];
        const double diagonal=shear*dot;
        for(int i=0;i<Space3::dimension;++i) for(int k=(a==b?i:0);k<Space3::dimension;++k) {
            double stiffness=d*u[a][i]*u[b][k]-w*u[b][i]*u[a][k]+(i==k?diagonal:0);
            if constexpr(cross) stiffness+=v[a][i]*u[b][k]+u[a][i]*v[b][k];
            const double entry=weight*stiffness;
            const auto row=Tet4Vector::dof(a,i),column=Tet4Vector::dof(b,k);
            e.tangent[Tet4Vector::matrix(row,column)]=entry;
            e.tangent[Tet4Vector::matrix(column,row)]=entry;
        }
    }
}
}

SolidPiola solid_detail::affine_material_tangent(SolidElement& e,const Tet4Geometry& g,
    const SolidParameters& p,const Space3::Tensor<double>& grad,double chain,double lambda,double mu)
{
    if(p.law==SolidLaw::linear) {
        assemble_solid_tangent<false>(e,g,chain,mu,lambda,-mu,g.gradients,{});
        return solid_response<false>(grad,p,lambda,mu);
    }
    M94TangentFactors f;
    const auto material=neo_hookean_piola(grad,p.young,p.poisson,p.law,&f);
    const auto u=project_gradients(f.inverse_transpose,g);
    if(is_split_nhk(p.law))
        assemble_solid_tangent<true>(e,g,chain,f.shear,f.volume_tangent,f.inverse_weight,u,
            project_gradients(f.weighted_deformation,g));
    else assemble_solid_tangent<false>(e,g,chain,f.shear,f.volume_tangent,f.inverse_weight,u,{});
    return material;
}

SolidElement solid_element(const Tet4Geometry& g,const SolidParameters& p,
    const Tet4Vector::State<double>& x,const Tet4Vector::State<double>& dn,const Tet4Vector::State<double>& vn,bool compute_tangent)
{
    return solid_detail::integrate<Tet4Topology>(g,p,x,dn,vn,compute_tangent);
}

Tet4Vector::State<double> solid_young_derivative(const Tet4Geometry& g,double nu,
    SolidLaw law,const SolidCoefficients& p,const Tet4Vector::State<double>& displacement)
{
    if(!uses_solid_coefficients(law))
        return solid_element(g,{1.,nu,1.,0.,law},displacement,{},{},false).residual;
    Space3::Tensor<double> h{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        h[3*i+j]+=displacement[3*a+i]*g.gradients[a][j];
    const auto stress=passive_young_piola(h,nu,law,p);
    Tet4Vector::State<double> result{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) for(int j=0;j<3;++j)
        result[3*a+i]+=g.volume*stress[3*i+j]*g.gradients[a][j];
    return result;
}
} // namespace eonsim
