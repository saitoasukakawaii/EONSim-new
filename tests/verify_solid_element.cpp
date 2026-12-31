/** @file @brief Solid tangents/direct actions, time-map derivatives and wall supports. */
#include "eonsim/solid_element.hpp"
#include "eonsim/action_lanes.hpp"
#include "eonsim/solid_integrand.hpp"
#include "eonsim/time_integration.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
using namespace eonsim;
using State=Tet4Vector::State<double>;
const Tet4Topology::Nodal<Point> coordinates={Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}};
State multiply(const SolidElement& element,const State& direction) {
    State result{};
    for(int i=0;i<Tet4Vector::dofs;++i) for(int j=0;j<Tet4Vector::dofs;++j)
        result[i]+=element.tangent[Tet4Vector::matrix(i,j)]*direction[j];
    return result;
}
double difference(const State& actual,const State& reference) {
    double error=0,norm=0;
    for(std::size_t i=0;i<actual.size();++i) {
        if(!std::isfinite(actual[i])||!std::isfinite(reference[i]))
            throw std::runtime_error("Nonfinite solid action oracle");
        error+=(actual[i]-reference[i])*(actual[i]-reference[i]);norm+=reference[i]*reference[i];
    }
    return std::sqrt(error/std::max(1.,norm));
}
void verify_translation() {
    const auto g=tet4_geometry({Point{0,0,0}, Point{1e-7,0,0}, Point{1.4e-8,3.1e-8,0},
                                Point{3.63e-8,1.83e-8,2.59e-8}});
    State shift{};
    for(int a=0;a<4;++a) for(int i=0;i<3;++i) shift[3*a+i]=.1*(3-i);
    for(auto law:{SolidLaw::linear,SolidLaw::stvk,SolidLaw::neo_hookean,SolidLaw::nhk_m94}) {
        SolidParameters p{2.e11,.3,1000.,0.,law};
        const auto e=solid_element(g,p,shift,{},{});
        const auto field=solid_detail::cell_response<Tet4Topology>(g,p,shift);
        const auto cache=solid_prepare_action(g,p,shift,{});
        if(e.strain_energy!=0. || e.residual!=State{} || field.stress!=Space3::Tensor<double>{} ||
           solid_element_action(g,p,shift,shift,{})!=State{} || solid_element_action(cache,shift)!=State{})
            throw std::runtime_error("Tet4 rigid translation produced stress or stiffness action");
        // A uniform velocity increment still carries its full consistent mass.
        p.dt=.01;
        const auto action=solid_element_action(g,p,shift,shift,{});
        for(int i=0;i<12;++i)
            if(!(std::abs(action[i]/(p.density*g.volume*shift[i]/(4*p.dt))-1.)<1.e-13))
                throw std::runtime_error("Tet4 translation changed the mass action");
    }
}

// Retain the dense material contraction as an independent assembly oracle.
// Exercise both compensated and large-gradient paths with a nontrivial dt map.
void verify_factored_tangent() {
    const auto g=tet4_geometry(coordinates);
    int entries=0;
    double worst=0.;
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad})
    for(double dt:{0.,.043}) for(double nu:{-.1,.28,.4999}) for(double scale:{1e-17,.08,.72}) {
        const SolidParameters p{120,nu,1.3,dt,law,.019};
        const double chain=dt>0?p.displacement_dt:1.;
        State x{},dn{},vn{};
        Space3::Tensor<double> h{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
            const auto row=Tet4Vector::dof(a,i);
            const double target=scale*(coordinates[a][i]+.3*coordinates[a][(i+1)%3]);
            dn[row]=dt>0?.45*target:0.;
            vn[row]=.03*std::sin(row+.7);
            x[row]=(target-dn[row])/chain;
            for(int j=0;j<3;++j) h[3*i+j]+=(dn[row]+chain*x[row])*g.gradients[a][j];
        }
        const auto e=solid_element(g,p,x,dn,vn,true);
        const auto r=solid_element(g,p,x,dn,vn,false);
        if(e.residual!=r.residual || e.kinetic_energy!=r.kinetic_energy || e.strain_energy!=r.strain_energy ||
           r.tangent!=Tet4Vector::Matrix<double>{}) throw std::runtime_error("Residual-only solid mismatch");
        HyperelasticResponse m;
        const double mu=p.young/(2*(1+nu)),lambda=2*mu*nu/(1-2*nu);
        if(law==SolidLaw::linear) {
            for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k) for(int l=0;l<3;++l)
                m.tangent[Space3::derivative(i,j,k,l)]=lambda*(i==j && k==l)
                    +mu*((i==k && j==l)+(i==l && j==k));
        } else {
            if(is_split_nhk(law)) m=split_nhk_from_displacement_gradient(h,p.young,nu,law);
            else m=neo_hookean_from_displacement_gradient(h,p.young,nu);
            if(e.strain_energy!=g.volume*m.energy) throw std::runtime_error("Solid energy changed");
        }
        for(int a=0;a<4;++a) for(int b=0;b<4;++b) for(int i=0;i<3;++i) for(int k=0;k<3;++k) {
            double stiffness=0.,sum_abs=0.;
            for(int j=0;j<3;++j) for(int l=0;l<3;++l) {
                const double term=g.gradients[a][j]*m.tangent[Space3::derivative(i,j,k,l)]*g.gradients[b][l];
                stiffness+=term;
                sum_abs+=std::abs(term);
            }
            const double mass=dt>0 && i==k?p.density*g.volume*(a==b?2.:1.)/20./dt:0.;
            const double expected=chain*g.volume*stiffness+mass;
            const auto row=3*a+i,col=3*b+k;
            const double actual=e.tangent[12*row+col];
            const double error=std::abs(actual-expected)/(1.+chain*g.volume*sum_abs+mass);
            if(!(error<=64*std::numeric_limits<double>::epsilon()) || actual!=e.tangent[12*col+row])
                throw std::runtime_error("Factored tangent differs from dense contraction or loses symmetry");
            worst=std::max(worst,error);
            ++entries;
        }
    }
    std::cout<<"dense_entries="<<entries<<" max_scaled_error="<<worst<<'\n';
}
struct ActionAudit { int cases=0; double tangent_error=0,fd_error=0; };
void check_action(const Tet4Geometry& geometry,const SolidParameters& parameters,const State& state,
    const State& direction,const State& dn,const State& vn,ActionAudit& audit) {
    const auto action=solid_element_action(geometry,parameters,state,direction,dn);
    const auto reference=multiply(solid_element(geometry,parameters,state,dn,vn,true),direction);
    const double direct_error=difference(action,reference);
    const auto cache=solid_prepare_action(geometry,parameters,state,dn);
    const auto cached=solid_element_action(cache,direction);
    if(difference(cached,reference)>2e-12) throw std::runtime_error("Cached solid action disagrees with independent tangent");
    auto plus=state,minus=state;
    constexpr double eps=1e-6;
    for(std::size_t i=0;i<state.size();++i) { plus[i]+=eps*direction[i];minus[i]-=eps*direction[i]; }
    const auto rp=solid_element(geometry,parameters,plus,dn,vn,false);
    const auto rm=solid_element(geometry,parameters,minus,dn,vn,false);
    State fd{};
    for(std::size_t i=0;i<state.size();++i) fd[i]=(rp.residual[i]-rm.residual[i])/(2*eps);
    const double fd_error=difference(action,fd);
    if(direct_error>2e-12||fd_error>2e-8) throw std::runtime_error("Direct solid action disagrees with independent tangent/residual");
    const auto zero=solid_element_action(geometry,parameters,state,{},dn);
    for(double value:zero) if(value!=0.) throw std::runtime_error("Zero solid direction produced a nonzero action");
    ++audit.cases;audit.tangent_error=std::max(audit.tangent_error,direct_error);audit.fd_error=std::max(audit.fd_error,fd_error);
}
void verify_direct_actions() {
    const auto geometry=tet4_geometry(coordinates);
    State state{},dn{},vn{},direction{};
    for(int i=0;i<12;++i) {
        state[i]=.03*std::sin(i+1);dn[i]=.02*std::cos(i+1);vn[i]=.04*std::sin(2*i);
        direction[i]=std::sin(3*i+.7);
    }
    ActionAudit audit;
    // The static map ignores both time-reference displacement and displacement_dt.
    // The last two dynamic maps distinguish inertia from the displacement chain.
    for(auto law:{SolidLaw::linear,SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad})
    for(const auto time:std::array<std::array<double,2>,4>{{{0.,.017},{.03,0.},{.03,.017},{.08,.12}}}) {
        SolidParameters p{120,.28,1.3,time[0],law,time[1]};
        check_action(geometry,p,state,direction,dn,vn,audit);
    }
    const double c=std::cos(.7),s=std::sin(.7);
    const std::array<Space3::Tensor<double>,3> gradients={
        Space3::Tensor<double>{1.,0.,0.,0.,1.,0.,0.,0.,1.},
        Space3::Tensor<double>{c,-s,0.,s,c,0.,0.,0.,1.},
        Space3::Tensor<double>{.70,.17,-.05,.08,1.15,.12,.02,-.06,.85}};
    for(auto law:{SolidLaw::neo_hookean,SolidLaw::nhk_m94,SolidLaw::nhk_st91,SolidLaw::nhk_quad})
    for(const auto& F:gradients) for(const auto time:std::array<std::array<double,2>,2>{{{0.,.2},{.03,.017}}}) {
        const SolidParameters p{240,.32,2.1,time[0],law,time[1]};
        const double chain=p.dt>0?p.displacement_dt:1.;
        State affine{};
        for(int a=0;a<4;++a) for(int i=0;i<3;++i) {
            double displacement=.04*(i+1);
            for(int j=0;j<3;++j) displacement+=(F[3*i+j]-(i==j?1.:0.))*coordinates[a][j];
            affine[3*a+i]=(displacement-(p.dt>0?dn[3*a+i]:0.))/chain;
        }
        check_action(geometry,p,affine,direction,dn,vn,audit);
    }
    const SolidParameters nonlinear{120,.28,1.,0.,SolidLaw::neo_hookean};
    State inverted{};
    for(int a=0;a<4;++a) inverted[3*a]=-2.*coordinates[a][0];
    bool old_rejected=false,new_rejected=false;
    try { (void)solid_element(geometry,nonlinear,inverted,{},{}); }
    catch(const StepRejected&) { old_rejected=true; }
    try { (void)solid_element_action(geometry,nonlinear,inverted,{},{}); }
    catch(const StepRejected&) { new_rejected=true; }
    if(!old_rejected||!new_rejected) throw std::runtime_error("Inverted zero-direction solid action lost recoverable rejection");
    bool cache_rejected=false;
    try { (void)solid_prepare_action(geometry,nonlinear,inverted,{}); } catch(const StepRejected&) {cache_rejected=true;}
    if(!cache_rejected) throw std::runtime_error("Inverted partial assembly solid cache lost recoverable rejection");
    auto nonfinite=state;nonfinite[1]=std::numeric_limits<double>::infinity();
    old_rejected=new_rejected=false;
    try { (void)solid_element(geometry,nonlinear,nonfinite,{},{}); }
    catch(const StepRejected&) { throw std::runtime_error("Nonfinite deformation changed to recoverable failure"); }
    catch(const std::runtime_error&) { old_rejected=true; }
    try { (void)solid_element_action(geometry,nonlinear,nonfinite,{},{}); }
    catch(const StepRejected&) { throw std::runtime_error("Nonfinite action deformation changed to recoverable failure"); }
    catch(const std::runtime_error&) { new_rejected=true; }
    if(!old_rejected||!new_rejected) throw std::runtime_error("Nonfinite zero-direction solid action lost fatal rejection");
    cache_rejected=false;
    try { (void)solid_prepare_action(geometry,nonlinear,nonfinite,{}); }
    catch(const StepRejected&) {throw std::runtime_error("Nonfinite cache deformation changed to recoverable failure");}
    catch(const std::runtime_error&) {cache_rejected=true;}
    if(!cache_rejected) throw std::runtime_error("Nonfinite partial assembly cache lost fatal rejection");
    std::cout<<"solid_direct_action cases="<<audit.cases<<" tangent_error="<<audit.tangent_error
             <<" residual_fd_error="<<audit.fd_error<<" invalid_zero_direction=passed\n";
}
void verify_support_time_maps() {
    // Area 6 gives a unit diagonal and half-unit off-diagonals in the
    // consistent face mass. Only node 1 moves in the normal direction.
    const WallSupportFace face{{0,1,2},{6.,{0,0,1}},12.,2.};
    State direction{};
    direction[5]=1.;
    auto check=[&](double chain,double expected_chain) {
        const auto action=face.action(direction,chain);
        for(int row=0;row<12;++row) {
            const double mass=row==5?1.:(row==2||row==8?.5:0.);
            const double expected=mass*(12.*expected_chain+2.);
            if(!(std::abs(action[row]-expected)<=2e-13))
                throw std::runtime_error("Support displacement chain or damping mismatch");
        }
    };
    constexpr double h=.125;
    const auto startup=time_derivative(TimeScheme::bdf2,h,0.);
    const auto variable=time_derivative(TimeScheme::bdf2,h,2*h);
    // At ratio 1/2 the derivative stencil is (4/3,-3/2,1/6)/h.
    if(startup.order!=1||startup.reference(3.,-5.)!=3.||
       variable.order!=2||variable.reference(3.,-5.)!=4.)
        throw std::runtime_error("BDF2 support history mismatch");
    check(startup.effective_dt,h);
    check(variable.effective_dt,.75*h);
    // rho=1/2: conventional second-order and svFSI wall maps have
    // different inertia and displacement weights at the same stage.
    const AlphaStep wall(h,.5,true);
    const auto svfsi=AlphaStep::svfsi_wall(h,.5);
    if(!(std::abs(wall.effective_dt()-5.*h/9.)<=1e-15&&
         std::abs(svfsi.effective_dt()-8.*h/15.)<=1e-15))
        throw std::runtime_error("Wall inertia time coefficient mismatch");
    check(wall.displacement_dt(),8.*h/15.);
    check(svfsi.displacement_dt(),49.*h/96.);
}

void verify_vector_support() {
    // One tangential and one normal component on a nonconsecutive face.
    // With area 6, the diagonal and off-diagonal weights are 1 and 1/2.
    const WallSupportFace face{{3,0,2},{6.,{0,0,1}},8.,2.,false};
    State d{},v{};
    d[9]=1.; v[9]=2.; v[11]=-1.;
    SolidElement assembled;
    const auto balance=face.evaluate(d,v,.25,&assembled,true);
    const auto action=face.action(v,.25);
    if(balance.spring_energy!=9.25||balance.dissipation!=10.||balance.power_on_wall!=-36.)
        throw std::runtime_error("Vector wall work or energy mismatch");
    for(int row=0;row<12;++row) {
        const double weight=row/3==3?1.:(row/3==1?0.:.5);
        if(assembled.residual[row]!=weight*(row%3==0?16.:row%3==2?-4.:0.)||
           action[row]!=weight*(row%3==0?8.:row%3==2?-4.:0.))
            throw std::runtime_error("Vector wall residual or action mismatch");
        for(int col=0;col<12;++col) {
            const bool active=row/3!=1&&col/3!=1&&row%3==col%3;
            if(assembled.tangent[Tet4Vector::matrix(row,col)]!=(active?(row==col?4.:2.):0.))
                throw std::runtime_error("Vector wall tangent mismatch");
        }
    }
}

void verify_normal_support() {
    using namespace eonsim;
    // Oblique facet and nonconsecutive local nodes exercise the projection and indexing.
    const WallSupportFace face{{3,0,2},{2.4,{1./3,2./3,2./3}},8.,1.7};
    const Point tangent{0,1,-1};
    Tet4Vector::State<double> d{},v{},direction{};
    for(int a=0;a<3;++a) for(int c=0;c<3;++c) {
        const auto i=Tet4Vector::dof(face.nodes[a],c);
        d[i]=(.1+a*.03)*face.geometry.normal[c]+a*tangent[c];
        v[i]=(-.04+a*.01)*face.geometry.normal[c]-.7*tangent[c];
        direction[i]=std::sin(.5+i);
    }
    constexpr double dt=.13;
    SolidElement assembled;
    const auto actual=face.evaluate(d,v,dt,&assembled,true);
    // Independent degree-two three-point quadrature.
    SolidElement expected;
    WallSupportBalance balance;
    for(int q=0;q<3;++q) {
        double displacement=0,velocity=0;
        for(int a=0;a<3;++a) {
            const double shape=q==a?2./3:1./6;
            displacement+=shape*(.1+a*.03+dt*(-.04+a*.01));
            velocity+=shape*(-.04+a*.01);
        }
        const double weight=face.geometry.area/3;
        const double traction=face.stiffness*displacement+face.damping*velocity;
        balance.spring_energy+=weight*.5*face.stiffness*displacement*displacement;
        balance.dissipation+=weight*face.damping*velocity*velocity;
        balance.power_on_wall-=weight*traction*velocity;
        for(int a=0;a<3;++a) for(int c=0;c<3;++c)
            expected.residual[Tet4Vector::dof(face.nodes[a],c)]+=weight*(q==a?2./3:1./6)*traction*face.geometry.normal[c];
    }
    const auto close=[](double x,double y,double tol) {
        if(!std::isfinite(x)||std::abs(x-y)>tol) throw std::runtime_error("Reference-normal wall support mismatch");
    };
    close(actual.spring_energy,balance.spring_energy,2e-15);
    close(actual.dissipation,balance.dissipation,2e-15);
    close(actual.power_on_wall,balance.power_on_wall,2e-15);
    auto plus=v,minus=v;
    constexpr double eps=1e-6;
    for(int i=0;i<12;++i) {plus[i]+=eps*direction[i];minus[i]-=eps*direction[i];}
    SolidElement rp,rm;
    face.evaluate(d,plus,dt,&rp);face.evaluate(d,minus,dt,&rm);
    const auto direct=face.action(direction,dt);
    double virtual_power=0;
    for(int i=0;i<12;++i) {
        close(assembled.residual[i],expected.residual[i],3e-15);
        double jv=0;
        for(int j=0;j<12;++j) jv+=assembled.tangent[Tet4Vector::matrix(i,j)]*direction[j];
        close(jv,(rp.residual[i]-rm.residual[i])/(2*eps),3e-10);
        close(direct[i],jv,3e-14);
        virtual_power-=v[i]*assembled.residual[i];
    }
    close(virtual_power,actual.power_on_wall,3e-15);
    Tet4Vector::State<double> sliding{};
    for(int a:face.nodes) for(int c=0;c<3;++c) sliding[Tet4Vector::dof(a,c)]=tangent[c];
    SolidElement free;
    const auto slip=face.evaluate(sliding,sliding,dt,&free);
    close(slip.spring_energy+slip.dissipation,0,1e-30);
    for(double force:free.residual) close(force,0,1e-15);
    for(double force:face.action(sliding,dt)) close(force,0,1e-15);
}

void verify_support_actions() {
    State dn{},velocity{},direction{};
    for(int i=0;i<12;++i) {dn[i]=.03*std::cos(i+.2);velocity[i]=.07*std::sin(i+.4);direction[i]=std::cos(2*i+.6);}
    double max_error=0,max_fd=0;int cases=0;
    for(const auto coefficients:std::array<std::array<double,2>,4>{{{8.,0.},{0.,1.7},{8.,1.7},{0.,0.}}})
        for(double chain:{0.,.017,.13}) {
            const std::array<WallSupportFace,2> faces={
                WallSupportFace{{3,0,2},{2.4,{1./3,2./3,2./3}},coefficients[0],coefficients[1]},
                WallSupportFace{{2,1,3},{.9,{-.8,.6,0.}},coefficients[0],coefficients[1]}};
            SolidElement full,rp,rm;State action{},plus=velocity,minus=velocity;
            constexpr double eps=1e-6;
            for(int i=0;i<12;++i) {plus[i]+=eps*direction[i];minus[i]-=eps*direction[i];}
            for(const auto& face:faces) {
                face.evaluate(dn,velocity,chain,&full,true);
                face.evaluate(dn,plus,chain,&rp);face.evaluate(dn,minus,chain,&rm);
                const auto contribution=face.action(direction,chain);
                for(int i=0;i<12;++i) action[i]+=contribution[i];
            }
            State fd{};for(int i=0;i<12;++i) fd[i]=(rp.residual[i]-rm.residual[i])/(2*eps);
            const double error=difference(action,multiply(full,direction)),fd_error=difference(action,fd);
            if(error>2e-13||fd_error>2e-9) throw std::runtime_error("Direct multiple-face wall support action mismatch");
            max_error=std::max(max_error,error);max_fd=std::max(max_fd,fd_error);++cases;
        }
    std::cout<<"support_direct_action cases="<<cases<<" tangent_error="<<max_error<<" residual_fd_error="<<max_fd<<'\n';
}

// Opt-in kernel timing: CTest never turns a noisy wall-clock comparison into a
// numerical acceptance gate. The retained full tangent is the old FSI path.
void benchmark_actions() {
    const auto geometry=tet4_geometry(coordinates);
    constexpr std::size_t state_count=32;
    std::array<State,state_count> states{},directions{},history{},old_velocity{};
    for(std::size_t sample=0;sample<state_count;++sample) for(int i=0;i<12;++i) {
        states[sample][i]=.05*std::sin(i+sample*.17);
        directions[sample][i]=std::cos(.4*i+sample*.23);
        history[sample][i]=.03*std::cos(.7*i+sample*.11);
        old_velocity[sample][i]=.04*std::sin(.2*i+sample*.3);
    }
    const WallSupportFace face{{3,0,2},{2.4,{1./3,2./3,2./3}},8.,1.7};
    constexpr int samples=7,calls=20000;
    volatile double sink=0.;
    for(bool nonlinear:{false,true}) for(bool support:{false,true}) {
        const SolidParameters p{120,.28,1.3,.03,nonlinear?SolidLaw::neo_hookean:SolidLaw::linear,.017};
        const auto evaluate=[&](bool direct,std::size_t slot) {
            State result{};
            if(direct) {
                result=solid_element_action(geometry,p,states[slot],directions[slot],history[slot]);
                if(support) {
                    const auto correction=face.action(directions[slot],p.displacement_dt);
                    for(int i=0;i<12;++i) result[i]+=correction[i];
                }
            } else {
                auto element=solid_element(geometry,p,states[slot],history[slot],old_velocity[slot],true);
                if(support) face.evaluate(history[slot],states[slot],p.displacement_dt,&element,true);
                result=multiply(element,directions[slot]);
            }
            double checksum=0;for(int i=0;i<12;++i) checksum+=(i+1)*result[i];
            return checksum;
        };
        for(std::size_t slot=0;slot<state_count;++slot) {sink+=evaluate(false,slot);sink+=evaluate(true,slot);}
        std::vector<double> original,direct,ratios;
        for(int sample=0;sample<samples;++sample) {
            double times[2]{},checksums[2]{};
            // Alternating order avoids assigning all first-use bias to one path.
            for(int pass=0;pass<2;++pass) {
                const int path=(sample+pass)%2;
                const auto start=std::chrono::steady_clock::now();double checksum=0;
                for(int call=0;call<calls;++call) checksum+=evaluate(path!=0,static_cast<std::size_t>(call)%state_count);
                const auto stop=std::chrono::steady_clock::now();sink+=checksum;
                times[path]=std::chrono::duration<double,std::nano>(stop-start).count()/calls;
                checksums[path]=checksum;
            }
            if(!std::isfinite(checksums[0]+checksums[1])||
               std::abs(checksums[0]-checksums[1])>2e-11*std::max(1.,std::abs(checksums[0])))
                throw std::runtime_error("Solid action benchmark checksum mismatch");
            original.push_back(times[0]);direct.push_back(times[1]);ratios.push_back(times[1]/times[0]);
            std::cout<<"solid_action_benchmark_sample model="<<(nonlinear?"neo_hookean":"linear")
                <<" support="<<support<<" sample="<<sample<<" calls="<<calls<<" tangent_ns="<<times[0]
                <<" direct_ns="<<times[1]<<" ratio="<<ratios.back()<<" checksum="<<checksums[1]<<'\n';
        }
        const auto median=[](std::vector<double> data) {std::sort(data.begin(),data.end());return data[data.size()/2];};
        std::cout<<"solid_action_benchmark model="<<(nonlinear?"neo_hookean":"linear")<<" support="<<support
            <<" samples="<<samples<<" calls_per_sample="<<calls<<" tangent_median_ns="<<median(original)
            <<" direct_median_ns="<<median(direct)<<" paired_ratio_median="<<median(ratios)
            <<" paired_ratio_min="<<*std::min_element(ratios.begin(),ratios.end())
            <<" paired_ratio_max="<<*std::max_element(ratios.begin(),ratios.end())<<'\n';
    }
    if(!std::isfinite(sink)) throw std::runtime_error("Nonfinite benchmark checksum");
}
}
int main(int argc,char** argv) {
    using namespace eonsim;
    for(const auto& m : {AlphaStep(.125,.5,true),AlphaStep::svfsi_wall(.125,.5)}) {
        const double h=m.displacement_dt();
        const double d=1.e8, v=0.25, a=-0.5, delta=1.e-9;
        const double ref=m.relative_displacement_reference(d,v+delta,a,d,v,a,v);
        const double expected=m.displacement_reference(0,(v+delta)-v,0)+h*delta;
        const double measured=ref+h*(v+delta);
        if(std::abs(measured-expected)>1.e-16 || !(measured>0))
            throw std::runtime_error("Relative wall stage lost a translated velocity increment");
        if(m.relative_displacement_reference(d,v,a,d,v,a,v)+h*v!=0)
            throw std::runtime_error("Relative wall stage changed a rigid translation");
    }
    const bool benchmark=argc==2&&std::string(argv[1])=="--benchmark-actions";
    if(argc!=1&&!benchmark) throw std::runtime_error("Usage: verify_solid_element [--benchmark-actions]");
    std::cout<<std::setprecision(17);
    verify_support_time_maps();
    verify_normal_support();
    verify_vector_support();
    verify_support_actions();
    verify_translation();
    verify_factored_tangent();
    verify_direct_actions();
    {
        // First eight laws permit a full pack. Later batches exercise scalar fallback.
        constexpr auto width=ActionLanes::width;
        constexpr std::array laws{SolidLaw::linear,SolidLaw::nhk_m94,SolidLaw::neo_hookean,
                                  SolidLaw::nhk_quad,SolidLaw::linear,SolidLaw::neo_hookean,
                                  SolidLaw::nhk_st91,SolidLaw::nhk_quad,SolidLaw::stvk,SolidLaw::linear,
                                  SolidLaw::mooney_rivlin,SolidLaw::guccione,SolidLaw::nhk_m94,SolidLaw::modified_stvk};
        std::array<SolidElementLinearization,laws.size()> caches;
        std::array<State,laws.size()> changes{},oracle{};
        SolidCoefficients m;
        m.c1=25; m.c2=7; m.volume=VolumeLaw::quad;
        m.fiber={.8,.6,0}; m.sheet={-.6,.8,0};
        m.c=200; m.bf=8; m.bs=3; m.bfs=5;
        const auto geometry=tet4_geometry(coordinates);
        for(std::size_t k=0;k<caches.size();++k) {
            SolidParameters p{120.+k*17,.28,1.+.3*k,k%3==0?0.:.013+.001*k,laws[k],.023,
                              uses_solid_coefficients(laws[k])?&m:nullptr};
            State state{},dn{};
            for(int i=0;i<12;++i) {state[i]=.02*std::sin(i+k);dn[i]=.003*std::cos(i-k*.2);changes[k][i]=std::cos(3*i+.3*k);}
            caches[k]=solid_prepare_action(geometry,p,state,dn);
            oracle[k]=multiply(solid_element(geometry,p,state,dn,{},true),changes[k]);
        }
        m={}; // The frozen action must own its coefficients.
        for(std::size_t start=0;start<caches.size();start+=width)
        for(std::size_t count=1;count<=std::min(width,caches.size()-start);++count) {
            std::array<const SolidElementLinearization*,width> pointers{};
            std::array<State,width> output{};
            for(std::size_t k=0;k<count;++k) pointers[k]=&caches[start+k];
            const bool packed=solid_element_action_batch(pointers.data(),changes.data()+start,output.data(),count);
            if(packed!=std::none_of(laws.begin()+start,laws.begin()+start+count,is_passive_solid))
                throw std::runtime_error("Wrong solid batch fallback");
            for(std::size_t k=0;k<count;++k) if(difference(output[k],oracle[start+k])>2e-12)
                throw std::runtime_error("SoA solid lanes/tail disagree with independent full tangents");
        }
        std::cout<<"solid_partial_assembly mixed_cells="<<caches.size()<<" pack_width="<<width<<" simd_tail="<<caches.size()%width
                 <<" reference=full_tangent passed\n";
    }
    const auto g=tet4_geometry({Point{0,0,0},Point{1.1,.1,0},Point{.2,.9,.1},Point{.1,.2,1.2}});
    std::array<double,12> x{},dn{},vn{},direction{};
    for(int i=0;i<12;++i) { x[i]=.03*std::sin(i+1); dn[i]=.02*std::cos(i+1); vn[i]=.04*std::sin(2*i); direction[i]=std::sin(3*i+.7); }
    for(const auto p:{SolidParameters{120,.28,1.3,0},SolidParameters{120,.28,1.3,.03},
                     SolidParameters{120,.28,1.3,.03,SolidLaw::linear,.017},
                     SolidParameters{120,.28,1.3,.03,SolidLaw::neo_hookean,.017}}) {
        const auto e=solid_element(g,p,x,dn,vn);
        const auto residual_only=solid_element(g,p,x,dn,vn,false);
        if(residual_only.residual!=e.residual || residual_only.strain_energy!=e.strain_energy || residual_only.kinetic_energy!=e.kinetic_energy)
            throw std::runtime_error("Residual-only solid response changed");
        for(double value:residual_only.tangent) if(value!=0) throw std::runtime_error("Residual-only solid computed a tangent");
        auto plus=x,minus=x;
        const double eps=1e-6;
        for(int i=0;i<12;++i) { plus[i]+=eps*direction[i]; minus[i]-=eps*direction[i]; }
        const auto rp=solid_element(g,p,plus,dn,vn,false),rm=solid_element(g,p,minus,dn,vn,false);
        double error=0,norm=0;
        for(int i=0;i<12;++i) {
            double jv=0; for(int j=0;j<12;++j) jv+=e.tangent[i*12+j]*direction[j];
            const double fd=(rp.residual[i]-rm.residual[i])/(2*eps);
            error+=(fd-jv)*(fd-jv); norm+=jv*jv;
        }
        const double relative=std::sqrt(error/norm);
        std::cout << "dt=" << p.dt << " displacement_dt=" << p.displacement_dt << " jv_relative_error=" << relative << '\n';
        if(!std::isfinite(relative)||relative>2e-8) throw std::runtime_error("Solid Jacobian mismatch");
    }
    for(int a=0;a<4;++a) for(int c=0;c<3;++c) x[3*a+c]=.1*(c+1);
    const auto rigid=solid_element(g,{120,.28,1,0},x,{},{});
    if(std::abs(rigid.strain_energy)>1e-20) throw std::runtime_error("Rigid translation stores strain energy");
    if(benchmark) benchmark_actions();
}
