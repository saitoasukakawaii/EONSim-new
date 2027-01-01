/** Finite-strain pressure diagnostic on closed unit-cube meshes.
 * Prescribed corner motion plus a volume-compatible follower trace.
 * No equilibrium solve, pressure recovery or pressure pin. */
#include "eonsim/vem3d_element.hpp"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace {
using namespace eonsim::vem3d;
constexpr auto law=eonsim::SolidLaw::nhk_quad;
constexpr auto form=Formulation::sfvem_adaptive;
using Mask=std::array<int,3>;
using Values=std::vector<double>;

// Three successive nonlinear simple shears. The exact determinant is one.
Vec3 prescribed(const Vec3& x) {
    constexpr double a=.3;
    const double X=x[0]+a*x[1]*x[1],Y=x[1]-a*X*X;
    return {X-x[0],Y-x[1],a*Y*Y};
}

struct Link {
    int left,right,center;
    Vec3 normal;
    double weight,q;
};

struct Mesh {
    std::vector<Vec3> x,u;
    std::vector<Mask> fixed;
    std::vector<NormalFace> traces;
    std::vector<Link> links;
    std::vector<std::vector<Face>> cells;
    std::vector<Face> nodes;
    std::map<int,Projection> cache;
    std::vector<int> masks;

    void add_trace(const Face& ring,int d,int left,int right) {
        std::vector<Vec3> X,U;
        Vec3 p{},axis{};
        for(int v:ring) {
            X.push_back(x[v]);
            U.push_back(u[v]);
            for(int i=0;i<3;++i) p[i]+=.25*x[v][i];
        }
        const auto state=NormalKinematics(X,U,0.);
        const auto target=prescribed(p);
        double q=0.;
        Vec3 e{},f{};
        for(int i=0;i<3;++i) {
            q+=state.normal[i]*(target[i]-state.displacement[i]);
            e[i]=X[2][i]-X[0][i]+U[2][i]-U[0][i];
            f[i]=X[3][i]-X[1][i]+U[3][i]-U[1][i];
        }
        // Current area vector is half the cross product of the diagonals.
        // Varying the shared center along n changes each volume by +/- |A| dq/3.
        const double w=std::hypot(e[1]*f[2]-e[2]*f[1],e[2]*f[0]-e[0]*f[2],e[0]*f[1]-e[1]*f[0])/6.;
        axis[d]=1.;
        const int center=static_cast<int>(x.size());
        traces.push_back({center,ring,axis,true});
        links.push_back({left,right,center,state.normal,w,q});
        x.push_back(p);
        u.push_back(NormalKinematics(X,U,q).displacement);
        fixed.push_back({});
    }

    explicit Mesh(int n) {
        const double h=1./n;
        const auto id=[=](int i,int j,int k) {return i+(n+1)*(j+(n+1)*k);};
        for(int k=0;k<=n;++k) for(int j=0;j<=n;++j) for(int i=0;i<=n;++i) {
            x.push_back({i*h,j*h,k*h});
            u.push_back(prescribed(x.back()));
            const int outer=!i||!j||!k||i==n||j==n||k==n;
            fixed.push_back({outer,outer,outer});
        }
        std::map<Face,int> centers;
        const Mask stride{1,n,n*n};
        for(int k=0;k<n;++k) for(int j=0;j<n;++j) for(int i=0;i<n;++i) {
            Face ids;
            for(int a=0;a<8;++a) ids.push_back(id(i+(a&1),j+((a>>1)&1),k+(a>>2)));
            std::vector<Face> faces;
            int mask=0;
            for(int d=0;d<3;++d) for(int s=0;s<=1;++s) {
                // For both incident cells, the ring points along +d.
                const int b=s<<d,e=1<<((d+1)%3),f=1<<((d+2)%3);
                const Face side{b,b+e,b+e+f,b+f};
                const int plane=Mask{i,j,k}[d]+s;
                if(plane==0||plane==n) {
                    faces.push_back(side);
                    continue;
                }
                mask|=1<<(2*d+s);
                Face ring;
                for(int v:side) ring.push_back(ids[v]);
                if(s) {
                    const int cell=static_cast<int>(cells.size());
                    centers.emplace(ring,static_cast<int>(x.size()));
                    add_trace(ring,d,cell,cell+stride[d]);
                }
                const int c=static_cast<int>(ids.size());
                ids.push_back(centers.at(ring));
                for(int a=0;a<4;++a) faces.push_back({side[a],side[(a+1)%4],c});
            }
            // Equal face masks give translated copies with identical local ordering.
            if(!cache.count(mask)) {
                std::vector<Vec3> X;
                for(int v:ids) X.push_back(x[v]);
                cache.emplace(mask,project(X,faces,form,6,true,true,0.));
            }
            masks.push_back(mask);
            for(auto& face:faces) for(auto& v:face) v=ids[v];
            cells.push_back(std::move(faces));
            nodes.push_back(std::move(ids));
        }
    }
};

// Solve min ||dq||_2 subject to D diag(w) dq = V0-V, using CG on the
// mean-free graph Laplacian. This update is exact since corners stay fixed and
// no triangle has two independent centers. Lambda only serves to compute dq.
double equilibrate(Mesh& mesh,Values r) {
    const double total=std::accumulate(r.begin(),r.end(),0.);
    if(!(std::abs(total)<1.e-12)) throw std::runtime_error("Incompatible exterior volume");
    for(double& v:r) v-=total/r.size();
    Values p=r,y(r.size()),lambda(r.size());
    const auto dot=[](const Values& a,const Values& b) {
        return std::inner_product(a.begin(),a.end(),b.begin(),0.);
    };
    const double initial=dot(r,r);
    double rr=initial;
    for(std::size_t it=0;rr>initial*1.e-26;++it) {
        if(it>=2*r.size()) throw std::runtime_error("Trace correction did not converge");
        std::fill(y.begin(),y.end(),0.);
        for(const auto& e:mesh.links) {
            const double flux=e.weight*e.weight*(p[e.left]-p[e.right]);
            y[e.left]+=flux;
            y[e.right]-=flux;
        }
        const double curvature=dot(p,y);
        if(!(curvature>0.)) throw std::runtime_error("Invalid graph Laplacian curvature");
        const double alpha=rr/curvature;
        for(std::size_t i=0;i<r.size();++i) {
            lambda[i]+=alpha*p[i];
            r[i]-=alpha*y[i];
        }
        const double next=dot(r,r);
        for(std::size_t i=0;i<r.size();++i) p[i]=r[i]+next/rr*p[i];
        rr=next;
    }
    double max_q=0.;
    for(auto& e:mesh.links) {
        const double dq=e.weight*(lambda[e.left]-lambda[e.right]);
        for(int d=0;d<3;++d) mesh.u[e.center][d]+=dq*e.normal[d];
        e.q+=dq;
        max_q=std::max(max_q,std::abs(e.q));
    }
    return max_q;
}

struct Error {
    Values residual;
    double rms=0.,peak=0.,projected=0.;
    double min_j=std::numeric_limits<double>::infinity(),min_fan=min_j;
};

Error measure(const Mesh& mesh) {
    Error t;
    for(std::size_t i=0;i<mesh.cells.size();++i) {
        std::vector<Vec3> U;
        for(int a:mesh.nodes[i]) U.push_back(mesh.u[a]);
        const auto& g=mesh.cache.at(mesh.masks[i]);
        const auto state=evaluate_incompressible(g,U,0.,3.,law,false);
        const double r=state.force.back();
        t.residual.push_back(r);
        t.rms+=r*r/g.volume;
        t.peak=std::max(t.peak,std::abs(r)/g.volume);
        t.projected+=g.volume*std::pow(state.jacobian-1.,2);
        t.min_j=std::min(t.min_j,state.min_jacobian);
        t.min_fan=std::min(t.min_fan,state.min_fan_jacobian);
    }
    t.rms=std::sqrt(t.rms);
    t.projected=std::sqrt(t.projected);
    return t;
}

double verify(int n) {
    Mesh mesh(n);
    const auto before=measure(mesh);
    const double max_q=equilibrate(mesh,before.residual);
    const auto after=measure(mesh);
    if(!(before.rms>1.e-5&&max_q>1.e-8&&after.peak<1.e-11&&after.min_j>0.&&after.min_fan>0.))
        throw std::runtime_error("Failed to construct a nontrivial volume-compatible trace");
    std::cout<<n<<" "<<before.rms<<" "<<before.projected<<" "<<max_q<<" "
             <<after.peak<<" "<<after.projected<<" "<<after.min_j<<" "<<after.min_fan;
    if(n<=4) {
        const std::vector<eonsim::SolidLaw> laws(mesh.cells.size(),law);
        for(bool geometric:{true,false}) {
            const auto s=pressure_spectrum(mesh.x,mesh.cells,mesh.fixed,form,6,
                                           mesh.u,laws,mesh.traces,geometric,geometric?0.:-1.);
            std::cout<<" "<<s.constant_modes<<" "<<s.extra_null<<" "<<s.beta;
            if(geometric&&!(s.constant_modes==1&&s.extra_null==0&&s.beta>.1))
                throw std::runtime_error("Invalid geometric pressure spectrum");
        }
    } else std::cout<<" - - - - - -";
    std::cout<<std::endl;
    return before.rms;
}
}

int main() {
    try {
        std::cout<<std::setprecision(10)<<"N raw_rms raw_proj max_q corrected_max corrected_proj min_J min_fan_J"
            " geom_gauge geom_extra geom_beta proj_gauge proj_extra proj_beta\n";
        double previous=std::numeric_limits<double>::infinity();
        for(int n:{2,3,4,8}) {
            const double error=verify(n);
            if(!(error<previous)) throw std::runtime_error("Volume consistency failed on refinement");
            previous=error;
        }
    } catch(const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
