// Hydrostatic sealing test adapted from Kamensky et al., CMAME 284 (2015),
// Sec. 4.4. The steady Tet4 Stokes test uses those dimensions and loading.
// The two additional moving-plate controls use unsteady Stokes with zero
// end tractions. They test prescribed motion, not a free valve simulation.
#include "eonsim/fsi_element.hpp"
#include "eonsim/valve/immersed.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

extern "C" void dgesv_(const int*,const int*,double*,const int*,int*,double*,const int*,int*);

namespace {
using namespace eonsim;
using namespace eonsim::valve;
constexpr double L=.020, level=.011, dp=120*133.322387415;
constexpr double mu=.003, rho=1000;
constexpr double moving_dt=1.e-3;
constexpr int nx=4, nz=8;
constexpr double dx=L/nx, dz=L/nz;
constexpr int stride=(nx+1)*(nx+1);

struct Domain {
    Points grid,plate;
    Tets cells;
    Faces faces;
    std::vector<int> index;
    int size=0;

    explicit Domain(bool axial_slip=false) {
        for (int k=0;k<=nz;++k) for (int j=0;j<=nx;++j) for (int i=0;i<=nx;++i) {
            const int a=i+(nx+1)*j+stride*k;
            grid.push_back({dx*i,dx*j,dz*k});
            // Keep only the axial wall velocity free in the slip control.
            const bool wall=i==0 || j==0 || i==nx || j==nx;
            for (int c=0;c<4;++c) index.push_back(wall && c<(axial_slip ? 2 : 3) ? -1 : size++);
            if (k==0) {
                plate.push_back({dx*i,dx*j,level});
                if (i<nx && j<nx) {
                    faces.push_back({a,a+1,a+nx+2});
                    faces.push_back({a,a+nx+2,a+nx+1});
                }
            }
            if (i==nx || j==nx || k==nz) continue;
            // Six positively oriented simplices per brick, same face diagonals.
            const int axis[3]={1,nx+1,stride};
            const int corner=a+nx+2+stride;
            for (int c=0;c<3;++c) {
                const int p=axis[c], q=axis[(c+1)%3];
                cells.push_back({a,a+p,a+p+q,corner});
                cells.push_back({a,a+p+q,a+q,corner});
            }
        }
    }
};

struct Observation {
    double top=0, bottom=0, jump=0, reaction=0, wall=0, normal=0, divergence=0;
    double inertia=0, velocity_error=0, pressure_max=0;
    Points u;
};

Observation solve(const Domain& domain, double beta, double factor, double pressure=dp,
                  const Points* previous=nullptr, double speed=0) {
    const int n=domain.size;
    const auto& grid=domain.grid;
    const auto& cells=domain.cells;
    const auto& map=domain.index;
    std::vector<double> A(n*n), b(n), wall_row(n);
    double wall_load=0;
    auto add=[&](int i,int j,double value) {
        if (i>=0 && j>=0) A[i+n*j] += value;
    };

    // Fixed PSPG and grad-div weights. Only cells intersected by the
    // (optional) plate use the paired scaling tau_M/f, f*tau_C. In steady
    // runs sample_dt sets their magnitude only. Otherwise advance one BE step.
    const double sample_dt=previous ? moving_dt : 1.e-4;
    const double tau=sample_dt/(2*rho);
    const double grad_div=1/(tau*(2/(dx*dx)+1/(dz*dz)));
    const double height=domain.plate.front()[2];
    for (const auto& e:cells) {
        Tet4Topology::Nodal<Point> nodes{};
        Tri top{};
        int count=0;
        for (int a=0;a<4;++a) {
            nodes[a]=grid[e[a]];
            if (e[a]/stride==nz) top[count++]=a;
        }
        const double scale=(nodes[0][2]<height && nodes[3][2]>height) ? factor : 1;
        FsiElementData d(nodes);
        d.fluid={rho,mu,sample_dt,tau/scale,false,grad_div*scale};
        if (count==3) d.inlet_faces.push_back(top);
        d.inlet_pressure=pressure;
        // Hold u_old fixed for transient runs. For steady runs set u_old=u,
        // cancelling inertia and its PSPG contribution through both derivatives.
        if (previous) for (int a=0;a<4;++a) for (int c=0;c<3;++c)
            d.previous_fluid[Tet4Flow::dof(a,c)]=(*previous)[e[a]][c];
        const auto op=fsi_element(d,{});
        const auto history=previous ? FsiElementHistory{} : fsi_element_history(d,{});
        for (int i=0;i<16;++i) {
            const int row=map[4*e[i/4]+i%4];
            if (row<0 && i%4!=2) continue;
            const int ir=Tet4Ale::dof(i/4,i%4);
            if (row<0) wall_load+=op.residual[ir];
            else b[row]-=op.residual[ir];
            for (int j=0;j<16;++j) {
                const int col=map[4*e[j/4]+j%4];
                const int ij=Tet4Ale::matrix(ir,Tet4Ale::dof(j/4,j%4));
                const double val=op.tangent[ij]+history.reference[ij];
                if (row<0 && col>=0) wall_row[col]+=val;
                else add(row,col,val);
            }
        }
    }
    Observation obs;
    auto& u=obs.u;
    u.resize(grid.size());
    Points rf(grid.size()), rs(domain.plate.size()), v(domain.plate.size(),Vec{0,0,speed});
    auto index=[&](int i) { return i/3 < int(grid.size()) ? map[4*(i/3)+i%3] : -1; };
    constexpr int sub=4;
    immersed(grid,cells,u,domain.plate,domain.faces,v,beta,beta,rf,rs,
             [&](int i,int j,double s){add(index(i),index(j),s);},{},sub);
    // Known plate motion contributes a load, never prescribed fluid velocities.
    for (int i=0;i<int(grid.size());++i) for (int c=0;c<3;++c) {
        const int row=map[4*i+c];
        if (row>=0) b[row]-=rf[i][c];
    }
    std::fill(rf.begin(),rf.end(),Vec{});
    std::fill(rs.begin(),rs.end(),Vec{});
    int info=0;
    const int one=1;
    std::vector<int> piv(n);
    dgesv_(&n,&one,A.data(),&n,piv.data(),b.data(),&n,&info);
    if (info!=0) throw std::runtime_error("seal: LAPACK failure");
    for (double x:b) if (!std::isfinite(x)) throw std::runtime_error("seal: nonfinite solution");
    for (int i=0;i<int(grid.size());++i) for (int c=0;c<3;++c) {
        const int row=map[4*i+c];
        if (row>=0) u[i][c]=b[row];
        obs.velocity_error=std::max(obs.velocity_error,std::abs(u[i][c]-(c==2 ? speed : 0.)));
        if (c==0) obs.pressure_max=std::max(obs.pressure_max,std::abs(b[map[4*i+3]]));
    }
    const auto ib=immersed(grid,cells,u,domain.plate,domain.faces,v,beta,beta,rf,rs,{},{},sub);
    // Recover the constrained wall force independently of the plate load.
    // R_wall + R_plate = pressure*L^2 + rate of axial momentum change.
    obs.wall=wall_load;
    for (int j=0;j<n;++j) obs.wall+=wall_row[j]*b[j];
    for (int j=0;j<int(rf.size());++j) if (map[4*j+2]<0) obs.wall+=rf[j][2];
    obs.normal=ib.slip;
    for (auto r:rs) obs.reaction+=r[2];
    // Positive plate orientation is upwards. Check the integrated relative
    // flow against the independently assembled total reaction, even in motion.
    if (!(std::abs(obs.reaction+beta*ib.flux)<1.e-10*(1+std::abs(obs.reaction))))
        throw std::runtime_error("seal: plate force and surface flux disagree");
    // Positive flux is from top to bottom. Tri3 quadrature integrates exactly
    // the linear velocity and pressure traces on both ends.
    for (const auto& f:domain.faces) for (int i:f) {
        const int j=i+nz*stride;
        const double w=dx*dx/6;
        obs.top-=w*u[j][2];
        obs.bottom-=w*u[i][2];
        obs.jump+=w*(b[map[4*j+3]]-b[map[4*i+3]])/(L*L);
    }
    for (const auto& e:cells) {
        const auto g=tet4_geometry({grid[e[0]],grid[e[1]],grid[e[2]],grid[e[3]]});
        double div=0;
        for (int a=0;a<4;++a) for (int k=0;k<3;++k) div+=u[e[a]][k]*g.gradients[a][k];
        obs.divergence+=g.volume*div*div;
        if (previous) for (int i:e)
            obs.inertia+=rho*g.volume*(u[i][2]-(*previous)[i][2])/(4*moving_dt);
    }
    obs.divergence=std::sqrt(obs.divergence/(L*L*L));
    if (previous) return obs;
    std::cout<<std::setprecision(9)<<"dP="<<pressure<<" Pa beta="<<beta<<" factor="<<factor
             <<" Qtop="<<obs.top*1.e6<<" Qbottom="<<obs.bottom*1.e6<<" mL/s"
             <<" dp_ratio="<<obs.jump/pressure<<" reaction_ratio="<<obs.reaction/(L*L*pressure)
             <<" wall_ratio="<<obs.wall/(L*L*pressure)
             <<" normal_rms="<<obs.normal<<" m/s div_rms="<<obs.divergence<<" /s\n";
    if (!(std::abs((obs.wall+obs.reaction)/(pressure*L*L)-1)<1.e-6))
        throw std::runtime_error("seal: unbalanced wall, plate and traction forces");
    if (!(obs.top>0 && std::abs(obs.bottom/obs.top-1)<1.e-5))
        throw std::runtime_error("seal: reversed or unbalanced end flux");
    if (beta>0) std::cout<<"  integrated plate flux="<<-ib.flux*1.e6
                         <<" absolute flux="<<ib.abs_flux*1.e6<<" mL/s\n";
    return obs;
}

// With free axial motion at the side walls and zero end tractions, an exact
// uniform plug follows the plate without any pressure or interface force.
// Starting from rest instead tests acceleration by the plate alone.
void moving_plate(bool accelerate) {
    Domain domain(true);
    Points old(domain.grid.size(),Vec{0,0,accelerate ? 0. : -.4});
    for (int k=1;k<=4;++k) {
        const double speed=accelerate ? -.15*k : -.4;
        for (auto& p:domain.plate) p[2]+=moving_dt*speed;
        const auto r=solve(domain,1.e7,100.,0.,&old,speed);
        const double target=-L*L*speed;
        std::cout<<(accelerate ? "driven" : "plug")<<" z_mm="<<domain.plate.front()[2]*1.e3
                 <<" Qtop="<<r.top*1.e6<<" Qbottom="<<r.bottom*1.e6<<" mL/s"
                 <<" reaction_N="<<r.reaction<<" inertia_N="<<r.inertia
                 <<" max_du="<<r.velocity_error<<" max_p="<<r.pressure_max<<" slip="<<r.normal<<'\n';
        if (!(std::abs(r.reaction-r.inertia)<1.e-7 && std::abs(r.top-r.bottom)<1.e-7*target))
            throw std::runtime_error("moving plate: momentum or volume imbalance");
        if (!accelerate) {
            if (!(r.velocity_error<1.e-8 && r.pressure_max<1.e-4 && std::abs(r.reaction)<1.e-7))
                throw std::runtime_error("moving plate: uniform plug disturbed");
        } else {
            const double expected=-.15*rho*L*L*L/moving_dt;
            if (!(std::abs(r.top/target-1)<.05 && std::abs(r.inertia/expected-1)<.05))
                throw std::runtime_error("moving plate: incorrect driven response");
        }
        old=r.u;
    }
    if (!(level>L/2 && domain.plate.front()[2]<L/2))
        throw std::runtime_error("moving plate did not cross a host layer");
}

} // namespace

int main() {
    try {
        const Domain domain;
        constexpr double beta=1.e8, factor=1.e4;
        // A small pressure keeps the open-duct control in the creeping-flow
        // regime. Compare conductance Q/dP for this linear operator.
        constexpr double tiny=1.e-6;
        const auto open=solve(domain,0.,factor,tiny);
        const auto baseline=solve(domain,beta,1.);
        const auto closed=solve(domain,beta,factor);
        const auto slip=solve(Domain(true),beta,factor);
        // These bounds test this fixed mesh. They are neither clinical limits
        // nor a convergence claim. End flux and local divergence must both fall.
        if (!(open.top/tiny>1.e-5 && open.reaction==0 && closed.top/dp<1.e-5*open.top/tiny))
            throw std::runtime_error("seal: open control or conductance reduction");
        if (!(closed.top<baseline.top/100 && closed.divergence<baseline.divergence/100
              && closed.top<2*L*L*dp/beta && closed.normal<2*dp/beta))
            throw std::runtime_error("seal: excessive leakage or divergence");
        if (!(std::abs(closed.jump/dp-1)<1.e-3 && closed.reaction>0.5*L*L*dp))
            throw std::runtime_error("seal: incorrect end pressures or plate load");
        // Releasing the wall's axial constraint makes the full pressure load
        // a known independent target for the integrated plate reaction.
        if (!(std::abs(slip.reaction/(L*L*dp)-1)<1.e-6 && std::abs(slip.jump/dp-1)<1.e-3))
            throw std::runtime_error("seal: axial-slip force balance");
        moving_plate(false);
        moving_plate(true);
        return 0;
    } catch (const std::exception& ex) {
        std::cerr<<ex.what()<<'\n';
        return 1;
    }
}
