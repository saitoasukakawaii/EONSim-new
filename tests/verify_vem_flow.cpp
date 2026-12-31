#include "vem_flow_reference.hpp"
#include <iostream>

namespace {
using namespace eonsim;
using namespace eonsim::vem_flow;

void require(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

void check(const Problem& p, const Result& r) {
    require(r.residual <= p.tolerance, "free residual including pressure gauge equation");
    require(r.divergence.size() == p.mesh.cells.size(), "missing cell divergence");
    for (double d : r.divergence) require(d >= 0 && d <= p.tolerance, "nonzero cell divergence");
    require(r.divergence_l2 <= p.tolerance, "nonzero global divergence");
}

double distance(VemPoint a, VemPoint b) {
    return std::hypot(a[0]-b[0], a[1]-b[1]);
}

VemPoint profile(VemPoint x) { return {4*x[1]*(1-x[1]), 0}; }

void check_channel(const Problem& p, const Result& r) {
    check(p, r);
    for (std::size_t i = 0; i < p.mesh.points.size(); ++i)
        require(distance(r.velocity.at(i), profile(p.mesh.points[i])) < 1e-10, "vertex velocity");
    for (std::size_t i = 0; i < p.mesh.cells.size(); ++i) {
        const auto& cell = p.mesh.cells[i];
        std::vector<VemPoint> polygon;
        for (auto j : cell) polygon.push_back(p.mesh.points[j]);
        const auto e = element(polygon);
        const auto& c = r.pressure.at(i);
        for (std::size_t j = 0; j < cell.size(); ++j) {
            const auto k = (j+1) % cell.size();
            const auto& x = polygon[j];
            const VemPoint midpoint{(x[0]+polygon[k][0])/2, (x[1]+polygon[k][1])/2};
            const auto v = r.midpoints.at(std::minmax(cell[j],cell[k]));
            require(distance(v, profile(midpoint)) < 1e-10, "edge velocity");
            const double pressure = c[0] + (c[1]*(x[0]-e.center[0])+c[2]*(x[1]-e.center[1]))/e.h;
            require(std::abs(pressure-8*p.viscosity*(1-x[0])) < 1e-8, "Poiseuille pressure");
        }
    }
}

void channel(const LinearSolve& linear) {
    Problem p;
    // Same interior vertex and mixed windings as cases/vem/poisson.yaml.
    p.mesh.points = {{0,0},{1,0},{2,0},{2,.6},{2,1},{1,1},{1.25,.4},{0,1}};
    p.mesh.cells = {{0,1,6,5,7},{1,6,3,2},{6,3,4,5}};
    p.density = 1.7;
    p.viscosity = .35;
    p.convection = false;
    p.boundary = profile;
    const auto steady = solve(p,linear);
    check_channel(p,steady);
    std::cout << "Poiseuille residual=" << steady.residual << " div=" << steady.divergence_l2 << '\n';

    // From rest, one backward Euler step with f=rho*u*/dt must give u*.
    // The second step must use the converged u*, not the initial state.
    p.dt = .075;
    p.force = [scale=p.density/p.dt](VemPoint x) -> VemPoint { return {scale*profile(x)[0],0}; };
    check_channel(p, solve(p,linear));
    p.steps = 2;
    const auto two = solve(p,linear);
    check(p,two);
    p.initial = profile;
    p.steps = 1;
    const auto restart = solve(p,linear);
    check(p,restart);
    require(distance(two.velocity.at(6),steady.velocity.at(6)) > 1e-5, "frozen time state");
    for (const auto& [edge,v] : two.midpoints)
        require(distance(v,restart.midpoints.at(edge)) < 1e-9, "backward Euler history");

    p.dt = 0;
    p.initial = {};
    p.force = {};
    // A finite update of the correct size is insufficient evidence of convergence.
    bool stalled=false;
    try {
        solve(p,[](auto n, const auto&, const auto&) { return Vector(n); });
    } catch (const std::runtime_error&) { stalled=true; }
    require(stalled, "accepted a zero update despite nonzero residual");

    p.boundary = [](VemPoint x) -> VemPoint { return {x[0],0}; };
    bool called=false, rejected=false;
    try {
        solve(p,[&](auto n, const auto& a, const auto& b) { called=true; return linear(n,a,b); });
    } catch (const std::runtime_error&) { rejected=true; }
    require(rejected && !called, "incompatible net flux reached linear solve");
}

VemMesh grid(std::size_t n) {
    VemMesh mesh;
    for (std::size_t j = 0; j <= n; ++j)
        for (std::size_t i = 0; i <= n; ++i)
            mesh.points.push_back({double(i)/n,double(j)/n});
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
            const auto k = j*(n+1)+i;
            mesh.cells.push_back({k,k+1,k+n+2,k+n+1});
        }
    }
    return mesh;
}

VemMesh polygons(std::size_t n) {
    VemMesh mesh;
    // Octagons with diamonds inside, triangles along the walls.
    std::map<std::pair<int,int>,std::size_t> labels;
    auto push=[&](int x,int y){
        auto [it,fresh]=labels.emplace(std::make_pair(x,y),mesh.points.size());
        if(fresh)mesh.points.push_back({x/(4.*n),y/(4.*n)});
        return it->second;
    };
    int L=int(4*n);
    for(int j=0;j<L;j+=4)for(int i=0;i<L;i+=4) {
        mesh.cells.push_back({push(i+1,j),push(i+3,j),push(i+4,j+1),push(i+4,j+3),
            push(i+3,j+4),push(i+1,j+4),push(i,j+3),push(i,j+1)});
    }
    for(int j=0;j<=L;j+=4)for(int i=0;i<=L;i+=4) {
        VemCell c;
        if(i<L) c.push_back(push(i+1,j));
        if(j<L) c.push_back(push(i,j+1));
        if(i>0) c.push_back(push(i-1,j));
        if(j>0) c.push_back(push(i,j-1));
        if(c.size()==2) {
            c.push_back(push(i,j));
        }
        if(mesh.cells.size()%2)std::reverse(c.begin(),c.end());
        mesh.cells.push_back(c);
    }
    return mesh;
}

constexpr double pi = 3.14159265358979323846;
VemPoint exact(VemPoint x) { return {1+std::sin(pi*x[1]),std::cos(pi*x[0])}; }

// With p=cos(pi*x) the convection has nonzero curl, so omitting it
// cannot be compensated by a pressure change.
void convergence(const LinearSolve& linear,bool mixed) {
    Problem p;
    p.density = .8;
    p.viscosity = 1.3;
    p.boundary = exact;
    p.force = [rho=p.density, mu=p.viscosity](VemPoint x) -> VemPoint {
        const auto u = exact(x);
        const double sx = std::sin(pi*x[0]);
        return {mu*pi*pi*(u[0]-1) + rho*pi*std::cos(pi*x[1])*u[1] - pi*sx,
                mu*pi*pi*u[1] - rho*pi*sx*u[0]};
    };
    double prev_u=0, prev_p=0;
    for (std::size_t level=0;level<3;++level) {
        const std::size_t n=(mixed?1u:2u)<<level;
        p.mesh=mixed ? polygons(n) : grid(n);
        const auto r = solve(p,linear);
        check(p,r);
        double eu=0, ep=0, mean=0;
        for (std::size_t i=0; i<p.mesh.cells.size(); ++i) {
            const auto& cell=p.mesh.cells[i];
            std::vector<VemPoint> polygon;
            Vector local;
            auto append = [&](VemPoint v) { local.push_back(v[0]); local.push_back(v[1]); };
            for (auto j : cell) {
                polygon.push_back(p.mesh.points[j]);
                append(r.velocity.at(j));
            }
            for (std::size_t j=0; j<cell.size(); ++j)
                append(r.midpoints.at(std::minmax(cell[j],cell[(j+1)%cell.size()])));
            append(r.moments.at(i));
            const auto e=element(polygon);
            const auto& c=r.pressure.at(i);
            mean += e.area*c[0];
            for (std::size_t j=0; j<e.quadrature.size(); ++j) {
                const auto x=e.quadrature[j];
                const auto du=distance(e.value(local,x),exact(x));
                const auto dp=c[0]+(c[1]*(x[0]-e.center[0])+c[2]*(x[1]-e.center[1]))/e.h-std::cos(pi*x[0]);
                eu += e.weights[j]*du*du;
                ep += e.weights[j]*dp*dp;
            }
        }
        eu=std::sqrt(eu);
        ep=std::sqrt(ep);
        std::cout << (mixed?"NS mixed n=":"NS square n=") << n << " velocity_L2=" << eu << " pressure_L2=" << ep
                  << " div=" << r.divergence_l2 << " residual=" << r.residual << '\n';
        require(std::abs(mean)<1e-10, "pressure gauge");
        require(eu>0 && ep>0, "invalid L2 error");
        if (level==2) {
            require(std::log2(prev_u/eu)>2.3, "projected velocity convergence");
            require(std::log2(prev_p/ep)>1.5, "pressure convergence");
        } else if (level==1) require(eu<prev_u && ep<prev_p, "mesh refinement");
        prev_u=eu;
        prev_p=ep;
    }
}

// Self-convergence in the trace vector at a common final time. The fixed
// mesh isolates the temporal error without assuming an exact PDE solution.
void decay(const LinearSolve& linear) {
    Problem p;
    p.mesh=grid(4);
    p.viscosity=.1;
    p.tolerance=1e-11;
    p.boundary=[](VemPoint) { return VemPoint{}; };
    p.initial=[](VemPoint a) {
        const double x=pi*a[0], y=pi*a[1];
        return VemPoint{std::sin(x)*std::sin(x)*std::sin(2*y),
                       -std::sin(2*x)*std::sin(y)*std::sin(y)};
    };
    Vector previous;
    double delta=0;
    for(std::size_t steps : {8,16,32,64}) {
        p.steps=steps;
        p.dt=.1/steps;
        const auto r=solve(p,linear);
        check(p,r);
        Vector current;
        for(const auto& v:r.velocity) current.insert(current.end(),v.begin(),v.end());
        for(const auto& [edge,v]:r.midpoints) current.insert(current.end(),v.begin(),v.end());
        double d=0;
        for(std::size_t i=0;i<previous.size();++i) d=std::hypot(d,current[i]-previous[i]);
        if(!previous.empty()) require(d>0 && std::isfinite(d),"time refinement");
        if(delta>0) {
            const double order=std::log2(delta/d);
            std::cout<<"BE steps="<<steps<<" order="<<order<<'\n';
            require(order>.90 && order<1.10,"backward Euler convergence order");
        }
        previous=std::move(current);
        delta=d;
    }
}
} // namespace

int verify_vem_flow(const eonsim::vem_flow::LinearSolve& linear) {
    try {
        channel(linear);
        convergence(linear,false);
        convergence(linear,true);
        decay(linear);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "verify_vem_flow: " << e.what() << '\n';
        return 1;
    }
}

#ifndef EONSIM_VEM_FLOW_EXTERNAL_MAIN
int main() {
    return verify_vem_flow(eonsim::vem_flow::test::dense_solve);
}
#endif
