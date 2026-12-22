#include "eonsim/vem_problem.hpp"
#include "eonsim/linear_system.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace eonsim {
namespace {

AlgebraLayout layout(const VemMesh& mesh,std::size_t d) {
    if(mesh.points.size()>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max())/d)
        throw std::runtime_error("VEM DoF count exceeds PetscInt");
    // The consistent and stabilization terms both couple all vertex pairs.
    std::vector<std::vector<std::size_t>> graph(mesh.points.size());
    for(const auto& cell:mesh.cells)
        for(auto i:cell)graph[i].insert(graph[i].end(),cell.begin(),cell.end());
    AlgebraLayout l;
    l.owned=l.global=static_cast<PetscInt>(d*mesh.points.size());
    l.local_to_global.resize(l.owned);
    std::iota(l.local_to_global.begin(),l.local_to_global.end(),PetscInt{0});
    l.fields[d==1?"u":"displacement"]=l.local_to_global;
    l.off_diagonal.assign(l.owned,0);
    l.diagonal.reserve(l.owned);
    for(auto& row:graph) {
        std::sort(row.begin(),row.end());
        const auto count=std::unique(row.begin(),row.end())-row.begin();
        l.diagonal.insert(l.diagonal.end(),d,static_cast<PetscInt>(d*count));
    }
    return l;
}

// On one edge-connected body the rigid modes are translations and rotation.
// After removing both translations, two fixed x values at distinct y (or
// two fixed y values at distinct x) are necessary and sufficient for rotation.
void constraints(const VemMesh& mesh,const VemField& p,std::vector<PetscInt>& rows,std::vector<double>& values) {
    const auto d=p.components();
    bool fixed[2]{},rotation_fixed=false;
    double first[2]{};
    for(const auto& item:p.dirichlet) {
        const auto [i,k]=item.first;
        if(i>=mesh.points.size()||k>=d||!std::isfinite(item.second))
            throw std::runtime_error("Invalid VEM constraint");
        rows.push_back(static_cast<PetscInt>(i*d+k));
        values.push_back(item.second);
        const double arm=mesh.points[i][1-k];
        if(fixed[k]&&first[k]!=arm)rotation_fixed=true;
        fixed[k]=true;
        first[k]=arm;
    }
    if(!fixed[0]||(d==2&&(!fixed[1]||!rotation_fixed)))
        throw std::runtime_error("VEM Dirichlet constraints leave a null mode");
}

void assemble(LinearSystem& system,const VemMesh& mesh,const VemField& p,
              const VemGeometry& geometry,const std::vector<double>& expansion) {
    const auto d=p.components();
    for(const auto& load:p.traction)
        if(!geometry.boundary.count(load.first))
            throw std::runtime_error("VEM traction requires a complete boundary edge in ascending order");
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];
        const auto& g=geometry.projections[e];
        const auto K=d==1?vem_poisson(g,p.conductivity):
            vem_elasticity(g,p.young,p.poisson,p.model==VemModel::plane_stress);
        const auto n=cell.size();
        std::vector<PetscInt> rows(n*d);
        std::vector<double> rhs(n*d);
        for(std::size_t i=0;i<n;++i) {
            for(std::size_t k=0;k<d;++k) {
                rows[i*d+k]=static_cast<PetscInt>(cell[i]*d+k);
                rhs[i*d+k]=p.source[k]*(g.area/n);
            }
        }
        // A constant isotropic eigenstrain has no component in ker(P).
        // In plane stress C [a,a,0]^T = E a/(1-nu) [1,1,0]^T.
        if(!expansion.empty()) {
            const double scale=g.area*(p.young/(1-p.poisson))*expansion[e];
            for(std::size_t i=0;i<n;++i)for(std::size_t a=0;a<2;++a)
                rhs[2*i+a]+=scale*g.gradient[i][a];
        }
        // Linear traces integrate a constant edge load exactly, independently of winding.
        for(std::size_t i=0;i<n;++i) {
            const auto j=(i+1)%n;
            const auto it=p.traction.find(std::minmax(cell[i],cell[j]));
            if(it==p.traction.end())continue;
            const auto& a=mesh.points[cell[i]];
            const auto& b=mesh.points[cell[j]];
            const double half=0.5*std::hypot(a[0]-b[0],a[1]-b[1]);
            for(std::size_t k=0;k<d;++k) {
                rhs[i*d+k]+=half*it->second[k];
                rhs[j*d+k]+=half*it->second[k];
            }
        }
        for(double v:rhs)if(!std::isfinite(v))throw std::runtime_error("Non-finite VEM load");
        system.add(static_cast<PetscInt>(rows.size()),rows.data(),K.data(),rhs.data());
    }
}

LinearResult solve_field(const VemMesh& mesh,const VemGeometry& geometry,
                         const VemField& p,const std::vector<double>& expansion) {
    const auto algebra=layout(mesh,p.components());
    std::vector<PetscInt> rows;
    std::vector<double> prescribed;
    constraints(mesh,p,rows,prescribed);
    LinearSystem system(PETSC_COMM_WORLD,algebra);
    assemble(system,mesh,p,geometry,expansion);
    system.constrain(rows,prescribed);
    auto solution=system.solve(SolverConfig{},false);
    // KSP has already passed the true-residual test. Symmetric elimination
    // decoupled the identity rows, so restoring their prescribed values cannot
    // change any free row. Do this before transferring T to the elastic solve.
    for(std::size_t i=0;i<rows.size();++i)solution.values[rows[i]]=prescribed[i];
    return solution;
}

} // namespace

VemResult solve_vem(const VemProblem& problem) {
    const auto& mesh=problem.mesh;
    const auto& p=problem.field;
    int ranks=0;
    if(MPI_Comm_size(PETSC_COMM_WORLD,&ranks)!=MPI_SUCCESS||ranks!=1)
        throw std::runtime_error("VEM requires exactly one MPI rank");
    if(p.model!=VemModel::poisson&&p.model!=VemModel::plane_stress&&p.model!=VemModel::plane_strain)
        throw std::runtime_error("Invalid VEM model");
    const auto d=p.components();
    const auto geometry=prepare_vem_mesh(mesh);
    VemResult result;
    std::vector<double> expansion;
    if(problem.thermal) {
        const auto& t=*problem.thermal;
        if(p.model!=VemModel::plane_stress||t.heat.model!=VemModel::poisson||
           !std::isfinite(t.expansion)||!std::isfinite(t.reference))
            throw std::runtime_error("VEM thermal expansion requires steady conduction and plane stress");
        auto heat=solve_field(mesh,geometry,t.heat,{});
        result.temperature=std::move(heat.values);
        result.thermal_residual=heat.true_residual;
        result.thermal_rhs_norm=heat.rhs_norm;
        expansion.reserve(mesh.cells.size());
        for(const auto& cell:mesh.cells) {
            double sum=0;
            for(auto i:cell)sum+=result.temperature[i]-t.reference;
            expansion.push_back(t.expansion*(sum/cell.size()));
        }
    }
    auto solution=solve_field(mesh,geometry,p,expansion);
    result.values=std::move(solution.values);
    result.true_residual=solution.true_residual;
    result.rhs_norm=solution.rhs_norm;
    result.iterations=static_cast<std::size_t>(solution.iterations);
    result.cell_field.reserve(mesh.cells.size());
    for(std::size_t e=0;e<mesh.cells.size();++e) {
        const auto& cell=mesh.cells[e];
        const auto& gradient=geometry.projections[e].gradient;
        std::array<VemPoint,2> du{};
        // Subtract a nodal constant to preserve small gradients on a large offset.
        for(std::size_t i=1;i<cell.size();++i)for(std::size_t k=0;k<d;++k) {
            const double delta=result.values[cell[i]*d+k]-result.values[cell.front()*d+k];
            for(int a=0;a<2;++a)du[k][a]+=delta*gradient[i][a];
        }
        if(!expansion.empty()) {
            du[0][0]-=expansion[e];
            du[1][1]-=expansion[e];
        }
        if(!std::isfinite(du[0][0])||!std::isfinite(du[0][1]))
            throw std::runtime_error("Non-finite VEM gradient");
        if(d==1)result.cell_field.push_back({du[0][0],du[0][1],0});
        else result.cell_field.push_back(vem_stress(du,p.young,p.poisson,p.model==VemModel::plane_stress));
    }
    return result;
}
} // namespace eonsim
