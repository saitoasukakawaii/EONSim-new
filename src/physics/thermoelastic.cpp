#include "eonsim/thermoelastic.hpp"
#include "eonsim/thermoelastic_element.hpp"
#include "eonsim/field_layout.hpp"
#include "eonsim/fluid_boundary.hpp"
#include "eonsim/mechanics_cells.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>

namespace eonsim {
namespace {
using State=std::vector<double>;
constexpr int width=4,temperature=3;

// Face owners integrate heat exchange once. Keep the consistent Robin mass
// together with its load, including contributions on prescribed rows.
struct HeatFace {
    int count=0;
    std::array<PetscInt,4> ids{};
    std::array<std::size_t,4> local{};
    std::array<double,4> load{};
    std::array<double,16> robin{};
    void add(const State& x,Vec r,Mat j) const {
        auto values=load;
        for(int a=0;a<count;++a) for(int b=0;b<count;++b)
            values[a]+=robin[count*a+b]*x[local[b]];
        EONSIM_PETSC(VecSetValues(r,count,ids.data(),values.data(),ADD_VALUES));
        if(j) EONSIM_PETSC(MatSetValues(j,count,ids.data(),count,ids.data(),robin.data(),ADD_VALUES));
    }
};

std::vector<HeatFace> prepare_heat(MPI_Comm comm,const MeshPartition& mesh,const AlgebraLayout& layout,
    const ThermoelasticConfig& c,const FluidDomains& domains,std::vector<PetscInt>& bc,State& prescribed)
{
    using Type=ThermalBoundary::Type;
    std::vector<HeatFace> faces;
    const auto& conditions=c.thermal_boundaries;
    if(conditions.empty()) {
        if(!c.transient) throw std::runtime_error("Missing steady thermal boundary");
        return faces;
    }
    std::vector<int> seen(conditions.size()),anchored(domains.minimum.size());
    collective::local_stage(comm,"Thermoelastic heat boundaries",[&] {
        std::map<int,std::size_t> index;
        for(std::size_t i=0;i<conditions.size();++i) {
            const auto& b=conditions[i];
            if(!index.emplace(b.tag,i).second) throw std::runtime_error("Duplicate thermal tag");
        }
        visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
            const auto it=index.find(face.physical_tag);
            if(it==index.end()) return; // insulated
            seen[it->second]=1;
            const auto& b=conditions[it->second];
            if(b.type==Type::temperature||(b.type==Type::convection&&b.coefficient>0))
                anchored.at(domains.node.at(face.nodes.front()))=1;
            if(b.type==Type::temperature) return;
            const double h=b.type==Type::convection?b.coefficient:0.;
            const double inward=b.type==Type::heat_flux?b.value:h*(b.value-c.reference_temperature);
            auto& f=faces.emplace_back();
            f.count=static_cast<int>(face.nodes.size());
            for(int a=0;a<f.count;++a) {
                f.local[a]=width*std::size_t(face.nodes[a])+temperature;
                f.ids[a]=layout.local_to_global.at(f.local[a]);
                for(const auto& q:rule) {
                    const double w=q.weight*q.value[a];
                    f.load[a]-=w*inward;
                    for(int k=0;k<f.count;++k) f.robin[f.count*a+k]+=w*h*q.value[k];
                }
                if(!std::isfinite(f.load[a])) throw std::runtime_error("Nonfinite thermal boundary load");
            }
        });
        // An incident face may belong to a different rank. The owner's tag
        // inventory is complete even on edges and corners shared by ranks.
        for(std::size_t n=0;n<mesh.owned_nodes;++n) {
            std::optional<double> value;
            for(int tag:mesh.node_boundary_tags[n]) {
                const auto it=index.find(tag);
                if(it==index.end()) continue;
                const auto& b=conditions[it->second];
                if(b.type!=Type::temperature) continue;
                if(value&&*value!=b.value)
                    throw std::runtime_error("Conflicting temperature conditions at mesh node "+
                        std::to_string(mesh.nodes[n].global_id));
                value=b.value;
            }
            if(value) {
                bc.push_back(layout.local_to_global[width*n+temperature]);
                prescribed.push_back(*value-c.reference_temperature);
            }
        }
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,seen.data(),static_cast<int>(seen.size()),MPI_INT,MPI_MAX,comm));
    for(std::size_t i=0;i<seen.size();++i) if(!seen[i])
        throw std::runtime_error("Thermal boundary tag not found: "+std::to_string(conditions[i].tag));
    if(!c.transient) {
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,anchored.data(),static_cast<int>(anchored.size()),MPI_INT,MPI_MAX,comm));
        for(std::size_t i=0;i<anchored.size();++i) if(!anchored[i])
            throw std::runtime_error("Unanchored steady temperature on domain "+std::to_string(domains.minimum[i]));
    }
    return faces;
}

template<class T,class V>
auto gather(const std::array<LocalId,T::nodes>& nodes,const std::vector<V>& field) {
    std::array<V,width*T::nodes> local;
    for(int a=0;a<T::nodes;++a) for(int i=0;i<width;++i)
        local[width*a+i]=field[width*std::size_t(nodes[a])+i];
    return local;
}
} // namespace

ThermoelasticResult solve_thermoelastic(MPI_Comm comm,const MeshPartition& mesh,const Config& config)
{
    const auto& c=config.thermoelastic;
    if(!config.is(PhysicsModel::thermoelastic)||config.inspect||config.stop_after||
       !config.checkpoint.empty()||!config.restart.empty()||config.time_integration.scheme!=TimeScheme::backward_euler||
       (c.transient&&(!(c.dt>0)||c.steps<1||!std::isfinite(c.dt*c.steps))))
        throw std::runtime_error("Expected steady or fixed-step backward Euler thermoelasticity");
    const auto layout=make_field_layout(mesh,width,{{"structure",{0,1,2}},{"temperature",{temperature}}});
    MechanicsCells<> cells;
    collective::local_stage(comm,"Thermoelastic reference geometry",[&] { cells.prepare(mesh); });
    const auto mechanical=prepare_thermoelastic_displacements(comm,mesh,layout,c.boundaries);
    std::vector<PetscInt> bc;
    State prescribed;
    for(const auto& d:mechanical.constraints) {
        bc.push_back(d.id);
        prescribed.push_back(d.value);
    }
    const auto heat=prepare_heat(comm,mesh,layout,c,mechanical.domains,bc,prescribed);
    const double dt=c.transient?c.dt:0.;
    State accepted(layout.local_to_global.size(),0.);
    const auto assemble=[&](const State& x,Vec r,Mat j) {
        cells.visit([&](auto tag,std::size_t,const auto& nodes,const auto& g) {
            using T=decltype(tag);
            const auto ids=gather<T>(nodes,layout.local_to_global);
            const auto e=thermoelastic_element<T>(g,c.material,c.reference_temperature,dt,
                gather<T>(nodes,x),gather<T>(nodes,accepted),j!=nullptr);
            constexpr int n=width*T::nodes;
            EONSIM_PETSC(VecSetValues(r,n,ids.data(),e.residual.data(),ADD_VALUES));
            if(j) EONSIM_PETSC(MatSetValues(j,n,ids.data(),n,ids.data(),e.tangent.data(),ADD_VALUES));
        });
        for(const auto& f:mechanical.loads)
            EONSIM_PETSC(VecSetValues(r,f.dofs,f.ids.data(),f.residual.data(),ADD_VALUES));
        for(const auto& f:heat) f.add(x,r,j);
    };
    NonlinearSystem system(comm,layout);
    ThermoelasticResult result;
    const int steps=c.transient?c.steps:1;
    for(int step=0;step<steps;++step) {
        NonlinearAssemblyPhases phases;
        phases.step=step+1;
        auto trial=system.solve(config.solver,accepted,bc,prescribed,assemble,phases);
        collective::local_stage(comm,"Thermoelastic accepted temperature",[&] {
            for(std::size_t n=0;n<mesh.owned_nodes;++n) {
                const double t=c.reference_temperature+trial.values[width*n+temperature];
                if(!(t>0&&std::isfinite(t))) throw std::runtime_error("Nonphysical absolute temperature");
            }
        });
        if(step+1==steps) result.nonlinear=std::move(trial);
        else accepted.swap(trial.values);
    }
    const auto& x=result.nonlinear.values;
    const auto& r=result.nonlinear.raw_residual;
    double extrema[3]{-std::numeric_limits<double>::infinity(),0.,0.};
    collective::local_stage(comm,"Thermoelastic field recovery",[&] {
        const auto n=mesh.nodes.size();
        result.fields={{"displacement",3,State(3*n)},{"temperature",1,State(n)},
                       {"momentum_residual",3,State(3*n)},{"heat_residual",1,State(n)}};
        auto& fields=result.fields;
        for(std::size_t a=0;a<n;++a) {
            const double t=c.reference_temperature+x[width*a+temperature];
            fields[1].values[a]=t;
            fields[3].values[a]=r[width*a+temperature];
            for(int i=0;i<3;++i) {
                fields[0].values[3*a+i]=x[width*a+i];
                fields[2].values[3*a+i]=r[width*a+i];
            }
            if(a<mesh.owned_nodes) {
                extrema[0]=std::max(extrema[0],-t);
                extrema[1]=std::max(extrema[1],t);
                extrema[2]=std::max(extrema[2],std::hypot(x[width*a],x[width*a+1],x[width*a+2]));
            }
        }
        result.cell_fields={{"cauchy_stress",9,State(9*cells.size())},{"heat_flux",3,State(3*cells.size())}};
        cells.visit([&](auto tag,std::size_t index,const auto& nodes,const auto& g) {
            using T=decltype(tag);
            const auto e=thermoelastic_element<T>(g,c.material,c.reference_temperature,dt,
                gather<T>(nodes,x),gather<T>(nodes,accepted),false);
            std::copy(e.stress.begin(),e.stress.end(),result.cell_fields[0].values.begin()+9*index);
            std::copy(e.heat_flux.begin(),e.heat_flux.end(),result.cell_fields[1].values.begin()+3*index);
        });
    });
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,extrema,3,MPI_DOUBLE,MPI_MAX,comm));
    result.min_temperature=-extrema[0];
    result.max_temperature=extrema[1];
    result.max_displacement=extrema[2];
    return result;
}
} // namespace eonsim
