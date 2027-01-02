#pragma once
/** Private fixed-mesh thermal solve. No extra field or algebra objects for isothermal runs. */
#include "eonsim/field_layout.hpp"
#include "eonsim/flow_heat_element.hpp"
#include "eonsim/fluid.hpp"
#include "eonsim/fluid_element.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/time_step.hpp"
#include "eonsim/time_integration.hpp"
#include "../core/collective_stage.hpp"
#include <limits>
#include <optional>

namespace eonsim::fluid_detail {
class FlowHeat {
    struct FaceTerm {
        PetscInt count;
        std::array<PetscInt,4> ids{};
        std::array<LocalId,4> nodes{};
        std::array<double,16> matrix{};
        std::array<double,4> load{};
    };
    MPI_Comm comm_;
    const FluidHeatConfig& heat_;
    std::vector<FaceTerm> faces_;
    std::vector<PetscInt> ids_,fixed_;
    std::vector<double> prescribed_;
    std::vector<unsigned char> fixed_node_;
    std::optional<LinearSystem> system_;
    GlobalId entries_=0,owned_=0;

public:
    std::vector<double> temperature; ///< Accepted state in fluid node order, including ghosts.
    std::vector<double> history; ///< BDF2 previous temperature or generalized-alpha endpoint rate.
    struct Trial {
        LinearResult stage;
        std::vector<double> next_rate;
        HeatBalance power;
    };

    /// Collective. Check identical heat definitions before reducing variable-length
    /// arrays. Each steady connected component needs to remove its constant mode.
    FlowHeat(MPI_Comm comm,const MeshPartition& mesh,const Config& config,
             const FluidDomains& domains,std::vector<double>& signature)
        :comm_(comm),heat_(*config.fluid.heat)
    {
        using Type=FluidHeatBoundary::Type;
        const auto& boundaries=heat_.boundaries;
        std::vector<double> data{20512.,heat_.specific_heat,heat_.conductivity,heat_.source,
                                 heat_.initial_temperature,double(heat_.supg),double(boundaries.size())};
        if(heat_.lump_capacity)data.push_back(20513.);
        for(const auto& [tag,b]:boundaries)
            data.insert(data.end(),{double(tag),double(b.type),b.value,b.coefficient,b.ambient_temperature});
        std::uint64_t count=data.size();
        collective::check(comm,MPI_Bcast(&count,1,MPI_UINT64_T,0,comm));
        collective::local_stage(comm,"Heat parameter count",[&] {
            if(count!=data.size() || count>std::numeric_limits<int>::max())
                throw std::runtime_error("Inconsistent or oversized heat configuration");
        });
        auto reference=data;
        collective::check(comm,MPI_Bcast(reference.data(),static_cast<int>(count),MPI_DOUBLE,0,comm));
        const auto components=std::max<std::size_t>(1,domains.minimum.size());
        std::vector<int> seen(boundaries.size()),anchored(components);
        AlgebraLayout layout;
        collective::local_stage(comm,"Heat boundary preparation",[&] {
            if(reference!=data)throw std::runtime_error("Heat parameters differ between ranks");
            signature.insert(signature.end(),data.begin(),data.end());
            layout=make_field_layout(mesh,1,{{"temperature",{0}}},{{DofDomain::fluid,DofQuantity::scalar_value,0}});
            owned_=layout.owned;
            for(std::size_t i=0;i<mesh.owned_nodes;++i)entries_+=layout.diagonal[i]+layout.off_diagonal[i];
            const auto& ids=layout.local_to_global;
            temperature.assign(mesh.nodes.size(),heat_.initial_temperature);
            fixed_node_.resize(mesh.nodes.size());
            if(config.time_integration.scheme!=TimeScheme::backward_euler)history.resize(temperature.size());
            // Initialize the trace on ghosts too. Only owners submit lifting rows.
            for(std::size_t n=0;n<mesh.nodes.size();++n) {
                std::optional<double> value;
                for(int tag:mesh.node_boundary_tags.at(n)) {
                    const auto it=boundaries.find(tag);
                    if(it==boundaries.end()||it->second.type!=Type::temperature)continue;
                    if(value&&*value!=it->second.value)throw std::runtime_error("Conflicting temperatures at node "+
                        std::to_string(mesh.nodes[n].global_id));
                    value=it->second.value;
                }
                if(!value)continue;
                temperature[n]=*value;
                fixed_node_[n]=1;
                if(n<mesh.owned_nodes) {
                    fixed_.push_back(ids[n]);
                    prescribed_.push_back(*value);
                }
            }
            std::map<int,std::size_t> slots;
            for(const auto& item:boundaries)slots.emplace(item.first,slots.size());
            visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
                const auto it=boundaries.find(face.physical_tag);
                if(it==boundaries.end())return; // zero conductive flux
                seen[slots.at(face.physical_tag)]=1;
                const auto& b=it->second;
                if(b.type!=Type::heat_flux)
                    anchored.at(domains.minimum.empty()?0:domains.node.at(face.nodes[0]))=1;
                if(b.type==Type::temperature)return;
                // k grad(T).n = q_in or h(T_inf - T). Cache the consistent
                // trace mass, including off-owner rows and columns.
                const double h=b.type==Type::convection?b.coefficient:0.;
                const double load=b.type==Type::convection?h*b.ambient_temperature:b.value;
                auto& term=faces_.emplace_back();
                term.count=static_cast<PetscInt>(face.nodes.size());
                for(PetscInt i=0;i<term.count;++i) {
                    term.nodes[i]=face.nodes[i];
                    term.ids[i]=ids[face.nodes[i]];
                    for(const auto& q:rule) {
                        const double w=q.weight*q.value[i];
                        term.load[i]+=w*load;
                        for(PetscInt j=0;j<term.count;++j)term.matrix[i*term.count+j]+=w*h*q.value[j];
                    }
                }
                for(double x:term.matrix)if(!std::isfinite(x))throw std::runtime_error("Invalid heat transfer coefficient");
                for(double x:term.load)if(!std::isfinite(x))throw std::runtime_error("Invalid heat boundary load");
            });
        });
        if(!seen.empty())collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,seen.data(),static_cast<int>(seen.size()),MPI_INT,MPI_MAX,comm));
        std::size_t index=0;
        for(const auto& item:boundaries)if(!seen[index++])
            throw std::runtime_error("Heat boundary tag not found: "+std::to_string(item.first));
        if(config.fluid.mode!=FluidConfig::Mode::transient) {
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,anchored.data(),static_cast<int>(components),MPI_INT,MPI_MAX,comm));
            for(std::size_t i=0;i<components;++i)if(!anchored[i])
                throw std::runtime_error("Steady fluid.heat requires temperature or convection on each connected domain");
        }
        if(!config.inspect)system_.emplace(comm,layout,LinearSystem::Operator::nonsymmetric,"heat_");
        ids_=std::move(layout.local_to_global);
    }

    void describe(ProblemPlan& plan) const {
        plan.fields.push_back({"temperature","",1,owned_,true});
        plan.owned_constraints+=fixed_.size();
        plan.owned_graph_entries+=entries_;
        plan.preconditioner+=", separate temperature GMRES/Jacobi default (-heat_*)";
    }

    /// Collective trial. Refresh the nonsymmetric operator with the new flow
    /// and actual step size, even on a retry. Never change accepted history here.
    template<class Cells>
    Trial solve(const Cells& cells,const std::vector<FluidParameters>& materials,
                const std::vector<double>& flow,const Config& config,const TimeDerivative& derivative,
                const AlphaStep& alpha_map,bool alpha_step) {
        const bool transient=config.fluid.mode==FluidConfig::Mode::transient;
        const double dt=!transient?0.:alpha_step?alpha_map.effective_dt():derivative.effective_dt;
        // Both Galerkin and SUPG use the same stage and derivative map.
        // The flow clock also resets the thermal startup flag at events.
        const auto reference=[&](std::size_t n) {
            return alpha_step?alpha_map.reference(temperature[n],history[n]):
                derivative.order==2?derivative.reference(temperature[n],history[n]):temperature[n];
        };
        // Accumulate element-local functionals before Dirichlet elimination.
        // Include ghost rows of our cells exactly once. The final dot products
        // use the synchronized stage, so only five powers need reduction.
        struct Moment { double capacity=0,advection=0,natural=0,reaction=0; };
        std::vector<Moment> weights;
        enum { storage, advection, source, natural, reaction, powers };
        std::array<double,powers> total{};
        const auto reactions=[&](const auto& nodes,const auto& local,int count) {
            for(int i=0;i<count;++i)if(fixed_node_[nodes[i]]) {
                total[reaction]-=local.load[i];
                for(int j=0;j<count;++j)weights[nodes[j]].reaction+=local.matrix[i*count+j];
            }
        };
        auto& system=system_.value();
        system.begin_assembly(LinearSystem::Assembly::refresh,fixed_);
        collective::local_stage(comm_,"Heat assembly",[&] {
            weights.resize(temperature.size());
            cells.visit([&](auto tag,std::size_t e,const auto& nodes,const auto& geometry) {
                using T=decltype(tag);
                std::array<Point,T::nodes> velocity;
                std::array<double,T::nodes> previous;
                std::array<PetscInt,T::nodes> ids;
                for(int a=0;a<T::nodes;++a) {
                    const auto n=nodes[a];
                    for(int c=0;c<3;++c)velocity[a][c]=flow[FlowNode::dof(n,c)];
                    previous[a]=reference(n);
                    ids[a]=ids_[n];
                }
                const auto local=flow_heat_element<T>(geometry,velocity,previous,
                    materials[e].density*heat_.specific_heat,heat_.conductivity,heat_.source,dt,heat_.supg,heat_.lump_capacity);
                system.add(T::nodes,ids.data(),local.matrix.data(),local.load.data());
                total[source]+=geometry.volume*heat_.source;
                for(int i=0;i<T::nodes;++i) {
                    weights[nodes[i]].capacity+=local.capacity_weight[i];
                    weights[nodes[i]].advection+=local.advection_weight[i];
                }
                reactions(nodes,local,T::nodes);
            });
            for(const auto& term:faces_) {
                system.add(term.count,term.ids.data(),term.matrix.data(),term.load.data());
                for(PetscInt i=0;i<term.count;++i) {
                    total[natural]+=term.load[i];
                    for(PetscInt j=0;j<term.count;++j)
                        weights[term.nodes[j]].natural-=term.matrix[i*term.count+j];
                }
                reactions(term.nodes,term,term.count);
            }
        });
        system.constrain(fixed_,prescribed_);
        Trial trial;
        try {
            trial.stage=system.solve(config.solver,false);
        } catch(const LinearSolveFailure& failure) {
            throw StepRejected(std::string("Temperature solve failed: ")+failure.what());
        }
        for(std::size_t n=0;n<weights.size();++n) {
            const auto& w=weights[n];
            const auto value=trial.stage.values[n];
            if(transient)total[storage]+=w.capacity*((value-reference(n))/dt);
            total[advection]+=w.advection*value;
            total[natural]+=w.natural*value;
            total[reaction]+=w.reaction*value;
        }
        collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,total.data(),powers,MPI_DOUBLE,MPI_SUM,comm_));
        for(double value:total)if(!std::isfinite(value))throw std::runtime_error("Nonfinite thermal power");
        trial.power={total[storage],total[advection],total[source],total[natural],total[reaction]};
        if(config.time_integration.scheme==TimeScheme::generalized_alpha)
            collective::local_stage(comm_,"Temperature endpoint",[&] {
                trial.next_rate.resize(temperature.size());
                for(std::size_t i=0;i<temperature.size();++i) {
                    double& value=trial.stage.values[i];
                    trial.next_rate[i]=alpha_step?alpha_map.endpoint_rate(temperature[i],history[i],value):
                        (value-temperature[i])/alpha_map.h;
                    if(alpha_step)value=alpha_map.endpoint(temperature[i],value);
                    if(!std::isfinite(value)||!std::isfinite(trial.next_rate[i]))
                        throw std::runtime_error("Nonfinite temperature endpoint or rate");
                }
            });
        return trial;
    }

    void commit(Trial& trial,TimeScheme scheme) {
        if(scheme==TimeScheme::bdf2)history=std::move(temperature);
        if(scheme==TimeScheme::generalized_alpha)history=std::move(trial.next_rate);
        temperature=std::move(trial.stage.values);
    }
};
} // namespace eonsim::fluid_detail
