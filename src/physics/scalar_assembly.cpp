#include "scalar_assembly.hpp"

namespace eonsim::scalar_detail {
namespace {
int boundary_tag(const MeshPartition& mesh,const std::string& name,bool quadratic) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto n=std::stoll(name);
        if(n>0&&n<=std::numeric_limits<int>::max())return static_cast<int>(n);
    }
    int found=0;
    for(const auto& p:mesh.physical_names)if(p.first.first==1&&p.second==name) {
        if(found)throw std::runtime_error(quadratic?"Ambiguous P2 boundary":"Ambiguous physical name: "+name);
        found=p.first.second;
    }
    if(!found)throw std::runtime_error(quadratic?"Unknown P2 boundary":"Unknown physical region: "+name);
    return found;
}
}

ScalarAssemblyPlan prepare_scalar_assembly(MPI_Comm comm,const ScalarSpace2D& space,
                                            const Scalar2DConfig& config) {
    ScalarAssemblyPlan plan;const auto& mesh=space.mesh();
    bool positive_reaction=false,positive_robin=false;
    local_stage(comm,space.quadratic()?"P2 geometry":"Scalar geometry",[&] {
        bool anchored=false;
        for(const auto& bc:config.boundaries) {
            const int tag=boundary_tag(mesh,bc.region,space.quadratic());
            if(!plan.boundaries.emplace(tag,bc).second)
                throw std::runtime_error(space.quadratic()?"Duplicate P2 boundary":"Duplicate scalar boundary tag/name");
            // A prescribed Robin table may disable the sink at t=0. Only the
            // actual validated initial trace values may then anchor a steady solve.
            const bool timed_robin=bc.type==ScalarBoundary::Type::robin&&static_cast<bool>(bc.robin_coefficient.time_series());
            anchored|=bc.type==ScalarBoundary::Type::dirichlet||
                      (bc.type==ScalarBoundary::Type::robin&&!timed_robin);
            plan.affine_robin|=bc.type==ScalarBoundary::Type::robin&&!bc.robin_coefficient.is_constant();
            plan.time_robin|=timed_robin;
        }
        plan.nullspace=!config.transient&&!anchored;
        plan.materials=prepare_scalar_materials(mesh,config);
        std::map<std::array<LocalId,2>,std::pair<std::size_t,int>> edge_cell;
        plan.cells.reserve(space.cell_count());
        for(std::size_t ci=0;ci<space.cell_count();++ci) {
            const auto& cell=mesh.cells2[ci];ScalarAssemblyCell data;
            for(int a=0;a<cell.vertices;++a)data.xyz[a]=mesh.nodes.at(cell.nodes[a]).position;
            data.quadrature=make_scalar_cell_quadrature(data.xyz,space.cell_spec(ci));
            const auto& diffusivity=plan.materials.cells[ci];
            const auto& capacity=plan.materials.cell_capacities[ci];
            const auto& reaction=plan.materials.cell_reactions[ci];
            const bool timed_steady_reaction=!config.transient&&static_cast<bool>(reaction.time_series());
            const double initial_reaction_factor=timed_steady_reaction?reaction.time_factor(0):1;
            if(!config.manufactured.empty()&&!diffusivity.is_constant()) {
                data.diffusion_divergence=diffusivity.divergence();
                for(double derivative:data.diffusion_divergence)if(!std::isfinite(derivative))
                    throw std::runtime_error("Scalar diffusivity divergence must be finite for manufactured forcing");
            }
            // Physical affine c reaches its extrema at these geometry vertices:
            // Tri3 is affine and valid Q1 uses nonnegative geometry shape values.
            // Checking only interior Gauss points would miss a nonpositive corner.
            for(int a=0;a<cell.vertices;++a) {
                // The SPD cone is convex. An affine physical tensor is a convex
                // combination of its vertex tensors on Tri3 and valid Q1 maps;
                // P2 changes the field basis, not this three-vertex geometry.
                try {(void)diffusivity.evaluate(data.xyz[a][0],data.xyz[a][1]);}
                catch(const std::exception& error) {
                    throw std::runtime_error(std::string("Scalar diffusivity must be positive definite and finite at every cell vertex: ")+error.what());
                }
                const double value=capacity.evaluate(data.xyz[a][0],data.xyz[a][1]);
                if(!(value>0)||!std::isfinite(value))
                    throw std::runtime_error("Scalar capacity must be positive and finite at every cell vertex");
                // The same closed-cell support argument applies to affine r,
                // but zero is valid, including on an entire boundary edge.
                const double sink=reaction.evaluate(data.xyz[a][0],data.xyz[a][1]);
                if(!(sink>=0)||!std::isfinite(sink))
                    throw std::runtime_error("Scalar reaction must be nonnegative and finite at every cell vertex");
                if(timed_steady_reaction) {
                    const double initial_sink=sink*initial_reaction_factor;
                    if(!(initial_sink>=0)||!std::isfinite(initial_sink))
                        throw std::runtime_error("Scalar reaction must be nonnegative and finite at time zero");
                }
            }
            for(std::size_t qi=0;qi<data.quadrature.points.size();++qi) {
                const auto& point=data.quadrature.points[qi];
                try {data.diffusivities[qi]=diffusivity.evaluate(point.position[0],point.position[1]);}
                catch(const std::exception& error) {
                    throw std::runtime_error(std::string("Scalar diffusivity must be positive definite and finite at quadrature points: ")+error.what());
                }
                const double value=capacity.evaluate(point.position[0],point.position[1]);
                if(!(value>0)||!std::isfinite(value))
                    throw std::runtime_error("Scalar capacity must be positive and finite at quadrature points");
                data.capacities[qi]=value;
                const double sink=reaction.evaluate(point.position[0],point.position[1]);
                if(!(sink>=0)||!std::isfinite(sink))
                    throw std::runtime_error("Scalar reaction must be nonnegative and finite at quadrature points");
                data.reactions[qi]=sink;
                if(!config.transient) {
                    const double initial_sink=timed_steady_reaction?sink*initial_reaction_factor:sink;
                    if(!(initial_sink>=0)||!std::isfinite(initial_sink))
                        throw std::runtime_error("Scalar reaction must be nonnegative and finite at time zero");
                    positive_reaction|=initial_sink>0;
                }
            }
            const auto dofs=space.cell_dofs(ci);
            for(std::size_t i=0;i<dofs.size();++i)data.ids[i]=space.algebra_id(dofs[i]);
            for(int a=0;a<cell.vertices;++a) {
                std::array<LocalId,2> edge{cell.nodes[a],cell.nodes[(a+1)%cell.vertices]};
                std::sort(edge.begin(),edge.end());edge_cell[edge]={ci,a};
            }
            plan.cells.push_back(std::move(data));
        }
        plan.traces.reserve(space.boundary_count());
        for(std::size_t ei=0;ei<space.boundary_count();++ei) {
            const auto& edge=mesh.edges[ei];ScalarAssemblyBoundary data;data.tag=edge.physical_tag;
            if(!plan.boundaries.count(data.tag))
                throw std::runtime_error(space.quadratic()?"Missing P2 boundary condition":"Every scalar exterior edge requires a boundary condition");
            auto key=edge.nodes;std::sort(key.begin(),key.end());
            const auto adjacent=edge_cell.at(key);data.cell=adjacent.first;data.local_edge=adjacent.second;
            data.endpoints={mesh.nodes[edge.nodes[0]].position,mesh.nodes[edge.nodes[1]].position};
            data.quadrature=make_scalar_boundary_quadrature(data.endpoints,space.cell_spec(data.cell));
            const auto& diffusivity=plan.materials.cells[data.cell];
            const auto& bc=plan.boundaries.at(data.tag);
            const bool timed_steady_robin=!config.transient&&bc.type==ScalarBoundary::Type::robin&&
                                          static_cast<bool>(bc.robin_coefficient.time_series());
            const double initial_robin_factor=timed_steady_robin?bc.robin_coefficient.time_factor(0):1;
            if(bc.type==ScalarBoundary::Type::robin) {
                // Physical affine alpha on a straight edge is a convex
                // combination of its endpoint values, independent of the
                // P1/P2 trace basis. Interior Gauss points alone miss a bad end.
                for(const auto& endpoint:data.endpoints) {
                    const double value=bc.robin_coefficient.evaluate(endpoint[0],endpoint[1]);
                    if(!(value>0)||!std::isfinite(value))
                        throw std::runtime_error("Scalar Robin coefficient must be positive and finite at every boundary endpoint");
                    if(timed_steady_robin) {
                        const double initial_value=value*initial_robin_factor;
                        if(!(initial_value>=0)||!std::isfinite(initial_value))
                            throw std::runtime_error("Scalar Robin coefficient must be nonnegative and finite at time zero");
                    }
                }
            }
            for(std::size_t qi=0;qi<data.quadrature.points.size();++qi) {
                const auto& point=data.quadrature.points[qi];
                try {data.diffusivities[qi]=diffusivity.evaluate(point.position[0],point.position[1]);}
                catch(const std::exception& error) {
                    throw std::runtime_error(std::string("Scalar diffusivity must be positive definite and finite at boundary quadrature points: ")+error.what());
                }
                if(bc.type==ScalarBoundary::Type::robin) {
                    const double value=bc.robin_coefficient.evaluate(point.position[0],point.position[1]);
                    if(!(value>0)||!std::isfinite(value))
                        throw std::runtime_error("Scalar Robin coefficient must be positive and finite at boundary quadrature points");
                    data.robin_coefficients[qi]=value;
                    if(!config.transient) {
                        const double initial_value=timed_steady_robin?value*initial_robin_factor:value;
                        if(!(initial_value>=0)||!std::isfinite(initial_value))
                            throw std::runtime_error("Scalar Robin coefficient must be nonnegative and finite at time zero");
                        positive_robin|=initial_value>0;
                    }
                }
            }
            const auto dofs=space.boundary_dofs(ei);
            for(std::size_t i=0;i<dofs.size();++i)data.ids[i]=space.algebra_id(dofs[i]);
            plan.traces.push_back(std::move(data));
        }

    });
    // All ranks use the same sorted configured tags, including locally empty
    // regions. These collectives must stay outside the local preparation stage.
    for(const auto& bc:plan.boundaries) {
        int found=0,all=0;
        for(const auto& edge:mesh.edges)found|=edge.physical_tag==bc.first;
        MPI_Allreduce(&found,&all,1,MPI_INT,MPI_MAX,comm);
        if(!all)throw std::runtime_error(space.quadratic()?"P2 boundary absent from mesh":"Scalar boundary tag absent from mesh");
    }
    verify_scalar_material_regions(comm,mesh,plan.materials);
    if(plan.nullspace&&(plan.time_robin||plan.materials.time_reaction||plan.materials.affine_reaction||
                       config.reaction.constant()>0||!config.reaction_regions.empty())) {
        // A positive fallback can be overridden by zero on every actual cell.
        // Conversely a reacting region may exist on only one rank. Decide from
        // the distributed physical coefficients, never the local configuration.
        // Inspect validated t=0 operator values, not future table values or the
        // unscaled spatial base. Transient mass already anchors the transient case.
        int local=positive_reaction||positive_robin,global=0;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
        plan.nullspace=global==0;
    }
    // Validate local exterior geometry everywhere before consulting owned-node
    // tags: an endpoint may be owned by a rank without that exterior edge.
    local_stage(comm,space.quadratic()?"P2 constraints":"Scalar constraints",[&] {
        for(std::size_t i=0;i<space.owned_size();++i) {
            ScalarDirichletDof dof;dof.local=i;
            for(int tag:space.boundary_tags(i))if(plan.boundaries.at(tag).type==ScalarBoundary::Type::dirichlet)
                dof.tags.push_back(tag);
            if(!dof.tags.empty()) {
                plan.dirichlet.push_back(std::move(dof));plan.fixed.push_back(space.algebra_id(i));
            }
        }
    });
    return plan;
}

ScalarAssemblyWorkspace::ScalarAssemblyWorkspace(const ScalarAssemblyPlan& plan)
    :values(plan.fixed.size()) {
    if(plan.materials.time_reaction)reactions.resize(plan.cells.size());
    contributions.reserve(plan.cells.size()+plan.traces.size());
    for(const auto& cell:plan.cells)contributions.emplace_back(cell.quadrature.dofs);
    for(const auto& trace:plan.traces)if(plan.boundaries.at(trace.tag).type!=ScalarBoundary::Type::dirichlet)
        contributions.emplace_back(trace.quadrature.dofs);
}

void insert_scalar_assembly(LinearSystem& system,const ScalarAssemblyPlan& plan,
                            const ScalarAssemblyWorkspace& workspace) {
    std::size_t slot=0;
    auto insert=[&](const auto& data) {
        const auto& item=workspace.contributions[slot++];
        system.add(item.dofs,data.ids.data(),item.matrix.data(),item.rhs.data());
    };
    for(const auto& cell:plan.cells)insert(cell);
    for(const auto& trace:plan.traces)if(plan.boundaries.at(trace.tag).type!=ScalarBoundary::Type::dirichlet)insert(trace);
    system.constrain(plan.fixed,workspace.values);
    if(plan.nullspace)system.constant_nullspace(1e-11);
}

} // namespace eonsim::scalar_detail
