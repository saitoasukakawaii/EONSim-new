#include "scalar_material_plan.hpp"
#include <limits>
#include <set>
#include <stdexcept>

namespace eonsim::scalar_detail {
namespace {
int material_tag(const MeshPartition& mesh,const std::string& name) {
    if(!name.empty()&&name.find_first_not_of("0123456789")==std::string::npos) {
        const auto tag=std::stoll(name);
        if(tag>0&&tag<=std::numeric_limits<int>::max())return static_cast<int>(tag);
    }
    int found=0;
    for(const auto& entry:mesh.physical_names)if(entry.first.first==2&&entry.second==name) {
        if(found)throw std::runtime_error("Ambiguous physical name: "+name);
        found=entry.first.second;
    }
    if(!found)throw std::runtime_error("Unknown physical region: "+name);
    return found;
}
}

ScalarMaterialPlan prepare_scalar_materials(const MeshPartition& mesh,const Scalar2DConfig& config) {
    ScalarMaterialPlan plan;
    plan.isotropic=config.diffusivity.is_isotropic();
    plan.affine_diffusion=!config.diffusivity.is_constant();
    for(const auto& entry:config.regions) {
        if(!plan.regions.emplace(material_tag(mesh,entry.first),entry.second).second)
            throw std::runtime_error("Duplicate scalar material tag/name");
        plan.isotropic=plan.isotropic&&entry.second.is_isotropic();
        plan.affine_diffusion=plan.affine_diffusion||!entry.second.is_constant();
    }
    plan.affine_capacity=!config.capacity.is_constant();
    for(const auto& entry:config.capacity_regions) {
        if(!plan.capacity_regions.emplace(material_tag(mesh,entry.first),entry.second).second)
            throw std::runtime_error("Duplicate scalar capacity tag/name");
        plan.affine_capacity=plan.affine_capacity||!entry.second.is_constant();
    }
    plan.affine_reaction=!config.reaction.is_constant();
    plan.time_reaction=config.has_time_reaction();
    for(const auto& entry:config.reaction_regions) {
        if(!plan.reaction_regions.emplace(material_tag(mesh,entry.first),entry.second).second)
            throw std::runtime_error("Duplicate scalar reaction tag/name");
        plan.affine_reaction=plan.affine_reaction||!entry.second.is_constant();
    }
    for(const auto& entry:config.source_regions) {
        if(!plan.source_regions.emplace(material_tag(mesh,entry.first),entry.second).second)
            throw std::runtime_error("Duplicate scalar source tag/name");
    }
    plan.cells.reserve(mesh.cells2.size());
    plan.cell_capacities.reserve(mesh.cells2.size());
    plan.cell_reactions.reserve(mesh.cells2.size());
    // Preserve the uniform-source path without per-cell function storage.
    if(!plan.source_regions.empty())plan.cell_sources.reserve(mesh.cells2.size());
    for(const auto& cell:mesh.cells2) {
        const auto material=plan.regions.find(cell.physical_tag);
        plan.cells.push_back(material==plan.regions.end()?config.diffusivity:material->second);
        const auto capacity=plan.capacity_regions.find(cell.physical_tag);
        plan.cell_capacities.push_back(capacity==plan.capacity_regions.end()?config.capacity:capacity->second);
        const auto reaction=plan.reaction_regions.find(cell.physical_tag);
        plan.cell_reactions.push_back(reaction==plan.reaction_regions.end()?config.reaction:reaction->second);
        if(!plan.source_regions.empty()) {
            const auto source=plan.source_regions.find(cell.physical_tag);
            plan.cell_sources.push_back(source==plan.source_regions.end()?config.source:source->second);
        }
    }
    return plan;
}

void verify_scalar_material_regions(MPI_Comm comm,const MeshPartition& mesh,const ScalarMaterialPlan& plan) {
    std::set<int> tags;
    for(const auto& material:plan.regions)tags.insert(material.first);
    for(const auto& capacity:plan.capacity_regions)tags.insert(capacity.first);
    for(const auto& reaction:plan.reaction_regions)tags.insert(reaction.first);
    for(const auto& source:plan.source_regions)tags.insert(source.first);
    for(int tag:tags) {
        int local=0,global=0;
        for(const auto& cell:mesh.cells2)if(cell.physical_tag==tag)local=1;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
        if(!global)throw std::runtime_error(plan.regions.count(tag)?"Scalar material tag absent from mesh":
            (plan.capacity_regions.count(tag)?"Scalar capacity tag absent from mesh":
            (plan.reaction_regions.count(tag)?"Scalar reaction tag absent from mesh":"Scalar source tag absent from mesh")));
    }
}

void append_scalar_material_signature(std::vector<double>& parameters,const ScalarDiffusionLaw2D& fallback,
                                      const ScalarMaterialPlan& plan) {
    const auto append=[&](const ScalarDiffusionLaw2D& material) {
        // Construction canonicalizes signed zeros without altering the old order.
        parameters.insert(parameters.end(),material.constant().begin(),material.constant().end());
    };
    append(fallback);
    parameters.push_back(static_cast<double>(plan.regions.size()));
    for(const auto& material:plan.regions) {
        parameters.push_back(static_cast<double>(material.first));
        append(material.second);
    }
}

void append_scalar_affine_diffusion_signature(std::vector<double>& parameters,const ScalarDiffusionLaw2D& fallback,
                                              const ScalarMaterialPlan& plan) {
    const auto append=[&](const ScalarDiffusionLaw2D& material) {
        parameters.insert(parameters.end(),material.constant().begin(),material.constant().end());
        for(const auto& derivative:material.gradient())
            parameters.insert(parameters.end(),derivative.begin(),derivative.end());
    };
    append(fallback);
    parameters.push_back(static_cast<double>(plan.regions.size()));
    for(const auto& material:plan.regions) {
        parameters.push_back(static_cast<double>(material.first));
        append(material.second);
    }
}

void append_scalar_capacity_signature(std::vector<double>& parameters,const ScalarCapacity2D& fallback,
                                      const ScalarMaterialPlan& plan) {
    parameters.push_back(fallback.constant());
    parameters.push_back(static_cast<double>(plan.capacity_regions.size()));
    for(const auto& capacity:plan.capacity_regions)
        parameters.insert(parameters.end(),{static_cast<double>(capacity.first),capacity.second.constant()});
}

void append_scalar_affine_capacity_signature(std::vector<double>& parameters,const ScalarCapacity2D& fallback,
                                             const ScalarMaterialPlan& plan) {
    const auto append=[&](const ScalarCapacity2D& capacity) {
        parameters.insert(parameters.end(),{capacity.constant(),capacity.gradient()[0],capacity.gradient()[1]});
    };
    append(fallback);
    parameters.push_back(static_cast<double>(plan.capacity_regions.size()));
    for(const auto& capacity:plan.capacity_regions) {
        parameters.push_back(static_cast<double>(capacity.first));
        append(capacity.second);
    }
}

void append_scalar_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                      const ScalarMaterialPlan& plan) {
    parameters.push_back(fallback.constant());
    parameters.push_back(static_cast<double>(plan.reaction_regions.size()));
    for(const auto& reaction:plan.reaction_regions)
        parameters.insert(parameters.end(),{static_cast<double>(reaction.first),reaction.second.constant()});
}

void append_scalar_affine_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                             const ScalarMaterialPlan& plan) {
    const auto append=[&](const ScalarReaction2D& reaction) {
        parameters.insert(parameters.end(),{reaction.constant(),reaction.gradient()[0],reaction.gradient()[1]});
    };
    append(fallback);
    parameters.push_back(static_cast<double>(plan.reaction_regions.size()));
    for(const auto& reaction:plan.reaction_regions) {
        parameters.push_back(static_cast<double>(reaction.first));
        append(reaction.second);
    }
}

void append_scalar_time_reaction_signature(std::vector<double>& parameters,const ScalarReaction2D& fallback,
                                           const ScalarMaterialPlan& plan) {
    append_scalar_affine_reaction_signature(parameters,fallback,plan);
    const auto append=[&](const ScalarReaction2D& reaction) {
        const auto& samples=reaction.time_series();
        parameters.push_back(samples?samples->size():0);
        if(samples)for(const auto& sample:*samples)
            parameters.insert(parameters.end(),sample.begin(),sample.end());
    };
    append(fallback);
    for(const auto& reaction:plan.reaction_regions)append(reaction.second);
}

} // namespace eonsim::scalar_detail
