#include "scalar_material_plan.hpp"
#include <limits>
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
    for(const auto& entry:config.regions) {
        if(!plan.regions.emplace(material_tag(mesh,entry.first),entry.second).second)
            throw std::runtime_error("Duplicate scalar material tag/name");
        plan.isotropic=plan.isotropic&&entry.second.is_isotropic();
    }
    plan.cells.reserve(mesh.cells2.size());
    for(const auto& cell:mesh.cells2) {
        const auto material=plan.regions.find(cell.physical_tag);
        plan.cells.push_back(material==plan.regions.end()?config.diffusivity:material->second);
    }
    return plan;
}

void verify_scalar_material_regions(MPI_Comm comm,const MeshPartition& mesh,const ScalarMaterialPlan& plan) {
    for(const auto& material:plan.regions) {
        int local=0,global=0;
        for(const auto& cell:mesh.cells2)if(cell.physical_tag==material.first)local=1;
        MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);
        if(!global)throw std::runtime_error("Scalar material tag absent from mesh");
    }
}

void append_scalar_material_signature(std::vector<double>& parameters,const ScalarDiffusion2D& fallback,
                                      const ScalarMaterialPlan& plan) {
    const auto append=[&](const ScalarDiffusion2D& material) {
        // +0 and -0 represent the same symmetric tensor, including a scalar kI.
        parameters.insert(parameters.end(),{material.xx(),material.xy()==0?0:material.xy(),material.yy()});
    };
    append(fallback);
    parameters.push_back(static_cast<double>(plan.regions.size()));
    for(const auto& material:plan.regions) {
        parameters.push_back(static_cast<double>(material.first));
        append(material.second);
    }
}

} // namespace eonsim::scalar_detail
