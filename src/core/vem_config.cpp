#include "eonsim/vem_problem.hpp"
#include "vem_yaml.hpp"

namespace eonsim {
using namespace vem_yaml;
namespace {
void loads(VemField& p,const YAML::Node& root,std::size_t n,const char* edge_key) {
    if(!root["dirichlet"].IsSequence())throw std::runtime_error("Expected VEM Dirichlet list");
    const auto d=p.components();
    if(const auto source=root["source"]) {
        row_size(source,d,"source");
        for(std::size_t k=0;k<d;++k)p.source[k]=number(source[k]);
    }
    for(const auto& row:root["dirichlet"]) {
        row_size(row,3,"dirichlet");
        const auto key=std::make_pair(index(row[0],n),index(row[1],d));
        if(!p.dirichlet.emplace(key,number(row[2])).second)
            throw std::runtime_error("Duplicate VEM Dirichlet constraint");
    }
    if(const auto edges=root[edge_key]) {
        if(!edges.IsSequence())throw std::runtime_error("Expected VEM edge load list");
        for(const auto& row:edges) {
            row_size(row,2+d,edge_key);
            auto i=index(row[0],n),j=index(row[1],n);
            if(i>j)std::swap(i,j);
            VemPoint value{};
            for(std::size_t k=0;k<d;++k)value[k]=number(row[2+k]);
            if(!p.traction.emplace(VemEdge{i,j},value).second)
                throw std::runtime_error("Duplicate VEM edge load");
        }
    }
}
} // namespace

VemProblem read_vem_problem(const std::filesystem::path& path) {
    const auto docs=YAML::LoadAllFromFile(path.string());
    if(docs.size()!=1||!docs[0].IsMap())throw std::runtime_error("Expected one VEM case mapping");
    const auto& root=docs[0];
    VemProblem problem;
    auto& p=problem.field;
    std::set<std::string> allowed{"model","points","cells","source","dirichlet","traction"};
    const auto model=root["model"].as<std::string>();
    if(model=="poisson") {
        p.conductivity=number(root["conductivity"]);
        allowed.insert("conductivity");
    } else if(model=="plane_stress"||model=="plane_strain") {
        p.model=model=="plane_stress"?VemModel::plane_stress:VemModel::plane_strain;
        p.young=number(root["young"]);
        p.poisson=number(root["poisson"]);
        allowed.insert({"young","poisson"});
    } else throw std::runtime_error("Unknown VEM model: "+model);
    if(p.model==VemModel::plane_stress)allowed.insert("thermal");
    validate_keys(root,allowed);
    problem.mesh=polygon_mesh(root);
    const auto n=problem.mesh.points.size();
    loads(p,root,n,"traction");
    if(const auto thermal=root["thermal"]) {
        validate_keys(thermal,{"conductivity","expansion","reference","dirichlet","flux","source"});
        auto& t=problem.thermal.emplace();
        t.expansion=number(thermal["expansion"]);
        t.reference=number(thermal["reference"]);
        t.heat.conductivity=number(thermal["conductivity"]);
        loads(t.heat,thermal,n,"flux");
    }
    return problem;
}
} // namespace eonsim
