#include "eonsim/vem_problem.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>

namespace eonsim {
namespace {
void row_size(const YAML::Node& row,std::size_t n,const char* field) {
    if(!row.IsSequence()||row.size()!=n)
        throw std::runtime_error(std::string("Invalid VEM ")+field+" row, expected "+std::to_string(n)+" entries");
}

double number(const YAML::Node& node) {
    const double x=node.as<double>();
    if(!std::isfinite(x))throw std::runtime_error("Non-finite VEM input");
    return x;
}

std::size_t index(const YAML::Node& node,std::size_t size) {
    const auto i=node.as<long long>();
    if(i<0||static_cast<std::size_t>(i)>=size)throw std::runtime_error("VEM index out of bounds");
    return static_cast<std::size_t>(i);
}

void validate_keys(const YAML::Node& root,std::set<std::string> allowed) {
    if(!root.IsMap())throw std::runtime_error("Expected a VEM mapping");
    for(const auto& kv:root) {
        const auto name=kv.first.as<std::string>();
        if(!allowed.erase(name))throw std::runtime_error("Unknown or duplicate VEM key: "+name);
    }
}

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
    for(const char* key:{"points","cells"})
        if(!root[key].IsSequence())throw std::runtime_error(std::string("Expected VEM sequence: ")+key);
    auto& mesh=problem.mesh;
    for(const auto& row:root["points"]) {
        row_size(row,2,"points");
        mesh.points.push_back({number(row[0]),number(row[1])});
    }
    const auto n=mesh.points.size();
    for(const auto& row:root["cells"]) {
        if(!row.IsSequence()||row.size()<3)throw std::runtime_error("Expected VEM polygon connectivity");
        auto& cell=mesh.cells.emplace_back();
        for(const auto& id:row)cell.push_back(index(id,n));
    }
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
