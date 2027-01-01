#include "eonsim/vem_flow_driver.hpp"
#include "vem_yaml.hpp"

namespace eonsim::vem_flow {
using namespace vem_yaml;
Problem read_case(const std::filesystem::path& path) {
    const auto docs=YAML::LoadAllFromFile(path.string());
    if(docs.size()!=1) throw std::runtime_error("Expected one VEM flow case");
    const auto& root=docs.front();
    validate_keys(root,{"model","density","viscosity","points","cells","velocity",
                        "midpoints","force","dt","steps","tolerance","max_iterations"});
    Problem p;
    const auto model=root["model"].as<std::string>();
    if(model!="stokes" && model!="navier_stokes") throw std::runtime_error("Invalid flow model");
    p.convection=model=="navier_stokes";
    p.density=number(root["density"]);
    p.viscosity=number(root["viscosity"]);
    auto count=[](const YAML::Node& a) {
        const auto v=a.as<long long>();
        if(v<=0) throw std::runtime_error("Expected a positive count");
        return static_cast<std::size_t>(v);
    };
    if(root["dt"] || root["steps"]) {
        p.dt=number(root["dt"]);
        p.steps=count(root["steps"]);
        if(!(p.dt>0)) throw std::runtime_error("Expected positive time step");
    }
    if(root["max_iterations"]) p.max_iterations=count(root["max_iterations"]);
    if(root["tolerance"]) p.tolerance=number(root["tolerance"]);
    if(const auto force=root["force"]) {
        row_size(force,2,"force");
        const VemPoint f{number(force[0]),number(force[1])};
        p.force=[f](VemPoint){return f;};
    }
    p.mesh=polygon_mesh(root);
    const auto& x=p.mesh.points;
    const auto geometry=prepare_vem_mesh(p.mesh);
    std::set<std::size_t> required;
    for(const auto& [a,b]:geometry.boundary) required.insert({a,b});
    if(!root["velocity"].IsSequence()) throw std::runtime_error("Expected velocity constraints");
    std::map<VemPoint,VemPoint> trace;
    for(const auto& row:root["velocity"]) {
        row_size(row,3,"velocity");
        const auto i=index(row[0],x.size());
        if(!required.erase(i)) throw std::runtime_error("Duplicate or interior velocity constraint");
        trace.emplace(x[i],VemPoint{number(row[1]),number(row[2])});
    }
    if(!required.empty()) throw std::runtime_error("Missing boundary vertex velocity");
    std::map<VemEdge,VemPoint> mids;
    if(const auto rows=root["midpoints"]) {
        if(!rows.IsSequence()) throw std::runtime_error("Expected edge midpoint velocities");
        for(const auto& row:rows) {
            row_size(row,4,"midpoint");
            const auto i=index(row[0],x.size()),j=index(row[1],x.size());
            const VemEdge edge=std::minmax(i,j);
            if(!geometry.boundary.count(edge) ||
               !mids.emplace(edge,VemPoint{number(row[2]),number(row[3])}).second)
                throw std::runtime_error("Duplicate or interior midpoint constraint");
        }
    }
    for(const auto& edge:geometry.boundary) {
        const auto& a=x[edge.first];
        const auto& b=x[edge.second];
        const auto& u=trace.at(a);
        const auto& v=trace.at(b);
        const auto it=mids.find(edge);
        const VemPoint m=it!=mids.end() ? it->second : VemPoint{(u[0]+v[0])/2,(u[1]+v[1])/2};
        const VemPoint point{a[0]+(b[0]-a[0])/2,a[1]+(b[1]-a[1])/2};
        if(!trace.emplace(point,m).second) throw std::runtime_error("Unresolved VEM boundary midpoint");
    }
    p.boundary=[trace=std::move(trace)](VemPoint x){return trace.at(x);};
    return p;
}
} // namespace eonsim::vem_flow
