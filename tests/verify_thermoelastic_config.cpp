#include "eonsim/config.hpp"
#include <iostream>
#include <stdexcept>
#include <string>

using namespace eonsim;

namespace {
const std::string common=R"(mesh: cube.msh
output: solid.vtu
thermoelastic:
  young: 100
  poisson: 0.25
  conductivity: 2
  expansion: 0.001
  reference_temperature: 300
  boundaries:
    - {tag: 1, type: displacement, components: [0], value: [0,0,0]}
    - {tag: 2, type: pressure, value: 5}
    - {tag: 3, type: traction, value: [1,2,3]}
)";
const std::string steady=common+R"(  thermal_boundaries:
    - {tag: 1, type: temperature, value: 330}
    - {tag: 2, type: heat_flux, value: -20}
    - {tag: 3, type: convection, value: 290, coefficient: 50}
)";
const std::string transient=common+R"(  mode: transient
  dt: 0.5
  steps: 3
  heat_capacity: 200
  source: 12
)";
Config parse(const std::string& data) { return parse_config("case.yml",data); }
void reject(std::string data,const std::string& key,const std::string& replacement) {
    data.replace(data.find(key),key.size(),replacement);
    try { parse(data); }
    catch(const std::exception&) { return; }
    throw std::runtime_error("Accepted invalid thermoelastic input: "+key+" -> "+replacement);
}
}

int main() {
    const auto s=parse(steady);
    const auto& c=s.thermoelastic;
    if(!s.is(PhysicsModel::thermoelastic)||s.transient()||c.steps!=1||c.dt!=0||c.reference_temperature!=300||
       c.material.expansion!=.001||c.material.conductivity!=2||c.material.source!=0||
       c.boundaries.size()!=3||c.boundaries[0].components!=std::vector<int>{0}||c.boundaries[1].pressure!=5||
       c.thermal_boundaries.size()!=3||c.thermal_boundaries[0].type!=ThermalBoundary::Type::temperature||
       c.thermal_boundaries[1].value!=-20||c.thermal_boundaries[2].coefficient!=50)
        throw std::runtime_error("Steady thermoelastic configuration mismatch");
    const auto t=parse(transient+R"(time: {scheme: be}
solver:
  fields:
    structure: {residual_scale: 2}
    temperature: {residual_scale: 3}
)");
    const auto& h=t.thermoelastic;
    if(!t.transient()||h.dt!=.5||h.steps!=3||h.material.heat_capacity!=200||h.material.source!=12||
       !h.thermal_boundaries.empty()||t.solver.fields.at("temperature").residual_scale!=3)
        throw std::runtime_error("Transient thermoelastic configuration mismatch");

    reject(steady,"reference_temperature: 300","reference_temperature: 0");
    reject(steady,"conductivity: 2","conductivity: -2");
    reject(steady,"expansion: 0.001","expansion: .nan");
    reject(steady,"displacement","velocity");
    reject(steady,"displacement","traction");
    reject(steady,"pressure","follower_pressure");
    reject(steady,"traction,","traction, ramp_time: 0,");
    reject(steady,"value: 330","value: -1");
    reject(steady,"value: -20","value: -20, coefficient: 5");
    reject(steady,"coefficient: 50","coefficient: 0");
    reject(steady,"tag: 2, type: heat_flux","tag: 3, type: heat_flux");
    reject(steady,"thermal_boundaries:","dt: 0.1\n  thermal_boundaries:");
    reject(common+"  thermal_boundaries: [{tag: 2, type: temperature, value: 300}]\n","type: temperature","type: heat_flux");
    reject(transient,"heat_capacity: 200","");
    reject(transient,"steps: 3","steps: 0");
    reject(transient,"dt: 0.5","dt: .inf");
    reject(transient,"source: 12","source: 12\ntime: {scheme: bdf2}");
    reject(transient,"source: 12","source: 12\ntime_control: {}");
    reject(transient,"source: 12","source: 12\nsolver: {fields: {structure: {residual_scale: 1}}}");
    std::cout<<"thermoelastic_config=pass\n";
}
