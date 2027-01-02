#include "eonsim/config.hpp"
#include "eonsim/meshopt_kernels.hpp"

#include <yaml-cpp/yaml.h>
#include <cmath>
#include <algorithm>
#include <map>
#include <fstream>
#include <sstream>
#include <set>
#include <stdexcept>
#include <string>

namespace eonsim {
namespace {
double read_grad_div_viscosity(const YAML::Node& physics,const char* location) {
    const auto node=physics["grad_div_viscosity"];
    const double value=node?node.as<double>():0.;
    if(!std::isfinite(value)||value<0)
        throw std::runtime_error(std::string(location)+".grad_div_viscosity must be finite and nonnegative");
    return value;
}
void keys(const YAML::Node& node, std::initializer_list<const char*> allowed,
          const std::string& location)
{
    if (!node.IsMap()) throw std::runtime_error(location + " must be a YAML mapping");
    std::set<std::string> names;
    for (const auto* name : allowed) names.insert(name);
    std::set<std::string> seen;
    for (const auto& entry : node) {
        const auto key = entry.first.as<std::string>();
        if (!names.count(key)) throw std::runtime_error("Unknown key: " + location + "." + key);
        if (!seen.insert(key).second) throw std::runtime_error("Duplicate key: " + location + "." + key);
    }
}
// Scalar viscosity remains the default grammar. Variable laws also supply a
// high-shear reference for code that needs a scalar (e.g. preconditioning).
double read_viscosity(const YAML::Node& node,const std::string& location,Rheology& law)
{
    if(node&&node.IsScalar()) return node.as<double>();
    if(!node||!node.IsMap()||!node["model"]||!node["model"].IsScalar())
        throw std::runtime_error(location+" requires a scalar or a mapping with model");
    const auto model=node["model"].as<std::string>();
    const auto number=[&](const char* name) {
        const auto value=node[name];
        if(!value||!value.IsScalar()) throw std::runtime_error(location+"."+name+" requires a number");
        return value.as<double>();
    };
    double mu;
    if(model=="constant") {
        keys(node,{"model","value"},location);
        mu=number("value");
    } else if(model=="carreau_yasuda") {
        keys(node,{"model","mu0","mu_inf","lambda","a","n"},location);
        law.model=ViscosityModel::carreau_yasuda;
        law.mu0=number("mu0");
        law.mu_inf=number("mu_inf");
        law.lambda=number("lambda");
        law.a=number("a");
        law.n=number("n");
        mu=law.mu_inf;
    } else if(model=="casson") {
        keys(node,{"model","asymptotic_viscosity","yield_stress","shear_threshold"},location);
        law.model=ViscosityModel::casson;
        law.asymptotic_viscosity=number("asymptotic_viscosity");
        law.yield_stress=number("yield_stress");
        if(node["shear_threshold"]) law.shear_threshold=number("shear_threshold");
        mu=law.asymptotic_viscosity*law.asymptotic_viscosity;
    } else throw std::runtime_error("Unknown "+location+".model: "+model);
    validate_rheology(law,mu);
    return mu;
}
Space3::Vector<double> vector3(const YAML::Node& node,const std::string& location)
{
    if(!node.IsSequence()||node.size()!=Space3::dimension) throw std::runtime_error(location+" requires three components");
    Space3::Vector<double> v{};
    for(int d=0;d<Space3::dimension;++d) {
        v[d]=node[d].as<double>();
        if(!std::isfinite(v[d])) throw std::runtime_error(location+" must be finite");
    }
    return v;
}
// Standalone solids, each tagged region and the elastic FSI wall use the
// same material grammar. An omitted law retains the local linear default.
SolidLaw read_solid_material(const YAML::Node& node,const std::string& location,SolidCoefficients& c)
{
    static const std::map<std::string,SolidLaw> laws{
        {"linear",SolidLaw::linear},{"neo_hookean",SolidLaw::neo_hookean},
        {"nhk_m94",SolidLaw::nhk_m94},{"nhk_st91",SolidLaw::nhk_st91},{"nhk_quad",SolidLaw::nhk_quad},
        {"stvk",SolidLaw::stvk},{"modified_stvk",SolidLaw::modified_stvk},
        {"mooney_rivlin",SolidLaw::mooney_rivlin},{"hgo",SolidLaw::hgo},{"hgo_ma",SolidLaw::hgo_ma},
        {"guccione",SolidLaw::guccione},{"ho",SolidLaw::ho},{"ho_ma",SolidLaw::ho_ma}
    };
    const auto name=node["material"]?node["material"].as<std::string>():"linear";
    const auto found=laws.find(name);
    if(found==laws.end()) throw std::runtime_error("Unknown "+location+" material: "+name);
    const auto law=found->second;
    const auto p=node["material_parameters"];
    const auto where=location+".material_parameters";
    if(!uses_solid_coefficients(law)) {
        if(p) throw std::runtime_error(name+" does not accept "+where);
        return law;
    }
    if(!p||!p.IsMap()) throw std::runtime_error(name+" requires a "+where+" mapping");
    const auto number=[&](const char* key) {
        const auto value=p[key];
        if(!value||!value.IsScalar()) throw std::runtime_error(where+"."+key+" requires a number");
        return value.as<double>();
    };
    switch(law) {
    case SolidLaw::mooney_rivlin:
        keys(p,{"volume","c1","c2"},where);
        c.c1=number("c1"); c.c2=number("c2");
        break;
    case SolidLaw::hgo:
    case SolidLaw::hgo_ma:
        keys(p,{"volume","fiber","sheet","a4","b4","a6","b6","kappa"},where);
        c.a4=number("a4"); c.b4=number("b4"); c.a6=number("a6"); c.b6=number("b6");
        c.kappa=number("kappa");
        break;
    case SolidLaw::guccione:
        keys(p,{"volume","fiber","sheet","c","bf","bs","bfs"},where);
        c.c=number("c"); c.bf=number("bf"); c.bs=number("bs"); c.bfs=number("bfs");
        break;
    case SolidLaw::ho:
    case SolidLaw::ho_ma:
        keys(p,{"volume","fiber","sheet","a","b","a4f","b4f","a4s","b4s","afs","bfs","k"},where);
        c.a=number("a"); c.b=number("b");
        c.a4f=number("a4f"); c.b4f=number("b4f"); c.a4s=number("a4s"); c.b4s=number("b4s");
        c.afs=number("afs"); c.bfs=number("bfs"); c.k=number("k");
        break;
    default: throw std::logic_error("Missing solid material parser");
    }
    if(law!=SolidLaw::mooney_rivlin) {
        if(!p["fiber"]||!p["sheet"]) throw std::runtime_error(where+" requires fiber and sheet");
        c.fiber=vector3(p["fiber"],where+".fiber");
        c.sheet=vector3(p["sheet"],where+".sheet");
    }
    if(const auto volume=p["volume"]) {
        const auto type=volume.as<std::string>();
        if(type=="st91") c.volume=VolumeLaw::st91;
        else if(type=="m94") c.volume=VolumeLaw::m94;
        else if(type=="quad") c.volume=VolumeLaw::quad;
        else throw std::runtime_error(where+".volume requires st91, m94 or quad");
    }
    try { validate_solid_coefficients(law,c); }
    catch(const std::invalid_argument& error) {
        throw std::runtime_error(where+": "+error.what());
    }
    return law;
}
template<std::size_t N> std::array<double,N> static_polynomial(const YAML::Node& node,const std::string& location) {
    std::array<double,N> values{};
    if(node.IsScalar())values[0]=node.as<double>();
    else {
        keys(node,{"polynomial"},location);
        const auto coefficients=node["polynomial"];
        if(!coefficients.IsSequence()||coefficients.size()!=N)
            throw std::runtime_error(location+".polynomial requires "+std::to_string(N)+" coefficients");
        for(std::size_t i=0;i<N;++i)values[i]=coefficients[i].as<double>();
    }
    for(double value:values)if(!std::isfinite(value))throw std::runtime_error(location+" coefficients must be finite");
    return values;
}
std::vector<ScalarBoundary3D> read_boundaries3d(const YAML::Node& data,const std::string& location,
                                               bool manufactured=false) {
    if(!data||!data.IsSequence()||!data.size())throw std::runtime_error(location+" must be nonempty");
    std::vector<ScalarBoundary3D> result;
    std::set<std::string> seen;
    for(const auto& b:data) {
        keys(b,{"region","type","value","coefficient"},location);
        if(!b["region"]||!b["region"].IsScalar()||!b["type"]||!b["type"].IsScalar())
            throw std::runtime_error(location+" requires a region and a type");
        ScalarBoundary3D bc;
        bc.region=b["region"].as<std::string>();
        if(bc.region.empty()||!seen.insert(bc.region).second)
            throw std::runtime_error("Duplicate or empty scalar3d boundary region in "+location);
        const auto type=b["type"].as<std::string>();
        if(type=="neumann")bc.type=ScalarBoundary3D::Type::neumann;
        else if(type=="robin")bc.type=ScalarBoundary3D::Type::robin;
        else if(type!="dirichlet")throw std::runtime_error("Unknown scalar3d boundary type in "+location);
        if(bc.type==ScalarBoundary3D::Type::robin) {
            if(b["coefficient"])bc.coefficient=b["coefficient"].as<double>();
            if(!(bc.coefficient>0)||!std::isfinite(bc.coefficient))
                throw std::runtime_error("scalar3d Robin coefficient must be positive and finite in "+location);
        } else if(b["coefficient"])throw std::runtime_error("scalar3d coefficient requires Robin boundary in "+location);
        if(!manufactured) {
            if(!b["value"])throw std::runtime_error(location+" requires a value");
            bc.value.polynomial=static_polynomial<10>(b["value"],location+".value");
        } else if(b["value"])throw std::runtime_error("Manufactured scalar3d supplies boundary values");
        result.push_back(bc);
    }
    return result;
}
HeatMass3DConfig read_heat_mass3d(const YAML::Node& f) {
    keys(f,{"mode","heat_capacity","conductivity","diffusivity","velocity","rate","heat_release",
            "equilibrium_slope","equilibrium_offset","heat_source","mass_source","dt","steps",
            "initial_temperature","initial_concentration","temperature_boundaries","concentration_boundaries"},
         "heat_mass3d");
    HeatMass3DConfig c;
    const auto positive=[&](const char* key) {
        const auto field=f[key];
        if(!field||!field.IsScalar())throw std::runtime_error(std::string("heat_mass3d requires ")+key);
        const double value=field.as<double>();
        if(!(value>0)||!std::isfinite(value))
            throw std::runtime_error(std::string("heat_mass3d.")+key+" must be positive and finite");
        return value;
    };
    c.heat_capacity=positive("heat_capacity");
    c.conductivity=positive("conductivity");
    c.diffusivity=positive("diffusivity");
    if(f["velocity"])c.velocity=vector3(f["velocity"],"heat_mass3d.velocity");
    if(f["rate"])c.rate=f["rate"].as<double>();
    if(f["heat_release"])c.heat_release=f["heat_release"].as<double>();
    if(f["equilibrium_slope"])c.equilibrium_slope=f["equilibrium_slope"].as<double>();
    if(f["equilibrium_offset"])c.equilibrium_offset=f["equilibrium_offset"].as<double>();
    if(!std::isfinite(c.rate)||c.rate<0||!std::isfinite(c.heat_release)||c.heat_release<0||
       !std::isfinite(c.equilibrium_slope)||c.equilibrium_slope<0||!std::isfinite(c.equilibrium_offset))
        throw std::runtime_error("heat_mass3d requires finite reaction parameters and nonnegative rate, heat_release and equilibrium_slope");
    if(f["heat_source"])c.heat_source.polynomial=static_polynomial<10>(f["heat_source"],"heat_mass3d.heat_source");
    if(f["mass_source"])c.mass_source.polynomial=static_polynomial<10>(f["mass_source"],"heat_mass3d.mass_source");
    const auto mode=f["mode"]?f["mode"].as<std::string>():"steady";
    if(mode!="steady"&&mode!="transient")throw std::runtime_error("heat_mass3d.mode must be steady or transient");
    c.transient=mode=="transient";
    if(c.transient) {
        c.dt=positive("dt");
        if(!f["steps"]||!f["initial_temperature"]||!f["initial_concentration"])
            throw std::runtime_error("Transient heat_mass3d requires steps, initial_temperature and initial_concentration");
        c.steps=f["steps"].as<int>();
        if(c.steps<=0||!std::isfinite(c.steps*c.dt)||!std::isfinite(1/c.dt))
            throw std::runtime_error("Invalid heat_mass3d steps or time range");
        c.initial_temperature.polynomial=static_polynomial<10>(f["initial_temperature"],"heat_mass3d.initial_temperature");
        c.initial_concentration.polynomial=static_polynomial<10>(f["initial_concentration"],"heat_mass3d.initial_concentration");
    } else if(f["dt"]||f["steps"]||f["initial_temperature"]||f["initial_concentration"]) {
        throw std::runtime_error("heat_mass3d time steps and initial fields require transient mode");
    }
    c.temperature_boundaries=read_boundaries3d(f["temperature_boundaries"],"heat_mass3d.temperature_boundaries");
    c.concentration_boundaries=read_boundaries3d(f["concentration_boundaries"],"heat_mass3d.concentration_boundaries");
    return c;
}
std::shared_ptr<const ScalarTimeSeries> read_scalar_time_series(const YAML::Node& samples,
                                                              const std::string& location,bool nonnegative=false) {
    if(!samples.IsSequence()||samples.size()<2)
        throw std::runtime_error(location+" time_series requires at least two [time, factor] samples");
    ScalarTimeSeries data;
    data.reserve(samples.size());
    for(const auto& sample:samples) {
        if(!sample.IsSequence()||sample.size()!=2||!sample[0].IsScalar()||!sample[1].IsScalar())
            throw std::runtime_error(location+" time_series samples require two finite numbers");
        const double time=sample[0].as<double>(),factor=sample[1].as<double>();
        if(!std::isfinite(time)||!std::isfinite(factor))
            throw std::runtime_error(location+" time_series samples must be finite");
        if(data.empty()?time!=0:time<=data.back()[0])
            throw std::runtime_error(location+" time_series must start at zero with strictly increasing times");
        if(nonnegative&&factor<0)
            throw std::runtime_error(location+" time_series factors must be nonnegative");
        data.push_back({time==0?0:time,factor==0?0:factor});
    }
    return std::make_shared<const ScalarTimeSeries>(std::move(data));
}

ScalarFunction scalar_function(const YAML::Node& node,const std::string& location) {
    ScalarFunction f;
    if(node.IsScalar()) f.polynomial[0]=node.as<double>();
    else {
        keys(node,{"polynomial","rate","time_series"},location);
        const auto p=node["polynomial"];
        if(!p.IsSequence()||(p.size()!=6&&p.size()!=10))
            throw std::runtime_error(location+" requires six or ten polynomial coefficients");
        for(int i=0;i<6;++i) f.polynomial[i]=p[i].as<double>();
        if(p.size()==10)for(int i=0;i<4;++i) {
            const double value=p[i+6].as<double>();
            f.cubic[i]=value==0?0:value;
        }
        if(node["rate"])f.rate=node["rate"].as<double>();
        if(const auto samples=node["time_series"]) {
            if(node["rate"])throw std::runtime_error(location+" time_series and rate are mutually exclusive");
            f.time_series=read_scalar_time_series(samples,location);
        }
    }
    for(double c:f.polynomial)if(!std::isfinite(c))throw std::runtime_error(location+" must be finite");
    for(double c:f.cubic)if(!std::isfinite(c))throw std::runtime_error(location+" must be finite");
    if(!std::isfinite(f.rate))throw std::runtime_error(location+" rate must be finite");
    return f;
}
ScalarDiffusionLaw2D::Coefficients affine_diffusivity_coefficient(const YAML::Node& node) {
    if(node.IsScalar()) {
        const double value=node.as<double>();
        if(!std::isfinite(value))throw std::runtime_error("diffusivity coefficients must be finite");
        return {value,0,value};
    }
    if(!node.IsSequence()||node.size()!=2||!node[0].IsSequence()||node[0].size()!=2||
       !node[1].IsSequence()||node[1].size()!=2)
        throw std::runtime_error("expected a finite number or a symmetric 2x2 array");
    const double xx=node[0][0].as<double>(),xy=node[0][1].as<double>();
    const double yx=node[1][0].as<double>(),yy=node[1][1].as<double>();
    if(!std::isfinite(xx)||!std::isfinite(xy)||!std::isfinite(yx)||!std::isfinite(yy))
        throw std::runtime_error("diffusivity tensor entries must be finite");
    if(xy!=yx)throw std::runtime_error("diffusivity tensor must be symmetric");
    return {xx,xy,yy};
}
ScalarDiffusionLaw2D scalar_diffusivity(const YAML::Node& node,const std::string& location) {
    try {
        if(node.IsScalar())return ScalarDiffusion2D(node.as<double>());
        if(node.IsMap()) {
            keys(node,{"constant","gradient"},location);
            const auto constant=node["constant"],gradient=node["gradient"];
            if(!constant||!gradient)
                throw std::runtime_error("affine diffusivity requires constant and gradient");
            if(!gradient.IsSequence()||gradient.size()!=2)
                throw std::runtime_error("affine diffusivity gradient requires two scalar or symmetric 2x2 coefficients");
            return ScalarDiffusionLaw2D(affine_diffusivity_coefficient(constant),
                {affine_diffusivity_coefficient(gradient[0]),affine_diffusivity_coefficient(gradient[1])});
        }
        if(!node.IsSequence()||node.size()!=2||!node[0].IsSequence()||node[0].size()!=2||
           !node[1].IsSequence()||node[1].size()!=2)
            throw std::runtime_error("expected a positive number or a symmetric 2x2 array");
        const double xx=node[0][0].as<double>(),xy=node[0][1].as<double>();
        const double yx=node[1][0].as<double>(),yy=node[1][1].as<double>();
        if(!std::isfinite(xx)||!std::isfinite(xy)||!std::isfinite(yx)||!std::isfinite(yy))
            throw std::runtime_error("diffusivity tensor entries must be finite");
        if(xy!=yx)throw std::runtime_error("diffusivity tensor must be symmetric");
        return ScalarDiffusion2D(xx,xy,yy);
    } catch(const std::exception& error) {
        throw std::runtime_error(location+": "+error.what());
    }
}
ScalarCapacity2D scalar_capacity(const YAML::Node& node,const std::string& location,
                                 const std::string& input_error) {
    try {
        if(node.IsScalar())return ScalarCapacity2D(node.as<double>());
        keys(node,{"constant","gradient"},location);
        const auto constant=node["constant"],gradient=node["gradient"];
        if(!constant||!gradient)
            throw std::runtime_error("affine capacity requires constant and gradient");
        if(!constant.IsScalar())
            throw std::runtime_error("affine capacity constant must be a finite number");
        if(!gradient.IsSequence()||gradient.size()!=2||
           !gradient[0].IsScalar()||!gradient[1].IsScalar())
            throw std::runtime_error("affine capacity gradient requires two finite numbers");
        return ScalarCapacity2D(constant.as<double>(),gradient[0].as<double>(),gradient[1].as<double>());
    } catch(const std::exception& error) {
        // Retain the established constant-input diagnostics for old failure gates.
        throw std::runtime_error(input_error+": "+location+": "+error.what());
    }
}
ScalarReaction2D scalar_reaction(const YAML::Node& node,const std::string& location,
                                 const std::string& input_error) {
    try {
        if(node.IsScalar())return ScalarReaction2D(node.as<double>());
        keys(node,{"constant","gradient","time_series"},location);
        const auto constant=node["constant"],gradient=node["gradient"],samples=node["time_series"];
        if(!constant||(!gradient&&!samples))
            throw std::runtime_error("affine reaction requires constant and gradient");
        if(!constant.IsScalar())
            throw std::runtime_error("affine reaction constant must be a finite number");
        std::array<double,2> derivative{};
        if(gradient) {
            if(!gradient.IsSequence()||gradient.size()!=2||
               !gradient[0].IsScalar()||!gradient[1].IsScalar())
                throw std::runtime_error("affine reaction gradient requires two finite numbers");
            derivative={gradient[0].as<double>(),gradient[1].as<double>()};
        }
        return ScalarReaction2D(constant.as<double>(),derivative[0],derivative[1],
                                samples?read_scalar_time_series(samples,location,true):nullptr);
    } catch(const std::exception& error) {
        // Preserve established scalar-input prefixes for callers and failure gates.
        throw std::runtime_error(input_error+": "+location+": "+error.what());
    }
}
ScalarRobinCoefficient2D scalar_robin_coefficient(const YAML::Node& node,const std::string& location) {
    try {
        if(!node)throw std::runtime_error("Robin boundary requires coefficient");
        if(node.IsScalar())return ScalarRobinCoefficient2D(node.as<double>());
        keys(node,{"constant","gradient","time_series"},location);
        const auto constant=node["constant"],gradient=node["gradient"],samples=node["time_series"];
        if(!constant||(!gradient&&!samples))
            throw std::runtime_error("affine Robin coefficient requires constant and gradient");
        if(!constant.IsScalar())
            throw std::runtime_error("affine Robin constant must be a finite number");
        std::array<double,2> derivative{};
        if(gradient) {
            if(!gradient.IsSequence()||gradient.size()!=2||
               !gradient[0].IsScalar()||!gradient[1].IsScalar())
                throw std::runtime_error("affine Robin gradient requires two finite numbers");
            derivative={gradient[0].as<double>(),gradient[1].as<double>()};
        }
        return ScalarRobinCoefficient2D(constant.as<double>(),derivative[0],derivative[1],
                                        samples?read_scalar_time_series(samples,location,true):nullptr);
    } catch(const std::exception& error) {
        // Keep the historical positive-constant diagnostic prefix for callers.
        throw std::runtime_error("Robin coefficient must be positive: "+location+": "+error.what());
    }
}
// Store the closing knot explicitly so an omitted and a supplied periodic
// endpoint produce identical interpolation and checkpoint identities.
PeriodicSamples read_periodic_samples(const YAML::Node& input,double period,const std::string& location,
                                      const std::string& quantity) {
    const std::string shape_error=location+" requires time/"+quantity+" pairs";
    if(!input.IsSequence()||input.size()==0) throw std::runtime_error(shape_error);
    PeriodicSamples samples;
    for(const auto& pair:input) {
        if(!pair.IsSequence()||pair.size()!=2) throw std::runtime_error(shape_error);
        const double t=pair[0].as<double>(),value=pair[1].as<double>();
        if(!std::isfinite(t)||!std::isfinite(value)||t>period||(samples.empty()?t!=0:t<=samples.back()[0]))
            throw std::runtime_error(location+" requires finite, increasing times from zero within one period and finite "+quantity+"s");
        samples.push_back({t,value});
    }
    const double first=samples.front()[1];
    if(samples.back()[0]<period) samples.push_back({period,first});
    else if(samples.back()[1]!=first) throw std::runtime_error(location+" values differ at the two ends of the period");
    return samples;
}

void read_flow_waveform(const YAML::Node& q,FsiFlowRate& flow) {
    flow.period=q["period"].as<double>();
    if(!std::isfinite(flow.period)||flow.period<=0) throw std::runtime_error("Invalid FSI flow_rate period");
    if(q["samples"]) {
        if(q["mean"]||q["amplitude"]) throw std::runtime_error("FSI flow_rate.samples excludes mean and amplitude");
        flow.samples=read_periodic_samples(q["samples"],flow.period,"FSI flow_rate.samples","flow");
    } else {
        flow.mean=q["mean"].as<double>();
        flow.amplitude=q["amplitude"].as<double>();
        if(!std::isfinite(flow.mean)||!std::isfinite(flow.amplitude)) throw std::runtime_error("Invalid FSI flow_rate");
    }
}

PressureTime read_pressure_time(const YAML::Node& node,const std::string& location)
{
    keys(node,{"amplitude","period","ramp_time","offset_samples"},location);
    if(bool(node["amplitude"])==bool(node["offset_samples"]))
        throw std::runtime_error(location+" requires exactly one of amplitude and offset_samples");
    PressureTime profile;
    profile.period=node["period"].as<double>();
    if(node["amplitude"]) profile.amplitude=node["amplitude"].as<double>();
    if(node["ramp_time"]) profile.ramp_time=node["ramp_time"].as<double>();
    if(!std::isfinite(profile.amplitude)||!std::isfinite(profile.period)||profile.period<=0||
       !std::isfinite(profile.ramp_time)||profile.ramp_time<0)
        throw std::runtime_error("Invalid "+location);
    if(node["offset_samples"])
        profile.offset_samples=read_periodic_samples(node["offset_samples"],profile.period,location+".offset_samples","pressure");
    return profile;
}
TopologyOptimization read_topology_optimization(const YAML::Node& node) {
    keys(node,{"volume_fraction","filter_radius","penalty","minimum_stiffness","move_limit",
        "change_tolerance","max_iterations","solid_tags","void_tags"},"solid.topology_optimization");
    TopologyOptimization o;
    if(!node["volume_fraction"]||!node["filter_radius"])
        throw std::runtime_error("solid.topology_optimization requires volume_fraction and filter_radius");
    o.volume_fraction=node["volume_fraction"].as<double>();
    o.filter_radius=node["filter_radius"].as<double>();
    if(node["penalty"]) o.penalty=node["penalty"].as<double>();
    if(node["minimum_stiffness"]) o.minimum_stiffness=node["minimum_stiffness"].as<double>();
    if(node["move_limit"]) o.move_limit=node["move_limit"].as<double>();
    if(node["change_tolerance"]) o.change_tolerance=node["change_tolerance"].as<double>();
    if(node["max_iterations"]) o.max_iterations=node["max_iterations"].as<int>();
    if(!(o.volume_fraction>0&&o.volume_fraction<=1&&o.filter_radius>=0&&std::isfinite(o.filter_radius)))
        throw std::runtime_error("Invalid topology volume_fraction or filter_radius");
    if(!(o.penalty>=1&&std::isfinite(o.penalty)&&o.minimum_stiffness>0&&o.minimum_stiffness<1))
        throw std::runtime_error("Invalid SIMP penalty or minimum_stiffness");
    if(!(o.max_iterations>0&&o.move_limit>0&&o.move_limit<=1&&
         o.change_tolerance>0&&o.change_tolerance<o.move_limit))
        throw std::runtime_error("Expected positive max_iterations and 0 < change_tolerance < move_limit <= 1");
    std::set<int> seen;
    auto tags=[&](const char* key,std::vector<int>& dest) {
        if(!node[key]) return;
        dest=node[key].as<std::vector<int>>();
        for(int tag:dest) if(tag<=0||!seen.insert(tag).second)
            throw std::runtime_error("Topology solid_tags and void_tags must be positive, unique and disjoint");
    };
    tags("solid_tags",o.solid_tags);
    tags("void_tags",o.void_tags);
    return o;
}

SolidLoadControl read_solid_load_control(const YAML::Node& c)
{
    keys(c,{"initial_increment","minimum_increment","maximum_increment","growth","reduction",
        "max_retries","max_increments"},"solid.load_control");
    SolidLoadControl v;
    if(c["initial_increment"]) v.initial_increment=c["initial_increment"].as<double>();
    if(c["minimum_increment"]) v.minimum_increment=c["minimum_increment"].as<double>();
    if(c["maximum_increment"]) v.maximum_increment=c["maximum_increment"].as<double>();
    if(c["growth"]) v.growth=c["growth"].as<double>();
    if(c["reduction"]) v.reduction=c["reduction"].as<double>();
    if(c["max_retries"]) v.max_retries=c["max_retries"].as<int>();
    if(c["max_increments"]) v.max_increments=c["max_increments"].as<int>();
    if(!(0<v.minimum_increment&&v.minimum_increment<=v.initial_increment&&
         v.initial_increment<=v.maximum_increment&&v.maximum_increment<=1))
        throw std::runtime_error("solid.load_control requires 0 < minimum_increment <= initial_increment <= maximum_increment <= 1");
    if(!(v.growth>=1&&std::isfinite(v.growth)&&v.reduction>0&&v.reduction<1&&v.max_retries>=0&&v.max_increments>0))
        throw std::runtime_error("Invalid solid.load_control growth, reduction or iteration limits");
    return v;
}
SolidArcLength read_solid_arc_length(const YAML::Node& c)
{
    keys(c,{"radius","minimum_radius","maximum_radius","load_scale","growth","reduction",
        "steps","max_retries"},"solid.arc_length");
    SolidArcLength v;
    try {
        if(c["radius"]) v.radius=c["radius"].as<double>();
        if(c["minimum_radius"]) v.minimum_radius=c["minimum_radius"].as<double>();
        if(c["maximum_radius"]) v.maximum_radius=c["maximum_radius"].as<double>();
        if(c["load_scale"]) v.load_scale=c["load_scale"].as<double>();
        if(c["growth"]) v.growth=c["growth"].as<double>();
        if(c["reduction"]) v.reduction=c["reduction"].as<double>();
        if(c["steps"]) v.steps=c["steps"].as<int>();
        if(c["max_retries"]) v.max_retries=c["max_retries"].as<int>();
    } catch(const YAML::BadConversion& error) {
        throw std::runtime_error(std::string("Invalid solid.arc_length value: ")+error.what());
    }
    if(!(0<v.minimum_radius&&v.minimum_radius<=v.radius&&v.radius<=v.maximum_radius&&std::isfinite(v.maximum_radius)))
        throw std::runtime_error("solid.arc_length requires finite 0 < minimum_radius <= radius <= maximum_radius");
    if(!(v.load_scale>0&&std::isfinite(v.load_scale)))
        throw std::runtime_error("solid.arc_length.load_scale must be finite and positive");
    if(!(v.growth>=1&&std::isfinite(v.growth)&&v.reduction>0&&v.reduction<1&&v.steps>0&&v.max_retries>=0))
        throw std::runtime_error("Invalid solid.arc_length growth, reduction, steps or max_retries");
    return v;
}
FluidHeatConfig read_fluid_heat(const YAML::Node& node)
{
    keys(node,{"specific_heat","conductivity","source","initial_temperature","supg","lump_capacity","boundaries"},"fluid.heat");
    FluidHeatConfig heat;
    if(!node["specific_heat"]||!node["conductivity"])
        throw std::runtime_error("fluid.heat requires specific_heat and conductivity");
    heat.specific_heat=node["specific_heat"].as<double>();
    heat.conductivity=node["conductivity"].as<double>();
    if(node["source"])heat.source=node["source"].as<double>();
    if(node["initial_temperature"])heat.initial_temperature=node["initial_temperature"].as<double>();
    if(node["supg"])heat.supg=node["supg"].as<bool>();
    if(node["lump_capacity"])heat.lump_capacity=node["lump_capacity"].as<bool>();
    if(const auto boundaries=node["boundaries"]) {
        if(!boundaries.IsMap())throw std::runtime_error("fluid.heat.boundaries must map physical tags to conditions");
        for(const auto& entry:boundaries) {
            const auto tag=entry.first.as<int>();
            const auto& wall=entry.second;
            keys(wall,{"temperature","heat_flux","coefficient","ambient_temperature"},"fluid.heat.boundaries");
            FluidHeatBoundary b;
            if(wall.size()==1&&wall["temperature"]) {
                b.value=wall["temperature"].as<double>();
            } else if(wall.size()==1&&wall["heat_flux"]) {
                b.type=FluidHeatBoundary::Type::heat_flux;
                b.value=wall["heat_flux"].as<double>();
            } else if(wall.size()==2&&wall["coefficient"]&&wall["ambient_temperature"]) {
                b.type=FluidHeatBoundary::Type::convection;
                b.coefficient=wall["coefficient"].as<double>();
                b.ambient_temperature=wall["ambient_temperature"].as<double>();
            } else throw std::runtime_error("Expected temperature, heat_flux, or coefficient and ambient_temperature on a fluid.heat boundary");
            if(!heat.boundaries.emplace(tag,b).second)
                throw std::runtime_error("Invalid or duplicate fluid.heat boundary tag");
        }
    }
    return heat;
}

void validate_fluid_heat(const Config& config)
{
    const auto& f=config.fluid;
    const auto& heat=*f.heat;
    if(!config.is(PhysicsModel::fluid))throw std::runtime_error("fluid.heat requires standalone 3D fluid");
    if(heat.lump_capacity&&f.mode!=FluidConfig::Mode::transient)
        throw std::runtime_error("fluid.heat.lump_capacity requires transient fluid");
    if(!(heat.specific_heat>0)||!std::isfinite(heat.specific_heat))
        throw std::runtime_error("fluid.heat.specific_heat must be finite and positive");
    if(!(heat.conductivity>0)||!std::isfinite(heat.conductivity))
        throw std::runtime_error("fluid.heat.conductivity must be finite and positive");
    if(!std::isfinite(heat.source)||!std::isfinite(heat.initial_temperature))
        throw std::runtime_error("fluid.heat source and initial_temperature must be finite");
    const auto check_capacity=[&](double density) {
        const double capacity=density*heat.specific_heat;
        if(!(capacity>0)||!std::isfinite(capacity))
            throw std::runtime_error("fluid.heat volumetric heat capacity must be finite and positive");
    };
    if(f.regions.empty())check_capacity(f.density);
    for(const auto& region:f.regions)check_capacity(region.second.density);

    bool anchored=false;
    for(const auto& [tag,b]:heat.boundaries) {
        if(tag<=0)throw std::runtime_error("Invalid or duplicate fluid.heat boundary tag");
        using Type=FluidHeatBoundary::Type;
        switch(b.type) {
        case Type::temperature: case Type::heat_flux:
            if(!std::isfinite(b.value))throw std::runtime_error("Nonfinite fluid.heat boundary value");
            if(b.type==Type::temperature)anchored=true;
            break;
        case Type::convection:
            if(!(b.coefficient>0)||!std::isfinite(b.coefficient)||!std::isfinite(b.ambient_temperature))
                throw std::runtime_error("fluid.heat requires finite positive coefficient and finite ambient_temperature");
            anchored=true;
            break;
        default:throw std::runtime_error("Unknown fluid.heat boundary type");
        }
    }
    if(!anchored&&f.mode!=FluidConfig::Mode::transient)
        throw std::runtime_error("Steady fluid.heat requires a temperature or convection boundary");
}

FsiFlowRate read_inlet_profile(const YAML::Node& q,FluidBoundary& inlet) {
    keys(q,{"mean","amplitude","period","samples","axis","direction","lower","upper","profile","center","radius"},"fsi.inlet.flow_rate");
    FsiFlowRate flow;
    read_flow_waveform(q,flow);
    const auto profile=q["profile"]?q["profile"].as<std::string>():"rectangle";
    if(profile!="rectangle"&&profile!="circle") throw std::runtime_error("Invalid FSI flow_rate profile");
    flow.circular=profile=="circle";
    if(q["direction"]) {
        if(!flow.circular || q["axis"])
            throw std::runtime_error("FSI flow_rate.direction requires a circle and excludes axis");
        inlet.value=vector3(q["direction"],"flow_rate.direction");
        double scale=0;
        for(double v:inlet.value) scale=std::max(scale,std::abs(v));
        if(scale==0) throw std::runtime_error("FSI flow_rate.direction must be nonzero");
        for(double& v:inlet.value) v/=scale;
        const double norm=std::hypot(inlet.value[0],inlet.value[1],inlet.value[2]);
        for(double& v:inlet.value) v=v==0?0:v/norm;
        flow.axis=-1;
        // Preserve the checkpoint identity of an equivalent positive Cartesian axis.
        for(int c=0;c<3;++c)
            if(inlet.value[c]==1 && inlet.value[(c+1)%3]==0 && inlet.value[(c+2)%3]==0) flow.axis=c;
    } else {
        if(!q["axis"]) throw std::runtime_error("FSI flow_rate requires axis or direction");
        flow.axis=q["axis"].as<int>();
        if(flow.axis<0 || flow.axis>2) throw std::runtime_error("Invalid FSI flow_rate axis");
        inlet.value[flow.axis]=1;
    }
    if(flow.circular) {
        if(q["lower"]||q["upper"]) throw std::runtime_error("Circular FSI flow_rate excludes rectangle bounds");
        flow.center=vector3(q["center"],"flow_rate.center"); flow.radius=q["radius"].as<double>();
        if(!(flow.radius>0)||!std::isfinite(flow.radius)) throw std::runtime_error("Invalid FSI flow_rate radius");
    } else {
        if(q["center"]||q["radius"]) throw std::runtime_error("Rectangular FSI flow_rate excludes circle parameters");
        flow.lower=vector3(q["lower"],"flow_rate.lower"); flow.upper=vector3(q["upper"],"flow_rate.upper");
    }
    if(!flow.circular) for(int c=0;c<3;++c) if(c==flow.axis?flow.lower[c]!=flow.upper[c]:flow.lower[c]>=flow.upper[c])
        throw std::runtime_error("Invalid FSI flow_rate rectangle");
    return flow;
}

RcrOutlet read_rcr(const YAML::Node& r) {
    const double distal=r["distal_pressure"].as<double>(0.);
    RcrOutlet outlet{r["tag"].as<int>(),r["proximal_resistance"].as<double>(),
        r["distal_resistance"].as<double>(),r["compliance"].as<double>(),distal,distal};
    if(r["distal_pressure_time"]) outlet.distal_pressure_time=read_pressure_time(r["distal_pressure_time"],"RCR distal_pressure_time");
    outlet.initial_capacitor_pressure=r["initial_capacitor_pressure"].as<double>(outlet.distal_pressure_at(0.));
    if(r["moving_plane_axis"]) {
        outlet.moving_plane_axis=r["moving_plane_axis"].as<int>();
        if(outlet.moving_plane_axis<0||outlet.moving_plane_axis>=Space3::dimension)
            throw std::runtime_error("RCR moving_plane_axis must be 0, 1 or 2");
    }
    for(double value:{outlet.proximal_resistance,outlet.distal_resistance,outlet.compliance})
        if(!(value>0)||!std::isfinite(value)) throw std::runtime_error("RCR resistances and compliance must be finite and positive");
    if(!std::isfinite(distal)||!std::isfinite(outlet.initial_capacitor_pressure))
        throw std::runtime_error("RCR pressures must be finite");
    return outlet;
}

void fluid_boundaries(const YAML::Node& f,FluidConfig& config,bool solid=false)
{
    const auto boundaries=f["boundaries"];
    const std::string where=solid?"solid.boundaries":"fluid.boundaries";
    if(!boundaries.IsSequence()||boundaries.size()==0) throw std::runtime_error(where+" must be a nonempty sequence");
    if(f["pressure_drop"]||f["outlet"]||f["ramp_time"]) throw std::runtime_error("Tagged boundaries cannot use benchmark pressure_drop/outlet/ramp_time");
    std::map<int,std::set<int>> tag_components; bool natural=false,velocity=false;
    for(const auto& entry:boundaries) {
        const auto type=entry["type"].as<std::string>();
        FluidBoundary b;
        if(!solid&&type=="flow_rate") {
            keys(entry,{"tag","type","flow_rate","ramp_time"},"fluid.boundaries.flow_rate");
            b.flow_rate=read_inlet_profile(entry["flow_rate"],b);
        } else if(!solid&&type=="rcr") {
            keys(entry,{"tag","type","proximal_resistance","distal_resistance","compliance",
                        "distal_pressure","distal_pressure_time","initial_capacitor_pressure"},"fluid.boundaries.rcr");
            config.rcr_outlets.push_back(read_rcr(entry));
            b.type=FluidBoundary::Type::pressure; // zero base load, implicit traction in the port operator
        } else if(solid&&type=="follower_pressure") {
            keys(entry,{"tag","type","value"},"solid.boundaries.follower_pressure");
            b.type=FluidBoundary::Type::follower_pressure;
            b.pressure=entry["value"].as<double>();
            if(!std::isfinite(b.pressure)) throw std::runtime_error("Follower pressure must be finite");
        } else if(type=="pressure") {
            keys(entry,{"tag","type","value","ramp_time","components","pressure_time"},where+".pressure");
            b.type=FluidBoundary::Type::pressure; b.pressure=entry["value"].as<double>();
            if(!std::isfinite(b.pressure)) throw std::runtime_error("Boundary pressure must be finite");
            if(const auto profile=entry["pressure_time"]) {
                if(solid||config.mode!=FluidConfig::Mode::transient)
                    throw std::runtime_error("Boundary pressure_time requires transient fluid");
                if(entry["ramp_time"])
                    throw std::runtime_error("Use pressure_time.ramp_time for a periodic pressure boundary");
                b.pressure_time=read_pressure_time(profile,"fluid.boundaries.pressure_time");
            }
        } else {
            keys(entry,{"tag","type","value","origin","gradient","ramp_time","components"},where);
            if(type==(solid?"displacement":"velocity")) b.type=FluidBoundary::Type::velocity;
            else if(type=="traction") b.type=FluidBoundary::Type::traction;
            else if(solid) throw std::runtime_error("Solid boundary type must be displacement, traction, pressure or follower_pressure");
            else throw std::runtime_error("Boundary type must be velocity, traction or pressure");
            b.value=vector3(entry["value"],"boundary value");
            if(entry["origin"]) b.origin=vector3(entry["origin"],"boundary origin");
            if(const auto g=entry["gradient"]) {
                if(!g.IsSequence()||g.size()!=Space3::dimension) throw std::runtime_error("Boundary gradient requires three rows");
                for(int i=0;i<Space3::dimension;++i) {
                    const auto row=vector3(g[i],"boundary gradient row");
                    for(int j=0;j<Space3::dimension;++j) b.gradient[Space3::index(i,j)]=row[j];
                }
            }
        }
        if(entry["components"]) {
            b.components=entry["components"].as<std::vector<int>>();
            std::set<int> unique;
            for(int c:b.components) if(c<0||c>=Space3::dimension||!unique.insert(c).second) throw std::runtime_error("Invalid or repeated boundary component");
            if(b.components.empty()) throw std::runtime_error("Boundary components cannot be empty");
        }
        b.tag=entry["tag"].as<int>();
        if(b.tag<=0) throw std::runtime_error("Boundary tags must be positive");
        if(solid&&tag_components.count(b.tag)) throw std::runtime_error("Solid boundary tags must be distinct");
        for(int c:b.components) if(!tag_components[b.tag].insert(c).second)
            throw std::runtime_error("Overlapping components on boundary tag "+std::to_string(b.tag));
        if(entry["ramp_time"]) b.ramp_time=entry["ramp_time"].as<double>();
        if(!std::isfinite(b.ramp_time)||b.ramp_time<0) throw std::runtime_error("Boundary ramp_time must be finite and nonnegative");
        natural|=b.type!=FluidBoundary::Type::velocity; velocity|=b.type==FluidBoundary::Type::velocity;
        config.boundaries.push_back(b);
    }
    if(!velocity) throw std::runtime_error(solid?"At least one displacement boundary is required":
                                                "At least one velocity boundary is required");
    if(const auto gauge=f["pressure_gauge"]) {
        keys(gauge,{"node","value"},"fluid.pressure_gauge");
        config.pressure_gauge=PressureGauge{gauge["node"].as<std::int64_t>(),gauge["value"].as<double>()};
        if(config.pressure_gauge->node<=0||!std::isfinite(config.pressure_gauge->value)) throw std::runtime_error("Invalid pressure gauge");
    }
    if(f["pressure_normalization"]) {
        if(f["pressure_normalization"].as<std::string>()!="mean") throw std::runtime_error("pressure_normalization must be mean");
        config.mean_pressure=true;
    }
    if(config.mean_pressure&&config.pressure_gauge) throw std::runtime_error("Choose pressure gauge or mean normalization");
    // Gauge compatibility depends on the free normal trace after all component
    // constraints (including intersecting tags) are merged; check it on the mesh.
    const bool complete=std::all_of(tag_components.begin(),tag_components.end(),[](const auto& b){return b.second.size()==Space3::dimension;});
    if(!solid&&!natural&&complete&&!config.pressure_gauge&&!config.mean_pressure) throw std::runtime_error("All-velocity boundaries require pressure_gauge or mean normalization");
    std::sort(config.boundaries.begin(),config.boundaries.end(),[](const auto& a,const auto& b){
        return a.tag!=b.tag?a.tag<b.tag:a.components<b.components;
    });
}
ThermoelasticConfig read_thermoelastic(const YAML::Node& node)
{
    keys(node,{"mode","young","poisson","conductivity","expansion","heat_capacity","source",
               "reference_temperature","dt","steps","boundaries","thermal_boundaries"},"thermoelastic");
    ThermoelasticConfig c;
    const auto mode=node["mode"]?node["mode"].as<std::string>():"steady";
    if(mode!="steady"&&mode!="transient")
        throw std::runtime_error("thermoelastic.mode must be steady or transient");
    c.transient=mode=="transient";
    auto& m=c.material;
    m.young=node["young"].as<double>();
    m.poisson=node["poisson"].as<double>();
    m.conductivity=node["conductivity"].as<double>();
    m.expansion=node["expansion"].as<double>();
    c.reference_temperature=node["reference_temperature"].as<double>();
    if(node["source"]) m.source=node["source"].as<double>();
    if(c.transient||node["heat_capacity"]) m.heat_capacity=node["heat_capacity"].as<double>();
    if(!(m.young>0&&m.poisson>-1&&m.poisson<.5&&m.conductivity>0&&m.heat_capacity>0&&c.reference_temperature>0)
       ||!std::isfinite(m.young)||!std::isfinite(m.conductivity)||!std::isfinite(m.heat_capacity)
       ||!std::isfinite(m.expansion)||!std::isfinite(m.source)||!std::isfinite(c.reference_temperature))
        throw std::runtime_error("Invalid thermoelastic material or reference temperature");
    if(c.transient) {
        c.dt=node["dt"].as<double>();
        c.steps=node["steps"].as<int>();
        if(!(c.dt>0&&c.steps>0&&std::isfinite(c.dt*c.steps)))
            throw std::runtime_error("Invalid thermoelastic dt or steps");
    } else if(node["dt"]||node["steps"]) {
        throw std::runtime_error("thermoelastic dt and steps require transient mode");
    }

    // Reuse the solid component masks, affine displacement and traction convention.
    const auto mechanical=node["boundaries"];
    if(!mechanical.IsSequence()||!mechanical.size())
        throw std::runtime_error("thermoelastic.boundaries must be a nonempty sequence");
    for(const auto& entry:mechanical) {
        const auto type=entry["type"].as<std::string>();
        if((type!="displacement"&&type!="traction"&&type!="pressure")||entry["ramp_time"]||entry["pressure_time"])
            throw std::runtime_error("thermoelastic.boundaries requires constant displacement, traction or pressure");
    }
    FluidConfig mechanical_config;
    fluid_boundaries(node,mechanical_config,true);
    c.boundaries=std::move(mechanical_config.boundaries);

    bool anchored=false;
    std::set<int> tags;
    if(const auto thermal=node["thermal_boundaries"]) {
        if(!thermal.IsSequence()) throw std::runtime_error("thermoelastic.thermal_boundaries must be a sequence");
        for(const auto& entry:thermal) {
            keys(entry,{"tag","type","value","coefficient"},"thermoelastic.thermal_boundaries");
            ThermalBoundary b;
            b.tag=entry["tag"].as<int>();
            if(b.tag<=0||!tags.insert(b.tag).second)
                throw std::runtime_error("Thermal boundary tags must be distinct and positive");
            const auto type=entry["type"].as<std::string>();
            if(type=="temperature") b.type=ThermalBoundary::Type::temperature;
            else if(type=="heat_flux") b.type=ThermalBoundary::Type::heat_flux;
            else if(type=="convection") b.type=ThermalBoundary::Type::convection;
            else throw std::runtime_error("Unknown thermal boundary type: "+type);
            b.value=entry["value"].as<double>();
            if(!std::isfinite(b.value)||(b.type!=ThermalBoundary::Type::heat_flux&&b.value<=0))
                throw std::runtime_error("Thermal boundaries require finite heat flux or positive absolute temperature");
            if(b.type==ThermalBoundary::Type::convection) {
                b.coefficient=entry["coefficient"].as<double>();
                if(!(b.coefficient>0&&std::isfinite(b.coefficient)))
                    throw std::runtime_error("Convection coefficient must be positive and finite");
            } else if(entry["coefficient"]) throw std::runtime_error("coefficient requires convection");
            anchored|=b.type!=ThermalBoundary::Type::heat_flux;
            c.thermal_boundaries.push_back(b);
        }
    }
    if(!c.transient&&!anchored)
        throw std::runtime_error("Steady thermoelasticity requires a temperature or convection boundary");
    return c;
}
// Register the YAML selector once. Coupling sub-blocks do not select a
// second entry model. Reject duplicates before any model-specific parsing.
PhysicsModel select_model(const YAML::Node& root) {
    static const std::map<std::string,PhysicsModel> models{
        {"poisson",PhysicsModel::poisson},{"fluid",PhysicsModel::fluid},
        {"solid",PhysicsModel::solid},{"motion",PhysicsModel::motion},
        {"fsi",PhysicsModel::fsi},{"fixed_interface",PhysicsModel::fixed_interface},
        {"scalar2d",PhysicsModel::scalar2d},{"stokes2d",PhysicsModel::stokes2d},
        {"scalar3d",PhysicsModel::scalar3d},{"thermoelastic",PhysicsModel::thermoelastic},{"heat_mass3d",PhysicsModel::heat_mass3d}};
    static const std::set<std::string> common{"schema_version","mesh","output","solver","time_control","time","layout"};
    if(!root.IsMap()) throw std::runtime_error("case must be a YAML mapping");
    std::set<std::string> seen;
    std::optional<PhysicsModel> selected;
    for(const auto& entry:root) {
        const auto key=entry.first.as<std::string>();
        if(!seen.insert(key).second) throw std::runtime_error("Duplicate key: case."+key);
        const auto model=models.find(key);
        if(model==models.end()) {
            if(!common.count(key)) throw std::runtime_error("Unknown key: case."+key);
            continue;
        }
        if(selected) throw std::runtime_error("Select exactly one physics block");
        selected=model->second;
    }
    if(!selected) throw std::runtime_error("Select exactly one physics block");
    return *selected;
}
void check_coupling_options(FluidConfig::Coupling coupling,bool correctors,bool relaxation,bool recipe)
{
    using Coupling=FluidConfig::Coupling;
    if(correctors&&coupling!=Coupling::piso)
        throw std::runtime_error("fluid.piso_correctors requires fluid.coupling=piso");
    if(relaxation&&coupling!=Coupling::simple)
        throw std::runtime_error("fluid.pressure_relaxation requires fluid.coupling=simple");
    if(recipe&&coupling!=Coupling::monolithic)
        throw std::runtime_error("Pressure correction does not support solver.pc_recipe");
}
} // namespace

void validate_fluid_coupling(const Config& config)
{
    using Coupling=FluidConfig::Coupling;
    const auto& f=config.fluid;
    bool non_newtonian=f.rheology.model!=ViscosityModel::constant;
    if(non_newtonian&&!f.regions.empty())
        throw std::runtime_error("Set non-Newtonian viscosity on each fluid.regions material when using regions");
    if(non_newtonian)validate_rheology(f.rheology,f.viscosity);
    for(const auto& region:f.regions) {
        const auto& material=region.second;
        if(material.rheology.model==ViscosityModel::constant)continue;
        validate_rheology(material.rheology,material.viscosity);
        non_newtonian=true;
    }
    if(non_newtonian&&f.coupling!=Coupling::monolithic)
        throw std::runtime_error("Non-Newtonian viscosity requires fluid.coupling=monolithic");
    if(non_newtonian&&f.boundaries.empty())
        throw std::runtime_error("Non-Newtonian viscosity requires tagged fluid.boundaries because the built-in channel assumes constant viscosity");
    if(f.heat)validate_fluid_heat(config);
    const FluidConfig defaults;
    check_coupling_options(f.coupling,f.piso_correctors!=defaults.piso_correctors,
                           f.pressure_relaxation!=defaults.pressure_relaxation,!config.solver.pc_recipe.empty());
    switch(f.coupling) {
    case Coupling::monolithic:return;
    case Coupling::simple:break;
    case Coupling::piso: case Coupling::chorin: case Coupling::ipcs: case Coupling::ripcs:
        if(f.mode!=FluidConfig::Mode::transient)
            throw std::runtime_error("PISO, Chorin, IPCS and RIPCS require transient fluid");
        break;
    default:throw std::runtime_error("Unknown fluid.coupling");
    }
    if(!config.is(PhysicsModel::fluid))
        throw std::runtime_error("Pressure correction requires standalone 3D fluid");
    if(f.piso_correctors<2||f.piso_correctors>10)
        throw std::runtime_error("fluid.piso_correctors must be an integer in [2,10]");
    if(!(f.pressure_relaxation>0&&f.pressure_relaxation<=1))
        throw std::runtime_error("fluid.pressure_relaxation must be finite and in (0,1]");
    const auto scheme=config.time_integration.scheme;
    if(scheme!=TimeScheme::backward_euler&&scheme!=TimeScheme::bdf2)
        throw std::runtime_error("Pressure correction requires be or bdf2, generalized_alpha is unsupported");
    if(scheme==TimeScheme::bdf2&&f.mode!=FluidConfig::Mode::transient)
        throw std::runtime_error("BDF2 requires transient standalone fluid");
}

std::string read_case_yaml(const std::filesystem::path& path)
{
    std::ifstream input(path,std::ios::binary);
    if(!input) throw std::runtime_error("bad file: "+path.string());
    std::ostringstream bytes;
    bytes<<input.rdbuf();
    if(input.bad()||bytes.bad()) throw std::runtime_error("Cannot read case: "+path.string());
    return bytes.str();
}

Config read_config(const std::filesystem::path& path)
{
    return parse_config(path,read_case_yaml(path));
}

Config parse_config(const std::filesystem::path& path,const std::string& yaml)
{
    const auto root=YAML::Load(yaml);
    Config config;
    config.model=select_model(root);
    if(root["schema_version"]&&root["schema_version"].as<int>()!=1)
        throw std::runtime_error("Unsupported case.schema_version; this executable supports version 1");
    const auto physics = root["poisson"];

    if(const auto layout=root["layout"]) {
        keys(layout,{"semantic_order","storage_order"},"layout");
        if(layout["semantic_order"])config.semantic_order=layout["semantic_order"].as<std::string>();
        if(layout["storage_order"])config.storage_order=layout["storage_order"].as<std::string>();
        if(config.semantic_order!="entity_first")throw std::runtime_error("Unsupported layout.semantic_order; current canonical policy is entity_first");
        if(config.storage_order!="owner_node")throw std::runtime_error("Unsupported layout.storage_order; current fixed policy is owner_node (no storage permutation)");
    }
    if(const auto t=root["time"]) {
        keys(t,{"scheme","rho_infinity"},"time");
        const auto scheme=t["scheme"].as<std::string>();
        if(scheme=="be") config.time_integration.scheme=TimeScheme::backward_euler;
        else if(scheme=="bdf2") config.time_integration.scheme=TimeScheme::bdf2;
        else if(scheme=="generalized_alpha") config.time_integration.scheme=TimeScheme::generalized_alpha;
        else throw std::runtime_error("Unsupported time scheme: "+scheme);
        if(t["rho_infinity"]) {
            if(config.time_integration.scheme!=TimeScheme::generalized_alpha) throw std::runtime_error("rho_infinity requires generalized_alpha");
            config.time_integration.rho_infinity=t["rho_infinity"].as<double>();
        }
        if(!std::isfinite(config.time_integration.rho_infinity)||config.time_integration.rho_infinity<0||config.time_integration.rho_infinity>1)
            throw std::runtime_error("rho_infinity must be in [0,1]");
    }
    if(const auto t=root["time_control"]) {
        keys(t,{"max_retries","minimum_dt","reduction","step_sizes","events"},"time_control");
        auto& c=config.time_control;
        if(t["max_retries"]) c.max_retries=t["max_retries"].as<int>();
        if(t["minimum_dt"]) c.minimum_dt=t["minimum_dt"].as<double>();
        if(t["reduction"]) c.reduction=t["reduction"].as<double>();
        if(t["step_sizes"]) c.step_sizes=t["step_sizes"].as<std::vector<double>>();
        if(t["events"]) c.events=t["events"].as<std::vector<double>>();
        for(double h:c.step_sizes) if(!(h>0)||!std::isfinite(h)) throw std::runtime_error("Invalid scheduled step size");
        double previous_event=0;
        for(double event:c.events) {
            if(!(event>previous_event)||!std::isfinite(event)) throw std::runtime_error("Time events must be finite, positive and strictly increasing");
            previous_event=event;
        }
        if(c.max_retries<0||c.max_retries>30||!(c.minimum_dt>0&&c.reduction>0&&c.reduction<1)||!std::isfinite(c.minimum_dt+c.reduction)) throw std::runtime_error("Invalid time_control");
    }
    const auto directory = std::filesystem::absolute(path).parent_path();
    const auto mesh = root["mesh"].as<std::string>();
    const auto output = root["output"].as<std::string>();
    if (mesh.empty() || output.empty()) throw std::runtime_error("mesh and output must not be empty");
    config.mesh = (directory / mesh).lexically_normal();
    config.output = (directory / output).lexically_normal();
    if (config.output.extension() != ".vtu") throw std::runtime_error("output must have a .vtu extension");
    if (physics) {
    keys(physics, {"diffusivity", "exact_solution", "dirichlet_tags"}, "poisson");
    config.diffusivity = physics["diffusivity"].as<double>();
    if (!std::isfinite(config.diffusivity) || config.diffusivity <= 0.0)
        throw std::runtime_error("poisson.diffusivity must be finite and positive");
    const auto solution = physics["exact_solution"].as<std::string>();
    if (solution == "affine") config.exact_solution = ExactSolution::affine;
    else if (solution == "quadratic") config.exact_solution = ExactSolution::quadratic;
    else throw std::runtime_error("exact_solution must be affine or quadratic; general forcing is not implemented");
    config.dirichlet_tags = physics["dirichlet_tags"].as<std::vector<int>>();
    std::set<int> tags;
    for (int tag : config.dirichlet_tags) {
        if (tag <= 0 || !tags.insert(tag).second)
            throw std::runtime_error("dirichlet_tags must contain distinct positive physical tags");
    }
    if (tags.empty()) throw std::runtime_error("At least one Dirichlet physical tag is required");
    } else if(config.is(PhysicsModel::fluid)) {
        const auto f=root["fluid"];
        keys(f,{"mode","coupling","piso_correctors","pressure_relaxation","density","viscosity","pressure_drop",
                "dt","steps","ramp_time","outlet","boundaries","pressure_gauge","pressure_normalization","regions",
                "stabilization_tau","grad_div_viscosity","stabilization_time_scale","checkpoint_interval","heat",
                "stabilization_model","svfsi_grad_div","backflow_stabilization","backflow_on_rcr","rcr_integration","svfsi_time_integration","initial_field_file"},"fluid");
        const auto mode=f["mode"].as<std::string>();
        if(mode=="stokes") config.fluid.mode=FluidConfig::Mode::stokes;
        else if(mode=="steady") config.fluid.mode=FluidConfig::Mode::steady;
        else if(mode=="transient") config.fluid.mode=FluidConfig::Mode::transient;
        else throw std::runtime_error("Unknown fluid mode");
        auto& v=config.fluid;
        if(const auto method=f["coupling"]) {
            using Coupling=FluidConfig::Coupling;
            const auto name=method.as<std::string>("");
            if(name=="monolithic")v.coupling=Coupling::monolithic;
            else if(name=="piso")v.coupling=Coupling::piso;
            else if(name=="simple")v.coupling=Coupling::simple;
            else if(name=="chorin")v.coupling=Coupling::chorin;
            else if(name=="ipcs")v.coupling=Coupling::ipcs;
            else if(name=="ripcs")v.coupling=Coupling::ripcs;
            else throw std::runtime_error("Unknown fluid.coupling: "+name);
        }
        // Explicit but inactive parameters are errors even at their defaults.
        check_coupling_options(v.coupling,f["piso_correctors"].IsDefined(),f["pressure_relaxation"].IsDefined(),
                               root["solver"]&&root["solver"]["pc_recipe"]);
        if(const auto count=f["piso_correctors"])v.piso_correctors=count.as<int>(0);
        if(const auto fraction=f["pressure_relaxation"])v.pressure_relaxation=fraction.as<double>(0.);
        v.grad_div_viscosity=read_grad_div_viscosity(f,"fluid");
        if(f["stabilization_tau"]) {
            v.stabilization_tau=f["stabilization_tau"].as<double>();
            if(!(*v.stabilization_tau>0)||!std::isfinite(*v.stabilization_tau))
                throw std::runtime_error("fluid.stabilization_tau must be finite and positive");
        }
        if(const auto scale=f["stabilization_time_scale"]) {
            const double seconds=scale.as<double>();
            if(!(seconds>0)||!std::isfinite(seconds))
                throw std::runtime_error("fluid.stabilization_time_scale must be finite and positive");
            if(v.mode!=FluidConfig::Mode::transient)
                throw std::runtime_error("fluid.stabilization_time_scale requires transient fluid");
            if(v.stabilization_tau)
                throw std::runtime_error("Use only one of fluid.stabilization_tau and stabilization_time_scale");
            v.stabilization_time_scale=seconds;
        }
        if(f["checkpoint_interval"]) v.checkpoint_interval=f["checkpoint_interval"].as<int>();
        if(v.checkpoint_interval<=0) throw std::runtime_error("fluid.checkpoint_interval must be positive");
        if(f["heat"])v.heat=read_fluid_heat(f["heat"]);
        if(f["boundaries"]) fluid_boundaries(f,v);
        else if(f["pressure_gauge"]||f["pressure_normalization"]) throw std::runtime_error("Pressure normalization requires tagged boundaries");
        if(const auto initial=f["initial_field_file"]) {
            const auto file=initial.as<std::string>();
            if(file.empty()||std::none_of(v.boundaries.begin(),v.boundaries.end(),[](const auto& b){return bool(b.flow_rate);}))
                throw std::runtime_error("fluid.initial_field_file requires a path and flow_rate inlet");
            v.initial_field_file=(directory/file).lexically_normal();
        }
        if(const auto model=f["stabilization_model"]) {
            const auto name=model.as<std::string>();
            v.residual_vms=name=="svfsi_vms";
            v.regular_tet_stabilization=name=="regular_tet"||v.residual_vms;
            if(!v.regular_tet_stabilization&&name!="volume") throw std::runtime_error("Unknown fluid stabilization_model");
            if(v.regular_tet_stabilization&&(v.stabilization_tau||f["grad_div_viscosity"]))
                throw std::runtime_error("Metric stabilization computes tau and grad-div");
        }
        if(f["svfsi_grad_div"]) v.svfsi_grad_div=f["svfsi_grad_div"].as<bool>();
        if(v.svfsi_grad_div&&(!v.regular_tet_stabilization||v.residual_vms))
            throw std::runtime_error("fluid.svfsi_grad_div requires regular_tet");
        if(f["backflow_stabilization"]) v.backflow_stabilization=f["backflow_stabilization"].as<double>();
        if(f["backflow_on_rcr"]) v.backflow_on_rcr=f["backflow_on_rcr"].as<bool>();
        if(!std::isfinite(v.backflow_stabilization)||v.backflow_stabilization<0||
           (v.backflow_on_rcr&&(v.rcr_outlets.empty()||!v.backflow_stabilization)))
            throw std::runtime_error("Invalid fluid backflow configuration");
        if(f["svfsi_time_integration"]) v.svfsi_time_integration=f["svfsi_time_integration"].as<bool>();
        if(const auto mode=f["rcr_integration"]) {
            const auto name=mode.as<std::string>();
            v.endpoint_rcr=name=="endpoint_linear";
            if(v.rcr_outlets.empty()||(!v.endpoint_rcr&&name!="stage"))
                throw std::runtime_error("Invalid fluid rcr_integration");
            for(const auto& o:v.rcr_outlets) if(v.endpoint_rcr&&o.distal_pressure_time)
                throw std::runtime_error("endpoint_linear requires constant distal pressure");
        }
        if(f["outlet"]) {
            const auto outlet=f["outlet"].as<std::string>();
            if(outlet!="velocity" && outlet!="traction") throw std::runtime_error("Invalid fluid outlet");
            v.traction_outlet=outlet=="traction";
        }
        if(const auto regions=f["regions"]) {
            if(!regions.IsSequence()||regions.size()==0) throw std::runtime_error("fluid.regions must be nonempty");
            for(const auto& r:regions) {
                keys(r,{"tag","density","viscosity"},"fluid.regions");
                FluidMaterial m;
                m.density=r["density"].as<double>();
                m.viscosity=read_viscosity(r["viscosity"],"fluid.regions.viscosity",m.rheology);
                const int tag=r["tag"].as<int>();
                if(tag<=0||!(m.density>0&&m.viscosity>0)||!std::isfinite(m.density+m.viscosity)||!v.regions.emplace(tag,m).second) throw std::runtime_error("Invalid fluid region material");
            }
        }
        if(f["density"]) v.density=f["density"].as<double>();
        if(f["viscosity"]) v.viscosity=read_viscosity(f["viscosity"],"fluid.viscosity",v.rheology);
        if(f["pressure_drop"]) v.pressure_drop=f["pressure_drop"].as<double>();
        if(f["dt"]) v.dt=f["dt"].as<double>();
        if(f["ramp_time"]) v.ramp_time=f["ramp_time"].as<double>();
        if(f["steps"]) v.steps=f["steps"].as<int>();
        if(!(v.density>0 && v.viscosity>0 && v.dt>0 && v.ramp_time>0 && v.steps>0) ||
            !std::isfinite(v.density+v.viscosity+v.pressure_drop+v.dt+v.ramp_time))
            throw std::runtime_error("Invalid fluid material/time configuration");
    }
    if(config.is(PhysicsModel::thermoelastic)) {
        config.thermoelastic=read_thermoelastic(root["thermoelastic"]);
        if(root["time_control"]||(!config.transient()&&root["time"])||
           config.time_integration.scheme!=TimeScheme::backward_euler)
            throw std::runtime_error("Thermoelasticity supports only fixed-step backward Euler in transient mode");
    }
    if(config.is(PhysicsModel::solid)) {
        const auto s=root["solid"];
        keys(s,{"mode","young","poisson","density","traction","dt","steps","material","material_parameters","boundaries","regions",
                "load_control","arc_length","matrix_free","cell_fields","topology_optimization"},"solid");
        auto& v=config.solid;
        const auto mode=s["mode"].as<std::string>();
        if(mode!="static" && mode!="unload") throw std::runtime_error("Solid mode must be static or unload");
        v.transient=mode=="unload";
        if(const auto arc=s["arc_length"]) {
            if(v.transient) throw std::runtime_error("solid.arc_length requires static mode");
            if(s["load_control"]) throw std::runtime_error("solid.arc_length and solid.load_control are mutually exclusive");
            if(s["steps"]) throw std::runtime_error("Use solid.arc_length.steps instead of solid.steps for arc-length continuation");
            v.arc_length=read_solid_arc_length(arc);
        }
        if(s["load_control"]) v.load_control=read_solid_load_control(s["load_control"]);
        if(const auto opt=s["topology_optimization"]) {
            if(v.transient||v.arc_length||v.load_control||!s["boundaries"]||s["traction"])
                throw std::runtime_error("Topology optimization requires static solid with explicit boundaries and no continuation");
            v.topology_optimization=read_topology_optimization(opt);
        }
        if(s["matrix_free"]) v.matrix_free=s["matrix_free"].as<bool>();
        if(s["cell_fields"]) v.cell_fields=s["cell_fields"].as<bool>();
        if(s["boundaries"]) {
            if(s["traction"]) throw std::runtime_error("solid.traction and solid.boundaries are mutually exclusive");
            FluidConfig boundary_config; fluid_boundaries(s,boundary_config,true); v.boundaries=boundary_config.boundaries;
            for(const auto& b:v.boundaries) if(b.ramp_time!=0)
                throw std::runtime_error("Solid static/unload requires constant-in-time displacement and load");
        }
        if(const auto regions=s["regions"]) {
            if(!regions.IsSequence()||regions.size()==0) throw std::runtime_error("solid.regions must be nonempty");
            for(const auto& r:regions) {
                keys(r,{"tag","young","poisson","density","material","material_parameters"},"solid.regions");
                SolidMaterial m{r["young"].as<double>(),r["poisson"].as<double>(),r["density"].as<double>()};
                m.law=read_solid_material(r,"solid.regions",m.coefficients);
                const int tag=r["tag"].as<int>();
                if(tag<=0||!(m.young>0&&m.poisson>-1&&m.poisson<.5&&m.density>0)||!std::isfinite(m.young+m.poisson+m.density)||!v.regions.emplace(tag,m).second) throw std::runtime_error("Invalid solid region material");
            }
        }
        v.law=read_solid_material(s,"solid",v.coefficients);
        if(s["young"]) v.young=s["young"].as<double>();
        if(s["poisson"]) v.poisson=s["poisson"].as<double>();
        if(s["density"]) v.density=s["density"].as<double>();
        if(s["traction"]) v.traction=s["traction"].as<double>();
        if(s["dt"]) v.dt=s["dt"].as<double>();
        if(s["steps"]) v.steps=s["steps"].as<int>();
        if(!(v.young>0 && v.poisson>-1 && v.poisson<.5 && v.density>0 && v.dt>0 && v.steps>0) ||
            !std::isfinite(v.young+v.poisson+v.density+v.dt+v.traction)) throw std::runtime_error("Invalid solid parameters");
    }
    if(config.is(PhysicsModel::motion)) {
        const auto m=root["motion"];
        keys(m,{"mode","dt","steps","speed","amplitude","mass","damping","stiffness","force"},"motion");
        auto& v=config.motion;
        const auto mode=m["mode"].as<std::string>();
        if(mode=="uniform") v.mode=MotionConfig::Mode::uniform;
        else if(mode=="shear") v.mode=MotionConfig::Mode::shear;
        else if(mode=="rigid") v.mode=MotionConfig::Mode::rigid;
        else throw std::runtime_error("Invalid motion mode");
        if(m["dt"]) v.dt=m["dt"].as<double>();
        if(m["steps"]) v.steps=m["steps"].as<int>();
        if(m["speed"]) v.speed=m["speed"].as<double>();
        if(m["amplitude"]) v.amplitude=m["amplitude"].as<double>();
        if(m["mass"]) v.mass=m["mass"].as<double>();
        if(m["damping"]) v.damping=m["damping"].as<double>();
        if(m["stiffness"]) v.stiffness=m["stiffness"].as<double>();
        if(m["force"]) v.force=m["force"].as<double>();
        if(!(v.dt>0 && v.steps>0 && v.mass>0 && v.damping>=0 && v.stiffness>=0) ||
            !std::isfinite(v.dt+v.speed+v.amplitude+v.mass+v.damping+v.stiffness+v.force))
            throw std::runtime_error("Invalid motion parameters");
    }
    if(config.is(PhysicsModel::fsi)) {
        const auto f=root["fsi"];
        keys(f,{"initial_field_file","dt","steps","mass","damping","stiffness","pressure","density","viscosity","body","young","poisson","solid_density","thickness","material","material_parameters","domains","mesh_elasticity_poisson","mesh_hyperelastic","mesh_diffusion_power","mesh_diffusion_tensor","backflow_stabilization","backflow_on_rcr","stabilization_tau","stabilization_time_scale","stabilization_model","rcr_integration","grad_div_viscosity","pressure_time","output_interval","pressure_face_history","checkpoint_interval","inlet","svfsi_time_integration","svfsi_grad_div","young_groups"},"fsi");
        if(f["stabilization_tau"]) {
            config.fsi.stabilization_tau=f["stabilization_tau"].as<double>();
            if(!(*config.fsi.stabilization_tau>0)||!std::isfinite(*config.fsi.stabilization_tau))
                throw std::runtime_error("fsi.stabilization_tau must be finite and positive");
        }
        auto& v=config.fsi;
        if(const auto value=f["backflow_on_rcr"]) v.backflow_on_rcr=value.as<bool>();
        if(const auto value=f["backflow_stabilization"]) {
            v.backflow_stabilization=value.as<double>();
            if(!(v.backflow_stabilization>=0)||!std::isfinite(v.backflow_stabilization))
                throw std::runtime_error("fsi.backflow_stabilization must be finite and nonnegative");
        }
        if(const auto value=f["mesh_elasticity_poisson"]) {
            const double nu=value.as<double>();
            if(!(nu>-1&&nu<.5))
                throw std::runtime_error("fsi.mesh_elasticity_poisson must be in (-1, 0.5)");
            v.mesh_elasticity_poisson=nu;
        }
        if(const auto power=f["mesh_diffusion_power"]) {
            const double p=power.as<double>();
            if(!(p>=0&&p<=2)||!std::isfinite(p))
                throw std::runtime_error("fsi.mesh_diffusion_power must be in [0,2]");
            v.mesh_diffusion_power=p;
        }
        if(const auto tensor=f["mesh_diffusion_tensor"]) {
            if(!tensor.IsSequence()||tensor.size()!=3)
                throw std::runtime_error("fsi.mesh_diffusion_tensor requires a symmetric SPD 3x3 matrix");
            Space3::Tensor<double> metric{};
            for(int i=0;i<3;++i) {
                const auto row=vector3(tensor[i],"fsi.mesh_diffusion_tensor");
                for(int j=0;j<3;++j)metric[3*i+j]=row[j];
            }
            meshopt::validate_metric(metric);
            v.mesh_diffusion_tensor=metric;
        }
        if(const auto model=f["mesh_hyperelastic"]) {
            keys(model,{"poisson","weight_power","min_relative_volume","min_mean_ratio","linear_path_guard",
                        "soft_min_mean_ratio","quality_step_reduction"},"fsi.mesh_hyperelastic");
            FsiMeshHyperelasticConfig m;
            m.poisson=model["poisson"].as<double>(m.poisson);
            m.weight_power=model["weight_power"].as<double>(m.weight_power);
            m.min_relative_volume=model["min_relative_volume"].as<double>(m.min_relative_volume);
            m.min_mean_ratio=model["min_mean_ratio"].as<double>(m.min_mean_ratio);
            m.linear_path_guard=model["linear_path_guard"].as<bool>(m.linear_path_guard);
            m.soft_min_mean_ratio=model["soft_min_mean_ratio"].as<double>(m.soft_min_mean_ratio);
            m.quality_step_reduction=model["quality_step_reduction"].as<double>(m.quality_step_reduction);
            if(!m.valid())throw std::runtime_error("Invalid fsi.mesh_hyperelastic controls");
            if(v.mesh_elasticity_poisson||v.mesh_diffusion_power||v.mesh_diffusion_tensor)
                throw std::runtime_error("fsi.mesh_hyperelastic excludes other mesh models");
            v.mesh_hyperelastic=m;
        }
        if(v.mesh_elasticity_poisson&&(v.mesh_diffusion_power||v.mesh_diffusion_tensor))
            throw std::runtime_error("fsi mesh diffusion and step elasticity are mutually exclusive");
        if(const auto model=f["stabilization_model"]) {
            const auto name=model.as<std::string>();
            v.residual_vms=name=="svfsi_vms";
            if(name!="volume"&&name!="regular_tet"&&!v.residual_vms)
                throw std::runtime_error("fsi.stabilization_model requires volume or regular_tet or svfsi_vms");
            v.regular_tet_stabilization=name!="volume";
            if(v.regular_tet_stabilization&&(v.stabilization_tau||f["grad_div_viscosity"]))
                throw std::runtime_error("FSI "+name+" computes both stabilization_tau and grad_div_viscosity");
        }
        if(f["svfsi_grad_div"]) {
            v.svfsi_grad_div=f["svfsi_grad_div"].as<bool>();
            if(v.svfsi_grad_div&&(!v.regular_tet_stabilization||v.residual_vms))
                throw std::runtime_error("fsi.svfsi_grad_div requires stabilization_model: regular_tet");
        }
        if(const auto scale=f["stabilization_time_scale"]) {
            if(v.stabilization_tau) throw std::runtime_error("fsi.stabilization_time_scale excludes stabilization_tau");
            const double seconds=scale.as<double>();
            if(!(seconds>0)||!std::isfinite(seconds))
                throw std::runtime_error("fsi.stabilization_time_scale must be finite and positive");
            v.stabilization_time_scale=seconds;
        }
        v.grad_div_viscosity=read_grad_div_viscosity(f,"fsi");
        if(f["output_interval"]) v.output_interval=f["output_interval"].as<int>();
        if(f["pressure_face_history"]) v.pressure_face_history=f["pressure_face_history"].as<bool>();
        if(v.output_interval<0) throw std::runtime_error("fsi.output_interval must be nonnegative");
        if(f["checkpoint_interval"]) v.checkpoint_interval=f["checkpoint_interval"].as<int>();
        if(v.checkpoint_interval<=0) throw std::runtime_error("fsi.checkpoint_interval must be positive");
        if(const auto p=f["pressure_time"]) v.pressure_time=read_pressure_time(p,"fsi.pressure_time");

        v.solid_law=read_solid_material(f,"fsi",v.solid_coefficients);
        if(f["body"]) {
            const auto body=f["body"].as<std::string>();
            if(body!="rigid" && body!="elastic") throw std::runtime_error("FSI body must be rigid or elastic");
            v.elastic=body=="elastic";
        }
        if(const auto d=f["domains"]) {
            keys(d,{"solid_mesh","fluid_region","solid_region","fluid_interface","solid_interface","interface","match_tolerance","pressure_tags","fluid_constraints","mesh_constraints","mesh_interface_overrides_constraints","solid_constraints","wall_supports","rcr_outlet","rcr_outlets"},"fsi.domains");
            auto& domain=v.domains;
            if(const auto interface=d["interface"]) {
                const auto method=interface.as<std::string>();
                if(method=="reference_projection")domain.reference_projection=true;
                else if(method!="matching")throw std::runtime_error("fsi.domains.interface must be matching or reference_projection");
                if(domain.reference_projection&&config.time_integration.scheme!=TimeScheme::backward_euler)
                    throw std::runtime_error("Reference projection FSI currently requires backward Euler");
            }
            domain.solid_mesh=(directory/d["solid_mesh"].as<std::string>()).lexically_normal();
            domain.fluid_region=d["fluid_region"].as<int>(); domain.solid_region=d["solid_region"].as<int>();
            domain.fluid_interface=d["fluid_interface"].as<int>(); domain.solid_interface=d["solid_interface"].as<int>();
            if(d["match_tolerance"]) domain.match_tolerance=d["match_tolerance"].as<double>();
            if(d["mesh_interface_overrides_constraints"])
                domain.mesh_interface_overrides_constraints=d["mesh_interface_overrides_constraints"].as<bool>();
            if(!v.elastic||domain.fluid_region<=0||domain.solid_region<=0||domain.fluid_region==domain.solid_region||domain.fluid_interface<=0||domain.solid_interface<=0||!(domain.match_tolerance>0)||!std::isfinite(domain.match_tolerance)) throw std::runtime_error("Invalid independent FSI domains");
            domain.pressure_tags=d["pressure_tags"].as<std::vector<int>>();
            std::set<int> pressure_seen;
            for(int tag:domain.pressure_tags) if(tag<=0||!pressure_seen.insert(tag).second||tag==domain.fluid_interface) throw std::runtime_error("Invalid FSI pressure tags");
            if(domain.pressure_tags.empty()) throw std::runtime_error("FSI needs pressure boundary");
            if(d["rcr_outlet"]&&d["rcr_outlets"]) throw std::runtime_error("Specify one RCR outlet syntax");
            auto read_outlet=[&](const YAML::Node& r) {
                keys(r,{"tag","proximal_resistance","distal_resistance","compliance","distal_pressure","initial_capacitor_pressure","moving_plane_axis","distal_pressure_time"},
                     "fsi.domains.rcr_outlet");
                auto outlet=read_rcr(r);
                if(!pressure_seen.count(outlet.tag)) throw std::runtime_error("RCR outlet must use a declared pressure tag");
                domain.rcr_outlets.push_back(outlet);
            };
            if(d["rcr_outlet"]) read_outlet(d["rcr_outlet"]);
            if(const auto ports=d["rcr_outlets"]) {
                if(!ports.IsSequence()||ports.size()==0) throw std::runtime_error("rcr_outlets must be a nonempty sequence");
                for(const auto& port:ports) read_outlet(port);
                auto& models=domain.rcr_outlets;
                std::sort(models.begin(),models.end(),[](const RcrOutlet& a,const RcrOutlet& b){return a.tag<b.tag;});
                for(std::size_t i=1;i<models.size();++i) if(models[i-1].tag==models[i].tag)
                    throw std::runtime_error("Duplicate RCR outlet tag "+std::to_string(models[i].tag));
            }
            auto constraints=[&](const char* key,std::vector<ComponentConstraint>& output) {
                const auto entries=d[key]; if(!entries.IsSequence()) throw std::runtime_error(std::string(key)+" must be a sequence");
                std::set<int> seen;
                for(const auto& entry:entries) {
                    keys(entry,{"tag","components"},key); ComponentConstraint c{entry["tag"].as<int>(),entry["components"].as<std::vector<int>>()};
                    if(c.tag<=0||!seen.insert(c.tag).second||c.components.empty()) throw std::runtime_error("Invalid FSI constraint tag");
                    std::set<int> components; for(int i:c.components) if(i<0||i>=Space3::dimension||!components.insert(i).second) throw std::runtime_error("Invalid FSI constraint component");
                    output.push_back(c);
                }
            };
            constraints("fluid_constraints",domain.fluid_constraints); constraints("mesh_constraints",domain.mesh_constraints); constraints("solid_constraints",domain.solid_constraints);
            if(const auto supports=d["wall_supports"]) {
                if(!supports.IsSequence()) throw std::runtime_error("fsi.domains.wall_supports must be a sequence");
                for(const auto& entry:supports) {
                    keys(entry,{"tag","stiffness","damping","normal_only"},"fsi.domains.wall_supports");
                    const int tag=entry["tag"].as<int>();
                    const auto spring=entry["stiffness"],dashpot=entry["damping"];
                    if(tag<=0||tag==domain.solid_interface||(!spring&&!dashpot))
                        throw std::runtime_error("Invalid FSI wall support tag or missing coefficient");
                    WallSupport value{spring?spring.as<double>():0.,dashpot?dashpot.as<double>():0.};
                    if(entry["normal_only"]) value.normal_only=entry["normal_only"].as<bool>();
                    if(!std::isfinite(value.stiffness)||!std::isfinite(value.damping)||value.stiffness<0||value.damping<0)
                        throw std::runtime_error("FSI wall support coefficients must be finite and nonnegative");
                    if(!domain.wall_supports.emplace(tag,value).second)
                        throw std::runtime_error("Duplicate FSI wall support tag");
                }
            }
        }
        if(const auto b=f["inlet"]) {
            keys(b,{"tag","value","origin","gradient","ramp_time","flow_rate"},"fsi.inlet");
            FluidBoundary inlet; inlet.tag=b["tag"].as<int>();
            if(const auto q=b["flow_rate"]) {
                if(b["value"]||b["origin"]||b["gradient"]) throw std::runtime_error("FSI flow_rate excludes affine inlet parameters");
                v.inlet_flow=read_inlet_profile(q,inlet);
            } else inlet.value=vector3(b["value"],"fsi.inlet.value");
            if(b["origin"]) inlet.origin=vector3(b["origin"],"fsi.inlet.origin");
            if(const auto g=b["gradient"]) {
                if(!g.IsSequence()||g.size()!=3) throw std::runtime_error("FSI inlet gradient requires three rows");
                for(int i=0;i<3;++i) {const auto row=vector3(g[i],"fsi.inlet.gradient"); for(int j=0;j<3;++j) inlet.gradient[3*i+j]=row[j];}
            }
            if(b["ramp_time"]) inlet.ramp_time=b["ramp_time"].as<double>();
            if(!v.elastic||v.domains.solid_mesh.empty()||inlet.tag<=0||inlet.tag==v.domains.fluid_interface||
               std::find(v.domains.pressure_tags.begin(),v.domains.pressure_tags.end(),inlet.tag)!=v.domains.pressure_tags.end()||
               !std::isfinite(inlet.ramp_time)||inlet.ramp_time<0) throw std::runtime_error("Invalid FSI inlet");
            v.inlet=inlet;
        }
        if(const auto initial=f["initial_field_file"]) {
            const auto file=initial.as<std::string>();
            if(file.empty()||!v.inlet_flow)
                throw std::runtime_error("FSI initial field requires a file and inlet.flow_rate");
            v.initial_field_file=(directory/file).lexically_normal();
        }
        if(v.solid_law!=SolidLaw::linear && !v.elastic) throw std::runtime_error("Nonlinear FSI material requires an elastic body");
        if(f["svfsi_time_integration"]) {
            v.svfsi_time_integration=f["svfsi_time_integration"].as<bool>();
            if(v.svfsi_time_integration&&(!v.elastic||config.time_integration.scheme!=TimeScheme::generalized_alpha))
                throw std::runtime_error("fsi.svfsi_time_integration requires elastic FSI with generalized_alpha");
        }
        if(const auto rcr=f["rcr_integration"]) {
            const auto name=rcr.as<std::string>();
            v.endpoint_rcr=name=="endpoint_linear";
            if(!v.endpoint_rcr&&name!="stage") throw std::runtime_error("Unknown FSI rcr_integration");
            if(v.endpoint_rcr) {
                if(!v.svfsi_time_integration||v.domains.rcr_outlets.empty())
                    throw std::runtime_error("endpoint_linear requires svfsi_time_integration and RCR outlets");
                for(const auto& port:v.domains.rcr_outlets)
                    if(port.moving_plane_axis>=0||port.distal_pressure_time)
                        throw std::runtime_error("endpoint_linear requires fixed ports and constant distal pressure");
            }
        }
        if(f["young"]) v.young=f["young"].as<double>();
        if(const auto groups=f["young_groups"]){
            if(!groups.IsSequence()||groups.size()==0||groups.size()>4096)
                throw std::runtime_error("fsi.young_groups requires 1..4096 groups");
            for(const auto& entry:groups){
                keys(entry,{"value","cells","density","poisson","material"},"fsi.young_groups");
                FsiConfig::YoungGroup g;g.value=entry["value"].as<double>();
                if(entry["density"])g.density=entry["density"].as<double>();
                if(entry["poisson"])g.poisson=entry["poisson"].as<double>();
                if(entry["material"]){
                    SolidCoefficients unused{};
                    g.law=read_solid_material(entry,"fsi.young_groups",unused);
                }
                g.validate_overrides();
                auto cells=entry["cells"];
                if(!cells.IsSequence()||cells.size()==0||cells.size()>100000)
                    throw std::runtime_error("young group requires nonempty bounded cell IDs");
                for(const auto& cell:cells)g.cells.push_back(cell.as<std::int64_t>());
                std::sort(g.cells.begin(),g.cells.end());
                v.young_groups.push_back(std::move(g));
            }
        }
        if(f["poisson"]) v.poisson=f["poisson"].as<double>();
        if(f["solid_density"]) v.solid_density=f["solid_density"].as<double>();
        if(f["thickness"]) v.thickness=f["thickness"].as<double>();
        if(!(v.young>0 && v.poisson>-1 && v.poisson<.5 && v.solid_density>0 && v.thickness>0) ||
           !std::isfinite(v.young+v.poisson+v.solid_density+v.thickness)) throw std::runtime_error("Invalid FSI solid parameters");
        if(f["dt"]) v.dt=f["dt"].as<double>();
        if(f["steps"]) v.steps=f["steps"].as<int>();
        if(f["mass"]) v.mass=f["mass"].as<double>();
        if(f["damping"]) v.damping=f["damping"].as<double>();
        if(f["stiffness"]) v.stiffness=f["stiffness"].as<double>();
        if(f["pressure"]) v.pressure=f["pressure"].as<double>();
        if(f["density"]) v.density=f["density"].as<double>();
        if(f["viscosity"]) v.viscosity=read_viscosity(f["viscosity"],"fsi.viscosity",v.rheology);
        if(!(v.dt>0 && v.steps>0 && v.mass>0 && v.damping>=0 && v.stiffness>=0 && v.density>0 && v.viscosity>0) ||
            !std::isfinite(v.dt+v.mass+v.damping+v.stiffness+v.pressure+v.density+v.viscosity))
            throw std::runtime_error("Invalid FSI parameters");
    }
    if(const auto block=root["fixed_interface"]) {
        keys(block,{"model","master_mesh","slave","master","match_tolerance","boundaries"},"fixed_interface");
        if(root["time"]||root["time_control"])
            throw std::runtime_error("fixed_interface is steady and does not support time/time_control");
        auto& fixed=config.fixed_interface.emplace();
        const auto model=block["model"].as<std::string>();
        if(model!="scalar"&&model!="elastic")throw std::runtime_error("fixed_interface.model must be scalar or elastic");
        fixed.elastic=model=="elastic";
        auto& domains=fixed.domains;
        domains.reference_projection=true;
        const auto master_mesh=block["master_mesh"].as<std::string>();
        if(master_mesh.empty())throw std::runtime_error("fixed_interface.master_mesh must not be empty");
        domains.solid_mesh=(directory/master_mesh).lexically_normal();
        if(block["match_tolerance"])domains.match_tolerance=block["match_tolerance"].as<double>();
        if(!std::isfinite(domains.match_tolerance)||domains.match_tolerance<=0)
            throw std::runtime_error("fixed_interface.match_tolerance must be finite and positive");
        const auto value=[&](const YAML::Node& v,const std::string& where) -> Space3::Vector<double> {
            if(fixed.elastic)return vector3(v,where);
            const double k=v.as<double>();
            if(!std::isfinite(k))throw std::runtime_error(where+" must be finite");
            return {k,0,0};
        };
        const auto side=[&](const char* name,int& region,int& trace) {
            const auto entry=block[name];
            const auto where=std::string("fixed_interface.")+name;
            if(fixed.elastic)keys(entry,{"region","trace","young","poisson","body_force"},where);
            else keys(entry,{"region","trace","diffusivity","source"},where);
            region=entry["region"].as<int>();
            trace=entry["trace"].as<int>();
            if(region<=0||trace<=0)throw std::runtime_error(where+" requires positive physical tags");
            if(fixed.elastic) {
                auto& material=fixed.materials[region];
                material.young=entry["young"].as<double>(); material.poisson=entry["poisson"].as<double>();
                if(!std::isfinite(material.young)||material.young<=0||!std::isfinite(material.poisson)||
                   material.poisson<=-1||material.poisson>=0.5)throw std::runtime_error(where+" has invalid linear elastic material");
                if(entry["body_force"])fixed.volume_load[region]=value(entry["body_force"],where+".body_force");
            } else {
                const double k=entry["diffusivity"].as<double>();
                if(!std::isfinite(k)||k<=0)throw std::runtime_error(where+".diffusivity must be finite and positive");
                fixed.diffusivity[region]=k;
                if(entry["source"])fixed.volume_load[region]=value(entry["source"],where+".source");
            }
        };
        side("slave",domains.fluid_region,domains.fluid_interface);
        side("master",domains.solid_region,domains.solid_interface);
        if(domains.fluid_region==domains.solid_region||domains.fluid_interface==domains.solid_interface)
            throw std::runtime_error("fixed_interface requires distinct volume tags and distinct trace tags");
        const auto boundaries=block["boundaries"];
        if(!boundaries.IsSequence())throw std::runtime_error("fixed_interface.boundaries must be a sequence");
        for(const auto& b:boundaries) {
            keys(b,{"tag","type","value"},"fixed_interface.boundaries");
            const int tag=b["tag"].as<int>();
            if(tag<=0||tag==domains.fluid_interface||tag==domains.solid_interface)
                throw std::runtime_error("fixed_interface boundary data require an exterior tag");
            if(fixed.dirichlet.count(tag)||fixed.natural.count(tag))throw std::runtime_error("Duplicate fixed_interface boundary tag");
            const auto type=b["type"].as<std::string>();
            const auto prescribed=type=="dirichlet";
            if(!prescribed&&type!=(fixed.elastic?"traction":"outward_flux"))
                throw std::runtime_error("Unsupported fixed_interface boundary type for "+model);
            (prescribed?fixed.dirichlet:fixed.natural)[tag]=value(b["value"],"fixed_interface.boundaries.value");
        }
        if(fixed.dirichlet.empty())throw std::runtime_error("fixed_interface requires a Dirichlet exterior face");
    }
    if(config.is(PhysicsModel::stokes2d)||config.is(PhysicsModel::scalar3d)) {
        if(root["time"]||root["time_control"])throw std::runtime_error("stokes2d and scalar3d currently require static data without time/time_control");
    }
    if(config.is(PhysicsModel::fsi)&&config.fsi.domains.reference_projection&&!config.fsi.domains.rcr_outlets.empty())
        throw std::runtime_error("Reference projection FSI does not yet support RCR ports");
    if(const auto f=root["stokes2d"]) {
        keys(f,{"viscosity","velocity_basis","manufactured","source","boundaries"},"stokes2d");
        auto& c=config.stokes2d;
        if(f["viscosity"])c.viscosity=f["viscosity"].as<double>();
        if(!(c.viscosity>0)||!std::isfinite(c.viscosity))throw std::runtime_error("stokes2d.viscosity must be positive and finite");
        if(f["velocity_basis"]) {
            const auto name=f["velocity_basis"].as<std::string>();
            if(name=="hierarchical")c.velocity_basis=StokesVelocityBasis::hierarchical;
            else if(name!="nodal")throw std::runtime_error("stokes2d.velocity_basis must be nodal or hierarchical");
        }
        if(f["manufactured"])c.manufactured=f["manufactured"].as<std::string>();
        if(!c.manufactured.empty()&&c.manufactured!="patch"&&c.manufactured!="trigonometric")throw std::runtime_error("Unknown stokes2d manufactured solution");
        const auto vector2=[&](const YAML::Node& node,const std::string& where) {
            if(!node.IsSequence()||node.size()!=2)throw std::runtime_error(where+" requires two physical components");
            std::array<Stokes2DPolynomial,2> values;
            for(int i=0;i<2;++i)values[i].polynomial=static_polynomial<6>(node[i],where+"["+std::to_string(i)+"]");
            return values;
        };
        if(!c.manufactured.empty()) {
            if(f["source"]||f["boundaries"])throw std::runtime_error("Manufactured stokes2d supplies its own source and all velocity traces");
        } else {
            if(f["source"])c.source=vector2(f["source"],"stokes2d.source");
            if(!f["boundaries"].IsSequence()||!f["boundaries"].size())throw std::runtime_error("stokes2d.boundaries must be nonempty");
            std::set<std::string> seen;
            for(const auto& b:f["boundaries"]) {
                keys(b,{"region","type","value"},"stokes2d.boundaries");
                Stokes2DBoundary bc;bc.region=b["region"].as<std::string>();
                if(bc.region.empty()||!seen.insert(bc.region).second)throw std::runtime_error("Duplicate or empty stokes2d boundary region");
                if(b["type"].as<std::string>()!="velocity")throw std::runtime_error("stokes2d boundaries require prescribed velocity");
                bc.value=vector2(b["value"],"stokes2d.boundaries.value");c.boundaries.push_back(bc);
            }
        }
    }
    if(const auto f=root["scalar3d"]) {
        keys(f,{"degree","assembly","diffusivity","manufactured","source","boundaries"},"scalar3d");
        auto& c=config.scalar3d;
        if(f["degree"])c.degree=f["degree"].as<int>();
        if(c.degree<1||c.degree>3)throw std::runtime_error("scalar3d.degree must be 1, 2 or 3");
        if(f["assembly"]) {
            const auto assembly=f["assembly"].as<std::string>();
            if(assembly=="partial_assembly")c.assembly=Scalar3DAssembly::partial_assembly;
            else if(assembly!="assembled")throw std::runtime_error("Unknown scalar3d assembly mode");
        }
        if(c.degree==1&&c.assembly!=Scalar3DAssembly::assembled)
            throw std::runtime_error("scalar3d partial_assembly requires Hex degree 2 or 3");
        if(f["diffusivity"])c.diffusivity=f["diffusivity"].as<double>();
        if(!(c.diffusivity>0)||!std::isfinite(c.diffusivity))throw std::runtime_error("scalar3d.diffusivity must be positive and finite");
        if(f["manufactured"])c.manufactured=f["manufactured"].as<std::string>();
        if(!c.manufactured.empty()&&c.manufactured!="linear"&&c.manufactured!="quadratic"&&
           !(c.degree>1&&(c.manufactured=="cubic"||c.manufactured=="sine")))
            throw std::runtime_error("Unknown or unsupported scalar3d manufactured solution for the selected degree");
        if(!c.manufactured.empty()&&f["source"])throw std::runtime_error("Manufactured scalar3d supplies its own source");
        if(f["source"])c.source.polynomial=static_polynomial<10>(f["source"],"scalar3d.source");
        c.boundaries=read_boundaries3d(f["boundaries"],"scalar3d.boundaries",!c.manufactured.empty());
    }
    if(const auto f=root["heat_mass3d"]) {
        if(root["time"]||root["time_control"])
            throw std::runtime_error("heat_mass3d uses fixed backward Euler steps without time/time_control");
        config.heat_mass3d=read_heat_mass3d(f);
    }
    if(const auto f=root["scalar2d"]) {
        keys(f,{"degree","mode","diffusivity","capacity","reaction","dt","steps","manufactured","manufactured_rate","source","initial","boundaries","regions","capacity_regions","reaction_regions","source_regions"},"scalar2d");
        auto& c=config.scalar2d;
        if(f["degree"])c.degree=f["degree"].as<int>();
        if(c.degree!=1&&c.degree!=2)throw std::runtime_error("scalar2d.degree must be 1 or 2");
        const auto mode=f["mode"].as<std::string>();
        if(mode=="diffusion")c.transient=true;
        else if(mode!="poisson")throw std::runtime_error("scalar2d.mode must be poisson or diffusion");
        if(f["diffusivity"])c.diffusivity=scalar_diffusivity(f["diffusivity"],"scalar2d.diffusivity");
        if(f["capacity"])c.capacity=scalar_capacity(f["capacity"],"scalar2d.capacity","Invalid scalar2d coefficients/time");
        if(f["reaction"])c.reaction=scalar_reaction(f["reaction"],"scalar2d.reaction",
            "scalar2d.reaction must be a nonnegative finite number or an affine reaction");
        if(f["dt"])c.dt=f["dt"].as<double>();
        if(f["steps"])c.steps=f["steps"].as<int>();
        const double coefficient_sum=c.capacity.is_constant()?(c.diffusivity.is_constant()&&c.diffusivity.is_isotropic()?
            c.diffusivity.constant()[0]+c.capacity.constant()+c.dt:c.capacity.constant()+c.dt):c.dt;
        if(!(c.dt>0&&c.steps>0)||!std::isfinite(coefficient_sum))throw std::runtime_error("Invalid scalar2d coefficients/time");
        if(f["manufactured"])c.manufactured=f["manufactured"].as<std::string>();
        if(!c.manufactured.empty()&&c.manufactured!="affine"&&c.manufactured!="quadratic"&&c.manufactured!="sine")throw std::runtime_error("Unknown scalar2d manufactured solution");
        if(f["manufactured_rate"])c.manufactured_rate=f["manufactured_rate"].as<double>();
        if(!std::isfinite(c.manufactured_rate)||(!c.transient&&c.manufactured_rate!=0))throw std::runtime_error("Invalid manufactured time rate");
        if(!c.manufactured.empty()&&f["source_regions"])
            throw std::runtime_error("Manufactured scalar2d cannot use source_regions");
        if(!c.manufactured.empty()&&(f["source"]||f["initial"]||f["regions"]))throw std::runtime_error("Manufactured scalar2d selects its own forcing/initial state and one diffusivity law");
        if(f["source"])c.source=scalar_function(f["source"],"scalar2d.source");
        if(f["initial"])c.initial=scalar_function(f["initial"],"scalar2d.initial");
        if(const auto sources=f["source_regions"]) {
            if(!sources.IsMap())throw std::runtime_error("scalar2d.source_regions must map tags/names to source functions");
            for(const auto& entry:sources) {
                const auto name=entry.first.as<std::string>();
                const auto source=scalar_function(entry.second,"scalar2d.source_regions."+name);
                if(!c.source_regions.emplace(name,source).second)throw std::runtime_error("Duplicate scalar2d source region");
            }
        }
        if(f["regions"]) {
            if(!f["regions"].IsMap())throw std::runtime_error("scalar2d.regions must map tags/names to diffusivity");
            for(const auto& entry:f["regions"]) {
                const auto name=entry.first.as<std::string>();
                const auto material=scalar_diffusivity(entry.second,"scalar2d.regions."+name);
                if(!c.regions.emplace(name,material).second)throw std::runtime_error("Invalid scalar2d material region");
            }
        }
        if(const auto capacities=f["capacity_regions"]) {
            if(!capacities.IsMap())throw std::runtime_error("scalar2d.capacity_regions must map tags/names to positive capacity");
            for(const auto& entry:capacities) {
                const auto name=entry.first.as<std::string>();
                const auto capacity=scalar_capacity(entry.second,"scalar2d.capacity_regions."+name,
                    "scalar2d.capacity_regions values must be positive finite numbers or affine capacities");
                if(!c.capacity_regions.emplace(name,capacity).second)throw std::runtime_error("Duplicate scalar2d capacity region");
            }
        }
        if(const auto reactions=f["reaction_regions"]) {
            if(!reactions.IsMap())throw std::runtime_error("scalar2d.reaction_regions must map tags/names to nonnegative reaction");
            for(const auto& entry:reactions) {
                const auto name=entry.first.as<std::string>();
                const auto reaction=scalar_reaction(entry.second,"scalar2d.reaction_regions."+name,
                    "scalar2d.reaction_regions values must be nonnegative finite numbers or affine reactions");
                if(!c.reaction_regions.emplace(name,reaction).second)throw std::runtime_error("Duplicate scalar2d reaction region");
            }
        }
        if(!f["boundaries"].IsSequence()||f["boundaries"].size()==0)throw std::runtime_error("scalar2d.boundaries must be nonempty");
        for(const auto& b:f["boundaries"]) {
            keys(b,{"region","type","value","coefficient"},"scalar2d.boundaries");
            ScalarBoundary bc; bc.region=b["region"].as<std::string>();
            const auto type=b["type"].as<std::string>();
            if(type=="neumann")bc.type=ScalarBoundary::Type::neumann;
            else if(type=="robin")bc.type=ScalarBoundary::Type::robin;
            else if(type!="dirichlet")throw std::runtime_error("Unknown scalar2d boundary type");
            if(bc.type==ScalarBoundary::Type::robin) {
                bc.robin_coefficient=scalar_robin_coefficient(b["coefficient"],"scalar2d.boundaries.coefficient");
            } else if(b["coefficient"])throw std::runtime_error("coefficient requires Robin boundary");
            if(c.manufactured.empty())bc.value=scalar_function(b["value"],"scalar2d boundary value");
            else if(b["value"])throw std::runtime_error("Manufactured boundary values are generated from the exact solution");
            c.boundaries.push_back(bc);
        }
        if(c.transient&&(c.has_time_series_data()||c.has_time_reaction()||c.has_time_robin())) {
            const double end=c.dt*c.steps;
            if(!std::isfinite(end))throw std::runtime_error("Invalid scalar2d final time");
            auto& events=config.time_control.events;
            const auto add_events=[&](const std::shared_ptr<const ScalarTimeSeries>& samples) {
                if(!samples)return;
                for(const auto& sample:*samples)
                    if(sample[0]>0&&sample[0]<end)events.push_back(sample[0]);
            };
            // All configured loads and operator tables contribute, including unused fallbacks.
            // Initial data is sampled only at t=0 and adds no future events.
            add_events(c.source.time_series);
            for(const auto& region:c.source_regions)add_events(region.second.time_series);
            for(const auto& boundary:c.boundaries) {
                add_events(boundary.value.time_series);
                if(boundary.type==ScalarBoundary::Type::robin)add_events(boundary.robin_coefficient.time_series());
            }
            add_events(c.reaction.time_series());
            for(const auto& region:c.reaction_regions)add_events(region.second.time_series());
            std::sort(events.begin(),events.end());
            events.erase(std::unique(events.begin(),events.end()),events.end());
        }
    }
    if (const auto solver = root["solver"]) {
        keys(solver, {"relative_tolerance", "absolute_tolerance", "maximum_iterations", "fields", "pc_recipe"}, "solver");
        if(config.is(PhysicsModel::heat_mass3d)&&solver["pc_recipe"])
            throw std::runtime_error("heat_mass3d does not support solver.pc_recipe");
        if (solver["pc_recipe"]) config.solver.pc_recipe = solver["pc_recipe"].as<std::string>();
        if(!config.solver.pc_recipe.empty()) {
            const auto& recipe=config.solver.pc_recipe;
            if(recipe!="physics"&&recipe!="quantity"&&recipe!="hybrid"&&recipe!="added_mass"&&recipe!="monolithic_mg") throw std::runtime_error("Unknown solver.pc_recipe");
            if(!config.is(PhysicsModel::fluid)&&!config.is(PhysicsModel::fsi)) throw std::runtime_error("solver.pc_recipe currently requires independent fluid or FSI");
            if(recipe=="added_mass"&&!config.is(PhysicsModel::fsi)) throw std::runtime_error("solver.pc_recipe added_mass requires FSI");
            if(recipe=="monolithic_mg"&&!config.is(PhysicsModel::fsi)) throw std::runtime_error("solver.pc_recipe monolithic_mg requires FSI");
        }
        if (solver["relative_tolerance"]) config.solver.relative_tolerance = solver["relative_tolerance"].as<double>();
        if (solver["absolute_tolerance"]) config.solver.absolute_tolerance = solver["absolute_tolerance"].as<double>();
        if (solver["maximum_iterations"]) config.solver.maximum_iterations = solver["maximum_iterations"].as<int>();
        if(const auto fields=solver["fields"]) {
            if(!fields.IsMap()||fields.size()==0) throw std::runtime_error("solver.fields must be a nonempty mapping");
            if(!(config.is(PhysicsModel::fluid)||config.is(PhysicsModel::solid)||config.is(PhysicsModel::fsi)||
                config.is(PhysicsModel::thermoelastic)||
                (config.is(PhysicsModel::motion)&&config.motion.mode!=MotionConfig::Mode::rigid)))
                throw std::runtime_error("solver.fields requires a nonlinear solver entry");
            for(const auto& entry:fields) {
                const auto name=entry.first.as<std::string>(); const auto& f=entry.second;
                keys(f,{"residual_scale","absolute_tolerance","relative_tolerance","constraint_scale","constraint_tolerance"},"solver.fields."+name);
                FieldTolerance t;
                t.absolute_tolerance=t.constraint_tolerance=config.solver.absolute_tolerance;
                t.relative_tolerance=config.solver.relative_tolerance;
                if(!f["residual_scale"]) throw std::runtime_error("Missing residual_scale for field "+name);
                t.residual_scale=f["residual_scale"].as<double>();
                if(f["absolute_tolerance"]) t.absolute_tolerance=f["absolute_tolerance"].as<double>();
                if(f["relative_tolerance"]) t.relative_tolerance=f["relative_tolerance"].as<double>();
                if(f["constraint_scale"]) t.constraint_scale=f["constraint_scale"].as<double>();
                if(f["constraint_tolerance"]) t.constraint_tolerance=f["constraint_tolerance"].as<double>();
                if(!(t.residual_scale>0&&t.absolute_tolerance>0&&t.relative_tolerance>=0&&t.relative_tolerance<1&&
                    t.constraint_scale>0&&t.constraint_tolerance>0)||
                    !std::isfinite(t.residual_scale)||!std::isfinite(t.absolute_tolerance)||!std::isfinite(t.relative_tolerance)||
                    !std::isfinite(t.constraint_scale)||!std::isfinite(t.constraint_tolerance))
                    throw std::runtime_error("Invalid field tolerance or scale: "+name);
                if(!config.solver.fields.emplace(name,t).second) throw std::runtime_error("Duplicate solver field: "+name);
            }
            if(config.is(PhysicsModel::thermoelastic)&&(config.solver.fields.size()!=2||
               !config.solver.fields.count("structure")||!config.solver.fields.count("temperature")))
                throw std::runtime_error("Thermoelastic solver.fields must specify structure and temperature");
        }
    }
    const auto& solver = config.solver;
    if (!std::isfinite(solver.relative_tolerance) || solver.relative_tolerance <= 0.0 || solver.relative_tolerance >= 1.0 ||
        !std::isfinite(solver.absolute_tolerance) || solver.absolute_tolerance <= 0.0 || solver.maximum_iterations <= 0)
        throw std::runtime_error("Invalid solver tolerances or maximum_iterations");
    validate_fluid_coupling(config);
    if(config.time_integration.scheme==TimeScheme::generalized_alpha&&
       !config.transient())
        throw std::runtime_error("generalized_alpha requires transient fluid, solid, ALE or FSI");
    if(config.time_integration.scheme==TimeScheme::bdf2 &&
       !config.transient())
        throw std::runtime_error("BDF2 requires transient standalone fluid, solid, ALE or FSI");
    return config;
}
} // namespace eonsim
