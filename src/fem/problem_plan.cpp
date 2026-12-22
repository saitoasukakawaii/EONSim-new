#include "eonsim/problem_plan.hpp"
#include <array>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace eonsim {
namespace {
std::string quote(const std::string& value) {
    std::ostringstream s;s<<'"';
    for(unsigned char c:value) {
        switch(c) {case '"':s<<"\\\"";break;case '\\':s<<"\\\\";break;
            case '\n':s<<"\\n";break;case '\r':s<<"\\r";break;case '\t':s<<"\\t";break;
            default:if(c<32)s<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else s<<char(c);}
    }
    s<<'"';return s.str();
}
}
void emit_problem_plan(MPI_Comm comm,const MeshPartition& mesh,const ProblemPlan& plan) {
    int rank=0,ranks=0;MPI_Comm_rank(comm,&rank);MPI_Comm_size(comm,&ranks);
    std::vector<GlobalId> local,global;
    for(const auto& field:plan.fields)local.push_back(field.owned_dofs);
    local.push_back(plan.owned_constraints);local.push_back(plan.owned_graph_entries);
    local.push_back(mesh.topological_dimension==2?mesh.edges.size():(mesh.general3d?mesh.faces3.size():mesh.boundary.size()));
    // The report schema is constructed by the same native driver on every rank.
    int count=static_cast<int>(local.size()),lo=0,hi=0;
    MPI_Allreduce(&count,&lo,1,MPI_INT,MPI_MIN,comm);MPI_Allreduce(&count,&hi,1,MPI_INT,MPI_MAX,comm);
    if(lo!=hi)throw std::runtime_error("Prepared field schemas disagree across ranks");
    global.resize(local.size());MPI_Allreduce(local.data(),global.data(),count,MPI_INT64_T,MPI_SUM,comm);
    std::array<GlobalId,2+volume_types.size()> types{},all_types{};
    if(mesh.topological_dimension==2)for(const auto& c:mesh.cells2)++types[c.vertices==3?0:1];
    else {
        const auto counts=volume_counts(mesh);
        for(std::size_t i=0;i<counts.size();++i)types[2+i]=counts[i];
    }
    MPI_Allreduce(types.data(),all_types.data(),types.size(),MPI_INT64_T,MPI_SUM,comm);
    if(rank)return;
    std::ostringstream s;s<<std::setprecision(17);
    s<<"{\"schema_version\":1,\"mode\":\"inspect\",\"model\":"<<quote(plan.model)
     <<",\"native_entry\":"<<quote(plan.native_entry)<<",\"ranks\":"<<ranks
     <<",\"mesh\":{\"dimension\":"<<mesh.topological_dimension<<",\"nodes\":"<<mesh.global_nodes
     <<",\"cells\":"<<mesh.global_cells<<",\"fingerprint\":"<<quote(std::to_string(mesh.fingerprint))<<",\"cell_types\":{";
    std::string volume_basis;
    bool first=true;
    for(std::size_t i=0;i<all_types.size();++i)if(all_types[i]) {
        if(!first)s<<',';
        first=false;
        s<<quote(i<2?(i==0?"Tri3":"Quad4"):volume_types[i-2].name)<<':'<<all_types[i];
        if(i>=2) {
            if(!volume_basis.empty())volume_basis+=", ";
            volume_basis+=volume_types[i-2].basis;
        }
    }
    s<<"}},\"fields\":[";
    for(std::size_t i=0;i<plan.fields.size();++i) {
        if(i)s<<',';
        const auto& field=plan.fields[i];
        s<<"{\"name\":"<<quote(field.name)<<",\"basis\":"<<quote(field.native_volume_basis?volume_basis:field.basis)
         <<",\"components\":"<<field.components<<",\"dofs\":"<<global[i]<<'}';
    }
    const auto n=plan.fields.size();
    s<<"],\"constraints\":"<<global[n]<<",\"graph_entries\":"<<global[n+1]<<",\"boundary_facets\":"<<global[n+2]
     <<",\"interface\":"<<quote(mesh.reference_projection?"reference_projection":"matching")<<",\"physical_names\":[";
    first=true;for(const auto& name:mesh.physical_names){if(!first)s<<',';first=false;
        s<<"{\"dimension\":"<<name.first.first<<",\"tag\":"<<name.first.second<<",\"name\":"<<quote(name.second)<<'}';}
    s<<']';
    if(plan.fluid_domains)
        s<<",\"fluid_domains\":"<<plan.fluid_domains<<",\"closed_fluid_domains\":"<<plan.closed_fluid_domains;
    s<<",\"operator\":"<<quote(plan.operator_kind)<<",\"preconditioner\":"<<quote(plan.preconditioner)
     <<",\"gauge\":"<<quote(plan.gauge)<<",\"time_scheme\":"<<quote(plan.time_scheme)
     <<",\"evaluation_time\":"<<plan.evaluation_time<<",\"events\":[";
    for(std::size_t i=0;i<plan.events.size();++i){if(i)s<<',';s<<plan.events[i];}
    s<<"],\"solver_tolerances\":{\"relative\":"<<plan.relative_tolerance<<",\"absolute\":"<<plan.absolute_tolerance<<'}'
     <<",\"output\":"<<quote(plan.output.string())<<",\"restart_supported\":"<<(plan.restart_supported?"true":"false")
     <<",\"restart_signature\":"<<quote(plan.restart_signature)<<",\"stages_evaluated\":"<<plan.stages_evaluated
     <<",\"validation_scope\":\"native setup and reported stages; no solve or time advance; future stage data are checked when evaluated\"}";
    std::cout<<"problem_plan="<<s.str()<<"\nstatus=validated\n";
}
} // namespace eonsim
