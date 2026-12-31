#pragma once
#include "state.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>

namespace eonsim::fsi_detail {

// One SI row per distinct point in the joined reference geometry. The same
// velocity/acceleration describes the ALE and the wall on their common trace.
// The reference is already loaded: do not add a second displacement.
using MotionField = std::vector<std::array<double,6>>;

inline MotionField read_motion(MPI_Comm comm,const MeshPartition& mesh,bool supported) {
    char path[PETSC_MAX_PATH_LEN]{};
    PetscBool enabled=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-fsi_initial_motion",path,sizeof path,&enabled));
    if(!enabled) return {};
    using Row=std::array<double,9>;
    static_assert(sizeof(Row)==9*sizeof(double));
    auto xyz=[](const Row& r){return Point{r[0],r[1],r[2]};};
    std::int64_t local=mesh.owned_nodes,count=0;
    collective::check(comm,MPI_Allreduce(&local,&count,1,MPI_INT64_T,MPI_SUM,comm));
    std::vector<Row> rows;
    MotionField field;
    collective::local_stage(comm,"FSI motion input",[&]{
        if(!supported||mesh.reference_projection||count<=0||count>std::numeric_limits<int>::max()/9)
            throw std::runtime_error("Initial motion requires matching elastic svFSI with an initial fluid field");
        rows.resize(count);
        field.resize(mesh.nodes.size());
        if(mesh.rank) return;
        std::ifstream file(path);
        if(!file) throw std::runtime_error("Cannot open initial motion file");
        std::string line;
        std::istringstream in;
        in.imbue(std::locale::classic());
        for(auto& r:rows) {
            if(!std::getline(file,line)) throw std::runtime_error("Incomplete initial motion");
            in.clear();
            in.str(line);
            for(auto& x:r) if(!(in>>x)||!std::isfinite(x))
                throw std::runtime_error("Invalid initial motion row");
            if(!(in>>std::ws).eof()) throw std::runtime_error("Extra initial motion column");
        }
        if(!(file>>std::ws).eof()||file.bad()) throw std::runtime_error("Extra initial motion row");
        std::sort(rows.begin(),rows.end());
        for(std::size_t i=1;i<rows.size();++i) if(xyz(rows[i-1])==xyz(rows[i]))
            throw std::runtime_error("Duplicate initial motion coordinate");
    });
    collective::check(comm,MPI_Bcast(rows.data(),static_cast<int>(9*count),MPI_DOUBLE,0,comm));
    collective::local_stage(comm,"FSI motion mapping",[&]{
        for(std::size_t i=0;i<field.size();++i) {
            const auto& p=mesh.nodes[i].position;
            const auto it=std::lower_bound(rows.begin(),rows.end(),p,
                [&](const Row& r,const Point& key){return xyz(r)<key;});
            if(it==rows.end()||xyz(*it)!=p) throw std::runtime_error("Missing initial motion coordinate");
            std::copy_n(it->begin()+3,6,field[i].begin());
        }
    });
    EONSIM_PETSC(PetscPrintf(comm,"fsi_initial_motion nodes=%lld matched=1\n",static_cast<long long>(count)));
    return field;
}

template<class Layout>
void initialize_motion(MPI_Comm comm,const MeshPartition& mesh,const FsiConfig& f,
                       const ReducedLayout& reduced,const MotionField& field,FsiAcceptedState& state) {
    if(field.empty()) return;
    collective::local_stage(comm,"FSI motion consistency",[&]{
        for(std::size_t n=0;n<field.size();++n) {
            const bool solid=node_in_region(mesh,n,f.domains.solid_region);
            const bool fluid=node_in_region(mesh,n,f.domains.fluid_region);
            const auto& tags=mesh.node_boundary_tags[n];
            const auto has=[&](int tag){return std::find(tags.begin(),tags.end(),tag)!=tags.end();};
            for(int c=0;c<3;++c) {
                const double v=field[n][c],a=field[n][c+3];
                const auto k=3*n+c;
                const auto constrained=[&](const auto& constraints){
                    return std::any_of(constraints.begin(),constraints.end(),[&](const auto& bc){
                        return has(bc.tag)&&std::find(bc.components.begin(),bc.components.end(),c)!=bc.components.end();
                    });
                };
                if((v!=0.||a!=0.)&&((solid&&constrained(f.domains.solid_constraints))||
                   (fluid&&(has(f.inlet->tag)||constrained(f.domains.mesh_constraints)))))
                    throw std::runtime_error("Initial motion conflicts with a fixed component");
                if(reduced.interface_nodes[n]) {
                    if(!solid||!fluid||std::abs(state.physical[Layout::dof(n,c)]-v)>1.e-12)
                        throw std::runtime_error("Initial fluid and wall trace velocities disagree");
                    state.fluid_rate[k]=a;
                }
                if(fluid) {
                    state.mesh_velocity[k]=v;
                    state.mesh_acceleration[k]=a;
                }
                if(solid) {
                    const auto slot=Layout::dof(n,Layout::structure_offset+c);
                    state.physical[slot]=v;
                    state.solid_acceleration[k]=a;
                    const auto column=reduced.local[slot];
                    if(column>=0) state.accepted[column]=v;
                }
            }
        }
    });
}

} // namespace eonsim::fsi_detail
