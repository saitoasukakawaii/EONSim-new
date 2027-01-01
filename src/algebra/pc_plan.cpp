#include "../core/collective_stage.hpp"
#include "preconditioner/pc_internal.hpp"
#include "preconditioner/rev_mode.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <set>
#include <fstream>

namespace eonsim {
namespace {
using pc_detail::common_check;
using pc_detail::PlanOptions;
using D=DofDomain; using Q=DofQuantity;
struct Spec {
    std::string name; int select; bool schur; std::vector<Spec> children;
    Spec(std::string n,int s,bool h=false,std::vector<Spec> c={}):
        name(std::move(n)),select(s),schur(h),children(std::move(c)) {}
};
bool selected(const DofKey& key,int choice) {
    switch(choice) {
    case 0:return true;
    case 1:return key.domain==D::fluid;
    case 2:return key.domain==D::solid;
    case 3:return key.domain==D::mesh;
    case 4:return key.quantity==Q::velocity;
    case 5:return key.quantity==Q::pressure;
    case 6:return key.quantity==Q::velocity||key.quantity==Q::pressure;
    }
    return false;
}
PcBlock build(MPI_Comm comm,const AlgebraLayout& layout,const Spec& spec,
              const std::vector<PetscInt>& roots,const std::vector<PetscInt>& parent_rows) {
    PcBlock node; node.name=spec.name; node.schur=spec.schur;
    node.root_rows=roots; node.parent_rows=parent_rows;
    PetscInt count=roots.size(); int rank=0; MPI_Comm_rank(comm,&rank);
    if(MPI_Exscan(&count,&node.begin,1,MPIU_INT,MPI_SUM,comm)!=MPI_SUCCESS ||
       MPI_Allreduce(&count,&node.global,1,MPIU_INT,MPI_SUM,comm)!=MPI_SUCCESS)
        throw std::runtime_error("PC plan count communication failed");
    if(rank==0) node.begin=0;
    if(spec.name=="root") common_check(comm,node.begin==layout.begin&&node.global==layout.global,
        "root ownership is inconsistent with distributed counts");
    if(node.global==0) throw std::runtime_error("PC plan globally empty block: "+spec.name);
    if(spec.name=="pressure") {
        // A rank with no owned pressure rows still participates and writes a header.
        char prefix[PETSC_MAX_PATH_LEN]{};
        PetscBool enabled=PETSC_FALSE;
        const auto error=PetscOptionsGetString(nullptr,nullptr,"-pc_plan_pressure_trace",
                                               prefix,sizeof(prefix),&enabled);
        int local=error?4:enabled?2:1,global=0;
        collective::check(comm,MPI_Allreduce(&local,&global,1,MPI_INT,MPI_BOR,comm));
        if(global!=1&&global!=2)
            throw std::runtime_error("Set -pc_plan_pressure_trace on all ranks or none");
        if(global==2) collective::local_stage(comm,"Pressure row trace",[&] {
            const std::string base(prefix);
            if(base.empty()||base.size()+1>=sizeof(prefix))
                throw std::runtime_error("Expected a nonempty pressure trace file prefix");
            std::ofstream file(base+"-"+std::to_string(rank)+".csv");
            file<<"rank,pressure_row,parent_row,root_row,entity,interface\n";
            for(std::size_t i=0;i<roots.size();++i) {
                const auto index=roots[i]-layout.begin;
                const auto& key=layout.owned_semantics.at(index);
                const int interface_flag=layout.owned_interface.empty()?2:layout.owned_interface.at(index);
                file<<rank<<','<<node.begin+i<<','<<parent_rows[i]<<','<<roots[i]<<','
                    <<key.entity<<','<<interface_flag<<'\n';
            }
            file.close();
            if(!file) throw std::runtime_error("Cannot write pressure trace for "+base);
        });
    }
    if(spec.children.empty()) return node;
    std::vector<int> hits(roots.size(),0);
    for(const auto& child:spec.children) {
        std::vector<PetscInt> subroots,indices;
        for(std::size_t i=0;i<roots.size();++i) if(selected(layout.owned_semantics.at(roots[i]-layout.begin),child.select)) {
            ++hits[i]; subroots.push_back(roots[i]); indices.push_back(node.begin+i);
        }
        node.children.push_back(build(comm,layout,child,subroots,indices));
    }
    common_check(comm,std::all_of(hits.begin(),hits.end(),[](int n){return n==1;}),
                 "children must cover parent exactly once at "+spec.name);
    return node;
}
// Canonical node ownership keeps all active components of a group on one rank.
// Domain/kind/space/mode distinguish different entities sharing a numeric ID.
void decorate(MPI_Comm comm,const AlgebraLayout& layout,PcBlock& node,const PlanOptions& options) {
    const auto velocity_solver=options.velocity_solver,pressure_approx=options.pressure_approx;
    const bool nodal=pressure_approx==2;
    // The pressure approximation uses velocity groups. The structural
    // approximation below has its own mixed fluid groups and separate option.
    node.nodal_schur=node.schur&&nodal&&node.split(1).name=="pressure";
    if(node.schur&&pressure_approx>=3&&node.split(1).name=="pressure") node.pressure_schur=pressure_approx;
    if(node.pressure_schur==6) {
        std::map<DofKey,std::vector<PetscInt>> groups;
        for(const auto row:node.split(0).root_rows) {
            auto key=layout.owned_semantics.at(row-layout.begin); key.component=0;
            groups[key].push_back(row);
        }
        for(const auto& group:groups) {
            (group.first.domain==D::solid?node.pressure_structure_groups:node.pressure_fluid_groups).push_back(group.second);
        }
    }
    if(node.name=="velocity") {
        node.coupled_velocity=velocity_solver!=1&&node.children.empty();
        node.twolevel_velocity=(velocity_solver==3||velocity_solver==5)&&node.children.empty();
        node.gamg_velocity=velocity_solver==4&&node.children.empty();
        node.boomeramg_velocity=velocity_solver==6&&node.children.empty();
        node.field_amg_velocity=velocity_solver==7&&node.children.empty();
        node.velocity_aggregate_nodes=options.aggregate_nodes;
        node.rigid_velocity_modes=options.rigid_modes&&(node.twolevel_velocity||node.gamg_velocity||node.field_amg_velocity);
        if(node.twolevel_velocity||node.gamg_velocity||node.boomeramg_velocity||node.field_amg_velocity) {
            if(node.rigid_velocity_modes)
                common_check(comm,layout.owned_reference_coordinates.size()==static_cast<std::size_t>(layout.owned),
                             "rigid velocity coarse space requires owned reference coordinates");
            bool valid=true;
            for(auto row:node.root_rows) {
                const auto offset=row-layout.begin;
                const auto& key=layout.owned_semantics.at(offset);
                node.velocity_semantics.push_back(key);
                if(node.gamg_velocity||node.boomeramg_velocity||node.field_amg_velocity)
                    valid=valid&&(key.kind==DofEntity::body||
                        (key.kind==DofEntity::vertex&&key.mode==0&&key.space==1));
                if(node.rigid_velocity_modes) {
                    const auto& point=layout.owned_reference_coordinates.at(offset);
                    valid=valid&&std::all_of(point.begin(),point.end(),[](double x){return std::isfinite(x);});
                    // Reference-position rotations are defined for the current
                    // nodal P1 velocity space, not arbitrary edge/modal DoFs.
                    valid=valid&&(key.kind==DofEntity::body||
                        (key.kind==DofEntity::vertex&&key.mode==0&&key.space==1));
                    node.velocity_reference_coordinates.push_back(point);
                }
            }
            common_check(comm,valid,"geometric velocity coarse spaces and GAMG require finite P1 vertex data or a scalar body");
        }
        if(nodal) {
            std::map<DofKey,std::vector<PetscInt>> groups;
            for(std::size_t i=0;i<node.root_rows.size();++i) {
                auto key=layout.owned_semantics.at(node.root_rows[i]-layout.begin);
                key.component=0;
                groups[key].push_back(node.begin+static_cast<PetscInt>(i));
            }
            bool valid=true;
            for(auto& group:groups) {
                valid=valid&&!group.second.empty()&&group.second.size()<=3;
                node.velocity_groups.push_back(std::move(group.second));
            }
            common_check(comm,valid,"nodal velocity blocks must contain one to three active components");
        }
    }
    if(options.nodal_structure&&node.name=="fluid") {
        std::map<DofKey,std::vector<PetscInt>> groups;
        for(std::size_t i=0;i<node.root_rows.size();++i) {
            auto key=layout.owned_semantics.at(node.root_rows[i]-layout.begin);
            // The mixed inverse deliberately joins u and p, while preserving
            // entity kind, space and mode (including distinct RCR pressures).
            key.quantity=Q::velocity; key.component=0;
            groups[key].push_back(node.begin+static_cast<PetscInt>(i));
        }
        bool valid=true;
        for(auto& group:groups) {
            valid=valid&&!group.second.empty()&&group.second.size()<=4;
            node.fluid_groups.push_back(std::move(group.second));
        }
        common_check(comm,valid,"nodal fluid blocks must contain one to four active velocity/pressure components");
    }
    for(auto& child:node.children) decorate(comm,layout,child,options);
}

// Independent rows only: eliminated wall constraints/aliases must never create
// a second copy in a fluid or ALE mode. Never infer vector components from i%3.
void field_candidates(MPI_Comm comm,const AlgebraLayout& layout,PcBlock& node) {
    node.requires_unscaled_parent=true;
    if(!node.children.empty()) {
        for(auto& child:node.children) field_candidates(comm,layout,child);
        return;
    }
    const bool pressure=node.name=="pressure",mesh=node.name=="mesh";
    const bool solid=node.name=="solid"||node.name=="structure";
    const auto domain=mesh?D::mesh:solid?D::solid:D::fluid;
    node.near_modes=pressure?1:((solid||(mesh&&layout.ale_elasticity))?6:3);
    const bool rigid=node.near_modes==6;
    bool ok=!rigid||layout.owned_reference_coordinates.size()==layout.owned_semantics.size();
    node.near_components.reserve(node.root_rows.size());
    if(rigid) node.near_coordinates.reserve(node.root_rows.size());
    for(auto row:node.root_rows) {
        if(!ok) break;
        const auto i=row-layout.begin;
        const auto& key=layout.owned_semantics[i];
        const bool port=pressure&&key.kind==DofEntity::boundary;
        const bool vertex=key.kind==DofEntity::vertex&&key.space==1&&key.mode==0;
        ok=key.domain==domain&&(port||vertex)&&(pressure==(key.quantity==Q::pressure));
        node.near_components.push_back(port?3:key.component);
        if(rigid) {
            const auto& x=layout.owned_reference_coordinates[i];
            ok=ok&&std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
            node.near_coordinates.push_back(x);
        }
    }
    common_check(comm,ok,"FSI near-nullspace needs separate P1 fields and finite reference geometry at "+node.name);
}

PcBlock make_pc_plan_impl(MPI_Comm comm,const AlgebraLayout& layout,const PlanOptions& options,
                          bool allow_ports,bool allow_interface=true) {
    const auto choice=options.choice;
    const bool rev_on=pc_detail::rev::requested(comm)!=pc_detail::rev::Mode::off;
    if(rev_on) common_check(comm,choice==1&&options.nodal_trace&&!options.patch&&!options.solid_modes,
                             "REV needs unmodified physics leaves");
    if(options.nodal_upper||options.nodal_correction) common_check(comm,choice==1&&(!options.ports||rev_on)&&!options.patch,
        "nodal_upper or nodal_correction requires the unwrapped physics recipe");
    common_check(comm,layout.owned>=0&&layout.begin>=0&&layout.global>0&&
        static_cast<long long>(layout.begin)+layout.owned<=layout.global,"invalid root ownership range");
    bool owned_order=layout.local_to_global.size()>=static_cast<std::size_t>(layout.owned);
    if(owned_order) for(PetscInt i=0;i<layout.owned;++i) owned_order=owned_order&&layout.local_to_global[i]==layout.begin+i;
    common_check(comm,owned_order,"owned storage must precede ghosts in root order");
    common_check(comm,layout.owned_semantics.size()==static_cast<std::size_t>(layout.owned),"missing owned semantic identities");
    common_check(comm,layout.owned_interface.empty()||layout.owned_interface.size()==layout.owned_semantics.size(),
                 "interface metadata must follow owned semantic rows");
    std::set<DofKey> keys(layout.owned_semantics.begin(),layout.owned_semantics.end());
    common_check(comm,keys.size()==layout.owned_semantics.size(),"duplicate owned semantic identity");
    common_check(comm,std::all_of(layout.owned_semantics.begin(),layout.owned_semantics.end(),[](const DofKey& k) {
        const bool field=(k.domain==D::fluid&&
            ((k.quantity==Q::velocity&&k.component<3)||(k.quantity==Q::pressure&&k.component==0)))||
            (k.domain==D::solid&&k.quantity==Q::velocity&&k.component<3)||
            (k.domain==D::mesh&&k.quantity==Q::displacement&&k.component<3);
        return field&&static_cast<int>(k.kind)<=static_cast<int>(DofEntity::boundary)&&
            (k.kind!=DofEntity::body||(k.domain==D::solid&&k.component==0));
    }),"invalid semantic domain, quantity, entity kind or component");
    if(allow_ports&&options.ports) {
        PcBlock wrapper; wrapper.name="rcr_ports"; wrapper.rcr_ports=true;
        wrapper.begin=layout.begin; wrapper.global=layout.global;
        wrapper.root_rows.resize(layout.owned);
        std::iota(wrapper.root_rows.begin(),wrapper.root_rows.end(),layout.begin);
        wrapper.parent_rows=wrapper.root_rows;
        AlgebraLayout bulk;
        bulk.ale_elasticity=layout.ale_elasticity;
        common_check(comm,layout.owned_reference_coordinates.empty()||
            layout.owned_reference_coordinates.size()==layout.owned_semantics.size(),
            "RCR bulk reference coordinates must follow owned rows");
        for(PetscInt i=0;i<layout.owned;++i) {
            const auto& key=layout.owned_semantics[i];
            if(key.domain==D::fluid&&key.quantity==Q::pressure&&key.kind==DofEntity::boundary)
                wrapper.rcr_port_rows.push_back(layout.begin+i);
            else {
                bulk.owned_semantics.push_back(key);
                if(!layout.owned_reference_coordinates.empty())
                    bulk.owned_reference_coordinates.push_back(layout.owned_reference_coordinates[i]);
                if(!layout.owned_interface.empty()) bulk.owned_interface.push_back(layout.owned_interface[i]);
            }
        }
        bulk.owned=static_cast<PetscInt>(bulk.owned_semantics.size());
        int rank=0; MPI_Comm_rank(comm,&rank);
        MPI_Exscan(&bulk.owned,&bulk.begin,1,MPIU_INT,MPI_SUM,comm);
        if(rank==0) bulk.begin=0;
        collective::check(comm,MPI_Allreduce(&bulk.owned,&bulk.global,1,MPIU_INT,MPI_SUM,comm));
        common_check(comm,bulk.global>0&&bulk.global<layout.global,
            "RCR port correction requires boundary-pressure ports and a nonempty bulk");
        bulk.local_to_global.resize(bulk.owned);
        std::iota(bulk.local_to_global.begin(),bulk.local_to_global.end(),bulk.begin);
        wrapper.children.push_back(make_pc_plan_impl(comm,bulk,options,false));
        wrapper.requires_unscaled_parent=wrapper.children.front().requires_unscaled_parent;
        return wrapper;
    }
    if(choice==5) {
        int counts[3]{},global_counts[3]{};
        for(const auto& key:layout.owned_semantics) ++counts[static_cast<int>(key.domain)];
        collective::check(comm,MPI_Allreduce(counts,global_counts,3,MPI_INT,MPI_SUM,comm));
        common_check(comm,global_counts[0]>0&&global_counts[1]>0&&global_counts[2]>0,
                     "monolithic_mg requires complete fluid/structure/ALE semantics");
        common_check(comm,layout.owned_reference_coordinates.size()==layout.owned_semantics.size()&&
                     layout.owned_interface.size()==layout.owned_semantics.size(),
                     "monolithic_mg requires reference coordinates and interface metadata");
        common_check(comm,std::none_of(layout.owned_semantics.begin(),layout.owned_semantics.end(),[](const DofKey& key) {
            return key.kind==DofEntity::boundary;
        }),"monolithic_mg boundary ports require -pc_plan_rcr_ports true");
        PcBlock plan; plan.name="monolithic_mg"; plan.monolithic_mg=true;
        plan.begin=layout.begin; plan.global=layout.global;
        plan.root_rows.resize(layout.owned); std::iota(plan.root_rows.begin(),plan.root_rows.end(),layout.begin);
        plan.parent_rows=plan.root_rows; plan.monolithic_semantics=layout.owned_semantics;
        plan.monolithic_coordinates=layout.owned_reference_coordinates; plan.monolithic_interface=layout.owned_interface;
        return plan;
    }
    if(allow_interface&&options.patch) {
        common_check(comm,layout.owned_interface.size()==layout.owned_semantics.size(),
                     "interface smoother requires true owned interface metadata");
        PcBlock wrapper; wrapper.name="interface_patch"; wrapper.interface_patch=true;
        wrapper.begin=layout.begin; wrapper.global=layout.global;
        wrapper.root_rows.resize(layout.owned); std::iota(wrapper.root_rows.begin(),wrapper.root_rows.end(),layout.begin);
        wrapper.parent_rows=wrapper.root_rows; wrapper.patch_semantics=layout.owned_semantics;
        wrapper.patch_interface=layout.owned_interface;
        wrapper.patch_single_precision=options.interface.single_precision;
        wrapper.patch_overlap=options.interface.overlap;
        wrapper.patch_maximum_size=options.interface.maximum_size;
        wrapper.patch_refinement_steps=options.interface.refinement_steps;
        wrapper.patch_refinement_tolerance=options.interface.refinement_tolerance;
        wrapper.patch_damping=options.interface.damping;
        wrapper.children.push_back(make_pc_plan_impl(comm,layout,options,false,false));
        wrapper.requires_unscaled_parent=wrapper.children.front().requires_unscaled_parent;
        return wrapper;
    }
    int local[3]{},global[3]{};
    for(const auto& key:layout.owned_semantics) ++local[static_cast<int>(key.domain)];
    collective::check(comm,MPI_Allreduce(local,global,3,MPI_INT,MPI_SUM,comm));
    const bool coupled=global[1]||global[2];
    common_check(comm,global[0]>0&&(!coupled||(global[1]>0&&global[2]>0)),"recipes require independent fluid or complete FSI layout");
    const bool combined=options.velocity_solver!=1;
    const auto pressure_approx=options.pressure_approx;
    if(options.nodal_upper||options.nodal_correction) common_check(comm,coupled,"nodal_upper or nodal_correction requires coupled FSI");
    if(options.local_velocity) common_check(comm,coupled&&choice==1,"nodal_local_velocity requires the coupled physics recipe");
    common_check(comm,choice!=4||coupled,"added_mass requires a complete FSI layout");
    common_check(comm,pressure_approx!=6||(coupled&&choice==3),
                 "added_mass pressure Schur requires the hybrid coupled-velocity pressure split");
    common_check(comm,pressure_approx==1||!coupled||choice!=2,"pressure approximation requires a recipe with a pressure Schur block");
    if(pressure_approx==5) common_check(comm,std::none_of(layout.owned_semantics.begin(),layout.owned_semantics.end(),[](const DofKey& key) {
        return key.quantity==Q::pressure&&key.kind==DofEntity::boundary;
    }),"PCD with boundary-pressure ports requires -pc_plan_rcr_ports true");
    common_check(comm,!combined||(coupled&&(choice==2||choice==3)),"coupled velocity requires a complete FSI quantity or hybrid recipe");
    Spec v{"velocity",4}, p{"pressure",5}, mesh{"mesh",3}, solid{"structure",2}, fluid{"fluid_interior",1};
    Spec root{"root",0};
    if(!coupled) { root.schur=true; root.children={v,p}; }
    else if(choice==1) root.children={{"fluid",1,true,{v,p}},{"solid",2},mesh};
    else if(choice==4) root.children={{"dynamics",6,true,{{"fluid",1,true,{v,p}},solid}},mesh};
    else {
        if(!combined) v.children={fluid,solid};
        if(choice==2) root.children={v,p,mesh};
        else root.children={{"dynamics",6,true,{v,p}},mesh};
    }
    std::vector<PetscInt> rows(layout.owned); std::iota(rows.begin(),rows.end(),layout.begin);
    auto plan=build(comm,layout,root,rows,rows);
    decorate(comm,layout,plan,options);
    if(options.fsi_near_nullspace) {
        common_check(comm,coupled&&!combined,
            "FSI near-nullspace requires separate fluid velocity, pressure, wall and ALE blocks");
        int local_kind=layout.ale_elasticity?2:1,kinds=0;
        collective::check(comm,MPI_Allreduce(&local_kind,&kinds,1,MPI_INT,MPI_BOR,comm));
        common_check(comm,kinds!=3,"inconsistent FSI mesh operator across ranks");
        field_candidates(comm,layout,plan);
    }
    if(options.solid_modes==6) {
        common_check(comm,coupled&&!options.patch&&!options.ports,"HPDDM requires the physics structure block");
        plan.child("solid").solid_modes=6;
        plan.requires_unscaled_parent=plan.child("solid").requires_unscaled_parent=true;
    } else if(options.solid_modes) {
        common_check(comm,coupled&&!options.patch&&!options.ports,
                     "solid modes require an unwrapped physics split");
        auto& leaf=plan.child("solid");
        // Reuse the field hierarchy on the solid principal block only.
        // Its aggregate QR retains ragged nodal components without assuming
        // packed triples. Keep native GAMG and the diagnostic path separate.
        if(options.solid_modes==3) {
            leaf.field_amg_velocity=true;
            leaf.rigid_velocity_modes=true;
            leaf.velocity_aggregate_nodes=16;
        } else leaf.solid_modes=options.solid_modes;
        plan.requires_unscaled_parent=leaf.requires_unscaled_parent=true;
        bool valid=layout.owned_reference_coordinates.size()==layout.owned_semantics.size();
        if(valid) for(auto row:leaf.root_rows) {
            const auto i=row-layout.begin;
            const auto& k=layout.owned_semantics.at(i);
            const auto& x=layout.owned_reference_coordinates.at(i);
            valid=valid&&k.kind==DofEntity::vertex&&k.space==1&&k.mode==0&&k.component<3&&
                std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
            if(!valid) break;
            // Only independent solid rows enter this IS. With diagonal scaling
            // rejected at both levels the right scale is the identity.
            if(leaf.field_amg_velocity) {
                leaf.velocity_semantics.push_back(k);
                leaf.velocity_reference_coordinates.push_back(x);
                continue;
            }
            std::array<double,6> q{};
            const int c=k.component;
            q[c]=1.;
            q[3+(c+1)%3]=x[(c+2)%3];
            q[3+(c+2)%3]=-x[(c+1)%3];
            leaf.solid_candidates.push_back(q);
            if(options.solid_modes==7) leaf.velocity_reference_coordinates.push_back(x);
            leaf.solid_interface.push_back(layout.owned_interface.empty()?2:layout.owned_interface[i]);
        }
        common_check(comm,valid,"solid modes require finite P1 vertex reference geometry");
    }
    if(options.local_velocity||options.nodal_upper||options.nodal_correction) {
        auto& fluid=plan.child("fluid");
        plan.requires_unscaled_parent=true;
        fluid.requires_unscaled_parent=true;
        fluid.apply_nodal_velocity_inverse=options.local_velocity;
        fluid.nodal_upper=options.nodal_upper;
        fluid.nodal_correction=options.nodal_correction;
        if(options.nodal_trace) {
            plan.nodal_trace=fluid.nodal_trace=true;
            // The reduced fluid interface velocity is an alias of the remaining
            // structural row. Include that independent row exactly once.
            bool valid=layout.owned_interface.size()==layout.owned_semantics.size();
            const bool geometry=layout.owned_reference_coordinates.size()==layout.owned_semantics.size();
            if(geometry) {
                const auto& pressure=fluid.child("pressure").root_rows;
                fluid.trace_pressure_coordinates.reserve(pressure.size());
                fluid.trace_pressure_vertex.reserve(pressure.size());
                for(auto row:pressure) {
                    const auto i=row-layout.begin;
                    const auto& key=layout.owned_semantics[i];
                    fluid.trace_pressure_coordinates.push_back(layout.owned_reference_coordinates[i]);
                    fluid.trace_pressure_vertex.push_back(key.kind==DofEntity::vertex&&key.mode==0&&key.space==1);
                }
            }
            // A trace-only step needs K_GG, longer paths and paired probes
            // also need every interior node in compressed solid numbering.
            PetscInt steps=0;
            PetscBool audit=PETSC_FALSE;
            valid&=!PetscOptionsGetInt(nullptr,nullptr,"-eon_schur_wall_steps",&steps,nullptr);
            valid&=!PetscOptionsHasName(nullptr,nullptr,"-eon_joint_audit",&audit);
            const auto& solid=plan.child("solid");
            std::map<DofKey,std::vector<PetscInt>> groups,wall;
            PetscInt index=solid.begin;
            if(valid) for(const auto row:solid.root_rows) {
                const auto local=row-layout.begin;
                if(steps>1||audit) {
                    auto key=layout.owned_semantics[local];
                    valid=valid&&key.kind==DofEntity::vertex&&key.mode==0&&key.space==1&&key.component<3;
                    key.component=0;
                    auto& block=wall[key];
                    // R D = D_Gamma R requires all active components of
                    // a solid node to agree about interface membership.
                    if(!block.empty()) {
                        const auto first=solid.root_rows[block.front()-solid.begin]-layout.begin;
                        valid=valid&&layout.owned_interface[local]==layout.owned_interface[first];
                    }
                    block.push_back(index++);
                }
                if(!layout.owned_interface[local]) continue;
                auto key=layout.owned_semantics[local];
                valid=valid&&layout.owned_interface[local]==1&&key.kind==DofEntity::vertex&&
                    key.mode==0&&key.space==1&&key.component<3;
                fluid.trace_components.push_back(static_cast<unsigned char>(key.component));
                if(geometry) fluid.trace_reference_coordinates.push_back(layout.owned_reference_coordinates[local]);
                key.component=0;
                groups[key].push_back(static_cast<PetscInt>(fluid.trace_rows.size()));
                fluid.trace_rows.push_back(row);
            }
            PetscInt count=static_cast<PetscInt>(fluid.trace_rows.size()),begin=0,total=0;
            int rank=0;
            collective::check(comm,MPI_Comm_rank(comm,&rank));
            collective::check(comm,MPI_Exscan(&count,&begin,1,MPIU_INT,MPI_SUM,comm));
            if(!rank) begin=0;
            collective::check(comm,MPI_Allreduce(&count,&total,1,MPIU_INT,MPI_SUM,comm));
            for(auto& group:groups) {
                valid=valid&&group.second.size()<=3;
                for(auto& i:group.second) i+=begin;
                fluid.trace_groups.push_back(std::move(group.second));
            }
            for(auto& group:wall) {
                valid=valid&&group.second.size()<=3;
                fluid.wall_groups.push_back(std::move(group.second));
            }
            common_check(comm,valid&&total>0,"nodal_trace needs independent P1 structure interface rows");
        }
    }
    if(choice==4) {
        auto& dynamics=plan.child("dynamics");
        dynamics.added_mass_schur=true;
        dynamics.nodal_structure_schur=options.nodal_structure;
        dynamics.child("fluid").fluid_response=true;
        // The explicit nodal P defaults to one PC application, avoiding another
        // Krylov loop whose every Schur matvec would invoke a full fluid solve.
        // Explicit structural KSP options can still request that implicit action.
        dynamics.child("structure").structure_response=!options.nodal_structure;
    }
    return plan;
}
}
PcBlock make_pc_plan(MPI_Comm comm,const AlgebraLayout& layout,const std::string& recipe) {
    return make_pc_plan_impl(comm,layout,pc_detail::read_plan_options(comm,recipe),true);
}
} // namespace eonsim
