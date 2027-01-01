#include "../core/collective_stage.hpp"
#include "eonsim/reduced_layout.hpp"
#include "eonsim/fsi_coupling_pattern.hpp"
#include "eonsim/fsi_domains.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/mechanics_faces.hpp"
#include "eonsim/volume_view.hpp"
#include "eonsim/form_graph.hpp"
#include "eonsim/trace_search.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <map>
#include <numeric>
#include <limits>
#include <stdexcept>
namespace eonsim {
PlanarOutletQuad::Geometry PlanarOutletQuad::geometry(const std::vector<double>& state,int components,int axis) const {
    auto x=reference;
    for(int a=0;a<4;++a)for(int i=0;i<2;++i)
        x[a][i]+=state[components*nodes[a]+AleComponents::mesh_offset+(axis+1+i)%3];
    Geometry g;
    for(double r:{.5-.5/std::sqrt(3.),.5+.5/std::sqrt(3.)})
    for(double s:{.5-.5/std::sqrt(3.),.5+.5/std::sqrt(3.)}) {
        const double value[]{(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};
        const double dr[]{s-1,1-s,s,-s},ds[]{r-1,-r,r,1-r};
        double xr[2]{},xs[2]{};
        for(int a=1;a<4;++a)for(int i=0;i<2;++i) {
            xr[i]+=dr[a]*(x[a][i]-x[0][i]);
            xs[i]+=ds[a]*(x[a][i]-x[0][i]);
        }
        for(int a=0;a<4;++a) {
            const double w=.25*value[a];
            g.weight[a]+=w*(xr[0]*xs[1]-xr[1]*xs[0]);
            for(int b=0;b<4;++b) {
                g.gradient[a][b][0]+=w*(dr[b]*xs[1]-ds[b]*xr[1]);
                g.gradient[a][b][1]+=w*(ds[b]*xr[0]-dr[b]*xs[0]);
            }
        }
    }
    return g;
}
PlanarOutletFace::Geometry PlanarOutletFace::geometry(const std::vector<double>& state,int components,int axis) const {
    auto e1=edge1,e2=edge2;
    for(int t=0;t<2;++t) {
        const int component=AleComponents::mesh_offset+(axis+1+t)%3;
        const double d0=state[components*nodes[0]+component];
        e1[t]+=state[components*nodes[1]+component]-d0;
        e2[t]+=state[components*nodes[2]+component]-d0;
    }
    Geometry g{};
    g.weight=(e1[0]*e2[1]-e1[1]*e2[0])/6;
    g.gradient[0]={(e1[1]-e2[1])/6,(e2[0]-e1[0])/6};
    g.gradient[1]={e2[1]/6,-e2[0]/6};
    g.gradient[2]={-e1[1]/6,e1[0]/6};
    return g;
}
namespace {
void build_outlet_traces(MPI_Comm comm,const MeshPartition& mesh,const FsiDomains& domains,ReducedLayout& reduced) {
    const auto count=reduced.outlets.size();
    std::map<int,std::size_t> by_tag;
    for(std::size_t i=0;i<count;++i) by_tag.emplace(domains.rcr_outlets[i].tag,i);
    std::vector<std::map<std::size_t,double>> weights(count);
    std::vector<int> local(count+2),global(count+2);
    bool any_moving=false;
    for(std::size_t i=0;i<count;++i) {
        reduced.outlets[i].normal_axis=domains.rcr_outlets[i].moving_plane_axis;
        any_moving|=reduced.outlets[i].normal_axis>=0;
    }
    // Min/max checks include empty partitions and disallow opposite facing or disjoint parallel planes.
    const double inf=std::numeric_limits<double>::infinity();
    std::vector<double> low(2*count,inf),high(2*count,-inf);
    try {
        const auto facets=volume_boundary_incidence(mesh);
        std::size_t face_number=0;
        visit_mechanics_faces(mesh,[&](const auto& face,const auto& rule) {
            const auto& facet=facets.at(face_number++);
            const auto found=by_tag.find(face.physical_tag);
            if(found==by_tag.end())return;
            const auto index=found->second;
            auto& port=reduced.outlets[index];
            const bool fluid=volume_cell(mesh,facet.cell).physical_tag==domains.fluid_region;
            if(port.normal_axis<0) {
                if(!fluid) local[count]=1;
                for(std::size_t a=0;a<face.nodes.size();++a) for(int c=0;c<Space3::dimension;++c) {
                    const auto offset=static_cast<std::size_t>(face.nodes[a])*reduced.components;
                    if(reduced.global[offset+AleComponents::mesh_offset+c]>=0) local[count]=1;
                    for(const auto& q:rule) weights[index][offset+c]+=q.weight*q.value[a]*q.normal[c];
                }
                return;
            }
            const int axis=port.normal_axis,s=(axis+1)%3,t=(axis+2)%3;
            for(const auto& q:rule) {
                if(!fluid||std::hypot(q.normal[s],q.normal[t])>1e-12)local[count+1]=1;
                low[2*index+1]=std::min(low[2*index+1],q.normal[axis]);
                high[2*index+1]=std::max(high[2*index+1],q.normal[axis]);
            }
            for(auto node:face.nodes) {
                const auto offset=static_cast<std::size_t>(node)*reduced.components;
                if(reduced.global[offset+AleComponents::mesh_offset+axis]>=0) local[count+1]=1;
                if(reduced.global[offset+axis]>=0) local[index]=1;
                const double position=mesh.nodes[node].position[axis];
                low[2*index]=std::min(low[2*index],position);
                high[2*index]=std::max(high[2*index],position);
            }
            auto nodes=face.nodes;
            const auto edge=[&](LocalId n) {
                const auto& a=mesh.nodes[nodes[0]].position;
                const auto& b=mesh.nodes[n].position;
                return std::array<double,2>{b[s]-a[s],b[t]-a[t]};
            };
            if constexpr(std::tuple_size_v<decltype(nodes)> == 4) {
                port.moving_quads.push_back({nodes,{edge(nodes[0]),edge(nodes[1]),edge(nodes[2]),edge(nodes[3])}});
            } else {
                auto e1=edge(nodes[1]),e2=edge(nodes[2]);
                if((e1[0]*e2[1]-e1[1]*e2[0])*rule.front().normal[axis]<0) {
                    std::swap(e1,e2);std::swap(nodes[1],nodes[2]);
                }
                port.moving_faces.push_back({nodes,e1,e2});
            }
        });
        for(std::size_t i=0;i<count;++i) for(const auto& entry:weights[i]) if(entry.second!=0) {
            reduced.outlets[i].flux_weights.push_back(entry);
            if(reduced.global[entry.first]>=0) local[i]=1;
        }
    } catch(const std::exception&) { local[count]=1; }
    MPI_Allreduce(local.data(),global.data(),static_cast<int>(global.size()),MPI_INT,MPI_MAX,comm);
    if(global[count]) throw std::runtime_error("RCR outlet needs a stationary fluid exterior with free normal flow");
    if(any_moving) {
        MPI_Allreduce(MPI_IN_PLACE,low.data(),static_cast<int>(low.size()),MPI_DOUBLE,MPI_MIN,comm);
        MPI_Allreduce(MPI_IN_PLACE,high.data(),static_cast<int>(high.size()),MPI_DOUBLE,MPI_MAX,comm);
        for(std::size_t i=0;i<count;++i) if(reduced.outlets[i].normal_axis>=0) {
            const auto a=low[2*i],b=high[2*i];
            const double tolerance=64*std::numeric_limits<double>::epsilon()*std::max({1.,std::abs(a),std::abs(b)});
            if(global[count+1]||!global[i]||b-a>tolerance||low[2*i+1]*high[2*i+1]<=0)
                throw std::runtime_error("RCR moving plane requires one oriented fluid exterior plane, fixed normal mesh displacement and free normal flow");
        }
    }
    if(std::find(global.begin(),global.begin()+count,0)!=global.begin()+count)
        throw std::runtime_error("RCR outlet needs a stationary fluid exterior with free normal flow");
}

template<bool Elastic>
ReducedLayout build_layout(MPI_Comm comm,const MeshPartition& mesh,const FsiDomains* domains,bool build_pattern,bool reduced_pc,bool coupled_mesh)
{
    using Layout=CoupledComponents<Space3::dimension,Elastic>;
    constexpr int nc=Layout::components;
    if(mesh.topological_dimension!=3)
        throw std::runtime_error("Monolithic FSI requires a volume partition");
    const bool projected=domains&&mesh.reference_projection;
    // alias 为同一 rank 的节点主分量索引；-1 固定，-2 为唯一刚体速度。
    int conflict=0,any_conflict=0;
    std::vector<bool> interface_nodes(mesh.nodes.size());
    std::vector<PetscInt> alias(mesh.nodes.size()*nc);
    std::vector<unsigned char> constrained(alias.size(),0);
    std::vector<bool> slave_nodes(mesh.nodes.size(),false);
    if(projected)for(const auto& row:mesh.trace_projection)slave_nodes[row.slave]=true;
    std::iota(alias.begin(),alias.end(),0);
    for(std::size_t n=0;n<mesh.nodes.size();++n) {
        const auto& tags=mesh.node_boundary_tags[n];
        auto has=[&](int t){return std::find(tags.begin(),tags.end(),t)!=tags.end();};
        if(domains) {
            const bool fluid=node_in_region(mesh,n,domains->fluid_region),solid=node_in_region(mesh,n,domains->solid_region);
            interface_nodes[n]=projected?(has(domains->fluid_interface)||has(domains->solid_interface)):(fluid&&solid);
            if(!fluid) for(int c=0;c<Layout::structure_offset;++c) alias[nc*n+c]=-1;
            if(!solid) for(int c=Layout::structure_offset;c<nc;++c) alias[nc*n+c]=-1;
            // The joined mesh stores the shared interface through region incidence.
            // Its two original face tags are absent from the exterior boundary list.
            auto constrain=[&](const auto& entries,int offset,int interface_tag) {
                for(const auto& bc:entries) if(has(bc.tag)||(interface_nodes[n]&&bc.tag==interface_tag))
                    for(int c:bc.components) alias[nc*n+offset+c]=-1;
            };
            if(fluid) {
                constrain(domains->fluid_constraints,0,domains->fluid_interface);
                // The projected structural trace can supersede mesh-only data at cap intersections.
                if(!interface_nodes[n]||!domains->mesh_interface_overrides_constraints)
                    constrain(domains->mesh_constraints,Layout::mesh_offset,domains->fluid_interface);
            }
            if(solid) constrain(domains->solid_constraints,Layout::structure_offset,domains->solid_interface);
            if(projected&&slave_nodes[n])for(int c=0;c<Space3::dimension;++c) {
                constrained[nc*n+c]=alias[nc*n+c]<0;
                constrained[nc*n+Layout::mesh_offset+c]=alias[nc*n+Layout::mesh_offset+c]<0;
                alias[nc*n+c]=alias[nc*n+Layout::mesh_offset+c]=alias[nc*n+Layout::structure_offset+c]=-3;
            }
            if(fluid&&solid) for(int c=0;c<Space3::dimension;++c) {
                const auto master=alias[nc*n+Layout::structure_offset+c];
                if(master>=0&&(alias[nc*n+c]<0||alias[nc*n+Layout::mesh_offset+c]<0)) conflict=1;
                alias[nc*n+c]=alias[nc*n+Layout::mesh_offset+c]=master;
            }
            continue;
        }
        interface_nodes[n]=has(2);
        if(Elastic) {
            if(has(1)) for(int c=Layout::structure_offset;c<Layout::components;++c) alias[nc*n+c]=-1;
            if(has(3)||has(4)) alias[nc*n+Layout::structure_offset+1]=-1;
            if(has(5)||has(6)) alias[nc*n+Layout::structure_offset+2]=-1;
        }
        if(has(1)||has(2)||has(3)||has(4)) alias[nc*n+1]=-1;
        if(has(1)||has(2)||has(5)||has(6)) alias[nc*n+2]=-1;
        if(has(1)) alias[nc*n+Layout::mesh_offset]=-1;
        if(has(3)||has(4)) alias[nc*n+Layout::mesh_offset+1]=-1;
        if(has(5)||has(6)) alias[nc*n+Layout::mesh_offset+2]=-1;
        if(has(2)) {
            if(Elastic) for(int c=0;c<Layout::dimension;++c) {
                alias[nc*n+c]=alias[nc*n+Layout::structure_offset+c];
                alias[nc*n+Layout::mesh_offset+c]=alias[nc*n+Layout::structure_offset+c];
            } else { alias[nc*n]=-2; alias[nc*n+Layout::mesh_offset]=-2; alias[nc*n+Layout::mesh_offset+1]=-1; alias[nc*n+Layout::mesh_offset+2]=-1; }
        }
    }
    MPI_Allreduce(&conflict,&any_conflict,1,MPI_INT,MPI_MAX,comm);
    if(any_conflict) throw std::runtime_error("Interface constraints conflict with free structure component");
    ReducedLayout reduced;
    reduced.components=nc;
    reduced.interface_nodes=std::move(interface_nodes);
    if(projected)reduced.mesh_interface_nodes=slave_nodes;
    auto& l=reduced.algebra;
    l.ale_elasticity=coupled_mesh;
    const bool body_owner=!Elastic && mesh.rank==mesh.ranks-1;
    const GlobalId port_count=domains?static_cast<GlobalId>(domains->rcr_outlets.size()):0;
    const bool outlet_owner=port_count&&mesh.rank==mesh.ranks-1;
    GlobalId owned=(body_owner?1:0)+(outlet_owner?port_count:0);
    for(std::size_t i=0;i<nc*mesh.owned_nodes;++i) if(alias[i]==static_cast<PetscInt>(i)) ++owned;
    std::vector<GlobalId> counts(mesh.ranks);
    MPI_Allgather(&owned,1,MPI_INT64_T,counts.data(),1,MPI_INT64_T,comm);
    const GlobalId global=std::accumulate(counts.begin(),counts.end(),GlobalId{0});
    if(global>std::numeric_limits<PetscInt>::max()) throw std::runtime_error("Reduced layout exceeds PetscInt");
    l.owned=owned; l.global=global;
    l.begin=std::accumulate(counts.begin(),counts.begin()+mesh.rank,GlobalId{0});
    reduced.body=Elastic?-1:l.global-1;
    reduced.outlets.resize(port_count);
    for(GlobalId i=0;i<port_count;++i) reduced.outlets[i].pressure=static_cast<PetscInt>(global-port_count+i);
    // Only the temporary physical-slot ghost exchange uses nodal numbering.
    // Do not build the unused full nodal sparsity/field layout for this Vec.
    if(mesh.global_nodes>std::numeric_limits<PetscInt>::max()/nc)
        throw std::runtime_error("Field size exceeds PETSc index range");
    std::vector<PetscInt> nodal_ghosts;
    nodal_ghosts.reserve(nc*(mesh.algebra_ids.size()-mesh.owned_nodes));
    for(std::size_t n=mesh.owned_nodes;n<mesh.algebra_ids.size();++n)
        for(int c=0;c<nc;++c) nodal_ghosts.push_back(nc*mesh.algebra_ids[n]+c);
    PetscOwner<Vec,VecDestroy> ids;
    EONSIM_PETSC(VecCreateGhost(comm,nc*mesh.owned_nodes,nc*mesh.global_nodes,nodal_ghosts.size(),
        nodal_ghosts.data(),ids.put()));
    PetscScalar* data;
    EONSIM_PETSC(VecGetArray(ids.get(),&data));
    PetscInt next=l.begin;
    std::vector<PetscInt> independent(nc*mesh.owned_nodes,-1);
    l.owned_semantics.reserve(l.owned);
    l.owned_interface.reserve(l.owned);
    l.owned_reference_coordinates.reserve(l.owned);
    for(std::size_t i=0;i<independent.size();++i) if(alias[i]==static_cast<PetscInt>(i)) {
        independent[i]=next++;
        const int c=i%nc;
        const auto domain=c<Layout::mesh_offset?DofDomain::fluid:
            (c<Layout::structure_offset?DofDomain::mesh:DofDomain::solid);
        const auto quantity=c==Layout::pressure?DofQuantity::pressure:
            (domain==DofDomain::mesh?DofQuantity::displacement:DofQuantity::velocity);
        const auto component=static_cast<std::uint16_t>(c==Layout::pressure?0:
            (domain==DofDomain::mesh?c-Layout::mesh_offset:
             (domain==DofDomain::solid?c-Layout::structure_offset:c)));
        l.owned_semantics.push_back({mesh.nodes[i/nc].global_id,domain,quantity,DofEntity::vertex,component,0,1});
        l.owned_interface.push_back(reduced.interface_nodes[i/nc]?1:0);
        // Only independent representatives have rows. Interface aliases use
        // the structural representative and never append duplicate positions.
        // The legacy mirrored solid driver applies its physical reference map
        // after this mesh-local construction, before configuring a solver.
        l.owned_reference_coordinates.push_back(mesh.nodes[i/nc].position);
        l.fields[c<Layout::dimension?"velocity":(c==Layout::pressure?"pressure":(c<Layout::structure_offset?"mesh":"structure"))].push_back(independent[i]);
    }
    for(std::size_t i=0;i<independent.size();++i)
        data[i]=(alias[i]==-1||alias[i]==-3)?-1:(alias[i]==-2?reduced.body:independent.at(alias[i]));
    if(body_owner) {
        l.fields["rigid"].push_back(reduced.body);
        l.owned_semantics.push_back({0,DofDomain::solid,DofQuantity::velocity,DofEntity::body,0,0,0});
        l.owned_interface.push_back(1);
        l.owned_reference_coordinates.push_back({0.,0.,0.});
    }
    if(outlet_owner) for(std::size_t i=0;i<reduced.outlets.size();++i) {
        l.fields["pressure"].push_back(reduced.outlets[i].pressure);
        l.owned_semantics.push_back({domains->rcr_outlets[i].tag,DofDomain::fluid,DofQuantity::pressure,
                                     DofEntity::boundary,0,0,0});
        l.owned_interface.push_back(0);
        l.owned_reference_coordinates.push_back({0.,0.,0.});
    }
    for(const auto* name:{"velocity","pressure","mesh"}) (void)l.fields[name];
    (void)l.fields[Elastic?"structure":"rigid"];
    EONSIM_PETSC(VecRestoreArray(ids.get(),&data));
    EONSIM_PETSC(VecGhostUpdateBegin(ids.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(ids.get(),INSERT_VALUES,SCATTER_FORWARD));
    Vec local; const PetscScalar* read;
    EONSIM_PETSC(VecGhostGetLocalForm(ids.get(),&local)); EONSIM_PETSC(VecGetArrayRead(local,&read));
    reduced.global.resize(alias.size());
    for(std::size_t i=0;i<alias.size();++i) reduced.global[i]=static_cast<PetscInt>(read[i]);
    EONSIM_PETSC(VecRestoreArrayRead(local,&read)); EONSIM_PETSC(VecGhostRestoreLocalForm(ids.get(),&local));
    if(projected) {
        reduced.weighted.resize(alias.size());reduced.weighted_slots.assign(alias.size(),0);
        for(const auto& row:mesh.trace_projection)for(int c=0;c<Space3::dimension;++c) {
            WeightedConstraint<PetscInt> stencil;
            for(int a=0;a<3;++a) {
                const auto id=reduced.global[nc*row.masters[a]+Layout::structure_offset+c];
                if(id>=0&&row.weights[a]!=0)stencil.terms[stencil.count++]={id,-1,row.weights[a]};
            }
            for(const int offset:{0,Layout::mesh_offset,Layout::structure_offset}) {
                const auto slot=nc*row.slave+offset+c;
                if(constrained[slot]&&stencil.count)conflict=1;
                reduced.weighted_slots[slot]=1;reduced.weighted[slot]=stencil;
                reduced.global[slot]=stencil.count?stencil.terms[0].column:-1;
            }
        }
        MPI_Allreduce(&conflict,&any_conflict,1,MPI_INT,MPI_MAX,comm);
        if(any_conflict)throw std::runtime_error("Reference projection constraints conflict with free donor structure component");
    }
    std::vector<PetscInt> ghosts;
    ghosts.reserve(nodal_ghosts.size()+(!Elastic)+reduced.outlets.size());
    for(auto id:reduced.global) if(id>=0 && (id<l.begin||id>=l.begin+l.owned)) ghosts.push_back(id);
    for(const auto& s:reduced.weighted)s.each([&](const auto& t){if(t.column<l.begin||t.column>=l.begin+l.owned)ghosts.push_back(t.column);});
    if(!Elastic&&!body_owner) ghosts.push_back(reduced.body);
    if(!outlet_owner) for(const auto& port:reduced.outlets) ghosts.push_back(port.pressure);
    std::sort(ghosts.begin(),ghosts.end());
    ghosts.erase(std::unique(ghosts.begin(),ghosts.end()),ghosts.end());
    l.local_to_global.reserve(l.owned+ghosts.size());
    for(PetscInt i=0;i<l.owned;++i) l.local_to_global.push_back(l.begin+i);
    l.local_to_global.insert(l.local_to_global.end(),ghosts.begin(),ghosts.end());
    const auto local_id=[&](PetscInt id) -> PetscInt {
        if(id>=l.begin&&id<l.begin+l.owned) return id-l.begin;
        const auto found=std::lower_bound(ghosts.begin(),ghosts.end(),id);
        if(found==ghosts.end()||*found!=id) throw std::logic_error("Missing reduced ghost index");
        return l.owned+static_cast<PetscInt>(found-ghosts.begin());
    };
    reduced.local.reserve(reduced.global.size());
    for(auto id:reduced.global) reduced.local.push_back(id<0?-1:local_id(id));
    for(auto& s:reduced.weighted)for(int a=0;a<s.count;++a)s.terms[a].local=local_id(s.terms[a].column);
    if(!Elastic) reduced.body_local=local_id(reduced.body);
    for(auto& port:reduced.outlets) port.local=local_id(port.pressure);
    if(port_count) build_outlet_traces(comm,mesh,*domains,reduced);
    if(!build_pattern) return reduced;
    if(projected) {
        std::vector<FormSupport> forms;
        const auto blocks=fsi_blocks(reduced_pc,coupled_mesh);
        for(const auto& cell:mesh.cells) {
            const auto active=fsi_cell_components(nc,domains,cell.physical_tag,cell.nodes.size());
            const int end=active.first+active.count;
            for(const auto& block:blocks) {
                FormSupport support;
                for(auto n:cell.nodes) {
                    for(int c=std::max(active.first,block.row_first);c<std::min(end,block.row_first+block.row_count);++c)
                        reduced.slot(nc*n+c,1.).test([&](PetscInt row,double){support.rows.push_back(row);});
                    for(int c=std::max(active.first,block.column_first);c<std::min(end,block.column_first+block.column_count);++c)
                        reduced.slot(nc*n+c,1.).trial([&](PetscInt col,double){support.columns.push_back(col);});
                }
                if(!support.rows.empty()&&!support.columns.empty())forms.push_back(std::move(support));
            }
        }
        const auto graph=build_form_graph(comm,l,forms);l.diagonal=graph.diagonal;l.off_diagonal=graph.off_diagonal;
        EONSIM_PETSC(MatCreateAIJ(comm,l.owned,l.owned,l.global,l.global,0,l.diagonal.data(),0,l.off_diagonal.data(),reduced.jacobian_pattern.put()));
        for(PetscInt row=0;row<l.owned;++row) {
            const auto begin=graph.row_offsets[row],count=graph.row_offsets[row+1]-begin;const auto global_row=l.begin+row;
            std::vector<double> zeros(count,0.);
            EONSIM_PETSC(MatSetValues(reduced.jacobian_pattern.get(),1,&global_row,count,graph.row_columns.data()+begin,zeros.data(),INSERT_VALUES));
        }
        EONSIM_PETSC(MatAssemblyBegin(reduced.jacobian_pattern.get(),MAT_FINAL_ASSEMBLY));EONSIM_PETSC(MatAssemblyEnd(reduced.jacobian_pattern.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatSetOption(reduced.jacobian_pattern.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_TRUE));
        return reduced;
    }
    // Use the same physical dependencies as COO, then project test rows and
    // trial columns independently. Remote cell/port contributions go to owners.
    PetscOwner<Mat,MatDestroy> graph;
    EONSIM_PETSC(MatCreate(comm,graph.put()));
    EONSIM_PETSC(MatSetSizes(graph.get(),l.owned,l.owned,l.global,l.global));
    EONSIM_PETSC(MatSetType(graph.get(),MATPREALLOCATOR)); EONSIM_PETSC(MatSetUp(graph.get()));
    // Match the COO driver's reserved diagonals, including rigid/port unknowns.
    for(PetscInt row=l.begin;row<l.begin+l.owned;++row)
        EONSIM_PETSC(MatSetValue(graph.get(),row,row,0,INSERT_VALUES));
    const auto unique=[](auto& indices,PetscInt count) {
        std::sort(indices.begin(),indices.begin()+count);
        return static_cast<PetscInt>(std::unique(indices.begin(),indices.begin()+count)-indices.begin());
    };
    const auto blocks=fsi_blocks(reduced_pc,coupled_mesh);
    for(std::size_t e=0;e<volume_size(mesh);++e) {
        const auto cell=volume_cell(mesh,e);
        std::array<PetscInt,FsiCellComponents::max_dofs> test_rows,trial_columns,rows,columns;
        const auto active=fsi_cell_components(nc,domains,cell.physical_tag,cell.nodes.size());
        const int end=active.first+active.count;
        for(int a=0;a<active.nodes;++a) for(int c=active.first;c<end;++c) {
            const auto map=reduced.slot(static_cast<std::size_t>(nc)*cell.nodes[a]+c,1.);
            test_rows[active.index(a,c)]=map.test_row;
            trial_columns[active.index(a,c)]=map.column;
        }
        for(const auto& block:blocks) {
            const int row_begin=std::max(active.first,block.row_first),row_end=std::min(end,block.row_first+block.row_count);
            const int col_begin=std::max(active.first,block.column_first),col_end=std::min(end,block.column_first+block.column_count);
            if(row_begin>=row_end||col_begin>=col_end) continue;
            PetscInt row_count=0,column_count=0;
            for(int a=0;a<active.nodes;++a) {
                for(int c=row_begin;c<row_end;++c) {
                    const auto id=test_rows[active.index(a,c)];
                    if(id>=0) rows[row_count++]=id;
                }
                for(int c=col_begin;c<col_end;++c) {
                    const auto id=trial_columns[active.index(a,c)];
                    if(id>=0) columns[column_count++]=id;
                }
            }
            row_count=unique(rows,row_count); column_count=unique(columns,column_count);
            EONSIM_PETSC(MatSetValues(graph.get(),row_count,rows.data(),column_count,columns.data(),nullptr,INSERT_VALUES));
        }
    }
    for(const auto& port:reduced.outlets) {
        const auto pressure=port.pressure;
        for(const auto& entry:port.flux_weights) {
            const auto velocity=reduced.global[entry.first];
            if(velocity<0) continue;
            EONSIM_PETSC(MatSetValue(graph.get(),velocity,pressure,0,INSERT_VALUES));
            EONSIM_PETSC(MatSetValue(graph.get(),pressure,velocity,0,INSERT_VALUES));
        }
        const auto add_moving_face=[&](const auto& face) {
            std::array<PetscInt,4> velocity_rows;
            PetscInt row_count=0;
            for(auto node:face.nodes) {
                const auto normal=reduced.global[static_cast<std::size_t>(node)*nc+port.normal_axis];
                const auto end=velocity_rows.begin()+row_count;
                if(normal>=0&&std::find(velocity_rows.begin(),end,normal)==end)
                    velocity_rows[row_count++]=normal;
            }
            EONSIM_PETSC(MatSetValues(graph.get(),row_count,velocity_rows.data(),1,&pressure,nullptr,INSERT_VALUES));
            EONSIM_PETSC(MatSetValues(graph.get(),1,&pressure,row_count,velocity_rows.data(),nullptr,INSERT_VALUES));
            for(auto node:face.nodes) for(int t=1;t<=2;++t) {
                const auto slot=static_cast<std::size_t>(node)*nc+Layout::mesh_offset+(port.normal_axis+t)%3;
                const auto geometry=reduced.slot(slot,1.).column;
                if(geometry<0) continue;
                EONSIM_PETSC(MatSetValue(graph.get(),pressure,geometry,0,INSERT_VALUES));
                // Current pressure traction differentiates the same face area.
                // Its velocity-row/mesh-column support must be explicit too.
                EONSIM_PETSC(MatSetValues(graph.get(),row_count,velocity_rows.data(),1,&geometry,nullptr,INSERT_VALUES));
            }
        };
        for(const auto& face:port.moving_faces)add_moving_face(face);
        for(const auto& face:port.moving_quads)add_moving_face(face);
    }
    EONSIM_PETSC(MatAssemblyBegin(graph.get(),MAT_FINAL_ASSEMBLY)); EONSIM_PETSC(MatAssemblyEnd(graph.get(),MAT_FINAL_ASSEMBLY));
    // Keep this matrix: the preallocator already knows the column locations.
    // Converting it back to row counts and recreating AIJ discards that work.
    auto& pattern=reduced.jacobian_pattern;
    EONSIM_PETSC(MatCreate(comm,pattern.put())); EONSIM_PETSC(MatSetSizes(pattern.get(),l.owned,l.owned,l.global,l.global));
    EONSIM_PETSC(MatSetType(pattern.get(),MATAIJ));
    EONSIM_PETSC(MatPreallocatorPreallocate(graph.get(),PETSC_TRUE,pattern.get()));
    // The graph above is structural and already filled. Dense local insertion
    // may contain zeros outside it; ignore those values without growing the
    // graph. NonlinearSystem still rejects any undeclared nonzero location.
    EONSIM_PETSC(MatSetOption(pattern.get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_TRUE));
    return reduced;
}
} // namespace
ReducedLayout make_rigid_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,bool build_pattern,bool reduced_pc,bool coupled_mesh) {
    return build_layout<false>(comm,mesh,nullptr,build_pattern,reduced_pc,coupled_mesh);
}
ReducedLayout make_elastic_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,bool build_pattern,bool reduced_pc,bool coupled_mesh) {
    return build_layout<true>(comm,mesh,nullptr,build_pattern,reduced_pc,coupled_mesh);
}
ReducedLayout make_dual_fsi_layout(MPI_Comm comm,const MeshPartition& mesh,const FsiDomains& domains,bool build_pattern,bool reduced_pc,bool coupled_mesh) {
    if(mesh.reference_projection!=domains.reference_projection)throw std::runtime_error("FSI interface selection does not match prepared projection partition");
    if(mesh.reference_projection) {
        if(!domains.rcr_outlets.empty())throw std::runtime_error("Reference projection FSI does not yet support RCR ports");
        const auto search=validate_distributed_trace(comm,mesh,domains.fluid_interface,domains.solid_interface,domains.match_tolerance);
        EONSIM_PETSC(PetscPrintf(comm,"reference_projection candidate_requests=%llu remote_requests=%llu remote_donors=%llu\n",
            static_cast<unsigned long long>(search.candidate_requests),static_cast<unsigned long long>(search.remote_requests),static_cast<unsigned long long>(search.remote_donors)));
    }
    int counts[4]{},all[4]{};
    for(std::size_t i=0;i<volume_size(mesh);++i) {
        const auto c=volume_cell(mesh,i);
        if(c.physical_tag==domains.fluid_region) ++counts[0];
        else if(c.physical_tag==domains.solid_region) ++counts[1];
        else counts[3]=1;
    }
    if(mesh.reference_projection) {for(const auto& r:mesh.trace_projection)if(static_cast<std::size_t>(r.slave)<mesh.owned_nodes)++counts[2];}
    else for(std::size_t n=0;n<mesh.owned_nodes;++n) if(node_in_region(mesh,n,domains.fluid_region)&&node_in_region(mesh,n,domains.solid_region)) ++counts[2];
    collective::check(comm,MPI_Allreduce(counts,all,4,MPI_INT,MPI_SUM,comm));
    if(all[3]) throw std::runtime_error("Unexpected FSI partition region");
    for(int i=0;i<3;++i) if(all[i]==0) throw std::runtime_error("FSI partition missing domain or shared interface");
    // A shared rim node can belong to both regions. Classify the entire
    // face by its owning volume, never by a node's region tags.
    constexpr int fluid=1,solid=2;
    int ranks=0;
    collective::check(comm,MPI_Comm_size(comm,&ranks));
    std::vector<int> local,sizes,offsets,records;
    collective::local_stage(comm,"FSI boundary incidence",[&] {
        sizes.resize(ranks);
        offsets.resize(ranks);
        const auto facets=volume_boundary_incidence(mesh);
        std::map<int,int> masks;
        for(std::size_t i=0;i<facets.size();++i) {
            const auto cell=volume_cell(mesh,facets[i].cell);
            masks[exterior_face(mesh,i).physical_tag]|=cell.physical_tag==domains.fluid_region?fluid:solid;
        }
        if(masks.size()>std::numeric_limits<int>::max()/2) throw std::runtime_error("Too many FSI boundary tags");
        for(const auto& item:masks) {
            local.push_back(item.first);
            local.push_back(item.second);
        }
    });
    const int length=static_cast<int>(local.size());
    collective::check(comm,MPI_Allgather(&length,1,MPI_INT,sizes.data(),1,MPI_INT,comm));
    collective::local_stage(comm,"FSI boundary tag exchange",[&] {
        int total=0;
        for(int r=0;r<ranks;++r) {
            offsets[r]=total;
            if(sizes[r]>std::numeric_limits<int>::max()-total) throw std::runtime_error("FSI boundary tag overflow");
            total+=sizes[r];
        }
        records.resize(total);
    });
    collective::check(comm,MPI_Allgatherv(local.data(),length,MPI_INT,records.data(),sizes.data(),offsets.data(),MPI_INT,comm));
    collective::local_stage(comm,"FSI boundary validation",[&] {
        std::map<int,int> sides;
        for(std::size_t i=0;i<records.size();i+=2) sides[records[i]]|=records[i+1];
        for(const auto& item:sides) if(item.second==(fluid|solid))
            throw std::runtime_error("Independent FSI boundary tags must be disjoint: "+std::to_string(item.first));
        const auto require=[&](int tag,int side,const char* reason) {
            const auto it=sides.find(tag);
            if(it==sides.end()) throw std::runtime_error("FSI partition boundary tag missing: "+std::to_string(tag)+" ("+reason+")");
            if(it->second!=side) throw std::runtime_error(std::string(reason)+": "+std::to_string(tag));
        };
        if(mesh.reference_projection) {
            require(domains.fluid_interface,fluid,"Invalid fluid interface");
            require(domains.solid_interface,solid,"Invalid solid interface");
        } else if(domains.fluid_interface==domains.solid_interface||
                  sides.count(domains.fluid_interface)||sides.count(domains.solid_interface)) {
            throw std::runtime_error("Invalid FSI conforming interface tags");
        }
        for(int tag:domains.pressure_tags) require(tag,fluid,"FSI pressure tag missing on fluid exterior");
        for(const auto& support:domains.wall_supports) {
            if(support.first==domains.solid_interface) throw std::runtime_error("FSI wall support requires a solid exterior tag");
            require(support.first,solid,"FSI wall support requires a solid exterior tag");
        }
        const auto constraints=[&](const auto& entries,int side,int interface_tag) {
            for(const auto& bc:entries) if(bc.tag!=interface_tag)
                require(bc.tag,side,"FSI constraint tag missing on requested domain");
        };
        constraints(domains.fluid_constraints,fluid,domains.fluid_interface);
        constraints(domains.mesh_constraints,fluid,domains.fluid_interface);
        constraints(domains.solid_constraints,solid,domains.solid_interface);
    });
    return build_layout<true>(comm,mesh,&domains,build_pattern,reduced_pc,coupled_mesh);
}
}
