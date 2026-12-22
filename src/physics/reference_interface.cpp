#include "eonsim/reference_interface.hpp"
#include "../core/solve_log.hpp"
#include "eonsim/boundary_geometry.hpp"
#include "eonsim/quadrature.hpp"
#include "eonsim/problem_plan.hpp"
#include "eonsim/sampled_output.hpp"
#include "eonsim/solid_element.hpp"
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace eonsim {
namespace {
void check(MPI_Comm comm,bool valid,const char* message) {
    int bad=!valid,any=0;MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm);if(any)throw std::runtime_error(message);
}
template<int Components> struct CellSystem {
    std::vector<double> k=std::vector<double>(16*Components*Components,0.);
    std::vector<double> f=std::vector<double>(4*Components,0.);
    std::vector<WeightedConstraint<PetscInt>> slots;
};
template<int Components,class Options>
ReferenceInterfaceResult solve(MPI_Comm comm,const MeshPartition& mesh,const Options& options) {
    ReferenceInterfaceResult result;result.search=validate_distributed_trace(comm,mesh,options.slave_tag,options.master_tag,options.tolerance);
    bool valid=true;const auto n=Components*mesh.nodes.size();
    std::vector<unsigned char> prescribed(n,0);std::vector<double> values(n,0.);
    const auto prescribe=[&](std::size_t node,int c,double value) {
        const auto i=Components*node+c;if(c<0||c>=Components||!std::isfinite(value))throw std::runtime_error("Invalid trace Dirichlet component/value");
        if(prescribed[i]&&std::abs(values[i]-value)>1e-11*std::max({1.,std::abs(values[i]),std::abs(value)}))
            throw std::runtime_error("Conflicting trace Dirichlet values");
        prescribed[i]=1;values[i]=value;
    };
    std::set<int> requested_boundary,requested_regions;
    if constexpr(Components==1) {
        for(const auto& p:options.diffusivity)requested_regions.insert(p.first);
        for(const auto& p:options.source)requested_regions.insert(p.first);
        for(const auto& p:options.dirichlet)requested_boundary.insert(p.first);
        for(const auto& p:options.outward_flux)requested_boundary.insert(p.first);
    } else {
        for(const auto& p:options.materials)requested_regions.insert(p.first);
        for(const auto& p:options.body_force)requested_regions.insert(p.first);
        for(const auto& p:options.dirichlet)requested_boundary.insert(p.tag);
        for(const auto& p:options.traction)requested_boundary.insert(p.first);
    }
    for(int tag:requested_regions){int local=0,global=0;for(const auto& c:mesh.cells)local|=c.physical_tag==tag;MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);valid&=global!=0;}
    for(int tag:requested_boundary){int local=0,global=0;for(const auto& b:mesh.boundary)local|=b.physical_tag==tag;MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm);valid&=global!=0&&tag!=options.slave_tag&&tag!=options.master_tag;}
    try {
        for(std::size_t node=0;node<mesh.nodes.size();++node)for(int tag:mesh.node_boundary_tags[node]) {
            const auto& x=mesh.nodes[node].position;
            if constexpr(Components==1) {const auto it=options.dirichlet.find(tag);if(it!=options.dirichlet.end())prescribe(node,0,it->second(x));}
            else for(const auto& b:options.dirichlet)if(b.tag==tag){const auto v=b.value(x);for(int c:b.components)prescribe(node,c,v.at(c));}
        }
    } catch(const std::exception&){valid=false;}
    check(comm,valid,"Invalid reference interface material/boundary selection or prescribed data");
    auto layout=make_weighted_trace_layout(comm,mesh,Components,prescribed,values);
    result.independent_dofs=layout.algebra.global;
    result.owned_dofs=layout.algebra.owned;
    for(std::size_t i=0;i<layout.algebra.diagonal.size();++i)
        result.graph_nonzeros+=layout.algebra.diagonal[i]+layout.algebra.off_diagonal[i];
    result.owned_graph_entries=result.graph_nonzeros;
    MPI_Allreduce(MPI_IN_PLACE,&result.graph_nonzeros,1,MPI_UINT64_T,MPI_SUM,comm);
    std::vector<CellSystem<Components>> systems(mesh.cells.size());
    try {
        for(std::size_t e=0;e<mesh.cells.size();++e) {
            const auto& cell=mesh.cells[e];auto& system=systems[e];Tet4Topology::Nodal<Point> x{};
            for(int a=0;a<4;++a){x[a]=mesh.nodes[cell.nodes[a]].position;for(int c=0;c<Components;++c)system.slots.push_back(layout.slots[Components*cell.nodes[a]+c]);}
            const auto geometry=tet4_geometry(x);
            if constexpr(Components==1) {
                const double k=options.diffusivity.at(cell.physical_tag);if(!std::isfinite(k)||k<=0)throw std::runtime_error("Invalid interface diffusivity");
                const auto kernel=poisson_element(geometry,k,0.);system.k.assign(kernel.stiffness.begin(),kernel.stiffness.end());
            } else {
                const auto& m=options.materials.at(cell.physical_tag);
                if(!std::isfinite(m.young)||m.young<=0||!std::isfinite(m.poisson)||m.poisson<=-1||m.poisson>=.5||m.law!=SolidLaw::linear)
                    throw std::runtime_error("Reference interface requires finite positive linear elastic material");
                const auto kernel=solid_element(geometry,{m.young,m.poisson,1.,0.,SolidLaw::linear,0.},{},{},{});
                system.k.assign(kernel.tangent.begin(),kernel.tangent.end());
            }
            for(const auto& q:ErrorQuadrature::points) {
                Point p{};for(int a=0;a<4;++a)for(int d=0;d<3;++d)p[d]+=q.shape[a]*x[a][d];
                std::array<double,Components> force{};
                if constexpr(Components==1){const auto it=options.source.find(cell.physical_tag);if(it!=options.source.end())force[0]=it->second(p);}
                else {const auto it=options.body_force.find(cell.physical_tag);if(it!=options.body_force.end())force=it->second(p);}
                for(int a=0;a<4;++a)for(int c=0;c<Components;++c)system.f[Components*a+c]+=geometry.volume*q.weight*q.shape[a]*force[c];
            }
        }
        const auto facets=build_boundary_facets(mesh);
        constexpr std::array<std::array<double,3>,3> qface{{{{2./3,1./6,1./6}},{{1./6,2./3,1./6}},{{1./6,1./6,2./3}}}};
        for(std::size_t f=0;f<mesh.boundary.size();++f) {
            const auto& face=mesh.boundary[f];
            bool loaded;if constexpr(Components==1)loaded=options.outward_flux.count(face.physical_tag);else loaded=options.traction.count(face.physical_tag);
            if(!loaded)continue;
            const auto g=boundary_geometry(mesh,f,facets[f]);const auto e=facets[f].cell;const auto& cell=mesh.cells[e];auto& system=systems[e];
            for(const auto& q:qface) {
                Point p{};for(int a=0;a<3;++a)for(int d=0;d<3;++d)p[d]+=q[a]*mesh.nodes[face.nodes[a]].position[d];
                std::array<double,Components> force{};
                if constexpr(Components==1)force[0]=options.outward_flux.at(face.physical_tag)(p);else force=options.traction.at(face.physical_tag)(p);
                for(int a=0;a<3;++a){const auto slot=std::find(cell.nodes.begin(),cell.nodes.end(),face.nodes[a])-cell.nodes.begin();
                    for(int c=0;c<Components;++c)system.f[Components*slot+c]+=g.area*q[a]*force[c]/3.;}
            }
        }
        for(const auto& system:systems){for(double v:system.k)if(!std::isfinite(v))valid=false;for(double v:system.f)if(!std::isfinite(v))valid=false;}
    } catch(const std::exception&){valid=false;}
    check(comm,valid,"Invalid reference interface local material/load/geometry");
    if(options.inspect)return result;
    LinearSystem system(comm,layout.algebra);
    for(const auto& cell:systems) {
        const auto reduced=project_trace_element(cell.slots,cell.k,cell.f);
        if(!reduced.indices.empty())system.add(reduced.indices.size(),reduced.indices.data(),reduced.matrix.data(),reduced.load.data());
    }
    system.constrain({},{});result.linear=system.solve(options.solver,true);result.values=layout.expand(result.linear.values);
    std::vector<unsigned char> trace(mesh.nodes.size(),0);
    for(const auto& r:mesh.trace_projection){trace[r.slave]=1;for(auto m:r.masters)trace[m]=1;}
    // Master trace nodes not used by a local slave row still carry solid reactions.
    for(std::size_t node=0;node<mesh.nodes.size();++node)for(int tag:mesh.node_boundary_tags[node])
        if(tag==options.slave_tag||tag==options.master_tag)trace[node]=1;
    PetscOwner<Vec,VecDestroy> balance;EONSIM_PETSC(VecCreateMPI(comm,layout.algebra.owned,layout.algebra.global,balance.put()));EONSIM_PETSC(VecSet(balance.get(),0.));
    double work=0,transpose_work=0;
    for(std::size_t e=0;e<systems.size();++e) {
        const auto& cell=mesh.cells[e];const auto& local=systems[e];const int nd=4*Components;
        for(int i=0;i<nd;++i) {
            double internal=0;for(int j=0;j<nd;++j)internal+=local.k[nd*i+j]*result.values[Components*cell.nodes[j/Components]+j%Components];
            const auto slot=Components*cell.nodes[i/Components]+i%Components;
            result.strain_energy+=.5*result.values[slot]*internal;
            if(!trace[cell.nodes[i/Components]])continue;
            const double residual=internal-local.f[i];const auto& map=layout.slots[slot];
            work+=residual*(result.values[slot]-map.lifting);
            map.each([&](const auto& t){const double force=t.weight*residual;EONSIM_PETSC(VecSetValue(balance.get(),t.column,force,ADD_VALUES));transpose_work+=force*result.linear.values[t.local];});
        }
    }
    EONSIM_PETSC(VecAssemblyBegin(balance.get()));EONSIM_PETSC(VecAssemblyEnd(balance.get()));
    EONSIM_PETSC(VecNorm(balance.get(),NORM_INFINITY,&result.interface_residual));
    for(const auto& r:mesh.trace_projection)for(int c=0;c<Components;++c) {
        double v=0;for(int a=0;a<3;++a)v+=r.weights[a]*result.values[Components*r.masters[a]+c];
        result.trace_jump=std::max(result.trace_jump,std::abs(v-result.values[Components*r.slave+c]));
    }
    double sums[3]{result.strain_energy,work,transpose_work};MPI_Allreduce(MPI_IN_PLACE,sums,3,MPI_DOUBLE,MPI_SUM,comm);
    MPI_Allreduce(MPI_IN_PLACE,&result.trace_jump,1,MPI_DOUBLE,MPI_MAX,comm);
    result.strain_energy=sums[0];result.virtual_work_error=std::abs(sums[1]-sums[2]);
    return result;
}
}
ReferenceInterfaceResult solve_reference_scalar(MPI_Comm c,const MeshPartition& m,const ReferenceScalarOptions& o){return solve<1>(c,m,o);}
ReferenceInterfaceResult solve_reference_elastic(MPI_Comm c,const MeshPartition& m,const ReferenceElasticOptions& o){return solve<3>(c,m,o);}
void run_fixed_interface(MPI_Comm comm,const MeshPartition& mesh,const Config& config) {
    const auto& fixed=config.fixed_interface.value();
    const auto& domain=fixed.domains;
    const auto configure=[&](ReferenceInterfaceOptions& options) {
        options.slave_tag=domain.fluid_interface;
        options.master_tag=domain.solid_interface;
        options.tolerance=domain.match_tolerance;
        options.inspect=config.inspect;
        options.solver=config.solver;
    };
    ReferenceInterfaceResult result;
    if(fixed.elastic) {
        ReferenceElasticOptions options;
        configure(options);
        options.materials=fixed.materials;
        for(const auto& [tag,v]:fixed.volume_load)options.body_force[tag]=[value=v](const Point&){return value;};
        for(const auto& [tag,v]:fixed.natural)options.traction[tag]=[value=v](const Point&){return value;};
        for(const auto& [tag,v]:fixed.dirichlet)options.dirichlet.push_back({tag,{0,1,2},[value=v](const Point&){return value;}});
        result=solve_reference_elastic(comm,mesh,options);
    } else {
        ReferenceScalarOptions options;
        configure(options);
        options.diffusivity=fixed.diffusivity;
        for(const auto& [tag,v]:fixed.volume_load)options.source[tag]=[value=v[0]](const Point&){return value;};
        for(const auto& [tag,v]:fixed.natural)options.outward_flux[tag]=[value=v[0]](const Point&){return value;};
        for(const auto& [tag,v]:fixed.dirichlet)options.dirichlet[tag]=[value=v[0]](const Point&){return value;};
        result=solve_reference_scalar(comm,mesh,options);
    }
    const int components=fixed.elastic?3:1;
    const std::string name=fixed.elastic?"displacement":"scalar";
    if(config.inspect) {
        ProblemPlan plan;
        plan.model="fixed_interface";
        plan.native_entry=fixed.elastic?"solve_reference_elastic":"solve_reference_scalar";
        plan.fields={{name,"Tet4/P1 weighted trace",components,result.owned_dofs}};
        plan.owned_graph_entries=result.owned_graph_entries;
        plan.owned_constraints=components*static_cast<GlobalId>(mesh.owned_nodes)-result.owned_dofs;
        plan.preconditioner="Jacobi default; native PETSc options apply at solve";
        plan.stages_evaluated=1;
        plan.output=config.output;
        plan.relative_tolerance=config.solver.relative_tolerance;
        plan.absolute_tolerance=config.solver.absolute_tolerance;
        emit_problem_plan(comm,mesh,plan);
        return;
    }
    SampledGrid grid;
    std::vector<PointField> fields;
    bool valid=true;
    try {
        grid=sample_tet_grid(mesh);
        fields.push_back({name,components,std::move(result.values)});
    } catch(const std::exception&){valid=false;}
    check(comm,valid,"Could not sample fixed interface fields");
    write_sampled_fields(comm,config.output,grid,fields);
    if(config.solver.table_interval) {
        if(mesh.rank==0) {
            console::linear(result.independent_dofs,result.linear.iterations,result.linear.true_residual);
            console::summary("Interface",{{"Trace jump",result.trace_jump},{"Residual",result.interface_residual}});
            console::summary("Work",{{"Virtual work error",result.virtual_work_error},
                                     {fixed.elastic?"Strain energy":"Diffusion energy",result.strain_energy}});
        }
    } else EONSIM_PETSC(PetscPrintf(comm,"fixed_interface independent_dofs=%lld trace_jump=%.17g interface_residual=%.17g virtual_work_error=%.17g strain_energy=%.17g true_residual=%.17g\n",
        static_cast<long long>(result.independent_dofs),result.trace_jump,result.interface_residual,
        result.virtual_work_error,result.strain_energy,result.linear.true_residual));
}

}
