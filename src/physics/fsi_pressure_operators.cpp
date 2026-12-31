#include "eonsim/fsi_pressure_operators.hpp"
#include "fsi/mapped_assembly.hpp"
#include "eonsim/pressure_schur_pc.hpp"
#include "eonsim/quadrature.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

namespace eonsim {
namespace {
void common_check(MPI_Comm comm,bool valid,const char* message) {
    int bad=!valid,any=0;
    EONSIM_PETSC(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm));
    if(any) throw std::runtime_error(message);
}
}
FsiPressureOperators::FsiPressureOperators(MPI_Comm comm,const MeshPartition& mesh,
    const ReducedLayout& reduced,const std::vector<bool>& fluid_cells,
    const std::vector<int>& traction_tags,const std::vector<int>& inlet_tags):
    comm_(comm),mesh_(mesh),reduced_(reduced),fluid_cells_(fluid_cells) {
    const auto& layout=reduced.algebra;
    common_check(comm,fluid_cells.size()==volume_size(mesh),"PCD fluid-cell layout mismatch");
    PetscBool robin=PETSC_FALSE,velocity_mass=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_pcd_robin",&robin,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_pcd_velocity_mass",&velocity_mass,nullptr));
    int choices[2]{robin?1:0,velocity_mass?1:0},minimum[2]{},maximum[2]{};
    EONSIM_PETSC(MPI_Allreduce(choices,minimum,2,MPI_INT,MPI_MIN,comm));
    EONSIM_PETSC(MPI_Allreduce(choices,maximum,2,MPI_INT,MPI_MAX,comm));
    common_check(comm,minimum[0]==maximum[0]&&minimum[1]==maximum[1],"PCD enhancement options differ between ranks");
    robin_=robin; velocity_mass_enabled_=velocity_mass;
    if(robin_) {
        common_check(comm,!inlet_tags.empty(),"PCD Robin correction requires an explicit velocity/flow inlet tag");
        bool valid=true;
        try {
            const auto facets=volume_boundary_incidence(mesh);
            for(std::size_t i=0;i<facets.size();++i)
                if(std::find(inlet_tags.begin(),inlet_tags.end(),exterior_face(mesh,i).physical_tag)!=inlet_tags.end()) {
                    valid=valid&&fluid_cells[facets[i].cell];
                    if(fluid_cells[facets[i].cell]) robin_faces_.push_back(facets[i]);
                }
        } catch(const std::exception&) { valid=false; }
        common_check(comm,valid,"PCD Robin inlet must have a unique fluid-cell boundary adjacency");
        PetscInt local=robin_faces_.size(),total=0;
        EONSIM_PETSC(MPI_Allreduce(&local,&total,1,MPIU_INT,MPI_SUM,comm));
        common_check(comm,total>0,"PCD Robin inlet has no boundary faces");
    }
    std::set<PetscInt> rows;
    // node_boundary_tags is owner/ghost-complete even when the owner has no
    // local traction face, so boundary rows are imposed exactly once.
    for(std::size_t n=0;n<mesh.owned_nodes;++n) {
        const auto row=reduced.global[reduced.components*n+AleComponents::pressure];
        if(row<layout.begin||row>=layout.begin+layout.owned) continue;
        const auto& tags=mesh.node_boundary_tags[n];
        if(std::any_of(traction_tags.begin(),traction_tags.end(),[&](int tag) {
            return std::find(tags.begin(),tags.end(),tag)!=tags.end();
        })) rows.insert(row);
    }
    boundary_rows_.assign(rows.begin(),rows.end());
    PetscInt count=boundary_rows_.size(),total=0;
    EONSIM_PETSC(MPI_Allreduce(&count,&total,1,MPIU_INT,MPI_SUM,comm));
    common_check(comm,total>0,"PCD requires an existing pressure-traction boundary for its auxiliary Laplace gauge");
    std::vector<PetscOwner<Mat,MatDestroy>*> matrices{&mass_,&laplace_,&transport_};
    if(velocity_mass_enabled_) matrices.insert(matrices.end(),{&velocity_mass_,&viscosity_,&boundary_});
    for(auto* matrix:matrices) {
        EONSIM_PETSC(MatCreateAIJ(comm,layout.owned,layout.owned,layout.global,layout.global,
            16,nullptr,16,nullptr,matrix->put()));
        EONSIM_PETSC(MatSetOption(matrix->get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        // Preserve geometrically possible entries, including current zeros.
        EONSIM_PETSC(MatSetOption(matrix->get(),MAT_IGNORE_ZERO_ENTRIES,PETSC_FALSE));
        EONSIM_PETSC(MatSetOption(matrix->get(),MAT_KEEP_NONZERO_PATTERN,PETSC_TRUE));
    }
}
void FsiPressureOperators::update(const std::vector<double>& full,
    const std::vector<FsiElementData>& data,Mat jacobian,const fsi_detail::FsiVolumeStorage* volumes) {
    const int nc=reduced_.components;
    const auto cells=volume_size(mesh_);
    const bool ready=mesh_.general3d?(volumes&&volumes->offsets.size()==cells):data.size()==cells;
    common_check(comm_,ready&&full.size()==mesh_.nodes.size()*nc,
                 "PCD trial/data layout mismatch");
    const auto coefficients=[&](std::size_t e,const auto& apply) {
        const auto cell=volume_cell(mesh_,e);
        on_volume(cell.nodes.size(),[&](auto tag) {
            using T=decltype(tag);
            if constexpr(T::affine) {
                const auto& d=data.at(mesh_.general3d?volumes->tet_slot(e):e);
                apply(tag,d.fluid,d.reference,d.previous_mesh,[&](int a){return 1./d.mesh_velocity_dt(a);});
            } else {
                const auto& d=std::get<fsi_detail::MappedBatch<T>>(volumes->batches).flow.at(volumes->offsets[e].flow);
                apply(tag,d.fluid,d.reference.coordinates,d.old_mesh,[&](int a){return d.inverse_mesh_dt[a];});
            }
        });
    };
    // The BRM2 identity contribution is mu Mp^-1. The current FSI producer
    // supplies one spatially constant viscosity; do not silently extend that
    // factorization to regional materials. Empty fluid owners still take part.
    double local_min=std::numeric_limits<double>::infinity(),local_max=0.;
    bool valid_viscosity=true;
    try {
        for(std::size_t e=0;e<cells;++e) if(fluid_cells_[e])
            coefficients(e,[&](auto,const auto& fluid,const auto&...) {
                const double mu=fluid.viscosity;
                if(!std::isfinite(mu)||mu<=0.)valid_viscosity=false;
                else {local_min=std::min(local_min,mu);local_max=std::max(local_max,mu);}
            });
    } catch(const std::exception&) {valid_viscosity=false;}
    double mu_min=0.,mu_max=0.;
    EONSIM_PETSC(MPI_Allreduce(&local_min,&mu_min,1,MPI_DOUBLE,MPI_MIN,comm_));
    EONSIM_PETSC(MPI_Allreduce(&local_max,&mu_max,1,MPI_DOUBLE,MPI_MAX,comm_));
    common_check(comm_,valid_viscosity&&std::isfinite(mu_min)&&mu_min>0.&&mu_min==mu_max,
                 "PCD auxiliary boundary factorization requires spatially uniform positive viscosity");
    std::vector<PetscOwner<Mat,MatDestroy>*> matrices{&mass_,&laplace_,&transport_};
    if(velocity_mass_enabled_) matrices.insert(matrices.end(),{&velocity_mass_,&viscosity_,&boundary_});
    if(assembled_) for(auto* matrix:matrices)
        EONSIM_PETSC(MatZeroEntries(matrix->get()));
    int failed=0;
    std::string error;
    try {
        const auto assemble=[&](std::size_t e,int face) {
            const auto cell=volume_cell(mesh_,e);
            coefficients(e,[&](auto tag,const FluidParameters& fluid,const auto& reference,
                               const auto& old_mesh,const auto& inverse_dt) {
                using T=decltype(tag);
                constexpr int n=T::nodes;
                const double rho=fluid.density,mu=fluid.viscosity,dt=fluid.dt;
                if(!(rho>0&&mu>0&&dt>0))throw std::runtime_error("Invalid PCD material/time coefficients");
                std::array<Point,n> xyz{},relative{};
                std::array<PetscInt,n> rows{};
                for(int a=0;a<n;++a) {
                    const auto node=cell.nodes[a];
                    rows[a]=reduced_.global[nc*node+AleComponents::pressure];
                    if(rows[a]<0)throw std::runtime_error("PCD requires active nodal fluid pressure");
                    for(int c=0;c<3;++c) {
                        const double d=full[nc*node+AleComponents::mesh_offset+c];
                        xyz[a][c]=reference[a][c]+d;
                        relative[a][c]=full[nc*node+c]-(d-old_mesh[a][c])*inverse_dt(a);
                    }
                }
                const auto finite=[](const auto& values) {
                    return std::all_of(values.begin(),values.end(),[](double v){return std::isfinite(v);});
                };
                if(face>=0) {
                    if(!fluid.convection)return;
                    const auto& top=cell_topology3d(n);
                    const auto& ids=top.face_nodes[face];
                    const int m=top.face_vertices[face];
                    std::array<Point,4> x{};
                    std::array<PetscInt,4> trace{};
                    for(int a=0;a<m;++a) {x[a]=xyz[ids[a]];trace[a]=rows[ids[a]];}
                    std::array<double,16> robin{};
                    // Oriented vector area includes the current surface measure.
                    // A quadratic triangle rule misses the third wind factor.
                    fsi_detail::surface_rule<true>(m,x,[&](const fsi_detail::SurfaceSample& q) {
                        double flux=0.;
                        for(int a=0;a<m;++a)flux+=q.value[a]*volume_dot(relative[ids[a]],q.area);
                        for(int a=0;a<m;++a)for(int b=0;b<m;++b)
                            robin[m*a+b]-=rho*q.weight*flux*q.value[a]*q.value[b];
                    });
                    if(!finite(robin))throw std::runtime_error("Nonfinite PCD inlet Robin operator");
                    EONSIM_PETSC(MatSetValues(transport_.get(),m,trace.data(),m,trace.data(),robin.data(),ADD_VALUES));
                    return;
                }
                VolumeGeometry<T> geometry;
                if constexpr(T::affine)geometry=tet4_geometry(xyz);
                else {
                    validate_volume_geometry<T>(xyz);
                    geometry.coordinates=xyz;
                }
                std::array<double,n> lump{};
                std::array<double,n*n> k{},f{};
                for_each_volume_point<T>(geometry,[&](const auto& q) {
                    Point velocity{};
                    if(fluid.convection)for(int a=0;a<n;++a)for(int c=0;c<3;++c)
                        velocity[c]+=q.value[a]*relative[a][c];
                    for(int a=0;a<n;++a) {
                        lump[a]+=q.weight*q.value[a];
                        const double transport=rho*(q.value[a]/dt+volume_dot(velocity,q.gradient[a]));
                        for(int b=0;b<n;++b) {
                            const double diff=q.weight*volume_dot(q.gradient[b],q.gradient[a]);
                            k[n*b+a]+=diff;
                            f[n*b+a]+=mu*diff+q.weight*q.value[b]*transport;
                        }
                    }
                });
                if(!finite(f))throw std::runtime_error("Nonfinite PCD pressure transport operator");
                for(int a=0;a<n;++a) {
                    EONSIM_PETSC(MatSetValue(mass_.get(),rows[a],rows[a],lump[a],ADD_VALUES));
                    // Fluid traces at the interface share the structural velocity row.
                    if(velocity_mass_enabled_)for(int c=0;c<3;++c) {
                        const auto row=reduced_.global[nc*cell.nodes[a]+c];
                        if(row>=0)EONSIM_PETSC(MatSetValue(velocity_mass_.get(),row,row,lump[a],ADD_VALUES));
                    }
                }
                EONSIM_PETSC(MatSetValues(laplace_.get(),n,rows.data(),n,rows.data(),k.data(),ADD_VALUES));
                EONSIM_PETSC(MatSetValues(transport_.get(),n,rows.data(),n,rows.data(),f.data(),ADD_VALUES));
            });
        };
        for(std::size_t e=0;e<cells;++e)if(fluid_cells_[e])assemble(e,-1);
        for(const auto& face:robin_faces_)assemble(face.cell,face.local_face);
        if(velocity_mass_enabled_) {
            for(std::size_t node=0;node<mesh_.owned_nodes;++node) {
                const auto row=reduced_.global[nc*node+AleComponents::pressure];
                if(row>=reduced_.algebra.begin&&row<reduced_.algebra.begin+reduced_.algebra.owned)
                    EONSIM_PETSC(MatSetValue(viscosity_.get(),row,row,mu_min,ADD_VALUES));
            }
            for(const auto row:boundary_rows_)
                EONSIM_PETSC(MatSetValue(boundary_.get(),row,row,1.,ADD_VALUES));
        }
    } catch(const std::exception& exception) { failed=1; error=exception.what(); }
    int any=0;
    EONSIM_PETSC(MPI_Allreduce(&failed,&any,1,MPI_INT,MPI_MAX,comm_));
    // Drain every insertion stash even after a rejected local geometry.
    for(auto* matrix:matrices) {
        EONSIM_PETSC(MatAssemblyBegin(matrix->get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix->get(),MAT_FINAL_ASSEMBLY));
    }
    assembled_=true;
    if(any) {
        int rank=0,source=0; MPI_Comm_rank(comm_,&rank);
        const int candidate=failed?rank:std::numeric_limits<int>::max();
        EONSIM_PETSC(MPI_Allreduce(&candidate,&source,1,MPI_INT,MPI_MIN,comm_));
        int length=error.size(); EONSIM_PETSC(MPI_Bcast(&length,1,MPI_INT,source,comm_));
        error.resize(length); EONSIM_PETSC(MPI_Bcast(error.data(),length,MPI_CHAR,source,comm_));
        throw std::runtime_error("PCD auxiliary assembly: "+error);
    }
    // Preserve the leading Stokes inverse on every pressure row, including
    // artificial Dirichlet nodes. With Q the free-row projector, E=I-Q and
    // Fp=mu Kp+N (reaction/advection), these row-only operations give
    // Kbc=Q Kp+E and Ftilde=Q Fp+mu E=mu Kbc+Q N. Thus
    // Kbc^-1 Ftilde Mp^-1=mu Mp^-1+Kbc^-1 Q N Mp^-1: only the Laplace
    // correction has homogeneous auxiliary data. Mass and boundary columns
    // must remain physical; setting all three operators to identity there
    // destroys both the viscosity and mesh-volume scaling of the Stokes term.
    EONSIM_PETSC(MatZeroRows(laplace_.get(),boundary_rows_.size(),boundary_rows_.data(),1.,nullptr,nullptr));
    EONSIM_PETSC(MatZeroRows(transport_.get(),boundary_rows_.size(),boundary_rows_.data(),mu_min,nullptr,nullptr));
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_mass_key,reinterpret_cast<PetscObject>(mass_.get())));
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_laplace_key,reinterpret_cast<PetscObject>(laplace_.get())));
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_transport_key,reinterpret_cast<PetscObject>(transport_.get())));
    if(velocity_mass_enabled_) {
        EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_velocity_mass_key,reinterpret_cast<PetscObject>(velocity_mass_.get())));
        EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_viscosity_key,reinterpret_cast<PetscObject>(viscosity_.get())));
        EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(jacobian),pressure_pcd_boundary_key,reinterpret_cast<PetscObject>(boundary_.get())));
    }
}
} // namespace eonsim
